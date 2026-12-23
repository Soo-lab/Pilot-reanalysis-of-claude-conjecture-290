"""Genotype a user's BAM / CRAM / VCF / BCF at a list of sites.

Owner: forge-backend.

The input kind is detected from magic bytes, never from the file extension alone.

Per-site states (the vocabulary the UI depends on):
  present          alt >= MIN_ALT_READS and VAF >= the site's threshold
  trace            depth >= MIN_DEPTH, alt reads > 0, below the calling threshold
  absent           depth >= MIN_DEPTH and zero alt reads
  not_covered      depth < MIN_DEPTH (the real depth is still reported)
  contig_absent    the site's contig is not in the file (under any name we try)
  unknown_from_vcf VCF input: the file cannot say whether the site was examined
  error            the site could not be genotyped (indel at a pileup, reference
                   base mismatch, unusable site definition); the note says why

Alignment counts are molecule counts, not read counts. Two mates of one fragment that
overlap at a site are one observation, with rules matched to samtools mpileup -B -q 20 -Q 20
(checked on synthetic pairs, samtools 1.23.1):
  - the two mates agree on the base: one observation, with the qualities summed; it counts
    if the sum reaches MIN_BASEQ;
  - the two mates disagree: the higher-quality base is kept only if that quality is at least
    DISAGREE_KEEP_MIN_QUAL (17); below that, or on an exact quality tie, both are discarded.
    Samtools keeps one base on an exact tie at 17 or above; we discard both, on purpose.
Reads are filtered as samtools mpileup filters them by default (unmapped, secondary,
duplicate, QC-fail, anomalous pairs) plus the MAPQ floor. See the marker-site validation in
tests/test_genotype.py and the note in README.md.

A variants-only VCF cannot distinguish "examined and reference" from "never covered",
so a site with no record there is always unknown_from_vcf, never absent.

Absence strength: "absent" is reported as strong evidence only when a variant at the site's
calling VAF would have shown at least one alt read with probability at most ABSENCE_MISS_MAX.
That probability is (1 - VAF) ** depth; see absence_strength().
"""

from __future__ import annotations

import bisect
import gzip
import math
import os
import re
import time
from pathlib import Path

import pysam

from . import config

STATES = (
    "present",
    "trace",
    "absent",
    "not_covered",
    "contig_absent",
    "unknown_from_vcf",
    "error",
)
# States in which the site was actually measured at usable depth.
COVERED_STATES = frozenset({"present", "trace", "absent"})

# Judgement: "strong evidence of absence" needs P(zero alt reads | VAF at the calling
# threshold) <= 5%. Below that, zero alt reads are reported as "does not exclude a low-frequency variant".
ABSENCE_MISS_MAX = 0.05

_BASES = "ACGT"
_SNV_RE = re.compile(r"^[ACGT]$")
_NON_REF_ALTS = frozenset({"<NON_REF>", "<*>"})
_EXT_HINTS = {".bam": "bam", ".cram": "cram", ".vcf": "vcf", ".vcf.gz": "vcf", ".bcf": "bcf"}


class GenotypeError(Exception):
    """An input-level failure. `code` is a stable identifier, `message` is plain English."""

    def __init__(self, code, message):
        super().__init__(message)
        self.code = code
        self.message = message


# ---------------------------------------------------------------------------
# Sites
# ---------------------------------------------------------------------------

def normalize_site(site):
    """Accept a dict or a (chrom, pos, ref, alt) tuple and return a validated dict.

    pos is 1-based (VCF and marker-table convention). Raises ValueError on bad input.
    """
    if isinstance(site, (tuple, list)):
        if len(site) != 4:
            raise ValueError(f"site tuple must be (chrom, pos, ref, alt), got {site!r}")
        site = {"chrom": site[0], "pos": site[1], "ref": site[2], "alt": site[3]}
    if not isinstance(site, dict):
        raise ValueError(f"site must be a dict or tuple, got {type(site).__name__}")
    chrom = str(site.get("chrom", "")).strip()
    if not chrom:
        raise ValueError(f"site has no chrom: {site!r}")
    try:
        pos = int(site.get("pos"))
    except (TypeError, ValueError) as exc:
        raise ValueError(f"site pos must be an integer: {site!r}") from exc
    if pos < 1:
        raise ValueError(f"site pos is 1-based and must be >= 1, got {pos}")
    ref = str(site.get("ref", "")).upper()
    alt = str(site.get("alt", "")).upper()
    if not ref or not alt or not re.fullmatch(r"[ACGTN]+", ref) or not re.fullmatch(r"[ACGTN]+", alt):
        raise ValueError(f"site alleles must be A/C/G/T/N strings: {site!r}")
    clonality = site.get("clonality") or "clonal"
    if clonality not in ("clonal", "subclonal"):
        raise ValueError(f"clonality must be 'clonal' or 'subclonal', got {clonality!r}")
    return {
        "site_id": site.get("site_id"),
        "gene": site.get("gene"),
        "chrom": chrom,
        "pos": pos,
        "ref": ref,
        "alt": alt,
        "group": site.get("group"),
        "clonality": clonality,
    }


def call_threshold(clonality):
    """VAF needed for `present` at a site. Read from config at call time."""
    return config.SUBCLONAL_MIN_VAF if clonality == "subclonal" else config.MIN_VAF


def classify(depth, alt_count, min_vaf):
    """Alignment-style classification from known depth and alt count.

    Zero depth is never `absent`, even if a configuration sets MIN_DEPTH to 0.
    """
    if depth < max(1, config.MIN_DEPTH):
        return "not_covered"
    if alt_count == 0:
        return "absent"
    vaf = alt_count / depth
    if alt_count >= config.MIN_ALT_READS and vaf >= min_vaf:
        return "present"
    return "trace"


def miss_probability(depth, min_vaf):
    """P(zero alt reads at this depth | a variant sits exactly at min_vaf). Binomial with no reads."""
    return (1.0 - min_vaf) ** depth


def absence_strength(depth, min_vaf):
    """'strong' when zero alt reads would be unlikely at min_vaf (miss probability <= ABSENCE_MISS_MAX)."""
    if depth < 1:
        return "none"
    return "strong" if miss_probability(depth, min_vaf) <= ABSENCE_MISS_MAX else "weak"


def absence_min_depth(min_vaf):
    """Smallest depth at which zero alt reads counts as strong evidence of absence at min_vaf."""
    if min_vaf >= 1.0:
        return 1
    return max(1, math.ceil(math.log(ABSENCE_MISS_MAX) / math.log(1.0 - min_vaf)))


def _set_absence(res):
    if res.get("state") == "absent" and res.get("depth") and res.get("min_vaf") is not None:
        miss = miss_probability(res["depth"], res["min_vaf"])
        res["absence_miss_probability"] = round(miss, 4)
        res["absence_strength"] = "strong" if miss <= ABSENCE_MISS_MAX else "weak"
    else:
        res["absence_miss_probability"] = None
        res["absence_strength"] = None


def _new_result(site):
    return {
        "site_id": site["site_id"],
        "gene": site["gene"],
        "chrom": site["chrom"],
        "pos": site["pos"],
        "ref": site["ref"],
        "alt": site["alt"],
        "group": site["group"],
        "clonality": site["clonality"],
        "min_vaf": call_threshold(site["clonality"]),
        "contig": None,
        "state": None,
        "depth": None,
        "alt_count": None,
        "ref_count": None,
        "vaf": None,
        "base_counts": None,
        "source": None,
        "note": None,
        "unusable": False,
        "absence_strength": None,
        "absence_miss_probability": None,
    }


def _unusable_site_result(raw, exc):
    """Result row for a site definition that cannot be used (for example a multiallelic panel site).

    It is counted as state `error`, never silently dropped, so panel totals still reconcile.
    """
    if isinstance(raw, dict):
        d = raw
    elif isinstance(raw, (tuple, list)) and len(raw) == 4:
        d = dict(zip(("chrom", "pos", "ref", "alt"), raw))
    else:
        d = {}
    try:
        pos = int(d.get("pos"))
    except (TypeError, ValueError):
        pos = d.get("pos")
    clonality = d.get("clonality") or "clonal"
    res = {
        "site_id": d.get("site_id"),
        "gene": d.get("gene"),
        "chrom": str(d.get("chrom", "")),
        "pos": pos,
        "ref": str(d.get("ref", "")),
        "alt": str(d.get("alt", "")),
        "group": d.get("group"),
        "clonality": clonality if clonality in ("clonal", "subclonal") else "clonal",
        "min_vaf": call_threshold(clonality if clonality in ("clonal", "subclonal") else "clonal"),
        "contig": None,
        "state": "error",
        "depth": None,
        "alt_count": None,
        "ref_count": None,
        "vaf": None,
        "base_counts": None,
        "source": None,
        "note": f"site could not be used ({exc}); not determined, so it counts as unresolved",
        "unusable": True,
        "absence_strength": None,
        "absence_miss_probability": None,
    }
    return res


def _site_key(site):
    return (site["chrom"], site["pos"], site["ref"], site["alt"])


# ---------------------------------------------------------------------------
# Format detection
# ---------------------------------------------------------------------------

def detect_format(path):
    """Return 'bam', 'cram', 'vcf' or 'bcf' from magic bytes. Raises GenotypeError."""
    p = Path(path)
    if not p.is_file():
        raise GenotypeError("file_not_found", f"No file at {p}.")
    with open(p, "rb") as fh:
        head = fh.read(4)
    if head == b"CRAM":
        return "cram"
    if head[:2] == b"\x1f\x8b":
        try:
            with gzip.open(p, "rb") as gz:
                inner = gz.read(64)
        except (OSError, EOFError) as exc:
            raise GenotypeError(
                "unrecognized_format", f"{p.name} is gzip-compressed but could not be decompressed: {exc}"
            ) from exc
        if inner[:4] == b"BAM\x01":
            return "bam"
        if inner[:3] == b"BCF":
            return "bcf"
        if inner[:1] == b"#":
            return "vcf"
        raise GenotypeError(
            "unrecognized_format",
            f"{p.name} is gzip-compressed but is not BAM, BCF or VCF text.",
        )
    if head[:1] == b"#":
        return "vcf"
    if head[:1] == b"@":
        raise GenotypeError(
            "unrecognized_format",
            f"{p.name} looks like SAM text, which is not accepted. Convert it with: samtools view -b",
        )
    raise GenotypeError(
        "unrecognized_format", f"{p.name} is not BAM, CRAM, BCF or VCF (magic bytes not recognised)."
    )


def _extension_note(path, fmt):
    name = Path(path).name.lower()
    for ext, expected in _EXT_HINTS.items():
        if name.endswith(ext):
            if expected != fmt:
                return f"extension suggests {expected.upper()} but the file content is {fmt.upper()}; content was used"
            return None
    return "unrecognised extension; content was used"


# ---------------------------------------------------------------------------
# Reference handling
# ---------------------------------------------------------------------------

def _resolve_reference(ref_fasta, fmt):
    """Return an indexed reference path, or None when a default reference is absent for BAM.

    An explicit reference that is missing, or a CRAM with no reference, is an error.
    CRAM headers carry UR paths that point at the machine that wrote the file; those are
    never used as a fallback.
    """
    explicit = ref_fasta is not None and str(ref_fasta).strip() != ""
    if explicit:
        path = Path(str(ref_fasta)).expanduser()
        source = "--ref / ref_fasta argument"
    else:
        path = Path(config.REF_FASTA)
        source = "MC38ID_REF_FASTA default"

    if not path.is_file():
        if fmt == "cram" or explicit:
            raise GenotypeError(
                "reference_missing",
                f"{fmt.upper()} input needs the GRCm39 reference FASTA it was encoded against, "
                f"but no file was found at {path} ({source}). Set MC38ID_REF_FASTA to the GRCm39 "
                "FASTA, or pass --ref /path/to/GRCm39.fa. The UR path inside a CRAM header is not used.",
            )
        return None
    if not Path(str(path) + ".fai").is_file():
        if fmt == "cram" or explicit:
            raise GenotypeError(
                "reference_unindexed",
                f"Reference {path} has no .fai index. Create it with: samtools faidx {path}",
            )
        return None
    return path


# ---------------------------------------------------------------------------
# BAM / CRAM
# ---------------------------------------------------------------------------

def _keep_read(read):
    """samtools mpileup default read filter, plus the MAPQ floor.

    Excluded: unmapped, secondary, duplicate, QC-fail, MAPQ below the floor, and paired reads
    whose mate is unmapped or which are not a proper pair (samtools' default 'anomalous pair'
    filter; `mpileup -A` would keep them). Supplementary alignments are kept, like samtools;
    if both segments of one read cover a site they are one observation by name.
    """
    if read.is_unmapped or read.is_secondary or read.is_duplicate or read.is_qcfail:
        return False
    if read.mapping_quality < config.MIN_MAPQ:
        return False
    if read.is_paired and (read.mate_is_unmapped or not read.is_proper_pair):
        return False
    return True


def _ref_gap(read, rpos):
    """'D' when 0-based reference position rpos is inside a deletion of this read, 'N' when it is inside
    a reference skip (intron-like N), None otherwise. Both count toward depth in samtools mpileup."""
    ref_at = read.reference_start
    for op, length in read.cigartuples or ():
        if op in (0, 7, 8):
            ref_at += length
        elif op == 2:                    # D
            if ref_at <= rpos < ref_at + length:
                return "D"
            ref_at += length
        elif op == 3:                    # N
            if ref_at <= rpos < ref_at + length:
                return "N"
            ref_at += length
    return None


def _query_offset(read, rpos):
    """0-based query offset of 0-based reference position rpos, or None when the read has no base there
    (a deletion, or a position inside an N/skip region). See _ref_gap for which of the two it is."""
    ref_at = read.reference_start
    q_at = 0
    for op, length in read.cigartuples or ():
        if op in (0, 7, 8):              # M, =, X: consumes query and reference
            if ref_at <= rpos < ref_at + length:
                return q_at + (rpos - ref_at)
            ref_at += length
            q_at += length
        elif op in (1, 4):               # I, S: consumes query only
            q_at += length
        elif op in (2, 3):               # D, N: consumes reference only
            if ref_at <= rpos < ref_at + length:
                return None
            ref_at += length
    return None


def _open_alignment(path, fmt, ref_path):
    kwargs = {"reference_filename": str(ref_path)} if (fmt == "cram" and ref_path is not None) else {}
    mode = "rc" if fmt == "cram" else "rb"
    try:
        af = pysam.AlignmentFile(str(path), mode, **kwargs)
    except (OSError, ValueError) as exc:
        if _looks_truncated(exc):
            raise _truncated_error(path, fmt, "the end-of-file block is missing") from exc
        raise GenotypeError("unreadable", f"Could not open {Path(path).name} as {fmt.upper()}: {exc}") from exc
    try:
        indexed = af.has_index()
    except (OSError, ValueError):
        indexed = False
    if not indexed:
        af.close()
        index_ext = ".crai" if fmt == "cram" else ".bai (or .csi)"
        raise GenotypeError(
            "unindexed",
            f"{Path(path).name} has no index ({index_ext}). Create one with: samtools index {Path(path).name}",
        )
    af.close()
    _check_container(path, fmt)
    try:
        return pysam.AlignmentFile(str(path), mode, **kwargs)
    except (OSError, ValueError) as exc:
        raise GenotypeError("unreadable", f"Could not reopen {Path(path).name} as {fmt.upper()}: {exc}") from exc


def _check_container(path, fmt):
    """Refuse a file whose end-of-file block is missing: that is a truncated copy.

    A truncated file still opens and still has an index, and its missing reads look like low
    coverage. That would be a confident verdict from partial data, so it is an input error.
    """
    sam_error = getattr(pysam, "SamtoolsError", RuntimeError)
    try:
        pysam.quickcheck(str(path))
    except sam_error as exc:
        detail = "the end-of-file block is missing" if _looks_truncated(exc) else "the integrity check failed"
        raise _truncated_error(path, fmt, detail) from exc


def _looks_truncated(exc):
    text = str(exc)
    return "EOF" in text or "truncated" in text.lower()


def _truncated_error(path, fmt, detail):
    return GenotypeError(
        "truncated",
        f"{Path(path).name} is {fmt.upper()} but {detail}. It is probably a truncated or damaged copy. "
        "No verdict is given from a partial file; copy or re-create the file.",
    )


def _contig_candidates(chrom):
    cands = [chrom, "chr" + chrom]
    if chrom.startswith("chr"):
        cands.append(chrom[3:])
    return cands


def _map_contigs(sites, file_contigs):
    """{site chrom: file contig name or None}, using config.normalize_contig."""
    mapping = {}
    for s in sites:
        if s["chrom"] not in mapping:
            mapping[s["chrom"]] = config.normalize_contig(s["chrom"], file_contigs)
    return mapping


def _contig_mismatch_error(sites, file_contigs, fmt):
    wanted = sorted({s["chrom"] for s in sites})
    shown = ", ".join(list(file_contigs)[:8]) + (" ..." if len(file_contigs) > 8 else "")
    return GenotypeError(
        "contig_mismatch",
        f"None of the site contigs ({', '.join(wanted)}) exist in this {fmt.upper()} under any of the "
        f"names tried (as-is, with 'chr' added, with 'chr' stripped). The file has {len(file_contigs)} "
        f"contigs: {shown or 'none'}. Nothing was genotyped; this is not zero coverage.",
    )


def _check_build_lengths(af, fa, mapping, sites):
    """Refuse a file whose contig lengths disagree with the reference for the contigs we use."""
    file_len = dict(zip(af.references, af.lengths))
    bad = []
    for chrom, fname in mapping.items():
        if fname is None:
            continue
        rname = config.normalize_contig(chrom, fa.references)
        if rname is None:
            continue
        if file_len.get(fname) != fa.get_reference_length(rname):
            bad.append(f"{fname}: file {file_len.get(fname)} vs reference {fa.get_reference_length(rname)}")
    if bad:
        raise GenotypeError(
            "build_mismatch",
            "Contig lengths in this file do not match the reference, so it is probably aligned to a "
            "different genome build. " + "; ".join(bad),
        )


def _alignment_site_result(res, counts):
    """Fill a result from base counts (a dict of base -> molecule count).

    base_counts lists A, C, G, T, plus N and "-" (deletion or reference skip) only when some read had one there.
    depth counts every read that covers the site, including deletions and reference skips, as samtools does.
    """
    depth = sum(counts.values())
    res["base_counts"] = {b: counts.get(b, 0) for b in _BASES}
    for extra in ("N", "-"):
        if counts.get(extra):
            res["base_counts"][extra] = counts[extra]
    res["depth"] = depth
    res["ref_count"] = counts.get(res["ref"], 0)
    res["alt_count"] = counts.get(res["alt"], 0)
    res["vaf"] = (res["alt_count"] / depth) if depth > 0 else None
    res["state"] = classify(depth, res["alt_count"], res["min_vaf"])
    res["source"] = "alignment"


# Samtools 1.23.1 keeps the higher-quality base of a disagreeing mate pair only when that quality
# is at least 17 (measured at -q 20 -Q 13 on synthetic pairs: 16 dropped, 17 kept, for every partner
# quality). This is samtools' internal behaviour, not a documented rule; it is a constant here so it
# can be audited in one place.
DISAGREE_KEEP_MIN_QUAL = 17


def _site_counts(by_name, min_baseq):
    """Overlap-aware molecule counts at one site.

    by_name: {query_name: [(base, qual), ...]} for every read of this site that passed the filters.
    A read with a deletion or a reference skip (N) at the site is ("-", None): it covers the site, so it
    adds to depth like samtools mpileup does (checked on synthetic reads), but it has no base, so it is never alt.
    Returns (counts, discarded_disagreeing_pairs, over_observed_names). See the module docstring for the rules.
    """
    counts = {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0, "-": 0}
    tied = 0
    over = 0
    for obs in by_name.values():
        bases = [o for o in obs if o[0] != "-"]
        if not bases:
            counts["-"] += 1
            continue
        obs = bases
        if len(obs) == 1:
            base, qual = obs[0]
            if qual >= min_baseq:
                counts[base] += 1
        elif len(obs) == 2:
            (b1, q1), (b2, q2) = obs
            if b1 == b2:
                if q1 + q2 >= min_baseq:
                    counts[b1] += 1
            elif q1 == q2:
                tied += 1
            else:
                base, qual = (b1, q1) if q1 > q2 else (b2, q2)
                if qual >= max(min_baseq, DISAGREE_KEEP_MIN_QUAL):
                    counts[base] += 1
                else:
                    tied += 1
        else:
            over += 1
    return counts, tied, over


def _observations(af, fname, positions0, start0, stop0):
    """{pos0: {query_name: [(base, qual), ...]}} for the sorted 0-based positions in one fetch window.

    One pass over the reads that overlap the window. Each read is checked against the sites it
    covers, so mates of one fragment are both seen under the same query name.
    """
    obs = {p: {} for p in positions0}
    for read in af.fetch(fname, start0, stop0):
        if not _keep_read(read):
            continue
        lo = bisect.bisect_left(positions0, read.reference_start)
        hi = bisect.bisect_left(positions0, read.reference_end)
        if lo >= hi:
            continue
        seq = read.query_sequence
        quals = read.query_qualities
        if seq is None or quals is None:
            raise GenotypeError(
                "unreadable",
                f"read {read.query_name} has no bases or no base qualities; the file cannot be counted reliably.",
            )
        for p in positions0[lo:hi]:
            q = _query_offset(read, p)
            if q is None:
                obs[p].setdefault(read.query_name, []).append(("-", None))
                continue
            base = seq[q].upper()
            if base not in _BASES:
                base = "N"
            obs[p].setdefault(read.query_name, []).append((base, quals[q]))
    return obs


WINDOW_GAP = 2000       # sites closer than this share one fetch
WINDOW_MAX_SPAN = 50000  # and a window never spans more than this many bases


def _windows(items):
    """Split (fname, pos, index) items, already in coordinate order, into fetch windows."""
    windows = []
    current = []
    for item in items:
        if current:
            same_contig = current[-1][0] == item[0]
            gap = item[1] - current[-1][1]
            span = item[1] - current[0][1]
            if not (same_contig and gap <= WINDOW_GAP and span <= WINDOW_MAX_SPAN):
                windows.append(current)
                current = []
        current.append(item)
    if current:
        windows.append(current)
    return windows


def _genotype_alignment(path, fmt, sites, ref_path):
    """Return (results, info) for BAM/CRAM. Raises GenotypeError on input-level failure."""
    af = _open_alignment(path, fmt, ref_path)
    fa = None
    info = {"indexed": True, "reference": str(ref_path) if ref_path else None,
            "reference_check": "not performed: no reference available"}
    try:
        contigs = list(af.references)
        info["contigs_in_file"] = len(contigs)
        mapping = _map_contigs(sites, contigs)
        if sites and not any(mapping.values()):
            raise _contig_mismatch_error(sites, contigs, fmt.upper())
        if ref_path is not None:
            fa = pysam.FastaFile(str(ref_path))
            _check_build_lengths(af, fa, mapping, sites)
            info["reference_check"] = "reference bases compared at every site"

        ref_names = {}
        results = [_new_result(s) for s in sites]
        order = sorted(range(len(sites)), key=lambda i: (mapping[sites[i]["chrom"]] or "", sites[i]["pos"]))
        to_measure = []  # (fname, pos, index) in coordinate order
        for i in order:
            s = sites[i]
            res = results[i]
            fname = mapping[s["chrom"]]
            res["contig"] = fname
            if fname is None:
                res["state"] = "contig_absent"
                res["note"] = f"contig {s['chrom']} is not in this file under any name tried"
                continue
            if len(s["ref"]) != 1 or len(s["alt"]) != 1:
                res["state"] = "error"
                res["note"] = "indel or multi-base allele: per-base pileup cannot genotype it; not determined"
                continue
            if fa is not None:
                if fname not in ref_names:
                    ref_names[fname] = config.normalize_contig(s["chrom"], fa.references)
                rname = ref_names[fname]
                ref_base = fa.fetch(rname, s["pos"] - 1, s["pos"]).upper() if rname else ""
                if ref_base != s["ref"]:
                    res["state"] = "error"
                    res["note"] = (
                        f"reference base at {s['chrom']}:{s['pos']} is {ref_base or '?'} but the site says "
                        f"{s['ref']}; wrong genome build or wrong reference"
                    )
                    continue
            to_measure.append((fname, s["pos"], i))

        # One fetch per window. A read failure here means the file is damaged (for example a
        # truncated container). That is an input error for the whole file, never a per-site gap.
        for window in _windows(to_measure):
            fname = window[0][0]
            positions0 = sorted({pos - 1 for _, pos, _ in window})
            try:
                obs = _observations(af, fname, positions0, positions0[0], positions0[-1] + 1)
            except GenotypeError:
                raise
            except (OSError, ValueError, RuntimeError) as exc:
                raise GenotypeError(
                    "truncated",
                    f"Reading {Path(path).name} failed near {fname}:{positions0[0] + 1} ({exc}). The file is "
                    "probably truncated or damaged, so no verdict is given from it.",
                ) from exc
            for _, pos, i in window:
                counts, tied, over = _site_counts(obs[pos - 1], config.MIN_BASEQ)
                _alignment_site_result(results[i], counts)
                if tied or over:
                    results[i]["note"] = (
                        f"{tied} overlapping mate pair(s) disagreed and were discarded; "
                        f"{over} read name(s) had more than two observations and were discarded"
                    )
        return results, info
    finally:
        if fa is not None:
            fa.close()
        af.close()


# ---------------------------------------------------------------------------
# VCF / BCF
# ---------------------------------------------------------------------------

def _safe_get(mapping, key):
    try:
        return mapping[key]
    except (KeyError, ValueError, TypeError):
        return None


def _record_view(rec, sample):
    alleles = (rec.ref,) + tuple(rec.alts or ())
    filters = tuple(f for f in rec.filter.keys() if f != ".") if rec.filter is not None else ()
    view = {
        "ref": rec.ref,
        "alts": tuple(rec.alts or ()),
        "alleles": alleles,
        "filters": filters,
        "info_ad": _safe_get(rec.info, "AD") if "AD" in rec.info else None,
        "info_dp4": _safe_get(rec.info, "DP4") if "DP4" in rec.info else None,
        "sample_ad": None,
        "sample_dp": None,
    }
    if sample is not None:
        smp = rec.samples[sample]
        view["sample_ad"] = _safe_get(smp, "AD")
        view["sample_dp"] = _safe_get(smp, "DP")
    return view


def _failed_filters(view):
    """FILTER values other than PASS. An empty tuple means the record passed (or had no FILTER)."""
    return tuple(f for f in view["filters"] if f != "PASS")


def _vcf_counts(view, sample, site):
    """Return (depth, ref_count, alt_count, source) where any may be None when not in the file."""
    alleles = view["alleles"]
    if sample is not None:
        ad = view["sample_ad"]
        if ad is not None and len(ad) == len(alleles) and None not in ad:
            counts = dict(zip(alleles, ad))
            return sum(ad), counts[site["ref"]], counts[site["alt"]], "vcf_record"
        dp = view["sample_dp"]
        if dp is not None:
            return dp, None, None, "vcf_record"
        return None, None, None, "vcf_record"
    # Sites-only VCF: fall back to INFO AD, then INFO DP4 (biallelic only).
    ad = view["info_ad"]
    if ad is not None and len(ad) == len(alleles) and None not in ad:
        counts = dict(zip(alleles, ad))
        return sum(ad), counts[site["ref"]], counts[site["alt"]], "vcf_info"
    dp4 = view["info_dp4"]
    if dp4 is not None and len(view["alts"]) == 1 and len(dp4) == 4 and None not in dp4 and view["alts"][0] == site["alt"]:
        ref_c = dp4[0] + dp4[1]
        alt_c = dp4[2] + dp4[3]
        return ref_c + alt_c, ref_c, alt_c, "vcf_info"
    return None, None, None, "vcf_info"


def _select_vcf_sample(samples, sample):
    if samples:
        if sample is None:
            if len(samples) == 1:
                return samples[0]
            raise GenotypeError(
                "sample_required",
                f"This VCF has {len(samples)} samples, so one must be named with --sample (or ref/sample "
                f"fields in the API). Choices: {', '.join(samples)}",
            )
        if sample not in samples:
            raise GenotypeError(
                "sample_not_found",
                f"Sample {sample!r} is not in this VCF. Choices: {', '.join(samples)}",
            )
        return sample
    if sample is not None:
        raise GenotypeError("sample_not_found", f"This VCF has no samples, so --sample {sample!r} cannot apply.")
    return None


def _genotype_vcf(path, sites, sample):
    """Return (results, info) for VCF/BCF. Raises GenotypeError on input-level failure."""
    try:
        vf = pysam.VariantFile(str(path))
    except (OSError, ValueError) as exc:
        raise GenotypeError("unreadable", f"Could not open {Path(path).name} as VCF/BCF: {exc}") from exc
    try:
        samples = list(vf.header.samples)
        chosen = _select_vcf_sample(samples, sample)
        header_contigs = [c for c in vf.header.contigs]

        wanted_positions = sorted({s["pos"] for s in sites})
        wanted_pos_set = frozenset(wanted_positions)
        wanted_chroms = set()
        for s in sites:
            wanted_chroms.update(_contig_candidates(s["chrom"]))

        kind_nonref = False
        kind_end = False
        seen_chroms = set()
        records = {}          # (file chrom, pos) -> [view, ...] for wanted sites
        blocks = []           # (file chrom, start, stop) reference blocks overlapping wanted sites
        for rec in vf:
            seen_chroms.add(rec.chrom)
            alts = rec.alts or ()
            if any(a in _NON_REF_ALTS for a in alts):
                kind_nonref = True
            if "END" in rec.info:
                kind_end = True
            if rec.chrom not in wanted_chroms:
                continue
            if alts and all(a in _NON_REF_ALTS for a in alts):
                stop = rec.stop
                j = bisect.bisect_left(wanted_positions, rec.pos)
                if j < len(wanted_positions) and wanted_positions[j] <= stop:
                    blocks.append((rec.chrom, rec.pos, stop))
                continue
            if rec.pos in wanted_pos_set:
                records.setdefault((rec.chrom, rec.pos), []).append(_record_view(rec, chosen))
    finally:
        vf.close()

    file_contigs = header_contigs or sorted(seen_chroms)
    kind = "gvcf_all_sites" if (kind_nonref or kind_end) else "variants_only"
    info = {
        "indexed": None,
        "reference": None,
        "reference_check": "not applicable: VCF carries its own REF alleles",
        "contigs_in_file": len(file_contigs),
        "vcf": {
            "kind": kind,
            "has_samples": bool(samples),
            "sample": chosen,
            "samples_in_file": len(samples),
            "limitation": (
                "gVCF / all-sites VCF: a site inside a reference block has no per-site depth in this file "
                "and is reported unknown_from_vcf; a site with no record and no block is also unknown_from_vcf."
                if kind == "gvcf_all_sites" else
                "Variants-only VCF: a site with no record in this file is reported unknown_from_vcf, never "
                "absent. Examined-and-reference and never-covered look identical in a variants-only file."
            ),
        },
    }

    mapping = _map_contigs(sites, file_contigs)
    if sites and not any(mapping.values()):
        raise _contig_mismatch_error(sites, file_contigs, "vcf")

    results = []
    for s in sites:
        res = _new_result(s)
        fname = mapping[s["chrom"]]
        res["contig"] = fname
        if fname is None:
            res["state"] = "contig_absent"
            res["note"] = f"contig {s['chrom']} is not in this VCF under any name tried"
            results.append(res)
            continue
        views = records.get((fname, s["pos"]), [])
        if not views:
            res["state"] = "unknown_from_vcf"
            covering = [b for b in blocks if b[0] == fname and b[1] <= s["pos"] <= b[2]]
            if kind == "gvcf_all_sites" and covering:
                res["note"] = "covered only by a reference block; this file records no per-site depth here"
            elif kind == "gvcf_all_sites":
                res["note"] = "no record and no reference block at this site; coverage not recorded"
            else:
                res["note"] = (
                    "no record at this site in a variants-only VCF; the file cannot tell examined-and-reference "
                    "from never-covered, so this is unknown, not absent"
                )
            results.append(res)
            continue
        same_allele = [v for v in views if s["alt"] in v["alts"] and v["ref"] == s["ref"]]
        match = next((v for v in same_allele if not _failed_filters(v)), None)
        if match is None and same_allele:
            # Only a filtered record carries this allele. Its counts are not evidence of presence.
            failed = ";".join(_failed_filters(same_allele[0]))
            res["state"] = "unknown_from_vcf"
            res["note"] = (
                f"record here has FILTER {failed} (not PASS); its counts are not used as evidence, "
                "so this site is unknown, not present"
            )
            results.append(res)
            continue
        if match is None:
            res["state"] = "unknown_from_vcf"
            if any(v["ref"] == s["ref"] for v in views):
                listed = ",".join(views[0]["alts"]) or "."
                res["note"] = (
                    f"record here lists ALT {listed}; site alt {s['alt']} is not among them, so its read count "
                    "is not in this file"
                )
            else:
                res["note"] = (
                    f"record here has REF {views[0]['ref']} but the site expects {s['ref']}; "
                    "possible genome build mismatch"
                )
            results.append(res)
            continue
        depth, ref_c, alt_c, source = _vcf_counts(match, chosen, s)
        res["source"] = source
        if depth is None:
            res["state"] = "unknown_from_vcf"
            res["note"] = "record present but this sample / INFO has no usable depth fields"
            results.append(res)
            continue
        res["depth"] = depth
        if depth < max(1, config.MIN_DEPTH):
            res["state"] = "not_covered"
            res["ref_count"] = ref_c
            res["alt_count"] = alt_c
            res["vaf"] = (alt_c / depth) if (alt_c is not None and depth > 0) else None
            results.append(res)
            continue
        if alt_c is None:
            res["state"] = "unknown_from_vcf"
            res["note"] = "depth present but allele depths (AD) are not in the file; alt reads cannot be counted"
            results.append(res)
            continue
        res["ref_count"] = ref_c
        res["alt_count"] = alt_c
        res["vaf"] = (alt_c / depth) if depth > 0 else None
        res["state"] = classify(depth, alt_c, res["min_vaf"])
        results.append(res)
    return results, info


# ---------------------------------------------------------------------------
# Public entry point
# ---------------------------------------------------------------------------

def _prepare_sites(sites):
    """Validate each site on its own. Returns (slots, valid_sites).

    slots has one entry per input site, in input order: ("ok", index into valid_sites) or
    ("bad", result_row). One bad site never stops the others from being genotyped.
    """
    slots = []
    valid = []
    for raw in sites:
        try:
            norm = normalize_site(raw)
        except ValueError as exc:
            slots.append(("bad", _unusable_site_result(raw, exc)))
            continue
        slots.append(("ok", len(valid)))
        valid.append(norm)
    return slots, valid


def _assemble(slots, results):
    return [val if kind == "bad" else results[val] for kind, val in slots]


def genotype_sites(input_path, sites, ref_fasta=None, sample=None):
    """Genotype `sites` in the file at `input_path`.

    sites: iterable of dicts (chrom, pos [1-based], ref, alt, optional site_id, group,
           clonality) or (chrom, pos, ref, alt) tuples. A site that cannot be validated is
           returned as state `error` with a note; it does not raise.
    ref_fasta: GRCm39 FASTA. Required for CRAM. Optional for BAM (enables base checks).
    sample: VCF sample name. Required when the VCF has more than one sample.

    Never raises for input problems. Returns a dict; `input_error` is None on success.
    With an input_error the verdict must be "input unusable". Contig mismatch is the one
    case that still lists per-site results (all contig_absent) so the UI can show them.
    """
    started = time.perf_counter()
    slots, norm_sites = _prepare_sites(list(sites))
    path = Path(str(input_path)).expanduser()
    try:
        config.validate()
    except config.ConfigError as exc:
        # A bad MC38ID_* threshold must never produce a genotype under a different threshold.
        return {
            "input": {"path": str(path), "format": None, "extension_note": None, "sample": sample},
            "input_error": {"code": "config_invalid", "message": str(exc)},
            "vcf": None,
            "sites": [],
            "n_sites": len(slots),
            "n_unusable_sites": sum(1 for kind, _ in slots if kind == "bad"),
            "elapsed_s": round(time.perf_counter() - started, 3),
        }
    out = {
        "input": {"path": str(path), "format": None, "extension_note": None, "sample": sample},
        "input_error": None,
        "vcf": None,
        "sites": [],
        "n_sites": len(slots),
        "n_unusable_sites": sum(1 for kind, _ in slots if kind == "bad"),
        "elapsed_s": None,
    }
    try:
        fmt = detect_format(path)
        out["input"]["format"] = fmt
        out["input"]["extension_note"] = _extension_note(path, fmt)
        if fmt in ("bam", "cram"):
            ref_path = _resolve_reference(ref_fasta, fmt)
            results, info = _genotype_alignment(path, fmt, norm_sites, ref_path)
        else:
            results, info = _genotype_vcf(path, norm_sites, sample)
    except GenotypeError as exc:
        out["input_error"] = {"code": exc.code, "message": exc.message}
        if exc.code == "contig_mismatch":
            out["sites"] = _assemble(slots, [_contig_absent_result(s) for s in norm_sites])
        out["elapsed_s"] = round(time.perf_counter() - started, 3)
        return out
    except (OSError, ValueError) as exc:
        out["input_error"] = {"code": "unreadable", "message": f"Could not read {path.name}: {exc}"}
        out["elapsed_s"] = round(time.perf_counter() - started, 3)
        return out

    out["input"].update({k: v for k, v in info.items() if k != "vcf"})
    out["vcf"] = info.get("vcf")
    assembled = _assemble(slots, results)
    for res in assembled:
        _set_absence(res)
    out["sites"] = assembled
    out["elapsed_s"] = round(time.perf_counter() - started, 3)
    return out


def _contig_absent_result(site):
    res = _new_result(site)
    res["state"] = "contig_absent"
    res["note"] = f"contig {site['chrom']} is not in this file under any name tried"
    return res
