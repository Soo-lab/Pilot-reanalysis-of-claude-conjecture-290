"""Per-group MC38 variant panels, derived at runtime from the somatic VCF and groups.tsv.

Derivation rule (verified against results/summary.md):
  1. A sample *carries* a site if its GT contains any non-reference allele.
  2. A group's union = sites carried by at least one member of that group.
  3. A group's exclusive panel = its union minus every site carried by either of the
     other two MC38 groups (A, B, C only) or by any outgroup sample.
  4. Outgroup = a sample whose label starts with "out_", or any of whose groups.tsv rows
     says "outgroup" (case and surrounding spaces ignored). Every row counts, including
     rows that conflict with each other. A sample whose status cannot be determined is
     treated as an outgroup: it is absent from groups.tsv, or one of its rows has a group
     label that is not A, B, C, unplaced or outgroup. Outgroups add no members and no
     unions, but their carriers are subtracted from every exclusive panel, so an
     undetermined sample can only make a panel smaller. unplaced samples are excluded
     from both sides and never subtract.
  5. Samples listed in groups.tsv but absent from the VCF are skipped with a warning.
     Samples in the VCF but absent from groups.tsv are treated as outgroups (status
     unknown) and reported with a warning.
  6. A sample listed twice in groups.tsv with different groups is reported as kind
     "conflict" in Panels.skipped (a warning). It is never a member. If rule 4 makes it an
     outgroup it still subtracts; otherwise it is skipped as before.

Nothing about the data is frozen into this file. Sites, samples and counts are read
from the VCF and groups.tsv on every build. The disk cache is keyed on the VCF
(path, size, mtime) and groups.tsv (path, size, mtime, content hash), and a cache
entry whose stored key does not match is ignored.

Owner: forge-data.
"""

from __future__ import annotations

import hashlib
import json
import logging
import os
import re
import tempfile
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path

from . import config

log = logging.getLogger("mc38id.panels")

RULE_VERSION = 3  # 3: undetermined or conflicting outgroup status subtracts; 2: outgroups subtract; 1: MC38-only
MC38_GROUPS = ("A", "B", "C")
EXCLUDED_GROUPS = ("unplaced", "outgroup")
KNOWN_NON_OUTGROUP_GROUPS = MC38_GROUPS + ("unplaced",)  # group labels that settle a sample as not an outgroup
OUTGROUP_LABEL = "outgroup"
OUTGROUP_PREFIX = "out_"
CACHE_FILE_NAME = "panels_cache.json"
SUMMARY_RELPATH = ("summary.md",)

# Skip kinds that are reported as warnings in the log. Other kinds are informational.
_WARN_KINDS = frozenset(
    {"absent_from_groups", "absent_from_vcf", "unknown_group", "conflict", "outgroup_unlisted"}
)


class _InputError(Exception):
    """A plain-English problem with an input file. Never shown as a traceback."""


@dataclass
class GroupPanel:
    group: str
    members: list = field(default_factory=list)
    union_size: int = 0
    exclusive_size: int = 0
    outgroup_removed: int = 0  # would-be exclusive sites that an outgroup also carries
    sites: list = field(default_factory=list)  # exclusive panel: (chrom, pos, ref, alt)


@dataclass
class Panels:
    available: bool
    error: str | None
    vcf_path: str
    vcf_size: int | None
    vcf_mtime: float | None
    groups_path: str
    groups_mtime: float | None
    source_sample_count: int = 0
    sample_groups: dict = field(default_factory=dict)  # sample -> "A"/"B"/"C" (members used)
    skipped: list = field(default_factory=list)  # dicts: sample, kind, reason
    groups: dict = field(default_factory=dict)  # "A"/"B"/"C" -> GroupPanel
    all_sites: list = field(default_factory=list)  # every site in the VCF, VCF order
    checks: list = field(default_factory=list)  # published-figure comparisons
    duplicate_sites: int = 0
    unusable_sites: int = 0
    outgroup_union_size: int = 0  # sites carried by at least one outgroup sample
    from_cache: bool = False
    cache_key: str | None = None

    def to_dict(self) -> dict:
        """JSON-serialisable form for the UI and the CLI."""
        return {
            "available": self.available,
            "error": self.error,
            "vcf": {
                "path": self.vcf_path,
                "size": self.vcf_size,
                "mtime": self.vcf_mtime,
                "mtime_iso": _iso(self.vcf_mtime),
            },
            "groups_tsv": {
                "path": self.groups_path,
                "mtime": self.groups_mtime,
                "mtime_iso": _iso(self.groups_mtime),
            },
            "source_sample_count": self.source_sample_count,
            "sample_groups": dict(self.sample_groups),
            "skipped": [dict(s) for s in self.skipped],
            "groups": {
                g: {
                    "group": gp.group,
                    "members": list(gp.members),
                    "union_size": gp.union_size,
                    "exclusive_size": gp.exclusive_size,
                    "outgroup_removed": gp.outgroup_removed,
                    "sites": [list(s) for s in gp.sites],
                }
                for g, gp in self.groups.items()
            },
            "outgroup_union_size": self.outgroup_union_size,
            "all_sites": [list(s) for s in self.all_sites],
            "checks": [dict(c) for c in self.checks],
            "duplicate_sites": self.duplicate_sites,
            "unusable_sites": self.unusable_sites,
            "from_cache": self.from_cache,
            "cache_key": self.cache_key,
        }


# --------------------------------------------------------------------------
# Pure computation (no I/O): unit-testable with synthetic inputs.
# --------------------------------------------------------------------------

def compute_panels(samples, site_rows, membership, outgroups=None):
    """Apply the derivation rule.

    samples:    VCF sample names in header order (used only for member ordering).
    site_rows:  iterable of (chrom, pos, ref, alt, carriers) in VCF order, where
                carriers is an iterable of sample names whose GT has a non-ref allele.
    membership: {sample: group} for samples that take part (A, B, C only).
    outgroups:  sample names that are outgroups. Defaults to every sample whose label
                starts with "out_". Their carriers never add members or unions, but a
                site they carry is removed from every exclusive panel.

    Returns (all_sites, duplicate_count, groups, outgroup_union_size). groups maps each
    MC38 group to a dict with members, union_size, exclusive_size, outgroup_removed and
    sites. outgroup_removed counts the sites that would be exclusive to the group
    without the outgroups. outgroup_union_size counts the sites carried by any outgroup.
    """
    if outgroups is None:
        outgroup_set = {s for s in samples if s.startswith(OUTGROUP_PREFIX)}
    else:
        outgroup_set = set(outgroups)

    carriers_by_key: dict = {}  # (chrom,pos,ref,alt) -> set of carrier samples
    duplicates = 0
    for chrom, pos, ref, alt, carriers in site_rows:
        key = (chrom, int(pos), ref, alt)
        if key in carriers_by_key:
            duplicates += 1
            carriers_by_key[key].update(carriers)
        else:
            carriers_by_key[key] = set(carriers)

    members = {g: [s for s in samples if membership.get(s) == g] for g in MC38_GROUPS}
    union = {g: [] for g in MC38_GROUPS}
    exclusive = {g: [] for g in MC38_GROUPS}
    removed = {g: [] for g in MC38_GROUPS}
    outgroup_union = 0

    for key, carriers in carriers_by_key.items():
        carrying = {membership[s] for s in carriers if s in membership}
        hit_outgroup = any(s in outgroup_set for s in carriers)
        if hit_outgroup:
            outgroup_union += 1
        for g in MC38_GROUPS:
            if g not in carrying:
                continue
            union[g].append(key)
            others = [o for o in MC38_GROUPS if o != g]
            if any(o in carrying for o in others):
                continue
            if hit_outgroup:
                removed[g].append(key)
            else:
                exclusive[g].append(key)

    groups = {
        g: {
            "members": members[g],
            "union_size": len(union[g]),
            "exclusive_size": len(exclusive[g]),
            "outgroup_removed": len(removed[g]),
            "sites": exclusive[g],
        }
        for g in MC38_GROUPS
    }
    return list(carriers_by_key.keys()), duplicates, groups, outgroup_union


def _row_groups(sample, groups_map, conflicts):
    """Every group label groups.tsv gives a sample: [] if unlisted, all distinct labels if conflicting."""
    if sample in conflicts:
        return list(conflicts[sample])
    if sample in groups_map:
        return [groups_map[sample]]
    return []


def _is_outgroup_label(group):
    return group.strip().lower() == OUTGROUP_LABEL


def _outgroup_verdict(sample, groups_map, conflicts):
    """Decide whether a VCF sample is an outgroup. Returns (is_outgroup, why).

    Every groups.tsv row for the sample counts, including rows that conflict and so drop the
    sample from membership, so a conflicting row can never remove an outgroup. A status that
    cannot be determined counts as outgroup. An outgroup adds no members and no unions, and
    only shrinks exclusive panels, so the conservative reading can make a panel too small but
    never too large. A sample is decided as not an outgroup only when every row is A, B, C or
    unplaced.
    """
    if sample.startswith(OUTGROUP_PREFIX):
        return True, "out_ label"
    rows = _row_groups(sample, groups_map, conflicts)
    if not rows:
        return True, "not listed in groups.tsv, so its status is unknown"
    if any(_is_outgroup_label(g) for g in rows):
        return True, "groups.tsv lists it as outgroup"
    unknown = [g for g in rows if g not in KNOWN_NON_OUTGROUP_GROUPS]
    if unknown:
        return True, f"groups.tsv label {unknown[0]!r} is not recognised, so its status is unknown"
    return False, None


def classify_samples(vcf_samples, groups_map, conflicts=None):
    """Decide which VCF samples feed the panels and record every skip with a reason.

    groups_map: {sample_label: group_string} for labels with one unambiguous group.
    conflicts:  {sample_label: [group_strings]} for labels listed with more than one group.
                These are never members. Their outgroup status comes from _outgroup_verdict.
    Returns (membership, skipped). Every conflict is recorded with kind "conflict" (a warning).
    """
    conflicts = conflicts or {}
    membership: dict = {}
    skipped: list = []
    vcf_set = set(vcf_samples)

    for s in vcf_samples:
        rows = _row_groups(s, groups_map, conflicts)
        is_out, _ = _outgroup_verdict(s, groups_map, conflicts)
        if s in conflicts:
            if is_out:
                reason = (f"listed twice in groups.tsv with groups {_quote_all(rows)}; treated as "
                          "outgroup (subtracted from every exclusive panel) and not as a member")
            else:
                reason = f"listed twice in groups.tsv with groups {_quote_all(rows)}; skipped"
            skipped.append({"sample": s, "kind": "conflict", "reason": reason})
            continue
        if s.startswith(OUTGROUP_PREFIX):
            if not rows:
                skipped.append({
                    "sample": s, "kind": "outgroup_unlisted",
                    "reason": "out_ label not listed in groups.tsv; treated as outgroup and excluded",
                })
            elif _is_outgroup_label(rows[0]):
                skipped.append({
                    "sample": s, "kind": "outgroup",
                    "reason": "outgroup (out_ label); excluded from MC38 panels",
                })
            else:
                skipped.append({
                    "sample": s, "kind": "conflict",
                    "reason": f"label starts with out_ but groups.tsv lists it as {rows[0]!r}; "
                              "treated as outgroup",
                })
            continue
        if not rows:
            skipped.append({
                "sample": s, "kind": "absent_from_groups",
                "reason": "present in the VCF but not listed in groups.tsv; treated as outgroup "
                          "(status unknown) and excluded from MC38 panels",
            })
            continue
        listed = rows[0]
        if is_out:
            if _is_outgroup_label(listed):
                skipped.append({
                    "sample": s, "kind": "excluded",
                    "reason": f"listed as {listed!r} in groups.tsv; excluded from MC38 panels",
                })
            else:
                skipped.append({
                    "sample": s, "kind": "unknown_group",
                    "reason": f"group label {listed!r} is not A, B, C, unplaced or outgroup; "
                              "treated as outgroup (status unknown) and excluded from MC38 panels",
                })
            continue
        if listed in MC38_GROUPS:
            membership[s] = listed
        else:
            skipped.append({
                "sample": s, "kind": "excluded",
                "reason": f"listed as {listed!r} in groups.tsv; excluded from MC38 panels",
            })

    for label, labels in conflicts.items():
        if label not in vcf_set:
            skipped.append({
                "sample": label, "kind": "conflict",
                "reason": f"listed twice in groups.tsv with groups {_quote_all(labels)}; "
                          "not present in the VCF, so no effect",
            })
    for label in groups_map:
        if label not in vcf_set:
            skipped.append({
                "sample": label, "kind": "absent_from_vcf",
                "reason": "listed in groups.tsv but not present in the VCF; skipped",
            })
    return membership, skipped


def outgroup_samples(vcf_samples, groups_map, conflicts=None):
    """VCF samples that act as outgroups. The rule is in _outgroup_verdict."""
    conflicts = conflicts or {}
    return [s for s in vcf_samples if _outgroup_verdict(s, groups_map, conflicts)[0]]


def _quote_all(labels):
    return ", ".join(repr(x) for x in labels)


# --------------------------------------------------------------------------
# Input readers
# --------------------------------------------------------------------------

def _resolve(path) -> Path:
    return Path(path).expanduser().resolve()


def _iso(mtime):
    if mtime is None:
        return None
    return datetime.fromtimestamp(mtime).astimezone().isoformat(timespec="seconds")


def _read_groups(path: Path):
    """Return ({label: group}, {label: [groups]}) from groups.tsv.

    The second dict holds labels listed with more than one distinct group. They are removed
    from the first (they cannot be placed safely) but still count for outgroup status.
    """
    try:
        raw = path.read_text(encoding="utf-8")
    except OSError as exc:
        raise _InputError(f"The sample group file {path} could not be read ({exc.strerror or exc}).")
    lines = [ln for ln in raw.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
    if not lines:
        raise _InputError(f"The sample group file {path} is empty.")
    header = lines[0].split("\t")
    try:
        i_label = header.index("sample_label")
        i_group = header.index("group")
    except ValueError:
        raise _InputError(
            f"The sample group file {path} must have 'sample_label' and 'group' columns."
        )
    seen: dict = {}  # label -> distinct group strings, in file order
    for ln in lines[1:]:
        cells = ln.split("\t")
        if len(cells) <= max(i_label, i_group):
            raise _InputError(f"The sample group file {path} has a short row: {ln!r}.")
        label, group = cells[i_label].strip(), cells[i_group].strip()
        if not label:
            continue
        distinct = seen.setdefault(label, [])
        if group not in distinct:
            distinct.append(group)
    mapping = {label: groups[0] for label, groups in seen.items() if len(groups) == 1}
    conflicts = {label: groups for label, groups in seen.items() if len(groups) > 1}
    return mapping, conflicts


def _read_vcf(path: Path):
    """Return (sample_names, site_rows, unusable_count) from a VCF/BCF via pysam."""
    try:
        import pysam
    except ImportError as exc:  # pragma: no cover - environment problem
        raise _InputError(f"pysam is not importable, so the VCF cannot be read ({exc}).")
    try:
        vf = pysam.VariantFile(str(path))
    except (OSError, ValueError) as exc:
        raise _InputError(f"The variant file {path} could not be opened as a VCF ({exc}).")
    rows = []
    unusable = 0
    try:
        samples = list(vf.header.samples)
        for rec in vf:
            if not rec.alts:
                unusable += 1
                continue
            carriers = []
            for s in samples:
                try:
                    gt = rec.samples[s]["GT"]
                except (KeyError, ValueError):
                    gt = None
                if gt and any(a is not None and a > 0 for a in gt):
                    carriers.append(s)
            rows.append((rec.chrom, int(rec.pos), rec.ref, ",".join(rec.alts), carriers))
    except (OSError, ValueError) as exc:
        raise _InputError(f"The variant file {path} could not be read past its header ({exc}).")
    finally:
        vf.close()
    return samples, rows, unusable


# --------------------------------------------------------------------------
# Published-figure check (reads results/summary.md at runtime; never hard-coded)
# --------------------------------------------------------------------------

_SUMMARY_ROW = re.compile(r"^\|\s*\*\*([ABC])\b.*?(\d+)\s*/\s*(\d+)\s*\(\d")


def _published_counts():
    """Return {group: (union, exclusive)} parsed from results/summary.md, or {}."""
    path = config.RESULTS_DIR.joinpath(*SUMMARY_RELPATH)
    try:
        text = path.read_text(encoding="utf-8")
    except OSError:
        log.info("No published reference found at %s; skipping the published-figure check.", path)
        return {}
    found = {}
    for line in text.splitlines():
        m = _SUMMARY_ROW.match(line)
        if m:
            exclusive, union = int(m.group(2)), int(m.group(3))
            found.setdefault(m.group(1), (union, exclusive))
    return found


def _run_checks(groups):
    published = _published_counts()
    checks = []
    for g in MC38_GROUPS:
        if g not in published:
            continue
        pub_union, pub_excl = published[g]
        got = groups[g]
        match = got["union_size"] == pub_union and got["exclusive_size"] == pub_excl
        checks.append({
            "group": g,
            "union": got["union_size"],
            "exclusive": got["exclusive_size"],
            "published_union": pub_union,
            "published_exclusive": pub_excl,
            "match": match,
        })
        if not match:
            log.warning(
                "Group %s panel differs from the published figures: derived union %d / exclusive %d, "
                "published union %d / exclusive %d. The VCF may have been regenerated; this is not an error.",
                g, got["union_size"], got["exclusive_size"], pub_union, pub_excl,
            )
    return checks


# --------------------------------------------------------------------------
# Cache
# --------------------------------------------------------------------------

def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _cache_key(vcf: Path, groups: Path) -> str:
    vst = os.stat(vcf)
    gst = os.stat(groups)
    ident = {
        "rule": RULE_VERSION,
        "vcf": {"path": str(vcf), "size": vst.st_size, "mtime_ns": vst.st_mtime_ns},
        "groups": {
            "path": str(groups),
            "size": gst.st_size,
            "mtime_ns": gst.st_mtime_ns,
            "sha256": _sha256_file(groups),
        },
    }
    return hashlib.sha256(json.dumps(ident, sort_keys=True).encode("utf-8")).hexdigest()


def _cache_path() -> Path:
    return Path(config.CACHE_DIR) / CACHE_FILE_NAME


def _load_cache(key: str):
    path = _cache_path()
    try:
        with open(path, encoding="utf-8") as fh:
            payload = json.load(fh)
    except (OSError, ValueError):
        return None
    if not isinstance(payload, dict) or payload.get("key") != key:
        return None  # key mismatch: the cache is not the source of truth
    core = payload.get("core")
    if not isinstance(core, dict):
        return None
    return core


def _save_cache(key: str, core: dict) -> None:
    path = _cache_path()
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        fd, tmp = tempfile.mkstemp(dir=str(path.parent), prefix=".panels-", suffix=".tmp")
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump({"key": key, "core": core}, fh)
        os.replace(tmp, path)
    except OSError as exc:
        log.warning("Could not write the panel cache to %s (%s); continuing without it.", path, exc)


# --------------------------------------------------------------------------
# Build
# --------------------------------------------------------------------------

def _build_core(vcf: Path, groups_path: Path) -> dict:
    groups_map, conflicts = _read_groups(groups_path)
    vcf_samples, site_rows, unusable = _read_vcf(vcf)
    membership, skipped = classify_samples(vcf_samples, groups_map, conflicts)
    if not membership:
        raise _InputError(
            "None of the A, B or C samples listed in groups.tsv were found in the VCF, "
            "so no group panel can be derived."
        )
    outgroups = outgroup_samples(vcf_samples, groups_map, conflicts)
    all_sites, duplicates, groups, outgroup_union = compute_panels(
        vcf_samples, site_rows, membership, outgroups=outgroups)
    return {
        "source_sample_count": len(vcf_samples),
        "sample_groups": membership,
        "skipped": skipped,
        "groups": {
            g: {
                "members": gp["members"],
                "union_size": gp["union_size"],
                "exclusive_size": gp["exclusive_size"],
                "outgroup_removed": gp["outgroup_removed"],
                "sites": [list(s) for s in gp["sites"]],
            }
            for g, gp in groups.items()
        },
        "outgroup_union_size": outgroup_union,
        "all_sites": [list(s) for s in all_sites],
        "duplicate_sites": duplicates,
        "unusable_sites": unusable,
    }


def _unavailable(vcf, groups, message) -> Panels:
    vst = _safe_stat(vcf)
    gst = _safe_stat(groups)
    log.info("Panels not available: %s", message)
    return Panels(
        available=False,
        error=message,
        vcf_path=str(vcf),
        vcf_size=vst.st_size if vst else None,
        vcf_mtime=vst.st_mtime if vst else None,
        groups_path=str(groups),
        groups_mtime=gst.st_mtime if gst else None,
    )


def _safe_stat(path: Path):
    try:
        return os.stat(path)
    except OSError:
        return None


def _panels_from_core(core, vcf, groups, key, from_cache) -> Panels:
    group_panels = {
        g: GroupPanel(
            group=g,
            members=list(gp["members"]),
            union_size=int(gp["union_size"]),
            exclusive_size=int(gp["exclusive_size"]),
            outgroup_removed=int(gp["outgroup_removed"]),
            sites=[tuple(s) for s in gp["sites"]],
        )
        for g, gp in core["groups"].items()
    }
    vst = os.stat(vcf)
    gst = os.stat(groups)
    return Panels(
        available=True,
        error=None,
        vcf_path=str(vcf),
        vcf_size=vst.st_size,
        vcf_mtime=vst.st_mtime,
        groups_path=str(groups),
        groups_mtime=gst.st_mtime,
        source_sample_count=int(core["source_sample_count"]),
        sample_groups=dict(core["sample_groups"]),
        skipped=[dict(s) for s in core["skipped"]],
        groups=group_panels,
        all_sites=[tuple(s) for s in core["all_sites"]],
        duplicate_sites=int(core["duplicate_sites"]),
        unusable_sites=int(core["unusable_sites"]),
        outgroup_union_size=int(core["outgroup_union_size"]),
        from_cache=from_cache,
        cache_key=key,
    )


def derive_panels(vcf_path=None, groups_path=None, use_cache: bool = True) -> Panels:
    """Derive the A/B/C exclusive panels and all sites from the VCF and groups.tsv.

    vcf_path defaults to config.VARIANTS_VCF (env MC38ID_VCF).
    groups_path defaults to <app>/data/groups.tsv.

    Never raises for missing or unreadable inputs. Returns Panels with available=False
    and a plain-English error instead.
    """
    vcf = _resolve(vcf_path if vcf_path is not None else config.VARIANTS_VCF)
    groups = _resolve(groups_path if groups_path is not None else Path(config.APP_DATA_DIR) / "groups.tsv")

    if not vcf.is_file():
        return _unavailable(
            vcf, groups,
            f"The somatic variant file is not present at {vcf}. Regenerate it with the "
            "variant-calling pipeline, or set MC38ID_VCF to a copy.",
        )
    if not groups.is_file():
        return _unavailable(
            vcf, groups,
            f"The sample group file is not present at {groups}. It should live in mc38id/data/.",
        )

    try:
        key = _cache_key(vcf, groups)
    except OSError as exc:
        return _unavailable(vcf, groups, f"Could not read the input files ({exc.strerror or exc}).")

    core = _load_cache(key) if use_cache else None
    from_cache = core is not None
    if core is None:
        try:
            core = _build_core(vcf, groups)
        except _InputError as exc:
            return _unavailable(vcf, groups, str(exc))
        if use_cache:
            _save_cache(key, core)

    for item in core["skipped"]:
        if item["kind"] in _WARN_KINDS:
            log.warning("Skipped sample %s: %s", item["sample"], item["reason"])
        else:
            log.info("Excluded sample %s: %s", item["sample"], item["reason"])

    panels = _panels_from_core(core, vcf, groups, key, from_cache)
    panels.checks = _run_checks(
        {g: {"union_size": gp.union_size, "exclusive_size": gp.exclusive_size}
         for g, gp in panels.groups.items()}
    )
    log.info(
        "Derived panels from %d VCF samples (%s): %s",
        panels.source_sample_count, "cache" if from_cache else "fresh build",
        ", ".join(f"{g} {gp.exclusive_size}/{gp.union_size}" for g, gp in panels.groups.items()),
    )
    return panels


# Compatibility name from the team stub.
load_panels = derive_panels
