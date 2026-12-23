"""Command-line entry point: python -m mc38id.cli  (run from the mc38id/ app directory).

Owner: forge-backend.

  python -m mc38id.cli report <input> [--ref FASTA] [--sample NAME] [--json] [--markers PATH]
  python -m mc38id.cli status [--json]

The CLI works without the web server. It calls the same api.build_report() as /api/check,
so --json prints exactly the structure the API returns.

Exit codes:
  0  the run succeeded. A call and a refusal both exit 0: refusing is a correct answer.
  1  a genuine error: no such file, unreadable or unusable input, panels missing, bad marker table.
  2  usage error (argparse).
"""

from __future__ import annotations

import argparse
import json
import sys
import textwrap
from pathlib import Path

from . import api, call, config, genotype

EXIT_OK = 0
EXIT_ERROR = 1

DASH = "\u2014"  # em dash: the text for "not measured", never a zero


# ---------------------------------------------------------------------------
# Small formatting helpers
# ---------------------------------------------------------------------------

def _text(value):
    return DASH if value is None or value == "" else str(value)


def _frac(value, digits=2):
    return DASH if value is None else f"{value:.{digits}f}"


def _vaf(marker):
    """VAF text. An unmeasured site shows an em dash, never 0.000."""
    if not marker.get("depth") or marker.get("state") == "not_covered" or marker.get("vaf") is None:
        return DASH
    return f"{marker['vaf']:.3f}"


def _table(headers, rows):
    widths = [len(h) for h in headers]
    for row in rows:
        widths = [max(w, len(c)) for w, c in zip(widths, row)]
    lines = ["  ".join(h.ljust(w) for h, w in zip(headers, widths)).rstrip()]
    lines.append("  ".join("-" * w for w in widths))
    for row in rows:
        lines.append("  ".join(c.ljust(w) for c, w in zip(row, widths)).rstrip())
    return lines


def _wrap(label, text, width=92):
    indent = " " * (len(label) + 1)
    return textwrap.fill(text, width=width, initial_indent=label + " ", subsequent_indent=indent)


# ---------------------------------------------------------------------------
# Per-site reading: states are worded differently on purpose
# ---------------------------------------------------------------------------

def _reading(m):
    state = m.get("state")
    depth = m.get("depth")
    alt = m.get("alt_count")
    if state == "absent":
        min_vaf = m.get("min_vaf") if m.get("min_vaf") is not None else config.MIN_VAF
        strength = m.get("absence_strength")
        if strength is None:  # not recorded on this row: decide from depth and the calling VAF
            strength = genotype.absence_strength(depth or 0, min_vaf)
        if strength == "strong":
            return f"0 alt reads at {depth}x: strong evidence of absence"
        miss = genotype.miss_probability(depth or 0, min_vaf)
        return (f"0 alt reads at {depth}x: does not exclude a low-frequency variant (at VAF {min_vaf:.2f} "
                f"this depth would miss it {miss:.0%} of the time)")
    if state == "not_covered":
        return f"depth {_text(depth)}: not covered, no evidence either way"
    if state == "present":
        return f"{alt} alt reads at {depth}x: present"
    if state == "trace":
        return f"{alt} alt reads at {depth}x: alt reads seen but below the calling threshold"
    if state == "contig_absent":
        return "contig not in this file, so not tested (this is not zero coverage)"
    if state == "unknown_from_vcf":
        return "cannot be decided from this VCF: " + (m.get("note") or "no per-site record")
    if state == "error":
        return "could not be genotyped: " + (m.get("note") or "reason not recorded")
    return f"state {_text(state)}"


# ---------------------------------------------------------------------------
# Human-readable report
# ---------------------------------------------------------------------------

def format_report(report):
    """Return the human-readable report as a list of lines."""
    decision = report["decision"]
    verdict = report["verdict"]
    inp = report.get("input") or {}
    out = []

    out.append("mc38id lineage check")
    out.append(f"Input:           {_text(inp.get('path'))}")
    out.append(f"Format:          {_text(inp.get('format'))}"
               + (f" ({inp['extension_note']})" if inp.get("extension_note") else ""))
    if inp.get("sample"):
        out.append(f"VCF sample:      {inp['sample']}")
    out.append(f"Reference file:  {_text(inp.get('reference'))}")
    out.append(f"Reference check: {_text(inp.get('reference_check'))}")
    out.append(f"Elapsed:         {_text(report.get('elapsed_s'))} s")
    out.append("")

    if report.get("input_error"):
        err = report["input_error"]
        out.append(f"INPUT ERROR ({err.get('code')}): {err.get('message')}")
        out.append("")

    if verdict["called"]:
        out.append(f"Verdict:    called pilot group {verdict['group']}")
        out.append(f"Confidence: {verdict['confidence']}")
    else:
        out.append("Verdict:    no call (refused)")
        out.append("Confidence: not applicable, no call was made")
    rule = decision["rule"]
    out.append(f"Rule:       {rule['id']} (rule {rule['number']} of {len(call.RULES)})")
    out.append(_wrap("Reason:    ", verdict.get("reason") or "No reason was given."))
    out.append("")

    out.append("Trp53 markers")
    marker_rows = []
    for m in report.get("markers", []):
        name = " ".join(x for x in (m.get("gene"), m.get("protein_change")) if x) or _text(m.get("site_id"))
        coord = f"{m.get('chrom')}:{m.get('pos')} {m.get('ref')}>{m.get('alt')}"
        clonality = m.get("clonality") or ""
        marker_rows.append([
            f"{name} ({clonality})", coord, _text(m.get("group")),
            _text(m.get("depth")), _text(m.get("ref_count")), _text(m.get("alt_count")),
            _vaf(m), _text(m.get("state")), _reading(m),
        ])
    if marker_rows:
        out.extend(_table(
            ["Marker", "Coordinate", "Group", "Depth", "Ref reads", "Alt reads", "VAF", "State", "Reading"],
            marker_rows,
        ))
    else:
        out.append("  (no marker rows)")
    out.append("")

    totals = report.get("totals") or {}
    out.append("Panels (exclusive pilot panels)")
    out.append(
        f"Panel sites covered at depth >= {config.MIN_DEPTH}: "
        f"{_text(totals.get('n_panel_covered'))} of {_text(totals.get('n_panel_sites'))} "
        f"({_frac(totals.get('panel_covered_fraction'), 3)})"
    )
    vcf_kind = (report.get("vcf") or {}).get("kind")
    panel_rows = []
    for p in report.get("panels", []):
        panel_rows.append([
            _text(p.get("group")), _text(p.get("n_sites")), _text(p.get("n_covered")),
            _text(p.get("n_carried")), _frac(p.get("fraction_carried")), _frac(p.get("fraction_of_all")),
            _frac(p.get("jaccard"), 3),
        ])
    if panel_rows:
        out.extend(_table(
            ["Group", "Sites", "Covered", "Carried", "Fraction carried", "Carried of all sites",
             "Jaccard (this pilot's panel sites only)"],
            panel_rows,
        ))
    if vcf_kind == "variants_only":
        out.append(
            "Variants-only VCF: a site with no record is unknown, not reference. Fractions here are carried "
            "sites over ALL panel sites (\u2014 means not applicable: 'fraction carried' over records is ~1 by "
            "construction). Weaker evidence than read counts; confidence is capped at moderate."
        )
    unusable = report.get("panel_sites_unusable") or 0
    if unusable:
        out.append(f"Panel sites that could not be used (counted as unresolved, not as absent): {unusable}")
    out.append("Jaccard is restricted to this pilot's panel sites covered by this file. It is NOT genome-wide.")
    out.append("Jaccard equals fraction carried unless the file also carries covered sites of another group; "
               "a gap between them is a sign of mixed content.")
    out.append("")

    out.append("Caveats")
    for i, caveat in enumerate(report.get("caveats", []), 1):
        out.append(textwrap.fill(caveat, width=92, initial_indent=f"  {i}. ",
                                 subsequent_indent=" " * (len(str(i)) + 5)))
    return out


# ---------------------------------------------------------------------------
# Status
# ---------------------------------------------------------------------------

def format_status(payload):
    out = ["mc38id status", ""]
    config_info = payload.get("config") or {}
    if config_info and not config_info.get("valid", True):
        out.append("Configuration: INVALID")
        for problem in config_info.get("problems") or []:
            out.append(f"  {problem}")
        out.append("")
    out.append("Inputs")
    rows = []
    for name, info in (payload.get("inputs") or {}).items():
        rows.append([
            name,
            "present" if info.get("exists") else "missing",
            _text(info.get("path")),
            _text(info.get("size")),
        ])
    out.extend(_table(["Input", "State", "Path", "Size (bytes)"], rows))
    out.append("")

    panels_info = payload.get("panels") or {}
    if not panels_info.get("available"):
        out.append("Panels: not available")
        out.append(_wrap("Reason:", panels_info.get("error") or "No reason was given."))
        return out

    vcf = panels_info.get("vcf") or {}
    out.append("Panels: available")
    out.append(f"Source VCF:      {_text(vcf.get('path'))}")
    out.append(f"Groups file:     {_text(panels_info.get('groups_tsv'))}")
    out.append(f"Source samples:  {_text(panels_info.get('source_sample_count'))}")
    out.append(f"Sites in VCF:    {_text(panels_info.get('all_sites'))}")
    out.append(f"From cache:      {'yes' if panels_info.get('from_cache') else 'no'}")
    group_sizes = panels_info.get("group_sizes") or {}
    rows = []
    for g in call.GROUPS:
        size = group_sizes.get(g) or {}
        rows.append([
            g, _text(len(size.get("members") or [])), _text(size.get("union_size")),
            _text(size.get("exclusive_size")),
        ])
    out.append("")
    out.extend(_table(["Group", "Members", "Union size", "Exclusive size"], rows))
    skipped = panels_info.get("skipped") or []
    out.append("")
    out.append(f"Skipped samples: {len(skipped)}")
    for s in skipped:
        out.append(f"  {s.get('sample')}: {s.get('kind')}: {s.get('reason')}")
    return out


# ---------------------------------------------------------------------------
# Commands
# ---------------------------------------------------------------------------

def _expand_user(raw):
    """Expand a leading ~ in a user-given path. Returns None for a ~user that this machine does not have."""
    try:
        return Path(raw).expanduser()
    except RuntimeError:  # Path.expanduser raises RuntimeError for an unknown ~user
        return None


def _cmd_report(args):
    path = _expand_user(args.input)
    if path is None:
        print(f"mc38id: no file at {args.input} (the ~user prefix names no user on this machine)", file=sys.stderr)
        return EXIT_ERROR
    if not path.is_file():
        print(f"mc38id: no file at {path}", file=sys.stderr)
        return EXIT_ERROR
    for label, raw in (("reference FASTA", args.ref), ("marker table", args.markers)):
        if raw is not None and _expand_user(raw) is None:
            print(f"mc38id: no {label} at {raw} (the ~user prefix names no user on this machine)", file=sys.stderr)
            return EXIT_ERROR
    report = api.build_report(path, ref=args.ref, sample=args.sample, marker_path=args.markers)
    if "error" in report:
        err = report["error"]
        print(f"mc38id: {err.get('code')}: {err.get('message')}", file=sys.stderr)
        return EXIT_ERROR
    if args.json:
        print(json.dumps(report, indent=2, default=str))
    else:
        print("\n".join(format_report(report)))
    return EXIT_ERROR if report.get("input_error") else EXIT_OK


def _cmd_status(args):
    payload = api.status_payload()
    if args.json:
        print(json.dumps(payload, indent=2, default=str))
    else:
        print("\n".join(format_status(payload)))
    config_ok = (payload.get("config") or {}).get("valid", True)
    return EXIT_OK if ((payload.get("panels") or {}).get("available") and config_ok) else EXIT_ERROR


def build_parser():
    parser = argparse.ArgumentParser(
        prog="python -m mc38id.cli",
        description="MC38 lineage checker. Run from the mc38id/ directory.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    rep = sub.add_parser("report", help="check one BAM, CRAM, BCF or VCF file")
    rep.add_argument("input", help="path to the file on this machine")
    rep.add_argument("--ref", metavar="FASTA",
                     help="GRCm39 reference FASTA (required for CRAM; default MC38ID_REF_FASTA)")
    rep.add_argument("--sample", metavar="NAME", help="VCF sample name, when the VCF has several samples")
    rep.add_argument("--json", action="store_true", help="print the full build_report structure as JSON")
    rep.add_argument("--markers", metavar="PATH", help="marker table (default data/marker_sites.tsv)")

    st = sub.add_parser("status", help="show input presence and derived panel sizes")
    st.add_argument("--json", action="store_true", help="print the status payload as JSON")
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        config.validate()
    except config.ConfigError as exc:
        print(f"mc38id: configuration error: {exc}", file=sys.stderr)
        return EXIT_ERROR
    try:
        if args.command == "report":
            return _cmd_report(args)
        return _cmd_status(args)
    except (OSError, ValueError) as exc:
        print(f"mc38id: {exc}", file=sys.stderr)
        return EXIT_ERROR


if __name__ == "__main__":
    sys.exit(main())
