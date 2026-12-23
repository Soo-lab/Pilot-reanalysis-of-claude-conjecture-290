#!/usr/bin/env python3
"""Genotype CRAMs against the MC38 panels and print one row per sample.

Owner: forge-backend.

Usage (from the mc38id/ directory):
    python scripts/calibrate.py                          # every CRAM in data/cram, markers-only
    python scripts/calibrate.py --runs SRR13594944,SRR8558688
    python scripts/calibrate.py --runs SRR13594944 --full

--markers-only (default): genotypes the three Trp53 marker sites only. Fast (seconds per CRAM).
    Panel fractions need the whole panel, so they show "not run" and no lineage verdict is made.
    The verdict column gives the marker reading only and is labelled "markers only".
--full: genotypes every exclusive panel site and runs api.build_report(), the same path as
    /api/check and the CLI. Measured at 27 to 39 seconds per CRAM across six CRAMs; the time depends on the machine.

Reads only. Writes nothing; the panel cache may be refreshed under mc38id/cache/.
Exit code 0 when every selected run genotyped, 1 when any run had an input error.
"""

import argparse
import sys
import time
from pathlib import Path

APP_DIR = Path(__file__).resolve().parents[1]  # .../mc38id (holds the mc38id package)
if str(APP_DIR) not in sys.path:
    sys.path.insert(0, str(APP_DIR))

from mc38id import api, call, config, genotype

DASH = "\u2014"
EXIT_OK = 0
EXIT_INPUT_ERROR = 1


def _select_crams(cram_dir, runs):
    """Return the CRAM paths to process. Raises SystemExit on an unknown run name."""
    available = sorted(p for p in Path(cram_dir).glob("*.cram") if p.is_file())
    if runs is None:
        return available
    by_run = {p.stem: p for p in available}
    unknown = [r for r in runs if r not in by_run]
    if unknown:
        raise SystemExit(
            f"calibrate: no CRAM for run(s) {', '.join(unknown)} in {cram_dir}. "
            f"Available: {', '.join(by_run) or 'none'}"
        )
    return [by_run[r] for r in runs]


def _vaf_text(m):
    if not m.get("depth") or m.get("vaf") is None:
        return DASH
    return f"{m['vaf']:.3f}"


def _marker_cell(m):
    depth = DASH if m.get("depth") is None else str(m["depth"])
    return f"{m.get('state')} {_vaf_text(m)} d={depth}"


def _marker_reading(marker_rows):
    """Marker-only reading. Two present markers are reported as a conflict, never resolved.

    A trace marker (alt reads seen, below the calling threshold) is named, never reported as absent.
    """
    present = [m for m in marker_rows if m.get("state") == "present"]
    if len(present) >= 2:
        return "markers only: conflict, " + " + ".join(f"group {m.get('group')}" for m in present) + " present (not picked)"
    if len(present) == 1:
        return f"markers only: marker group {present[0].get('group')} present (panel not scored)"
    parts = []
    traces = [m for m in marker_rows if m.get("state") == "trace"]
    if traces:
        parts.append("trace in " + ", ".join(
            f"group {m.get('group')} ({m.get('alt_count')} alt reads at depth {m.get('depth')}, below the calling threshold)"
            for m in traces))
    not_covered = [m for m in marker_rows if m.get("state") not in genotype.COVERED_STATES]
    if not_covered:
        parts.append(f"{len(not_covered)} of {len(marker_rows)} not covered or unresolved")
    if not parts:
        parts.append("all covered markers absent")
    return "markers only: no marker present; " + "; ".join(parts) + " (panel not scored)"


def _run_markers_only(path, ref, markers):
    gen = genotype.genotype_sites(path, markers, ref_fasta=ref)
    rows = [s for s in gen["sites"] if s.get("site_id")]
    if gen["input_error"]:
        verdict = f"INPUT ERROR {gen['input_error']['code']}"
        error = gen["input_error"]
    else:
        verdict = _marker_reading(rows)
        error = None
    return {
        "markers": rows,
        "panels": None,
        "verdict": verdict,
        "error": error,
        "elapsed_s": gen["elapsed_s"],
    }


def _run_full(path, ref):
    report = api.build_report(path, ref=ref)
    if "error" in report:
        return {
            "markers": [], "panels": None,
            "verdict": f"ERROR {report['error'].get('code')}",
            "error": report["error"],
            "elapsed_s": None,
        }
    if report["input_error"]:
        verdict = f"INPUT ERROR {report['input_error']['code']}"
    elif report["verdict"]["called"]:
        verdict = f"CALL {report['verdict']['group']} ({report['verdict']['confidence']})"
    else:
        verdict = f"REFUSE {report['verdict']['rule']}"
    return {
        "markers": report["markers"],
        "panels": report["panels"],
        "verdict": verdict,
        "error": report["input_error"],
        "elapsed_s": report["elapsed_s"],
    }


def _table(headers, rows):
    widths = [len(h) for h in headers]
    for row in rows:
        widths = [max(w, len(c)) for w, c in zip(widths, row)]
    lines = ["  ".join(h.ljust(w) for h, w in zip(headers, widths)).rstrip()]
    lines.append("  ".join("-" * w for w in widths))
    for row in rows:
        lines.append("  ".join(c.ljust(w) for c, w in zip(row, widths)).rstrip())
    return lines


def main(argv=None):
    parser = argparse.ArgumentParser(description="Genotype CRAMs against the MC38 panels and print a table.")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--markers-only", dest="full", action="store_false",
                      help="genotype the three marker sites only (default)")
    mode.add_argument("--full", dest="full", action="store_true",
                      help="genotype the whole panel and run the full verdict (measured 27 to 39 s per CRAM)")
    parser.set_defaults(full=False)
    parser.add_argument("--runs", metavar="SRR1,SRR2",
                        help="comma-separated run names (CRAM file stems); default every CRAM in --cram-dir")
    parser.add_argument("--cram-dir", metavar="DIR", default=str(config.REPO_ROOT / "data" / "cram"),
                        help="directory of CRAM files (default: repository data/cram)")
    parser.add_argument("--ref", metavar="FASTA", default=None,
                        help="GRCm39 reference FASTA (default: MC38ID_REF_FASTA / data/ref/GRCm39.fa)")
    args = parser.parse_args(argv)

    runs = [r.strip() for r in args.runs.split(",") if r.strip()] if args.runs else None
    crams = _select_crams(args.cram_dir, runs)
    if not crams:
        print(f"calibrate: no CRAM files in {args.cram_dir}", file=sys.stderr)
        return EXIT_INPUT_ERROR

    ref = args.ref or str(config.REF_FASTA)
    markers = api.load_marker_sites()
    marker_headers = [f"{m['gene']} {m['protein_change']} ({m['group']})" for m in markers]
    mode_name = "full" if args.full else "markers-only"
    print(f"calibrate: mode {mode_name}; {len(crams)} CRAM(s); reference {ref}")
    if args.full:
        print("calibrate: full mode genotypes every panel site; expect 27 to 39 seconds per CRAM (measured; varies by machine)")
    print()

    rows = []
    notes = []
    any_error = False
    for path in crams:
        started = time.perf_counter()
        result = _run_full(path, ref) if args.full else _run_markers_only(path, ref, markers)
        wall = time.perf_counter() - started
        if result["error"]:
            any_error = True
            notes.append(f"{path.stem}: {result['error'].get('code')}: {result['error'].get('message')}")

        by_id = {m.get("site_id"): m for m in result["markers"]}
        marker_cells = [
            _marker_cell(by_id[m["site_id"]]) if m["site_id"] in by_id else "not in result"
            for m in markers
        ]
        if result["panels"] is None:
            panel_cells = ["not run"] * len(call.GROUPS)
        else:
            panel_cells = []
            for p in result["panels"]:
                frac = DASH if p.get("fraction_carried") is None else f"{p['fraction_carried']:.2f}"
                panel_cells.append(f"{p['n_carried']}/{p['n_covered']} = {frac}")
        rows.append([path.stem] + marker_cells + panel_cells + [result["verdict"], f"{wall:.1f}"])

    headers = ["Sample"] + marker_headers + [f"Panel {g}" for g in call.GROUPS] + ["Verdict", "Wall s"]
    for line in _table(headers, rows):
        print(line)
    if notes:
        print()
        print("Notes")
        for note in notes:
            print(f"  {note}")
    return EXIT_INPUT_ERROR if any_error else EXIT_OK


if __name__ == "__main__":
    sys.exit(main())
