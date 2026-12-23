"""Evidence browser backend: readers for the repo's results/*.tsv and data/meta/samples.tsv.

Every loader returns the same envelope and never raises for a missing or unreadable file:

    {"available": bool, "path": str, "error": str | None,
     "mtime": float | None, "mtime_iso": str | None, "size": int | None,
     "data": ... | None}

No example data is substituted. Labels (row and column) are kept exactly as they appear
in the file. Nothing about the contents is hard-coded.

Owner: forge-data.
"""

from __future__ import annotations

import csv
import logging
import os
import re
from datetime import datetime
from pathlib import Path

from . import config

log = logging.getLogger("mc38id.evidence")

_HOTSPOT_FIXED = ("gene", "chrom", "pos", "ref", "alt", "consequence", "protein_change")
_GT_RE = re.compile(r"^(\.|\d+)([/|](\.|\d+))*$")
_COUNT_RE = re.compile(r"^\d+,\d+$")


class _FileProblem(Exception):
    """A plain-English problem with one file. Turned into an envelope error."""


def _envelope(path: Path, available: bool, error=None, data=None, st=None) -> dict:
    mtime = st.st_mtime if st is not None else None
    return {
        "available": available,
        "path": str(path),
        "error": error,
        "mtime": mtime,
        "mtime_iso": datetime.fromtimestamp(mtime).astimezone().isoformat(timespec="seconds")
        if mtime is not None else None,
        "size": st.st_size if st is not None else None,
        "data": data,
    }


def _read_lines(path: Path):
    """Return (lines, stat). Raises _FileProblem with a plain-English message."""
    if not path.exists():
        raise _FileProblem(f"This file is not present: {path}")
    if not path.is_file():
        raise _FileProblem(f"This path is not a regular file: {path}")
    try:
        st = os.stat(path)
        text = path.read_text(encoding="utf-8")
    except UnicodeDecodeError:
        raise _FileProblem(f"The file {path} is not valid UTF-8 text.")
    except OSError as exc:
        raise _FileProblem(f"The file {path} could not be read ({exc.strerror or exc}).")
    lines = [ln for ln in text.splitlines() if ln.strip() != ""]
    if not lines:
        raise _FileProblem(f"The file {path} is empty.")
    return lines, st


def _to_number(cell: str):
    """int if the cell is an integer, float if it is a number, else the stripped text."""
    s = cell.strip()
    if s == "":
        return None
    try:
        return int(s)
    except ValueError:
        pass
    try:
        return float(s)
    except ValueError:
        return s


def _parse_matrix(path: Path, square: bool):
    """Square-matrix layout: header row of column labels, then row label + values.

    The header's first cell may be empty or hold a corner label. Returns
    {"rows": [...], "columns": [...], "values": [[float]]}.
    """
    lines, st = _read_lines(path)
    header = lines[0].split("\t")
    columns = header[1:]
    rows, values = [], []
    for lineno, ln in enumerate(lines[1:], start=2):
        cells = ln.split("\t")
        if len(cells) != len(header):
            raise _FileProblem(
                f"Row {lineno} of {path.name} has {len(cells)} cells; the header has {len(header)}."
            )
        rows.append(cells[0])
        row_vals = []
        for c in cells[1:]:
            try:
                row_vals.append(float(c))
            except ValueError:
                raise _FileProblem(
                    f"Row {lineno} of {path.name} has a non-numeric value {c!r}."
                )
        values.append(row_vals)
    if square and rows != columns:
        raise _FileProblem(
            f"{path.name} is expected to be square, but its row labels and column labels differ "
            f"({len(rows)} rows, {len(columns)} columns)."
        )
    return {"rows": rows, "columns": columns, "values": values}, st


def _parse_table(path: Path):
    """Label-first table: header row, then rows of label plus values.

    Returns {"columns": [...], "rows": [{"label": str, "values": [...]}]}. Values are
    int or float where numeric, otherwise text; blank cells are None.
    """
    lines, st = _read_lines(path)
    header = lines[0].split("\t")
    columns = header[1:]
    rows = []
    for lineno, ln in enumerate(lines[1:], start=2):
        cells = ln.split("\t")
        if len(cells) != len(header):
            raise _FileProblem(
                f"Row {lineno} of {path.name} has {len(cells)} cells; the header has {len(header)}."
            )
        rows.append({"label": cells[0], "values": [_to_number(c) for c in cells[1:]]})
    return {
        "columns": columns,
        "rows": rows,
    }, st


def _parse_hotspot_cell(raw: str) -> dict:
    """Parse one GT:ref,alt cell. Not-called cells have every count set to None.

    A called genotype with 0 alt reads (e.g. "0/0:153,0") is called and has alt_count 0,
    which is distinct from a not-called cell.
    """
    base = {"raw": raw, "called": False, "genotype": None, "ref_count": None,
            "alt_count": None, "depth": None, "vaf": None}
    s = raw.strip()
    if s == "":
        return base
    gt, sep, counts = s.partition(":")
    gt = gt.strip()
    if not _GT_RE.match(gt):
        base["parse_error"] = f"unrecognised genotype {gt!r}"
        return base
    alleles = re.split(r"[/|]", gt)
    if all(a == "." for a in alleles):
        return base  # ./. : not called
    if not sep or not _COUNT_RE.match(counts.strip()):
        base["parse_error"] = f"unrecognised read counts {counts!r}"
        return base
    ref_c, alt_c = (int(x) for x in counts.strip().split(","))
    depth = ref_c + alt_c
    return {
        "raw": raw, "called": True, "genotype": gt,
        "ref_count": ref_c, "alt_count": alt_c, "depth": depth,
        "vaf": (alt_c / depth) if depth > 0 else None,
    }


# --------------------------------------------------------------------------
# Loaders. Each takes an optional path for tests; default is the repo file.
# --------------------------------------------------------------------------

def _run(path: Path, parse):
    """Run parse(path) and wrap the result in an envelope. Never raises for file problems."""
    try:
        data, st = parse(path)
    except _FileProblem as exc:
        st = None
        try:
            st = os.stat(path)
        except OSError:
            pass
        return _envelope(path, False, error=str(exc), st=st)
    except (ValueError, KeyError, IndexError) as exc:
        return _envelope(path, False, error=f"The file {path} could not be parsed ({exc}).")
    return _envelope(path, True, data=data, st=st)


def _results(name, path):
    return Path(path) if path is not None else config.RESULTS_DIR / name


def load_similarity_real(path=None) -> dict:
    p = _results("similarity_real.tsv", path)
    return _run(p, lambda q: _parse_matrix(q, square=True))


def load_similarity_shuffled(path=None) -> dict:
    p = _results("similarity_shuffled.tsv", path)
    return _run(p, lambda q: _parse_matrix(q, square=True))


def load_germline_discordance(path=None) -> dict:
    p = _results("germline_discordance.tsv", path)
    return _run(p, lambda q: _parse_matrix(q, square=True))


def load_spectrum(path=None) -> dict:
    p = _results("spectrum.tsv", path)
    return _run(p, _parse_table)


def load_signatures_96(path=None) -> dict:
    p = _results("signatures_96.tsv", path)
    return _run(p, _parse_table)


def load_signature_fit(path=None) -> dict:
    p = _results("signature_fit.tsv", path)
    return _run(p, _parse_table)


def load_expression_by_group(path=None) -> dict:
    """Layout in the file: rows are groups, columns are genes (mean CPM)."""
    p = _results("expression_by_group.tsv", path)
    return _run(p, _parse_table)


def load_expression_cpm(path=None) -> dict:
    """Per-sample CPM. Header: label, type, total_mapped, then one column per gene."""
    p = _results("expression_cpm.tsv", path)

    def parse(q):
        lines, st = _read_lines(q)
        header = lines[0].split("\t")
        rows = []
        for lineno, ln in enumerate(lines[1:], start=2):
            cells = ln.split("\t")
            if len(cells) != len(header):
                raise _FileProblem(
                    f"Row {lineno} of {q.name} has {len(cells)} cells; the header has {len(header)}."
                )
            rows.append({h: _to_number(c) for h, c in zip(header, cells)})
        return {"columns": header, "rows": rows}, st

    return _run(p, parse)


def load_hotspots(path=None) -> dict:
    """Hotspot calls: fixed annotation columns, then one column per sample (GT:ref,alt)."""
    p = _results("hotspots.tsv", path)

    def parse(q):
        lines, st = _read_lines(q)
        header = lines[0].split("\t")
        if list(header[:len(_HOTSPOT_FIXED)]) != list(_HOTSPOT_FIXED):
            raise _FileProblem(
                f"{q.name} must start with the columns {', '.join(_HOTSPOT_FIXED)}."
            )
        samples = header[len(_HOTSPOT_FIXED):]
        rows = []
        for lineno, ln in enumerate(lines[1:], start=2):
            cells = ln.split("\t")
            if len(cells) != len(header):
                raise _FileProblem(
                    f"Row {lineno} of {q.name} has {len(cells)} cells; the header has {len(header)}."
                )
            fixed = dict(zip(_HOTSPOT_FIXED, cells[:len(_HOTSPOT_FIXED)]))
            calls = {s: _parse_hotspot_cell(c) for s, c in zip(samples, cells[len(_HOTSPOT_FIXED):])}
            rows.append({**fixed, "pos": _to_number(fixed["pos"]), "calls": calls})
        return {"fixed_columns": list(_HOTSPOT_FIXED), "samples": samples, "rows": rows}, st

    return _run(p, parse)


def load_groups(path=None) -> dict:
    """data/groups.tsv as a list of rows (sample_label, run, group, note)."""
    p = Path(path) if path is not None else Path(config.APP_DATA_DIR) / "groups.tsv"

    def parse(q):
        lines, st = _read_lines(q)
        reader = csv.DictReader(lines, delimiter="\t")
        if not reader.fieldnames or not {"sample_label", "run", "group"} <= set(reader.fieldnames):
            raise _FileProblem(f"{q.name} must have sample_label, run and group columns.")
        return [dict(r) for r in reader], st

    return _run(p, parse)


def _ena_path(path=None) -> Path:
    if path is not None:
        return Path(path)
    return config.REPO_ROOT / "data" / "meta" / "ena_mc38_search.tsv"


def _ena_model(raw):
    """instrument_model cell -> platform string, or None when the cell is blank or ENA's
    literal "unspecified" (the submitter did not record a platform)."""
    s = (raw or "").strip()
    if s == "" or s.lower() == "unspecified":
        return None
    return s


def load_ena_search(path=None) -> dict:
    """data/meta/ena_mc38_search.tsv (read-only ENA dump) indexed by run_accession.

    data = {"by_run": {run: {"platform", "platform_status", "read_count", "first_public"}}}
    platform_status is "recorded", "unspecified_in_source" or "conflicting_in_source".
    A run with conflicting non-blank models gets platform None. Runs absent from the dump
    are simply not in by_run; the caller decides what that means.
    """
    p = _ena_path(path)

    def parse(q):
        lines, st = _read_lines(q)
        reader = csv.DictReader(lines, delimiter="\t")
        required = {"run_accession", "instrument_model"}
        if not reader.fieldnames or not required <= set(reader.fieldnames):
            raise _FileProblem(f"{q.name} must have columns: run_accession, instrument_model.")
        seen = {}  # run -> {"models": set of platform-or-None, "read_count", "first_public"}
        for r in reader:
            run = (r.get("run_accession") or "").strip()
            if run == "":
                continue
            rec = seen.setdefault(run, {
                "models": set(),
                "read_count": _to_number(r.get("read_count") or ""),
                "first_public": (r.get("first_public") or "").strip() or None,
            })
            rec["models"].add(_ena_model(r.get("instrument_model")))
        by_run = {}
        for run, rec in seen.items():
            distinct = {m for m in rec["models"] if m is not None}
            if len(distinct) == 1:
                platform, status = distinct.pop(), "recorded"
            elif len(distinct) == 0:
                platform, status = None, "unspecified_in_source"
            else:
                platform, status = None, "conflicting_in_source"
            by_run[run] = {"platform": platform, "platform_status": status,
                           "read_count": rec["read_count"], "first_public": rec["first_public"]}
        return {"by_run": by_run}, st

    return _run(p, parse)


def load_sample_table(path=None, groups_path=None, ena_path=None) -> dict:
    """data/meta/samples.tsv, each run joined to its group (groups.tsv) and its platform
    (ena_mc38_search.tsv, matched on run_accession == run).

    Runs not present in groups.tsv get group None and are listed in unmatched_runs.
    Per row, platform_status says why platform is or is not set:
      "recorded"               platform from the ENA dump
      "unspecified_in_source"  run is in the dump, no platform recorded there
      "conflicting_in_source"  run is in the dump with more than one platform
      "run_not_in_source"      ENA dump is available but has no row for this run
      "source_unavailable"     ENA dump is missing or unreadable (see data.platform_source)
    platform is None for every status except "recorded". platform_unmatched_runs lists runs
    absent from the dump; it stays empty when the dump itself is unavailable.
    """
    p = Path(path) if path is not None else Path(config.SAMPLES_TSV)
    groups_env = load_groups(groups_path)
    run_to_group = {}
    if groups_env["available"]:
        for row in groups_env["data"]:
            run_to_group.setdefault(row["run"], row["group"])

    ena_env = load_ena_search(ena_path)
    ena_ok = ena_env["available"]
    ena_by_run = ena_env["data"]["by_run"] if ena_ok else {}

    def parse(q):
        lines, st = _read_lines(q)
        reader = csv.DictReader(lines, delimiter="\t")
        required = {"run", "study", "year", "label", "type", "note"}
        if not reader.fieldnames or not required <= set(reader.fieldnames):
            raise _FileProblem(f"{q.name} must have columns: {', '.join(sorted(required))}.")
        rows, unmatched, platform_unmatched = [], [], []
        for r in reader:
            row = {k: (v if k != "year" else _to_number(v or "")) for k, v in r.items()}
            row["group"] = run_to_group.get(r["run"])
            if row["group"] is None:
                unmatched.append(r["run"])
            run = (r["run"] or "").strip()
            hit = ena_by_run.get(run)
            if not ena_ok:
                status = "source_unavailable"
            elif hit is None:
                status = "run_not_in_source"
                platform_unmatched.append(run)
            else:
                status = hit["platform_status"]
            row["platform"] = hit["platform"] if (ena_ok and hit is not None) else None
            row["platform_status"] = status
            row["read_count"] = hit["read_count"] if (ena_ok and hit is not None) else None
            row["first_public"] = hit["first_public"] if (ena_ok and hit is not None) else None
            rows.append(row)
        return {"rows": rows, "unmatched_runs": unmatched,
                "groups_available": groups_env["available"],
                "platform_source": {"path": ena_env["path"], "available": ena_ok,
                                    "error": ena_env["error"]},
                "platform_unmatched_runs": platform_unmatched}, st

    return _run(p, parse)


# --------------------------------------------------------------------------
# Aggregate
# --------------------------------------------------------------------------

def load_all() -> dict:
    """Every evidence file in one dict, keyed by name. Missing files give available=False."""
    return {
        "similarity_real": load_similarity_real(),
        "similarity_shuffled": load_similarity_shuffled(),
        "hotspots": load_hotspots(),
        "spectrum": load_spectrum(),
        "signatures_96": load_signatures_96(),
        "signature_fit": load_signature_fit(),
        "expression_by_group": load_expression_by_group(),
        "expression_cpm": load_expression_cpm(),
        "germline_discordance": load_germline_discordance(),
        "samples": load_sample_table(),
        "groups": load_groups(),
    }


# Compatibility name from the team stub.
load_evidence = load_all
