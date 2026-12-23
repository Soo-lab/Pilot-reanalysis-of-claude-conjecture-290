"""Report builder and JSON handlers for mc38id. Shared by the CLI, the API and calibrate.

Owner: forge-backend.

build_report() is the one path that turns a file into a decision, so the CLI --json output,
/api/check and scripts/calibrate.py all return the same structure.
"""

from __future__ import annotations

import contextlib
import csv
import logging
from pathlib import Path

from . import __version__, call, config, evidence, genotype, panels

MARKER_TABLE = "marker_sites.tsv"
MARKER_COLUMNS = ("site_id", "gene", "chrom", "pos", "ref", "alt", "protein_change", "group", "clonality")


class MarkerTableError(ValueError):
    """The marker table is missing, has the wrong columns, or holds a bad row. The message says which."""

# panels.derive_panels() logs one warning per skipped sample. Those samples are already listed in
# panel_source.skipped, so on the API and CLI paths the log line is only stderr noise.
_SKIPPED_SAMPLE_MSG = "Skipped sample %s: %s"


class _SkippedSampleFilter(logging.Filter):
    def filter(self, record):
        return record.msg != _SKIPPED_SAMPLE_MSG


@contextlib.contextmanager
def _skipped_sample_warnings_muted():
    """Mute only the per-sample 'Skipped sample' warnings, only while this module calls panels.

    Other panels warnings (cache write failures, published-figure mismatches) still reach stderr,
    and panels' own callers and tests keep the full log.
    """
    flt = _SkippedSampleFilter()
    panels.log.addFilter(flt)
    try:
        yield
    finally:
        panels.log.removeFilter(flt)


def _derive_panels():
    with _skipped_sample_warnings_muted():
        return panels.derive_panels()


def _marker_from_row(row):
    """Validate one marker row. Raises ValueError with the reason; the caller adds the line number."""
    for col in MARKER_COLUMNS:
        if row.get(col) is None:
            raise ValueError(f"column {col} is missing on this line")
    site_id = row["site_id"].strip()
    if not site_id:
        raise ValueError("site_id is empty")
    group = row["group"].strip()
    if group not in call.GROUPS:
        raise ValueError(f"group must be one of {', '.join(call.GROUPS)}, got {group!r}")
    try:
        pos = int(row["pos"].strip())
    except ValueError as exc:
        raise ValueError(f"pos must be a whole number, got {row['pos']!r}") from exc
    norm = genotype.normalize_site({
        "site_id": site_id, "chrom": row["chrom"], "pos": pos, "ref": row["ref"], "alt": row["alt"],
        "clonality": row["clonality"].strip(), "group": group,
    })
    return {
        "site_id": site_id,
        "gene": row["gene"].strip(),
        "chrom": norm["chrom"],
        "pos": norm["pos"],
        "ref": norm["ref"],
        "alt": norm["alt"],
        "protein_change": row["protein_change"].strip(),
        "group": group,
        "clonality": norm["clonality"],
    }


def load_marker_sites(path=None):
    """Read data/marker_sites.tsv into a list of site dicts (pos is int, 1-based).

    Raises MarkerTableError with a plain message for a missing file, missing columns, a bad row or a
    duplicate site_id. Never raises a bare KeyError or ValueError.
    """
    path = Path(path).expanduser() if path is not None else Path(config.APP_DATA_DIR) / MARKER_TABLE
    try:
        fh = open(path, newline="", encoding="utf-8")
    except OSError as exc:
        raise MarkerTableError(f"marker table {path} could not be opened: {exc.strerror or exc}") from exc
    rows = []
    seen = set()
    with fh:
        try:
            reader = csv.DictReader(fh, delimiter="\t")
            header = list(reader.fieldnames or [])
            missing = [c for c in MARKER_COLUMNS if c not in header]
            if missing:
                raise MarkerTableError(
                    f"marker table {path} is missing column(s) {', '.join(missing)}. It must be tab-separated "
                    f"with the columns: {', '.join(MARKER_COLUMNS)}."
                )
            for line_no, row in enumerate(reader, start=2):
                try:
                    marker = _marker_from_row(row)
                except ValueError as exc:
                    raise MarkerTableError(f"marker table {path} line {line_no}: {exc}") from exc
                if marker["site_id"] in seen:
                    raise MarkerTableError(f"marker table {path} line {line_no}: duplicate site_id {marker['site_id']!r}")
                seen.add(marker["site_id"])
                rows.append(marker)
        except (csv.Error, UnicodeDecodeError) as exc:
            raise MarkerTableError(f"marker table {path} could not be read as tab-separated text: {exc}") from exc
    if not rows:
        raise MarkerTableError(f"marker table {path} has no marker rows")
    return rows


def _panel_site_list(panels_obj, marker_sites):
    """Markers first (they carry their clonality), then every other exclusive panel site once."""
    seen = set()
    out = []
    for m in marker_sites:
        key = (m["chrom"], m["pos"], m["ref"], m["alt"])
        seen.add(key)
        out.append(dict(m))
    for g in call.GROUPS:
        for (chrom, pos, ref, alt) in panels_obj.groups[g].sites:
            key = (chrom, int(pos), ref, alt)
            if key in seen:
                continue
            seen.add(key)
            out.append({"chrom": chrom, "pos": int(pos), "ref": ref, "alt": alt,
                        "group": g, "clonality": "clonal", "site_id": None})
    return out


def _panel_source(panels_obj):
    return {
        "vcf": {"path": panels_obj.vcf_path, "size": panels_obj.vcf_size, "mtime": panels_obj.vcf_mtime},
        "groups_tsv": panels_obj.groups_path,
        "source_sample_count": panels_obj.source_sample_count,
        "sample_groups": dict(panels_obj.sample_groups),
        "skipped": [dict(s) for s in panels_obj.skipped],
        "group_sizes": {
            g: {
                "members": list(panels_obj.groups[g].members),
                "union_size": panels_obj.groups[g].union_size,
                "exclusive_size": panels_obj.groups[g].exclusive_size,
            }
            for g in call.GROUPS
        },
        "all_sites": len(panels_obj.all_sites),
        "from_cache": panels_obj.from_cache,
    }


def _panel_row(score):
    """call._panel_row plus fraction_of_all.

    fraction_of_all is carried sites over ALL panel sites in the group. call.score_panels already
    computes that as carried_of_sites (n_carried / n_sites, where n_sites counts every exclusive
    site of the group), so it is aliased here, not recomputed.
    """
    row = call._panel_row(score)
    row["fraction_of_all"] = row["carried_of_sites"]
    return row


def _coverage(scores):
    """Top-level panel-site coverage, built only from counts call.score_panels already computed.

    Covered means state present, trace or absent, which genotype.py only assigns at depth >= min_depth.
    n_covered + n_not_covered + n_unresolved == n_panel_sites.
    """
    groups = [scores[g] for g in call.GROUPS]
    totals = scores["totals"]
    return {
        "min_depth": config.MIN_DEPTH,
        "n_panel_sites": totals["n_panel_sites"],
        "n_panel_covered": totals["n_panel_covered"],
        "covered_fraction": totals["panel_covered_fraction"],
        "n_covered": sum(g["n_covered"] for g in groups),
        "n_carried": totals["n_panel_carried"],
        "n_trace": sum(g["n_trace"] for g in groups),
        "n_absent": sum(g["n_absent"] for g in groups),
        "n_not_covered": sum(g["n_not_covered"] for g in groups),
        "n_unresolved": sum(g["n_unresolved"] for g in groups),
    }


def build_report(input_path, ref=None, sample=None, marker_path=None):
    """Genotype the file, score the panels, decide. Returns a dict.

    On a server-side problem (bad MC38ID_* setting, panels not available, marker table invalid)
    returns {"error": {...}} instead. Nothing is decided in that case.
    """
    try:
        config.validate()
    except config.ConfigError as exc:
        return {"error": {"code": "config_invalid", "message": str(exc)}}
    panels_obj = _derive_panels()
    if not panels_obj.available:
        return {"error": {"code": "panels_unavailable", "message": panels_obj.error}}
    try:
        markers = load_marker_sites(marker_path)
    except MarkerTableError as exc:
        return {"error": {"code": "marker_table_invalid", "message": str(exc)}}

    sites = _panel_site_list(panels_obj, markers)
    gen = genotype.genotype_sites(input_path, sites, ref_fasta=ref, sample=sample)

    scores = call.score_panels(gen, panels_obj)
    marker_results = [s for s in gen["sites"] if s.get("site_id")]
    vcf_kind = (gen.get("vcf") or {}).get("kind")
    coverage_summary = {"input_error": gen["input_error"], "vcf_kind": vcf_kind}
    decision = call.make_call(marker_results, scores, coverage_summary)

    # Markers carry gene and protein_change from the marker table, joined on site_id.
    marker_info = {m["site_id"]: m for m in markers}
    marker_rows = []
    for m in marker_results:
        row = call._marker_row(m)
        info = marker_info.get(m.get("site_id"), {})
        row["gene"] = info.get("gene")
        row["protein_change"] = info.get("protein_change")
        marker_rows.append(row)

    panel_rows = {g: _panel_row(scores[g]) for g in call.GROUPS}
    for g in call.GROUPS:
        gate = decision.evidence["panels"][g]
        for key in ("supported", "decision_fraction", "support_needed"):
            panel_rows[g][key] = gate.get(key)
    verdict = {
        "called": decision.verdict == "call",
        "group": decision.group,
        "confidence": decision.confidence,
        "rule": decision.rule_id,
        "reason": decision.reason,
    }
    return {
        "tool": {"name": "mc38id", "version": __version__},
        "verdict": verdict,
        "verdict_kind": decision.verdict,
        "outcome": decision.outcome,
        "decision": decision.to_dict(),
        "caveats": list(decision.caveats),
        "input": gen["input"],
        "input_error": gen["input_error"],
        "vcf": gen.get("vcf"),
        "n_sites_requested": gen["n_sites"],
        "elapsed_s": gen["elapsed_s"],
        "markers": marker_rows,
        "panels": [panel_rows[g] for g in call.GROUPS],
        "panels_by_group": panel_rows,
        "totals": scores["totals"],
        "panel_sites_unusable": scores["totals"].get("n_panel_unusable", 0),
        "coverage": _coverage(scores),
        "jaccard_scope": "restricted to this pilot's panel sites covered by this file; NOT genome-wide",
        "sites": gen["sites"],
        "panel_source": _panel_source(panels_obj),
        "thresholds": {
            "min_baseq": config.MIN_BASEQ,
            "min_mapq": config.MIN_MAPQ,
            "min_depth": config.MIN_DEPTH,
            "min_alt_reads": config.MIN_ALT_READS,
            "min_vaf_clonal": config.MIN_VAF,
            "min_vaf_subclonal": config.SUBCLONAL_MIN_VAF,
        },
    }


# ---------------------------------------------------------------------------
# Status and panels
# ---------------------------------------------------------------------------

def status_payload():
    """Input presence, configuration validity, and derived panel sizes. Never raises for missing inputs."""
    panels_obj = _derive_panels()
    summary = {"available": panels_obj.available, "error": panels_obj.error}
    if panels_obj.available:
        summary.update(_panel_source(panels_obj))
    try:
        config.validate()
        config_info = {"valid": True, "problems": []}
    except config.ConfigError as exc:
        config_info = {"valid": False, "problems": [str(exc)]}
    return {
        "inputs": config.check_inputs(),
        "config": config_info,
        "panels": summary,
    }


def panels_payload():
    panels_obj = _derive_panels()
    if not panels_obj.available:
        return {"error": {"code": "panels_unavailable", "message": panels_obj.error}}
    return panels_obj.to_dict()


# ---------------------------------------------------------------------------
# HTTP handlers: handler(arg, query, body=None) -> (status, payload). See server.py ROUTES.
# server.py always passes all three arguments: body is the parsed JSON object for POST/PUT
# (an empty dict when the request had no body) and {} for other methods. Handlers that do not
# read a body accept and ignore it, so direct calls with (arg, query) keep working.
# ---------------------------------------------------------------------------

def _first(query, key):
    values = (query or {}).get(key) or []
    value = values[0].strip() if values else ""
    return value or None


def status_handler(arg, query, body=None):
    return 200, status_payload()


def panels_handler(arg, query, body=None):
    # Panels.to_dict() always carries an "error" key (None when available), so test "available".
    payload = panels_payload()
    unavailable = payload.get("available") is not True
    return (503 if unavailable else 200), payload


EVIDENCE_LOADERS = {
    "similarity_real": evidence.load_similarity_real,
    "similarity_shuffled": evidence.load_similarity_shuffled,
    "germline_discordance": evidence.load_germline_discordance,
    "spectrum": evidence.load_spectrum,
    "signatures_96": evidence.load_signatures_96,
    "signature_fit": evidence.load_signature_fit,
    "expression_by_group": evidence.load_expression_by_group,
    "expression_cpm": evidence.load_expression_cpm,
    "hotspots": evidence.load_hotspots,
    "groups": evidence.load_groups,
    "sample_table": evidence.load_sample_table,
}


def evidence_handler(arg, query, body=None):
    """GET /api/evidence/<name>: the loader's envelope, unchanged. Unknown names are 404."""
    name = (arg or "").strip()
    loader = EVIDENCE_LOADERS.get(name)
    if loader is None:
        return 404, {
            "error": "unknown evidence name",
            "name": name,
            "allowed": list(EVIDENCE_LOADERS),
        }
    return 200, loader()


_CHECK_FIELDS = ("path", "ref", "sample")


def _body_or_query(body, query, key):
    """A non-empty string from the JSON body wins; otherwise the query-string value (or None)."""
    value = body.get(key)
    if isinstance(value, str) and value.strip():
        return value.strip()
    return _first(query, key)


def check_handler(arg, query, body=None):
    """POST /api/check: path, ref and sample from the JSON body (the web form), else from the query string."""
    body = body or {}
    for key in _CHECK_FIELDS:
        if body.get(key) is not None and not isinstance(body[key], str):
            return 400, {"error": "invalid field", "detail": f"{key} must be a string"}
    path = _body_or_query(body, query, "path")
    if path is None:
        return 400, {
            "error": "missing path",
            "detail": 'send a JSON body with "path" or ?path=/absolute/path/to/file',
        }
    if "\x00" in path:
        return 400, {"error": "invalid path", "detail": "path contains a NUL byte"}
    resolved = Path(path).expanduser()
    if not resolved.is_file():
        return 404, {"error": "file not found", "path": str(resolved)}
    report = build_report(
        resolved,
        ref=_body_or_query(body, query, "ref"),
        sample=_body_or_query(body, query, "sample"),
    )
    if "error" in report:
        return 503, report
    if report["outcome"] == "input_unusable":
        return 422, report
    return 200, report
