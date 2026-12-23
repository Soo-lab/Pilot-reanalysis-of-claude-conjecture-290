"""Lineage decision from genotype results. Refusing is a first-class result.

Owner: forge-backend.

Pipeline:
  score_panels(genotype_result, panels)  -> per-group panel scores
  make_call(marker_results, panel_scores, coverage_summary) -> LineageCall

make_call evaluates the decision rules in order; the first that fires wins. Every
call and every refusal carries the rule that fired, a plain-English reason, the raw
evidence and the mandatory caveats.

Two input kinds, two decision bases:
  examined input (BAM, CRAM, gVCF): a site is covered when the file measured it at depth.
      The group fraction is carried / covered. A group needs enough covered sites of its own
      before its fraction can rank at all.
  variants-only VCF: a site with no record is unknown, and the file only has records where
      the sample carries a variant. The group fraction is carried / ALL panel sites of the group.
      A missing record is therefore counted as not carried for ranking. That is the weak point
      of this input kind, so calls from it are capped at moderate and the output says so.

Ties are never resolved by group letter. A call needs one strictly top group, a minimum top
fraction, and a marker that is not contradicted.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from . import config
from .genotype import COVERED_STATES, absence_min_depth, absence_strength

GROUPS = ("A", "B", "C")
COVERAGE_MIN_FRACTION = 0.20        # rule 2: panel sites covered overall (examined), or best group carried (variants-only)
GROUP_MIN_COVERED_FRACTION = 0.20   # examined input: a group needs this share of its sites covered to rank at all
GROUP_MIN_COVERED_SITES = 3         # ...and at least this many covered sites (a floor for tiny panels)
MIN_TOP_FRACTION_TO_CALL = 0.20     # the top group must carry at least this share of its panel to be called
HOST_COVERED_FRACTION = 0.50        # rule 5: "well covered" panel
MATCH_NOTHING_MAX_FRACTION = 0.10   # rule 4
HOST_MIN_FRACTION = 0.10            # rule 5 lower bound
DECISIVE_FRACTION = 0.30            # high confidence / ambiguity bound
DECISIVE_RATIO = 3.0                # top / second ratio

RULES = (
    (1, "input_unusable"),
    (2, "insufficient_coverage"),
    (3, "conflicting_markers"),
    (4, "matches_nothing"),
    (5, "host_dominated_pattern"),
    (6, "marker_panel_disagreement"),
    (7, "ambiguous_panels"),
    (8, "call"),
)
RULE_NUMBER = {name: num for num, name in RULES}

# Mandatory caveats. Wording follows results/summary.md; do not make these more confident.
# The panel-size caveat is not here: its sample count is derived at runtime (_panel_size_caveat).
CAVEAT_ALWAYS = (
    "Apc is not detectable at this depth (0-4 reads across the gene), so nothing here speaks to Apc.",
    "The count of four groups is NOT confirmed. This pilot sees three groups plus two unplaced "
    "samples (mc38_2023b, mc38_2023c), which are not a fourth group.",
    "These group identities (A, B, C) are pilot-internal. They are NOT mapped to the conjecture's "
    "published A/B/C labels.",
    "RNA-seq sees only expressed genes, so absence of a variant can mean absence of expression.",
    "Jaccard here is restricted to this pilot's panel sites that this file covered. It is NOT a "
    "genome-wide Jaccard and is not comparable with the study's headline numbers.",
)
CAVEAT_GROUP_C = (
    "Group C's marker R242L is subclonal (VAF 0.11-0.28). In one of its three samples (mc38_2020, "
    "15/139 reads) it carries alternate reads but was genotyped reference by the pilot's caller. "
    "Group C calls are capped at moderate confidence.",
)
CAVEAT_VARIANTS_ONLY = (
    "Variants-only VCF: weaker evidence than read counts. A site with no record is unknown, not "
    "reference, but for ranking it is counted as not carried, and panel fractions are carried sites "
    "over ALL panel sites of the group. A sample that carries two lineages' variant sets cannot be "
    "separated from one lineage with certainty, so calls from this input are capped at moderate.",
)


@dataclass
class LineageCall:
    verdict: str                      # "call" | "refuse"
    outcome: str                      # "call" or the refusal rule name
    rule_number: int
    rule_id: str
    group: str | None = None
    confidence: str | None = None     # "high" | "moderate" | None
    reason: str = ""
    evidence: dict = field(default_factory=dict)
    caveats: list = field(default_factory=list)

    def to_dict(self) -> dict:
        return {
            "verdict": self.verdict,
            "outcome": self.outcome,
            "group": self.group,
            "label": f"pilot group {self.group}" if self.group else None,
            "confidence": self.confidence,
            "rule": {"number": self.rule_number, "id": self.rule_id},
            "reason": self.reason,
            "evidence": self.evidence,
            "caveats": list(self.caveats),
        }


# ---------------------------------------------------------------------------
# Panel scoring
# ---------------------------------------------------------------------------

def score_panels(genotype_result, panels_obj):
    """Score the A/B/C exclusive panels against one genotype result.

    Returns {"A": {...}, "B": {...}, "C": {...}, "totals": {...}}. Fractions are None when
    the denominator is zero (never a division by zero, never a fabricated 0.0).

    For variants-only input, fraction_carried is None: over the records that exist it is ~1.00 by
    construction, so it would be a misleading number. carried_of_sites is the figure the rules use.
    """
    variants_only = (genotype_result.get("vcf") or {}).get("kind") == "variants_only"
    by_key = {}
    for s in genotype_result.get("sites", []):
        by_key[(s["chrom"], int(s["pos"]), s["ref"], s["alt"])] = s

    group_keys = {g: [tuple(k) for k in panels_obj.groups[g].sites] for g in GROUPS}
    all_keys = [k for g in GROUPS for k in group_keys[g]]
    n_panel_sites = len(all_keys)

    covered = {k for k in all_keys if k in by_key and by_key[k]["state"] in COVERED_STATES}
    carried = {k for k in covered if by_key[k]["state"] == "present"}

    scores = {}
    for g in GROUPS:
        keys = group_keys[g]
        states = [by_key[k]["state"] if k in by_key else None for k in keys]
        n_sites = len(keys)
        n_covered = sum(1 for k in keys if k in covered)
        n_carried = sum(1 for k in keys if k in carried)
        p_set = {k for k in keys if k in covered}
        union = carried | p_set
        inter = carried & p_set
        scores[g] = {
            "group": g,
            "members": list(getattr(panels_obj.groups[g], "members", [])),
            "n_sites": n_sites,
            "n_covered": n_covered,
            "n_carried": n_carried,
            "n_trace": sum(1 for k in keys if k in covered and by_key[k]["state"] == "trace"),
            "n_absent": sum(1 for k in keys if k in covered and by_key[k]["state"] == "absent"),
            "n_not_covered": sum(1 for s in states if s == "not_covered"),
            "n_unresolved": sum(1 for s in states if s not in COVERED_STATES and s != "not_covered"),
            "n_unusable": sum(1 for k in keys if k in by_key and by_key[k].get("unusable")),
            "fraction_carried": None if variants_only else ((n_carried / n_covered) if n_covered else None),
            "carried_of_sites": (n_carried / n_sites) if n_sites else None,
            "covered_of_sites": (n_covered / n_sites) if n_sites else None,
            "fraction_basis": "all panel sites (variants-only input)" if variants_only
            else "covered panel sites",
            "jaccard": (len(inter) / len(union)) if union else None,
            "jaccard_scope": "restricted to this pilot's panel sites covered by this file",
            "jaccard_note": (
                "equals fraction_carried unless this sample also carries covered sites of another group"
            ),
            "note": None if n_covered else "no panel sites covered",
        }
    totals_covered = len(covered)
    source_n = getattr(panels_obj, "source_sample_count", None)
    scores["source"] = {"n_samples": int(source_n) if source_n else None}
    scores["totals"] = {
        "n_panel_sites": n_panel_sites,
        "n_panel_covered": totals_covered,
        "panel_covered_fraction": (totals_covered / n_panel_sites) if n_panel_sites else None,
        "n_panel_carried": len(carried),
        "n_panel_unusable": sum(scores[g]["n_unusable"] for g in GROUPS),
        "n_marker_covered": None,  # filled by make_call from the marker list
    }
    return scores


# ---------------------------------------------------------------------------
# Decision helpers
# ---------------------------------------------------------------------------

def _as_marker_list(marker_results):
    if marker_results is None:
        return []
    if isinstance(marker_results, dict):
        return [dict(v, site_id=v.get("site_id", k)) for k, v in marker_results.items()]
    return [dict(m) for m in marker_results]


def _pct(x):
    return "n/a" if x is None else f"{100 * x:.1f}%"


def _supported(score, variants_only):
    """Can this group's fraction rank at all?

    Examined input: enough of the group's own sites were measured. Variants-only input: the basis is
    all panel sites, so every group with sites can rank (its zero is 'not carried', see module docstring).
    """
    if score["n_sites"] == 0:
        return False
    if variants_only:
        return True
    need = max(GROUP_MIN_COVERED_SITES, math.ceil(GROUP_MIN_COVERED_FRACTION * score["n_sites"]))
    return score["n_covered"] >= need


def _support_need(score):
    return max(GROUP_MIN_COVERED_SITES, math.ceil(GROUP_MIN_COVERED_FRACTION * score["n_sites"]))


def _ratio(top_f, second_f):
    """top/second. None when there is no second group. inf (as float) when second is zero."""
    if second_f is None or top_f is None:
        return None
    if second_f == 0:
        return float("inf") if top_f > 0 else None
    return top_f / second_f


def _ratio_json(r):
    if r is None:
        return None
    if r == float("inf"):
        return "inf (second group carries 0)"
    return round(r, 3)


def _ratio_phrase(ratio, top_f, second_f):
    """Why a ratio is or is not available, in words that match the data."""
    if ratio is not None:
        return f"top/second ratio {_ratio_json(ratio)}"
    if top_f is None:
        return "top/second ratio not computable (no group has usable panel coverage)"
    if top_f == 0:
        return ("top/second ratio not computable (no group carries any panel site, although the "
                "groups were measured)")
    if second_f is None:
        return "top/second ratio not computable (only one group has usable panel coverage)"
    return "top/second ratio not computable"


def _marker_text(m):
    depth = "null" if m.get("depth") is None else m["depth"]
    alt = "null" if m.get("alt_count") is None else m["alt_count"]
    return (f"{m.get('site_id')} (group {m.get('group')}, {m.get('clonality')}): state {m.get('state')}, "
            f"depth {depth}, alt {alt}, VAF {_vaf_text(m.get('vaf'))}")


def _vaf_text(v):
    return "null" if v is None else f"{v:.3f}"


def _absence_note(m):
    """Wording for a zero-alt site. Strong only at a depth where a variant at the calling VAF would show."""
    depth = m.get("depth") or 0
    min_vaf = m.get("min_vaf")
    if min_vaf is None:
        min_vaf = config.MIN_VAF
    if absence_strength(depth, min_vaf) == "strong":
        return "strong evidence of absence"
    need = absence_min_depth(min_vaf)
    return (f"no alt reads at {depth}x, which does not exclude a low-frequency variant (strong evidence "
            f"of absence needs depth of at least {need} at VAF {min_vaf:.2f})")


def _panel_size_caveat(n_samples):
    """Panel-size caveat. The sample count is the one behind the panels in use, or no number if unknown."""
    if n_samples:
        basis = f"a joint somatic call over {n_samples} samples, including outgroup cancer lines"
    else:
        basis = "a joint somatic call over the samples in the VCF"
    return f"Panel sizes come from {basis}. If the somatic VCF is regenerated, panel sizes will change."


def _caveats(groups_involved, coverage_summary):
    cov = coverage_summary or {}
    out = list(CAVEAT_ALWAYS) + [_panel_size_caveat(cov.get("n_source_samples"))]
    if "C" in groups_involved:
        out = list(CAVEAT_GROUP_C) + out
    if cov.get("vcf_kind") == "variants_only":
        out = list(CAVEAT_VARIANTS_ONLY) + out
    return out


def _refuse(rule_id, reason, evidence, markers_involved, coverage_summary):
    groups = set(markers_involved)
    return LineageCall(
        verdict="refuse",
        outcome=rule_id,
        rule_number=RULE_NUMBER[rule_id],
        rule_id=rule_id,
        group=None,
        confidence=None,
        reason=reason,
        evidence=evidence,
        caveats=_caveats(groups, coverage_summary),
    )


# ---------------------------------------------------------------------------
# Decision
# ---------------------------------------------------------------------------

def make_call(marker_results, panel_scores, coverage_summary=None):
    """Apply the decision rules in order. Returns a LineageCall.

    marker_results:   list (or dict) of marker dicts: site_id, group, clonality, state,
                      depth, alt_count, vaf.
    panel_scores:     output of score_panels(); keys "A", "B", "C", "totals", "source".
    coverage_summary: {"input_error": {...} | None, "vcf_kind": ... | None}.
    """
    cov = dict(coverage_summary or {})
    # Carried to _caveats for the panel-size caveat. Not copied into evidence["input"].
    cov["n_source_samples"] = (panel_scores.get("source") or {}).get("n_samples")
    markers = _as_marker_list(marker_results)
    totals = dict(panel_scores.get("totals", {}))
    totals["n_marker_covered"] = sum(1 for m in markers if m.get("state") in COVERED_STATES)
    groups = {g: panel_scores[g] for g in GROUPS}
    variants_only = cov.get("vcf_kind") == "variants_only"
    frac_cov = totals.get("panel_covered_fraction")
    # The file recorded most panel sites, so absent and zero-carried results are measurements, not gaps.
    # A variants-only subset that holds only carried-site records stays below this line.
    examined_panel = frac_cov is not None and frac_cov >= HOST_COVERED_FRACTION

    basis = {g: (groups[g]["carried_of_sites"] if variants_only else groups[g]["fraction_carried"]) for g in GROUPS}
    supported = {g: _supported(groups[g], variants_only) for g in GROUPS}
    ranked = sorted(
        ((basis[g], g) for g in GROUPS if supported[g] and basis[g] is not None),
        key=lambda t: (-t[0], t[1]),
    )
    # The sort order above only fixes the list; a call needs a strict lead, so ties are detected by value.
    unique_top = bool(ranked) and (len(ranked) == 1 or ranked[0][0] > ranked[1][0])
    top_f = ranked[0][0] if ranked else None           # highest fraction, even when tied
    top_g = ranked[0][1] if unique_top else None       # set only for a strict lead
    tied_groups = [g for f, g in ranked if top_f is not None and f == top_f] if ranked and not unique_top else []
    second_f = ranked[1][0] if len(ranked) > 1 else None
    ratio = _ratio(top_f, second_f)
    ratio_ok = ratio is not None and ratio >= DECISIVE_RATIO

    marker_by_group = {m.get("group"): m for m in markers}
    present = [m for m in markers if m.get("state") == "present"]
    marker_present = present[0] if len(present) == 1 else None
    no_marker_present = not present

    evidence = {
        "markers": [_marker_row(m) for m in markers],
        "panels": {g: dict(_panel_row(groups[g]), supported=supported[g], decision_fraction=basis[g],
                           support_needed=_support_need(groups[g]) if not variants_only else None)
                   for g in GROUPS},
        "totals": totals,
        "fraction_basis": "all panel sites (variants-only input)" if variants_only else "covered panel sites",
        "top_group": top_g,
        "top_fraction": top_f,
        "second_fraction": second_f,
        "top_second_ratio": _ratio_json(ratio),
        "tie": bool(tied_groups),
        "tied_groups": tied_groups,
        "thresholds": {
            "min_depth": config.MIN_DEPTH,
            "min_vaf_clonal": config.MIN_VAF,
            "min_vaf_subclonal": config.SUBCLONAL_MIN_VAF,
            "min_alt_reads": config.MIN_ALT_READS,
            "coverage_min_fraction": COVERAGE_MIN_FRACTION,
            "group_min_covered_fraction": GROUP_MIN_COVERED_FRACTION,
            "group_min_covered_sites": GROUP_MIN_COVERED_SITES,
            "min_top_fraction_to_call": MIN_TOP_FRACTION_TO_CALL,
            "decisive_fraction": DECISIVE_FRACTION,
            "decisive_ratio": DECISIVE_RATIO,
        },
        "input": {"error": cov.get("input_error"), "vcf_kind": cov.get("vcf_kind")},
    }
    marker_groups = [m.get("group") for m in markers]
    unsupported_text = "; ".join(
        f"group {g} has {groups[g]['n_covered']} of {groups[g]['n_sites']} sites covered "
        f"(at least {_support_need(groups[g])} needed)"
        for g in GROUPS if not supported[g]
    )

    # Rule 1: input_unusable
    if cov.get("input_error"):
        err = cov["input_error"]
        return _refuse(
            "input_unusable",
            f"The input could not be used: {err.get('message', err.get('code'))}",
            evidence, marker_groups, cov,
        )

    # Rule 2: insufficient_coverage
    frac_text = _pct(frac_cov)
    if variants_only:
        best = max((basis[g] for g in GROUPS if basis[g] is not None), default=None)
        low_panel = (best is None or best < COVERAGE_MIN_FRACTION) and not examined_panel
    else:
        low_panel = frac_cov is None or frac_cov < COVERAGE_MIN_FRACTION or not ranked
    no_marker_cov = totals["n_marker_covered"] == 0
    if low_panel or no_marker_cov:
        parts = []
        if low_panel and variants_only:
            parts.append(
                f"in this variants-only VCF the best group carries "
                f"{_pct(max((basis[g] for g in GROUPS if basis[g] is not None), default=None))} of its panel sites; "
                f"at least {int(COVERAGE_MIN_FRACTION * 100)}% is needed"
            )
        elif low_panel:
            parts.append(
                f"only {totals.get('n_panel_covered')} of {totals.get('n_panel_sites')} panel sites "
                f"({frac_text}) are covered at depth >= {config.MIN_DEPTH}; at least "
                f"{int(COVERAGE_MIN_FRACTION * 100)}% is needed"
                + (f". {unsupported_text}" if unsupported_text else "")
            )
        if no_marker_cov:
            depths = ", ".join(
                f"{m.get('site_id')}={'null' if m.get('depth') is None else m.get('depth')} ({m.get('state')})"
                for m in markers
            )
            parts.append(f"no marker site has usable depth at >= {config.MIN_DEPTH} ({depths})")
        return _refuse(
            "insufficient_coverage",
            "Cannot call: " + "; ".join(parts) + ".",
            evidence, marker_groups, cov,
        )

    # Rule 3: conflicting_markers
    if len(present) >= 2:
        names = ", ".join(f"{m.get('site_id')} (group {m.get('group')})" for m in present)
        return _refuse(
            "conflicting_markers",
            f"Two or more lineage markers present: {names}. This is a possible mixed culture or "
            "cross-contamination. Not picking one.",
            evidence, marker_groups, cov,
        )

    # Rule 4: matches_nothing (CT26 case). Needs examined sites: read counts, or records for most panel sites.
    if (
        (not variants_only or examined_panel)
        and no_marker_present
        and len(markers) == 3
        and all(m.get("state") == "absent" for m in markers)
        and top_f is not None and top_f < MATCH_NOTHING_MAX_FRACTION
    ):
        return _refuse(
            "matches_nothing",
            "Does not match any MC38 lineage in this pilot. All three lineage markers are absent at "
            f"adequate depth and the best panel match is {_pct(top_f)} "
            f"(group {ranked[0][1]}). This may not be MC38 at all, "
            "or it may be a lineage not represented here.",
            evidence, marker_groups, cov,
        )

    # Rule 5: host_dominated_pattern. Needs well-covered panel sites (examined_panel).
    # The wording names the pilot's observation as a possibility to investigate. This tool does not
    # measure expression, so it does not establish host content for this file.
    if (
        (not variants_only or examined_panel)
        and no_marker_present
        and top_f is not None and HOST_MIN_FRACTION <= top_f < DECISIVE_FRACTION
    ):
        return _refuse(
            "host_dominated_pattern",
            f"Panel sites are well covered ({frac_text}) but the best match is weak ({_pct(top_f)}"
            f"{', group ' + top_g if top_g else ''}) with no lineage marker present. One possibility to "
            "investigate: a large share of host immune cells, which lowers the tumour fraction. The pilot "
            "observed high host immune expression (Ptprc/CD45 619 CPM against 13-33 elsewhere) in its "
            "unplaced samples mc38_2023b and mc38_2023c (results/advanced.md). This tool does not measure "
            "expression, so this file's host content is not established here.",
            evidence, marker_groups, cov,
        )

    # Rule 6: marker_panel_disagreement (one marker present, a strict top panel group differs)
    if marker_present is not None and unique_top and top_g != marker_present.get("group"):
        return _refuse(
            "marker_panel_disagreement",
            f"Marker and panel disagree. The marker {marker_present.get('site_id')} says group "
            f"{marker_present.get('group')}, but the top panel is group {top_g} "
            f"({_pct(top_f)}). Not calling.",
            evidence, marker_groups, cov,
        )

    # Rule 7: ambiguous_panels (no strict top, weak top, or no decisive panel signal)
    if not unique_top:
        if top_f == 0:
            reason = (
                "No group carries any panel site: every measured group has 0 carried sites, so the panel gives no "
                "support to any group"
                + (f", and marker {marker_present.get('site_id')} is present but unsupported by the panel."
                   if marker_present is not None else ".")
                + " Not calling."
            )
        else:
            reason = (
                f"Groups {' and '.join(tied_groups)} tie at {_pct(top_f)}; a tie is not resolved by group letter. "
                f"top/second ratio {_ratio_json(ratio)} (needs >= {DECISIVE_RATIO:g}). Not calling."
            )
        return _refuse("ambiguous_panels", reason, evidence, marker_groups, cov)
    if top_f < MIN_TOP_FRACTION_TO_CALL:
        return _refuse(
            "ambiguous_panels",
            f"The top group {top_g} carries only {_pct(top_f)} of its panel, below the "
            f"{_pct(MIN_TOP_FRACTION_TO_CALL)} needed to call. Not calling.",
            evidence, marker_groups, cov,
        )
    if no_marker_present and (top_f < DECISIVE_FRACTION or not ratio_ok):
        return _refuse(
            "ambiguous_panels",
            f"No decisive marker, and the panel signal is not decisive: top fraction {_pct(top_f)} "
            f"(needs >= {_pct(DECISIVE_FRACTION)}), {_ratio_phrase(ratio, top_f, second_f)} (needs >= "
            f"{DECISIVE_RATIO:g}).",
            evidence, marker_groups, cov,
        )
    if second_f is not None and second_f >= DECISIVE_FRACTION and not ratio_ok:
        return _refuse(
            "ambiguous_panels",
            f"Two groups both carry a large share of their panels: {top_g} at {_pct(top_f)} and a second group at "
            f"{_pct(second_f)} ({_ratio_phrase(ratio, top_f, second_f)}, needs >= {DECISIVE_RATIO:g}). This pattern "
            "looks like a mixture, so no group is called.",
            evidence, marker_groups, cov,
        )

    # Rule 8: call
    if marker_present is not None:
        call_group = marker_present.get("group")
        blocking = [m for m in markers if m is not marker_present and m.get("state") != "absent"]
        high = (
            not variants_only
            and top_f >= DECISIVE_FRACTION
            and ratio_ok
            and not blocking
            and call_group != "C"
        )
        confidence = "high" if high else "moderate"
        reason = (
            f"Marker {marker_present.get('site_id')} is present (VAF {_vaf_text(marker_present.get('vaf'))}, "
            f"{marker_present.get('alt_count')} alt reads at depth {marker_present.get('depth')}) and the "
            f"top panel agrees: group {call_group} at {_pct(top_f)}, {_ratio_phrase(ratio, top_f, second_f)}."
        )
        if variants_only:
            reason += (" This is a variants-only VCF: confidence is capped at moderate, because a site with no "
                       "record is unknown rather than reference.")
        elif blocking and not high:
            reason += (
                " Confidence is moderate, not high, because the other lineage markers are not all clean: "
                + "; ".join(
                    f"{m.get('site_id')} is {m.get('state')}"
                    + (f" ({m.get('alt_count')} alt reads at depth {m.get('depth')})"
                       if m.get("state") == "trace" else "")
                    for m in blocking
                )
                + "."
            )
        elif call_group == "C":
            reason += " Group C is capped at moderate because its marker is subclonal."
        elif not high:
            reason += " Confidence is moderate because the panel match is thin or not clearly separated."
    else:
        call_group = top_g
        top_marker = marker_by_group.get(top_g)
        if top_marker is not None and top_marker.get("state") == "absent":
            return _refuse(
                "marker_panel_disagreement",
                f"Panel says group {top_g} ({_pct(top_f)}) but its marker {top_marker.get('site_id')} is "
                f"absent at adequate depth (depth {top_marker.get('depth')}, 0 alt reads; "
                f"{_absence_note(top_marker)}). Not calling.",
                evidence, marker_groups, cov,
            )
        confidence = "moderate"
        marker_note = (
            f"its marker {top_marker.get('site_id')} is {top_marker.get('state')}"
            if top_marker is not None else "no marker is available for it"
        )
        reason = (
            f"No lineage marker present. Panel match is decisive: group {top_g} at {_pct(top_f)}, "
            f"{_ratio_phrase(ratio, top_f, second_f)}; {marker_note}. Confidence is moderate."
        )
        if variants_only:
            reason += " This is a variants-only VCF, so the call is capped at moderate."

    if call_group == "C":
        confidence = "moderate"  # hard cap: subclonal marker

    evidence["call_group"] = call_group
    return LineageCall(
        verdict="call",
        outcome="call",
        rule_number=RULE_NUMBER["call"],
        rule_id="call",
        group=call_group,
        confidence=confidence,
        reason=reason,
        evidence=evidence,
        caveats=_caveats(set(marker_groups) | {call_group}, cov),
    )


def _marker_row(m):
    return {
        "site_id": m.get("site_id"),
        "group": m.get("group"),
        "clonality": m.get("clonality"),
        "chrom": m.get("chrom"),
        "pos": m.get("pos"),
        "ref": m.get("ref"),
        "alt": m.get("alt"),
        "state": m.get("state"),
        "depth": m.get("depth"),
        "ref_count": m.get("ref_count"),
        "alt_count": m.get("alt_count"),
        "vaf": m.get("vaf"),
        "min_vaf": m.get("min_vaf"),
        "base_counts": m.get("base_counts"),
        "absence_strength": m.get("absence_strength"),
        "absence_miss_probability": m.get("absence_miss_probability"),
        "note": m.get("note"),
    }


def _panel_row(s):
    return {
        "group": s["group"],
        "members": list(s.get("members", [])),
        "n_sites": s["n_sites"],
        "n_covered": s["n_covered"],
        "n_carried": s["n_carried"],
        "n_trace": s.get("n_trace"),
        "n_absent": s.get("n_absent"),
        "n_not_covered": s.get("n_not_covered"),
        "n_unusable": s.get("n_unusable"),
        "fraction_carried": s["fraction_carried"],
        "carried_of_sites": s["carried_of_sites"],
        "covered_of_sites": s["covered_of_sites"],
        "fraction_basis": s.get("fraction_basis"),
        "jaccard": s["jaccard"],
        "jaccard_scope": s["jaccard_scope"],
        "jaccard_note": s.get("jaccard_note"),
        "note": s["note"],
    }
