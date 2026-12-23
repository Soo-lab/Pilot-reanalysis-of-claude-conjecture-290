"""Tests for mc38id/mc38id/call.py: the decision rules on synthetic in-memory inputs.

Also covers the API contract that api.py builds on top of call.py (build_report shape,
the evidence endpoint, and CLI exit codes and wording). The panels are replaced with a
small synthetic object, and the VCF inputs are written to a temp directory, so the suite
is fast and does not depend on results/ or on a running server.

Run from mc38id/:  python -m unittest tests.test_call
"""

import contextlib
import email.message
import errno
import io
import json
import logging
import shutil
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock
from urllib.parse import parse_qs, urlparse

from mc38id import api, call, cli, config, panels, server

MARKER_IDS = {"A": "trp53_g260v", "B": "trp53_g239v", "C": "trp53_r242l"}

# (depth, alt_count) used for each state in the synthetic inputs.
STATE_COUNTS = {
    "present": (100, 60),
    "absent": (100, 0),
    "trace": (100, 2),
    "not_covered": (3, 0),
    "contig_absent": (None, None),
    "unknown_from_vcf": (None, None),
    "error": (None, None),
}


class _Group:
    def __init__(self, sites):
        self.sites = list(sites)
        self.members = ["synthetic_member"]
        self.union_size = len(self.sites)
        self.exclusive_size = len(self.sites)


def _build(states, coverage=None):
    """Build (marker_results, panel_scores) for make_call from per-group panel states.

    states: {"A": [...], "B": [...], "C": [...]}. Index 0 of each group is that group's
    Trp53 marker (subclonal for C). Every other index is an ordinary exclusive panel site.
    """
    groups = {}
    genotype_sites = []
    marker_results = []
    for gi, g in enumerate(call.GROUPS):
        keys = []
        for i, state in enumerate(states[g]):
            key = ("chr1", 1000 * (gi + 1) + i, "A", "C")
            keys.append(key)
            depth, alt = STATE_COUNTS[state]
            site = {
                "chrom": key[0], "pos": key[1], "ref": key[2], "alt": key[3],
                "state": state, "depth": depth, "alt_count": alt,
                "vaf": (alt / depth) if depth else None,
                "group": g, "clonality": "clonal", "site_id": None,
            }
            if i == 0:
                site["site_id"] = MARKER_IDS[g]
                site["clonality"] = "subclonal" if g == "C" else "clonal"
                marker_results.append(dict(site))
            genotype_sites.append(site)
        groups[g] = _Group(keys)
    scores = call.score_panels({"sites": genotype_sites}, SimpleNamespace(groups=groups))
    return marker_results, scores


def _decide(states, coverage=None):
    markers, scores = _build(states)
    return call.make_call(markers, scores, coverage or {"input_error": None, "vcf_kind": None})


ABSENT10 = ["absent"] * 10


class RuleTests(unittest.TestCase):
    """One test per decision rule. Each rule fires on its own synthetic input."""

    def assertRefused(self, decision, rule_id):
        self.assertEqual(decision.verdict, "refuse")
        self.assertEqual(decision.rule_id, rule_id)
        self.assertEqual(decision.rule_number, call.RULE_NUMBER[rule_id])
        self.assertIsNone(decision.group)
        self.assertIsNone(decision.confidence)

    def test_rule_1_input_unusable(self):
        d = _decide(
            {"A": ["present"] * 10, "B": ABSENT10, "C": ABSENT10},
            coverage={"input_error": {"code": "contig_mismatch", "message": "no shared contigs"}, "vcf_kind": None},
        )
        self.assertRefused(d, "input_unusable")
        self.assertIn("no shared contigs", d.reason)

    def test_rule_2_insufficient_coverage_when_panel_mostly_not_covered(self):
        d = _decide({"A": ["not_covered"] * 10, "B": ["not_covered"] * 10, "C": ["not_covered"] * 10})
        self.assertRefused(d, "insufficient_coverage")

    def test_rule_2_insufficient_coverage_when_no_marker_has_depth(self):
        d = _decide({
            "A": ["not_covered"] + ["present"] * 9,
            "B": ["not_covered"] + ["absent"] * 9,
            "C": ["not_covered"] + ["absent"] * 9,
        })
        self.assertRefused(d, "insufficient_coverage")
        self.assertIn("no marker site has usable depth", d.reason)

    def test_rule_3_conflicting_markers_never_picks_one(self):
        d = _decide({
            "A": ["present"] * 8 + ["absent"] * 2,
            "B": ["present"] + ["absent"] * 9,
            "C": ABSENT10,
        })
        self.assertRefused(d, "conflicting_markers")
        self.assertIn("trp53_g260v", d.reason)
        self.assertIn("trp53_g239v", d.reason)
        self.assertIn("Not picking one", d.reason)

    def test_rule_4_matches_nothing_when_all_markers_absent_and_panel_empty(self):
        d = _decide({"A": ABSENT10, "B": ABSENT10, "C": ABSENT10})
        self.assertRefused(d, "matches_nothing")
        self.assertIn("Does not match any MC38 lineage", d.reason)

    def test_rule_5_host_dominated_pattern(self):
        d = _decide({
            "A": ["absent"] + ["present"] * 2 + ["absent"] * 7,   # 2 of 10 = 0.20
            "B": ABSENT10,
            "C": ABSENT10,
        })
        self.assertRefused(d, "host_dominated_pattern")
        self.assertIn("mc38_2023b", d.reason)

    def test_rule_6_marker_panel_disagreement(self):
        d = _decide({
            "A": ["absent"] + ["present"] * 7 + ["absent"] * 2,   # top panel, 0.70
            "B": ["present"] + ["absent"] * 9,                    # marker says B, 0.10
            "C": ABSENT10,
        })
        self.assertRefused(d, "marker_panel_disagreement")
        self.assertIn("Not calling", d.reason)

    def test_rule_7_ambiguous_panels_without_decisive_marker(self):
        d = _decide({
            "A": ["absent"] + ["present"] * 5 + ["absent"] * 4,              # 5 of 10 = 0.50
            "B": ["absent"] + ["present"] * 2 + ["absent"] + ["not_covered"] * 6,  # 2 of 4 = 0.50
            "C": ["not_covered"] * 10,
        })
        self.assertRefused(d, "ambiguous_panels")
        self.assertIn("ratio", d.reason)

    def test_rule_8_call_with_present_marker_is_high_when_panel_decisive(self):
        d = _decide({
            "A": ["present"] + ["present"] * 7 + ["absent"] * 2,   # 8 of 10 = 0.80
            "B": ABSENT10,
            "C": ABSENT10,
        })
        self.assertEqual(d.verdict, "call")
        self.assertEqual(d.rule_id, "call")
        self.assertEqual(d.rule_number, call.RULE_NUMBER["call"])
        self.assertEqual(d.group, "A")
        self.assertEqual(d.confidence, "high")
        self.assertEqual(d.outcome, "call")

    def test_rule_8_call_without_marker_is_moderate_when_top_marker_not_covered(self):
        d = _decide({
            "A": ["not_covered"] + ["present"] * 8 + ["absent"],   # 8 of 9 = 0.89
            "B": ABSENT10,
            "C": ABSENT10,
        })
        self.assertEqual(d.verdict, "call")
        self.assertEqual(d.group, "A")
        self.assertEqual(d.confidence, "moderate")

    def test_rule_8_refuses_when_panel_says_group_but_its_marker_is_absent(self):
        d = _decide({
            "A": ["absent"] + ["present"] * 8 + ["absent"],
            "B": ABSENT10,
            "C": ABSENT10,
        })
        self.assertRefused(d, "marker_panel_disagreement")
        self.assertIn("is absent at adequate depth", d.reason)

    def test_every_rule_number_is_the_documented_one(self):
        self.assertEqual([num for num, _ in call.RULES], list(range(1, 9)))
        self.assertEqual(call.RULE_NUMBER["call"], 8)


class GroupCConfidenceTests(unittest.TestCase):
    """Group C is hard-capped at moderate. High is never reachable for C."""

    def test_group_c_with_present_marker_and_decisive_panel_is_moderate(self):
        d = _decide({
            "A": ABSENT10,
            "B": ABSENT10,
            "C": ["present"] * 10,   # marker present, panel 1.0, second group 0: would be high
        })
        self.assertEqual(d.verdict, "call")
        self.assertEqual(d.group, "C")
        self.assertEqual(d.confidence, "moderate")

    def test_group_c_without_marker_is_moderate(self):
        d = _decide({
            "A": ABSENT10,
            "B": ABSENT10,
            "C": ["not_covered"] + ["present"] * 9,
        })
        self.assertEqual(d.verdict, "call")
        self.assertEqual(d.group, "C")
        self.assertEqual(d.confidence, "moderate")

    def test_group_c_caveat_is_attached_to_group_c_calls(self):
        d = _decide({"A": ABSENT10, "B": ABSENT10, "C": ["present"] * 10})
        self.assertIn(call.CAVEAT_GROUP_C[0], d.caveats)

    def test_group_c_caveat_stays_on_group_a_calls_because_marker_c_was_evaluated(self):
        # The caveat lists every group whose marker was evaluated. The C marker is always evaluated.
        d = _decide({"A": ["present"] * 10, "B": ABSENT10, "C": ABSENT10})
        self.assertEqual(d.group, "A")
        self.assertIn(call.CAVEAT_GROUP_C[0], d.caveats)


class DecisionOutputTests(unittest.TestCase):
    def test_variants_only_caveat_is_added_for_variants_only_input(self):
        markers, scores = _build({"A": ["present"] * 10, "B": ABSENT10, "C": ABSENT10})
        d = call.make_call(markers, scores, {"input_error": None, "vcf_kind": "variants_only"})
        self.assertIn(call.CAVEAT_VARIANTS_ONLY[0], d.caveats)

    def test_decision_dict_is_json_serialisable_with_infinite_ratio(self):
        # top/second ratio is inf when the second group carries nothing. It must not leak
        # into JSON as Infinity.
        d = _decide({"A": ["present"] + ["present"] * 7 + ["absent"] * 2, "B": ABSENT10, "C": ABSENT10})
        text = json.dumps(d.to_dict())
        self.assertNotIn("Infinity", text)
        self.assertEqual(d.to_dict()["rule"], {"number": 8, "id": "call"})

    def test_to_dict_keeps_verdict_string_and_rule_object(self):
        d = _decide({"A": ["present"] * 10, "B": ABSENT10, "C": ABSENT10})
        as_dict = d.to_dict()
        self.assertEqual(as_dict["verdict"], "call")
        self.assertEqual(as_dict["rule"], {"number": 8, "id": "call"})


class PanelScoringTests(unittest.TestCase):
    def test_zero_denominator_gives_none_not_zero(self):
        _, scores = _build({"A": ["not_covered"] * 10, "B": ABSENT10, "C": ABSENT10})
        self.assertIsNone(scores["A"]["fraction_carried"])
        self.assertEqual(scores["A"]["n_covered"], 0)
        self.assertEqual(scores["B"]["fraction_carried"], 0.0)

    def test_fraction_carried_uses_covered_sites_as_denominator(self):
        _, scores = _build({"A": ["present"] * 4 + ["absent"] * 2 + ["not_covered"] * 4, "B": ABSENT10, "C": ABSENT10})
        self.assertEqual(scores["A"]["n_covered"], 6)
        self.assertEqual(scores["A"]["n_carried"], 4)
        self.assertAlmostEqual(scores["A"]["fraction_carried"], 4 / 6)


# ---------------------------------------------------------------------------
# API contract: build_report() shape, evidence endpoint, CLI behaviour.
# ---------------------------------------------------------------------------

PANEL_BASE = {"A": 1000001, "B": 2000001, "C": 3000001}
EXTRA_PANEL_SITES = 4   # exclusive non-marker sites per group, in addition to the marker


def _marker_positions():
    marker_sites = {m["site_id"]: m for m in api.load_marker_sites()}
    return {g: marker_sites[mid] for g, mid in MARKER_IDS.items()}


def _synthetic_panels(vcf_path):
    """Stand-in for panels.derive_panels(): marker + EXTRA_PANEL_SITES exclusive sites per group."""
    markers = _marker_positions()
    groups = {}
    for g in call.GROUPS:
        m = markers[g]
        keys = [(m["chrom"], m["pos"], m["ref"], m["alt"])]
        keys += [("11", PANEL_BASE[g] + i, "A", "C") for i in range(EXTRA_PANEL_SITES)]
        groups[g] = SimpleNamespace(members=["synthetic_member"], union_size=len(keys),
                                    exclusive_size=len(keys), sites=keys)
    return SimpleNamespace(
        available=True, error=None, vcf_path=str(vcf_path), vcf_size=1, vcf_mtime=0.0,
        groups_path="synthetic", groups_mtime=0.0, source_sample_count=0, sample_groups={},
        skipped=[], groups=groups, all_sites=[], checks=[], duplicate_sites=0,
        unusable_sites=0, from_cache=False, cache_key=None,
    )


def _write_vcf(path, marker_ad, panel_ad):
    """Sites-only VCF on contig 11. marker_ad: {group: (ref, alt)}; panel_ad: {group: (ref, alt)}."""
    markers = _marker_positions()
    lines = [
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=11,length=200000000>\n",
        '##INFO=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    ]
    for g in call.GROUPS:
        m = markers[g]
        ad = marker_ad[g]
        lines.append(f"11\t{m['pos']}\t.\t{m['ref']}\t{m['alt']}\t50\tPASS\tAD={ad[0]},{ad[1]}\n")
        for i in range(EXTRA_PANEL_SITES):
            ad = panel_ad[g]
            lines.append(f"11\t{PANEL_BASE[g] + i}\t.\tA\tC\t50\tPASS\tAD={ad[0]},{ad[1]}\n")
    Path(path).write_text("".join(lines), encoding="utf-8")
    return Path(path)


class ReportContractTests(unittest.TestCase):
    """build_report() emits the agreed contract. Panels are synthetic; VCF inputs are temporary."""

    @classmethod
    def setUpClass(cls):
        cls._tmp = Path(tempfile.mkdtemp(prefix="mc38id_contract_test_"))
        # Marker A and B absent, marker C present (subclonal), panel C fully carried.
        cls.called_vcf = _write_vcf(
            cls._tmp / "called.vcf",
            marker_ad={"A": (153, 0), "B": (120, 0), "C": (124, 15)},
            panel_ad={"A": (50, 0), "B": (50, 0), "C": (40, 20)},
        )
        # Every marker absent at depth and every panel site absent: matches nothing.
        cls.refused_vcf = _write_vcf(
            cls._tmp / "refused.vcf",
            marker_ad={"A": (153, 0), "B": (120, 0), "C": (175, 0)},
            panel_ad={"A": (50, 0), "B": (50, 0), "C": (50, 0)},
        )

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls._tmp, ignore_errors=True)

    def _report(self, path):
        with mock.patch.object(api.panels, "derive_panels", return_value=_synthetic_panels(path)):
            return api.build_report(path)

    def test_verdict_is_an_object_with_the_agreed_keys(self):
        report = self._report(self.called_vcf)
        self.assertEqual(set(report["verdict"]), {"called", "group", "confidence", "rule", "reason"})
        self.assertIs(report["verdict"]["called"], True)
        self.assertEqual(report["verdict"]["group"], "C")
        self.assertEqual(report["verdict"]["confidence"], "moderate")
        self.assertEqual(report["verdict"]["rule"], "call")
        self.assertIsInstance(report["verdict"]["reason"], str)

    def test_verdict_kind_and_decision_keep_the_old_values(self):
        report = self._report(self.called_vcf)
        self.assertEqual(report["verdict_kind"], "call")
        self.assertEqual(report["decision"]["verdict"], "call")
        self.assertEqual(report["decision"]["rule"], {"number": 8, "id": "call"})
        self.assertEqual(report["outcome"], "call")

    def test_refusal_verdict_object(self):
        report = self._report(self.refused_vcf)
        self.assertIs(report["verdict"]["called"], False)
        self.assertIsNone(report["verdict"]["group"])
        self.assertIsNone(report["verdict"]["confidence"])
        self.assertEqual(report["verdict"]["rule"], "matches_nothing")
        self.assertEqual(report["verdict_kind"], "refuse")

    def test_panels_is_an_ordered_array_with_group_field(self):
        report = self._report(self.called_vcf)
        self.assertIsInstance(report["panels"], list)
        self.assertEqual([p["group"] for p in report["panels"]], ["A", "B", "C"])
        self.assertEqual(set(report["panels_by_group"]), {"A", "B", "C"})
        self.assertEqual(report["panels_by_group"]["C"], report["panels"][2])

    def test_caveats_at_top_level_match_decision_caveats(self):
        report = self._report(self.called_vcf)
        self.assertTrue(report["caveats"])
        self.assertEqual(report["caveats"], report["decision"]["caveats"])

    def test_markers_carry_gene_and_protein_change(self):
        report = self._report(self.called_vcf)
        pairs = {(m["gene"], m["protein_change"]) for m in report["markers"]}
        self.assertEqual(pairs, {("Trp53", "G260V"), ("Trp53", "G239V"), ("Trp53", "R242L")})

    def test_existing_keys_are_kept(self):
        report = self._report(self.called_vcf)
        for key in ("tool", "decision", "input", "input_error", "vcf", "n_sites_requested", "elapsed_s",
                    "totals", "jaccard_scope", "sites", "panel_source", "thresholds", "outcome"):
            self.assertIn(key, report)
        self.assertIn("NOT genome-wide", report["jaccard_scope"])

    def test_report_is_json_serialisable(self):
        json.dumps(self._report(self.called_vcf), default=str)

    def test_panels_handler_status_follows_availability(self):
        with mock.patch.object(api, "panels_payload", return_value={"available": True, "error": None}):
            self.assertEqual(api.panels_handler(None, None)[0], 200)
        with mock.patch.object(api, "panels_payload",
                               return_value={"error": {"code": "panels_unavailable", "message": "gone"}}):
            self.assertEqual(api.panels_handler(None, None)[0], 503)

    def test_panels_unavailable_returns_error_envelope(self):
        broken = _synthetic_panels(self.called_vcf)
        broken.available = False
        broken.error = "panels missing for test"
        with mock.patch.object(api.panels, "derive_panels", return_value=broken):
            report = api.build_report(self.called_vcf)
        self.assertEqual(report["error"]["code"], "panels_unavailable")


class EvidenceHandlerTests(unittest.TestCase):
    NAMES = (
        "similarity_real", "similarity_shuffled", "germline_discordance", "spectrum",
        "signatures_96", "signature_fit", "expression_by_group", "expression_cpm",
        "hotspots", "groups", "sample_table",
    )
    ENVELOPE_KEYS = frozenset({"available", "path", "error", "mtime", "mtime_iso", "size", "data"})

    def test_every_known_name_returns_the_loader_envelope(self):
        for name in self.NAMES:
            status, payload = api.evidence_handler(name, None)
            self.assertEqual(status, 200, name)
            self.assertEqual(set(payload), self.ENVELOPE_KEYS, name)
            self.assertIsInstance(payload["available"], bool, name)

    def test_unknown_name_is_404_with_json_error(self):
        status, payload = api.evidence_handler("ena_search", None)
        self.assertEqual(status, 404)
        self.assertEqual(payload["error"], "unknown evidence name")
        self.assertEqual(payload["allowed"], list(self.NAMES))

    def test_empty_name_is_404(self):
        status, _ = api.evidence_handler("", None)
        self.assertEqual(status, 404)

    def test_envelope_matches_loader_output_exactly(self):
        from mc38id import evidence
        _, payload = api.evidence_handler("spectrum", None)
        direct = evidence.load_spectrum()
        self.assertEqual(payload["available"], direct["available"])
        self.assertEqual(payload["path"], direct["path"])
        self.assertEqual(payload["data"], direct["data"])


class CliTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._tmp = Path(tempfile.mkdtemp(prefix="mc38id_cli_test_"))
        cls.refused_vcf = _write_vcf(
            cls._tmp / "refused_cli.vcf",
            marker_ad={"A": (153, 0), "B": (120, 0), "C": (175, 0)},
            panel_ad={"A": (50, 0), "B": (50, 0), "C": (50, 0)},
        )

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls._tmp, ignore_errors=True)

    def test_vaf_is_em_dash_when_depth_is_zero(self):
        self.assertEqual(cli._vaf({"depth": 0, "vaf": None, "state": "not_covered"}), cli.DASH)
        self.assertEqual(cli._vaf({"depth": None, "vaf": None, "state": "contig_absent"}), cli.DASH)

    def test_vaf_is_em_dash_for_not_covered_even_with_depth(self):
        self.assertEqual(cli._vaf({"depth": 3, "vaf": 0.0, "state": "not_covered"}), cli.DASH)

    def test_vaf_zero_is_printed_only_with_real_depth(self):
        self.assertEqual(cli._vaf({"depth": 164, "vaf": 0.0, "state": "absent"}), "0.000")

    def test_absent_and_not_covered_have_clearly_different_wording(self):
        absent = cli._reading({"state": "absent", "depth": 164, "alt_count": 0})
        low = cli._reading({"state": "not_covered", "depth": 3, "alt_count": 0})
        self.assertEqual(absent, "0 alt reads at 164x: strong evidence of absence")
        self.assertEqual(low, "depth 3: not covered, no evidence either way")

    def test_missing_input_file_exits_one(self):
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            rc = cli.main(["report", str(self._tmp / "no_such_reads.cram")])
        self.assertEqual(rc, 1)
        self.assertIn("no file at", err.getvalue())

    def test_refusal_exits_zero_and_json_matches_contract(self):
        out = io.StringIO()
        panels_stub = _synthetic_panels(self.refused_vcf)
        with mock.patch.object(api.panels, "derive_panels", return_value=panels_stub), \
                contextlib.redirect_stdout(out):
            rc = cli.main(["report", str(self.refused_vcf), "--json"])
        self.assertEqual(rc, 0)
        payload = json.loads(out.getvalue())
        self.assertIs(payload["verdict"]["called"], False)
        self.assertEqual(payload["verdict"]["rule"], "matches_nothing")

    def test_human_report_labels_jaccard_as_pilot_scope(self):
        out = io.StringIO()
        panels_stub = _synthetic_panels(self.refused_vcf)
        with mock.patch.object(api.panels, "derive_panels", return_value=panels_stub), \
                contextlib.redirect_stdout(out):
            rc = cli.main(["report", str(self.refused_vcf)])
        text = out.getvalue()
        self.assertEqual(rc, 0)
        self.assertIn("Verdict:    no call (refused)", text)
        self.assertIn("Jaccard (this pilot's panel sites only)", text)
        self.assertIn("NOT genome-wide", text)
        self.assertIn("0 alt reads at 153x: strong evidence of absence", text)


# ---------------------------------------------------------------------------
# Lineage checker: JSON request bodies, /api/check fields, body guards.
# ---------------------------------------------------------------------------

class _FakeRequest:
    """Stands in for server.Handler: borrows the real dispatch and body-reading methods."""

    _api = server.Handler._api
    _read_body = server.Handler._read_body

    def __init__(self, headers, body):
        self.headers = headers
        self.rfile = io.BytesIO(body)
        self.sent = None

    def _send_json(self, status, payload):
        self.sent = (status, payload)


def _dispatch(method, url, body=b"", content_type="application/json", length=True, extra=None):
    """Run a request through server.Handler's real _api path. Returns (status, payload)."""
    headers = email.message.Message()
    if content_type is not None:
        headers["Content-Type"] = content_type
    if length:
        headers["Content-Length"] = str(len(body))
    for key, value in (extra or {}).items():
        headers[key] = value
    req = _FakeRequest(headers, body)
    parsed = urlparse(url)
    req._api(method, parsed.path, parse_qs(parsed.query))
    return req.sent


def _echo(arg, query, body=None):
    return 200, {"arg": arg, "query": query, "body": body}


class ServerBodyTests(unittest.TestCase):
    def setUp(self):
        patcher = mock.patch.dict(server.ROUTES, {
            "/api/echo": (("POST", "GET"), _echo),
        })
        patcher.start()
        self.addCleanup(patcher.stop)

    def test_json_object_body_is_passed_to_handler(self):
        status, payload = _dispatch("POST", "/api/echo?x=1", b'{"path": "/a.cram"}')
        self.assertEqual(status, 200)
        self.assertEqual(payload["body"], {"path": "/a.cram"})
        self.assertEqual(payload["query"], {"x": ["1"]})

    def test_post_without_body_gives_empty_dict(self):
        status, payload = _dispatch("POST", "/api/echo", b"", length=False, content_type=None)
        self.assertEqual(status, 200)
        self.assertEqual(payload["body"], {})

    def test_zero_length_body_gives_empty_dict(self):
        status, payload = _dispatch("POST", "/api/echo", b"", content_type=None)
        self.assertEqual(payload["body"], {})

    def test_get_does_not_read_a_body(self):
        status, payload = _dispatch("GET", "/api/echo", b"", content_type=None)
        self.assertEqual(status, 200)
        self.assertEqual(payload["body"], {})

    def test_malformed_json_is_400_json_error(self):
        status, payload = _dispatch("POST", "/api/echo", b'{"path": ')
        self.assertEqual(status, 400)
        self.assertEqual(payload["error"], "malformed JSON body")
        self.assertIn("detail", payload)
        self.assertEqual(set(payload), {"error", "detail"})

    def test_json_array_body_is_400(self):
        status, payload = _dispatch("POST", "/api/echo", b'["/a.cram"]')
        self.assertEqual(status, 400)
        self.assertEqual(payload["detail"], "the body must be a JSON object")

    def test_invalid_utf8_body_is_400(self):
        status, payload = _dispatch("POST", "/api/echo", b'{"path": "\xff\xfe"}')
        self.assertEqual(status, 400)
        self.assertEqual(payload["error"], "malformed JSON body")

    def test_deeply_nested_json_is_400_not_a_crash(self):
        status, payload = _dispatch("POST", "/api/echo", b"[" * 100000)
        self.assertEqual(status, 400)
        self.assertEqual(payload["error"], "malformed JSON body")

    def test_oversized_body_is_413_and_not_read(self):
        too_big = server.MAX_BODY_BYTES + 1
        req = _FakeRequest(self._headers(too_big), b"")
        req._api("POST", "/api/echo", {})
        self.assertEqual(req.sent[0], 413)
        self.assertEqual(req.rfile.tell(), 0)

    def test_wrong_content_type_is_415(self):
        status, payload = _dispatch("POST", "/api/echo", b'{"path": "x"}', content_type="text/plain")
        self.assertEqual(status, 415)
        self.assertEqual(payload["error"], "unsupported media type")

    def test_content_type_parameters_are_ignored(self):
        status, payload = _dispatch("POST", "/api/echo", b'{"path": "x"}',
                                    content_type="Application/JSON; charset=utf-8")
        self.assertEqual(status, 200)
        self.assertEqual(payload["body"], {"path": "x"})

    def test_non_numeric_content_length_is_400(self):
        status, payload = _dispatch("POST", "/api/echo", b"", length=False, content_type=None,
                                    extra={"Content-Length": "abc"})
        self.assertEqual(status, 400)
        self.assertEqual(payload["error"], "invalid Content-Length")

    def test_negative_content_length_is_400(self):
        status, payload = _dispatch("POST", "/api/echo", b"", length=False, content_type=None,
                                    extra={"Content-Length": "-5"})
        self.assertEqual(status, 400)
        self.assertEqual(payload["error"], "invalid Content-Length")

    def test_chunked_body_without_length_is_411(self):
        status, payload = _dispatch("POST", "/api/echo", b"", length=False,
                                    extra={"Transfer-Encoding": "chunked"})
        self.assertEqual(status, 411)
        self.assertEqual(payload["error"], "length required")

    def test_short_body_is_400_incomplete(self):
        headers = self._headers(50)
        req = _FakeRequest(headers, b'{"a": 1}')
        req._api("POST", "/api/echo", {})
        self.assertEqual(req.sent[0], 400)
        self.assertEqual(req.sent[1]["error"], "incomplete request body")

    def test_put_on_post_only_route_is_405_not_501(self):
        status, payload = _dispatch("PUT", "/api/echo", b"{}")
        self.assertEqual(status, 405)
        self.assertEqual(payload["allowed"], ["POST", "GET"])

    def test_handler_exception_is_500_json(self):
        def boom(arg, query, body=None):
            raise RuntimeError("kaput")
        with mock.patch.dict(server.ROUTES, {"/api/boom": (("POST",), boom)}):
            status, payload = _dispatch("POST", "/api/boom", b"{}")
        self.assertEqual(status, 500)
        self.assertEqual(payload, {"error": "internal error", "detail": "kaput"})

    @staticmethod
    def _headers(length):
        headers = email.message.Message()
        headers["Content-Type"] = "application/json"
        headers["Content-Length"] = str(length)
        return headers


class CheckHandlerTests(unittest.TestCase):
    """POST /api/check reads path, ref and sample from the JSON body, with query fallback."""

    @classmethod
    def setUpClass(cls):
        cls._tmp = Path(tempfile.mkdtemp(prefix="mc38id_check_test_"))
        cls.input = cls._tmp / "sample.cram"
        cls.input.write_bytes(b"")  # check_handler only needs is_file(); build_report is mocked

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls._tmp, ignore_errors=True)

    def setUp(self):
        patcher = mock.patch.object(api, "build_report", return_value={"outcome": "refused"})
        self.build = patcher.start()
        self.addCleanup(patcher.stop)

    def test_body_fields_reach_build_report(self):
        status, _ = api.check_handler(None, {}, {"path": str(self.input), "ref": "/r.fa", "sample": "S1"})
        self.assertEqual(status, 200)
        self.build.assert_called_once_with(Path(str(self.input)), ref="/r.fa", sample="S1")

    def test_query_string_is_the_fallback(self):
        status, _ = api.check_handler(None, {"path": [str(self.input)], "ref": ["/q.fa"]}, {})
        self.assertEqual(status, 200)
        self.build.assert_called_once_with(Path(str(self.input)), ref="/q.fa", sample=None)

    def test_body_wins_over_query(self):
        status, _ = api.check_handler(None, {"path": ["/does/not/exist.cram"]},
                                      {"path": str(self.input)})
        self.assertEqual(status, 200)

    def test_empty_body_path_falls_back_to_query(self):
        status, _ = api.check_handler(None, {"path": [str(self.input)]}, {"path": "   "})
        self.assertEqual(status, 200)

    def test_missing_path_is_400_with_clear_message(self):
        for query, body in (({}, {}), (None, None), ({}, {"ref": "/r.fa"})):
            with self.subTest(query=query, body=body):
                status, payload = api.check_handler(None, query, body)
                self.assertEqual(status, 400)
                self.assertEqual(payload["error"], "missing path")
                self.assertIn('"path"', payload["detail"])
        self.build.assert_not_called()

    def test_non_string_fields_are_400(self):
        for field in ("path", "ref", "sample"):
            with self.subTest(field=field):
                status, payload = api.check_handler(None, {}, {"path": str(self.input), field: 5})
                self.assertEqual(status, 400)
                self.assertEqual(payload["error"], "invalid field")
                self.assertEqual(payload["detail"], f"{field} must be a string")

    def test_nul_byte_in_path_is_400(self):
        status, payload = api.check_handler(None, {}, {"path": "/tmp/a\x00b.cram"})
        self.assertEqual(status, 400)
        self.assertEqual(payload["error"], "invalid path")

    def test_missing_file_is_404(self):
        status, payload = api.check_handler(None, {}, {"path": str(self.input) + ".nope"})
        self.assertEqual(status, 404)
        self.assertEqual(payload["error"], "file not found")

    def test_input_unusable_is_422_and_report_error_is_503(self):
        self.build.return_value = {"outcome": "input_unusable"}
        self.assertEqual(api.check_handler(None, {}, {"path": str(self.input)})[0], 422)
        self.build.return_value = {"error": {"code": "panels_unavailable", "message": "gone"}}
        self.assertEqual(api.check_handler(None, {}, {"path": str(self.input)})[0], 503)

    def test_post_with_json_body_over_http_dispatch(self):
        body = json.dumps({"path": str(self.input), "ref": "/r.fa"}).encode("utf-8")
        status, payload = _dispatch("POST", "/api/check", body)
        self.assertEqual(status, 200)
        self.assertEqual(payload, {"outcome": "refused"})
        self.build.assert_called_once_with(Path(str(self.input)), ref="/r.fa", sample=None)

    def test_post_with_no_body_and_no_query_is_400_missing_path(self):
        status, payload = _dispatch("POST", "/api/check", b"", content_type=None)
        self.assertEqual(status, 400)
        self.assertEqual(payload["error"], "missing path")

    def test_post_with_malformed_body_never_reaches_build_report(self):
        status, payload = _dispatch("POST", "/api/check", b"{oops")
        self.assertEqual(status, 400)
        self.assertEqual(payload["error"], "malformed JSON body")
        self.build.assert_not_called()


# ---------------------------------------------------------------------------
# Panel fraction_of_all and the top-level coverage object.
# ---------------------------------------------------------------------------

class CoverageContractTests(unittest.TestCase):
    STATE_CYCLE = ["present", "absent", "trace", "not_covered", "contig_absent"]

    @classmethod
    def setUpClass(cls):
        cls._tmp = Path(tempfile.mkdtemp(prefix="mc38id_coverage_test_"))
        cls.vcf = _write_vcf(
            cls._tmp / "called.vcf",
            marker_ad={"A": (153, 0), "B": (120, 0), "C": (124, 15)},
            panel_ad={"A": (50, 0), "B": (50, 0), "C": (40, 20)},
        )

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls._tmp, ignore_errors=True)

    def _report(self):
        with mock.patch.object(api.panels, "derive_panels", return_value=_synthetic_panels(self.vcf)):
            return api.build_report(self.vcf)

    def test_fraction_of_all_is_the_carried_of_sites_quantity(self):
        report = self._report()
        for row in report["panels"]:
            with self.subTest(group=row["group"]):
                self.assertIn("fraction_of_all", row)
                self.assertEqual(row["fraction_of_all"], row["carried_of_sites"])
                self.assertEqual(row["fraction_of_all"], row["n_carried"] / row["n_sites"])
        for row in report["panels_by_group"].values():
            self.assertEqual(row["fraction_of_all"], row["carried_of_sites"])

    def test_coverage_object_has_the_agreed_keys(self):
        report = self._report()
        self.assertEqual(set(report["coverage"]), {
            "min_depth", "n_panel_sites", "n_panel_covered", "covered_fraction",
            "n_covered", "n_carried", "n_trace", "n_absent", "n_not_covered", "n_unresolved",
        })
        self.assertIn("totals", report)
        json.dumps(report["coverage"])

    def test_coverage_mirrors_totals_and_reconciles(self):
        report = self._report()
        cov, totals = report["coverage"], report["totals"]
        self.assertEqual(cov["min_depth"], config.MIN_DEPTH)
        self.assertEqual(cov["n_panel_sites"], totals["n_panel_sites"])
        self.assertEqual(cov["n_panel_covered"], totals["n_panel_covered"])
        self.assertEqual(cov["covered_fraction"], totals["panel_covered_fraction"])
        self.assertEqual(cov["n_covered"], cov["n_panel_covered"])
        self.assertEqual(cov["n_covered"], cov["n_trace"] + cov["n_absent"] + cov["n_carried"])
        self.assertEqual(cov["n_covered"] + cov["n_not_covered"] + cov["n_unresolved"], cov["n_panel_sites"])

    def test_coverage_counts_are_the_sum_over_panels(self):
        report = self._report()
        for key in ("n_covered", "n_trace", "n_absent", "n_not_covered"):
            with self.subTest(key=key):
                self.assertEqual(report["coverage"][key], sum(r[key] for r in report["panels"]))

    def test_coverage_from_hand_built_states_matches_exact_counts(self):
        panels_obj = _synthetic_panels(self.vcf)
        sites = []
        expected = {"present": 0, "absent": 0, "trace": 0, "not_covered": 0, "contig_absent": 0}
        for g in call.GROUPS:
            for i, (chrom, pos, ref, alt) in enumerate(panels_obj.groups[g].sites):
                state = self.STATE_CYCLE[i % len(self.STATE_CYCLE)]
                expected[state] += 1
                sites.append({"chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "state": state})
        scores = call.score_panels({"sites": sites}, panels_obj)
        cov = api._coverage(scores)
        n = sum(expected.values())
        self.assertEqual(cov["n_panel_sites"], n)
        self.assertEqual(cov["n_covered"], expected["present"] + expected["absent"] + expected["trace"])
        self.assertEqual(cov["n_panel_covered"], cov["n_covered"])
        self.assertEqual(cov["n_carried"], expected["present"])
        self.assertEqual(cov["n_trace"], expected["trace"])
        self.assertEqual(cov["n_absent"], expected["absent"])
        self.assertEqual(cov["n_not_covered"], expected["not_covered"])
        self.assertEqual(cov["n_unresolved"], expected["contig_absent"])
        self.assertEqual(cov["covered_fraction"], cov["n_covered"] / n)

    def test_zero_panel_sites_gives_none_fraction_not_zero(self):
        empty = _synthetic_panels(self.vcf)
        for g in call.GROUPS:
            empty.groups[g].sites = []
        scores = call.score_panels({"sites": []}, empty)
        cov = api._coverage(scores)
        self.assertIsNone(cov["covered_fraction"])
        self.assertEqual(cov["n_panel_sites"], 0)


# ---------------------------------------------------------------------------
# Skipped-sample warnings: muted on the API path only, the data stays in panel_source.skipped.
# ---------------------------------------------------------------------------

class SkippedSampleWarningTests(unittest.TestCase):
    @staticmethod
    def _fake_derive(*_args, **_kwargs):
        panels.log.warning("Skipped sample %s: %s", "out_B16", "listed in groups.tsv but not present in the VCF; skipped")
        panels.log.warning("Could not write the panel cache to %s (%s); continuing without it.", "/x", "denied")
        return SimpleNamespace(available=False, error="stub")

    def test_skipped_sample_line_is_not_written_to_stderr(self):
        err = io.StringIO()
        with mock.patch.object(api.panels, "derive_panels", side_effect=self._fake_derive), \
                contextlib.redirect_stderr(err):
            api._derive_panels()
        self.assertNotIn("Skipped sample", err.getvalue())

    def test_other_panels_warnings_still_reach_stderr(self):
        err = io.StringIO()
        with mock.patch.object(api.panels, "derive_panels", side_effect=self._fake_derive), \
                contextlib.redirect_stderr(err):
            api._derive_panels()
        self.assertIn("Could not write the panel cache", err.getvalue())

    def test_filter_is_removed_after_the_call_even_on_error(self):
        before = list(panels.log.filters)
        with mock.patch.object(api.panels, "derive_panels", side_effect=RuntimeError("boom")):
            with self.assertRaises(RuntimeError):
                api._derive_panels()
        self.assertEqual(list(panels.log.filters), before)

    def test_panels_logger_still_records_skipped_samples_outside_the_api(self):
        with self.assertLogs("mc38id.panels", level=logging.WARNING) as cm:
            panels.log.warning("Skipped sample %s: %s", "out_B16", "x")
        self.assertEqual(len(cm.output), 1)



# ---------------------------------------------------------------------------
# Critical fix round: variants-only panels, zero/tied support, per-group gate,
# high-confidence guards, and marker states that must block a call.
# ---------------------------------------------------------------------------

def _build_variants_only(states):
    """Like _build, but scores the panels as a variants-only VCF (no absent sites exist there)."""
    groups = {}
    genotype_sites = []
    marker_results = []
    for gi, g in enumerate(call.GROUPS):
        keys = []
        for i, state in enumerate(states[g]):
            key = ("chr1", 1000 * (gi + 1) + i, "A", "C")
            keys.append(key)
            depth, alt = STATE_COUNTS[state]
            site = {
                "chrom": key[0], "pos": key[1], "ref": key[2], "alt": key[3],
                "state": state, "depth": depth, "alt_count": alt,
                "vaf": (alt / depth) if depth else None,
                "group": g, "clonality": "clonal", "site_id": None,
            }
            if i == 0:
                site["site_id"] = MARKER_IDS[g]
                site["clonality"] = "subclonal" if g == "C" else "clonal"
                marker_results.append(dict(site))
            genotype_sites.append(site)
        groups[g] = _Group(keys)
    scores = call.score_panels(
        {"sites": genotype_sites, "vcf": {"kind": "variants_only"}}, SimpleNamespace(groups=groups)
    )
    return marker_results, scores


def _decide_variants_only(states):
    markers, scores = _build_variants_only(states)
    return call.make_call(markers, scores, {"input_error": None, "vcf_kind": "variants_only"})


class VariantsOnlyPanelTests(unittest.TestCase):
    """A variants-only VCF has records only where the sample carries a site. Its fractions are
    ~1.00 by construction, so the panel must never be read as a fraction of examined sites."""

    def test_fraction_carried_is_none_for_variants_only(self):
        _, scores = _build_variants_only({"A": ["present"] * 10, "B": ["unknown_from_vcf"] * 10,
                                          "C": ["unknown_from_vcf"] * 10})
        self.assertIsNone(scores["A"]["fraction_carried"])
        self.assertEqual(scores["A"]["n_carried"], 10)
        self.assertAlmostEqual(scores["A"]["carried_of_sites"], 1.0)

    def test_two_lineage_variant_set_refuses_not_a_call(self):
        # The A+C union from the adversarial pass: both marker A and marker C present, B unknown.
        d = _decide_variants_only({
            "A": ["present"] * 10,
            "B": ["unknown_from_vcf"] * 10,
            "C": ["present"] * 10,
        })
        self.assertEqual(d.verdict, "refuse")
        self.assertIsNone(d.group)
        self.assertIsNone(d.confidence)

    def test_variants_only_panel_mixture_with_one_marker_refuses(self):
        # Marker A present; the panel shows group C carried at 9 of 10 sites. The panel must not
        # be read as group A just because marker A is present.
        d = _decide_variants_only({
            "A": ["present"] + ["unknown_from_vcf"] * 9,
            "B": ["unknown_from_vcf"] * 10,
            "C": ["unknown_from_vcf"] + ["present"] * 9,
        })
        self.assertEqual(d.verdict, "refuse")
        self.assertNotEqual(d.group, "A")

    def test_single_lineage_variants_only_calls_its_group_moderate(self):
        # Converse case: a single-sample variants-only VCF carrying all group B sites calls B.
        d = _decide_variants_only({
            "A": ["unknown_from_vcf"] * 10,
            "B": ["present"] * 10,
            "C": ["unknown_from_vcf"] * 10,
        })
        self.assertEqual(d.verdict, "call")
        self.assertEqual(d.group, "B")
        self.assertEqual(d.confidence, "moderate")

    def test_variants_only_call_carries_the_variants_only_caveat(self):
        d = _decide_variants_only({
            "A": ["unknown_from_vcf"] * 10,
            "B": ["present"] * 10,
            "C": ["unknown_from_vcf"] * 10,
        })
        self.assertIn(call.CAVEAT_VARIANTS_ONLY[0], d.caveats)

    def test_variants_only_is_never_high_even_when_fully_supported(self):
        d = _decide_variants_only({
            "A": ["unknown_from_vcf"] * 10,
            "B": ["present"] * 10,
            "C": ["unknown_from_vcf"] * 10,
        })
        self.assertNotEqual(d.confidence, "high")


class ZeroAndTiedSupportTests(unittest.TestCase):
    """Zero or tied panel support must refuse. A tie is never settled by group letter."""

    def test_marker_present_with_zero_panel_support_refuses(self):
        d = _decide({
            "A": ["present"] + ["absent"] * 9,
            "B": ABSENT10,
            "C": ABSENT10,
        })
        # Marker A is present but its own panel carries 1 of 10 sites, under the 20% gate for a
        # call of group A: this must not be a call of A at any confidence.
        self.assertFalse(d.verdict == "call" and d.group == "A")

    def test_marker_present_with_every_panel_at_zero_refuses(self):
        d = _decide({"A": ["present"] + ["absent"] * 9, "B": ["absent"] * 10, "C": ["absent"] * 10})
        self.assertNotEqual(d.verdict, "call")

    def test_two_groups_tied_at_eighty_percent_with_one_marker_present_refuses(self):
        # Marker A present; panels A and B tie at 8 of 10. Ordering by letter must not pick A.
        d = _decide({
            "A": ["present"] * 8 + ["absent"] * 2,
            "B": ["present"] * 8 + ["absent"] * 2,
            "C": ABSENT10,
        })
        self.assertEqual(d.verdict, "refuse")
        self.assertIsNone(d.group)
        self.assertIsNone(d.confidence)

    def test_tie_without_any_marker_refuses(self):
        d = _decide({
            "A": ["absent"] + ["present"] * 8 + ["absent"],
            "B": ["absent"] + ["present"] * 8 + ["absent"],
            "C": ABSENT10,
        })
        self.assertEqual(d.verdict, "refuse")
        self.assertIsNone(d.group)


class PerGroupGateTests(unittest.TestCase):
    """One covered panel site cannot support a call, and certainly not a high one."""

    def test_one_covered_site_carried_is_not_high(self):
        d = _decide({
            "A": ["present"] + ["not_covered"] * 9,
            "B": ["not_covered"] * 10,
            "C": ["not_covered"] * 10,
        })
        self.assertNotEqual(d.confidence, "high")

    def test_one_covered_site_carried_with_marker_absent_does_not_call_high(self):
        d = _decide({
            "A": ["absent"] + ["present"] + ["not_covered"] * 8,
            "B": ["not_covered"] * 10,
            "C": ["not_covered"] * 10,
        })
        self.assertNotEqual(d.confidence, "high")


class HighConfidenceGuardTests(unittest.TestCase):
    """High needs a present marker, a decisive panel, and nothing else detected."""

    def test_trace_second_marker_blocks_high(self):
        d = _decide({
            "A": ["present"] * 10,
            "B": ["trace"] + ["absent"] * 9,
            "C": ABSENT10,
        })
        self.assertNotEqual(d.confidence, "high")
        self.assertTrue(any("trace" in c.lower() for c in d.caveats) or "trace" in d.reason.lower())

    def test_error_marker_blocks_high_and_is_surfaced(self):
        d = _decide({
            "A": ["present"] * 10,
            "B": ["error"] + ["absent"] * 9,
            "C": ABSENT10,
        })
        self.assertNotEqual(d.confidence, "high")
        self.assertTrue(any("error" in c.lower() or "could not" in c.lower() for c in d.caveats)
                        or "error" in d.reason.lower() or "could not" in d.reason.lower())

    def test_host_wording_names_the_possibility_and_cites_the_source(self):
        # Rule 5 is a possibility to investigate, cited to results/advanced.md, not a finding.
        d = _decide({
            "A": ["absent"] + ["present"] * 2 + ["absent"] * 7,
            "B": ABSENT10,
            "C": ABSENT10,
        })
        self.assertEqual(d.rule_id, "host_dominated_pattern")
        self.assertIn("One possibility to investigate", d.reason)
        self.assertIn("results/advanced.md", d.reason)
        self.assertIn("This tool does not measure", d.reason)
        self.assertNotIn("dominates", d.reason.lower())


class JaccardTests(unittest.TestCase):
    """Jaccard must not be a decorative copy of fraction_carried."""

    def test_jaccard_differs_from_fraction_when_sample_carries_other_group_sites(self):
        # Group A panel carried 10 of 10, and the sample also carries 5 sites that belong to group B.
        states = {
            "A": ["present"] * 10,
            "B": ["present"] * 5 + ["absent"] * 5,
            "C": ABSENT10,
        }
        _, scores = _build(states)
        self.assertAlmostEqual(scores["A"]["fraction_carried"], 1.0)
        self.assertNotEqual(scores["A"]["jaccard"], scores["A"]["fraction_carried"])


# ---------------------------------------------------------------------------
# Clean failures for bad user input: unknown ~user paths and out-of-range ports.
# ---------------------------------------------------------------------------

UNKNOWN_USER = "~no_such_user_mc38id_test"


class UnknownUserPathTests(unittest.TestCase):
    """An unknown ~user prefix is a clean exit 1 with a message, never a traceback."""

    @classmethod
    def setUpClass(cls):
        cls._tmp = Path(tempfile.mkdtemp(prefix="mc38id_user_test_"))
        cls.input = cls._tmp / "sample.cram"
        cls.input.write_bytes(b"")

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls._tmp, ignore_errors=True)

    def test_unknown_user_input_is_clean_exit_one(self):
        err = io.StringIO()
        with mock.patch.object(api, "build_report") as build, contextlib.redirect_stderr(err):
            rc = cli.main(["report", f"{UNKNOWN_USER}/x.bam"])
        self.assertEqual(rc, 1)
        self.assertIn("no file at", err.getvalue())
        self.assertIn(f"{UNKNOWN_USER}/x.bam", err.getvalue())
        build.assert_not_called()

    def test_unknown_user_ref_is_clean_exit_one(self):
        err = io.StringIO()
        with mock.patch.object(api, "build_report") as build, contextlib.redirect_stderr(err):
            rc = cli.main(["report", str(self.input), "--ref", f"{UNKNOWN_USER}/ref.fa"])
        self.assertEqual(rc, 1)
        self.assertIn("no reference FASTA at", err.getvalue())
        build.assert_not_called()

    def test_unknown_user_markers_is_clean_exit_one(self):
        err = io.StringIO()
        with mock.patch.object(api, "build_report") as build, contextlib.redirect_stderr(err):
            rc = cli.main(["report", str(self.input), "--markers", f"{UNKNOWN_USER}/m.tsv"])
        self.assertEqual(rc, 1)
        self.assertIn("no marker table at", err.getvalue())
        build.assert_not_called()


class PortRangeTests(unittest.TestCase):
    """--port outside 1-65535 is a usage error (exit 2), not an OverflowError traceback."""

    def test_out_of_range_port_is_usage_error(self):
        for port in ("99999", "0", "65536", "-1"):
            with self.subTest(port=port):
                err = io.StringIO()
                with mock.patch.object(server, "serve") as serve, contextlib.redirect_stderr(err):
                    with self.assertRaises(SystemExit) as cm:
                        server.main(["--port", port])
                self.assertEqual(cm.exception.code, 2)
                self.assertIn("--port must be between 1 and 65535", err.getvalue())
                self.assertNotIn("Traceback", err.getvalue())
                serve.assert_not_called()

    def test_port_bounds_are_accepted(self):
        for port in (1, 65535):
            with self.subTest(port=port):
                with mock.patch.object(server, "serve", return_value=0) as serve:
                    self.assertEqual(server.main(["--port", str(port)]), 0)
                serve.assert_called_once_with("127.0.0.1", port)

    def test_eperm_bind_still_exits_three_with_actionable_message(self):
        err = io.StringIO()
        denied = OSError(errno.EPERM, "Operation not permitted")
        with mock.patch.object(server, "ThreadingHTTPServer", side_effect=denied), \
                contextlib.redirect_stderr(err):
            rc = server.main(["--port", "8765"])
        self.assertEqual(rc, 3)
        self.assertIn("sandbox blocked local port binding", err.getvalue())
        self.assertIn("python -m mc38id.cli --help", err.getvalue())


if __name__ == "__main__":
    unittest.main()
