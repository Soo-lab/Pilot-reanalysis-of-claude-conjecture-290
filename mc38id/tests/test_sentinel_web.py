"""Sentinel behaviour tests: the real web/app.js and charts.js run under node with a DOM stub.

No browser, no port binding, read-only use of the repo's results/. A failing test here
documents a defect in production code; the assertion states the behaviour wanted.
"""

import json
import re
import shutil
import subprocess
import tempfile
import unittest
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path
from unittest import mock

from mc38id import api, config, evidence, panels

HERE = Path(__file__).resolve().parent
WEB = HERE.parent / "mc38id" / "web"
HARNESS = HERE / "sentinel_dom_harness.mjs"
NODE = shutil.which("node") or "/opt/homebrew/bin/node"

LOADERS = {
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
SECTION = {
    "similarity_real": "ev-similarity-body",
    "similarity_shuffled": "ev-similarity-body",
    "germline_discordance": "ev-germline-body",
    "spectrum": "ev-spectrum-body",
    "signatures_96": "ev-sbs96-body",
    "signature_fit": "ev-fit-body",
    "expression_by_group": "ev-expr-group-body",
    "expression_cpm": "ev-expr-cpm-body",
    "hotspots": "ev-hotspots-body",
    "groups": "ev-groups-body",
    "sample_table": "ev-samples-body",
}
_REAL = None


def real():
    global _REAL
    if _REAL is None:
        _REAL = {name: load() for name, load in LOADERS.items()}
    return json.loads(json.dumps(_REAL))


def run(routes=None, actions=None):
    payload = json.dumps({"web": str(WEB), "routes": routes or {}, "actions": actions or []})
    done = subprocess.run([NODE, str(HARNESS)], input=payload, capture_output=True, text=True, timeout=60)
    if done.returncode != 0:
        raise AssertionError(done.stderr)
    return json.loads(done.stdout)


def text(markup):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", markup)).strip()


def evidence_run(overrides=None):
    routes = {f"api/evidence/{n}": {"body": env} for n, env in real().items()}
    for name, route in (overrides or {}).items():
        routes[f"api/evidence/{name}"] = route
    return run(routes, [{"type": "click", "id": "nav-evidence"}])["els"]


def check_run(status, body):
    return run({"api/check": {"status": status, "body": body}}, [{"type": "submit", "path": "/x.bam"}])


def marker(state, depth, alt, vaf, group="A", clonality="clonal", note=None):
    return {"gene": "Trp53", "protein_change": "G260V", "chrom": "11", "pos": 69480413, "ref": "G",
            "alt": "T", "group": group, "clonality": clonality, "state": state, "depth": depth,
            "ref_count": None if depth is None or alt is None else depth - alt, "alt_count": alt,
            "vaf": vaf, "note": note}


def result(markers, **extra):
    body = {"verdict": {"called": False, "group": None, "confidence": None, "rule": "r", "reason": "why"},
            "markers": markers, "panels": [], "caveats": [], "coverage": {}, "input": {},
            "thresholds": {"min_vaf_clonal": 0.10, "min_vaf_subclonal": 0.05, "min_alt_reads": 3,
                           "min_depth": 8}}
    body.update(extra)
    return body


def state_cells(markers):
    """Return the rendered State cell of each marker row."""
    html = check_run(200, result(markers))["els"]["lineage-result"]["html"]
    rows = re.findall(r'<tr><th scope="row">Trp53.*?</tr>', html)
    return [re.findall(r"<td[^>]*>(.*?)</td>", row) for row in rows]


ALL_STATES = [("present", 100, 60, 0.6), ("trace", 100, 4, 0.04), ("absent", 164, 0, 0.0),
              ("not_covered", 0, 0, None), ("contig_absent", None, None, None),
              ("unknown_from_vcf", None, None, None), ("error", None, None, None)]


class MarkerStates(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = state_cells([marker(*s) for s in ALL_STATES])

    def test_seven_states_render_distinct_text(self):
        cells = [text(r[-1]) for r in self.rows]
        self.assertEqual(len(set(cells)), 7, cells)

    def test_could_not_look_states_say_not_covered_and_never_absent_class(self):
        for (state, *_), row in zip(ALL_STATES, self.rows):
            if state in ("not_covered", "contig_absent", "unknown_from_vcf", "error"):
                self.assertIn('class="state-not-covered"', row[-1], state)
                self.assertIn("Not covered", row[-1], state)
                self.assertNotIn("state-absent", row[-1], state)

    def test_absent_and_not_covered_show_depth(self):
        self.assertIn("at depth 164", text(self.rows[2][-1]))
        self.assertIn("depth 0", text(self.rows[3][-1]))

    def test_vaf_is_dash_when_depth_zero_or_null(self):
        for row in self.rows[3:]:
            self.assertEqual(text(row[-2]), "\u2014")

    def test_one_glyph_per_state_css_and_markup_combined(self):
        css = (WEB / "style.css").read_text()
        for (state, *_), row in zip(ALL_STATES, self.rows):
            cls = re.search(r'class="(state-[a-z-]+)"', row[-1]).group(1)
            css_glyph = bool(re.search(rf"\.{cls}::before\s*\{{[^}}]*content:\s*\"\\", css))
            markup_glyph = bool(re.search(r"[\u25cf\u25cb\u25d0\u2298]", row[-1]))
            self.assertFalse(css_glyph and markup_glyph, f"{state}: glyph drawn twice (markup + .{cls}::before)")

    def test_trace_for_too_few_alt_reads_does_not_claim_vaf_below_threshold(self):
        # genotype.classify: depth 10, alt 2 -> trace (min_alt_reads=3) although VAF 0.20 > 0.10
        cell = text(state_cells([marker("trace", 10, 2, 0.2)])[0][-1])
        self.assertNotIn("below the 0.10 VAF", cell)

    def test_unknown_from_vcf_reason_is_the_engines_note(self):
        note = "record here has REF A but the site expects G; possible genome build mismatch"
        cell = text(state_cells([marker("unknown_from_vcf", None, None, None, note=note)])[0][-1])
        self.assertIn("genome build mismatch", cell)

    def test_error_reason_is_shown(self):
        note = "wrong genome build or wrong reference"
        cell = text(state_cells([marker("error", None, None, None, note=note)])[0][-1])
        self.assertIn(note, cell)


class CheckFailures(unittest.TestCase):
    def test_blank_path_is_rejected_without_request(self):
        out = run({}, [{"type": "submit", "path": "   "}])
        self.assertFalse([c for c in out["log"] if c["url"] == "api/check"])
        self.assertEqual(out["els"]["bam-path"]["attrs"].get("aria-invalid"), "true")

    def test_network_failure_gives_no_verdict(self):
        out = run({}, [{"type": "submit", "path": "/x.bam"}])["els"]["lineage-result"]["html"]
        self.assertIn("could not be reached", out)
        self.assertNotIn("verdict-group", out)

    def test_malformed_json_gives_no_verdict(self):
        out = run({"api/check": {"raw": "{nope", "status": 200}}, [{"type": "submit", "path": "/x"}])
        self.assertIn("did not run", out["els"]["lineage-result"]["html"])

    def test_503_structured_error_shows_the_message(self):
        body = {"error": {"code": "panels_unavailable", "message": "somatic VCF is missing"}}
        html = check_run(503, body)["els"]["lineage-result"]["html"]
        self.assertNotIn("[object Object]", html)
        self.assertIn("somatic VCF is missing", html)

    def test_422_input_unusable_shows_the_refusal_reason(self):
        body = result([], input_error={"code": "no_index", "message": "BAM index is missing"},
                      outcome="input_unusable")
        body["verdict"].update(rule="input_unusable", reason="The input could not be used: BAM index is missing")
        html = check_run(422, body)["els"]["lineage-result"]["html"]
        self.assertIn("BAM index is missing", html)

    def test_refusal_and_call_render_differently(self):
        refused = check_run(200, result([]))["els"]["lineage-result"]["html"]
        body = result([])
        body["verdict"].update(called=True, group="B", confidence="high")
        called = check_run(200, body)["els"]["lineage-result"]["html"]
        self.assertIn("No group called", refused)
        self.assertIn("verdict--refused", refused)
        self.assertIn("Group B", called)
        self.assertIn("verdict--called", called)

    def test_api_strings_are_escaped(self):
        body = result([], caveats=["<img src=x onerror=1>"])
        self.assertNotIn("<img", check_run(200, body)["els"]["lineage-result"]["html"])


class PanelsSection(unittest.TestCase):
    def _payload(self, **kw):
        args = dict(available=True, error=None, vcf_path="/data/somatic.vcf.gz", vcf_size=1, vcf_mtime=1.0,
                    groups_path="/data/groups.tsv", groups_mtime=1.0, from_cache=True)
        args.update(kw)
        return panels.Panels(**args).to_dict()

    def test_shows_vcf_path_and_real_cache_flag(self):
        html = run({"api/panels": {"body": self._payload()}})["els"]["panels-result"]["html"]
        self.assertIn("/data/somatic.vcf.gz", html)
        self.assertIn("from cache: yes", html)

    def test_503_unavailable_names_path_and_error(self):
        body = self._payload(available=False, error="VCF is not present")
        html = run({"api/panels": {"status": 503, "body": body}})["els"]["panels-result"]["html"]
        self.assertIn("missing-file", html)
        self.assertIn("VCF is not present", html)


class EvidenceFailures(unittest.TestCase):
    def test_real_files_draw_every_section(self):
        els = evidence_run()
        for name, sec in SECTION.items():
            self.assertNotIn("missing-file", els[sec]["html"], name)
            self.assertIn("<", els[sec]["html"], name)
        self.assertEqual(els["evidence-status"]["text"], "Study results loaded.")

    def _assert_all_fail_closed(self, route_for, expect):
        routes = {f"api/evidence/{n}": route_for(n) for n in LOADERS}
        els = run(routes, [{"type": "click", "id": "nav-evidence"}])["els"]
        for name, sec in SECTION.items():
            html = els[sec]["html"]
            self.assertIn("missing-file", html, name)
            self.assertNotIn("<svg", html, name)
            self.assertNotIn("<table", html, name)
            self.assertIn(expect(name), html, name)

    def test_available_false(self):
        self._assert_all_fail_closed(
            lambda n: {"body": {"available": False, "path": f"/p/{n}.tsv", "error": "gone", "data": None}},
            lambda n: "gone")

    def test_data_null(self):
        self._assert_all_fail_closed(
            lambda n: {"body": {"available": True, "path": f"/p/{n}.tsv", "error": None, "data": None}},
            lambda n: "/p/")

    def test_http_501_and_404(self):
        for code in (501, 404):
            self._assert_all_fail_closed(lambda n: {"status": code, "body": {}}, lambda n: f"HTTP {code}")

    def test_network_rejection(self):
        self._assert_all_fail_closed(lambda n: {"reject": True}, lambda n: "could not be reached")

    def test_malformed_json(self):
        self._assert_all_fail_closed(lambda n: {"raw": "{x", "status": 200}, lambda n: f"api/evidence/{n}")

    def test_one_bad_shape_does_not_strand_the_others(self):
        for name in LOADERS:
            with self.subTest(name=name):
                els = evidence_run({name: {"body": {"available": True, "path": "/p", "data": 5}}})
                for sec in set(SECTION.values()):
                    self.assertTrue(els[sec]["html"], f"{sec} never rendered")

    def test_each_missing_similarity_matrix_draws_neither(self):
        for name in ("similarity_real", "similarity_shuffled"):
            els = evidence_run({name: {"status": 404, "body": {}}})
            html = els["ev-similarity-body"]["html"]
            self.assertNotIn("<svg", html)
            self.assertIn("share one scale", html)

    def test_header_only_signature_fit_is_not_reported_as_zero_contributions(self):
        env = {"available": True, "path": "/p/signature_fit.tsv", "data": {"columns": ["A"], "rows": []}}
        html = evidence_run({"signature_fit": {"body": env}})["ev-fit-body"]["html"]
        self.assertNotIn("No non-zero signature contributions", html)

    def test_header_only_spectrum_draws_no_axis_number(self):
        env = {"available": True, "path": "/p/spectrum.tsv", "data": {"columns": ["C>A"], "rows": []}}
        html = evidence_run({"spectrum": {"body": env}})["ev-spectrum-body"]["html"]
        self.assertNotIn(">1.0<", html)

    def test_blank_expression_value_is_not_reported_as_zero(self):
        env = {"available": True, "path": "/p", "data": {"columns": ["Epcam"], "rows": [
            {"label": "A anchors", "values": [None]}]}}
        html = evidence_run({"expression_by_group": {"body": env}})["ev-expr-group-body"]["html"]
        self.assertNotIn("log10(x+1) 0.00", html)


class Germline(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = real()["germline_discordance"]["data"]
        cls.html = evidence_run()["ev-germline-body"]["html"]
        cls.over = [v for row in cls.data["values"] for v in row if v > 10]

    def test_every_off_scale_cell_is_hatched_and_labelled_with_its_value(self):
        hatched = re.findall(r'class="heatmap-cell heatmap-cell-capped"', self.html)
        labels = re.findall(r'<text class="heatmap-cell-label"[^>]*style="[^"]*"[^>]*>(\d+)%\*</text>', self.html)
        self.assertGreater(len(self.over), 0)
        self.assertEqual(len(hatched), len(self.over))
        self.assertEqual(sorted(map(int, labels)), sorted(round(v) for v in self.over))
        for v in self.over:
            self.assertIn(f"discordance {v:.2f}% (off-scale", self.html)

    def test_legend_states_domain_and_rule(self):
        self.assertIn("0 to 10% discordance, fixed", self.html)
        self.assertIn("above 10% are drawn hatched", self.html)

    def test_off_scale_labels_fit_their_cells(self):
        # monospace advance is about 0.6em; font-size 12px from .chart .heatmap-cell-label
        pitch = float(re.search(r'x="([\d.]+)"[^>]*data-r="0" data-c="1"', self.html).group(1)) - float(re.search(r'x="([\d.]+)"[^>]*data-r="0" data-c="0"', self.html).group(1))
        longest = max(len(s) for s in re.findall(r">(\d+%\*)</text>", self.html))
        self.assertLessEqual(longest * 0.6 * 12, pitch, "adjacent off-scale labels overlap")


class AccessibilityAndFacts(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.els = evidence_run()

    def test_one_tabbable_cell_per_grid(self):
        grids = []
        for sec in ("ev-similarity-body", "ev-germline-body"):
            grids += re.findall(r'<svg class="chart"[^>]*role="group".*?</svg>', self.els[sec]["html"])
        self.assertEqual(len(grids), 3)
        for g in grids:
            self.assertEqual(g.count('tabindex="0"'), 1)
            self.assertEqual(g.count('role="img"'), g.count("<rect"))

    def test_platform_from_tooltips_is_also_in_a_data_table(self):
        platforms = {r["platform"] for r in real()["sample_table"]["data"]["rows"] if r["platform"]}
        tables = "".join(re.findall(r"<table.*?</table>", "".join(e["html"] for e in self.els.values())))
        missing = sorted(p for p in platforms if p not in tables)
        self.assertEqual(missing, [], "platform is only in heatmap tooltips")

    def test_aria_current_removed_on_inactive_nav(self):
        self.assertNotIn("aria-current", self.els["nav-lineage"]["attrs"])
        self.assertEqual(self.els["nav-evidence"]["attrs"].get("aria-current"), "page")

    def test_cell_label_contrast(self):
        js = ("import(process.argv[1]).then(m=>console.log(JSON.stringify(m.VIRIDIS.map("
              "c=>m.contrastRatio(c,m.bestTextOn(c))))))")
        out = subprocess.run([NODE, "-e", js, (WEB / "tokens.js").as_uri()], capture_output=True, text=True)
        for ratio in json.loads(out.stdout):
            self.assertGreaterEqual(ratio, 4.5)


class PatternsAndOffline(unittest.TestCase):
    def test_every_url_ref_including_style_css_resolves(self):
        defined = set(re.findall(r'id="([^"]+)"', evidence_run()["__body__"]["html"]))
        for f in ("style.css", "app.js", "charts.js"):
            refs = set(re.findall(r"url\(#([\w-]+)\)", (WEB / f).read_text()))
            self.assertEqual(refs - defined, set(), f)
        rendered = "".join(e["html"] for e in evidence_run().values())
        self.assertEqual(set(re.findall(r"url\(#([\w-]+)\)", rendered)) - defined, set())

    def test_existing_url_test_catches_a_dangling_id_in_style_css(self):
        """Mutation check of tests/test_web.py: rename the CSS reference in a temp copy."""
        from tests import test_web
        with tempfile.TemporaryDirectory() as tmp:
            copy = Path(tmp) / "web"
            shutil.copytree(WEB, copy)
            css = copy / "style.css"
            css.write_text(css.read_text().replace("url(#mc38-pat-capped)", "url(#mc38-pat-GONE)"))
            saved = {k: getattr(test_web, k) for k in ("WEB", "APP", "CHARTS", "STYLE")}
            test_web.WEB, test_web.APP = copy, copy / "app.js"
            test_web.CHARTS, test_web.STYLE = copy / "charts.js", css
            try:
                res = unittest.TestResult()
                test_web.ChartContractTests("test_every_url_reference_resolves_to_a_defined_pattern").run(res)
            finally:
                for k, v in saved.items():
                    setattr(test_web, k, v)
        self.assertFalse(res.wasSuccessful(), "existing test passes with a dangling url() in style.css")

    def test_no_external_url_in_css_or_tokens_and_node_check(self):
        for f in ("style.css", "tokens.js"):
            body = (WEB / f).read_text()
            body = re.sub(r"/\*.*?\*/|^\s*(//|\*|/\*\*).*$", "", body, flags=re.S if f == "style.css" else re.M)
            self.assertIsNone(re.search(r"https?://|@import", body), f)
        for f in ("app.js", "charts.js", "tokens.js"):
            self.assertEqual(subprocess.run([NODE, "--check", str(WEB / f)]).returncode, 0, f)


# ---------------------------------------------------------------------------
# 19-sample regeneration. Expectations are read straight from the files, not via the loaders.
# ---------------------------------------------------------------------------

RESULTS = config.RESULTS_DIR
OUTGROUPS = ("out_B16", "out_LLC", "out_CT26")


def tsv(name):
    return [ln.split("\t") for ln in (RESULTS / name).read_text().splitlines() if ln.strip()]


def fixed3(value):
    """Three decimals the way JavaScript toFixed does it (0.0625 gives 0.063, not Python's 0.062)."""
    return str(Decimal(float(value)).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))


def grids(markup):
    return re.findall(r'<svg class="chart"[^>]*role="group".*?</svg>', markup)


def heads(table):
    return re.findall(r'<th scope="col">(.*?)</th>', table)


def cells_by_site(markup):
    """{protein_change: {sample: cell markup}} from the rendered hotspot table."""
    samples = heads(markup)[1:]
    out = {}
    for site, rest in re.findall(r'<tr><th scope="row">(.*?)</th>(.*?)</tr>', markup):
        cells = re.findall(r"<td>(.*?)</td>", rest)
        out[site.split()[1]] = dict(zip(samples, cells, strict=True))
    return out


class NineteenSamples(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.els = evidence_run()
        cls.names = tsv("hotspots.tsv")[0][7:]

    def test_source_files_hold_19_samples_including_three_outgroups(self):
        self.assertEqual(len(self.names), 19)
        self.assertLessEqual(set(OUTGROUPS), set(self.names))

    def test_both_similarity_heatmaps_draw_every_row_column_and_value(self):
        html = self.els["ev-similarity-body"]["html"]
        svgs = grids(html)
        tables = re.findall(r"<table.*?</table>", html)
        self.assertEqual((len(svgs), len(tables)), (2, 2))
        for name, svg, table in zip(("similarity_real.tsv", "similarity_shuffled.tsv"), svgs, tables):
            raw = tsv(name)
            cols = raw[0][1:] if len(raw[0]) == len(raw[1]) else raw[0]
            self.assertEqual(len(cols), 19, name)
            self.assertEqual(svg.count('class="heatmap-cell"'), 361, name)
            self.assertEqual(len(re.findall(r'<text class="heatmap-cell-label" transform', svg)), 19, name)
            self.assertEqual(len(re.findall(r'text-anchor="end">', svg)), 19, name)
            self.assertEqual(heads(table)[2:], cols, name)
            for line in raw[1:]:
                for col, val in zip(cols, line[1:], strict=True):
                    self.assertIn(f"Jaccard {fixed3(val)}", svg)
                    self.assertRegex(svg, rf"{line[0]} \([^)]*\) vs {col} \([^)]*\): Jaccard {fixed3(val)}")
            self.assertIn("Show data table (361 cells)", html)

    def test_hotspot_table_draws_all_19_samples_with_the_file_counts(self):
        raw = tsv("hotspots.tsv")
        cells = cells_by_site(self.els["ev-hotspots-body"]["html"])
        self.assertEqual(len(cells), len(raw) - 1)
        for line in raw[1:]:
            row = cells[line[6]]
            self.assertEqual(list(row), self.names)
            for sample, value in zip(self.names, line[7:], strict=True):
                gt, counts = value.split(":")
                ref, alt = counts.split(",")
                self.assertIn(f"{gt} ref {ref} , alt {alt} ,", text(row[sample]), (line[6], sample))

    def test_sample_and_group_tables_list_all_19(self):
        for sec in ("ev-samples-body", "ev-groups-body"):
            body = re.findall(r"<tbody>(.*?)</tbody>", self.els[sec]["html"])[0]
            self.assertEqual(body.count("<tr>"), 19, sec)
            for name in self.names:
                self.assertIn(f"<td>{name}</td>", body, sec)

    def test_nothing_is_keyed_to_a_fixed_sample_count(self):
        names = [f"s{i:02d}" for i in range(23)]
        square = {"available": True, "path": "/p", "data": {
            "rows": names, "columns": names, "values": [[1.0] * 23 for _ in names]}}
        call = {"raw": "0/0:9,0", "called": True, "genotype": "0/0", "ref_count": 9,
                "alt_count": 0, "depth": 9, "vaf": 0.0}
        hot = {"available": True, "path": "/p", "data": {"samples": names, "rows": [
            {"gene": "Trp53", "protein_change": "X1X", "chrom": "11", "pos": 1, "ref": "G",
             "alt": "T", "calls": {n: call for n in names}}]}}
        els = evidence_run({k: {"body": square} for k in
                            ("similarity_real", "similarity_shuffled", "germline_discordance")}
                           | {"hotspots": {"body": hot}})
        for sec, n in (("ev-similarity-body", 2), ("ev-germline-body", 1)):
            found = grids(els[sec]["html"])
            self.assertEqual(len(found), n)
            for g in found:
                self.assertEqual(g.count("<rect"), 529)
        self.assertEqual(heads(els["ev-hotspots-body"]["html"])[1:], names)

    def test_germline_draws_every_sample_its_file_holds(self):
        raw = tsv("germline_discordance.tsv")
        n = len(raw) - 1
        self.assertEqual(grids(self.els["ev-germline-body"]["html"])[0].count("<rect"), n * n)


class OutgroupMarking(unittest.TestCase):
    """The three outgroups are unrelated cancer lines, not MC38. Say so in words wherever they appear."""

    @classmethod
    def setUpClass(cls):
        cls.els = evidence_run()

    def test_sample_and_group_tables_label_each_outgroup_in_text(self):
        for sec in ("ev-samples-body", "ev-groups-body"):
            for name in OUTGROUPS:
                row = next(r for r in re.findall(r"<tr>.*?</tr>", self.els[sec]["html"])
                           if f"<td>{name}</td>" in r)
                self.assertIn("<td>outgroup</td>", row, (sec, name))

    def test_similarity_heatmaps_say_which_samples_are_outgroups(self):
        self.assertRegex(self.els["ev-similarity-body"]["html"].lower(), r"outgroup|not mc38|unrelated")

    def test_hotspot_table_says_which_columns_are_outgroups(self):
        self.assertRegex(self.els["ev-hotspots-body"]["html"].lower(), r"outgroup|not mc38|unrelated")


class HotspotTruth(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.html = evidence_run()["ev-hotspots-body"]["html"]
        cls.cells = cells_by_site(cls.html)

    def test_outgroup_markers_read_as_zero_alt_with_coverage(self):
        for site in ("G239V", "R242L", "G260V"):
            for name in OUTGROUPS:
                cell = text(self.cells[site][name])
                m = re.search(r"alt 0 , depth (\d+)", cell)
                self.assertIsNotNone(m, (site, name, cell))
                self.assertTrue(84 <= int(m.group(1)) <= 128, cell)
                self.assertNotRegex(cell.lower(), r"not covered|not called|sub-threshold|reference genotype, but")

    def test_subclonal_r242l_cell_is_not_a_plain_negative(self):
        cell = text(self.cells["R242L"]["mc38_2020"])
        for part in ("alt 15", "depth 139", "VAF 0.108", "Reference genotype, but 15 alt reads"):
            self.assertIn(part, cell)

    def test_exactly_the_reference_cells_with_alt_reads_are_marked(self):
        flagged = {(site, name) for site, row in self.cells.items() for name, cell in row.items()
                   if 'class="state-trace"' in cell}
        raw = tsv("hotspots.tsv")
        expected = {(line[6], name) for line in raw[1:] for name, value in zip(raw[0][7:], line[7:], strict=True)
                    if value.startswith("0/0:") and int(value.rsplit(",", 1)[1]) > 0}
        self.assertIn(("R242L", "mc38_2020"), expected)
        self.assertEqual(flagged, expected)

    def test_subclonal_caveat_is_stated_at_the_hotspot_table(self):
        self.assertIn("subclonal", self.html.lower())
        caveat = text(re.search(r'<p class="caveat">(.*?)</p>', self.html).group(1))
        for part in ("Group C's Trp53 R242L marker is SUBCLONAL", "VAF 0.11 to 0.28 across group C",
                     "genotyped 0/0 (reference)", "R242L as weaker evidence than the other two markers"):
            self.assertIn(part, caveat)


# Wording that says a cut-off decided a genotype. It did not: mc38_2020 (15/139) was called 0/0 while
# sib_2020 (16/146, VAF 0.110) was called 0/1. MIN_VAF in scripts/04_filter_variants.sh is never applied.
# \bsub keeps the identifier isSubThreshold from matching.
THRESHOLD_CAUSE = re.compile(
    r"\bsub[-\s]?threshold"
    r"|\b(?:fell|falls?|fallen|dropped|drops?)\s+(?:below|under|beneath)\b"
    r"|\b(?:below|under|beneath|failed|missed)\s+(?:(?:the|a|our|its)\s+)?(?:[\w.%]+\s+){0,2}?(?:threshold|cut-?off)"
    r"|\b(?:below|under|beneath)\s+(?:(?:the|our)\s+)?0\.20?\b",
    re.I)


class NoThresholdCausationClaims(unittest.TestCase):
    """index.html and charts.js must not tell the user that a threshold caused a genotype.

    app.js is out of scope: its trace state comes from mc38id's own thresholds, which are applied.
    """

    def _assert_clean(self, markup, where):
        markup = re.sub(r"<!--.*?-->", " ", markup, flags=re.S)
        # Raw markup covers attributes (aria-label, title); stripped text covers phrases split by tags.
        for view in (markup, text(markup)):
            found = THRESHOLD_CAUSE.search(view)
            self.assertIsNone(found, f"{where}: {found and view[max(0, found.start() - 60):found.end() + 40]!r}")

    def test_index_html(self):
        self._assert_clean((WEB / "index.html").read_text(encoding="utf-8"), "index.html")

    def test_rendered_evidence_screen(self):
        els = evidence_run()
        for sec in sorted(set(SECTION.values())):
            self._assert_clean(els[sec]["html"], sec)

    def test_charts_js_strings_including_branches_not_rendered(self):
        source = (WEB / "charts.js").read_text(encoding="utf-8")
        source = re.sub(r"/\*.*?\*/", " ", source, flags=re.S)
        source = re.sub(r"(?m)^\s*//.*$", " ", source)
        found = THRESHOLD_CAUSE.search(source)
        self.assertIsNone(found, found and source[max(0, found.start() - 60):found.end() + 40])


class NewFilesAndPayload(unittest.TestCase):
    def test_tree_outputs_are_neither_requested_nor_invented(self):
        out = run({}, [{"type": "click", "id": "nav-evidence"}])
        self.assertFalse([c for c in out["log"] if "tree" in c["url"]])
        self.assertNotRegex("".join(e["html"] for e in evidence_run().values()), r"tree_group|tree\.png")
        self.assertEqual(out["unhandled"], [])


class RealEngine(unittest.TestCase):
    """Real handlers on the real VCF and CRAMs, rendered by the real UI. Cache goes to a temp dir."""

    @classmethod
    def setUpClass(cls):
        cls.crams = {n: config.REPO_ROOT / "data" / "cram" / f"{r}.cram" for n, r in (
            ("out_B16", "SRR36700426"), ("out_LLC", "SRR15702205"),
            ("out_CT26", "DRR1000053"), ("mc38_2020", "SRR11171670"))}
        need = [config.VARIANTS_VCF, config.REF_FASTA, *cls.crams.values()]
        if not all(p.is_file() for p in need):
            raise unittest.SkipTest("real VCF, reference or CRAMs not present")
        with tempfile.TemporaryDirectory() as tmp, mock.patch.object(config, "CACHE_DIR", Path(tmp)):
            cls.panels = panels.derive_panels(use_cache=False).to_dict()
            cls.reports = {n: api.check_handler(None, {}, {"path": str(p)}) for n, p in cls.crams.items()}
        cls.html = {n: check_run(s, b)["els"]["lineage-result"]["html"] for n, (s, b) in cls.reports.items()}

    def _panels_html(self):
        return run({"api/panels": {"body": self.panels}})["els"]["panels-result"]["html"]

    def test_panel_payload_with_new_keys_renders(self):
        self.assertIn("outgroup_union_size", self.panels)
        html = self._panels_html()
        for name, members, union, exclusive in (("A", 4, 367, 360), ("B", 7, 310, 303), ("C", 3, 185, 180)):
            row = re.search(rf'<tr><th scope="row">{name}</th>.*?</tr>', html).group(0)
            self.assertEqual(re.findall(r"\d+", text(row)), [str(members), str(union), str(exclusive)])
        for bad in ("[object Object]", "undefined", "NaN"):
            self.assertNotIn(bad, html)

    def test_outgroup_crams_show_absent_with_depth_and_no_group(self):
        for name in OUTGROUPS:
            html = self.html[name]
            self.assertIn("No group called", html, name)
            rows = re.findall(r'<tr><th scope="row">Trp53.*?</tr>', html)
            self.assertEqual(len(rows), 3, name)
            for row in rows:
                self.assertIn("state-absent", row, name)
                self.assertRegex(text(row), r"0 alt reads at depth \d+: strong evidence of absence")
            self.assertNotIn("[object Object]", html)

    def test_mc38_2020_report_shows_r242l_present_and_the_subclonal_caveat(self):
        html = self.html["mc38_2020"]
        row = re.search(r'<tr><th scope="row">Trp53 R242L.*?</tr>', html).group(0)
        self.assertIn("state-present", row)
        self.assertIn("0.108", row)
        self.assertIn("R242L is subclonal", html)

    def test_every_engine_caveat_is_displayed(self):
        for name, (_, body) in self.reports.items():
            shown = self.html[name].replace("&#39;", "'").replace("&gt;", ">").replace("&quot;", '"')
            for caveat in body["caveats"]:
                self.assertIn(caveat, shown, name)

    def test_report_caveats_do_not_describe_a_superseded_run(self):
        self.assertNotIn("16-sample pilot and a somatic VCF that is being regenerated", self.html["mc38_2020"])


class DarkModeContrast(unittest.TestCase):
    def test_96_channel_bars_meet_3_to_1_on_the_dark_surface(self):
        """WCAG 1.4.11. The stylesheet has a dark scheme, and these bar fills do not change with it."""
        css = (WEB / "style.css").read_text()
        dark = css[css.index("prefers-color-scheme: dark"):]
        surface = re.search(r"--c-surface:\s*(#[0-9a-fA-F]{6})", dark).group(1)
        js = ("import(process.argv[1]).then(m=>console.log(JSON.stringify(Object.fromEntries("
              "Object.entries(m.SBS96_BLOCK_COLORS).map(([k,v])=>[k,m.contrastRatio(v,process.argv[2])])))))")
        out = subprocess.run([NODE, "-e", js, (WEB / "tokens.js").as_uri(), surface],
                             check=True, capture_output=True, text=True)
        low = {k: round(v, 2) for k, v in json.loads(out.stdout).items() if v < 3}
        self.assertEqual(low, {}, f"on {surface}")


if __name__ == "__main__":
    unittest.main()
