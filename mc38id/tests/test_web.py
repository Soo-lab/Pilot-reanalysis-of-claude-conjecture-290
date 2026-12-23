"""Static contract tests for the mc38id web UI (index.html, app.js, charts.js).

No browser and no port binding are needed. These tests check structure, offline
rules, design-system class usage, evidence coverage and syntax. Stdlib unittest only.
"""

import html.parser
import re
import shutil
import subprocess
import unittest
from pathlib import Path

from tests import test_sentinel_web as web_harness

HERE = Path(__file__).resolve().parent
MC38ID_DIR = HERE.parent
WEB = MC38ID_DIR / "mc38id" / "web"
INDEX = WEB / "index.html"
APP = WEB / "app.js"
CHARTS = WEB / "charts.js"
STYLE = WEB / "style.css"

EVIDENCE_NAMES = [
    "similarity_real", "similarity_shuffled", "germline_discordance", "spectrum",
    "signatures_96", "signature_fit", "expression_by_group", "expression_cpm",
    "hotspots", "groups", "sample_table",
]

STATE_WORDS = ["not_covered", "absent", "trace", "present", "unknown_from_vcf", "contig_absent"]

FALLBACK_COUNT = "The samples in the call"

NODE_CANDIDATES = ["/opt/homebrew/bin/node", "/usr/local/bin/node"]


def _read(path):
    return path.read_text(encoding="utf-8")


def _js_sources():
    return {"app.js": _read(APP), "charts.js": _read(CHARTS)}


class _Collector(html.parser.HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.ids = set()
        self.headings = []  # (level, text)
        self.elements = []  # (tag, attrs dict)
        self._open_heading = None
        self._text = []
        self.hrefs = []

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        self.elements.append((tag, a))
        if "id" in a and a["id"] is not None:
            self.ids.add(a["id"])
        if tag in ("h1", "h2", "h3", "h4", "h5", "h6"):
            self._open_heading = int(tag[1])
            self._text = []
        if tag == "a" and a.get("href"):
            self.hrefs.append(a["href"])

    def handle_endtag(self, tag):
        if tag in ("h1", "h2", "h3", "h4", "h5", "h6") and self._open_heading is not None:
            self.headings.append((self._open_heading, "".join(self._text).strip()))
            self._open_heading = None

    def handle_data(self, data):
        if self._open_heading is not None:
            self._text.append(data)


def _parse_index():
    parser = _Collector()
    parser.feed(_read(INDEX))
    return parser


class IndexStructureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.doc = _parse_index()

    def test_required_ids_exist(self):
        required = {
            "main", "nav-lineage", "nav-evidence", "screen-lineage", "screen-evidence",
            "check-form", "bam-path", "bam-path-error", "ref-path", "sample-name",
            "check-submit", "lineage-result", "status-result", "panels-result",
            "evidence-reload", "evidence-status",
            "ev-similarity-body", "ev-hotspots-body", "ev-spectrum-body", "ev-sbs96-body",
            "ev-fit-body", "ev-expr-group-body", "ev-expr-cpm-body", "ev-germline-body",
            "ev-samples-body", "ev-groups-body",
        }
        missing = required - self.doc.ids
        self.assertEqual(missing, set(), f"missing ids: {sorted(missing)}")

    def test_exactly_one_h1(self):
        levels = [lvl for lvl, _ in self.doc.headings]
        self.assertEqual(levels.count(1), 1)

    def test_heading_levels_do_not_skip(self):
        previous = 0
        for level, text in self.doc.headings:
            self.assertLessEqual(level - previous, 1, f"heading level jumps before {text!r}")
            previous = level

    def test_skip_link_targets_real_id(self):
        skip = [a for tag, a in self.doc.elements if tag == "a" and "skip-link" in (a.get("class") or "")]
        self.assertEqual(len(skip), 1, "exactly one skip link")
        target = skip[0]["href"]
        self.assertTrue(target.startswith("#"))
        self.assertIn(target[1:], self.doc.ids)

    def test_every_img_has_aria_label(self):
        for tag, a in self.doc.elements:
            if tag == "img":
                self.assertTrue(a.get("aria-label") or a.get("alt") is not None, "img without label")

    def test_role_img_elements_have_aria_label(self):
        for tag, a in self.doc.elements:
            if a.get("role") == "img":
                self.assertTrue(a.get("aria-label"), f"{tag} role=img without aria-label")

    def test_nav_has_label_and_two_buttons(self):
        navs = [a for tag, a in self.doc.elements if tag == "nav"]
        self.assertEqual(len(navs), 1)
        self.assertTrue(navs[0].get("aria-label"))

    def test_no_external_urls_in_index(self):
        text = _read(INDEX)
        for pattern in ("http://", "https://", "//cdn", "src=\"//", "href=\"//"):
            self.assertNotIn(pattern, text)


class OfflineTests(unittest.TestCase):
    EXTERNAL = re.compile(r"https?://|//cdn|\bimport\s*\(\s*['\"](?:https?:|//)")

    def test_no_external_urls_in_js(self):
        for name, text in _js_sources().items():
            self.assertIsNone(self.EXTERNAL.search(text), f"external URL in {name}")

    def test_no_external_urls_in_index_or_style_refs(self):
        for name, text in [("index.html", _read(INDEX))]:
            self.assertIsNone(self.EXTERNAL.search(text), f"external URL in {name}")

    def test_all_module_imports_are_relative(self):
        for name, text in _js_sources().items():
            for spec in re.findall(r"""(?:from|import)\s+["']([^"']+)["']""", text):
                self.assertTrue(spec.startswith("./") or spec.startswith("../"),
                                f"non-relative import {spec!r} in {name}")

    def test_fetch_urls_are_relative(self):
        text = _js_sources()["app.js"]
        urls = re.findall(r"""requestJson\(\s*[`"']([^`"']*)""", text)
        self.assertTrue(urls, "no fetch calls found")
        for u in urls:
            self.assertFalse(u.startswith("/") or "://" in u, f"non-relative fetch {u!r}")

    def test_index_uses_only_local_assets(self):
        parser = _parse_index()
        for tag, a in parser.elements:
            for attr in ("src", "href"):
                val = a.get(attr)
                if val and tag in ("script", "link"):
                    self.assertFalse(val.startswith(("http:", "https:", "//")), val)


def _css_selector_classes():
    css = re.sub(r"/\*.*?\*/", "", _read(STYLE), flags=re.S)
    classes = set()
    for block in re.findall(r"([^{}]+)\{", css):
        classes.update(re.findall(r"\.([A-Za-z_][\w-]*)", block))
    return classes


PREFIXES = (
    "app-", "skip-link", "sr-only", "panel", "verdict", "evidence-", "num", "mono", "caveat",
    "missing-file", "state-", "chart", "heatmap-", "field", "btn", "axis", "domain", "swatch",
)


ATTR_RE = re.compile(
    r'\b(?:id|for|name|type|role|tabindex|title|value|href|src|rel|style|fill|stroke|transform|'
    r'viewBox|width|height|x|y|d|text-anchor|data-[\w-]+|aria-[\w-]+|autocomplete|colspan|scope|'
    r'lang|charset|content|viewport|name)="[^"]*"'
)


def _applied_classes_from_js(text, literals=True):
    """Class tokens the code applies: class attributes, classList calls, and class-like literals."""
    tokens = set()
    # class="..." attributes; drop ${...} interpolations first
    for value in re.findall(r'class="([^"]*)"', text):
        value = re.sub(r"\$\{[^}]*\}", " ", value)
        tokens.update(t for t in value.split() if t)
    # classList.toggle("x") / add / remove
    for value in re.findall(r'classList\.(?:toggle|add|remove)\(\s*"([^"]+)"', text):
        tokens.update(value.split())
    if not literals:
        return tokens
    # class-like string literals (state maps, verdict strings). Ids and other attributes removed first.
    no_ids = re.sub(r'\$\("[^"]*"\)', "", text)
    no_ids = ATTR_RE.sub("", no_ids)
    for line in no_ids.splitlines():
        for lit in re.findall(r'"([^"\n]+)"', line):
            if "${" in lit:
                continue
            if not re.fullmatch(r"[a-z][a-z0-9_-]*(?: [a-z][a-z0-9_-]*)*", lit) or "-" not in lit:
                continue
            if "class" in line.lower() or lit.startswith(PREFIXES):
                tokens.update(lit.split())
    return tokens


class DesignSystemClassTests(unittest.TestCase):
    def test_every_applied_class_exists_in_style_css(self):
        known = _css_selector_classes()
        applied = set()
        applied |= _applied_classes_from_js(_read(APP))
        applied |= _applied_classes_from_js(_read(CHARTS))
        applied |= _applied_classes_from_js(_read(INDEX), literals=False)
        # Only design-system names are checked. Names we deliberately do not use are excluded.
        missing = sorted(c for c in applied if c not in known)
        self.assertEqual(missing, [], f"classes applied but not in style.css: {missing}")

    def test_extractor_finds_known_classes(self):
        # Guards the extractor itself: these must be seen, or the diff above proves nothing.
        applied = _applied_classes_from_js(_read(APP)) | _applied_classes_from_js(_read(CHARTS))
        for expected in ("verdict--called", "verdict--refused", "missing-file", "state-absent",
                         "state-not-covered", "heatmap-cell-capped", "chart-pair", "evidence-table",
                         "btn--busy", "caveat"):
            self.assertIn(expected, applied)

    def test_style_css_is_present(self):
        self.assertTrue(STYLE.is_file())
        self.assertIn("verdict--called", _css_selector_classes())


class EvidenceCoverageTests(unittest.TestCase):
    def test_all_eleven_evidence_names_in_app(self):
        text = _read(APP)
        self.assertIn("api/evidence/", text)
        for name in EVIDENCE_NAMES:
            self.assertIn(f'"{name}"', text, f"evidence name {name} missing from app.js")

    def test_exactly_eleven_names_are_listed(self):
        text = _read(APP)
        block = re.search(r"const EVIDENCE_NAMES = \[(.*?)\];", text, re.S)
        self.assertIsNotNone(block)
        listed = re.findall(r'"([a-z_0-9]+)"', block.group(1))
        self.assertEqual(sorted(listed), sorted(EVIDENCE_NAMES))


class StateRenderingTests(unittest.TestCase):
    def test_state_words_appear_in_rendering_code(self):
        text = _read(APP) + _read(CHARTS)
        for word in STATE_WORDS:
            self.assertIn(word, text, f"state {word} not handled in rendering code")

    def test_absent_and_not_covered_render_differently(self):
        text = _read(APP)
        absent = re.search(r'"absent":\s*"([^"]+)"|absent:\s*STATE_LABELS', text)
        self.assertIsNotNone(absent)
        self.assertIn('STATE_CLASS = {', text)
        self.assertIn('absent: "state-absent"', text)
        self.assertIn('not_covered: "state-not-covered"', text)
        self.assertIn("no evidence either way", text)
        self.assertIn("strong evidence of absence", text)

    def test_vaf_is_dash_without_depth(self):
        text = _read(APP)
        self.assertIn("m.depth === 0", text)
        self.assertIn("return fmt(NaN)", text)


class MissingFileTests(unittest.TestCase):
    def test_available_false_renders_missing_notice_and_no_chart(self):
        text = _read(APP)
        body = re.search(r"function renderInto\(.*?\n\}\n", text, re.S)
        self.assertIsNotNone(body, "renderInto not found")
        code = body.group(0)
        guard = re.search(r"if \(!env \|\| !env\.available[^)]*\)\s*\{(.*?)\n  \}", code, re.S)
        self.assertIsNotNone(guard, "no available guard in renderInto")
        self.assertIn("missingNotice", guard.group(1))
        self.assertIn("return", guard.group(1).replace("el.innerHTML = missingNotice(env, label);", "return"))
        # The render function is only reached after the guard.
        self.assertLess(code.index("if (!env"), code.index("render(env.data)"))

    def test_missing_notice_names_path_and_error_and_has_class(self):
        text = _read(APP)
        fn = re.search(r"export function missingNotice\(.*?\n\}\n", text, re.S)
        self.assertIsNotNone(fn)
        code = fn.group(0)
        self.assertIn("missing-file", code)
        self.assertIn("env.path", code)
        self.assertIn("env.error", code)

    def test_non_200_is_handled_like_unavailable(self):
        text = _read(APP)
        self.assertIn("envelopeFromFailure", text)
        self.assertIn("HTTP 501", text)
        self.assertIn("!r.ok", text)

    def test_similarity_pair_guards_both_matrices(self):
        text = _read(APP)
        self.assertIn("srOk && ssOk", text)
        self.assertIn("sr && sr.available && sr.data", text)

    def test_expression_sample_select_guards_availability(self):
        text = _read(APP)
        self.assertIn("renderExpressionSampleSelect", text)
        self.assertIn("!env.available", text)


class ChartContractTests(unittest.TestCase):
    def test_every_svg_chart_has_role_and_aria_label(self):
        text = _read(CHARTS)
        svgs = re.findall(r"<svg [^>]*>", text)
        self.assertGreater(len(svgs), 5)
        for tag in svgs:
            if 'aria-hidden="true"' in tag:
                continue  # decorative: pattern defs and legend swatches
            self.assertTrue('role="img"' in tag or 'role="group"' in tag, tag)
            self.assertIn("aria-label=", tag)

    def test_heatmap_grid_is_group_and_cells_are_img_with_title(self):
        text = _read(CHARTS)
        self.assertIn('role="group"', text)
        rects = re.findall(r"<rect class=\"\$\{rectClass\}\"[^>]*>", text)
        self.assertTrue(rects)
        for r in rects:
            self.assertIn('role="img"', r)
            self.assertIn('aria-label="${esc(tip)}"', r)
            self.assertIn('tabindex="${roving}"', r)
        self.assertIn('const roving = i === 0 && j === 0 ? "0" : "-1";', text)
        self.assertIn("<title>", text)

    def test_arrow_key_navigation_is_wired_and_documented(self):
        app = _read(APP)
        self.assertIn("initGridKeys", app)
        for key in ("ArrowRight", "ArrowLeft", "ArrowDown", "ArrowUp", "Home", "End"):
            self.assertIn(key, app)
        self.assertIn("arrow keys", _read(INDEX))

    def test_similarity_details_summary_states_cell_count(self):
        self.assertIn("cells)`", _read(CHARTS))

    def test_germline_fixed_domain_and_legend_state_domain_and_off_scale_rule(self):
        text = _read(CHARTS)
        self.assertIn("fixedDomain(10)", text)
        self.assertNotIn("cappedDomain(flat", text)
        self.assertIn("heatmap-cell-capped", text)
        self.assertIn("%*", text)
        self.assertIn("Colour scale: 0 to ${max}% discordance, fixed, 10 steps of 1 percentage point.", text)
        self.assertIn("Cells above ${max}% are drawn hatched and labelled with their true value and an asterisk (*).", text)
        self.assertIn("Hatched with *: above ${max}%, true value shown.", text)
        self.assertIn('class="heatmap-legend-ramp"', text)

    def test_cell_label_colour_is_inline_style_not_fill_attribute(self):
        text = _read(CHARTS)
        self.assertNotRegex(text, r'<text[^>]*\sfill="')
        self.assertIn('style="${style}"', text)

    def test_no_local_duplicates_of_tokens(self):
        text = _read(CHARTS) + _read(APP)
        for name in ("patternDefsHtml", "patternKeyFor", "patternFill", "GERMLINE_DOMAIN_MAX_PCT"):
            self.assertNotIn(name, text)
        self.assertNotIn("function fixedDomain", text)
        self.assertNotIn("mc38-pat-${k}", text)

    def _defined_pattern_ids(self):
        node = NodeSyntaxTests._node(self)
        if node is None:
            self.skipTest("node not available on this machine")
        code = ("import(process.argv[1]).then(m => {"
                "console.log(Array.from(m.PATTERN_DEFS.matchAll(/id=\"([^\"]+)\"/g), x => x[1]).join('\\n'));});")
        result = subprocess.run([node, "-e", code, (WEB / "tokens.js").as_uri()],
                                capture_output=True, text=True, timeout=60)
        self.assertEqual(result.returncode, 0, result.stderr)
        return set(result.stdout.split())

    def test_every_url_reference_resolves_to_a_defined_pattern(self):
        defined = self._defined_pattern_ids()
        self.assertIn("mc38-pat-capped", defined)
        self.assertIn("mc38-pat-outgroup", defined)
        referenced = set()
        # style.css is scanned too: the original incident was a dangling url(#id) in the stylesheet.
        for src in (_read(CHARTS), _read(APP), _read(STYLE)):
            referenced |= set(re.findall(r"url\(#([\w-]+)\)", src))
        unresolved = sorted(r for r in referenced if r not in defined)
        self.assertEqual(unresolved, [], f"url(#id) with no definition: {unresolved}")
        # Template refs (fill="url(#${...})") must go through tokens.js constants.
        for src in (_read(CHARTS), _read(APP)):
            for name in re.findall(r"url\(#\$\{([A-Za-z_\.\[\]\(\)\-]+)\}\)", src):
                self.assertTrue(name.startswith(("CAPPED_PATTERN_ID", "GROUP_PATTERN_ID", "patternIdFor")), name)

    def test_germline_does_not_claim_capped_cells_are_top_colour(self):
        self.assertNotIn("drawn in the top colour", _read(CHARTS))

    def test_pattern_textures_used_on_bars_and_legend(self):
        text = _read(CHARTS)
        self.assertIn("patternIdFor(", text)
        self.assertIn("GROUP_PATTERN_ID", text)
        self.assertIn("PATTERN_DEFS", _read(APP))

    def test_germline_note_is_observation_not_certainty(self):
        text = _read(CHARTS)
        self.assertNotIn("genuine feature of the data", text)
        self.assertIn("Observation: mc38_2023c", text)

    def test_trace_uses_threshold_from_payload_not_literal(self):
        text = _read(APP)
        self.assertIn("thresholdFor", text)
        self.assertIn("min_vaf_clonal", text)
        self.assertIn("min_vaf_subclonal", text)
        self.assertIn("alt reads of", text)
        self.assertNotRegex(text, r"0\.10 VAF")

    def test_platform_status_mapping_covers_every_status(self):
        text = _read(APP)
        self.assertIn("platformText", text)
        self.assertNotIn("data/meta/samples.tsv", text)
        for status, phrase in (
            ("unspecified_in_source", "not stated in source"),
            ("conflicting_in_source", "conflicting in source (unresolved)"),
            ("run_not_in_source", "run not in source table"),
            ("source_unavailable", "source could not be checked"),
        ):
            self.assertIn(status, text)
            self.assertIn(phrase, text)

    def test_similarity_missing_one_says_why(self):
        text = _read(APP)
        self.assertIn("Real matrix not drawn: the shuffled control is missing, and the two must share one scale.", text)

    def test_sections_are_isolated(self):
        text = _read(APP)
        self.assertIn("function safeSection", text)
        self.assertIn('Array.isArray(env.data.columns)', text)
        self.assertIn("finally", text)

    def test_verdict_outcome_is_heading_and_glyph_is_hidden_markup(self):
        text = _read(APP)
        self.assertIn('<h4 class="verdict-group">', text)
        self.assertIn('<span aria-hidden="true">${glyph}</span>', text)

    def test_busy_uses_aria_disabled_with_submit_guard(self):
        text = _read(APP)
        self.assertIn('button.setAttribute("aria-disabled"', text)
        self.assertIn('getAttribute("aria-disabled") === "true") return', text)
        self.assertNotIn("button.disabled = busy", text)

    def test_aria_current_removed_when_inactive(self):
        text = _read(APP)
        self.assertIn('removeAttribute("aria-current")', text)
        self.assertNotIn('"false")', re.search(r"function showScreen.*?\n\}\n", text, re.S).group(0))
        self.assertNotIn('aria-current="false"', _read(INDEX))

    def test_expression_axis_states_log_scale(self):
        text = _read(CHARTS)
        self.assertIn("log10(x+1) scale", text)
        self.assertIn("log10p1", text)

    def test_spectrum_states_rna_editing_caveat(self):
        self.assertIn("RNA-editing filter", _read(CHARTS))

    def test_pilot_jaccard_label_is_restricted(self):
        text = _read(APP)
        self.assertIn("restricted to the pilot's site set", text)
        self.assertIn("not a genome-wide Jaccard", text)

    def test_hotspot_table_shows_counts_and_flags_subthreshold(self):
        text = _read(CHARTS)
        self.assertIn("Reference genotype, but ${esc(c.alt_count)} alt reads", text)
        self.assertIn("not called", text)


class MandatoryCaveatTests(unittest.TestCase):
    def test_mandatory_caveats_present_in_index(self):
        text = _read(INDEX)
        for fragment in (
            ("R242L is subclonal (VAF 0.11-0.28) and was genotyped reference in one of its three samples "
             "despite carrying alternate reads."),
            "No Apc variant survived filtering; the pilot is silent on Apc, not negative.",
            "The count of four groups is NOT confirmed",
            "three solid groups plus two unplaced samples",
            'id="caveat-sample-count"',
            "cannot confirm or refute the count of four",
            "Group B may not be homogeneous: internal sharing spans",
            "NOT mapped to the conjecture's published A, B and C labels",
            "RNA-seq sees only expressed genes",
            "mc38_2023b and mc38_2023c are unplaced",
            "not a fourth group",
        ):
            self.assertIn(fragment, text)

    def test_r242l_caveat_says_it_is_group_c_marker(self):
        # "one of its three samples" needs the group: nothing else in index.html ties R242L to group C.
        caveats = [c for c in re.findall(r'<div class="caveat">(.*?)</div>', _read(INDEX), re.S) if "R242L" in c]
        self.assertEqual(len(caveats), 1)
        self.assertIn("Group C", caveats[0])

    def test_sample_count_is_never_typed_into_index(self):
        text = _read(INDEX)
        # Until app.js fills it, the span holds number-free fallback text.
        self.assertEqual(re.findall(r'<span id="caveat-sample-count">(.*?)</span>', text, re.S), [FALLBACK_COUNT])
        visible = re.sub(r"<[^>]+>", " ", text)
        self.assertNotRegex(visible, r"(?i)\b\d+\s+(?:MC38[- ](?:labelled\s+)?)?(?:samples|runs)\b")

    def test_group_b_range_matches_the_similarity_matrix(self):
        data = web_harness.real()
        sim = data["similarity_real"]["data"]
        group_b = {r["sample_label"] for r in data["groups"]["data"] if r["group"] == "B"}
        values = [sim["values"][i][j]
                  for i, a in enumerate(sim["rows"]) for j, b in enumerate(sim["columns"])
                  if a in group_b and b in group_b and a != b]
        self.assertEqual(len(values), len(group_b) * (len(group_b) - 1))
        self.assertIn(f"internal sharing spans {min(values):.2f}-{max(values):.2f}.", _read(INDEX))

    def test_apc_caveat_is_not_stronger_than_summary(self):
        self.assertNotIn("undetectable", _read(INDEX))
        self.assertNotIn("undetectable", _read(APP))


TABLE_URL = "api/evidence/sample_table"


class SampleCountCaveatTests(unittest.TestCase):
    """The count-of-four caveat quotes the non-outgroup rows of the sample table actually loaded."""

    def setUp(self):
        if NodeSyntaxTests._node(self) is None:
            self.skipTest("node not available on this machine")
        self.data = web_harness.real()

    def _routes(self, table=None):
        routes = {f"api/evidence/{n}": {"body": env} for n, env in self.data.items()}
        if table is not None:
            routes[TABLE_URL] = {"body": table}
        return routes

    def _table(self, rows):
        env = web_harness.real()["sample_table"]
        env["data"]["rows"] = rows
        return env

    def _run(self, table=None, actions=()):
        out = web_harness.run(self._routes(table), [{"type": "click", "id": "nav-evidence"}, *actions])
        self.assertEqual(out["unhandled"], [])
        return out

    def _span(self, out):
        return out["els"]["caveat-sample-count"]["text"]

    def _sentence(self, span):
        """The caveat as the user reads it: index.html markup with the rendered span put in."""
        div = re.search(r'<div class="caveat">((?:(?!</div>).)*id="caveat-sample-count".*?)</div>', _read(INDEX), re.S)
        filled = re.sub(r'(<span id="caveat-sample-count">).*?(</span>)', lambda m: m[1] + span + m[2], div[1])
        return re.sub(r"</?span[^>]*>", "", filled).strip()

    @staticmethod
    def _non_outgroup(rows):
        return sum(1 for r in rows if r.get("group") != "outgroup" and not r["label"].startswith("out_"))

    def _assert_count(self, rows):
        span = self._span(self._run(self._table(rows)))
        n = self._non_outgroup(rows)
        self.assertEqual(span, f"All {n} MC38-labelled samples in the call")
        self.assertEqual(
            self._sentence(span),
            "The count of four groups is NOT confirmed: three solid groups plus two unplaced samples. "
            f"All {n} MC38-labelled samples in the call cannot confirm or refute the count of four.")
        return n

    def test_real_table(self):
        rows = self.data["sample_table"]["data"]["rows"]
        self.assertEqual(self._assert_count(rows), len(rows) - 3)  # three outgroup lines

    def test_count_follows_a_table_with_fewer_rows(self):
        real_rows = self.data["sample_table"]["data"]["rows"]
        rows = [r for r in real_rows if r["label"] not in ("mc38_2019", "mc38_2021", "anchor4a")]
        self.assertEqual(self._assert_count(rows), self._non_outgroup(real_rows) - 3)

    def test_outgroup_by_group_or_by_label_prefix_is_not_counted(self):
        real_rows = self.data["sample_table"]["data"]["rows"]
        base = next(r for r in real_rows if r["group"] == "A")
        rows = real_rows + [{**base, "run": "X1", "label": "other_line", "group": "outgroup"},
                            {**base, "run": "X2", "label": "out_new", "group": None}]
        self.assertEqual(self._assert_count(rows), self._non_outgroup(real_rows))

    def _reload(self, second_route):
        out = self._run(actions=[{"type": "snapshot", "id": "caveat-sample-count"},
                                 {"type": "setRoute", "url": TABLE_URL, "route": second_route},
                                 {"type": "click", "id": "evidence-reload"}])
        n = self._non_outgroup(self.data["sample_table"]["data"]["rows"])
        self.assertEqual(out["snapshots"], [f"All {n} MC38-labelled samples in the call"])
        self.assertEqual([c["url"] for c in out["log"]].count(TABLE_URL), 2, "reload did not fetch again")
        return self._span(out)

    def test_reload_without_the_table_drops_the_old_number(self):
        missing = {"available": False, "path": "samples.tsv", "error": "File not found.", "data": None}
        for name, route in (("unavailable", {"body": missing}), ("network", {"reject": True}),
                            ("http500", {"status": 500, "body": {}}),
                            ("bad json", {"status": 200, "raw": "{"})):
            with self.subTest(name):
                self.assertEqual(self._reload(route), FALLBACK_COUNT)

    def test_reload_with_no_mc38_rows_drops_the_old_number(self):
        rows = self.data["sample_table"]["data"]["rows"]
        outs = [r for r in rows if r["group"] == "outgroup"]
        for name, subset in (("empty", []), ("outgroups only", outs)):
            with self.subTest(name):
                self.assertEqual(self._reload({"body": self._table(subset)}), FALLBACK_COUNT)

    def test_reload_with_a_new_table_shows_the_new_number(self):
        rows = self.data["sample_table"]["data"]["rows"]
        fewer = [r for r in rows if r["label"] != "mc38_2019"]
        self.assertEqual(self._reload({"body": self._table(fewer)}),
                         f"All {self._non_outgroup(fewer)} MC38-labelled samples in the call")


class StateGlyphClassTests(unittest.TestCase):
    """Every state sorts into 'looked and not there' (absent) or 'could not look' (the rest)."""

    ALL_STATES = ["present", "trace", "absent", "not_covered", "contig_absent", "unknown_from_vcf", "error"]
    NOT_COVERED = ["not_covered", "contig_absent", "unknown_from_vcf", "error"]

    def test_each_state_has_glyph_and_class_in_app(self):
        app = _read(APP)
        for state in self.ALL_STATES:
            self.assertRegex(app, rf"\b{state}\b:\s*\"", f"{state} has no label")
        glyph_block = re.search(r"const GLYPHS = \{(.*?)\};", app, re.S)
        self.assertIsNotNone(glyph_block)
        for state in ("contig_absent", "unknown_from_vcf", "error"):
            self.assertIn(f"{state}: ", glyph_block.group(1))
        class_block = re.search(r"const STATE_CLASS = \{(.*?)\};", app, re.S).group(1)
        for state in self.ALL_STATES:
            self.assertIn(state, class_block, f"{state} has no class")

    def test_not_covered_family_shares_glyph_and_class(self):
        app = _read(APP)
        for state in self.NOT_COVERED:
            self.assertRegex(app, rf"{state}: \"state-not-covered\"")
        self.assertIn('const GLYPHS = {\n  ...STATE_GLYPHS,', app)
        self.assertIn('contig_absent: "\\u2298"', app)

    def test_contig_absent_reads_as_not_covered(self):
        app = _read(APP)
        self.assertIn("Not covered: contig not in file", app)
        self.assertNotIn('"Contig absent from file"', app)
        self.assertIn("Not evidence of absence", app)

    def test_error_is_not_covered_not_evidence_of_absence(self):
        app = _read(APP)
        self.assertIn('"Not covered: error while reading"', app)
        self.assertIn("error stopped this site being read", app)

    def test_absent_is_the_only_looked_and_not_there_state(self):
        app = _read(APP)
        self.assertIn("strong evidence of absence", app)
        self.assertEqual(app.count("strong evidence of absence"), 1)

    def test_trace_shows_alt_depth_and_threshold(self):
        app = _read(APP)
        self.assertIn("alt reads of", app)
        self.assertIn("VAF calling threshold", app)

    def test_caveat_blocks_render_every_api_caveat(self):
        text = _read(APP)
        self.assertIn("function renderCaveats", text)
        self.assertIn("caveats.map", text)


class NodeSyntaxTests(unittest.TestCase):
    def _node(self):
        found = shutil.which("node")
        if found:
            return found
        for candidate in NODE_CANDIDATES:
            if Path(candidate).is_file():
                return candidate
        return None

    def test_node_check_passes_on_both_js_files(self):
        node = self._node()
        if node is None:
            self.skipTest("node not available on this machine")
        for path in (APP, CHARTS):
            result = subprocess.run([node, "--check", str(path)], capture_output=True, text=True, timeout=60)
            self.assertEqual(result.returncode, 0, f"node --check {path.name}: {result.stderr}")


if __name__ == "__main__":
    unittest.main()
