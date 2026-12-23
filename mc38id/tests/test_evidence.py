"""Tests for mc38id/mc38id/evidence.py. Run from mc38id/: python -m unittest discover

Real-file tests check structure and label preservation, not frozen numbers, because the
result files are regenerated. Missing-file and malformed-file tests use temp directories.
"""

import csv
import json
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from mc38id import config
from mc38id import evidence as ev

ENVELOPE_KEYS = {"available", "path", "error", "mtime", "mtime_iso", "size", "data"}


class HotspotCellTests(unittest.TestCase):
    def test_called_het(self):
        c = ev._parse_hotspot_cell("0/1:41,109")
        self.assertTrue(c["called"])
        self.assertEqual((c["genotype"], c["ref_count"], c["alt_count"], c["depth"]), ("0/1", 41, 109, 150))
        self.assertAlmostEqual(c["vaf"], 109 / 150)

    def test_called_zero_alt_is_not_missing(self):
        c = ev._parse_hotspot_cell("0/0:153,0")
        self.assertTrue(c["called"])
        self.assertEqual(c["alt_count"], 0)
        self.assertEqual(c["vaf"], 0.0)

    def test_sub_threshold_genotype_with_alt_reads(self):
        c = ev._parse_hotspot_cell("0/0:124,15")
        self.assertTrue(c["called"])
        self.assertEqual(c["genotype"], "0/0")
        self.assertEqual(c["alt_count"], 15)

    def test_no_call_is_distinct_from_zero_alt(self):
        for raw in ("./.", ".|.", "", "./.:0,0", "./.:5,3"):
            c = ev._parse_hotspot_cell(raw)
            self.assertFalse(c["called"], raw)
            self.assertIsNone(c["alt_count"], raw)
            self.assertIsNone(c["vaf"], raw)

    def test_zero_depth_called_has_no_vaf(self):
        c = ev._parse_hotspot_cell("0/0:0,0")
        self.assertTrue(c["called"])
        self.assertEqual(c["depth"], 0)
        self.assertIsNone(c["vaf"])

    def test_malformed_cell_flagged_not_raised(self):
        c = ev._parse_hotspot_cell("banana")
        self.assertFalse(c["called"])
        self.assertIn("parse_error", c)


class _TmpMixin:
    def setUp(self):
        self._tmp = tempfile.mkdtemp(prefix="mc38id_ev_test_")
        self.tmp = Path(self._tmp)

    def tearDown(self):
        shutil.rmtree(self._tmp, ignore_errors=True)

    def write(self, name, text):
        p = self.tmp / name
        p.write_text(text, encoding="utf-8")
        return p


class SyntheticParseTests(_TmpMixin, unittest.TestCase):
    def test_square_matrix_keeps_labels(self):
        p = self.write("m.tsv", "\tx1\tx2\nx1\t1.0\t0.5\nrowB\t0.5\t1.0\n")
        env = ev.load_similarity_real(p)
        self.assertFalse(env["available"])
        self.assertIn("square", env["error"])
        p = self.write("m.tsv", "\tx1\tx2\nx1\t1.0\t0.5\nx2\t0.5\t1.0\n")
        env = ev.load_similarity_real(p)
        self.assertTrue(env["available"], env["error"])
        self.assertEqual(env["data"]["rows"], ["x1", "x2"])
        self.assertEqual(env["data"]["columns"], ["x1", "x2"])

    def test_non_square_matrix_is_error(self):
        p = self.write("m.tsv", "\tx1\tx2\nrowA\t1.0\t0.5\n")
        env = ev.load_similarity_real(p)
        self.assertFalse(env["available"])
        self.assertIn("square", env["error"])

    def test_non_numeric_matrix_cell_is_error(self):
        p = self.write("m.tsv", "\tx1\tx2\nx1\t1.0\tNA\nx2\t0.5\t1.0\n")
        env = ev.load_germline_discordance(p)
        self.assertFalse(env["available"])
        self.assertIn("non-numeric", env["error"])

    def test_ragged_row_is_error(self):
        p = self.write("t.tsv", "\tC>A\tC>T\nGroup A\t1.0\n")
        env = ev.load_spectrum(p)
        self.assertFalse(env["available"])
        self.assertIn("cells", env["error"])

    def test_empty_file_is_error(self):
        p = self.write("e.tsv", "\n\n")
        env = ev.load_spectrum(p)
        self.assertFalse(env["available"])
        self.assertIn("empty", env["error"])

    def test_hotspot_header_must_match(self):
        p = self.write("h.tsv", "chrom\tgene\tpos\tref\talt\tconsequence\tprotein_change\tS1\n11\tTrp53\t1\tG\tT\tx\ty\t0/1:1,1\n")
        env = ev.load_hotspots(p)
        self.assertFalse(env["available"])
        self.assertIn("must start with", env["error"])

    def test_hotspot_parse_small_file(self):
        p = self.write(
            "h.tsv",
            "gene\tchrom\tpos\tref\talt\tconsequence\tprotein_change\tS1\tS2\n"
            "Trp53\t11\t69480413\tG\tT\tmissense_variant\tG260V\t0/1:41,109\t./.\n",
        )
        env = ev.load_hotspots(p)
        self.assertTrue(env["available"], env["error"])
        row = env["data"]["rows"][0]
        self.assertEqual(row["pos"], 69480413)
        self.assertEqual(row["calls"]["S1"]["alt_count"], 109)
        self.assertFalse(row["calls"]["S2"]["called"])
        self.assertIsNone(row["calls"]["S2"]["alt_count"])
        self.assertEqual(env["data"]["samples"], ["S1", "S2"])

    def test_sample_table_join_and_unmatched(self):
        groups = self.write(
            "groups.tsv",
            "sample_label\trun\tgroup\tnote\nanchor4a\tSRR1\tA\tanchors\nmc38_2018\tERR2\tB\tmajority\n",
        )
        samples = self.write(
            "samples.tsv",
            "run\tstudy\tyear\tlabel\ttype\tnote\n"
            "SRR1\tPRJ1\t2021\tanchor4a\ttumor\tn\n"
            "SRR9\tPRJ9\t2019\tmystery\tcells\tn\n",
        )
        env = ev.load_sample_table(samples, groups)
        self.assertTrue(env["available"], env["error"])
        self.assertEqual(env["data"]["rows"][0]["group"], "A")
        self.assertIsNone(env["data"]["rows"][1]["group"])
        self.assertEqual(env["data"]["unmatched_runs"], ["SRR9"])
        self.assertEqual(env["data"]["rows"][0]["year"], 2021)

    def test_sample_table_without_groups_file_still_loads(self):
        samples = self.write(
            "samples.tsv",
            "run\tstudy\tyear\tlabel\ttype\tnote\nSRR1\tPRJ1\t2021\tanchor4a\ttumor\tn\n",
        )
        env = ev.load_sample_table(samples, self.tmp / "absent_groups.tsv")
        self.assertTrue(env["available"])
        self.assertFalse(env["data"]["groups_available"])
        self.assertIsNone(env["data"]["rows"][0]["group"])


class PlatformJoinTests(_TmpMixin, unittest.TestCase):
    """ENA platform join on run_accession == run, using synthetic files only."""

    ENA_HEADER = "run_accession\tstudy_accession\tsample_title\tinstrument_model\tread_count\tfirst_public\n"

    def _samples(self):
        return self.write(
            "samples.tsv",
            "run\tstudy\tyear\tlabel\ttype\tnote\n"
            "R_OK\tP1\t2021\ta\ttumor\tn\n"
            "R_BLANK\tP1\t2021\tb\ttumor\tn\n"
            "R_UNSPEC\tP1\t2021\tc\ttumor\tn\n"
            "R_CONFLICT\tP1\t2021\td\ttumor\tn\n"
            "R_ABSENT\tP2\t2026\te\toutgroup\tn\n",
        )

    def _ena(self, body):
        return self.write("ena.tsv", self.ENA_HEADER + body)

    def test_join_statuses_and_none_for_absent(self):
        ena = self._ena(
            "R_OK\tPRJ1\tt\tIllumina NovaSeq 6000\t100\t2021-01-01\n"
            "R_BLANK\tPRJ1\tt\t\t\t\n"
            "R_UNSPEC\tPRJ1\tt\tunspecified\t5\t2021-02-02\n"
            "R_CONFLICT\tPRJ1\tt\tIllumina HiSeq 2500\t1\t\n"
            "R_CONFLICT\tPRJ1\tt\tIllumina NovaSeq 6000\t1\t\n"
        )
        env = ev.load_sample_table(self._samples(), self.tmp / "nope_groups.tsv", ena)
        self.assertTrue(env["available"], env["error"])
        rows = {r["run"]: r for r in env["data"]["rows"]}
        self.assertEqual(rows["R_OK"]["platform"], "Illumina NovaSeq 6000")
        self.assertEqual(rows["R_OK"]["platform_status"], "recorded")
        self.assertEqual(rows["R_OK"]["read_count"], 100)
        self.assertEqual(rows["R_OK"]["first_public"], "2021-01-01")
        self.assertIsNone(rows["R_BLANK"]["platform"])
        self.assertEqual(rows["R_BLANK"]["platform_status"], "unspecified_in_source")
        self.assertIsNone(rows["R_UNSPEC"]["platform"])
        self.assertEqual(rows["R_UNSPEC"]["platform_status"], "unspecified_in_source")
        self.assertEqual(rows["R_UNSPEC"]["read_count"], 5)
        self.assertIsNone(rows["R_CONFLICT"]["platform"])
        self.assertEqual(rows["R_CONFLICT"]["platform_status"], "conflicting_in_source")
        self.assertIsNone(rows["R_ABSENT"]["platform"])
        self.assertEqual(rows["R_ABSENT"]["platform_status"], "run_not_in_source")
        self.assertIsNone(rows["R_ABSENT"]["read_count"])
        self.assertIsNone(rows["R_ABSENT"]["first_public"])
        self.assertEqual(env["data"]["platform_unmatched_runs"], ["R_ABSENT"])
        self.assertTrue(env["data"]["platform_source"]["available"])
        self.assertIsNone(env["data"]["platform_source"]["error"])

    def test_missing_ena_file_still_loads_with_none_platforms(self):
        missing = self.tmp / "no_ena.tsv"
        env = ev.load_sample_table(self._samples(), self.tmp / "nope_groups.tsv", missing)
        self.assertEqual(set(env), ENVELOPE_KEYS)
        self.assertTrue(env["available"], env["error"])
        src = env["data"]["platform_source"]
        self.assertFalse(src["available"])
        self.assertIn("not present", src["error"])
        self.assertEqual(src["path"], str(missing))
        self.assertEqual(env["data"]["platform_unmatched_runs"], [])
        for r in env["data"]["rows"]:
            self.assertIsNone(r["platform"], r["run"])
            self.assertEqual(r["platform_status"], "source_unavailable")

    def test_ena_file_without_instrument_column_is_source_unavailable(self):
        ena = self.write("ena.tsv", "run_accession\tsample_title\nR_OK\tx\n")
        env = ev.load_sample_table(self._samples(), self.tmp / "nope_groups.tsv", ena)
        self.assertTrue(env["available"], env["error"])
        self.assertFalse(env["data"]["platform_source"]["available"])
        self.assertIn("instrument_model", env["data"]["platform_source"]["error"])
        self.assertTrue(all(r["platform"] is None for r in env["data"]["rows"]))

    def test_ena_loader_missing_file_envelope(self):
        env = ev.load_ena_search(self.tmp / "nope.tsv")
        self.assertEqual(set(env), ENVELOPE_KEYS)
        self.assertFalse(env["available"])
        self.assertIsNone(env["data"])


class MissingFileTests(_TmpMixin, unittest.TestCase):
    """Nonexistent paths must give available=False with a readable error, never raise."""

    def test_every_loader_missing_path(self):
        missing = self.tmp / "nope.tsv"
        loaders = [
            ev.load_similarity_real, ev.load_similarity_shuffled, ev.load_germline_discordance,
            ev.load_spectrum, ev.load_signatures_96, ev.load_signature_fit,
            ev.load_expression_by_group, ev.load_expression_cpm, ev.load_hotspots, ev.load_groups,
        ]
        for fn in loaders:
            with self.subTest(loader=fn.__name__):
                env = fn(missing)
                self.assertEqual(set(env), ENVELOPE_KEYS)
                self.assertFalse(env["available"])
                self.assertIn("not present", env["error"])
                self.assertIsNone(env["data"])
                self.assertIsNone(env["mtime"])
                self.assertEqual(env["path"], str(missing))

    def test_sample_table_missing(self):
        env = ev.load_sample_table(self.tmp / "nope.tsv", self.tmp / "nope_groups.tsv")
        self.assertFalse(env["available"])
        self.assertIn("not present", env["error"])

    def test_directory_instead_of_file(self):
        env = ev.load_spectrum(self.tmp)
        self.assertFalse(env["available"])
        self.assertIn("not a regular file", env["error"])

    def test_load_all_with_empty_results_dir_never_raises(self):
        empty = self.tmp / "results"
        empty.mkdir()
        with mock.patch.object(config, "RESULTS_DIR", empty), \
             mock.patch.object(config, "APP_DATA_DIR", self.tmp / "data"), \
             mock.patch.object(config, "SAMPLES_TSV", self.tmp / "samples.tsv"):
            everything = ev.load_all()
        self.assertEqual(set(everything), {
            "similarity_real", "similarity_shuffled", "hotspots", "spectrum", "signatures_96",
            "signature_fit", "expression_by_group", "expression_cpm", "germline_discordance",
            "samples", "groups",
        })
        for name, env in everything.items():
            self.assertFalse(env["available"], name)
            self.assertTrue(env["error"], name)
        json.dumps(everything)  # must be JSON-serialisable


class RealFileTests(unittest.TestCase):
    """The repo's current result files. Structure and labels only; numbers are not frozen."""

    @classmethod
    def setUpClass(cls):
        cls.everything = ev.load_all()

    def test_every_envelope_has_keys_and_mtime(self):
        for name, env in self.everything.items():
            with self.subTest(name=name):
                self.assertEqual(set(env), ENVELOPE_KEYS)
                self.assertTrue(env["available"], env["error"])
                self.assertIsInstance(env["mtime"], float)
                self.assertTrue(env["mtime_iso"])
                json.dumps(env)

    def test_matrices_are_square_with_matching_labels(self):
        for name in ("similarity_real", "similarity_shuffled", "germline_discordance"):
            d = self.everything[name]["data"]
            with self.subTest(name=name):
                self.assertEqual(d["rows"], d["columns"])
                self.assertEqual(len(d["values"]), len(d["rows"]))
                self.assertTrue(all(len(r) == len(d["columns"]) for r in d["values"]))

    def test_spectrum_labels_preserved_as_in_file(self):
        raw = (config.RESULTS_DIR / "spectrum.tsv").read_text().splitlines()
        file_labels = [ln.split("\t")[0] for ln in raw[1:] if ln.strip()]
        self.assertEqual([r["label"] for r in self.everything["spectrum"]["data"]["rows"]], file_labels)

    def test_hotspot_calls_cover_every_sample(self):
        d = self.everything["hotspots"]["data"]
        self.assertTrue(d["rows"])
        for row in d["rows"]:
            self.assertEqual(set(row["calls"]), set(d["samples"]))
            for call in row["calls"].values():
                self.assertIn("called", call)
                self.assertNotIn("parse_error", call)

    def test_samples_table_fully_joined(self):
        d = self.everything["samples"]["data"]
        self.assertEqual(d["unmatched_runs"], [])
        self.assertTrue(all(r["group"] for r in d["rows"]))

    def test_platform_matches_ena_dump_for_every_run(self):
        """Expected platforms are read from the ENA dump at runtime, not frozen here."""
        d = self.everything["samples"]["data"]
        self.assertTrue(d["platform_source"]["available"], d["platform_source"]["error"])
        ena = {}
        with (config.REPO_ROOT / "data" / "meta" / "ena_mc38_search.tsv").open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                ena.setdefault(r["run_accession"], []).append(r["instrument_model"].strip())
        for row in d["rows"]:
            with self.subTest(run=row["run"]):
                models = ena.get(row["run"])
                if models is None:
                    self.assertIsNone(row["platform"])
                    self.assertEqual(row["platform_status"], "run_not_in_source")
                else:
                    model = models[0]
                    if model in ("", "unspecified"):
                        self.assertIsNone(row["platform"])
                        self.assertEqual(row["platform_status"], "unspecified_in_source")
                    else:
                        self.assertEqual(row["platform"], model)
                        self.assertEqual(row["platform_status"], "recorded")
                self.assertNotIn(row["platform"], ("", "unknown", "unspecified"))
        self.assertEqual(
            d["platform_unmatched_runs"],
            [r["run"] for r in d["rows"] if r["platform_status"] == "run_not_in_source"],
        )

    def test_expression_cpm_rows_match_file(self):
        d = self.everything["expression_cpm"]["data"]
        raw = (config.RESULTS_DIR / "expression_cpm.tsv").read_text().splitlines()
        self.assertEqual(len(d["rows"]), len([ln for ln in raw[1:] if ln.strip()]))
        self.assertEqual(d["columns"][0], "label")


if __name__ == "__main__":
    unittest.main()
