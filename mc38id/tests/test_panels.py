"""Tests for mc38id/mc38id/panels.py. Run from mc38id/: python -m unittest discover

Synthetic VCFs and groups files are written to a temp directory. The real-VCF tests
read results/variants/somatic.vcf.gz and check against an independent recount with
pysam, not against numbers typed into this file.
"""

import logging
import os
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from mc38id import config
from mc38id import panels

REAL_VCF = config.RESULTS_DIR / "variants" / "somatic.vcf.gz"
REAL_GROUPS = config.APP_DATA_DIR / "groups.tsv"


def write_vcf(path, samples, records):
    """records: list of (chrom, pos, ref, alt, {sample: GT}); missing samples get 0/0."""
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=11,length=1000000>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples),
    ]
    for i, (chrom, pos, ref, alt, gts) in enumerate(records):
        cols = [chrom, str(pos), f"s{i}", ref, alt, ".", "PASS", ".", "GT"]
        cols += [gts.get(s, "0/0") for s in samples]
        lines.append("\t".join(cols))
    Path(path).write_text("\n".join(lines) + "\n")


def write_groups(path, rows):
    """rows: list of (sample_label, group)."""
    lines = ["sample_label\trun\tgroup\tnote"]
    for label, group in rows:
        lines.append(f"{label}\tSRR_{label}\t{group}\ttest")
    Path(path).write_text("\n".join(lines) + "\n")


class _TmpMixin:
    # Synthetic VCFs are not the published data set, so the published-figure check is
    # switched off for them. The real-VCF tests set this to False.
    mute_published_check = True

    def setUp(self):
        self._tmp = tempfile.mkdtemp(prefix="mc38id_panels_test_")
        self.tmp = Path(self._tmp)
        self._cache_patch = mock.patch.object(config, "CACHE_DIR", self.tmp / "cache")
        self._cache_patch.start()
        self._published_patch = None
        if self.mute_published_check:
            self._published_patch = mock.patch.object(panels, "_published_counts", return_value={})
            self._published_patch.start()

    def tearDown(self):
        if self._published_patch is not None:
            self._published_patch.stop()
        self._cache_patch.stop()
        shutil.rmtree(self._tmp, ignore_errors=True)


SYNTH_SAMPLES = ["a1", "a2", "b1", "c1", "u1", "out_X"]
SYNTH_ROWS = [
    ("a1", "A"), ("a2", "A"), ("b1", "B"), ("c1", "C"), ("u1", "unplaced"), ("out_X", "outgroup"),
]
# Hand-worked expectations for the synthetic set below:
#   s0 a1 only (A)                         -> A excl
#   s1 a1 + b1 (A, B shared)                -> A and B union, neither exclusive
#   s2 c1 only (C)                          -> C excl
#   s3 u1 only (unplaced)                   -> all_sites only
#   s4 out_X only                           -> all_sites only
#   s5 a2 phased 0|1 (A)                    -> A excl
#   s6 a2 ./. (not carried)                 -> all_sites only
#   s7 a1 + out_X carrying (A)              -> A union only (outgroup carrier subtracts)
#   s8 a1 + u1 carrying (A)                 -> A excl (unplaced does not subtract)
SYNTH_RECORDS = [
    ("11", 100, "G", "A", {"a1": "0/1"}),
    ("11", 200, "C", "T", {"a1": "1/1", "b1": "0/1"}),
    ("11", 300, "T", "G", {"c1": "0/1"}),
    ("11", 400, "A", "C", {"u1": "0/1"}),
    ("11", 500, "G", "T", {"out_X": "1/1"}),
    ("11", 600, "A", "G", {"a2": "0|1"}),
    ("11", 700, "C", "A", {"a2": "./."}),
    ("11", 800, "G", "C", {"a1": "0/1", "out_X": "0/1"}),
    ("11", 900, "T", "A", {"a1": "0/1", "u1": "1/1"}),
]


class ComputePanelsTests(unittest.TestCase):
    def setUp(self):
        self.membership = {"a1": "A", "a2": "A", "b1": "B", "c1": "C"}
        rows = []
        for chrom, pos, ref, alt, gts in SYNTH_RECORDS:
            carriers = [s for s, gt in gts.items()
                        if any(x not in (".", "0") for x in gt.replace("|", "/").split("/"))]
            rows.append((chrom, pos, ref, alt, carriers))
        self.rows = rows
        self.samples = SYNTH_SAMPLES

    def test_union_and_exclusive_sizes(self):
        _, dups, groups, _ = panels.compute_panels(self.samples, self.rows, self.membership)
        self.assertEqual(dups, 0)
        self.assertEqual((groups["A"]["union_size"], groups["A"]["exclusive_size"]), (5, 3))
        self.assertEqual((groups["B"]["union_size"], groups["B"]["exclusive_size"]), (1, 0))
        self.assertEqual((groups["C"]["union_size"], groups["C"]["exclusive_size"]), (1, 1))

    def test_exclusive_sites_are_in_vcf_order(self):
        _, _, groups, _ = panels.compute_panels(self.samples, self.rows, self.membership)
        self.assertEqual(
            groups["A"]["sites"],
            [("11", 100, "G", "A"), ("11", 600, "A", "G"), ("11", 900, "T", "A")],
        )

    def test_all_sites_includes_every_record(self):
        all_sites, _, _, _ = panels.compute_panels(self.samples, self.rows, self.membership)
        self.assertEqual(len(all_sites), len(SYNTH_RECORDS))
        self.assertEqual(all_sites[0], ("11", 100, "G", "A"))

    def test_duplicate_site_merges_carriers(self):
        rows = [("11", 5, "A", "G", ["a1"]), ("11", 5, "A", "G", ["b1"])]
        all_sites, dups, groups, _ = panels.compute_panels(["a1", "b1"], rows, {"a1": "A", "b1": "B"})
        self.assertEqual(dups, 1)
        self.assertEqual(all_sites, [("11", 5, "A", "G")])
        self.assertEqual(groups["A"]["union_size"], 1)
        self.assertEqual(groups["B"]["union_size"], 1)
        self.assertEqual(groups["A"]["exclusive_size"], 0)  # shared once merged

    def test_members_follow_vcf_sample_order(self):
        _, _, groups, _ = panels.compute_panels(self.samples, self.rows, self.membership)
        self.assertEqual(groups["A"]["members"], ["a1", "a2"])


class ClassifySamplesTests(unittest.TestCase):
    def test_out_prefix_is_outgroup_even_when_listed_as_a(self):
        membership, skipped = panels.classify_samples(["out_B16"], {"out_B16": "A"})
        self.assertEqual(membership, {})
        self.assertEqual(skipped[0]["kind"], "conflict")

    def test_out_prefix_not_listed_is_outgroup(self):
        membership, skipped = panels.classify_samples(["out_LLC"], {})
        self.assertEqual(membership, {})
        self.assertEqual(skipped[0]["kind"], "outgroup_unlisted")

    def test_unplaced_and_outgroup_excluded(self):
        membership, skipped = panels.classify_samples(
            ["u1", "o1"], {"u1": "unplaced", "o1": "outgroup"})
        self.assertEqual(membership, {})
        self.assertEqual({s["kind"] for s in skipped}, {"excluded"})

    def test_absent_from_groups_and_absent_from_vcf(self):
        membership, skipped = panels.classify_samples(["a1", "x9"], {"a1": "A", "b9": "B"})
        self.assertEqual(membership, {"a1": "A"})
        kinds = {s["sample"]: s["kind"] for s in skipped}
        self.assertEqual(kinds, {"x9": "absent_from_groups", "b9": "absent_from_vcf"})

    def test_unknown_group_label_skipped(self):
        membership, skipped = panels.classify_samples(["q1"], {"q1": "Z"})
        self.assertEqual(membership, {})
        self.assertEqual(skipped[0]["kind"], "unknown_group")


class DeriveSyntheticTests(_TmpMixin, unittest.TestCase):
    def _inputs(self, samples=SYNTH_SAMPLES, rows=SYNTH_ROWS, records=SYNTH_RECORDS):
        vcf = self.tmp / "synth.vcf"
        groups = self.tmp / "groups.tsv"
        write_vcf(vcf, samples, records)
        write_groups(groups, rows)
        return vcf, groups

    def test_end_to_end_numbers(self):
        vcf, groups = self._inputs()
        p = panels.derive_panels(vcf, groups)
        self.assertTrue(p.available, p.error)
        self.assertEqual(p.source_sample_count, len(SYNTH_SAMPLES))
        self.assertEqual(len(p.all_sites), len(SYNTH_RECORDS))
        self.assertEqual(p.groups["A"].union_size, 5)
        self.assertEqual(p.groups["A"].exclusive_size, 3)
        self.assertEqual(p.sample_groups, {"a1": "A", "a2": "A", "b1": "B", "c1": "C"})

    def test_out_prefix_samples_keep_unions_and_remove_exclusives(self):
        """out_* carrying every site: unions and members unchanged, every exclusive site removed.

        Hand-worked: with the outgroups on every record, A's MC38-only exclusive sites are
        100, 600, 800, 900 (all removed); B has none exclusive; C's only site (300) is removed.
        The run logs a warning if an out_ sample is unlisted.
        """
        base_vcf, groups = self._inputs()
        base = panels.derive_panels(base_vcf, groups, use_cache=False)
        rec_all = [(c, p_, r, a, {**g, **{"out_B16": "1/1", "out_LLC": "1/1"}})
                   for c, p_, r, a, g in SYNTH_RECORDS]
        samples = SYNTH_SAMPLES + ["out_B16", "out_LLC"]
        vcf2 = self.tmp / "synth_out.vcf"
        write_vcf(vcf2, samples, rec_all)
        with self.assertLogs("mc38id.panels", level=logging.WARNING) as cm:
            p = panels.derive_panels(vcf2, groups, use_cache=False)
        self.assertTrue(p.available)
        self.assertEqual({g: p.groups[g].union_size for g in "ABC"},
                         {g: base.groups[g].union_size for g in "ABC"})
        self.assertEqual({g: p.groups[g].exclusive_size for g in "ABC"}, {"A": 0, "B": 0, "C": 0})
        self.assertEqual({g: p.groups[g].outgroup_removed for g in "ABC"}, {"A": 4, "B": 0, "C": 1})
        self.assertEqual(p.outgroup_union_size, len(SYNTH_RECORDS))
        self.assertTrue(any("out_B16" in line for line in cm.output))

    def test_missing_vcf_is_plain_error(self):
        _, groups = self._inputs()
        p = panels.derive_panels(self.tmp / "nope.vcf.gz", groups)
        self.assertFalse(p.available)
        self.assertIn("not present", p.error)
        self.assertEqual(p.groups, {})

    def test_missing_groups_is_plain_error(self):
        vcf, _ = self._inputs()
        p = panels.derive_panels(vcf, self.tmp / "nope.tsv")
        self.assertFalse(p.available)
        self.assertIn("sample group file", p.error)

    def test_garbage_vcf_is_plain_error_not_raise(self):
        _, groups = self._inputs()
        bad = self.tmp / "bad.vcf"
        bad.write_text("this is not a vcf\n")
        p = panels.derive_panels(bad, groups, use_cache=False)
        self.assertFalse(p.available)
        self.assertTrue(p.error)

    def test_no_mc38_samples_in_vcf_is_error(self):
        vcf, groups = self._inputs(samples=["u1", "out_X"], records=[("11", 1, "A", "G", {})])
        p = panels.derive_panels(vcf, groups, use_cache=False)
        self.assertFalse(p.available)
        self.assertIn("None of the A, B or C", p.error)

    def test_absent_sample_warns_not_crashes(self):
        vcf, groups = self._inputs(rows=SYNTH_ROWS + [("ghost", "B")])
        with self.assertLogs("mc38id.panels", level=logging.WARNING) as cm:
            p = panels.derive_panels(vcf, groups, use_cache=False)
        self.assertTrue(p.available)
        self.assertTrue(any("ghost" in line for line in cm.output))
        self.assertIn("ghost", {s["sample"] for s in p.skipped})

    def test_conflicting_duplicate_label_is_skipped(self):
        vcf, groups = self._inputs(rows=SYNTH_ROWS + [("a2", "B")])
        p = panels.derive_panels(vcf, groups, use_cache=False)
        self.assertNotIn("a2", p.sample_groups)
        self.assertIn("conflict", {s["kind"] for s in p.skipped})

    def test_missing_gt_and_phased_gt(self):
        records = [("11", 10, "A", "G", {"a1": "0|1"}), ("11", 20, "A", "G", {"a1": "./."})]
        vcf, groups = self._inputs(samples=["a1"], rows=[("a1", "A")], records=records)
        p = panels.derive_panels(vcf, groups, use_cache=False)
        self.assertEqual(p.groups["A"].union_size, 1)
        self.assertEqual(p.groups["A"].exclusive_size, 1)
        self.assertEqual(len(p.all_sites), 2)

    def test_published_check_logs_on_mismatch(self):
        fake = {"A": (999, 1), "B": (333, 327), "C": (199, 194)}
        groups = {g: {"union_size": 401 if g == "A" else 333, "exclusive_size": 395 if g == "A" else 327}
                  for g in "ABC"}
        groups["C"] = {"union_size": 199, "exclusive_size": 194}
        with mock.patch.object(panels, "_published_counts", return_value=fake):
            with self.assertLogs("mc38id.panels", level=logging.WARNING) as cm:
                checks = panels._run_checks(groups)
        self.assertEqual([c["match"] for c in checks], [False, True, True])
        self.assertTrue(any("differs from the published figures" in line for line in cm.output))

    def test_published_check_silent_on_match(self):
        fake = {"A": (401, 395)}
        groups = {"A": {"union_size": 401, "exclusive_size": 395}}
        with mock.patch.object(panels, "_published_counts", return_value=fake):
            with self.assertNoLogs("mc38id.panels", level=logging.WARNING):
                checks = panels._run_checks(groups)
        self.assertTrue(checks[0]["match"])

    def test_published_counts_missing_summary_is_empty(self):
        with mock.patch.object(config, "RESULTS_DIR", self.tmp / "no_results"):
            self.assertEqual(panels._published_counts(), {})


OUTGROUP_SAMPLES = ["a1", "a2", "b1", "o9", "out_X", "out_Y"]
OUTGROUP_ROWS = [
    ("a1", "A"), ("a2", "A"), ("b1", "B"),
    ("o9", "outgroup"),  # outgroup by groups.tsv label only, no out_ prefix
    ("out_X", "outgroup"), ("out_Y", "outgroup"),
]
OUTGROUP_RECORDS = [
    ("11", 100, "G", "A", {"a1": "0/1", "out_X": "0/1"}),          # A union, A removed
    ("11", 200, "C", "T", {"a1": "0/1"}),                          # A exclusive
    ("11", 300, "T", "G", {"a2": "0/1", "b1": "0/1"}),             # A and B shared
    ("11", 400, "A", "C", {"b1": "0/1", "o9": "1/1"}),             # B union, B removed
    ("11", 500, "G", "T", {"b1": "0/1"}),                          # B exclusive
    ("11", 600, "A", "G", {"out_X": "0/1", "out_Y": "0/1"}),       # outgroup only
    ("11", 700, "C", "A", {"a2": "0/1", "out_Y": "0/1"}),          # A union, A removed
    ("11", 800, "G", "C", {"a1": "0/1", "b1": "0/1", "out_X": "0/1"}),  # shared, nothing removed
]
# Hand-worked expectations for OUTGROUP_RECORDS:
#   A: union 5 (100, 200, 300, 700, 800), exclusive 1 (200), outgroup_removed 2 (100, 700)
#   B: union 4 (300, 400, 500, 800), exclusive 1 (500), outgroup_removed 1 (400)
#   C: nothing
#   outgroup_union_size 5 (100, 400, 600, 700, 800)


class OutgroupSubtractionTests(_TmpMixin, unittest.TestCase):
    """Exclusive panels lose sites that an outgroup carries. Unions and members do not change."""

    def _synthetic(self):
        vcf = self.tmp / "outgroup.vcf"
        groups = self.tmp / "outgroup_groups.tsv"
        write_vcf(vcf, OUTGROUP_SAMPLES, OUTGROUP_RECORDS)
        write_groups(groups, OUTGROUP_ROWS)
        return vcf, groups

    def test_shared_with_outgroup_is_excluded_but_counted_in_union(self):
        rows = [("11", 100, "G", "A", ["a1", "out_X"])]
        _, _, out, out_union = panels.compute_panels(["a1", "out_X"], rows, {"a1": "A"})
        self.assertEqual(out["A"]["union_size"], 1)
        self.assertEqual(out["A"]["exclusive_size"], 0)
        self.assertEqual(out["A"]["outgroup_removed"], 1)
        self.assertEqual(out["A"]["sites"], [])
        self.assertEqual(out_union, 1)

    def test_site_carried_only_by_members_is_kept(self):
        rows = [("11", 100, "G", "A", ["a1"])]
        _, _, out, out_union = panels.compute_panels(["a1", "out_X"], rows, {"a1": "A"})
        self.assertEqual(out["A"]["sites"], [("11", 100, "G", "A")])
        self.assertEqual(out["A"]["outgroup_removed"], 0)
        self.assertEqual(out_union, 0)

    def test_removed_count_ignores_sites_already_shared(self):
        rows = [("11", 100, "G", "A", ["a1", "b1", "out_X"])]
        _, _, out, out_union = panels.compute_panels(
            ["a1", "b1", "out_X"], rows, {"a1": "A", "b1": "B"})
        self.assertEqual(out["A"]["outgroup_removed"], 0)
        self.assertEqual(out["B"]["outgroup_removed"], 0)
        self.assertEqual(out_union, 1)

    def test_outgroup_rule_uses_prefix_or_groups_label(self):
        # a1 is not listed at all, so its status is unknown and it counts as an outgroup
        # (conservative: it can only shrink exclusive panels). u1 is a settled non-outgroup.
        self.assertEqual(
            panels.outgroup_samples(["a1", "o9", "out_X", "u1"], {"o9": "outgroup", "u1": "unplaced"}),
            ["a1", "o9", "out_X"])

    def test_unplaced_carrier_does_not_subtract(self):
        rows = [("11", 100, "G", "A", ["a1", "u1"])]
        _, _, out, out_union = panels.compute_panels(["a1", "u1"], rows, {"a1": "A"})
        self.assertEqual(out["A"]["exclusive_size"], 1)
        self.assertEqual(out["A"]["outgroup_removed"], 0)
        self.assertEqual(out_union, 0)

    def test_end_to_end_subtraction_counts(self):
        vcf, groups = self._synthetic()
        p = panels.derive_panels(vcf, groups, use_cache=False)
        self.assertTrue(p.available, p.error)
        self.assertEqual(
            (p.groups["A"].union_size, p.groups["A"].exclusive_size, p.groups["A"].outgroup_removed),
            (5, 1, 2))
        self.assertEqual(
            (p.groups["B"].union_size, p.groups["B"].exclusive_size, p.groups["B"].outgroup_removed),
            (4, 1, 1))
        self.assertEqual(
            (p.groups["C"].union_size, p.groups["C"].exclusive_size, p.groups["C"].outgroup_removed),
            (0, 0, 0))
        self.assertEqual(p.outgroup_union_size, 5)
        self.assertEqual(p.groups["A"].sites, [("11", 200, "C", "T")])
        self.assertEqual(p.groups["B"].sites, [("11", 500, "G", "T")])

    def test_to_dict_exposes_outgroup_counts_and_keeps_old_keys(self):
        vcf, groups = self._synthetic()
        d = panels.derive_panels(vcf, groups, use_cache=False).to_dict()
        self.assertEqual(d["outgroup_union_size"], 5)
        self.assertEqual(d["groups"]["A"]["outgroup_removed"], 2)
        self.assertEqual(d["groups"]["B"]["outgroup_removed"], 1)
        for key in ("group", "members", "union_size", "exclusive_size", "sites"):
            self.assertIn(key, d["groups"]["A"])

    def test_rule_version_change_invalidates_cache(self):
        vcf, groups = self._synthetic()
        with mock.patch.object(panels, "RULE_VERSION", panels.RULE_VERSION - 1):
            panels.derive_panels(vcf, groups)
        p = panels.derive_panels(vcf, groups)
        self.assertFalse(p.from_cache)
        self.assertTrue(p.available)


class ConflictingOutgroupTests(_TmpMixin, unittest.TestCase):
    """A sample listed twice with conflicting groups must never lose its outgroup status.

    Regression guard for a silent path: the conflict used to drop the label from the mapping,
    so an outgroup without the out_ prefix stopped subtracting and every exclusive panel
    came out too large.
    """

    def _derive(self, samples, rows, records):
        vcf = self.tmp / "conf.vcf"
        groups = self.tmp / "conf_groups.tsv"
        write_vcf(vcf, samples, records)
        write_groups(groups, rows)
        return vcf, groups

    def test_conflicting_outgroup_without_prefix_still_subtracts(self):
        # o9 is listed as outgroup AND as A. Site 100 is carried by a1 and o9 and must not be
        # exclusive to A. Site 200 is a1 alone and stays exclusive.
        vcf, groups = self._derive(
            ["a1", "o9"],
            [("a1", "A"), ("o9", "outgroup"), ("o9", "A")],
            [("11", 100, "G", "A", {"a1": "0/1", "o9": "0/1"}),
             ("11", 200, "C", "T", {"a1": "0/1"})],
        )
        with self.assertLogs("mc38id.panels", level=logging.WARNING) as cm:
            p = panels.derive_panels(vcf, groups, use_cache=False)
        self.assertTrue(p.available, p.error)
        self.assertEqual(
            (p.groups["A"].union_size, p.groups["A"].exclusive_size, p.groups["A"].outgroup_removed),
            (2, 1, 1))
        self.assertEqual(p.groups["A"].sites, [("11", 200, "C", "T")])
        self.assertEqual(p.outgroup_union_size, 1)
        self.assertEqual(p.sample_groups, {"a1": "A"})
        self.assertTrue(any("o9" in line for line in cm.output))

    def test_conflict_is_reported_in_skipped_and_to_dict(self):
        vcf, groups = self._derive(
            ["a1", "o9"],
            [("a1", "A"), ("o9", "outgroup"), ("o9", "A")],
            [("11", 100, "G", "A", {"a1": "0/1", "o9": "0/1"})],
        )
        p = panels.derive_panels(vcf, groups, use_cache=False)
        conflicts = [s for s in p.skipped if s["kind"] == "conflict"]
        self.assertEqual([s["sample"] for s in conflicts], ["o9"])
        self.assertIn("treated as outgroup", conflicts[0]["reason"])
        d = p.to_dict()
        self.assertIn({"sample": "o9", "kind": "conflict", "reason": conflicts[0]["reason"]}, d["skipped"])

    def test_conflicting_non_outgroup_sample_behaves_as_before(self):
        # a2 is listed as A and as B: no outgroup row, no out_ prefix. It is dropped from
        # membership and does not subtract, exactly as before this change. Site 100 (a1 + a2)
        # stays exclusive to A. Site 200 (a2 + b1) is exclusive to B once a2 is dropped.
        vcf, groups = self._derive(
            ["a1", "a2", "b1"],
            [("a1", "A"), ("a2", "A"), ("a2", "B"), ("b1", "B")],
            [("11", 100, "G", "A", {"a1": "0/1", "a2": "0/1"}),
             ("11", 200, "T", "C", {"a2": "0/1", "b1": "0/1"})],
        )
        p = panels.derive_panels(vcf, groups, use_cache=False)
        self.assertTrue(p.available, p.error)
        self.assertEqual(p.groups["A"].union_size, 1)
        self.assertEqual(p.groups["A"].exclusive_size, 1)
        self.assertEqual(p.groups["A"].outgroup_removed, 0)
        self.assertEqual(p.groups["B"].union_size, 1)
        self.assertEqual(p.groups["B"].exclusive_size, 1)
        self.assertEqual(p.outgroup_union_size, 0)
        self.assertEqual(p.sample_groups, {"a1": "A", "b1": "B"})
        kinds = {s["sample"]: s["kind"] for s in p.skipped}
        self.assertEqual(kinds["a2"], "conflict")
        self.assertIn("skipped", next(s["reason"] for s in p.skipped if s["sample"] == "a2"))

    def test_undetermined_unknown_label_subtracts_and_warns(self):
        vcf, groups = self._derive(
            ["a1", "z1"],
            [("a1", "A"), ("z1", "Z")],
            [("11", 100, "G", "A", {"a1": "0/1", "z1": "0/1"}),
             ("11", 200, "C", "T", {"a1": "0/1"})],
        )
        with self.assertLogs("mc38id.panels", level=logging.WARNING) as cm:
            p = panels.derive_panels(vcf, groups, use_cache=False)
        self.assertEqual(
            (p.groups["A"].union_size, p.groups["A"].exclusive_size, p.groups["A"].outgroup_removed),
            (2, 1, 1))
        self.assertEqual(p.outgroup_union_size, 1)
        self.assertIn("unknown_group", {s["kind"] for s in p.skipped})
        self.assertTrue(any("z1" in line for line in cm.output))

    def test_unlisted_vcf_sample_subtracts_and_warns(self):
        vcf, groups = self._derive(
            ["a1", "x1"],
            [("a1", "A")],
            [("11", 100, "G", "A", {"a1": "0/1", "x1": "0/1"}),
             ("11", 200, "C", "T", {"a1": "0/1"})],
        )
        with self.assertLogs("mc38id.panels", level=logging.WARNING) as cm:
            p = panels.derive_panels(vcf, groups, use_cache=False)
        self.assertEqual(p.groups["A"].exclusive_size, 1)
        self.assertEqual(p.groups["A"].outgroup_removed, 1)
        self.assertIn("absent_from_groups", {s["kind"] for s in p.skipped})
        self.assertTrue(any("x1" in line for line in cm.output))

    def test_outgroup_status_survives_conflict_and_case_variants(self):
        self.assertEqual(
            panels.outgroup_samples(["o9"], {}, {"o9": ["outgroup", "A"]}), ["o9"])
        self.assertEqual(
            panels.outgroup_samples(["o9"], {"o9": "Outgroup"}), ["o9"])
        self.assertEqual(
            panels.outgroup_samples(["u1"], {}, {"u1": ["A", "unplaced"]}), [])
        self.assertEqual(
            panels.outgroup_samples(["out_X"], {}, {"out_X": ["A", "B"]}), ["out_X"])

    def test_conflict_on_sample_absent_from_vcf_is_reported(self):
        membership, skipped = panels.classify_samples(["a1"], {"a1": "A"}, {"z9": ["A", "B"]})
        self.assertEqual(membership, {"a1": "A"})
        self.assertIn({"sample": "z9", "kind": "conflict"},
                      [{k: s[k] for k in ("sample", "kind")} for s in skipped])


class CacheTests(_TmpMixin, unittest.TestCase):
    def setUp(self):
        super().setUp()
        self.vcf = self.tmp / "c.vcf"
        self.groups = self.tmp / "g.tsv"
        write_vcf(self.vcf, SYNTH_SAMPLES, SYNTH_RECORDS)
        write_groups(self.groups, SYNTH_ROWS)

    def test_second_call_hits_cache_with_identical_result(self):
        p1 = panels.derive_panels(self.vcf, self.groups)
        p2 = panels.derive_panels(self.vcf, self.groups)
        self.assertFalse(p1.from_cache)
        self.assertTrue(p2.from_cache)
        d1, d2 = p1.to_dict(), p2.to_dict()
        d1.pop("from_cache")
        d2.pop("from_cache")
        self.assertEqual(d1, d2)

    def test_mtime_change_invalidates(self):
        panels.derive_panels(self.vcf, self.groups)
        os.utime(self.vcf, (1900000000, 1900000000))
        p = panels.derive_panels(self.vcf, self.groups)
        self.assertFalse(p.from_cache)

    def test_different_path_invalidates(self):
        panels.derive_panels(self.vcf, self.groups)
        copy = self.tmp / "copy.vcf"
        shutil.copy(self.vcf, copy)
        p = panels.derive_panels(copy, self.groups)
        self.assertFalse(p.from_cache)

    def test_tampered_key_is_ignored(self):
        panels.derive_panels(self.vcf, self.groups)
        cache_file = config.CACHE_DIR / panels.CACHE_FILE_NAME
        text = cache_file.read_text().replace('"key": "', '"key": "00', 1)
        cache_file.write_text(text)
        p = panels.derive_panels(self.vcf, self.groups)
        self.assertFalse(p.from_cache)
        self.assertTrue(p.available)

    def test_use_cache_false_never_reads(self):
        panels.derive_panels(self.vcf, self.groups)
        p = panels.derive_panels(self.vcf, self.groups, use_cache=False)
        self.assertFalse(p.from_cache)


class RealVcfTests(_TmpMixin, unittest.TestCase):
    """Runs on the repo's current somatic VCF and groups.tsv."""

    mute_published_check = False

    @classmethod
    def setUpClass(cls):
        if not REAL_VCF.is_file() or not REAL_GROUPS.is_file():
            raise unittest.SkipTest("real VCF or groups.tsv not present")

    def test_real_panels_match_independent_pysam_recount(self):
        import pysam

        p = panels.derive_panels(REAL_VCF, REAL_GROUPS, use_cache=False)
        self.assertTrue(p.available, p.error)

        # Independent recount: plain loops over pysam records, no code shared with panels.py.
        vf = pysam.VariantFile(str(REAL_VCF))
        vcf_samples = list(vf.header.samples)
        groups_rows = [ln.split("\t") for ln in REAL_GROUPS.read_text().splitlines()[1:] if ln.strip()]
        grp = {r[0]: r[2] for r in groups_rows}
        members = {g: {s for s in vcf_samples if grp.get(s) == g and not s.startswith("out_")}
                   for g in "ABC"}
        outgroup = {s for s in vcf_samples if s.startswith("out_") or grp.get(s) == "outgroup"}
        union = {g: [] for g in "ABC"}
        excl = {g: [] for g in "ABC"}
        removed = {g: [] for g in "ABC"}
        out_union = []
        n_records = 0
        for rec in vf:
            n_records += 1
            carrying = set()
            for s in vcf_samples:
                gt = rec.samples[s]["GT"]
                if any(a not in (None, 0) for a in gt):
                    carrying.add(s)
            site = (rec.chrom, rec.pos, rec.ref, ",".join(rec.alts))
            hit_outgroup = bool(carrying & outgroup)
            if hit_outgroup:
                out_union.append(site)
            groups_hit = {g for g in "ABC" if carrying & members[g]}
            for g in groups_hit:
                union[g].append(site)
                if groups_hit - {g}:
                    continue
                (removed if hit_outgroup else excl)[g].append(site)
        vf.close()

        self.assertEqual(len(p.all_sites), n_records)
        self.assertEqual(p.outgroup_union_size, len(out_union))
        for g in "ABC":
            self.assertEqual(p.groups[g].union_size, len(union[g]), g)
            self.assertEqual(p.groups[g].exclusive_size, len(excl[g]), g)
            self.assertEqual(p.groups[g].outgroup_removed, len(removed[g]), g)
            self.assertEqual(p.groups[g].sites, excl[g], g)

    def test_real_published_checks_are_reported(self):
        p = panels.derive_panels(REAL_VCF, REAL_GROUPS, use_cache=False)
        self.assertTrue(p.available, p.error)
        self.assertEqual(sorted(c["group"] for c in p.checks), ["A", "B", "C"])
        for c in p.checks:
            self.assertEqual(
                c["match"],
                c["union"] == c["published_union"] and c["exclusive"] == c["published_exclusive"],
            )

    def test_real_cache_round_trip(self):
        p1 = panels.derive_panels(REAL_VCF, REAL_GROUPS)
        p2 = panels.derive_panels(REAL_VCF, REAL_GROUPS)
        self.assertTrue(p2.from_cache)
        d1, d2 = p1.to_dict(), p2.to_dict()
        d1.pop("from_cache")
        d2.pop("from_cache")
        self.assertEqual(d1, d2)


if __name__ == "__main__":
    unittest.main()
