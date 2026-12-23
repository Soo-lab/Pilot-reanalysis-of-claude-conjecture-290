"""Sentinel adversarial tests: ways mc38id could report something it did not measure.

Assertions state the CORRECT behaviour, so a failing test is a defect report.
All inputs are synthetic and written under TMPDIR. The panel cache is redirected there.
Real-CRAM coordinate checks (read-only) run only with MC38ID_SLOW_TESTS=1.

Run from mc38id/:  python -m unittest tests.test_sentinel_engine
"""

import contextlib
import importlib.util
import io
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import pysam

from mc38id import api, call, cli, config, genotype, panels
from tests.test_genotype import PilotThresholdsMixin, _write_alignments

APP = Path(__file__).resolve().parents[1]


class Base(PilotThresholdsMixin, unittest.TestCase):
    def setUp(self):
        super().setUp()
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        p = mock.patch.object(config, "CACHE_DIR", self.tmp / "cache")
        p.start()
        self.addCleanup(p.stop)


def site(pos, ref="G", alt="T", **kw):
    return dict(chrom="11", pos=pos, ref=ref, alt=alt, **kw)


def marker(group, state="absent", depth=100, alt=0):
    return {"site_id": "m" + group, "group": group, "state": state, "depth": depth,
            "alt_count": alt, "vaf": (alt / depth) if depth else None,
            "clonality": "subclonal" if group == "C" else "clonal"}


def scored(a, b, c):
    """a/b/c = (n_sites, n_covered, n_carried). Runs the real score_panels."""
    sites, groups, pos = [], {}, 1
    for g, (n, cov, car) in zip("ABC", (a, b, c)):
        keys = []
        for i in range(n):
            keys.append(("11", pos, "G", "T"))
            state = "present" if i < car else "absent" if i < cov else "unknown_from_vcf"
            sites.append(dict(chrom="11", pos=pos, ref="G", alt="T", state=state))
            pos += 1
        groups[g] = SimpleNamespace(members=[], sites=keys)
    return call.score_panels({"sites": sites}, SimpleNamespace(groups=groups))


def decide(present=(), states=None, a=(100, 100, 0), b=(100, 100, 0), c=(100, 100, 0), **cov):
    states = states or {}
    ms = [marker(g, "present", alt=70) if g in present else marker(g, states.get(g, "absent"))
          for g in "ABC"]
    return call.make_call(ms, scored(a, b, c), cov)


def write_vcf(path, records, samples=("me",), extra_header=()):
    """records: (pos, ref, alts, {sample: AD tuple}, filter, info-string)."""
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=11,length=121973369>",
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">',
             '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="a">',
             '##FILTER=<ID=strand_bias,Description="s">', *extra_header,
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)]
    for pos, ref, alts, ads, flt, info in records:
        cells = []
        for s in samples:
            ad = ads.get(s)
            cells.append("./.:." if ad is None else
                         ("0/1:" if sum(ad[1:]) else "0/0:") + ",".join(map(str, ad)))
        lines.append("\t".join(["11", str(pos), ".", ref, alts, ".", flt, info, "GT:AD", *cells]))
    Path(path).write_text("\n".join(lines) + "\n")
    return path


def pileup_bam(path, depth, alt=0, contig="11"):
    reads = [(91, "A" * 9 + ("T" if i < alt else "G") + "A" * 10) for i in range(depth)]
    _write_alignments(path, "bam", contig, 1000, reads or [(500, "A" * 20)])
    return path


class AbsentVersusNotCovered(Base):
    def one(self, depth, alt=0, **kw):
        bam = pileup_bam(self.tmp / f"d{depth}_{alt}.bam", depth, alt)
        with mock.patch.object(config, "REF_FASTA", self.tmp / "none.fa"):
            return genotype.genotype_sites(bam, [site(100, **kw)])["sites"][0]

    def test_depth_zero_has_no_vaf(self):
        s = self.one(0)
        self.assertEqual((s["state"], s["depth"], s["vaf"]), ("not_covered", 0, None))
        self.assertEqual(cli._vaf(s), "\u2014")

    def test_min_depth_boundary(self):
        self.assertEqual(self.one(7)["state"], "not_covered")
        self.assertEqual(self.one(8)["state"], "absent")
        self.assertEqual(cli._vaf(self.one(7, 3)), "\u2014")

    def test_overlapping_mates_count_once(self):
        """One fragment read from both ends is one observation (mpileup/samtools behaviour)."""
        bam = self.tmp / "pair.bam"
        header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "11", "LN": 1000}]}
        with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
            for flag in (99, 147):
                r = pysam.AlignedSegment(out.header)
                r.query_name, r.flag, r.reference_id, r.reference_start = "frag", flag, 0, 90
                r.query_sequence = "A" * 9 + "T" + "A" * 10
                r.query_qualities = pysam.qualitystring_to_array("?" * 20)
                r.mapping_quality, r.cigar = 60, ((0, 20),)
                r.next_reference_id, r.next_reference_start = 0, 90
                out.write(r)
        pysam.index(str(bam))
        with mock.patch.object(config, "REF_FASTA", self.tmp / "none.fa"):
            s = genotype.genotype_sites(bam, [site(100)])["sites"][0]
        self.assertEqual((s["depth"], s["alt_count"]), (1, 1))

    def test_min_depth_zero_cannot_turn_no_reads_into_absent(self):
        with mock.patch.object(config, "MIN_DEPTH", 0):
            self.assertNotEqual(genotype.classify(0, 0, 0.1), "absent")


class Thresholds(Base):
    def test_vaf_0094_depends_on_clonality(self):
        self.assertEqual(genotype.classify(171, 16, genotype.call_threshold("subclonal")), "present")
        self.assertEqual(genotype.classify(171, 16, genotype.call_threshold("clonal")), "trace")

    def test_env_overrides_take_effect(self):
        env = dict(os.environ, MC38ID_MIN_DEPTH="20", MC38ID_MIN_VAF="0.5")
        out = subprocess.run(
            [sys.executable, "-c", "from mc38id import genotype as g;"
             "print(g.classify(19,0,.1), g.classify(100,30,g.call_threshold('clonal')))"],
            cwd=APP, env=env, capture_output=True, text=True).stdout.split()
        self.assertEqual(out, ["not_covered", "trace"])


class VariantsOnlyVcf(Base):
    def test_missing_site_is_unknown_never_absent(self):
        v = write_vcf(self.tmp / "v.vcf", [(100, "G", "T", {"me": (5, 50)}, "PASS", ".")])
        r = genotype.genotype_sites(v, [site(100), site(200)])
        self.assertEqual([s["state"] for s in r["sites"]], ["present", "unknown_from_vcf"])
        self.assertIsNone(r["sites"][1]["depth"])
        self.assertIsNone(r["sites"][1]["vaf"])
        self.assertIn("never", r["vcf"]["limitation"])

    def test_end_info_tag_does_not_reclassify_as_gvcf(self):
        """One <DEL> with INFO/END must not drop the variants-only warning."""
        hdr = ['##INFO=<ID=END,Number=1,Type=Integer,Description="e">',
               '##ALT=<ID=DEL,Description="d">']
        v = write_vcf(self.tmp / "v.vcf", [(100, "G", "T", {"me": (5, 50)}, "PASS", "."),
                                           (300, "G", "<DEL>", {"me": (5, 5)}, "PASS", "END=400")],
                      extra_header=hdr)
        self.assertEqual(genotype.genotype_sites(v, [site(100)])["vcf"]["kind"], "variants_only")

    def test_filtered_record_is_not_evidence_of_presence(self):
        v = write_vcf(self.tmp / "v.vcf", [(100, "G", "T", {"me": (50, 20)}, "strand_bias", ".")])
        self.assertNotEqual(genotype.genotype_sites(v, [site(100)])["sites"][0]["state"], "present")


class Refusals(Base):
    def assertRefused(self, d, rule):
        self.assertEqual((d.verdict, d.rule_id, d.group, d.confidence), ("refuse", rule, None, None))

    def test_rules_2_to_7_refuse(self):
        self.assertRefused(decide(a=(100, 5, 0), b=(100, 5, 0), c=(100, 5, 0)), "insufficient_coverage")
        self.assertRefused(decide(states={g: "not_covered" for g in "ABC"}), "insufficient_coverage")
        self.assertRefused(decide(a=(100, 100, 20)), "host_dominated_pattern")
        self.assertRefused(decide(present="A", b=(100, 100, 90)), "marker_panel_disagreement")
        self.assertRefused(decide(a=(100, 100, 90), states={"A": "absent"}), "marker_panel_disagreement")
        self.assertRefused(decide(states={"A": "trace"}, a=(100, 100, 60), b=(100, 100, 30)),
                           "ambiguous_panels")

    def test_two_markers_never_pick_however_lopsided(self):
        for pair in ("AB", "AC", "BC", "ABC"):
            self.assertRefused(decide(present=pair, a=(100, 100, 100)), "conflicting_markers")

    def test_zero_panel_support_is_not_a_call(self):
        """Marker A present, every panel 0%: A wins the tie only because of its letter."""
        for g in "ABC":
            with self.subTest(group=g):
                self.assertEqual(decide(present=g).verdict, "refuse")

    def test_tied_panels_are_not_resolved_by_group_letter(self):
        for g in "AB":
            with self.subTest(group=g):
                d = decide(present=g, a=(100, 100, 80), b=(100, 100, 80))
                self.assertEqual(d.verdict, "refuse")

    def test_one_covered_panel_site_is_not_high_confidence(self):
        d = decide(present="A", a=(300, 1, 1))
        self.assertNotEqual(d.confidence, "high", d.reason)

    def test_variants_only_mixture_is_not_called(self):
        """VCF input: only carried sites have records, so every fraction is trivially 100%."""
        d = decide(present="A", states={"B": "unknown_from_vcf", "C": "unknown_from_vcf"},
                   a=(395, 313, 313), b=(327, 0, 0), c=(194, 173, 173), vcf_kind="variants_only")
        self.assertEqual(d.verdict, "refuse", d.reason)

    def test_failed_marker_read_blocks_a_high_call(self):
        d = decide(present="A", states={"B": "error"}, a=(100, 100, 80))
        self.assertNotEqual(d.confidence, "high")


class RefusalText(Base):
    def test_all_zero_panels_are_not_described_as_uncovered(self):
        d = decide(states={"A": "trace"})
        self.assertNotIn("fewer than two groups covered", d.reason)


class GroupCCap(Base):
    def test_c_never_above_moderate(self):
        for d in (decide(present="C", c=(100, 100, 100)),
                  decide(states={"C": "not_covered"}, c=(100, 100, 100))):
            self.assertEqual((d.group, d.confidence), ("C", "moderate"))


class ZeroDivision(Base):
    def test_empty_panels_give_none(self):
        s = scored((0, 0, 0), (0, 0, 0), (0, 0, 0))
        self.assertIsNone(s["A"]["fraction_carried"])
        self.assertIsNone(s["A"]["jaccard"])
        self.assertIsNone(s["totals"]["panel_covered_fraction"])


class ErrorPaths(Base):
    def code(self, path, **kw):
        err = genotype.genotype_sites(path, [site(100)], **kw)["input_error"]
        return err and err["code"]

    def test_input_errors(self):
        self.assertEqual(self.code(self.tmp / "nope.bam"), "file_not_found")
        junk = self.tmp / "junk.bam"
        junk.write_bytes(b"\x00\x01garbage")
        self.assertEqual(self.code(junk), "unrecognized_format")
        bam = pileup_bam(self.tmp / "x.bam", 10)
        os.remove(f"{bam}.bai")
        self.assertEqual(self.code(bam), "unindexed")
        cram = self.tmp / "x.cram"
        cram.write_bytes(b"CRAM\x03\x00" + b"\0" * 40)
        with mock.patch.object(config, "REF_FASTA", self.tmp / "none.fa"):
            self.assertEqual(self.code(cram), "reference_missing")
        other = pileup_bam(self.tmp / "o.bam", 10, contig="scaffold_9")
        with mock.patch.object(config, "REF_FASTA", self.tmp / "none.fa"):
            self.assertEqual(self.code(other), "contig_mismatch")
        multi = write_vcf(self.tmp / "m.vcf", [], samples=("s1", "s2"))
        self.assertEqual(self.code(multi), "sample_required")

    def test_chr_prefix_is_mapped_not_missed(self):
        bam = pileup_bam(self.tmp / "c.bam", 10, contig="chr11")
        with mock.patch.object(config, "REF_FASTA", self.tmp / "none.fa"):
            s = genotype.genotype_sites(bam, [site(100)])["sites"][0]
        self.assertEqual((s["contig"], s["depth"]), ("chr11", 10))

    def test_truncated_bam_is_an_input_error(self):
        import random
        rnd = random.Random(1)
        reads = [(91, "".join(rnd.choice("ACGT") for _ in range(100))) for _ in range(3000)]
        bam = self.tmp / "t.bam"
        _write_alignments(bam, "bam", "11", 1000, reads)
        data = bam.read_bytes()
        bam.write_bytes(data[: len(data) // 2])
        with mock.patch.object(config, "REF_FASTA", self.tmp / "none.fa"):
            r = genotype.genotype_sites(bam, [site(100)])
        self.assertIsNotNone(r["input_error"], [(s["state"], s["depth"]) for s in r["sites"]])

    def test_bad_marker_table_no_traceback(self):
        bad = self.tmp / "bad.tsv"
        bad.write_text("a\tb\n1\t2\n")
        v = write_vcf(self.tmp / "v.vcf", [])
        fake = SimpleNamespace(available=True, groups={g: SimpleNamespace(sites=[]) for g in "ABC"})
        with mock.patch.object(panels, "derive_panels", return_value=fake), \
                contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(cli.main(["report", str(v), "--markers", str(bad)]), 1)

    def test_multiallelic_panel_site_does_not_crash(self):
        v = write_vcf(self.tmp / "v.vcf", [(100, "G", "T,C", {"me": (5, 5, 5)}, "PASS", ".")])
        g = self.tmp / "g.tsv"
        g.write_text("sample_label\tgroup\nme\tA\n")
        p = panels.derive_panels(v, g, use_cache=False)
        genotype.genotype_sites(v, p.groups["A"].sites)  # must not raise


class Panels_(Base):
    def build(self, records, samples):
        v = write_vcf(self.tmp / "s.vcf", records, samples=samples)
        g = self.tmp / "g.tsv"
        g.write_text("sample_label\tgroup\na1\tA\nb1\tB\nc1\tC\n")
        return panels.derive_panels(v, g)

    def rec(self, pos, *carriers, samples=("a1", "b1", "c1", "out_new")):
        return (pos, "G", "T", {s: ((5, 9) if s in carriers else (20, 0)) for s in samples},
                "PASS", ".")

    def test_out_samples_excluded_and_cache_invalidated(self):
        s = ("a1", "b1", "c1", "out_new")
        p1 = self.build([self.rec(100, "a1", "out_new"), self.rec(150, "a1"),
                         self.rec(200, "out_new")], s)
        self.assertNotIn("out_new", p1.sample_groups)
        self.assertEqual([m for g in p1.groups.values() for m in g.members], ["a1", "b1", "c1"])
        # 100 is shared with an outgroup so it is not exclusive; 150 (members only) survives.
        self.assertEqual([k[1] for k in p1.groups["A"].sites], [150])
        self.assertEqual(sum(g.exclusive_size for g in p1.groups.values()), 1)

        v, g = self.tmp / "s.vcf", self.tmp / "g.tsv"
        self.assertTrue(panels.derive_panels(v, g).from_cache)
        # Change the VCF only. build() would rewrite g.tsv, which alone invalidates the cache.
        write_vcf(v, [self.rec(100, "a1"), self.rec(300, "b1")], samples=s)
        p2 = panels.derive_panels(v, g)
        self.assertFalse(p2.from_cache)
        self.assertEqual([k[1] for k in p2.groups["B"].sites], [300])

        self.assertTrue(panels.derive_panels(v, g).from_cache)
        with mock.patch.object(panels, "RULE_VERSION", panels.RULE_VERSION + 1):
            self.assertFalse(panels.derive_panels(v, g).from_cache)

    def test_outgroup_shared_site_leaves_exclusive_but_stays_in_union(self):
        s = ("a1", "b1", "c1", "out_new", "out_two")
        rec = lambda pos, *c: self.rec(pos, *c, samples=s)
        p = self.build([
            rec(100, "a1", "out_new"),
            rec(101, "a1", "out_new", "out_two"),  # two outgroups, still one removed site
            rec(102, "a1"),
            rec(200, "b1", "out_two"),
            rec(201, "b1"),
            rec(300, "c1"),
            rec(400, "a1", "b1", "out_new"),       # never exclusive, so not "removed"
            rec(500, "out_new"),                   # outgroup only: in no union
        ], s)
        got = {g: ([k[1] for k in gp.sites], gp.union_size, gp.exclusive_size, gp.outgroup_removed)
               for g, gp in p.groups.items()}
        self.assertEqual(got, {"A": ([102], 4, 1, 2),
                               "B": ([201], 3, 1, 1),
                               "C": ([300], 1, 1, 0)})
        self.assertEqual(p.outgroup_union_size, 5)
        cached = panels.derive_panels(self.tmp / "s.vcf", self.tmp / "g.tsv")
        self.assertTrue(cached.from_cache)
        self.assertEqual({g: gp.outgroup_removed for g, gp in cached.groups.items()},
                         {"A": 2, "B": 1, "C": 0})

    def test_outgroup_identified_by_label_or_by_groups_tsv(self):
        # out_x is wrongly listed as A; line9 is an outgroup by groups.tsv only; u1 is unplaced.
        s = ("a1", "b1", "c1", "out_x", "line9", "u1")
        v = write_vcf(self.tmp / "s.vcf", [
            self.rec(100, "a1", "out_x", samples=s), self.rec(101, "a1", "line9", samples=s),
            self.rec(102, "a1", "u1", samples=s)], samples=s)
        g = self.tmp / "g.tsv"
        g.write_text("sample_label\tgroup\na1\tA\nb1\tB\nc1\tC\n"
                     "out_x\tA\nline9\toutgroup\nu1\tunplaced\n")
        p = panels.derive_panels(v, g)
        self.assertEqual(p.sample_groups, {"a1": "A", "b1": "B", "c1": "C"})
        self.assertEqual(p.groups["A"].members, ["a1"])
        self.assertEqual([k[1] for k in p.groups["A"].sites], [102])  # unplaced never subtracts
        self.assertEqual(p.groups["A"].outgroup_removed, 2)


class Presentation(Base):
    def test_web_reads_a_field_the_api_sends(self):
        js = (APP / "mc38id" / "web" / "app.js").read_text()
        row = api._panel_row(scored((1, 1, 1), (1, 1, 0), (1, 1, 0))["A"])
        import re
        used = set(re.findall(r"\bp\.([a-z_]+)", js.split("function renderPanelsTable")[1]
                              .split("\nfunction ")[0]))
        self.assertEqual(used - set(row), set())

    def calibrate(self):
        spec = importlib.util.spec_from_file_location("calibrate_s", APP / "scripts" / "calibrate.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod

    def test_markers_only_is_labelled_and_never_picks(self):
        read = self.calibrate()._marker_reading
        for ms in ([marker("A", "present", alt=70)], [marker(g) for g in "ABC"]):
            self.assertTrue(read(ms).startswith("markers only"))
        self.assertIn("not picked", read([marker(g, "present", alt=70) for g in "AB"]))

    def test_markers_only_does_not_call_trace_absent(self):
        text = self.calibrate()._marker_reading(
            [marker("A", "trace", alt=9), marker("B"), marker("C")])
        self.assertNotIn("all covered markers absent", text)


@unittest.skipUnless(os.environ.get("MC38ID_SLOW_TESTS") == "1", "set MC38ID_SLOW_TESTS=1")
class RealCramCoordinates(PilotThresholdsMixin, unittest.TestCase):
    """Markers only (seconds), cross-checked with samtools mpileup on the same CRAM."""

    def test_marker_counts_match_samtools(self):
        ref = config.REPO_ROOT / "data" / "ref" / "GRCm39.fa"
        for run in ("SRR13594944", "SRR8558688", "SRR11171670"):
            cram = config.REPO_ROOT / "data" / "cram" / f"{run}.cram"
            res = genotype.genotype_sites(cram, api.load_marker_sites(), ref_fasta=ref)
            for s in res["sites"]:
                with self.subTest(run=run, pos=s["pos"]):
                    out = pysam.mpileup("-f", str(ref), "-q", "20", "-Q", "13", "-d", "100000",
                                        "-r", f"11:{s['pos']}-{s['pos']}", str(cram))
                    row = [l.split("\t") for l in out.splitlines() if l.split("\t")[1] == str(s["pos"])][0]
                    alt = row[4].upper().count("T")
                    self.assertAlmostEqual(s["alt_count"] / s["depth"], alt / int(row[3]), delta=0.03)
                    self.assertEqual(s["depth"], int(row[3]), "depth differs from samtools")

    def test_truncated_cram_is_an_input_error(self):
        """About 30 s. A half-copied CRAM must not produce a verdict."""
        src = config.REPO_ROOT / "data" / "cram" / "SRR13594944.cram"
        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch.object(config, "CACHE_DIR", Path(tmp) / "cache"):
            cram = Path(tmp) / "trunc.cram"
            with open(src, "rb") as fh:
                cram.write_bytes(fh.read(70_000_000))
            Path(f"{cram}.crai").write_bytes(Path(f"{src}.crai").read_bytes())
            r = api.build_report(cram, ref=config.REPO_ROOT / "data" / "ref" / "GRCm39.fa")
        self.assertIsNotNone(r["input_error"], r["verdict"])


if __name__ == "__main__":
    unittest.main()
