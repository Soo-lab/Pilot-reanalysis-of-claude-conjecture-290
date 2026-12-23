"""Tests for mc38id/mc38id/genotype.py. Fast and deterministic.

Every alignment and VCF input is a tiny synthetic file written to a temp directory
(TMPDIR). No real CRAM is genotyped here; the full CRAM runs are in scripts/calibrate.py.
Thresholds are pinned to the pilot values so the tests do not depend on environment overrides.

Run from mc38id/:  python -m unittest tests.test_genotype
"""

import shutil
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import pysam

from mc38id import config, genotype

PILOT_THRESHOLDS = {
    "MIN_BASEQ": 13,
    "MIN_MAPQ": 20,
    "MIN_DEPTH": 8,
    "MIN_ALT_READS": 3,
    "MIN_VAF": 0.10,
    "SUBCLONAL_MIN_VAF": 0.05,
}


class PilotThresholdsMixin:
    def setUp(self):
        super().setUp()
        for name, value in PILOT_THRESHOLDS.items():
            patcher = mock.patch.object(config, name, value)
            patcher.start()
            self.addCleanup(patcher.stop)


def _write_alignments(path, fmt, contig, contig_len, reads, fasta=None):
    """Write sorted, indexed BAM or CRAM. reads: (1-based start, sequence) pairs.

    Every read is a perfect match with mapping quality 60 and base quality 30.
    """
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": contig, "LN": contig_len}]}
    if fmt == "cram":
        out_kwargs = {"reference_filename": str(fasta)}
        mode = "wc"
    else:
        out_kwargs = {}
        mode = "wb"
    with pysam.AlignmentFile(str(path), mode, header=header, **out_kwargs) as out:
        for i, (start, seq) in enumerate(sorted(reads, key=lambda r: r[0])):
            seg = pysam.AlignedSegment(out.header)
            seg.query_name = f"read{i}"
            seg.query_sequence = seq
            seg.flag = 0
            seg.reference_id = 0
            seg.reference_start = start - 1  # 1-based read start -> 0-based pysam start
            seg.mapping_quality = 60
            seg.cigar = ((0, len(seq)),)     # 0 = M
            seg.query_qualities = pysam.qualitystring_to_array("?" * len(seq))  # '?' = Q30
            out.write(seg)
    pysam.index(str(path))


# Site-level fixtures shared by the alignment tests.
# Reads X (10 reads, 1-based start 101, length 20): offset 9 is 1-based position 110.
#   6 reads carry G at 110, 4 carry T. Every other base is A.
# Reads Y (3 reads, start 1001, length 20): all C. Position 1010 has depth 3.
X_BASES_AT_110 = ["G"] * 6 + ["T"] * 4
ALIGNMENT_READS = (
    [(101, "A" * 9 + b + "A" * 10) for b in X_BASES_AT_110]
    + [(1001, "C" * 20) for _ in range(3)]
)


class AlignmentFixtureMixin(PilotThresholdsMixin):
    """Writes the BAM fixtures once per class."""

    @classmethod
    def setUpClass(cls):
        cls._tmp = Path(tempfile.mkdtemp(prefix="mc38id_genotype_test_"))
        cls.bam = cls._tmp / "reads.bam"
        _write_alignments(cls.bam, "bam", "chr11", 200000, ALIGNMENT_READS)
        cls.other_bam = cls._tmp / "other_contig.bam"
        _write_alignments(cls.other_bam, "bam", "chr1", 200000, [])

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls._tmp, ignore_errors=True)

    def setUp(self):
        super().setUp()
        # No reference for BAM input: the default GRCm39 path must not be picked up in tests.
        absent_ref = mock.patch.object(config, "REF_FASTA", self._tmp / "no_such_reference.fa")
        absent_ref.start()
        self.addCleanup(absent_ref.stop)


SITES = [
    {"site_id": "x_110", "chrom": "chr11", "pos": 110, "ref": "G", "alt": "T", "clonality": "clonal"},
    {"site_id": "x_111", "chrom": "chr11", "pos": 111, "ref": "A", "alt": "G", "clonality": "clonal"},
    {"site_id": "x_109", "chrom": "chr11", "pos": 109, "ref": "A", "alt": "T", "clonality": "clonal"},
    {"site_id": "low_1010", "chrom": "chr11", "pos": 1010, "ref": "C", "alt": "T", "clonality": "clonal"},
    {"site_id": "none_5000", "chrom": "chr11", "pos": 5000, "ref": "A", "alt": "G", "clonality": "clonal"},
    {"site_id": "other_contig", "chrom": "chr12", "pos": 110, "ref": "G", "alt": "T", "clonality": "clonal"},
]


class ClassifyTests(PilotThresholdsMixin, unittest.TestCase):
    def test_absent_needs_depth_at_minimum_and_zero_alt(self):
        self.assertEqual(genotype.classify(config.MIN_DEPTH, 0, 0.10), "absent")
        self.assertEqual(genotype.classify(164, 0, 0.10), "absent")

    def test_depth_one_below_minimum_is_not_covered_not_absent(self):
        self.assertEqual(genotype.classify(config.MIN_DEPTH - 1, 0, 0.10), "not_covered")

    def test_not_covered_wins_even_with_alt_reads(self):
        self.assertEqual(genotype.classify(7, 5, 0.10), "not_covered")

    def test_alt_below_min_alt_reads_is_trace_even_at_high_vaf(self):
        # 2/10 = VAF 0.20 clears the threshold, but 2 alt reads is below MIN_ALT_READS (3).
        self.assertEqual(genotype.classify(10, 2, 0.10), "trace")

    def test_vaf_below_threshold_is_trace(self):
        self.assertEqual(genotype.classify(100, 5, 0.10), "trace")

    def test_vaf_exactly_at_threshold_is_present(self):
        self.assertEqual(genotype.classify(100, 10, 0.10), "present")

    def test_minimum_alt_reads_at_threshold_is_present(self):
        self.assertEqual(genotype.classify(10, 3, 0.10), "present")

    def test_call_threshold_by_clonality(self):
        self.assertEqual(genotype.call_threshold("clonal"), 0.10)
        self.assertEqual(genotype.call_threshold("subclonal"), 0.05)

    def test_subclonal_marker_R242L_real_case_is_present_only_under_subclonal_threshold(self):
        # SRR11171670 R242L: depth 171, alt 16, VAF 0.094.
        self.assertEqual(genotype.classify(171, 16, genotype.call_threshold("subclonal")), "present")
        self.assertEqual(genotype.classify(171, 16, genotype.call_threshold("clonal")), "trace")

    def test_new_result_uses_subclonal_threshold_for_subclonal_site(self):
        site = genotype.normalize_site(
            {"chrom": "11", "pos": 69480037, "ref": "G", "alt": "T", "clonality": "subclonal"}
        )
        self.assertEqual(genotype._new_result(site)["min_vaf"], 0.05)


class VafAndStateTests(PilotThresholdsMixin, unittest.TestCase):
    def _site(self):
        return genotype.normalize_site({"chrom": "chr11", "pos": 110, "ref": "G", "alt": "T"})

    def test_zero_depth_gives_null_vaf_never_zero(self):
        res = genotype._new_result(self._site())
        genotype._alignment_site_result(res, {"A": 0, "C": 0, "G": 0, "T": 0})
        self.assertEqual(res["depth"], 0)
        self.assertIsNone(res["vaf"])
        self.assertIsNot(res["vaf"], 0.0)
        self.assertEqual(res["state"], "not_covered")

    def test_low_depth_reports_real_depth_and_is_not_covered(self):
        res = genotype._new_result(self._site())
        genotype._alignment_site_result(res, {"A": 0, "C": 3, "G": 0, "T": 0})
        self.assertEqual(res["depth"], 3)
        self.assertEqual(res["state"], "not_covered")

    def test_zero_alt_at_depth_is_absent_with_zero_vaf(self):
        res = genotype._new_result(self._site())
        genotype._alignment_site_result(res, {"A": 0, "C": 0, "G": 164, "T": 0})
        self.assertEqual(res["state"], "absent")
        self.assertEqual(res["vaf"], 0.0)
        self.assertEqual(res["depth"], 164)

    def test_trace_state_from_alignment_counts(self):
        res = genotype._new_result(self._site())
        genotype._alignment_site_result(res, {"A": 0, "C": 0, "G": 98, "T": 2})
        self.assertEqual(res["state"], "trace")


class NormalizeSiteTests(unittest.TestCase):
    def test_tuple_is_accepted_and_uppercased(self):
        site = genotype.normalize_site(("chr11", 110, "g", "t"))
        self.assertEqual((site["ref"], site["alt"], site["clonality"]), ("G", "T", "clonal"))

    def test_zero_position_is_rejected(self):
        with self.assertRaises(ValueError):
            genotype.normalize_site(("chr11", 0, "G", "T"))

    def test_bad_allele_is_rejected(self):
        with self.assertRaises(ValueError):
            genotype.normalize_site(("chr11", 110, "G", "X"))

    def test_unknown_clonality_is_rejected(self):
        with self.assertRaises(ValueError):
            genotype.normalize_site({"chrom": "chr11", "pos": 1, "ref": "G", "alt": "T", "clonality": "maybe"})


class FormatDetectionTests(unittest.TestCase):
    def setUp(self):
        self._tmp = Path(tempfile.mkdtemp(prefix="mc38id_format_test_"))
        self.addCleanup(shutil.rmtree, self._tmp, True)

    def test_cram_is_detected_by_magic_bytes_not_extension(self):
        p = self._tmp / "looks_like_a_vcf.vcf"
        p.write_bytes(b"CRAM" + b"\x00" * 16)
        self.assertEqual(genotype.detect_format(p), "cram")

    def test_sam_text_is_refused_with_conversion_hint(self):
        p = self._tmp / "reads.sam"
        p.write_text("@HD\tVN:1.6\n", encoding="utf-8")
        with self.assertRaises(genotype.GenotypeError) as ctx:
            genotype.detect_format(p)
        self.assertEqual(ctx.exception.code, "unrecognized_format")
        self.assertIn("samtools view -b", ctx.exception.message)

    def test_missing_file_is_file_not_found_from_genotype_sites(self):
        out = genotype.genotype_sites(self._tmp / "nope.bam", SITES[:1])
        self.assertEqual(out["input_error"]["code"], "file_not_found")
        self.assertEqual(out["sites"], [])


class AlignmentGenotypeTests(AlignmentFixtureMixin, unittest.TestCase):
    """BAM fixture: exact 0-based to 1-based conversion, state boundaries, contig handling."""

    def setUp(self):
        super().setUp()  # pins thresholds and hides the real reference before genotyping
        self.gen = genotype.genotype_sites(self.bam, SITES)
        self.by_id = {s["site_id"]: s for s in self.gen["sites"]}

    def test_no_input_error_on_valid_bam(self):
        self.assertIsNone(self.gen["input_error"])
        self.assertEqual(self.gen["input"]["format"], "bam")

    def test_one_based_site_counts_the_exact_base(self):
        # count_coverage is 0-based half-open. The site at 1-based 110 must see offset 109.
        site = self.by_id["x_110"]
        self.assertEqual(site["base_counts"], {"A": 0, "C": 0, "G": 6, "T": 4})
        self.assertEqual(site["depth"], 10)
        self.assertEqual(site["ref_count"], 6)
        self.assertEqual(site["alt_count"], 4)
        self.assertEqual(site["state"], "present")
        self.assertAlmostEqual(site["vaf"], 0.4)

    def test_neighbouring_positions_are_not_shifted_by_one(self):
        # 1-based 111 and 109 are all A in the reads. A 0-based off-by-one would read the
        # G/T column at 110 instead and report alt reads here.
        self.assertEqual(self.by_id["x_111"]["base_counts"], {"A": 10, "C": 0, "G": 0, "T": 0})
        self.assertEqual(self.by_id["x_111"]["state"], "absent")
        self.assertEqual(self.by_id["x_109"]["base_counts"], {"A": 10, "C": 0, "G": 0, "T": 0})
        self.assertEqual(self.by_id["x_109"]["alt_count"], 0)

    def test_zero_alt_at_real_depth_is_absent(self):
        self.assertEqual(self.by_id["x_111"]["depth"], 10)
        self.assertEqual(self.by_id["x_111"]["state"], "absent")
        self.assertEqual(self.by_id["x_111"]["vaf"], 0.0)

    def test_depth_below_minimum_is_not_covered_and_keeps_real_depth(self):
        site = self.by_id["low_1010"]
        self.assertEqual(site["depth"], 3)
        self.assertEqual(site["state"], "not_covered")
        self.assertEqual(site["alt_count"], 0)

    def test_site_with_no_reads_has_depth_zero_and_null_vaf(self):
        site = self.by_id["none_5000"]
        self.assertEqual(site["depth"], 0)
        self.assertEqual(site["state"], "not_covered")
        self.assertIsNone(site["vaf"])

    def test_missing_contig_is_contig_absent_not_zero_coverage(self):
        site = self.by_id["other_contig"]
        self.assertEqual(site["state"], "contig_absent")
        self.assertIsNone(site["depth"])
        self.assertIsNone(site["vaf"])

    def test_bare_chromosome_name_is_matched_to_chr_prefixed_contig(self):
        out = genotype.genotype_sites(self.bam, [{"chrom": "11", "pos": 110, "ref": "G", "alt": "T"}])
        self.assertEqual(out["sites"][0]["contig"], "chr11")
        self.assertEqual(out["sites"][0]["state"], "present")

    def test_no_matching_contig_refuses_every_site(self):
        out = genotype.genotype_sites(self.other_bam, SITES[:2])
        self.assertEqual(out["input_error"]["code"], "contig_mismatch")
        self.assertEqual([s["state"] for s in out["sites"]], ["contig_absent", "contig_absent"])
        self.assertTrue(all(s["vaf"] is None for s in out["sites"]))

    def test_indel_allele_is_error_not_a_guess(self):
        out = genotype.genotype_sites(
            self.bam, [{"chrom": "chr11", "pos": 110, "ref": "GA", "alt": "T"}]
        )
        self.assertEqual(out["sites"][0]["state"], "error")
        self.assertIsNone(out["sites"][0]["vaf"])


class CramReferenceTests(PilotThresholdsMixin, unittest.TestCase):
    """CRAM needs its reference. A missing reference is a clear input error, never a traceback."""

    @classmethod
    def setUpClass(cls):
        cls._tmp = Path(tempfile.mkdtemp(prefix="mc38id_cram_test_"))
        cls.ref_seq = "ACGT" * 50  # 200 bases; 1-based pos 2 is C, pos 5 is A
        cls.fasta = cls._tmp / "tiny_ref.fa"
        cls.fasta.write_text(f">chr11\n{cls.ref_seq}\n", encoding="utf-8")
        pysam.faidx(str(cls.fasta))
        cls.cram = cls._tmp / "reads.cram"
        reads = [(1, cls.ref_seq[0:20]) for _ in range(10)]
        _write_alignments(cls.cram, "cram", "chr11", 200, reads, fasta=cls.fasta)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls._tmp, ignore_errors=True)

    def setUp(self):
        super().setUp()
        absent_ref = mock.patch.object(config, "REF_FASTA", self._tmp / "no_such_reference.fa")
        absent_ref.start()
        self.addCleanup(absent_ref.stop)

    def test_cram_without_reference_is_clear_error_not_traceback(self):
        out = genotype.genotype_sites(self.cram, SITES[:1], ref_fasta=None)
        self.assertEqual(out["input_error"]["code"], "reference_missing")
        self.assertIn("--ref", out["input_error"]["message"])
        self.assertEqual(out["sites"], [])

    def test_cram_with_reference_genotypes_and_checks_reference_base(self):
        sites = [
            {"chrom": "chr11", "pos": 2, "ref": "C", "alt": "T"},   # reference base is C: matches
            {"chrom": "chr11", "pos": 5, "ref": "C", "alt": "T"},   # reference base is A: mismatch
        ]
        out = genotype.genotype_sites(self.cram, sites, ref_fasta=self.fasta)
        self.assertIsNone(out["input_error"])
        self.assertEqual(out["sites"][0]["state"], "absent")
        self.assertEqual(out["sites"][0]["depth"], 10)
        self.assertEqual(out["sites"][1]["state"], "error")
        self.assertIn("reference base", out["sites"][1]["note"])


class VariantsOnlyVcfTests(PilotThresholdsMixin, unittest.TestCase):
    """A variants-only VCF cannot say 'reference'. A missing record is unknown_from_vcf, never absent."""

    VCF_TEXT = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr11,length=200000>\n"
        '##INFO=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Total depth">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr11\t110\t.\tG\tT\t50\tPASS\tAD=6,4\n"
        "chr11\t200\t.\tG\tT\t50\tPASS\tAD=60,0\n"
        "chr11\t120\t.\tG\tC\t50\tPASS\tAD=10,10\n"
        "chr11\t400\t.\tG\tT\t50\tPASS\tDP=30\n"
    )

    @classmethod
    def setUpClass(cls):
        cls._tmp = Path(tempfile.mkdtemp(prefix="mc38id_vcf_test_"))
        cls.vcf = cls._tmp / "variants_only.vcf"
        cls.vcf.write_text(cls.VCF_TEXT, encoding="utf-8")
        cls.other_vcf = cls._tmp / "other_contig.vcf"
        cls.other_vcf.write_text(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=200000>\n"
            '##INFO=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr1\t110\t.\tG\tT\t50\tPASS\tAD=6,4\n",
            encoding="utf-8",
        )
        cls.gen = genotype.genotype_sites(cls.vcf, SITES[:1] + [
            {"chrom": "chr11", "pos": 200, "ref": "G", "alt": "T"},
            {"chrom": "chr11", "pos": 300, "ref": "A", "alt": "G"},
            {"chrom": "chr11", "pos": 120, "ref": "G", "alt": "T"},
            {"chrom": "chr11", "pos": 400, "ref": "G", "alt": "T"},
        ])
        cls.by_pos = {s["pos"]: s for s in cls.gen["sites"]}

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls._tmp, ignore_errors=True)

    def test_variants_only_kind_is_reported(self):
        self.assertIsNone(self.gen["input_error"])
        self.assertEqual(self.gen["vcf"]["kind"], "variants_only")

    def test_record_with_allele_depths_is_classified(self):
        self.assertEqual(self.by_pos[110]["state"], "present")
        self.assertEqual(self.by_pos[110]["source"], "vcf_info")

    def test_record_with_zero_alt_is_absent_because_it_was_examined(self):
        self.assertEqual(self.by_pos[200]["state"], "absent")
        self.assertEqual(self.by_pos[200]["depth"], 60)

    def test_site_with_no_record_is_unknown_never_absent(self):
        site = self.by_pos[300]
        self.assertEqual(site["state"], "unknown_from_vcf")
        self.assertIsNone(site["depth"])
        self.assertIsNone(site["vaf"])
        self.assertIn("not absent", site["note"])

    def test_record_with_other_alt_is_unknown_not_absent(self):
        self.assertEqual(self.by_pos[120]["state"], "unknown_from_vcf")
        self.assertIn("ALT C", self.by_pos[120]["note"])

    def test_record_without_allele_depths_is_unknown(self):
        self.assertEqual(self.by_pos[400]["state"], "unknown_from_vcf")

    def test_vcf_contig_mismatch_is_refused_as_input_error(self):
        out = genotype.genotype_sites(self.other_vcf, [{"chrom": "chr11", "pos": 110, "ref": "G", "alt": "T"}])
        self.assertEqual(out["input_error"]["code"], "contig_mismatch")
        self.assertEqual(out["sites"][0]["state"], "contig_absent")



# ---------------------------------------------------------------------------
# Critical fix round: molecule counting, truncated containers, FILTER, multiallelic
# sites, absence wording thresholds, and config refusal.
# ---------------------------------------------------------------------------

def _write_pair_alignments(path, cases):
    """Write an indexed BAM of 20-base read pairs. cases: (name, start1, base1, q1, base2, q2).

    Mate 1 (flag 99) and mate 2 (flag 147) are proper pairs starting at the same 1-based start. The
    site is offset 9, so 1-based position start + 9. Every base is A except offset 9.
    """
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr11", "LN": 200000}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for name, start, b1, q1, b2, q2 in sorted(cases, key=lambda c: c[1]):
            for flag, base, qual in ((99, b1, q1), (147, b2, q2)):
                seg = pysam.AlignedSegment(out.header)
                seg.query_name = name
                seg.flag = flag
                seg.reference_id = 0
                seg.reference_start = start - 1
                seg.mapping_quality = 60
                seg.cigar = ((0, 20),)
                seg.query_sequence = "A" * 9 + base + "A" * 10
                seg.query_qualities = pysam.qualitystring_to_array(chr(33 + qual) * 20)
                seg.next_reference_id = 0
                seg.next_reference_start = start - 1
                seg.template_length = 0
                out.write(seg)
    pysam.index(str(path))


class _NoReferenceMixin(PilotThresholdsMixin):
    """Hides the real GRCm39 reference, so BAM contig lengths are not compared with the build."""

    def setUp(self):
        super().setUp()
        hidden = mock.patch.object(config, "REF_FASTA", Path(tempfile.gettempdir()) / "mc38id_no_such_reference.fa")
        hidden.start()
        self.addCleanup(hidden.stop)


class OverlappingMateTests(_NoReferenceMixin, unittest.TestCase):
    """A fragment is one molecule. Overlapping mates must not double the depth.

    These fixtures were measured against samtools at -Q 13, so setUpClass genotypes them with
    MIN_BASEQ pinned to 13 (setUp's PilotThresholdsMixin patch runs too late for class fixtures).
    The shipped default is 20 (see config.MIN_BASEQ); the merging rule under test is identical at
    either threshold, only the quality cut-offs in the cases below shift.

    The rules are matched to samtools mpileup -B -q 20 -Q 13 on synthetic pairs (samtools 1.23.1):
    agreeing mates count once when the summed quality reaches MIN_BASEQ; disagreeing mates keep the
    higher base only at quality >= 17; below that, or on an exact tie, both are discarded.
    """

    @classmethod
    def setUpClass(cls):
        cls._tmp = Path(tempfile.mkdtemp(prefix="mc38id_overlap_test_"))
        cls.bam = cls._tmp / "pairs.bam"
        # name, start (1-based), mate1 base, mate1 qual, mate2 base, mate2 qual
        cases = [
            ("agree_low", 1001, "G", 2, "G", 3),       # sum 5 < 13: discarded
            ("agree_sum13", 2001, "G", 8, "G", 5),     # sum 13: one molecule
            ("disagree_16", 3001, "T", 16, "G", 14),   # higher quality 16 < 17: discarded
            ("disagree_17", 4001, "T", 17, "G", 16),   # higher quality 17 kept: alt T
            ("tie_30", 5001, "T", 30, "G", 30),        # exact tie: discarded
        ] + [(f"four_{i}", 6001, "G", 30, "G", 30) for i in range(4)]  # four fragments, eight reads
        _write_pair_alignments(cls.bam, cases)
        # site definitions: ref A everywhere; alt chosen per site, position = start + 9
        cls.sites = [
            {"site_id": "agree_low", "chrom": "chr11", "pos": 1010, "ref": "A", "alt": "G", "clonality": "clonal"},
            {"site_id": "agree_sum13", "chrom": "chr11", "pos": 2010, "ref": "A", "alt": "G", "clonality": "clonal"},
            {"site_id": "disagree_16", "chrom": "chr11", "pos": 3010, "ref": "A", "alt": "T", "clonality": "clonal"},
            {"site_id": "disagree_17", "chrom": "chr11", "pos": 4010, "ref": "A", "alt": "T", "clonality": "clonal"},
            {"site_id": "tie_30", "chrom": "chr11", "pos": 5010, "ref": "A", "alt": "T", "clonality": "clonal"},
            {"site_id": "four_pairs", "chrom": "chr11", "pos": 6010, "ref": "A", "alt": "G", "clonality": "clonal"},
        ]
        with mock.patch.object(config, "REF_FASTA", cls._tmp / "no_such_reference.fa"), \
                mock.patch.object(config, "MIN_BASEQ", PILOT_THRESHOLDS["MIN_BASEQ"]):
            cls.gen = genotype.genotype_sites(cls.bam, cls.sites)
        cls.by_id = {s["site_id"]: s for s in cls.gen["sites"]}

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls._tmp, ignore_errors=True)

    def test_agreeing_pair_below_summed_quality_is_discarded(self):
        s = self.by_id["agree_low"]
        self.assertEqual((s["depth"], s["alt_count"]), (0, 0))

    def test_agreeing_pair_at_summed_quality_is_one_molecule(self):
        s = self.by_id["agree_sum13"]
        self.assertEqual((s["depth"], s["alt_count"]), (1, 1))

    def test_disagreeing_pair_below_17_is_discarded_and_noted(self):
        s = self.by_id["disagree_16"]
        self.assertEqual((s["depth"], s["alt_count"]), (0, 0))
        self.assertIn("discarded", s["note"])

    def test_disagreeing_pair_at_17_keeps_the_higher_quality_base(self):
        s = self.by_id["disagree_17"]
        self.assertEqual((s["depth"], s["alt_count"]), (1, 1))

    def test_exact_tie_pair_is_discarded_not_settled_by_order(self):
        s = self.by_id["tie_30"]
        self.assertEqual((s["depth"], s["alt_count"]), (0, 0))

    def test_four_fragments_give_depth_four_not_eight(self):
        s = self.by_id["four_pairs"]
        self.assertEqual((s["depth"], s["alt_count"]), (4, 4))


class TruncatedContainerTests(_NoReferenceMixin, unittest.TestCase):
    """A file missing its end-of-file block is a damaged copy, never a verdict."""

    def test_bam_missing_eof_block_is_input_error_truncated(self):
        tmp = Path(tempfile.mkdtemp(prefix="mc38id_trunc_test_"))
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        src = tmp / "full.bam"
        _write_alignments(src, "bam", "chr11", 200000, ALIGNMENT_READS)
        data = src.read_bytes()
        cut = tmp / "cut.bam"
        cut.write_bytes(data[:-28])  # the BGZF end-of-file block is 28 bytes
        shutil.copy(str(src) + ".bai", str(cut) + ".bai")
        out = genotype.genotype_sites(cut, SITES[:1])
        self.assertIsNotNone(out["input_error"])
        self.assertEqual(out["input_error"]["code"], "truncated")

    def test_intact_bam_is_not_flagged_truncated(self):
        tmp = Path(tempfile.mkdtemp(prefix="mc38id_intact_test_"))
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        src = tmp / "intact.bam"
        _write_alignments(src, "bam", "chr11", 200000, ALIGNMENT_READS)
        out = genotype.genotype_sites(src, SITES[:1])
        self.assertIsNone(out["input_error"])


class MultiallelicSiteTests(_NoReferenceMixin, unittest.TestCase):
    """A multiallelic panel site must be reported as unusable, never raise a traceback."""

    def test_multiallelic_site_is_counted_unusable_and_other_sites_still_genotype(self):
        tmp = Path(tempfile.mkdtemp(prefix="mc38id_multi_test_"))
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        bam = tmp / "reads.bam"
        _write_alignments(bam, "bam", "chr11", 200000, ALIGNMENT_READS)
        sites = [
            {"site_id": "multi", "chrom": "chr11", "pos": 110, "ref": "G", "alt": "T,C", "clonality": "clonal"},
            SITES[0],
        ]
        out = genotype.genotype_sites(bam, sites)
        self.assertIsNone(out["input_error"])
        multi = out["sites"][0]
        self.assertTrue(multi["unusable"])
        self.assertEqual(multi["state"], "error")
        self.assertEqual(out["sites"][1]["state"], "present")


class FilterColumnTests(_NoReferenceMixin, unittest.TestCase):
    """A non-PASS record is not confident evidence of presence."""

    @classmethod
    def setUpClass(cls):
        cls._tmp = Path(tempfile.mkdtemp(prefix="mc38id_filter_test_"))
        cls.vcf = cls._tmp / "filtered.vcf"
        cls.vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr11,length=200000>\n"
            '##INFO=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr11\t110\t.\tG\tT\t50\tstrand_bias\tAD=6,4\n"
            "chr11\t120\t.\tG\tT\t50\tPASS\tAD=6,4\n",
            encoding="utf-8",
        )
        sites = [
            {"chrom": "chr11", "pos": 110, "ref": "G", "alt": "T"},
            {"chrom": "chr11", "pos": 120, "ref": "G", "alt": "T"},
        ]
        cls.gen = genotype.genotype_sites(cls.vcf, sites)
        cls.by_pos = {s["pos"]: s for s in cls.gen["sites"]}

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls._tmp, ignore_errors=True)

    def test_non_pass_record_is_not_present(self):
        s = self.by_pos[110]
        self.assertNotEqual(s["state"], "present")
        self.assertIn("FILTER", s["note"])

    def test_pass_record_with_same_counts_is_present(self):
        self.assertEqual(self.by_pos[120]["state"], "present")


class AbsenceWordingThresholdTests(unittest.TestCase):
    """Zero alt reads is strong evidence of absence only when it would be unlikely to miss a variant."""

    def test_eight_reads_at_vaf_ten_percent_is_weak(self):
        # 0.90 ** 8 = 0.430: a 10% variant is missed 43% of the time at 8x.
        self.assertEqual(genotype.absence_strength(8, 0.10), "weak")
        self.assertAlmostEqual(genotype.miss_probability(8, 0.10), 0.9 ** 8)

    def test_absence_threshold_at_vaf_ten_percent_is_29(self):
        # 0.90 ** 28 = 0.0523 (above 0.05); 0.90 ** 29 = 0.0471 (at or below 0.05).
        self.assertEqual(genotype.absence_min_depth(0.10), 29)
        self.assertEqual(genotype.absence_strength(28, 0.10), "weak")
        self.assertEqual(genotype.absence_strength(29, 0.10), "strong")

    def test_absence_threshold_at_subclonal_vaf_is_59(self):
        self.assertEqual(genotype.absence_min_depth(0.05), 59)
        self.assertEqual(genotype.absence_strength(58, 0.05), "weak")
        self.assertEqual(genotype.absence_strength(59, 0.05), "strong")

    def test_zero_depth_has_no_absence_strength(self):
        self.assertEqual(genotype.absence_strength(0, 0.10), "none")


class ZeroMinDepthGuardTests(unittest.TestCase):
    """MIN_DEPTH=0 must not turn zero reads into absence."""

    def test_zero_depth_is_never_absent_even_if_min_depth_is_zero(self):
        with mock.patch.object(config, "MIN_DEPTH", 0):
            self.assertEqual(genotype.classify(0, 0, 0.10), "not_covered")

    def test_one_read_at_zero_alt_is_absent_only_with_a_real_depth_floor(self):
        with mock.patch.object(config, "MIN_DEPTH", 8):
            self.assertEqual(genotype.classify(1, 0, 0.10), "not_covered")


class ConfigRefusalTests(unittest.TestCase):
    """A rejected MC38ID_* setting stops genotyping with a clear input error, not a traceback."""

    def test_validate_raises_config_error_with_the_problem_text(self):
        bad = ["MC38ID_MIN_DEPTH must be at least 1, got 0"]
        with mock.patch.object(config, "CONFIG_PROBLEMS", bad):
            with self.assertRaises(config.ConfigError) as ctx:
                config.validate()
        self.assertIn("MC38ID_MIN_DEPTH must be at least 1", str(ctx.exception))

    def test_genotype_sites_refuses_with_config_invalid(self):
        bad = ["MC38ID_MIN_DEPTH must be at least 1, got 0"]
        with mock.patch.object(config, "CONFIG_PROBLEMS", bad):
            out = genotype.genotype_sites(Path("/no/such/file.bam"), SITES[:1])
        self.assertEqual(out["input_error"]["code"], "config_invalid")


if __name__ == "__main__":
    unittest.main()
