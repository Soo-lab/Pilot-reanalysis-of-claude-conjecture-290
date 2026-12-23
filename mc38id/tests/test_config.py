"""Tests for mc38id/mc38id/config.py. Run from mc38id/: python -m unittest discover"""

import importlib
import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from mc38id import config


class NormalizeContigTests(unittest.TestCase):
    def test_as_is_match(self):
        self.assertEqual(config.normalize_contig("11", ["1", "11", "X"]), "11")

    def test_chr_added(self):
        self.assertEqual(config.normalize_contig("chr11", ["11", "X"]), "11")

    def test_chr_stripped(self):
        self.assertEqual(config.normalize_contig("1", ["chr1", "chrX"]), "chr1")

    def test_no_match_returns_none(self):
        self.assertIsNone(config.normalize_contig("chr99", ["1", "11", "X"]))
        self.assertIsNone(config.normalize_contig(None, ["1"]))


class CheckInputsTests(unittest.TestCase):
    def tearDown(self):
        # Reload with the real environment so later tests see default config.
        importlib.reload(config)

    def test_missing_vcf_does_not_raise(self):
        missing = os.path.join(tempfile.gettempdir(), "mc38id_no_such_file_xyz.vcf.gz")
        with mock.patch.dict(os.environ, {"MC38ID_VCF": missing}):
            importlib.reload(config)
            report = config.check_inputs()
        self.assertEqual(set(report), {"variants_vcf", "samples_tsv", "ref_fasta"})
        vcf = report["variants_vcf"]
        self.assertFalse(vcf["exists"])
        self.assertIsNone(vcf["size"])
        self.assertIsNone(vcf["mtime"])
        self.assertEqual(vcf["path"], str(Path(missing).resolve()))

    def test_existing_file_reports_size_and_mtime(self):
        with tempfile.TemporaryDirectory() as tmp:
            vcf = Path(tmp) / "fake.vcf.gz"
            vcf.write_bytes(b"0123456789")
            with mock.patch.dict(os.environ, {"MC38ID_VCF": str(vcf)}):
                importlib.reload(config)
                entry = config.check_inputs()["variants_vcf"]
        self.assertTrue(entry["exists"])
        self.assertEqual(entry["size"], 10)
        self.assertIsInstance(entry["mtime"], float)


class ThresholdDefaultsTests(unittest.TestCase):
    def test_defaults(self):
        self.assertEqual(config.MIN_BASEQ, 20)
        self.assertEqual(config.MIN_MAPQ, 20)
        self.assertEqual(config.MIN_DEPTH, 8)
        self.assertEqual(config.MIN_ALT_READS, 3)
        self.assertEqual(config.MIN_VAF, 0.10)
        self.assertEqual(config.SUBCLONAL_MIN_VAF, 0.05)


if __name__ == "__main__":
    unittest.main()
