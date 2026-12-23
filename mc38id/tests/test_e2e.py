"""End-to-end checks: CLI, API handlers, HTTP layer (no socket), degraded environments.

Fast by default. Full-panel CRAM runs need MC38ID_SLOW_TESTS=1 (a few minutes, needs data/).
No port is bound: server.Handler is driven through an in-memory socket.
Writes only under a temporary directory.
"""

import contextlib
import gzip
import io
import json
import os
import random
import re
import struct
import subprocess
import sys
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest import mock

import pysam

from mc38id import api, cli, config, genotype, panels, server

APP = Path(__file__).resolve().parents[1]
REPO = APP.parent
VCF = REPO / "results" / "variants" / "somatic.vcf.gz"
EVIDENCE_KEYS = {"available", "path", "error", "mtime", "mtime_iso", "size", "data"}
SLOW = os.environ.get("MC38ID_SLOW_TESTS") == "1"
G260V = 69480413  # 1-based
EXPECTED_GROUP = {"anchor": "A", "mc38_2020": "C", "sib_2020": "C"}


def run_py(args, **env):
    clean = {k: v for k, v in os.environ.items() if not k.startswith("MC38ID_")}
    clean.update(env)
    return subprocess.run([sys.executable, *args], cwd=APP, env=clean, capture_output=True, text=True, timeout=600)


def run_cli(*args, **env):
    return run_py(["-m", "mc38id.cli", *map(str, args)], **env)


def write_bam(path, n_reads, n_alt):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "11", "LN": 121973369}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i in range(n_reads):
            read = pysam.AlignedSegment(out.header)
            read.query_name = f"r{i}"
            read.query_sequence = ("T" if i < n_alt else "G") * 50
            read.flag = 0
            read.reference_id = 0
            read.reference_start = G260V - 20
            read.mapping_quality = 60
            read.cigartuples = [(0, 50)]
            read.query_qualities = pysam.qualitystring_to_array("I" * 50)
            out.write(read)
    pysam.index(str(path))
    return path


def http(method, url, body=None):
    """Send one request through server.Handler without a socket. Returns (status, headers, bytes)."""
    head = f"{method} {url} HTTP/1.1\r\nHost: x\r\n"
    if body is not None:
        head += f"Content-Type: application/json\r\nContent-Length: {len(body)}\r\n"
    raw = (head + "\r\n").encode() + (body or b"")
    sent = io.BytesIO()

    class Sock:
        def makefile(self, *_a, **_k):
            return io.BytesIO(raw)

        def sendall(self, data):
            sent.write(data)

    with contextlib.redirect_stderr(io.StringIO()):
        server.Handler(Sock(), ("127.0.0.1", 0), None)
    headers, _, payload = sent.getvalue().partition(b"\r\n\r\n")
    return int(headers.split()[1]), headers.decode(), payload


class Base(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        self.cache = self.tmp / "cache"
        patcher = mock.patch.object(config, "CACHE_DIR", self.cache)
        patcher.start()
        self.addCleanup(patcher.stop)

    def cli(self, *args, **env):
        env.setdefault("MC38ID_CACHE_DIR", str(self.cache))
        return run_cli(*args, **env)

    def cli_in_process(self, *args):
        out = io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(io.StringIO()):
            code = cli.main([str(a) for a in args])
        return code, out.getvalue()


@unittest.skipUnless(VCF.is_file(), "results/variants/somatic.vcf.gz not present (it is git-ignored)")
class ThreeRoutes(Base):
    """CLI --json, api.check_handler and POST /api/check give one answer."""

    def routes(self, path, sample=None):
        extra = ["--sample", sample] if sample else []
        code, out = self.cli_in_process("report", path, "--json", *extra)
        body = {"path": str(path), **({"sample": sample} if sample else {})}
        status, direct = api.check_handler(None, {}, body)
        http_status, _, raw = http("POST", "/api/check", json.dumps(body).encode())
        reports = [json.loads(out), json.loads(json.dumps(direct, default=str)), json.loads(raw)]
        for r in reports:
            r.pop("elapsed_s")
            r.pop("panel_source")  # from_cache differs between the first and later runs
        self.assertEqual(reports[0], reports[1])
        self.assertEqual(reports[1], reports[2])
        self.assertEqual(status, http_status)
        code_text, text = self.cli_in_process("report", path, *extra)
        self.assertEqual(code, code_text)
        return code, status, reports[0], text

    def test_every_pilot_sample_gets_its_own_group_or_a_refusal(self):
        with pysam.VariantFile(str(VCF)) as vf:
            samples = list(vf.header.samples)
        for name in samples:
            if name.startswith("out_"):
                continue
            with self.subTest(sample=name):
                code, out = self.cli_in_process("report", VCF, "--sample", name, "--json")
                self.assertEqual(code, 0)
                verdict = json.loads(out)["verdict"]
                if name in ("mc38_2023b", "mc38_2023c"):
                    self.assertFalse(verdict["called"])
                else:
                    group = next((g for k, g in EXPECTED_GROUP.items() if name.startswith(k)), "B")
                    self.assertEqual((verdict["group"], verdict["confidence"]), (group, "moderate"))

    def test_call_matches_across_routes_and_text(self):
        code, status, report, text = self.routes(VCF, "anchor4a")
        self.assertEqual((code, status), (0, 200))
        self.assertIn(f"called pilot group {report['verdict']['group']}", text)
        for m in report["markers"]:
            self.assertIn(f"{m['vaf']:.3f}", text)
        for p in report["panels"]:
            self.assertRegex(text, rf"\n{p['group']}\s+{p['n_sites']}\s+{p['n_covered']}\s+{p['n_carried']}\s")

    def test_pure_refusal_exits_0(self):
        code, status, report, _ = self.routes(write_bam(self.tmp / "empty.bam", 0, 0))
        self.assertEqual((code, status, report["verdict"]["rule"]), (0, 200, "insufficient_coverage"))

    def test_nine_of_ten_alt_reads_at_one_site_is_not_a_call(self):
        code, _, report, _ = self.routes(write_bam(self.tmp / "k.bam", 10, 9))
        self.assertEqual((code, report["verdict"]["called"]), (0, False))
        marker = next(m for m in report["markers"] if m["pos"] == G260V)
        self.assertEqual((marker["depth"], marker["alt_count"], marker["state"]), (10, 9, "present"))

    def test_unusable_input_exits_1_and_422(self):
        bad = self.tmp / "x.bam"
        bad.write_text("not a bam\n")
        code, status, report, text = self.routes(bad)
        self.assertEqual((code, status, report["verdict"]["rule"]), (1, 422, "input_unusable"))
        self.assertIn("INPUT ERROR", text)


class Degraded(Base):
    def assert_clean(self, proc, code, needle):
        both = proc.stdout + proc.stderr
        self.assertNotIn("Traceback", both)
        self.assertEqual(proc.returncode, code, both)
        self.assertIn(needle, both)
        self.assertNotIn("called pilot group", both)

    def vcf(self):
        p = self.tmp / "u.vcf"
        p.write_text("##fileformat=VCFv4.2\n##contig=<ID=11>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        return p

    def test_missing_file_and_directory(self):
        for target in (self.tmp / "nope.bam", self.tmp):
            self.assert_clean(self.cli("report", target), 1, "no file at")
            self.assertEqual(api.check_handler(None, {}, {"path": str(target)})[0], 404)

    def test_missing_vcf(self):
        self.assert_clean(self.cli("report", self.vcf(), MC38ID_VCF="/nope.vcf.gz"), 1, "panels_unavailable")

    def test_cram_with_bad_reference(self):
        cram = self.tmp / "x.cram"
        cram.write_bytes(b"CRAM" + b"\0" * 64)
        if not VCF.is_file():
            self.skipTest("panels need the VCF")
        self.assert_clean(self.cli("report", cram, MC38ID_REF_FASTA="/nope.fa"), 1, "reference_missing")

    def test_nonsense_thresholds(self):
        for var, value in [("MIN_DEPTH", "0"), ("MIN_DEPTH", "abc"), ("MIN_VAF", "0"), ("MIN_VAF", "nan"),
                           ("SUBCLONAL_MIN_VAF", "2"), ("MIN_ALT_READS", "0"), ("MIN_BASEQ", "999"),
                           ("MIN_MAPQ", "1e3")]:
            with self.subTest(var=var, value=value):
                self.assert_clean(self.cli("report", self.vcf(), **{f"MC38ID_{var}": value}), 1,
                                  f"MC38ID_{var}")

    def test_very_long_path_is_clean_on_the_cli(self):
        self.assert_clean(self.cli("report", "a" * 5000), 1, "mc38id:")

    def test_unknown_home_directory_is_clean(self):
        """DEFECT: Path.expanduser raises RuntimeError, which cli.main does not catch."""
        self.assert_clean(self.cli("report", "~no_such_user_mc38/x.bam"), 1, "mc38id:")

    def test_out_of_range_port_is_clean(self):
        """DEFECT: socket.bind raises OverflowError, which serve() does not catch."""
        proc = run_py(["-m", "mc38id.server", "--port", "99999"])
        self.assertNotIn("Traceback", proc.stderr)


class Evidence(Base):
    def test_eleven_envelopes_on_real_files(self):
        self.assertEqual(len(api.EVIDENCE_LOADERS), 11)
        for name in api.EVIDENCE_LOADERS:
            with self.subTest(name=name):
                status, env = api.evidence_handler(name, {})
                self.assertEqual((status, set(env)), (200, EVIDENCE_KEYS))
                if Path(env["path"]).is_file():
                    self.assertTrue(env["available"], env["error"])
                else:
                    self.assertEqual((env["available"], env["data"]), (False, None))
                self.assertEqual(http("GET", f"/api/evidence/{name}")[0], 200)

    def test_unknown_name_is_404(self):
        for url in ("/api/evidence/nope", "/api/evidence/..%2F..%2FREADME.md"):
            self.assertEqual(http("GET", url)[0], 404)

    def test_absent_and_unreadable_tsv(self):
        results = self.tmp / "results"
        results.mkdir()
        (results / "spectrum.tsv").write_bytes(b"\xff\xfe\x00")
        locked = results / "hotspots.tsv"
        locked.write_text("x\n")
        locked.chmod(0)
        (results / "signature_fit.tsv").mkdir()
        with mock.patch.object(config, "RESULTS_DIR", results):
            for name in ("spectrum", "hotspots", "signature_fit", "similarity_real"):
                with self.subTest(name=name):
                    status, env = api.evidence_handler(name, {})
                    self.assertEqual((status, env["available"], env["data"]), (200, False, None))
                    self.assertTrue(env["error"])


class HttpLayer(Base):
    def test_static_page_and_assets(self):
        for url in ("/", "/app.js", "/charts.js", "/tokens.js", "/style.css"):
            with self.subTest(url=url):
                status, _, body = http("GET", url)
                self.assertEqual(status, 200)
                self.assertTrue(body)

    def test_bad_requests(self):
        self.assertEqual(http("GET", "/%2e%2e/config.py")[0], 404)
        self.assertEqual(http("GET", "/api/check")[0], 405)
        self.assertEqual(http("POST", "/api/check", b"{bad")[0], 400)
        self.assertEqual(http("POST", "/api/check", b"{}")[0], 400)


@unittest.skipUnless(VCF.is_file(), "results/variants/somatic.vcf.gz not present (it is git-ignored)")
class RegeneratedVcf(Base):
    SYNTHETIC = ("out_SYN1", "out_SYN2", "out_SYN3")

    def real_sample_names(self):
        with pysam.VariantFile(str(VCF)) as vf:
            return list(vf.header.samples)

    def append_columns(self, names, gt=None, tag="random"):
        """Copy the real VCF and append one synthetic genotype column per name (deterministic).

        gt(chrom, pos) -> GT string applies to every appended column. Default: random 0/0 or 0/1.
        """
        rng = random.Random(290)
        lines = []
        with gzip.open(VCF, "rt") as fh:
            for line in fh.read().splitlines():
                if line.startswith("#CHROM"):
                    line += "".join("\t" + name for name in names)
                elif not line.startswith("#"):
                    fields = line.split("\t")
                    fmt = fields[8].split(":")
                    for _ in names:
                        genotype = gt(fields[0], fields[1]) if gt else rng.choice(["0/0", "0/1"])
                        v = {"GT": genotype, "PL": "0,0,0", "DP": "30", "AD": "15,15"}
                        line += "\t" + ":".join(v.get(k, ".") for k in fmt)
                lines.append(line)
        path = self.tmp / f"extra_{tag}.vcf.gz"
        with pysam.BGZFile(str(path), "wb") as out:
            out.write(("\n".join(lines) + "\n").encode())
        return path

    def make_synthetic(self):
        self.assertFalse(set(self.real_sample_names()) & set(self.SYNTHETIC))
        return self.append_columns(self.SYNTHETIC)

    def panels(self, path):
        proc = run_py(["scripts/derive_panels.py", "--vcf", str(path)], MC38ID_CACHE_DIR=str(self.cache))
        self.assertNotIn("Traceback", proc.stderr)
        return proc

    @staticmethod
    def panel_table(out):
        """{group: (union, exclusive, out_removed)} for A, B, C from the derive_panels table rows."""
        rows = re.findall(r"^([ABC]) +(\d+) +(\d+) +(\d+) +\S", out, re.M)
        return {g: (int(u), int(x), int(o)) for g, u, x, o in rows}

    @classmethod
    def panel_sizes(cls, out):
        """{group: (union, exclusive)} for A, B, C."""
        return {g: v[:2] for g, v in cls.panel_table(out).items()}

    @staticmethod
    def members(out):
        """{group: [member names]} for A, B, C from the derive_panels table rows."""
        rows = re.findall(r"^([ABC]) +\d+ +\d+ +\d+ +(\S.*)$", out, re.M)
        return {g: [m.strip() for m in names.split(",")] for g, names in rows}

    @staticmethod
    def outgroup_carriers(out):
        m = re.search(r"Outgroup carriers: (\d+) sites", out)
        return int(m.group(1)) if m else None

    def test_outgroups_keep_unions_and_membership_and_are_skipped(self):
        real = self.panels(VCF).stdout
        synth = self.panels(self.make_synthetic()).stdout
        n_expected = len(self.real_sample_names()) + len(self.SYNTHETIC)
        self.assertRegex(synth, rf"Samples in VCF: {n_expected}\b")
        real_table = self.panel_table(real)
        self.assertEqual(sorted(real_table), ["A", "B", "C"], real)
        # 1. group unions are unaffected by added outgroups
        self.assertEqual({g: v[0] for g, v in self.panel_table(synth).items()},
                         {g: v[0] for g, v in real_table.items()})
        # 2. group membership is unaffected
        self.assertEqual(self.members(synth), self.members(real))
        # 3. each synthetic outgroup is listed as skipped outgroup
        for name in self.SYNTHETIC:
            self.assertRegex(synth, rf"(?m)^\s*{name}: .*outgroup", msg=synth)

    def test_all_reference_outgroups_subtract_nothing(self):
        real = self.panels(VCF).stdout
        path = self.append_columns(self.SYNTHETIC, gt=lambda chrom, pos: "0/0", tag="allref")
        synth = self.panels(path).stdout
        self.assertEqual(self.panel_sizes(synth), self.panel_sizes(real))
        self.assertEqual(self.panel_table(synth), self.panel_table(real))
        self.assertEqual(self.outgroup_carriers(synth), self.outgroup_carriers(real))

    def test_outgroup_carrier_removes_exactly_its_sites(self):
        real = self.panels(VCF).stdout
        base = self.panel_table(real)
        exclusive_a = sorted(panels.derive_panels(vcf_path=VCF, use_cache=False).groups["A"].sites)
        carried = {(chrom, int(pos)) for chrom, pos, _ref, _alt in exclusive_a[:3]}
        self.assertEqual(len(carried), 3)
        path = self.append_columns(
            ["out_SYN1"], gt=lambda chrom, pos: "0/1" if (chrom, int(pos)) in carried else "0/0", tag="carrier")
        synth = self.panels(path).stdout
        table = self.panel_table(synth)
        self.assertEqual(table["A"][0], base["A"][0])                 # union unchanged
        self.assertEqual(table["A"][1], base["A"][1] - len(carried))  # exclusive drops by exactly 3
        self.assertEqual(table["A"][2], base["A"][2] + len(carried))  # out-removed rises by the same 3
        self.assertEqual(table["B"], base["B"])                       # other groups unaffected
        self.assertEqual(table["C"], base["C"])
        self.assertEqual(self.outgroup_carriers(synth), self.outgroup_carriers(real) + len(carried))

    def test_duplicate_sample_name_is_refused_cleanly(self):
        dup = self.append_columns([self.real_sample_names()[0]])
        proc = run_py(["scripts/derive_panels.py", "--vcf", str(dup)], MC38ID_CACHE_DIR=str(self.cache))
        self.assertNotEqual(proc.returncode, 0)
        self.assertNotIn("Traceback", proc.stderr)
        self.assertTrue((proc.stdout + proc.stderr).strip())

    def test_cache_follows_vcf_mtime(self):
        path = self.make_synthetic()
        self.assertIn("fresh build", self.panels(path).stdout)
        self.assertIn("disk cache", self.panels(path).stdout)
        st = path.stat()
        os.utime(path, (st.st_atime, st.st_mtime + 5))
        self.assertIn("fresh build", self.panels(path).stdout)

    def test_half_written_vcf_is_refused(self):
        data = self.make_synthetic().read_bytes()
        offsets, pos = [], 0
        while pos < len(data):
            offsets.append(pos)
            pos += struct.unpack("<H", data[pos + 16:pos + 18])[0] + 1
        cut = offsets[len(offsets) // 2]
        for n in (cut, cut + 100, len(data) - 28):
            with self.subTest(bytes=n):
                path = self.tmp / f"cut{n}.vcf.gz"
                path.write_bytes(data[:n])
                proc = self.panels(path)
                self.assertEqual(proc.returncode, 1)
                self.assertIn("truncated", proc.stderr)


@unittest.skipUnless(SLOW and (REPO / "data" / "cram").is_dir(), "set MC38ID_SLOW_TESTS=1 (needs data/cram)")
class RealCram(Base):
    def test_cli_and_api_agree_on_group_c(self):
        cram = REPO / "data" / "cram" / "SRR11171670.cram"
        proc = self.cli("report", cram, "--json")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        by_cli = json.loads(proc.stdout)
        status, by_api = api.check_handler(None, {}, {"path": str(cram)})
        self.assertEqual(status, 200)
        by_api = json.loads(json.dumps(by_api, default=str))
        for key in ("verdict", "markers", "panels", "totals", "sites"):
            self.assertEqual(by_cli[key], by_api[key], key)
        self.assertEqual((by_cli["verdict"]["group"], by_cli["verdict"]["confidence"]), ("C", "moderate"))

    def test_outgroup_is_refused_with_exit_0(self):
        proc = self.cli("report", REPO / "data" / "cram" / "DRR1000053.cram", "--json")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        report = json.loads(proc.stdout)
        self.assertEqual((report["verdict"]["called"], report["verdict"]["rule"]), (False, "matches_nothing"))


CRAM_DIR = REPO / "data" / "cram"
HAVE_CRAMS = VCF.is_file() and CRAM_DIR.is_dir() and (REPO / "data" / "ref" / "GRCm39.fa").is_file()
NEEDS_CRAMS = "needs data/cram, data/ref/GRCm39.fa and the somatic VCF (all git-ignored)"
TRP53 = ("G260V", "G239V", "R242L")
# run: (called group or None, confidence, rule, {marker: (depth, alt reads)})
VALIDATION = {
    "SRR13594944": ("A", "high", "call", {"G260V": (150, 109), "G239V": (146, 0), "R242L": (155, 0)}),
    "SRR8558688": ("B", "high", "call", {"G260V": (187, 0), "G239V": (169, 160), "R242L": (193, 0)}),
    "SRR11171670": ("C", "moderate", "call", {"G260V": (153, 0), "G239V": (120, 0), "R242L": (139, 15)}),
    "DRR1000053": (None, None, "matches_nothing", {"G260V": (93, 0), "G239V": (110, 0), "R242L": (111, 0)}),
    "SRR36700426": (None, None, "matches_nothing", {"G260V": (128, 0), "G239V": (119, 0), "R242L": (124, 0)}),
    "SRR15702205": (None, None, "matches_nothing", {"G260V": (84, 0), "G239V": (108, 0), "R242L": (111, 0)}),
}


@unittest.skipUnless(VCF.is_file(), "results/variants/somatic.vcf.gz not present (it is git-ignored)")
class OutgroupRefusals(Base):
    """A refusal is an answer: exit 0, a reason, and every marker absent at a stated depth."""

    def test_outgroup_vcf_columns_refuse_with_reason_and_numbers(self):
        with pysam.VariantFile(str(VCF)) as vf:
            outgroups = [s for s in vf.header.samples if s.startswith("out_")]
        if not outgroups:
            self.skipTest("this VCF has no out_ samples")
        for name in outgroups:
            with self.subTest(sample=name):
                code, out = self.cli_in_process("report", VCF, "--sample", name, "--json")
                report = json.loads(out)
                self.assertEqual((code, report["verdict"]["called"], report["verdict"]["rule"]),
                                 (0, False, "matches_nothing"))
                self.assertIn("absent at adequate depth", report["verdict"]["reason"])
                self.assertEqual([m["protein_change"] for m in report["markers"]], list(TRP53))
                for m in report["markers"]:
                    self.assertEqual((m["state"], m["alt_count"]), ("absent", 0))
                    self.assertGreaterEqual(m["depth"], config.MIN_DEPTH)
                code, text = self.cli_in_process("report", VCF, "--sample", name)
                self.assertEqual(code, 0)
                for m in report["markers"]:
                    self.assertIn(f"0 alt reads at {m['depth']}x", text)
                self.assertNotIn("not covered, no evidence", text)


@unittest.skipUnless(HAVE_CRAMS, NEEDS_CRAMS)
class ValidationMarkers(Base):
    """Marker-only genotyping of the six validation CRAMs (sub-second each)."""

    def test_marker_depths_and_alt_reads(self):
        markers = api.load_marker_sites()
        for run, (_group, _conf, _rule, expected) in VALIDATION.items():
            with self.subTest(run=run):
                gen = genotype.genotype_sites(CRAM_DIR / f"{run}.cram", markers, ref_fasta=config.REF_FASTA)
                self.assertIsNone(gen["input_error"])
                by_name = {m["site_id"]: (m["depth"], m["alt_count"]) for m in gen["sites"]}
                self.assertEqual({k.split("_")[1].upper(): v for k, v in by_name.items()}, expected)


@unittest.skipUnless(SLOW and HAVE_CRAMS, "set MC38ID_SLOW_TESTS=1; " + NEEDS_CRAMS)
class FiveDoors(unittest.TestCase):
    """CLI text, CLI --json, check_handler, POST /api/check and calibrate.py agree (about 4 minutes)."""

    DOORS = ("import json, sys\n"
             "from mc38id import api\n"
             "from tests.test_e2e import http\n"
             "body = {'path': sys.argv[1]}\n"
             "status, direct = api.check_handler(None, {}, body)\n"
             "http_status, _, raw = http('POST', '/api/check', json.dumps(body).encode())\n"
             "print(json.dumps([status, direct, http_status, json.loads(raw)], default=str))\n")

    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        env = {"MC38ID_CACHE_DIR": tmp.name}
        with ThreadPoolExecutor(6) as pool:
            calibrate = pool.submit(run_py, ["scripts/calibrate.py", "--full", "--runs", ",".join(VALIDATION)], **env)
            jobs = {}
            for run in VALIDATION:
                cram = str(CRAM_DIR / f"{run}.cram")
                jobs[run] = (pool.submit(run_cli, "report", cram, **env),
                             pool.submit(run_cli, "report", cram, "--json", **env),
                             pool.submit(run_py, ["-c", cls.DOORS, cram], **env))
            cls.results = {run: [f.result() for f in fs] for run, fs in jobs.items()}
            cls.calibrate = calibrate.result()

    def test_verdict_and_numbers_match_through_every_door(self):
        self.assertEqual(self.calibrate.returncode, 0, self.calibrate.stderr)
        rows = {line.split()[0]: line for line in self.calibrate.stdout.splitlines() if line.startswith(("SRR", "DRR"))}
        for run, (group, confidence, rule, markers) in VALIDATION.items():
            with self.subTest(run=run):
                text, js, api_proc = self.results[run]
                self.assertEqual((text.returncode, js.returncode, api_proc.returncode), (0, 0, 0))
                report = json.loads(js.stdout)
                status, direct, http_status, over_http = json.loads(api_proc.stdout)
                self.assertEqual((status, http_status), (200, 200))
                for key in ("verdict", "markers", "panels", "totals", "sites"):
                    self.assertEqual(report[key], direct[key], key)
                    self.assertEqual(report[key], over_http[key], key)
                verdict = report["verdict"]
                self.assertEqual((verdict["group"], verdict["confidence"], verdict["rule"]), (group, confidence, rule))
                self.assertEqual({m["protein_change"]: (m["depth"], m["alt_count"]) for m in report["markers"]}, markers)

                out = text.stdout
                if group:
                    self.assertIn(f"called pilot group {group}\nConfidence: {confidence}\n", out)
                    self.assertIn(f"CALL {group} ({confidence})", rows[run])
                else:
                    self.assertIn("no call (refused)", out)
                    self.assertIn(f"REFUSE {rule}", rows[run])
                    self.assertTrue(verdict["reason"])
                    self.assertEqual([m["state"] for m in report["markers"]], ["absent"] * 3)
                    for depth, _alt in markers.values():
                        self.assertIn(f"0 alt reads at {depth}x: strong evidence of absence", out)
                self.assertIn(f"Rule:       {rule} (", out)
                for p in report["panels"]:
                    self.assertRegex(out, rf"\n{p['group']}\s+{p['n_sites']}\s+{p['n_covered']}\s+{p['n_carried']}\s")
                    self.assertIn(f"{p['n_carried']}/{p['n_covered']} = {p['fraction_carried']:.2f}", rows[run])


class DegradedInputs(Base):
    def test_truncated_bam_and_cram_give_no_verdict(self):
        bam = write_bam(self.tmp / "full.bam", 200, 180).read_bytes()
        (self.tmp / "cut.bam").write_bytes(bam[:-28])
        targets = [self.tmp / "cut.bam"]
        source = CRAM_DIR / "SRR13594944.cram"
        if HAVE_CRAMS:
            with open(source, "rb") as fh:
                (self.tmp / "cut.cram").write_bytes(fh.read(3_000_000))
            (self.tmp / "cut.cram.crai").write_bytes(Path(f"{source}.crai").read_bytes())
            targets.append(self.tmp / "cut.cram")
        if not VCF.is_file():
            self.skipTest("panels need the VCF")
        for path in targets:
            with self.subTest(path=path.name):
                proc = self.cli("report", path)
                self.assertEqual(proc.returncode, 1, proc.stdout)
                self.assertNotIn("Traceback", proc.stdout + proc.stderr)
                self.assertIn("INPUT ERROR (truncated)", proc.stdout)
                self.assertNotIn("called pilot group", proc.stdout)

    def test_bad_marker_table_is_named(self):
        if not VCF.is_file():
            self.skipTest("panels need the VCF")
        table = self.tmp / "m.tsv"
        table.write_text("junk\n")
        bam = write_bam(self.tmp / "m.bam", 10, 0)
        proc = self.cli("report", bam, "--markers", table)
        self.assertEqual(proc.returncode, 1)
        self.assertIn("marker_table_invalid", proc.stderr)
        self.assertNotIn("Traceback", proc.stderr)

    def test_http_body_limits(self):
        for body, needle in ((b"[1]", 400), (b"\xff", 400), (b"[" * 100000, 400),
                             (b" " * (server.MAX_BODY_BYTES + 1), 413)):
            with self.subTest(size=len(body)):
                self.assertEqual(http("POST", "/api/check", body)[0], needle)

    def test_empty_repository_invents_no_evidence(self):
        env = {"MC38ID_REPO_ROOT": str(self.tmp / "fresh")}
        code = ("from mc38id import api\n"
                "for n in api.EVIDENCE_LOADERS:\n"
                "    if n != 'groups':\n"
                "        e = api.evidence_handler(n, {})[1]\n"
                "        assert e['available'] is False and e['data'] is None and 'not present' in e['error'], (n, e)\n"
                "status, p = api.panels_handler(None, {})\n"
                "assert status == 503 and 'somatic variant file is not present' in p['error']['message'], p\n")
        proc = run_py(["-c", code], **env)
        self.assertEqual(proc.returncode, 0, proc.stderr)


@unittest.skipUnless(VCF.is_file(), "results/variants/somatic.vcf.gz not present (it is git-ignored)")
class CacheKey(Base):
    def test_groups_file_and_rule_version_invalidate_the_cache(self):
        groups = self.tmp / "groups.tsv"
        groups.write_bytes((APP / "data" / "groups.tsv").read_bytes())

        def cached():
            return panels.derive_panels(groups_path=groups).from_cache

        self.assertEqual((cached(), cached()), (False, True))
        before = groups.stat()
        os.utime(groups, ns=(before.st_atime_ns, before.st_mtime_ns + 5_000_000_000))
        self.assertEqual((cached(), cached()), (False, True))
        before = groups.stat()
        groups.write_text(groups.read_text().replace("anchors", "anchorz", 1))  # same size
        os.utime(groups, ns=(before.st_atime_ns, before.st_mtime_ns))
        self.assertEqual((cached(), cached()), (False, True))
        with mock.patch.object(panels, "RULE_VERSION", panels.RULE_VERSION + 1):
            self.assertEqual((cached(), cached()), (False, True))


if __name__ == "__main__":
    unittest.main()
