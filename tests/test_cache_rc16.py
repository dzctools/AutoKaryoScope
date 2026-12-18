"""Verified automatic cache and explicit PAF input contracts."""
import gzip
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from synteny_plot.paf import iter_paf_records, parse_paf_for_pair, run_minimap2

ROW = "q\t4\t0\t4\t+\tr\t4\t0\t4\t4\t4\t60\ttp:A:P\tcg:Z:4="


class CacheTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.ref = self.root / "ref.fa"
        self.query = self.root / "query.fa"
        self.output = self.root / "out.paf"
        self.meta = self.root / "out.paf.cache.json"
        self.mapper = self.root / "mapper"
        self.log = self.root / "invocations"
        self.ref.write_text(">r\nACGT\n")
        self.query.write_text(">q\nACGT\n")
        self.write_mapper()

    def write_mapper(self, row=ROW, rc=0, version="2.3"):
        self.mapper.write_text(f"""#!{sys.executable}
import sys
if sys.argv[1] == '--version':
    print({version!r})
    sys.exit(0)
with open({str(self.log)!r}, 'a') as log:
    print(sys.argv, file=log)
print({row!r})
sys.exit({rc})
""")
        self.mapper.chmod(0o700)

    def align(self, **kwargs):
        audit = {}
        run_minimap2(self.ref, self.query, self.output, minimap2=self.mapper, audit=audit, **kwargs)
        return audit

    def test_key_invalidation_and_reuse(self):
        self.assertEqual(self.align()["status"], "generated")
        self.assertEqual(self.align()["status"], "reused")
        self.ref.write_text(">r\nTTTT\n")
        self.assertEqual(self.align()["status"], "generated")
        self.query.write_text(">q\nTTTT\n")
        self.assertEqual(self.align()["status"], "generated")
        self.assertEqual(self.align(preset="asm10")["status"], "generated")
        opts = dict(preset="asm10", threads=1)
        self.assertEqual(self.align(**opts)["status"], "generated")
        self.write_mapper(version="2.4")
        self.assertEqual(self.align(**opts)["status"], "generated")
        self.assertEqual(self.align(**opts, force=True)["status"], "generated")
        self.assertEqual(len(self.log.read_text().splitlines()), 7)

    def test_seeded_cache_requires_explicit_input_or_force(self):
        self.output.write_text(ROW + "\n")
        with self.assertRaisesRegex(RuntimeError, "Cannot find minimap2"):
            run_minimap2(self.ref, self.query, self.output, minimap2="/missing/minimap2")
        with self.assertRaisesRegex(FileExistsError, "Unverified"):
            self.align()
        compressed = self.root / "in.paf.gz"
        compressed.write_bytes(gzip.compress(self.output.read_bytes()))
        for path in (self.output, compressed):
            blocks = parse_paf_for_pair(path, {"r": 4}, {"q": 4}, 0, "R", "Q", min_block=1)
            self.assertEqual(len(blocks), 1)
        self.assertFalse(self.meta.exists())
        audit = self.align(force=True)
        self.assertEqual((Path(audit["backup"]) / "out.paf").read_text(), ROW + "\n")

    def test_corruption_is_not_reused(self):
        self.align()
        original = self.output.read_bytes()
        self.output.write_text(ROW.replace("60", "40"))
        with self.assertRaises(FileExistsError):
            self.align()
        self.output.write_bytes(original)
        self.meta.write_text("{bad-json")
        with self.assertRaises(FileExistsError):
            self.align()

    def test_failure_and_invalid_output_preserve_previous_cache(self):
        self.write_mapper(rc=3)
        with self.assertRaises(subprocess.CalledProcessError):
            self.align()
        self.assertFalse(self.meta.exists())
        self.assertFalse(self.output.exists())
        self.write_mapper()
        self.align()
        old = (self.output.read_bytes(), self.meta.read_bytes())
        for row, rc, exception in ((ROW, 3, subprocess.CalledProcessError),
                                  ("bad", 0, ValueError),
                                  (ROW.replace("q\t", "x\t"), 0, ValueError)):
            with self.subTest(row=row, rc=rc):
                self.write_mapper(row=row, rc=rc)
                with self.assertRaises(exception):
                    self.align(force=True)
                self.assertEqual((self.output.read_bytes(), self.meta.read_bytes()), old)
                self.assertFalse(list(self.root.glob(".minimap2-*")))

    def test_reject_invalid_paf_before_filtering(self):
        for row in (ROW + "\ttp:A:S", ROW + "\tcg:Z:4M", ROW.replace("tp:A:P", "tp:Z:P"),
                    ROW.replace("60", "6_0"), ROW.replace("60", "256"),
                    ROW.replace("q\t4", "q\t3")):
            with self.subTest(row=row):
                self.output.write_text(ROW + "\n" + row + "\n")
                with self.assertRaisesRegex(ValueError, "out.paf:2"):
                    list(iter_paf_records(self.output))

    @unittest.skipUnless(shutil.which("minimap2"), "optional minimap2 integration")
    def test_installed_minimap2(self):
        seq = "".join(random.Random(117).choices("ACGT", k=10000))
        self.ref.write_text(">r\n" + seq + "\n")
        self.query.write_text(">q\n" + seq + "\n")
        for state in ("generated", "reused"):
            audit = {}
            run_minimap2(self.ref, self.query, self.output, threads=1, audit=audit,
                         target_lengths={"r": len(seq)}, query_lengths={"q": len(seq)})
            self.assertEqual(audit["status"], state)
            self.assertEqual(next(iter_paf_records(self.output))[1]["nmatch"], len(seq))

    def test_asa_geometry_uses_proxy_for_inconsistent_cigar(self):
        for cigar, matches, length, exact in [
            ("3M", 3, 3, False), ("4I4D", 0, 8, False), ("4M", 3, 5, False),
            ("3=1X\tnn:i:1", 3, 3, True), ("4=", 4, 4, True),
        ]:
            with self.subTest(cigar=cigar, length=length):
                fields = ROW.split("\t")
                fields[9:11] = [str(matches), str(length)]
                fields[-1] = "cg:Z:" + cigar
                self.output.write_text("\t".join(fields) + "\n")
                block, = parse_paf_for_pair(self.output, {"r": 4}, {"q": 4}, 0, "R", "Q",
                                            min_block=1, min_identity=0, retain_asa_geometry=True)
                expected = "exact_direction_labelled" if exact else "endpoint_proxy_invalid_cigar"
                self.assertEqual(block["asaGeometry"], expected)
                self.assertEqual("_asa_segments" in block, exact)
