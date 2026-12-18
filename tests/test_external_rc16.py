"""Input validation, coordinate and isolation checks for external SV calls."""
import argparse
import gzip
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from synteny_plot import external_sv as external
from synteny_plot import sv_import as imports

HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
TSV = "\t".join(imports.REQUIRED)


class ExternalCalls(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.labels = ["A", "B"]
        self.records = [[dict(seq_id=c, length=100)] for c in "rq"]
        self.gen = [str(self.root / name) for name in ("a.fa", "b.fa")]
        self.parser = argparse.ArgumentParser()
        external.add_caller_options(self.parser)

    def load(self, data, fmt="auto"):
        p = self.root / "calls.gz"
        with gzip.open(p, "wt") as handle:
            handle.write(data)
        return imports.load_files([p], self.labels, self.records, fmt)

    def test_no_native_caller_or_summary(self):
        args = self.parser.parse_args([])
        self.assertEqual(external.prepare_callers(args, self.gen), ((), {}))
        self.assertNotIn("autokys", external.CALLERS)
        self.assertNotIn("autokys-summary", imports.FORMATS)
        args.sv_caller = ["autokys"]
        with self.assertRaises(ValueError):
            external.prepare_callers(args, self.gen)
        with self.assertRaises(ValueError):
            self.load("sv_type\tevent_id\tref_start\tqry_start\n")
        with self.assertRaises(ValueError):
            self.load(TSV + "\nA\tB\tautokys\tINV\ti\tr\t10\t20\tq\t10\t20\n")

    def test_empty_and_malformed_inputs(self):
        for fmt in ("syri-out", "vcf", "svim-asm-vcf", "mumandco-vcf", "svmu-tsv",
                    "assemblytics-bed", "smartie-sv-bed", "nucdiff-gff", "tsv"):
            with self.subTest(fmt=fmt), self.assertRaises(ValueError):
                self.load("", fmt)
        with self.assertRaises(ValueError):
            self.load("reference\tquery\tformat\tpath\n")
        with self.assertRaises(ValueError):
            self.load("#CHROM\tPOS\n", "svim-asm-vcf")
        self.assertEqual(self.load(HEADER)["counts"]["events"], 0)
        self.assertEqual(self.load("r\t1\t10\t-\t-\tq\t1\t10\tSYN1\t-\tSYN\n")["events"], [])

    def test_syri_preserves_parent_and_converts_inclusive_coordinates(self):
        rows = ("r\t1\t10\t-\t-\tq\t10\t1\tINV1\t-\tINV\n"
                "r\t5\t6\t-\t-\tq\t6\t5\tHDR1\tINV1\tHDR\n")
        inv, hdr = self.load(rows)["events"]
        self.assertEqual((inv["ref"]["start"], inv["qry"]["end"]), (0, 10))
        self.assertEqual(hdr["evidence"]["parent"], "INV1")

    def test_bad_breakend_mate(self):
        for mate in ("absent:1", "r:101"):
            with self.subTest(mate=mate), self.assertRaises(ValueError):
                self.load(HEADER + f"r\t5\tx\tA\tA[{mate}[\t.\tPASS\tSVTYPE=BND\n")

    def test_pair_order(self):
        with self.assertRaises(ValueError):
            self.load(TSV + "\tpair\nA\tB\tc\tINV\ti\tr\t0\t2\tq\t0\t2\t1\n")
        with self.assertRaises(ValueError):
            self.load(TSV + "\nB\tA\tc\tINV\ti\tq\t0\t2\tr\t0\t2\n")

    def test_vcf_alleles_and_bad_symbolic_type(self):
        x, y = self.load(HEADER + "r\t5\tx\tA\tACT,AG\t.\tPASS\t.\n")["events"]
        self.assertEqual((x["sizeBp"], y["sizeBp"]), (2, 1))
        self.assertNotEqual(x["id"], y["id"])
        self.assertEqual((x["ref"]["start"], x["ref"]["end"]), (5, 5))
        self.assertIsNone(x["qry"])
        with self.assertRaises(ValueError):
            self.load(HEADER + "r\t5\tx\tA\t<DEL>\t.\tPASS\tSVTYPE=INV;END=10\n")

    def test_reversed_paf_and_drawing_cap(self):
        # Query in PAF is the reference assembly. D becomes INS after swapping.
        paf = self.root / "a.paf.gz"
        block = dict(pair=0, upper="r", lower="q", upperStart=0, upperEnd=10,
                     lowerStart=0, lowerEnd=13, upperLen=100, lowerLen=100,
                     mapq=60, alignmentId="1", pafLine=1)
        for sign, start in (("+", 4), ("-", 6)):
            with self.subTest(sign=sign):
                block["strand"] = sign
                with gzip.open(paf, "wt") as handle:
                    handle.write(f"r\t100\t0\t10\t{sign}\tq\t100\t0\t13\t10\t13\t60\tcg:Z:4=3D6=\n")
                bundle = self.load(TSV + f"\nA\tB\ttool\tINS\ti\tr\t{start}\t{start}\tq\t4\t7\n")
                before = json.dumps(bundle["events"])
                imports.associate_imported(bundle, [block], [paf], [block])
                self.assertEqual(list(bundle["alignmentLinks"].values()), [["1"]])
                imports.associate_imported(bundle, [], [paf], [block])
                self.assertEqual(bundle["alignmentLinks"], {})
                self.assertEqual(json.dumps(bundle["events"]), before)

    def test_failed_caller_cannot_publish_partial_table(self):
        def run():
            return external.run_external_callers(["paftools"], {}, self.gen, self.labels,
                {}, self.parser.parse_args([]), self.root / "p", records_all=self.records)

        with patch.object(external, "_call_pair", return_value=[]):
            table = run()
            self.assertTrue(table.is_file())
        broken = ("INV", "id", ".", "r", 0, 101, "", "", "", "interval", "", 101, "{}")
        with patch.object(external, "_call_pair", return_value=[broken]), self.assertRaises(RuntimeError):
            run()
        with patch.object(external, "_call_pair", side_effect=RuntimeError("failed")), self.assertRaises(RuntimeError):
            run()
        folders = list(table.parent.parent.glob("run-*"))
        self.assertEqual(len(folders), 3)
        for folder in folders:
            if folder == table.parent:
                continue
            self.assertFalse((folder / "calls.tsv").exists())
            self.assertEqual(json.loads((folder / "runs.json").read_text())[0]["status"], "failed")
