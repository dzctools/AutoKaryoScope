"""Regression cases for the general VCF importer, including runtime TSV round trips."""
import contextlib
import csv
import io
import json
import tempfile
import unittest
from pathlib import Path

from synteny_plot import sv_import

HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"


class VcfImport(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "calls"
        self.inventory = [[dict(seq_id=c, length=2000000)] for c in "rq"]

    def load(self, *rows, version="4.5", fmt="auto"):
        text = f"##fileformat=VCFv{version}\n" if version else ""
        self.path.write_text(text + HEADER + "".join(row.replace(" ", "\t") + "\n" for row in rows))
        return sv_import.load_files([self.path], ["A", "B"], self.inventory, fmt)["events"]

    @staticmethod
    def coords(events):
        return [(e["type"], e["ref"]["start"], e["ref"]["end"], e["sizeBp"]) for e in events]

    def test_v44_v45_shared_end_is_not_allele_end(self):
        for version in ("4.4", "4.5"):
            for end in ("", ";END=2000"):
                with self.subTest(version=version, end=end):
                    rows = self.load("r 1000 v A <DEL>,<INV> . PASS SVLEN=100,1000;SVCLAIM=DJ,J" + end,
                                     version=version)
                    self.assertEqual(self.coords(rows), [("DEL", 1000, 1100, 100), ("INV", 1000, 2000, 1000)])
                    self.assertNotEqual(rows[0]["id"], rows[1]["id"])
                    self.assertTrue(all(e["qry"] is None for e in rows))

    def test_indel_padding_and_insertions_do_not_extend_end(self):
        rows = self.load("r 1 i G ATG . PASS .", "r 10 d ATG A . PASS .",
                         "r 50 m N <INS>,<DUP> . PASS SVLEN=800,60;END=110")
        self.assertEqual(self.coords(rows), [("INS", 0, 0, 2), ("DEL", 10, 12, 2),
                                            ("INS", 50, 50, 800), ("DUP", 50, 110, 60)])

    def test_old_vcf_per_allele_and_inversion_net_change(self):
        for version in ("4.2", "4.3", None):
            with self.subTest(version=version):
                rows = self.load("r 100 a N <DEL>,<DEL:ME:ALU> . PASS SVTYPE=DEL;END=210;SVLEN=-100,-110",
                                 "r 300 b A <INV> . PASS SVTYPE=INV;END=500;SVLEN=0", version=version)
                self.assertEqual(self.coords(rows), [("DEL", 100, 200, 100), ("DEL", 100, 210, 110),
                                                     ("INV", 300, 500, 200)])

    def test_ambiguous_lengths_and_conflicting_end(self):
        for info, message in [("END=210", "ambiguous"), ("END=210;SVLEN=100", "per ALT"),
                              ("END=210;SVLEN=80,100", "longest ALT")]:
            with self.subTest(info=info), self.assertRaisesRegex(ValueError, f"calls:3: .*{message}"):
                self.load("r 100 v N <DEL>,<INV> . PASS " + info)

    def test_explicit_length_and_symbolic_span_conflicts(self):
        for ref, alt, info, error in [
                ("N", "<DEL>", "END=200;SVLEN=-1000000", "SVLEN"),
                ("A", "AGG", "SVTYPE=INS;SVLEN=500000", "SVLEN"),
                ("AAA", "A", "SVLEN=-900", "SVLEN"),
                ("ACT", "A", "END=600", "REF end")]:
            with self.subTest(info=info), self.assertRaisesRegex(ValueError, f"calls:3: .*{error}"):
                self.load(f"r 100 v {ref} {alt} . PASS {info}", version="4.2")

    def test_imprecise_span_not_used_as_observed_size(self):
        log = io.StringIO()
        with contextlib.redirect_stderr(log):
            rows = self.load("r 100 d N <DEL> . PASS IMPRECISE;CIPOS=-30,30;END=200;SVLEN=-110",
                             "r 300 i N <INS> . PASS IMPRECISE;CILEN=-50,50;SVLEN=300")
        self.assertEqual(self.coords(rows), [("DEL", 100, 200, None), ("INS", 300, 300, 300)])
        self.assertIn("calls:3: ALT 1", log.getvalue())
        self.assertIn("size_warning", rows[0]["evidence"])
        self.assertEqual(rows[0]["sizeBasis"], "unknown")

    def test_single_and_paired_breakends(self):
        rows = self.load("r 12665 a A .A 6 PASS CIPOS=-50,50", "r 13686 b T TCC. 6 PASS .",
                         "r 13800 c T T[r:400[ . PASS .")
        self.assertEqual(self.coords(rows), [("BND", 12664, 12664, None), ("BND", 13686, 13686, None),
                                            ("BND", 13800, 13800, None)])
        self.assertNotIn("remote_reference", rows[0]["evidence"])
        self.assertEqual(rows[2]["evidence"]["remote_reference"]["boundary"], 399)

    def test_complex_replacement_without_type_not_lost(self):
        rows = self.load("r 100 x ACT A" + "G"*102 + " . PASS .", "r 300 snp A C . PASS .",
                         "r 400 g A <*> . PASS END=500")
        self.assertEqual(self.coords(rows), [("DELINS", 100, 102, 100)])
        self.assertEqual(rows[0]["sizeBasis"], "absolute_allele_length_difference")

    def test_filter_codes_remain_auditable(self):
        statuses = ["PASS", ".", "CANDIDATE", "TYPE_SUPPORTED", "LowQual", "LowQual;Other"]
        rows = self.load(*(f"r 10 test A <DEL> . {status} END=60" for status in statuses), fmt="sniffles-vcf")
        self.assertEqual([e["status"] for e in rows], statuses)
        self.assertEqual([e["defaultVisible"] for e in rows], [True, True, False, False, False, False])

    def test_tsv_status_and_runtime_vcf_are_distinct(self):
        with self.path.open("w") as out:
            w = csv.writer(out, delimiter="\t")
            w.writerow([*sv_import.REQUIRED, "filter", "native_coordinates_json"])
            for coords in ("table", "VCF", "SVIM-asm VCF"):
                w.writerow(["A", "B", "tool", "DEL", "id", "r", 10, 30, ".", ".", ".", "CANDIDATE",
                            json.dumps({"coordinate_system": coords})])
        rows = sv_import.load_files([self.path], ["A", "B"], self.inventory)["events"]
        self.assertEqual([e["defaultVisible"] for e in rows], [True, False, False])

    def test_svim_asm_uses_its_own_coordinates(self):
        case = "r 10 inv N <INV> . CANDIDATE SVTYPE=INV;END=29;SVLEN=20"
        rows = self.load(case, fmt="svim-asm-vcf")
        self.assertEqual(self.coords(rows), [("INV", 9, 29, 20)])
        self.assertFalse(rows[0]["defaultVisible"])
