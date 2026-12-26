"""Record-reader validation for the coordinate and whole-assembly workflows."""
import gzip
from pathlib import Path
import tempfile
import unittest

from synteny_plot.fasta import is_fasta_input, read_fasta_records


class GenomeRecords(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def read(self, name, text):
        data = text.encode()
        path = self.root / name
        path.write_bytes(gzip.compress(data) if name.lower().endswith(".gz") else data)
        return read_fasta_records(path)

    def test_masked_and_gapped_fasta(self):
        for name in ("g.fa", "g.fna.gz", "g.FASTA.GZ", "a.bed.fa"):
            self.assertTrue(is_fasta_input(name))
            self.assertEqual(self.read(name, ">r description\r\nAcXt-\r\nN.?*\r\n\r\n>q\nnt"), [
                dict(seq_id="r", length=9, order=0), dict(seq_id="q", length=2, order=1)])

    def test_invalid_fasta(self):
        for text in ("", "AC\n>r\nAA", ">\nA", ">   \nAA", ">r\n>s\nAA",
                     ">r\nA\n>s", ">r\n1", ">r\nA C", ">r a\nA\n>r b\nC"):
            with self.subTest(text=text), self.assertRaisesRegex(ValueError, "g.fa.gz"):
                self.read("g.fa.gz", text)

    def test_broken_gzip(self):
        path = self.root / "r.fa.gz"
        for data in (b"not gzip", gzip.compress(b">r\nAAAA\n")[:-5]):
            path.write_bytes(data)
            with self.assertRaisesRegex(ValueError, "r.fa.gz"):
                read_fasta_records(path)

    def test_sizes_and_fai(self):
        for name, text in (("g.fa.fai", "a\t12\t3\t12\t13"), ("g.fai.gz", "a 12"),
                           ("g.sizes", "a 12"), ("g.tsv", "# sizes\na 12")):
            self.assertFalse(is_fasta_input(name))
            self.assertEqual(self.read(name, text), [dict(seq_id="a", length=12, order=0)])

    def test_bad_fai(self):
        for text in ("a -3", "a 0", "a 2.1", "a\t\t3\t4\t5", "\t1",
                     "a 12 4", "a 12 3 12 10", "a 12 3 0 0", "a 2\na 3"):
            with self.subTest(text=text), self.assertRaisesRegex(ValueError, "g.fai"):
                self.read("g.fai", text)

    def test_multi_interval_bed(self):
        for name in ("g.bed.gz", "g.fa.bed", "g.tsv"):
            self.assertEqual(self.read(name, "# sizes\nb 10 20 id\na 0 4\nb 0 5\nb 4 16"), [
                dict(seq_id="b", length=20, order=0), dict(seq_id="a", length=4, order=1)])

    def test_bad_bed(self):
        for text in ("a 1 20", "a 0 4\nb 1 3", "a 0 0", "a -1 1", "a 1 0", "a 0 1.0",
                     "a\t\t1\t2", "a 0 1e5", "a 2", "a 0 2\na 2 1"):
            with self.subTest(text=text), self.assertRaisesRegex(ValueError, "g.bed"):
                self.read("g.bed", text)

    def test_many_identifiers(self):
        table = "".join(f"s{i}\t8\n" for i in range(30000))
        self.assertEqual(len(self.read("g.fai", table)), 30000)
        with self.assertRaisesRegex(ValueError, "Duplicated.*s0"):
            self.read("g.fai", table + "s0\t8\n")
