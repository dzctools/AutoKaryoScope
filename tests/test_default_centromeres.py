import tempfile
import unittest
from pathlib import Path
from unittest import mock

from synteny_plot.centromere_auto import discover_easycen
from synteny_plot.cli import prepare_genome_inputs


class DefaultCentromereTests(unittest.TestCase):
    def test_positional_inputs_are_basic_fasta_workflow(self):
        args = mock.Mock(positional_genomes=["a.fa", "b.fa"], genomes=None,
                         genome_labels="A,B", top_genome=None, bottom_genome=None,
                         top_label="Top genome", bottom_label="Bottom genome")
        paths, labels = prepare_genome_inputs(args)
        self.assertEqual(labels, ["A", "B"])
        self.assertTrue(paths[0].endswith("/a.fa"))

    def test_mixed_genome_input_modes_are_rejected(self):
        args = mock.Mock(positional_genomes=["a.fa", "b.fa"], genomes=["c.fa", "d.fa"],
                         genome_labels=None, top_genome=None, bottom_genome=None)
        with self.assertRaisesRegex(ValueError, "either --genomes or positional"):
            prepare_genome_inputs(args)

    def test_easycen_summary_coordinates_are_native_zero_based(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); fasta = root / "g.fa"
            fasta.write_text(">chr1\n" + "ACGT" * 100 + "\n")
            def run(command, stdout, stderr, text):
                analysis = Path(command[command.index("--output") + 1]); analysis.mkdir(parents=True)
                (analysis / "centromere_summary.txt").write_text(
                    "PRIMARY CENTROMERE REGIONS (weighted kmer density):\n"
                    "Chromosome Type Start End Length Avg Weighted Position Score\n"
                    "chr1 auto 10 110 100 0.9 60 0.8\n"
                    "DETAILED CANDIDATE REGIONS:\n")
                return mock.Mock(returncode=0)
            genomes = [{"path": fasta, "label": "g", "records": [{"seq_id": "chr1", "length": 400}]}]
            with mock.patch("synteny_plot.centromere_auto.shutil.which", return_value="easycen"), \
                 mock.patch("synteny_plot.centromere_auto.subprocess.run", side_effect=run):
                tsv = discover_easycen(genomes, root / "out", "run")
            self.assertIn("\tg\t" if False else "g\tchr1\t10\t110", tsv.read_text())

    def test_primary_parser_accepts_chromosome_label_starting_with_chromosome(self):
        from synteny_plot.centromere_auto import _read_primary_candidates
        with tempfile.TemporaryDirectory() as tmp:
            summary = Path(tmp) / "centromere_summary.txt"
            summary.write_text("PRIMARY CENTROMERE REGIONS:\nChromosome Type Start End Length Avg Weighted Position Score\nChromosome_1 auto 10 110 100 0.9 60 0.8\nDETAILED CANDIDATE REGIONS:\n")
            rows = _read_primary_candidates(summary, {"label": "g", "records": [{"seq_id": "Chromosome_1", "length": 200}]}, Path(tmp) / "run.log")
            self.assertEqual((rows[0]["start_native"], rows[0]["end_native"]), (10, 110))

    def test_primary_parser_rejects_invalid_span(self):
        from synteny_plot.centromere_auto import _read_primary_candidates
        with tempfile.TemporaryDirectory() as tmp:
            summary = Path(tmp) / "centromere_summary.txt"
            summary.write_text("PRIMARY CENTROMERE REGIONS:\nChromosome Type Start End Length Avg Weighted Position Score\nchr1 auto 110 10 100 0.9 60 0.8\nDETAILED CANDIDATE REGIONS:\n")
            with self.assertRaisesRegex(RuntimeError, "Invalid EasyCen PRIMARY interval"):
                _read_primary_candidates(summary, {"label": "g", "records": [{"seq_id": "chr1", "length": 200}]}, Path(tmp) / "run.log")

    def test_missing_easycen_fails_before_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            with mock.patch("synteny_plot.centromere_auto.shutil.which", return_value=None):
                with self.assertRaisesRegex(RuntimeError, "installed EasyCen"):
                    discover_easycen([], Path(tmp), "run")


if __name__ == "__main__":
    unittest.main()
