"""Whole-command checks for drawing scope, external calls and output isolation."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from synteny_plot.run_outputs import current_run
from synteny_plot.sv_import import REQUIRED

ENTRY = Path(__file__).resolve().parents[1] / "AutoKaryoScope.py"


def row(start, size, strand, tag="P"):
    return "\t".join(map(str, ("q", 20_000_000, start, start+size, strand,
                               "r", 20_000_000, start, start+size, size, size, 60,
                               f"cg:Z:{size}=", f"tp:A:{tag}")))


class Workflow(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        for name in ("r", "q"):
            (self.root / (name+".fai")).write_text(name+"\t20000000\n")
        self.paf = self.root / "input.paf"
        self.lines = [row(0, 3_000_000, "+"), row(3_000_000, 200_000, "-", "S"),
                      row(3_000_000, 200_000, "-"), row(3_200_000, 3_000_000, "+")]
        self.paf.write_text("\n".join(self.lines)+"\n")
        self.calls = self.root / "calls.tsv"
        self.calls.write_text("\t".join(REQUIRED)+"\n" +
                              "r\tq\tExample\tINV\tinv1\tr\t3000000\t3200000\tq\t3000000\t3200000\n")

    def invoke(self, *options, success=True):
        p = subprocess.run([sys.executable, "-B", str(ENTRY), "r.fai", "q.fai",
                            "--pafs", "input.paf", "--asa-method", "synteny-constrained",
                            "--threads", "1", "--prefix", "p", "-o", ".", *options],
                           text=True, capture_output=True, cwd=self.root, timeout=60)
        self.assertEqual(p.returncode == 0, success, p.stderr)
        return p

    def report(self, kind):
        return json.loads((self.root / ("p."+kind+".json")).read_text())

    def rows(self):
        with (self.root / "p.filtered_blocks.tsv").open() as src:
            return list(csv.DictReader(src, delimiter="\t"))

    def test_external_records_stay_fixed_while_links_change(self):
        options = ("--sv-caller-file", "calls.tsv")
        self.invoke(*options)
        self.assertEqual(sorted(x["paf_type"] for x in self.rows()), ["P"] * 3)
        bundle = self.report("imported_sv")
        self.assertEqual(len(bundle["events"]), 1)
        self.assertEqual(len(bundle["alignmentLinks"]), 1)
        self.paf.write_text("\n".join(reversed(self.lines))+"\n")
        self.invoke(*options, "-block", "--block-limit", "2")
        self.assertEqual(len(self.rows()), 2)
        self.assertEqual(self.report("imported_sv")["events"], bundle["events"])
        self.assertEqual(self.report("imported_sv")["alignmentLinks"], {})
        trace = self.report("asa_drawing_trace")
        self.assertTrue(trace["retention_met"])
        self.assertFalse(trace["constraint_feasible"])
        self.assertEqual(len(trace["per_adjacent_pair"]["0"]["protected_not_drawn"]), 1)
        self.assertTrue(self.report("effective_config")["parameters"]["block_limit"]["active"])

    def test_derived_views_preserve_external_evidence(self):
        from synteny_plot.overview_cli import build
        from synteny_plot.refresh_centromeres import main
        from synteny_plot.sv_visualization import embedded_bundle
        self.invoke("--sv-caller-file", "calls.tsv")
        initial = self.root / "p.multi_synteny.html"
        expected = self.report("imported_sv")
        self.assertEqual(embedded_bundle(initial.read_text()), expected)
        manifest = self.root / "region.json"
        manifest.write_text(json.dumps(dict(title="Regional",
            rows=[dict(id=k, species=k, label="assembly "+k, chrom=k, start=0, end=6200000)
                  for k in ("r", "q")],
            pairs=[dict(upper="r", lower="q", paf="input.paf", space="genome")])))
        bundle = self.root / "overview"
        build(initial, [manifest], bundle)
        self.assertEqual(embedded_bundle((bundle / "region_1.html").read_text()), expected)
        audit = json.loads((bundle / "region_1.audit.json").read_text())
        self.assertEqual(audit["rows"][0]["species"], "r")
        bed = self.root / "genes.bed"
        bed.write_text("#type=gene species=r name=Genes\nr\t10\t100\tgeneA\n")
        refresh = self.root / "tracks.html"
        main(["--html", str(initial), "--feature-bed", str(bed), "-o", str(refresh)])
        self.assertEqual(embedded_bundle(refresh.read_text()), expected)

    def test_turn_unknown_label_warns(self):
        result = self.invoke("--turn", "missing:r")
        self.assertIn("cannot resolve --turn group", result.stderr)

    def test_reject_invalid_plot_parameters(self):
        for key, value in [("--width", "0"), ("--height", "-1"), ("--link-opacity", "nan"),
                           ("--weak-pair-ratio", "2"), ("--max-line-width", "0.1")]:
            result = self.invoke(key, value, success=False)
            self.assertEqual(result.returncode, 2)
            self.assertNotIn("Traceback", result.stderr)

    def test_reverse_chromosome_is_alignment_only(self):
        self.paf.write_text("\n".join(row(i*4_000_000,3_000_000,"-") for i in range(4))+"\n")
        self.invoke()
        self.assertEqual([r["strand"] for r in self.rows()], ["-"] * 4)
        self.assertIsNone(self.report("run_manifest")["sv"]["event_count"])
        self.assertFalse((self.root / "p.sv_summary.tsv").exists())
        self.assertFalse((self.root / "p.imported_sv.json").exists())
        html = (self.root / "p.multi_synteny.html").read_text()
        self.assertNotIn('id="sv-panel"', html)
        self.assertNotIn('native_paf_strand_direct', html)

    def test_old_products_archived_and_failed_run_exposes_no_plot(self):
        keep = self.root / "p.notes.tsv"
        keep.write_text("private input")
        (self.root / "p.sv_summary.tsv").write_text("old INS")
        self.invoke("--sv-caller-file", "calls.tsv")
        self.assertFalse((self.root / "p.sv_summary.tsv").exists())
        self.invoke()
        self.assertFalse((self.root / "p.imported_sv.json").exists())
        self.assertEqual(self.report("run_manifest")["status"], "complete")
        self.paf.write_text(row(19_000_000,2_000_000,"+")+"\n")
        self.invoke(success=False)
        summary = self.report("run_manifest")
        self.assertEqual(summary["status"], "failed")
        self.assertEqual(summary["outputs"], [])
        self.assertNotIn("imported_sv", str(summary.get("outputs")))
        for name in ("p.multi_synteny.html", "p.filtered_blocks.tsv"):
            self.assertFalse((self.root / name).exists())
            self.assertTrue((Path(summary["previous_outputs"]) / name).exists())
        self.assertEqual(keep.read_text(), "private input")

    def test_conflicting_run_cannot_move_live_outputs(self):
        with current_run(self.root, "x", argparse.Namespace()):
            with self.assertRaisesRegex(RuntimeError, "lock"):
                with current_run(self.root, "x", argparse.Namespace()):
                    self.fail("concurrent use of the same output prefix")

    def test_native_flags_have_a_migration_error(self):
        for flags in [("--detect-sv",), ("--sv-mode", "typed-experimental"), ("--min-inv-size", "5000000")]:
            p = self.invoke(*flags, success=False)
            self.assertIn("--sv-caller-file", p.stderr)
            self.assertIn("removed", p.stderr)
        self.invoke("--sv-caller", "autokys", success=False)
        self.assertFalse((self.root / "p.sv_summary.tsv").exists())
