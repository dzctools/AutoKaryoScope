"""Auditable imports, parser boundaries and same-prefix failure isolation."""

import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from synteny_plot.external_sv import CALLERS
from synteny_plot.sv_import import REQUIRED, load_files, merge_bundles, portable_bundle
from synteny_plot.sv_visualization import embedded_bundle

ROOT = Path(__file__).resolve().parents[1]
HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
ROW = "r\t5\tid\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=10;SVLEN=-5\n"


class Evidence(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.inventory = [[dict(seq_id=c, length=100)] for c in "rq"]

    def load(self, text, fmt="auto"):
        path = self.root / "calls"
        path.write_text(text)
        return load_files([path], ["A", "B"], self.inventory, fmt)

    def test_caller_conventions_share_field_validation(self):
        for fmt, expected in (("svim-asm-vcf", 5), ("mumandco-vcf", 4), ("vcf", 5)):
            with self.subTest(fmt=fmt):
                self.assertEqual(self.load(HEADER + ROW, fmt)["events"][0]["ref"]["start"], expected)
                for bad in (ROW.replace("PASS", "PASS;q10"), ROW.replace("END=", "END=6;END=")):
                    with self.assertRaisesRegex(ValueError, "calls:2: .*VCF"):
                        self.load(HEADER + bad, fmt)

    def test_incomplete_or_unknown_coordinates(self):
        with self.assertRaisesRegex(ValueError, "incomplete SyRI"):
            self.load("-\t-\t7\t.\t.\tq\t5\t10\tINV1\t-\tINV\n")
        with self.assertRaisesRegex(ValueError, "unknown remote"):
            self.load(HEADER + "r\t5\tx\tN\t<TRA>\t.\tPASS\tSVTYPE=TRA;CHR2=unknown\n")
        event = self.load(HEADER + "r\t5\tx\tN\t<TRA>\t.\tPASS\tSVTYPE=TRA;CHR2=r\n")["events"][0]
        self.assertIsNone(event["qry"])
        self.assertIsNone(event["evidence"]["remote_reference"]["pos_1based"])
        for pos in (1.2, True, "2_5"):
            data = json.dumps(dict(remote_reference=dict(chromosome="r", pos_1based=pos)))
            with self.assertRaisesRegex(ValueError, "integer"):
                self.load("\t".join(REQUIRED) + "\tnative_coordinates_json\n"
                          "A\tB\ttool\tTRA\ti\tr\t0\t4\t.\t.\t.\t" + data + "\n")

    def test_status_is_not_a_call_count_or_assay_result(self):
        cases = [("", "empty_input", 0, 0, 0),
                 ("r\t5\tid\tA\tC\t.\tPASS\t.\n", "no_importable_events", 1, 0, 0),
                 (ROW.replace("PASS", "low"), "all_hidden_by_status", 1, 1, 1),
                 ("r\t5\tid\tA\tAT,AG\t.\t.\t.\n", "events", 1, 2, 0)]
        for body, status, n, count, hidden in cases:
            with self.subTest(status=status):
                source = self.load(HEADER + body)["sources"][0]
                self.assertEqual((source["status"], source["input_records"], source["count"],
                                  source["hidden_by_status"]), (status, n, count, hidden))
        with self.assertRaises(ValueError):
            self.load("", "vcf")
        with self.assertRaises(ValueError):
            self.load(HEADER, "unknown-vcf")

    def test_source_hints_are_not_substring_labels(self):
        for hint, expected in [("Pavement", "vcf"), ("Sniffles2", "sniffles"),
                               ("Sniffles\n##source=Manta", "vcf")]:
            data = f"##source={hint}\n" + HEADER + ROW
            self.assertEqual(self.load(data)["events"][0]["caller"], expected)
            self.assertEqual(self.load(data, "pbsv-vcf")["events"][0]["caller"], "pbsv")

    def test_source_identity_through_merge(self):
        table = "reference\tquery\tformat\tpath\n"
        for name in ("one", "two"):
            sub = self.root / name
            sub.mkdir()
            (sub / "same.vcf").write_text(HEADER + ROW)
            table += f"A\tB\tvcf\t{name}/same.vcf\n"
        imported = self.load(table)
        self.assertEqual(imported["sources"][1]["source_table"]["line"], 3)
        self.assertEqual(imported["sources"][1]["source_table"]["sha256"],
                         hashlib.sha256(table.encode()).hexdigest())
        combined = merge_bundles(imported, self.load(HEADER + ROW))
        shared = portable_bundle(combined)
        self.assertNotIn(str(self.root), json.dumps(shared))
        self.assertNotIn("sha256", json.dumps(shared))
        self.assertEqual(len({e["id"] for e in shared["events"]}), 3)
        for i, (s, e) in enumerate(zip(shared["sources"], shared["events"])):
            self.assertEqual((s["index"], e["source"]["index"]), (i, i))
            self.assertEqual(combined["sources"][i]["sha256"],
                             hashlib.sha256((HEADER + ROW).encode()).hexdigest())

    def test_adapter_format_fixtures_only(self):
        # Minimal parser inputs, not executable or version compatibility tests.
        examples = {
            "syri-out": "r\t1\t10\t-\t-\tq\t10\t1\tINV1\t-\tINV\n",
            "assemblytics-bed": "#reference\tref_start\tref_stop\tID\tsize\ttype\nr\t5\t10\ti\t5\tDeletion\n",
            "smartie-sv-bed": "#target_name\ttarget_start_0\ttarget_end_0\tsv_type\tsv_len\nr\t5\t10\tdeletion\t5\n",
            "svmu-tsv": "REF_CHROM\tREF_START\tREF_END\tSV_TYPE\tID\tLEN\nr\t5\t10\tINV\ti\t5\n",
            "nucdiff-gff": "##gff-version 3\nr\tNucDiff\tdeletion\t6\t10\t.\t.\t.\tID=i;Name=deletion\n"
        }
        callers = []
        for caller in CALLERS:
            with self.subTest(caller=caller):
                fmt = next((f for f in examples if f.rsplit("-", 1)[0] == caller), caller + "-vcf")
                data = examples.get(fmt, HEADER + ROW)
                result = self.load(data, fmt)
                self.assertEqual(result["sources"][0]["input_records"], 1)
                event, = result["events"]
                self.assertEqual(event["caller"], caller)
                callers.append(event["caller"])
                if fmt.endswith(("-bed", "-tsv")):
                    header, body = data.splitlines()
                    with self.assertRaisesRegex(ValueError, "header"):
                        self.load(header + "\t" + header.split("\t")[1] + "\n" + body + "\t9\n", fmt)
        self.assertEqual(len(callers), 12)

    def test_no_stale_overlay_after_failure_or_disabled_run(self):
        cmd = [sys.executable, "-B", str(ROOT / "AutoKaryoScope.py"),
               "examples/A.fai", "examples/B.fai", "--pafs", "examples/AB.paf",
               "--prefix", "a", "-o", str(self.root)]
        html = self.root / "a.multi_synteny.html"
        sidecar = self.root / "a.imported_sv.json"

        def run(*args, expected="complete"):
            result = subprocess.run([*cmd, *args], cwd=ROOT, capture_output=True, text=True, timeout=45)
            self.assertEqual(result.returncode == 0, expected == "complete", result.stderr)
            report = json.loads((self.root / "a.run_manifest.json").read_text())
            self.assertEqual(report["status"], expected)
            return report

        report = run("--sv-caller-file", "examples/calls.vcf")
        inputs = report["sv"]["sources"]
        self.assertEqual(inputs[0]["sha256"], hashlib.sha256((ROOT / "examples/calls.vcf").read_bytes()).hexdigest())
        public = embedded_bundle(html.read_text())
        self.assertEqual(public, json.loads(sidecar.read_text()))
        self.assertNotIn(str(ROOT), json.dumps(public))
        self.assertEqual(public["sources"][0]["file"], "calls.vcf")
        bad = self.root / "bad.vcf"
        bad.write_text(HEADER + ROW.replace("PASS", "PASS;q10"))
        report = run("--sv-caller-file", str(bad), expected="failed")
        self.assertFalse(html.exists() or sidecar.exists())
        self.assertTrue((Path(report["previous_outputs"]) / html.name).is_file())
        self.assertEqual(run()["sv"]["status"], "disabled")
        self.assertFalse(sidecar.exists())
        self.assertIsNone(embedded_bundle(html.read_text()))

    def test_help_percent(self):
        for opt in ("--help", "--help-all"):
            raw = subprocess.check_output([sys.executable, "-B", str(ROOT / "AutoKaryoScope.py"), opt],
                                          cwd=ROOT, text=True, timeout=20)
            self.assertIn("95% retention", " ".join(raw.split()))
            self.assertNotIn("option_strings", raw)
