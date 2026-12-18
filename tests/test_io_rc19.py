"""Boundary regressions for output preservation, VCF imports and local atlas I/O."""
import json
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import sys
import unittest
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

from synteny_plot.cli import main
from synteny_plot.run_outputs import current_run
from synteny_plot.sv_import import load_files


class IO(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_inspection_never_truncates_config_or_alias(self):
        src = self.root / "输入 配置.json"
        text = '{"parameters":{"width":2500}}'
        src.write_text(text)
        alias = self.root / "alias"
        alias.hardlink_to(src)
        for option in ("--write-config-template", "--print-effective-config"):
            for dst in (src, alias):
                with patch.object(sys, "argv", ["AutoKaryoScope", "--config", str(src), option, str(dst)]):
                    with self.assertRaises(SystemExit) as exc:
                        main()
                    self.assertEqual(exc.exception.code, 2)
                    self.assertEqual(src.read_text(), text)

    def test_cli_input_overrides_legacy_json_alias(self):
        cfg = self.root / "config.json"
        cfg.write_text(json.dumps(dict(parameters=dict(genomes=["old1", "old2"], paf="old.paf"))))
        argv = ["AutoKaryoScope", "A.fa", "B.fa", "--config", str(cfg), "--pafs", "AB.paf",
                "--print-effective-config"]
        output = StringIO()
        with patch.object(sys, "argv", argv), redirect_stdout(output):
            main()
        settings = json.loads(output.getvalue())["parameters"]
        self.assertEqual(settings["positional_genomes"]["source"], "command_line")
        self.assertEqual(settings["pafs"]["value"], "AB.paf")
        self.assertIsNone(settings["genomes"]["value"])
        self.assertIsNone(settings["paf"]["value"])

    def test_archive_protects_comma_lists_and_nested_sources(self):
        target = self.root / "p.external_sv" / "align.paf"
        target.parent.mkdir()
        target.write_text("unchanged")
        table = self.root / "sources.tsv"
        table.write_text("reference\tquery\tformat\tpath\nA\tB\tvcf\tp.external_sv/align.paf\n")
        manifest = self.root / "region.json"
        manifest.write_text(json.dumps({"pairs": [{"paf": "p.external_sv/align.paf"}]}))
        for kw in (dict(pafs=f"AB.paf,{target}"), dict(region_manifest=str(manifest)),
                   dict(sv_caller_file=[str(table)])):
            with self.assertRaisesRegex(ValueError, "previous output"):
                with current_run(self.root, "p", SimpleNamespace(**kw)):
                    self.fail("input moved")
            self.assertEqual(target.read_text(), "unchanged")
            self.assertFalse((self.root / ".autokys-history").exists())

    def test_case_alias_on_host_volume(self):
        path = self.root / "P.filtered_blocks.tsv"
        path.write_text("input")
        def run():
            with current_run(self.root, "p", SimpleNamespace(pafs=str(path))):
                pass
        if (self.root / "p.filtered_blocks.tsv").exists():
            with self.assertRaisesRegex(ValueError, "previous output"):
                run()
        else:
            run()
        self.assertEqual(path.read_text(), "input")

    def test_diagnostics_follow_failed_output_archive(self):
        with self.assertRaises(RuntimeError) as exc:
            with current_run(self.root, "p", SimpleNamespace()):
                path = self.root / "p.external_sv/run-example/runs.json"
                path.parent.mkdir(parents=True)
                path.write_text("[]")
                raise RuntimeError(f"inspect {path}")
        m = json.loads((self.root/"p.run_manifest.json").read_text())
        archived = Path(m["failed_outputs"]) / "p.external_sv/run-example/runs.json"
        self.assertTrue(archived.is_file())
        self.assertIn(str(archived), m["error"])
        self.assertIn(str(archived), str(exc.exception))

    def test_invalid_and_valid_vcf_fields(self):
        p = self.root / "example.vcf"
        inventory = [[{"seq_id": name, "length": 1000}] for name in "ab"]
        def read(filt, info, alt="<DEL>"):
            p.write_text("##fileformat=VCFv4.5\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                         f"a\t100\te\tN\t{alt}\t.\t{filt}\t{info}\n")
            return load_files([p], ["A","B"], inventory)["events"][0]
        for filt in ("", "PASS;LowQual", "LowQual;LowQual", ".", "LowQual;.", "0"):
            if filt == ".":
                self.assertTrue(read(filt, "END=101")["defaultVisible"])
            else:
                with self.assertRaisesRegex(ValueError, "example.vcf:3: .*FILTER"):
                    read(filt, "END=101")
        for tag in ("END=101;END=999", "END=101;IMPRECISE=0;SVLEN=-2",
                    "END=101;SVLEN=-1;SVLEN=-2", "END=1_01"):
            with self.assertRaisesRegex(ValueError, "example.vcf:3: "):
                read("PASS", tag)
        self.assertIsNone(read("PASS", "END=101;IMPRECISE;SVLEN=-2")["sizeBp"])
        self.assertEqual(read("PASS", "END=101;SVLEN=-1")["sizeBp"], 1)
        self.assertEqual(read(".", "END=100;SVLEN=1", "<INS>")["ref"]["start"], 100)
        with self.assertRaisesRegex(ValueError, "INS END"):
            read(".", "END=900;SVLEN=1", "<INS>")

    def test_region_atlas_uses_species_and_supports_annotations(self):
        from synteny_plot.complex_atlas import assemble
        from synteny_plot.complex_atlas_view import render_atlas
        from synteny_plot.annotation_bundle import CATALOG_SLOT, _slot, render_imported_tracks
        examples = Path(__file__).resolve().parents[1] / "examples"
        inv = self.root / "inv.tsv"
        inv.write_text("species\taccession\tlength\trole\tmolecule\tchromosome\n" +
                       "".join(f"{x}\tchr{x}\t20000000\tassembled-molecule\tChromosome\t1\n" for x in "AB"))
        data = assemble(inv, [], [], [examples / "region.json"], self.root)
        self.assertEqual(len(data["links"]), 4)
        self.assertEqual(data["links"][0]["upperSpecies"], "A")
        page = render_imported_tracks(render_atlas(data))
        self.assertIn('class:"atlas-import"', page)
        self.assertEqual(_slot(page, CATALOG_SLOT)[0], data)
