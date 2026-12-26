"""Configuration validation before running a mapper or caller."""
import argparse
from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

from synteny_plot.asa import canonical_asa_method, METHODS
from synteny_plot.config import load_user_config, write_config_template
from synteny_plot.external_sv import add_caller_options
from synteny_plot.sv_import import add_import_options


class ConfigValidation(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "config.json"
        self.parser = argparse.ArgumentParser()
        self.parser.add_argument("--asa-method", type=canonical_asa_method, choices=METHODS)
        self.parser.add_argument("--genomes", nargs="+")
        self.parser.add_argument("--width", type=int, default=3500)
        self.parser.add_argument("--min-identity", type=float, default=.9)
        self.parser.add_argument("--force", action="store_true")
        add_caller_options(self.parser)
        add_import_options(self.parser)

    def load(self, data):
        self.path.write_text(data if isinstance(data, str) else json.dumps(data))
        return load_user_config(self.path, parser=self.parser)

    def test_template_preserves_constrained_admission(self):
        from synteny_plot.cli import main
        write_config_template(self.path)
        self.assertNotIn("min_block", load_user_config(self.path)["parameters"])
        with patch.object(sys, "argv", ["AutoKaryoScope", "--config", str(self.path),
                                       "--asa-method", "synteny-constrained", "--print-effective-config"]):
            output = StringIO()
            with redirect_stdout(output):
                main()
        settings = json.loads(output.getvalue())["parameters"]
        self.assertEqual(settings["min_block"]["value"], 50000)
        self.assertEqual(settings["min_block"]["status"], "default_diagnostic_only")
        self.assertFalse(settings["min_block"]["active"])
        for key in ("clean_weak_pairs", "final_noise_filter", "partner_cap_mode",
                    "max_partners_per_chr", "optimizer_rounds", "min_pair_blocks",
                    "sv_caller", "sv_caller_file", "sv_caller_file_format"):
            self.assertFalse(settings[key]["active"], key)
        self.assertTrue(settings["asa_retention"]["active"])

    def test_aliases_normalize_and_allow_actual_arrays(self):
        for key in ("params", "parameters", "defaults"):
            result = self.load({key: {"asa_method": "full", "sv_caller": ["syri", "paftools"],
                                     "genomes": ["a.fa", "b.fa"], "force": False,
                                     "min_identity": 1}})["parameters"]
            self.assertEqual(result["asa_method"], "information-constrained")
            self.assertEqual(result["sv_caller"], ["syri", "paftools"])

    def test_duplicate_keys_and_malformed_sections(self):
        for data in ('{"parameters":{"width":1,"width":2}}', '{"params":{},"defaults":{}}',
                     {"colors": []}, {"parameters": []}, {"advanced": None},
                     {"colors": {"chromosome_color_palette": "red"}}, {"paramters": {}},
                     '{"parameters":{"min_identity":1e999}}'):
            with self.subTest(data=data), self.assertRaises(ValueError):
                self.load(data)

    def test_bad_types_and_choices(self):
        for key, value in (("width", False), ("width", 4.5), ("force", "false"),
                           ("width", None), ("min_identity", "1"), ("min_identity", float("nan")),
                           ("genomes", "genome.fa"), ("genomes", []), ("sv_caller", "syri"),
                           ("sv_caller", ["bad"]), ("sv_caller_file", [1]),
                           ("sv_caller_file_format", "bad"), ("asa_method", "unknown")):
            with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                self.load({"parameters": {key: value}})

    def test_legacy_diagnostic(self):
        for key, value in (("detect_sv", False), ("sv_mode", "legacy"), ("min_inv_size", 50),
                           ("event_input", "retained"), ("typed_min_event_size", 20),
                           ("sv_caller", ["syri", "autokys"]), ("sv_caller_file_format", "autokys-summary")):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, "Native SV.*sv_caller_file"):
                self.load({"parameters": {key: value}})

    def test_cli_overrides_caller_list_and_uses_explicit_floor(self):
        from synteny_plot.cli import main
        self.path.write_text(json.dumps({"parameters": {"min_block": 1234, "sv_caller": ["syri"]}}))
        with patch.object(sys, "argv", ["AutoKaryoScope", "--config", str(self.path), "--asa-method",
                                       "synteny-constrained", "--sv-caller", "paftools", "--print-effective-config"]):
            output = StringIO()
            with redirect_stdout(output):
                main()
        settings = json.loads(output.getvalue())["parameters"]
        self.assertEqual(settings["min_block"]["status"], "explicit_admission_floor")
        self.assertEqual(settings["sv_caller"]["value"], ["paftools"])
