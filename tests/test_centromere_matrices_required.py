import tempfile
import unittest
from pathlib import Path
from unittest import mock

from synteny_plot import centromere_moddotplot as mod


class RequiredModDotPlotTests(unittest.TestCase):
    def _region(self):
        return dict(id="r1", species="Mouse", chr="chr6", start=0, end=40000)

    def test_missing_package_is_fatal(self):
        with mock.patch.object(mod.metadata, "version", side_effect=mod.metadata.PackageNotFoundError):
            with self.assertRaisesRegex(RuntimeError, "moddotplot==1.0.1"):
                mod.native_self_matrices(Path("/tmp/overview.html"), [self._region()], {})

    def test_wrong_package_version_is_fatal(self):
        with mock.patch.object(mod.metadata, "version", return_value="1.0.0"):
            with self.assertRaisesRegex(RuntimeError, "requires exactly 1.0.1"):
                mod.native_self_matrices(Path("/tmp/overview.html"), [self._region()], {})

    def test_missing_native_fasta_is_fatal(self):
        with mock.patch.object(mod.metadata, "version", return_value="1.0.1"), \
             mock.patch("synteny_plot.centromere_profiles.iter_native_sequences", return_value=[]):
            with self.assertRaisesRegex(ValueError, "source FASTA"):
                mod.native_self_matrices(Path("/tmp/overview.html"), [self._region()], {})

    def test_empty_or_cross_import_does_not_cover_self_candidate(self):
        region = self._region()
        cross = dict(status="complete", upperId="r1", lowerId="r2", cells=[{"i": 0, "j": 0}])
        kept, missing = mod.split_imported_matrices([cross], [region])
        self.assertEqual(kept, [cross])
        self.assertEqual(missing, [region])

    def test_stale_self_window_does_not_cover_candidate(self):
        region = self._region()
        stale = dict(status="complete", selfHalf="upper", upperId="r1", lowerId="r1",
                     upperWindow=[0, 100], lowerWindow=[0, 100], shape=[1, 1],
                     cells=[{"i": 0, "j": 0}])
        kept, missing = mod.split_imported_matrices([stale], [region])
        self.assertEqual(kept, [])
        self.assertEqual(missing, [region])

    def test_shard_only_self_does_not_bypass_native_run(self):
        region = self._region()
        shard_only = dict(status="complete", selfHalf="upper", upperId="r1", lowerId="r1",
                          upperWindow=[0, 40000], lowerWindow=[0, 40000], shape=[2, 2],
                          dataFile="centromere_data/r1.js")
        kept, missing = mod.split_imported_matrices([shard_only], [region])
        self.assertEqual(kept, [])
        self.assertEqual(missing, [region])

    def test_non_moddot_or_non_drawable_self_does_not_bypass(self):
        region = self._region()
        bad = dict(status="complete", selfHalf="upper", upperId="r1", lowerId="r1",
                   upperWindow=[0, 40000], lowerWindow=[0, 40000], shape=[2, 2],
                   method="repeat density", cells=[{"i": 0, "j": 0}], source={})
        kept, missing = mod.split_imported_matrices([bad], [region])
        self.assertEqual(kept, [])
        self.assertEqual(missing, [region])

    def test_each_candidate_gets_nonempty_matrix(self):
        region = self._region()
        sequence = b"ACGT" * 10000

        def fake_run(command, stdout, stderr):
            fasta = Path(command[command.index("-f") + 1])
            output = Path(command[command.index("-o") + 1])
            name = fasta.stem
            target = output / name
            target.mkdir()
            (target / (name + ".bedpe")).write_text(
                "#query_name\tquery_start\tquery_end\treference_name\t"
                "reference_start\treference_end\tperID_by_events\n"
                f"{name}\t1\t20000\t{name}\t1\t20000\t90\n"
                f"{name}\t1\t20000\t{name}\t20001\t40000\t90\n"
                f"{name}\t20001\t40000\t{name}\t20001\t40000\t90\n"
            )
            return mock.Mock(returncode=0)

        with tempfile.TemporaryDirectory() as tmp:
            overview = Path(tmp) / "overview.html"
            overview.write_text("")
            with mock.patch.object(mod.metadata, "version", return_value="1.0.1"), \
                 mock.patch("synteny_plot.centromere_profiles.iter_native_sequences",
                            return_value=[(region, Path(tmp) / "genome.fa", sequence)]), \
                 mock.patch.object(mod.subprocess, "run", side_effect=fake_run):
                matrices = mod.native_self_matrices(overview, [region], {"Mouse": "genome.fa"})
        self.assertEqual(len(matrices), 1)
        self.assertGreater(matrices[0]["counts"]["reported"], 0)
        self.assertEqual(matrices[0]["upperWindow"], [0, 40000])


if __name__ == "__main__":
    unittest.main()
