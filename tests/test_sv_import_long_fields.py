import csv
import tempfile
import unittest
from pathlib import Path

from synteny_plot.sv_import import CSV_FIELD_LIMIT, REQUIRED, _table


class LongEvidenceImport(unittest.TestCase):
    def test_long_native_evidence_roundtrips_without_truncation(self):
        long_value = "ACGT" * 60_000  # 240,000 chars, above csv's 131,072 default
        row = dict((key, "x") for key in REQUIRED)
        row.update(reference="ref", query="qry", caller="cached-caller", native_type="INV",
                   ref_start="1", ref_end="2", query_start="3", query_end="4",
                   native_coordinates_json=long_value)
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "normalizedcalls.tsv"
            with path.open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=list(row), delimiter="\t")
                writer.writeheader(); writer.writerow(row)
            line, loaded = next(_table(path, REQUIRED))
        self.assertEqual(line, 2)
        self.assertEqual(loaded["native_coordinates_json"], long_value)
        self.assertGreater(CSV_FIELD_LIMIT, 131_072)


if __name__ == "__main__":
    unittest.main()
