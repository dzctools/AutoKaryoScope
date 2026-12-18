import tempfile
import unittest
from pathlib import Path

from synteny_plot.html_builder import build_html
from synteny_plot.sv_import import attach_imports
from synteny_plot.sv_visualization import attach_overview


def native_inv_block():
    return dict(pair=0, upper="chr1", lower="chr1", upperStart=10,
                upperEnd=20, lowerStart=30, lowerEnd=40, upperLen=1000,
                lowerLen=1000, strand="-", alnLen=10, alignmentId="a1",
                displayStatus="sv", assessmentStatus="CANDIDATE", svType="INV",
                displayType="INV", svEventIds=["runtime:EV000001"],
                svDisplayEvidence={"record":{"type":"INV", "status":"CANDIDATE",
                    "formal_call":False, "evidence":{"reason":"native_paf_strand_direct",
                    "source":"native_paf_strand_direct", "direction_basis":"raw_paf_column5",
                    "formal_call":False}},
                    "supportKey":[0,"chr1",10,20,"chr1",30,40,"-"]})


class MultiCallerViewerIntegration(unittest.TestCase):
    def test_build_and_attach_drops_stale_native_and_preserves_three_external_callers(self):
        block = native_inv_block()
        page = build_html(
            genomes=[{"label":"A", "records":[{"seq_id":"chr1", "length":1000}]},
                     {"label":"B", "records":[{"seq_id":"chr1", "length":1000}]}],
            blocks=[block], init_turns=[], title="integration", width=800, height=400,
            margin_left=20, margin_right=20, row_ys=[100,300], bar_height=20,
            gap_ratio=.02, curvature=.2, link_opacity=.5, min_line_width=1,
            max_line_width=5)
        imported = []
        for i, caller in enumerate(("syri", "svim-asm", "paftools")):
            imported.append(dict(id=f"ext{i}", pair=0, reference="A", query="B",
                caller=caller, nativeType="INV", type="INV", status="CANDIDATE",
                sizeBp=10, ref={"species":"A", "chr":"chr1", "start":10,
                    "end":20, "geometry":"interval"}, qry={"species":"B",
                    "chr":"chr1", "start":30, "end":40, "geometry":"interval"},
                imported=True, defaultVisible=True))
        bundle = dict(schemaVersion=1, coordinateSystem="0-based half-open",
                      events=imported, assessments=[], cases=[],
                      callers=[{"id":x} for x in ("syri", "svim-asm", "paftools")])
        with tempfile.TemporaryDirectory() as temp:
            html = Path(temp) / "integration.html"
            html.write_text(page, encoding="utf-8")
            transformed = attach_overview(page, draw_intervals=True, color_links=True)
            self.assertIn("callerRibbon", transformed)
            attach_imports(html, bundle, [block], [], labels=["A", "B"],
                           evidence_blocks=[block], companions=[])
            final = html.read_text(encoding="utf-8")
        self.assertIn("syri", final)
        self.assertIn("svim-asm", final)
        self.assertIn("paftools", final)
        # Never restore stale native SV assignments from a historical block.
        self.assertNotIn("nativePafDirect", final)
        self.assertNotIn("native_paf_strand_direct", final)
        self.assertNotIn("runtime:EV000001", final)
        self.assertNotIn("autokys-typed", final)


if __name__ == "__main__":
    unittest.main()
