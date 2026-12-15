"""Small dependency-free rc12 GitHub-detector regression checks."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from synteny_plot.display_policy import project_block, project_record
from synteny_plot.html_builder import build_html
from synteny_plot.sv import (annotate_blocks_with_sv_events, detect_all_sv,
                             unplotted_inversion_links)


def block(i, strand, span=200_000):
    start = i * 300_000
    return dict(pair=0, upper="chr1", lower="chr1", upperLen=6_000_000,
                lowerLen=6_000_000, upperStart=start, upperEnd=start + span,
                lowerStart=start, lowerEnd=start + span, strand=strand,
                alnLen=span, mapq=60, pafType="P", alignmentId=i)


def run():
    common = dict(min_gap_size=999_999_999, min_fusion_size=999_999_999)
    # Five reverse blocks against a plus majority: historical GitHub INV.
    blocks = [block(i, "+" if i < 6 or i >= 11 else "-") for i in range(13)]
    events = detect_all_sv(blocks, min_flank_bp=1_000, min_inv_size=50, **common)
    assert [(e.sv_type, len(e.support_blocks)) for e in events] == [("INV", 5)]
    assert events[0].evidence["source"] == "github_direction_vote"

    # A short reverse run remains visible as a candidate FRAG_INV.
    short = [block(0, "+", 50_000), block(1, "-", 50_000),
             block(2, "-", 50_000), block(3, "+", 50_000),
             block(4, "+", 50_000), block(5, "+", 50_000),
             block(6, "+", 50_000)]
    events = detect_all_sv(short, min_inv_size=1_000_000, min_flank_bp=1_000_000, **common)
    assert len(events) == 1 and events[0].sv_type == "FRAG_INV"
    projected = project_record(events[0].to_dict())
    assert projected["displayStatus"] == "sv"
    assert projected["evidence"]["source"] == "github_direction_vote"

    # The GitHub detector intentionally preserves duplicate records; adding a
    # fifth reverse record therefore changes the old 4-block fragment into a
    # five-block/1-Mb INV, rather than applying rc11's duplicate suppression.
    four = [block(i, "+" if i < 6 else "-") for i in range(10)]
    four = four[:6] + [block(6, "-"), block(7, "-"), block(8, "-"), block(9, "-")]
    duplicate = dict(four[6])
    duplicate["alignmentId"] = 999
    unique_event = detect_all_sv(four, min_inv_size=1_000_000, min_flank_bp=1_000_000, **common)
    duplicate_event = detect_all_sv(four + [duplicate], min_inv_size=1_000_000,
                                    min_flank_bp=1_000_000, **common)
    assert [e.sv_type for e in unique_event] == ["FRAG_INV"]
    assert [(e.sv_type, len(e.support_blocks)) for e in duplicate_event] == [("INV", 5)]

    # FRAG evidence survives block projection and enters generated HTML config.
    annotated = annotate_blocks_with_sv_events(short, events)
    assert any(project_block(b, [events[0].to_dict()])["displayStatus"] == "sv" for b in annotated)
    extra = unplotted_inversion_links(events, annotated[:1])
    html = build_html(
        genomes=[{"label": "upper", "records": [{"seq_id": "chr1", "length": 6_000_000}]},
                 {"label": "lower", "records": [{"seq_id": "chr1", "length": 6_000_000}]}],
        blocks=annotated, init_turns=[], title="regression", width=800, height=400,
        margin_left=20, margin_right=20, row_ys=[100, 300], bar_height=20,
        gap_ratio=0.02, curvature=0.2, link_opacity=0.5, min_line_width=1,
        max_line_width=5, sv_events=events, inversion_links=extra)
    assert '"inversionEvidenceLinks"' in html and "FRAG_INV" in html

    # A chromosome-wide reverse orientation is the backbone, not an INV.
    assert not detect_all_sv([block(i, "-") for i in range(8)], **common)

    # The direct GitHub detector is the sole inversion source; no strict merge
    # or duplicate inversion event is emitted.
    assert len(detect_all_sv(blocks, min_flank_bp=1_000, min_inv_size=50, **common)) == 1


if __name__ == "__main__":
    run()
    print("rc11 SV regression: PASS")
