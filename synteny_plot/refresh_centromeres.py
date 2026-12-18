"""Update candidate centromeres or append feature BEDs to a cached plot without realignment."""

import argparse
import json
from pathlib import Path

from .centromere_output import load_and_report
from .cli import auto_margin_left_for_labels
from .config import DEFAULT_COLORS, deep_merge
from .feature_tracks import add_feature_bed_argument, load_feature_tracks
from .html_builder import build_html


def load_plot(path):
    names = {"GENOMES", "BLOCKS", "CONFIG", "INIT_TURNS", "SV_EVENTS"}
    payload = {}
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith("const "):
                continue
            declaration, sep, value = line.partition(" = ")
            name = declaration[6:]
            if sep and name in names:
                value = value.rstrip()
                payload[name] = json.loads(value[:-1] if value.endswith(";") else value)
                if len(payload) == len(names):
                    break
    missing = names.difference(payload)
    if missing:
        raise ValueError("Expected an AutoKyS standalone HTML with data for: " + ", ".join(sorted(missing)))
    return payload


def render_cached_plot(data, centromeres=None, feature_tracks=None) -> str:
    """Render load_plot() data. None preserves the cached layer; {} or [] clears it."""
    genomes, blocks, c = data["GENOMES"], data["BLOCKS"], data["CONFIG"]
    return build_html(
        genomes=genomes, blocks=blocks, init_turns=data["INIT_TURNS"], title=c["title"],
        width=c["width"], height=c["height"], row_ys=c["rowYs"], bar_height=c["barHeight"],
        margin_left=max(c["marginLeft"], auto_margin_left_for_labels([g["label"] for g in genomes])),
        margin_right=c["marginRight"], gap_ratio=c["gapRatio"], curvature=c["curvature"],
        link_opacity=c["linkOpacity"], min_line_width=c["minLineWidth"],
        max_line_width=c["maxLineWidth"], wide_ribbon_threshold=c.get("wideRibbonThreshold", 300),
        colors=deep_merge(DEFAULT_COLORS, c.get("colors", {})),
        dominant_chr_pair_keys=c.get("dominantChrPairKeys", []),
        centromeres=c.get("centromeres") if centromeres is None else centromeres,
        feature_tracks=c.get("featureTracks") if feature_tracks is None else feature_tracks,
        show_reverse_paf=c.get("showReversePaf", False),
        chromosome_order=c.get("chromosomeOrder","synteny"))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--html", required=True, type=Path, help="Existing standalone AutoKyS HTML")
    parser.add_argument("--centromeres", type=Path, help="EasyCen summary TSV (replaces cached candidates)")
    add_feature_bed_argument(parser)
    parser.add_argument("-o", "--output", required=True, type=Path, help="New HTML path")
    args = parser.parse_args(argv)
    if not (args.feature_bed or args.centromeres):
        parser.error("Supply --feature-bed or --centromeres")
    if args.output.exists() or args.html.resolve() == args.output.resolve():
        parser.error("Choose a new output path; the source HTML is not overwritten.")
    from .sv_visualization import embedded_bundle
    from .sv_import import attach_cached_imports
    evidence = embedded_bundle(args.html.read_text(encoding="utf-8"))
    data = load_plot(args.html)
    companions = []
    tracks = None
    if args.feature_bed:
        tracks = data["CONFIG"].get("featureTracks", []) + load_feature_tracks(args.feature_bed, data["GENOMES"])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    overlay = (load_and_report(args.centromeres, data["GENOMES"], data["BLOCKS"], args.output.with_suffix(""))
               if args.centromeres else None)
    if overlay and overlay["regions"]:
        from .region_companions import write_companions
        cached = (data["CONFIG"].get("centromeres") or {}).get("regions", [])
        by_coord = {(r["row"],r["chr"],r["start"],r["end"]): r for r in cached}
        for r in overlay["regions"]:
            previous = by_coord.get((r["row"],r["chr"],r["start"],r["end"]), {})
            if previous.get("sequenceProfile"):
                r["sequenceProfile"] = previous["sequenceProfile"]
        companions = [args.output.with_suffix(s) for s in (".regions.html", ".centromere.html")]
        write_companions(args.output, overlay, data["GENOMES"], data["BLOCKS"], data["INIT_TURNS"])
    args.output.write_text(render_cached_plot(data, overlay, tracks), encoding="utf-8")
    if evidence is not None:
        attach_cached_imports(args.output, evidence, companions)
    print(f"HTML: {args.output}")


if __name__ == "__main__":
    main()
