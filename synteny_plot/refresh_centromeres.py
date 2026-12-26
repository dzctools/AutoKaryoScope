"""Update candidate centromeres or append feature BEDs to a cached plot without realignment."""

import argparse
import base64
import gzip
import sys
import zlib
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
        drawing_summary=c.get("drawingSummary"),
        chromosome_order=c.get("chromosomeOrder","synteny"))


def _inline_matrix(directory, matrix):
    """Decode an AutoKyS sidecar as data only. Never execute a script."""
    name = matrix.get("dataFile")
    if name is None:
        return matrix
    path = directory / name
    if not path.resolve().is_relative_to(directory.resolve()):
        raise ValueError(f"Matrix sidecar outside input: {name}")
    lines = path.read_text(encoding="utf-8").splitlines()
    prefix = "window.AutoKySMatrixData[" + json.dumps(matrix["id"]) + "]="
    if len(lines) != 2 or not lines[1].startswith(prefix) or not lines[1].endswith(";"):
        raise ValueError(f"Wrong or unsupported matrix sidecar: {name}")
    packed = json.loads(lines[1][len(prefix):-1])
    if packed["encoding"] != "gzip-base64":
        raise ValueError(f"Unsupported matrix encoding: {name}")
    payload = json.loads(gzip.decompress(base64.b64decode(packed["payload"], validate=True)))
    result = dict(matrix, cells=payload["cells"])
    del result["dataFile"]
    return result


def _cached_matrices(page, data, overlay):
    from .annotation_bundle import _slot
    from .centromere_detail_view import render_detail
    from .matrix_provenance import validate_matrix_provenance

    old = data["CONFIG"].get("centromeres") or {}
    name = old.get("detailPage")
    if not name:
        return []
    if Path(name).name != name or not name.endswith(".html"):
        raise ValueError("Expected a sibling centromere detail page")
    detail, _ = _slot((page.parent / name).read_text(encoding="utf-8"),
                      r'<script type="application/json" id="payload">([^<]+)</script>')
    if detail.get("overviewHref") != page.name or detail.get("complexHref") != old.get("complexPage"):
        raise ValueError("Centromere detail page does not belong to this overview")
    render_detail(detail)
    if any(c.get("detailFile") for c in detail["candidates"]):
        raise ValueError("Use centromere-atlas to refresh a sharded candidate bundle")
    lengths = {g["label"]: {r["seq_id"]: r["length"] for r in g["records"]} for g in data["GENOMES"]}
    def identities(regions):
        return {r["id"]: (data["GENOMES"][r["row"]]["label"], r["chr"], r["start"], r["end"])
                for r in regions}
    before, after = identities(old["regions"]), identities(overlay["regions"])
    candidates = {c["id"]: c for c in detail["candidates"]}
    kept, excluded = [], []
    for matrix in detail["matrices"]:
        try:
            for side in ("upper", "lower"):
                cid = matrix[side + "Id"]
                c = candidates[cid]
                locus = (c["species"], c["chr"], c["start"], c["end"])
                if before.get(cid) != locus or after.get(cid) != locus:
                    raise ValueError(f"{cid} removed, renamed or changed coordinates")
            matrix = _inline_matrix(page.parent, matrix)
            validate_matrix_provenance(matrix, candidates, lengths)
            if not isinstance(matrix.get("cells"), list):
                raise ValueError("Cached matrix has no cell list")
            if matrix["upperId"] == matrix["lowerId"]:
                a, b = matrix["upperWindow"]
                if (matrix["upperWindow"] != matrix["lowerWindow"] or not matrix["cells"]
                        or not a <= c["start"] < c["end"] <= b):
                    raise ValueError("Cached self matrix does not cover the candidate")
            render_detail(dict(schemaVersion=1, candidates=[candidates[k] for k in
                               dict.fromkeys((matrix["upperId"], matrix["lowerId"]))], matrices=[matrix]))
            kept.append(matrix)
        except (OSError, KeyError, ValueError, TypeError, EOFError, zlib.error) as error:
            excluded.append(dict(id=matrix["id"], reason=str(error)))
            print(f"[refresh] Excluded matrix {matrix['id']}: {error}", file=sys.stderr)
    overlay["matrixRefresh"] = dict(reused=[m["id"] for m in kept], excluded=excluded)
    return kept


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
    cached_layer = data["CONFIG"].get("centromeres") or {}
    if args.centromeres or cached_layer.get("detailPage") or cached_layer.get("complexPage"):
        for suffix in (".regions.html", ".centromere.html", ".centromere_regions.tsv",
                       ".centromere_links.tsv", ".centromere_summary.json"):
            other = args.output.with_suffix(suffix)
            if other.exists() or other.is_symlink():
                parser.error(f"Choose a fresh output prefix; existing companion: {other}")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    overlay = (load_and_report(args.centromeres, data["GENOMES"], data["BLOCKS"], args.output.with_suffix(""))
               if args.centromeres else None)
    if overlay is None and (cached_layer.get("detailPage") or cached_layer.get("complexPage")):
        overlay = dict(cached_layer)
    if overlay and overlay["regions"]:
        from .region_companions import write_companions
        cached = (data["CONFIG"].get("centromeres") or {}).get("regions", [])
        by_coord = {(r["row"],r["chr"],r["start"],r["end"]): r for r in cached}
        for r in overlay["regions"]:
            previous = by_coord.get((r["row"],r["chr"],r["start"],r["end"]), {})
            if previous.get("sequenceProfile"):
                r["sequenceProfile"] = previous["sequenceProfile"]
        companions = [args.output.with_suffix(s) for s in (".regions.html", ".centromere.html")]
        try:
            matrices = _cached_matrices(args.html, data, overlay)
            write_companions(args.output, overlay, data["GENOMES"], data["BLOCKS"], data["INIT_TURNS"], matrices)
        except (ValueError, OSError, TypeError, KeyError) as exc:
            parser.error(f"Cannot verify cached centromere data: {exc}")
    args.output.write_text(render_cached_plot(data, overlay, tracks), encoding="utf-8")
    if evidence is not None:
        attach_cached_imports(args.output, evidence, companions)
    print(f"HTML: {args.output}")


if __name__ == "__main__":
    main()
