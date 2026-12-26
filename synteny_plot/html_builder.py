# -*- coding: utf-8 -*-
"""HTML assembly from genomes, blocks, turns, and display configuration."""

import json
import re
from html import escape

from .html_template import HTML_TEMPLATE
from .chrom_picker import add_chrom_picker
from .utils import natural_key

def build_html(genomes, blocks, init_turns,
               title,
               width, height,
               margin_left, margin_right,
               row_ys,
               bar_height,
               gap_ratio,
               curvature,
               link_opacity,
               min_line_width,
               max_line_width,
               wide_ribbon_threshold=300,
               colors=None,
               dominant_chr_pair_keys=None,
               centromeres=None,
               feature_tracks=None,
               chromosome_order="synteny", show_reverse_paf=False, drawing_summary=None):
    # Historical HTML can contain native event annotations. Reuse coordinates only.
    blocks = [{k:v for k,v in b.items() if not k.startswith(("sv", "assessment", "displayStatus", "displayType"))}
              for b in blocks]
    all_chr = sorted({r["seq_id"] for g in genomes for r in g["records"]}, key=natural_key)
    datalist = "\n".join(f'<option value="{escape(x)}"></option>' for x in all_chr)

    row_options = "\n".join(
        f'<option value="{i}">{i}: {escape(g["label"])}</option>'
        for i, g in enumerate(genomes)
    )

    config = {
        "title": title,
        "width": width,
        "height": height,
        "marginLeft": margin_left,
        "marginRight": margin_right,
        "rowYs": row_ys,
        "barHeight": bar_height,
        "gapRatio": gap_ratio,
        "curvature": curvature,
        "linkOpacity": link_opacity,
        "minLineWidth": min_line_width,
        "maxLineWidth": max_line_width,
        "wideRibbonThreshold": int(wide_ribbon_threshold),
        "dominantChrPairKeys": [list(x) for x in sorted(dominant_chr_pair_keys or [],
                                    key=lambda key: (int(key[0]), natural_key(key[1]), natural_key(key[2])))],
        "colors": colors or {},
        "chromosomeOrder": chromosome_order,
    }
    if show_reverse_paf:
        config["showReversePaf"] = True
    if drawing_summary is not None:
        config["drawingSummary"] = drawing_summary
    if centromeres is not None:
        config["centromeres"] = centromeres
    if feature_tracks is not None:
        config["featureTracks"] = feature_tracks
    def script_json(value):
        # HTML parses script end tags before JavaScript parses string literals.
        raw = json.dumps(value, ensure_ascii=False, separators=(",", ":"))
        return raw.replace("<", "\\u003c").replace("\u2028", "\\u2028").replace("\u2029", "\\u2029")

    parts = {
        "__TITLE__": escape(title),
        "__ROW_OPTIONS__": row_options,
        "__DATALIST__": datalist,
        "__GENOMES__": script_json(genomes),
        "__BLOCKS__": script_json(blocks),
        "__INIT_TURNS__": script_json([sorted(x) for x in init_turns]),
        "__CONFIG__": script_json(config),
        "__SV_EVENTS__": "[]",
    }
    # Only substitute template slots, never placeholder-like text inside user data.
    return add_chrom_picker(re.sub("|".join(parts), lambda match: parts[match[0]], HTML_TEMPLATE))
