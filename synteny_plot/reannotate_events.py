"""Recompute candidate labels on exactly the blocks in an existing HTML."""

import argparse
from pathlib import Path

from .refresh_centromeres import load_plot, render_cached_plot
from .reports import write_blocks_tsv, write_sv_summary_tsv
from .sv import annotate_blocks_with_sv_events
from .event_run import add_evidence_options, call_and_report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--html", required=True, type=Path)
    parser.add_argument("-o", "--output", required=True, type=Path, help="New HTML path")
    parser.add_argument("--min-inv-size", type=int, default=50)
    parser.add_argument("--min-gap-size", type=int, default=1000000)
    parser.add_argument("--min-partner-coverage", type=int, default=1000000)
    add_evidence_options(parser)
    args = parser.parse_args(argv)
    if min(args.min_inv_size, args.min_gap_size, args.min_partner_coverage) <= 0:
        parser.error("Event size and coverage thresholds must be positive.")
    event_path = args.output.with_suffix(".sv_summary.tsv")
    blocks_path = args.output.with_suffix(".filtered_blocks.tsv")
    if any(path.exists() for path in (args.output, event_path, blocks_path,
            args.output.with_suffix(".sv_decisions.tsv"), args.output.with_suffix(".sv_run.json"))):
        parser.error("Choose a fresh output prefix to preserve previous results.")
    data = load_plot(args.html)
    blocks = data["BLOCKS"]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    events = call_and_report(blocks, blocks, args, args.output.with_suffix(""),
                             "cached_html_blocks_only_original_filtering_unknown", [args.html])
    data["BLOCKS"] = annotate_blocks_with_sv_events(blocks, events)
    data["SV_EVENTS"] = [event.to_dict() for event in events]
    data["CONFIG"]["showSvControls"] = True
    html = render_cached_plot(data)
    args.output.write_text(html, encoding="utf-8")
    write_sv_summary_tsv(events, event_path)
    write_blocks_tsv(data["BLOCKS"], blocks_path)
    print(f"{len(blocks)} retained blocks; {len(events)} candidate records; {args.output}")


if __name__ == "__main__":
    main()
