"""Command options and audit trail for assembly-coordinate candidates."""

import csv
import json
import sys
import time
from collections import Counter
from pathlib import Path

from . import __version__
from .sv import MAX_INVERSION_TERMINAL_OVERLAP, detect_all_sv, support_identity


def add_evidence_options(parser):
    parser.add_argument("--event-min-mapq", type=int, default=20,
                        help="Minimum event-anchor MAPQ (0..254; 255 is unavailable). Default: 20.")
    parser.add_argument("--event-min-flank-bp", type=int, default=None,
                        help="Minimum covered bp per outer/local inversion flank on both assemblies. Default: 100000, scaled to core size (floor 1000) for tightly bracketed local inversions.")
    parser.add_argument("--event-max-flank-gap", type=int, default=1_000_000,
                        help="Maximum inversion-flank gap in bp. Default: 1000000.")
    parser.add_argument("--event-max-terminal-overlap", type=int, default=MAX_INVERSION_TERMINAL_OVERLAP,
                        help="Maximum adjacent opposite-strand terminal overlap for an inversion (bp; also <=1%% of each anchor). Default: 50; 0 disables.")


def evidence_options(args):
    return dict(min_inv_size=args.min_inv_size, min_gap_size=args.min_gap_size,
                min_fusion_size=args.min_partner_coverage, min_mapq=args.event_min_mapq,
                min_flank_bp=args.event_min_flank_bp, max_flank_gap=args.event_max_flank_gap,
                max_terminal_overlap=args.event_max_terminal_overlap)


def call_and_report(blocks, displayed, args, prefix, scope, sources, expected_pairs=None, fasta_paths=None,
                    inversion_blocks=None):
    options = evidence_options(args)
    audit = {}
    events = detect_all_sv(blocks, audit=audit, fasta_paths=fasta_paths,
                           inversion_blocks=inversion_blocks, **options)
    from .display_policy import add_audit_display_status, apply_audit_to_blocks, project_record
    add_audit_display_status(audit)
    started = time.monotonic()
    print(f"[event audit] matching {len(audit.get('records', [])):,} observations to {len(blocks):,} blocks", file=sys.stderr, flush=True)
    apply_audit_to_blocks(blocks,audit)
    print(f"[event audit] matching completed in {time.monotonic() - started:.3f} s", file=sys.stderr, flush=True)
    Path(str(prefix)+".sv_display_policy.json").write_text(json.dumps([project_record(e.to_dict()) for e in events],indent=2)+"\n")
    input_counts = Counter(b["pair"] for b in blocks)
    pair_status = []
    for pair in expected_pairs or []:
        count = input_counts[pair["pair"]]
        pair_status.append(dict(pair, input_blocks=count,
                               status="evidence_supplied" if count else "not_assessable_no_anchors"))
        if not count:
            audit["records"].append(dict(pair, status="NOT_ASSESSED", check="input_scope",
                                         reason="no_input_anchors"))
    add_audit_display_status(audit)
    audit["counts"] = dict(Counter(r["status"] for r in audit["records"]))
    audit["reason_counts"] = dict(Counter(r["reason"] for r in audit["records"]))
    audit_path = Path(str(prefix) + ".sv_decisions.tsv")
    columns = ("status", "check", "reason", "pair", "upper", "lower", "event_id")
    with audit_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow((*columns, "details_json"))
        for row in audit["records"]:
            details = {k: v for k, v in row.items() if k not in columns}
            writer.writerow([row.get(k, "") for k in columns] + [json.dumps(details, separators=(",", ":"))])
    shown = {support_identity(b) for b in displayed}
    run = dict(schema="autokys.legacy_sv.v1",mode="legacy",method="retained_anchor_coordinate_patterns",version=__version__, scope=scope, coordinate_system="0-based half-open",
               sources=list(map(str, sources)), thresholds=audit["thresholds"],
               inversion_input_scope=("retained_final_all_blocks" if inversion_blocks is not None else scope),
               gap_sequence_sources=list(map(str, fasta_paths or ())),
               pair_status=pair_status,
               missing_evidence_policy="No input anchors is not evidence of absence of structural variation",
               input_blocks=len(blocks), displayed_blocks=len(displayed),
               candidate_count=len(events), candidates_by_type=dict(Counter(e.sv_type for e in events)),
               candidates_with_displayed_support=sum(any(support_identity(b) in shown for b in e.support_blocks) for e in events),
               decision_record_counts=audit["counts"], decision_reason_counts=audit["reason_counts"],
               decision_unit="records of checks; not independent variants, bases or tested negatives")
    Path(str(prefix) + ".sv_run.json").write_text(json.dumps(run, indent=2) + "\n", encoding="utf-8")
    return events
