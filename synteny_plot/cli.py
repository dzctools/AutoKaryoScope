# -*- coding: utf-8 -*-
"""Command-line entry point and end-to-end workflow orchestration."""

import argparse
import hashlib
import json
import shutil
from .centromere_output import load_and_report
from .feature_tracks import add_feature_bed_argument, load_feature_tracks
import sys
import unicodedata
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from .autotune import auto_tune_paf_filters
from .asa import (METHODS, SYNTENY_GUIDED, RETENTION_METHODS, canonical_asa_method,
                  run_asa, information_metrics, ensure_alignment_ids, _retention, _stage)
from .config import load_user_config, write_config_template
from .fasta import auto_min_chr_len_for_records, filter_records_by_length, is_fasta_input, read_fasta_records
from .filters import (
    adjacent_pair_coverage,
    apply_filter_params,
    chr_block_count_rows,
    clone_args_with_target,
    filter_blocks_by_dominant_chr_pairs_with_report,
    filter_blocks_by_pair_aln,
    filter_blocks_by_pair_count,
    filter_blocks_basic,
    interval_union_length,
    filter_dominant_chr_pairs_by_fill_with_rescue,
    filter_final_chr_pair_noise_by_count,
    filter_non_dominant_noise_by_dominant_pairs,
    keep_top_blocks_by_max_bottom,
    prune_chr_partners_by_block_count,
    limit_blocks,
    limit_blocks_balanced_by_pair,
    limit_blocks_per_adjacent_pair,
)
from .html_builder import build_html
from ._v9_layout_mask import detect_all_sv as _v9_layout_events
from .sv import annotate_blocks_with_sv_events
from .event_run import add_evidence_options, call_and_report
from .external_sv import add_caller_options, prepare_callers, run_external_callers
from .ordering import choose_order, choose_synteny_orders, parse_turn_spec_multi
from .paf import parse_paf_for_pair, run_minimap2, iter_paf_records, paf_role_matches
from .reports import (
    write_auto_tune_report,
    write_optimizer_selected_steps_tsv,
    write_optimizer_trace_pdf,
    write_blocks_tsv,
    write_chr_pair_count_tsv,
    write_chr_pair_dominance_tsv,
    write_chromosome_correspondence_tsv,
    write_dominant_chr_pair_init_tsv,
    write_dropped_chr_pair_tsv,
    write_final_noise_filter_report,
    write_preset_selection_report,
    write_partner_pruning_report,
    write_dropped_partner_blocks_tsv,
    write_chr_block_counts_tsv,
    write_sv_summary_tsv,
)
from .utils import label_from_path, safe_name, split_csv


def display_label_width(label):
    width = 0
    for ch in str(label):
        width += 2 if unicodedata.east_asian_width(ch) in {"F", "W"} else 1
    return width


def auto_margin_left_for_labels(labels, minimum=220):
    longest = max((display_label_width(x) for x in labels), default=0)
    # Row labels are drawn as 60px bold italic text. Keep enough space even when the
    # user supplies a small --margin-left, otherwise long species names are
    # clipped by the SVG viewBox.
    return max(minimum, int(longest * 36 + 150))


def preset_coverage_metrics(blocks, upper_records, lower_records):
    """Rank presets against the same selected chromosome inventory, including zeros."""
    spans = {}
    for block in blocks:
        for side in ("upper", "lower"):
            spans.setdefault((side, block[side]), []).append((block[side + "Start"], block[side + "End"]))
    values = []
    for side, records in (("upper", upper_records), ("lower", lower_records)):
        for record in records:
            length = record["length"]
            values.append(interval_union_length(spans.get((side, record["seq_id"]), []), length) / max(1, length))
    return dict(mean_union_fill=sum(values) / max(1, len(values)),
                matched_chromosome_fraction=sum(x > 0 for x in values) / max(1, len(values)),
                total_chromosomes=len(values))


def _invert_strand(strand):
    return "-" if str(strand) == "+" else "+"


def auto_turn_bottom_chromosomes_for_syn_orientation(blocks,
                                                     init_turns,
                                                     dominant_chr_pair_keys,
                                                     labels,
                                                     syn_fraction_threshold=0.50,
                                                     reverse_fraction_threshold=0.50,
                                                     excluded_block_ids=None):
    """
    Auto-correct display orientation for dominant chromosome pairs.

    If most aligned length in a dominant chromosome pair is still SYN but it is
    displayed as reverse after current turns are applied, the lower chromosome is
    toggled. This is a display-only correction: PAF blocks and SV calls are not
    changed.
    """
    turns = [set(x) for x in init_turns]
    dominant = {
        (int(k[0]), str(k[1]), str(k[2]))
        for k in (dominant_chr_pair_keys or [])
    }
    if not dominant or len(turns) < 2:
        return turns, []

    actions = []
    for pair in range(len(turns) - 1):
        stats = {}
        for block in blocks:
            if int(block.get("pair", -1)) != pair:
                continue
            upper = str(block.get("upper", ""))
            lower = str(block.get("lower", ""))
            if (pair, upper, lower) not in dominant:
                continue

            aln_len = int(block.get("alnLen", 0) or 0)
            if aln_len <= 0:
                aln_len = max(
                    1,
                    abs(int(block.get("upperEnd", 0) or 0) - int(block.get("upperStart", 0) or 0)),
                    abs(int(block.get("lowerEnd", 0) or 0) - int(block.get("lowerStart", 0) or 0)),
                )

            key = lower
            item = stats.setdefault(key, {"total": 0, "syn": 0, "syn_reverse": 0})
            item["total"] += aln_len

            if excluded_block_ids is not None:
                is_syn = id(block) not in excluded_block_ids
            else:
                is_syn = str(block.get("svType", "SYN") or "SYN").upper() == "SYN"
            if not is_syn:
                continue

            item["syn"] += aln_len
            visual = str(block.get("strand", "+") or "+")
            upper_rev = upper in turns[pair]
            lower_rev = lower in turns[pair + 1]
            if upper_rev != lower_rev:
                visual = _invert_strand(visual)
            if visual == "-":
                item["syn_reverse"] += aln_len

        for lower, item in sorted(stats.items()):
            total = item["total"]
            syn = item["syn"]
            if total <= 0 or syn <= 0:
                continue
            syn_fraction = syn / total
            reverse_fraction = item["syn_reverse"] / syn
            if syn_fraction >= syn_fraction_threshold and reverse_fraction >= reverse_fraction_threshold:
                if lower in turns[pair + 1]:
                    turns[pair + 1].remove(lower)
                    action = "unturn"
                else:
                    turns[pair + 1].add(lower)
                    action = "turn"
                actions.append({
                    "row": pair + 1,
                    "label": labels[pair + 1] if pair + 1 < len(labels) else str(pair + 1),
                    "chr": lower,
                    "action": action,
                    "syn_fraction": syn_fraction,
                    "reverse_fraction": reverse_fraction,
                })

    return turns, actions


def process_adjacent_pair(
    i,
    genome_paths,
    labels,
    records_kept,
    args,
    outdir,
    prefix,
    preset_candidates_base,
    pair_target_blocks,
    use_existing_paf,
    fixed_paf_files,
    threads_per_pair,
    genome_records=None,
):
    pair_label = f"{labels[i]}_vs_{labels[i + 1]}"
    pair_results = []
    preset_results = []
    initial_chr_block_count_rows = []

    print(f"[adjacent pair try] pair={i} {labels[i]} vs {labels[i + 1]}", file=sys.stderr)

    for preset_now in preset_candidates_base:
        print(f"[preset try] pair={i} preset={preset_now}", file=sys.stderr)

        if use_existing_paf:
            paf_file = Path(fixed_paf_files[i])
            if not paf_file.exists():
                raise FileNotFoundError(f"PAF not found: {paf_file}")
            print(f"[use existing PAF] pair {i}: {paf_file}", file=sys.stderr)
        else:
            # Preset must be part of the filename. Otherwise asm10/asm20 can accidentally reuse asm5 PAF.
            paf_file = outdir / (
                f"{prefix}.pair{i}_"
                f"{safe_name(labels[i])}_vs_{safe_name(labels[i + 1])}."
                f"{preset_now}.paf"
            )
            run_minimap2(
                target_fa=genome_paths[i],
                query_fa=genome_paths[i + 1],
                paf_out=paf_file,
                minimap2=args.minimap2,
                threads=threads_per_pair,
                preset=preset_now,
                force=args.force,
            )

        upper_ids = [r["seq_id"] for r in records_kept[i]]
        lower_ids = [r["seq_id"] for r in records_kept[i + 1]]

        input_records = genome_records if genome_records is not None else records_kept
        validation = dict(pair=i, preset=preset_now, paf=str(paf_file))
        try:
            pair_raw_blocks = parse_paf_for_pair(
                paf_file=paf_file, upper_ids=upper_ids, lower_ids=lower_ids,
                pair_index=i, upper_label=labels[i], lower_label=labels[i + 1],
                min_block=0, min_mapq=0, min_identity=0.0,
                upper_lengths={r["seq_id"]: r["length"] for r in input_records[i]},
                lower_lengths={r["seq_id"]: r["length"] for r in input_records[i + 1]},
                audit=validation,
                retain_inv_cigar=getattr(args, "detect_sv", False) and getattr(args, "sv_mode", None) == "legacy",
                retain_asa_geometry=getattr(args, "asa_method", SYNTENY_GUIDED) != SYNTENY_GUIDED,
            )
            digest = hashlib.sha256()
            with paf_file.open("rb") as handle:
                for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                    digest.update(chunk)
            validation["paf_sha256"] = digest.hexdigest()
        finally:
            audit_path = outdir / f"{prefix}.pair{i}.{safe_name(preset_now)}.paf_validation.json"
            audit_path.write_text(json.dumps(validation, indent=2) + "\n")

        # The ASA entry is already restricted to selected chromosomes. Audit every
        # valid source record separately so display-scope exclusions remain visible.
        entered_by_line = {b["pafLine"]: b["alignmentId"] for b in pair_raw_blocks}
        upper_lengths = {r["seq_id"]: r["length"] for r in input_records[i]}
        lower_lengths = {r["seq_id"]: r["length"] for r in input_records[i + 1]}
        pre_records = []
        for line_number, row in iter_paf_records(paf_file):
            source_id = f"p{i}:sha256:{validation['paf_sha256']}:l{line_number}"
            entered = line_number in entered_by_line
            normal, _ = paf_role_matches(row, upper_lengths, lower_lengths)
            upper_axis, lower_axis = ("t", "q") if normal else ("q", "t")
            pre_records.append(dict(
                alignmentId=entered_by_line.get(line_number, source_id), sourceRecordId=source_id,
                pafLine=line_number, status="kept" if entered else "deleted",
                reason="entered_asa_selected_chromosomes" if entered else "excluded_chromosome",
                pair=i, upper=row[upper_axis + "name"], lower=row[lower_axis + "name"],
                upperStart=row[upper_axis + "start"], upperEnd=row[upper_axis + "end"],
                lowerStart=row[lower_axis + "start"], lowerEnd=row[lower_axis + "end"],
                query=row["qname"], queryStart=row["qstart"], queryEnd=row["qend"], queryLength=row["qlen"],
                target=row["tname"], targetStart=row["tstart"], targetEnd=row["tend"], targetLength=row["tlen"],
                strand=row["strand"], alignmentLength=row["alnlen"], matchingBases=row["nmatch"], mapq=row["mapq"]))
        if (len(pre_records) != validation["input_records"]
                or sum(record["status"] == "kept" for record in pre_records) != len(pair_raw_blocks)):
            raise RuntimeError("PAF source-record accounting changed between validation and pre-ASA audit")
        pre_asa_trace_path = outdir / f"{prefix}.pair{i}.{safe_name(preset_now)}.pre_asa_trace.json"
        pre_asa_trace_path.write_text(json.dumps(dict(
            schema="autokys.pre_asa_alignment_trace.v1", stage="selected_chromosome_scope",
            source=str(paf_file), paf_sha256=validation["paf_sha256"], coordinate_system="0-based half-open",
            input_records=len(pre_records), kept_records=len(pair_raw_blocks),
            deleted_records=len(pre_records) - len(pair_raw_blocks),
            selected_upper_ids=upper_ids, selected_lower_ids=lower_ids,
            selection_parameters=dict(min_chr_len=args.min_chr_len) if hasattr(args, "min_chr_len") else {},
            kept_alignment_ids=[record["alignmentId"] for record in pre_records if record["status"] == "kept"],
            deleted_alignment_ids=[record["alignmentId"] for record in pre_records if record["status"] == "deleted"],
            records=pre_records, score_before=None, score_after=None, score_change=None,
            score_note="Chromosome selection defines the ASA input scope; no ASA objective is evaluated before this stage."), indent=2) + "\n")

        tag = "raw blocks" if args.auto_tune_paf else "basic blocks"
        print(
            f"[pair {i} {tag}] preset={preset_now} "
            f"{labels[i]} vs {labels[i + 1]}: {len(pair_raw_blocks):,}",
            file=sys.stderr,
        )

        if args.auto_tune_paf:
            initial_params_for_report = {
                "min_block": args.min_block,
                "min_identity": args.min_identity,
                "min_mapq": args.min_mapq,
                "min_pair_aln": args.min_pair_aln,
                "min_pair_blocks": args.min_pair_blocks,
                "max_bottom_per_top": 0,
            }
            initial_before_prune = apply_filter_params(pair_raw_blocks, initial_params_for_report)
            initial_after_prune, initial_dropped_tmp, initial_partner_report_tmp = prune_chr_partners_by_block_count(
                initial_before_prune,
                max_partners=args.max_partners_per_chr,
                mode=args.partner_cap_mode,
            )
            for stage_name, block_set in [
                ("initial_before_partner_prune", initial_before_prune),
                ("initial_after_partner_prune", initial_after_prune),
            ]:
                for r in chr_block_count_rows(block_set, stage=stage_name):
                    r["preset"] = preset_now
                    r["adjacent_pair"] = i
                    r["pair_label"] = pair_label
                    initial_chr_block_count_rows.append(r)

            tune_args = clone_args_with_target(args, pair_target_blocks)
            tune_args.seed = getattr(args, "seed", 0) + i
            tune_args.asa_min_block_explicit = bool(
                getattr(args, "asa_min_block_explicit", False))
            tune_args.asa_min_block_source = getattr(args, "asa_min_block_source", "default")
            (
                blocks_this_preset,
                best_params_this,
                tune_history_this,
                best_score_this,
                best_cov_this,
                dropped_partner_blocks_this,
                partner_report_this,
                before_prune_blocks_this,
            ) = (auto_tune_paf_filters(pair_raw_blocks, tune_args)
                 if getattr(args, "asa_method", SYNTENY_GUIDED) == SYNTENY_GUIDED else
                 run_asa(pair_raw_blocks, tune_args, method=args.asa_method))
            blocks_this_preset = ensure_alignment_ids(blocks_this_preset)
            stages = best_params_this.get("alignment_trace") or [
                _stage(pair_raw_blocks, blocks_this_preset, "original_search_final",
                       score=best_score_this, reason="original_filter_partner_noise_or_cap", seed=tune_args.seed)]
            audit = dict(schema="autokys.asa_alignment_trace.v1", method=getattr(args, "asa_method", SYNTENY_GUIDED),
                         alias_of=best_params_this.get("asa_alias_of"), seed=tune_args.seed,
                         pre_asa_trace=pre_asa_trace_path.name, input_scope="selected_chromosome_asa_entry",
                         trace_granularity="all_candidate_threshold_and_partner_stages" if getattr(args, "asa_method", SYNTENY_GUIDED) in (*RETENTION_METHODS, "score")
                                           else "input_dedup_if_enabled_and_original_final_only",
                         original_internal_stage_ids_available=False,
                         input_alignments=[dict(alignmentId=b["alignmentId"], pafLine=b.get("pafLine"),
                                                pair=b["pair"], upper=b["upper"], lower=b["lower"],
                                                upperStart=b["upperStart"], upperEnd=b["upperEnd"],
                                                lowerStart=b["lowerStart"], lowerEnd=b["lowerEnd"],
                                                strand=b["strand"], geometry=b.get("asaGeometry", "not_requested")) for b in pair_raw_blocks],
                         parameters={k: v for k, v in best_params_this.items() if k not in {"alignment_trace", "candidate_trace"}},
                         stages=stages, candidates=tune_history_this,
                         final_alignment_ids=[b["alignmentId"] for b in blocks_this_preset])
            (outdir / f"{prefix}.pair{i}.{safe_name(preset_now)}.asa_trace.json").write_text(json.dumps(audit, indent=2) + "\n")
            for row in tune_history_this:
                row["preset"] = preset_now
                row["adjacent_pair"] = i
                row["pair_label"] = pair_label
        else:
            blocks_this_preset = filter_blocks_basic(pair_raw_blocks, args.min_block, args.min_mapq, args.min_identity)
            blocks_this_preset = filter_blocks_by_pair_aln(blocks_this_preset, args.min_pair_aln)
            blocks_this_preset = filter_blocks_by_pair_count(blocks_this_preset, args.min_pair_blocks)
            blocks_this_preset = keep_top_blocks_by_max_bottom(blocks_this_preset, args.max_bottom_per_top)

            best_params_this = {
                "min_block": args.min_block,
                "min_identity": args.min_identity,
                "min_mapq": args.min_mapq,
                "min_pair_aln": args.min_pair_aln,
                "min_pair_blocks": args.min_pair_blocks,
                "max_bottom_per_top": args.max_bottom_per_top,
            }
            tune_history_this = []
            manual_metrics = preset_coverage_metrics(blocks_this_preset, records_kept[i], records_kept[i + 1])
            best_score_this = manual_metrics["mean_union_fill"]
            best_cov_this = manual_metrics["matched_chromosome_fraction"]
            best_params_this["score_kind"] = "mean_union_fill_common_inventory"
            dropped_partner_blocks_this = []
            partner_report_this = []
            before_prune_blocks_this = blocks_this_preset

        result = {
            "adjacent_pair": i,
            "pair_label": pair_label,
            "preset": preset_now,
            "raw_blocks": pair_raw_blocks,
            "blocks": blocks_this_preset,
            "before_prune_blocks": before_prune_blocks_this,
            "dropped_partner_blocks": dropped_partner_blocks_this,
            "partner_report": partner_report_this,
            "best_params": best_params_this,
            "tune_history": tune_history_this,
            "score": best_score_this,
            "coverage": best_cov_this,
            "paf_file": str(paf_file),
            "paf_files": [str(paf_file)],
            "dominant_chr_pair_keys": best_params_this.get("dominant_chr_pair_keys", []),
            "dominant_chr_pair_records": best_params_this.get("dominant_chr_pair_records", []),
            "target_blocks": pair_target_blocks,
            "target_reached": int(best_params_this.get("target_reached", len(blocks_this_preset) >= pair_target_blocks)),
            "selected": False,
            "preset_metrics": preset_coverage_metrics(blocks_this_preset, records_kept[i], records_kept[i + 1]),
        }
        preset_results.append(result)
        pair_results.append(result)

        print(
            "[preset result] "
            f"pair={i} preset={preset_now} "
            f"blocks={len(blocks_this_preset):,} "
            f"pair_target={pair_target_blocks:,} "
            f"target_reached={int(best_params_this.get('target_reached', len(blocks_this_preset) >= pair_target_blocks))} "
            f"chr_fill_mean={best_params_this.get('chr_fill_mean', '')} "
            f"chr_fill_pass_fraction={best_params_this.get('chr_fill_pass_fraction', '')} "
            f"score={best_score_this:.6f} "
            f"coverage={best_cov_this:.4f} "
            f"min_block={best_params_this['min_block']} "
            f"min_identity={best_params_this['min_identity']} "
            f"min_mapq={best_params_this['min_mapq']} "
            f"min_pair_aln={best_params_this['min_pair_aln']} "
            f"min_pair_blocks={best_params_this['min_pair_blocks']} "
            f"max_partners_per_chr={best_params_this.get('max_partners_per_chr', args.max_partners_per_chr)} "
            f"partner_cap_mode={best_params_this.get('partner_cap_mode', args.partner_cap_mode)}",
            file=sys.stderr,
        )

    if not pair_results:
        print(f"[warning] pair={i} produced no preset results", file=sys.stderr)
        return {
            "adjacent_pair": i,
            "selected_result": None,
            "pair_results": preset_results,
            "initial_chr_block_count_rows": initial_chr_block_count_rows,
        }

    # Use the same comparison in manual and ASA modes. Transition gains and
    # objectives from different preset-specific skeletons are not comparable.
    chosen_pair = max(pair_results, key=lambda x: (
        bool(x["blocks"]), x["preset_metrics"]["mean_union_fill"],
        x["preset_metrics"]["matched_chromosome_fraction"],
        -x["best_params"].get("noise_ratio", 0.0)))

    chosen_pair["selected"] = True

    print(
        "[pair selected] "
        f"pair={i} preset={chosen_pair['preset']} "
        f"blocks={len(chosen_pair['blocks']):,} "
        f"pair_target={pair_target_blocks:,} "
        f"target_reached={chosen_pair.get('target_reached', 0)} "
        f"score={chosen_pair['score']:.6f}",
        file=sys.stderr,
    )
    if len(chosen_pair["blocks"]) == 0:
        print(
            f"[warning] adjacent pair {i} ({labels[i]} vs {labels[i + 1]}) still has 0 blocks after all presets/filters. "
            "This pair will remain empty unless the input FASTA/PAF or filtering candidates are changed.",
            file=sys.stderr,
        )

    return {
        "adjacent_pair": i,
        "selected_result": chosen_pair,
        "pair_results": preset_results,
        "initial_chr_block_count_rows": initial_chr_block_count_rows,
    }


def prepare_genome_inputs(args):
    """
    Return genome paths and labels.

    Unified genome mode:
      --genomes g1.fa g2.fa [g3.fa ...]
      --genome-labels A,B,C
    """
    if args.genomes and args.positional_genomes:
        raise ValueError("Use either --genomes or positional FASTAs, not both")
    inputs = args.genomes or args.positional_genomes
    if inputs:
        genome_paths = [str(Path(x).expanduser().resolve()) for x in inputs]
        if len(genome_paths) < 2:
            raise ValueError("Genome workflow requires at least two input files")

        if args.genome_labels:
            labels = split_csv(args.genome_labels)
            if len(labels) != len(genome_paths):
                raise ValueError("--genome-labels must have the same number of labels as genome inputs")
        else:
            labels = [label_from_path(x) for x in genome_paths]

        return genome_paths, labels

    if not args.top_genome or not args.bottom_genome:
        raise ValueError("Use --genomes g1.fa/g1.fai/g1.bed g2.fa/g2.fai/g2.bed [g3 ...]")

    print(
        "[warning] --top-genome/--bottom-genome are legacy aliases. "
        "Please use --genomes top bottom and --pafs pair.paf.",
        file=sys.stderr,
    )
    genome_paths = [
        str(Path(args.top_genome).expanduser().resolve()),
        str(Path(args.bottom_genome).expanduser().resolve()),
    ]

    labels = [
        args.top_label if args.top_label else label_from_path(args.top_genome),
        args.bottom_label if args.bottom_label else label_from_path(args.bottom_genome),
    ]
    return genome_paths, labels

def main():
    if sys.argv[1:2] == ["centromere-density"]:
        from .centromere_density import main as density_main
        return density_main(sys.argv[2:])
    if sys.argv[1:2] == ["centromere-details"]:
        from .centromere_details import main as details_main
        return details_main(sys.argv[2:])
    if sys.argv[1:2] == ["centromere-similarity"]:
        from .centromere_similarity import main as similarity_main
        return similarity_main(sys.argv[2:])
    if sys.argv[1:2] == ["centromere-moddotplot"]:
        from .centromere_moddotplot import main as moddotplot_main
        return moddotplot_main(sys.argv[2:])
    if sys.argv[1:2] == ["centromere-atlas"]:
        from .centromere_atlas import main as atlas_main
        return atlas_main(sys.argv[2:])
    if sys.argv[1:2] == ["annotate"]:
        from .annotation_bundle import main as annotate_main
        return annotate_main(sys.argv[2:])
    if sys.argv[1:2] == ["overview"]:
        from .overview_cli import main as overview_main
        return overview_main(sys.argv[2:])
    if sys.argv[1:2] == ["region"]:
        from .region_cli import main as region_main
        return region_main(sys.argv[2:])
    if sys.argv[1:2] == ["region-plate"]:
        from .plate_cli import main as plate_main
        return plate_main(sys.argv[2:])
    parser = argparse.ArgumentParser(
        description="Generate pure-SVG interactive synteny HTML for two or multiple genomes.",
        epilog="For local complex regions: AutoKaryoScope region --help or AutoKaryoScope region-plate --help"
    )
    from . import __version__
    parser.add_argument("--version", action="version", version="AutoKaryoScope " + __version__)
    parser.add_argument("--sv-mode", choices=["legacy","typed-experimental"], default="legacy",
                        help="SV method: legacy coordinate-pattern mode (default, 1Mb scale) or experimental native-PAF type evidence (separate schema, 1kb default). Both require --detect-sv.")
    parser.add_argument("--typed-min-event-size", type=int, default=1000, help="Experimental typed-mode minimum event size in bp; default 1000. Not a calibrated cross-species threshold.")
    parser.add_argument("--typed-min-mapq", type=int, default=20, help="Experimental typed-mode minimum primary-anchor MAPQ; default 20; 255 is unavailable.")
    parser.add_argument("--typed-inv-flank-bp", type=int, default=100000, help="Experimental typed-mode aligned positions per local INV flank; default 100000. Does not change I/D flank rules.")
    parser.add_argument("--typed-confirm-target-query", action="store_true", help="Explicitly assert native PAF target=reference/upper and query=lower when names/lengths are otherwise ambiguous. Does not permit mismatches or reversed roles.")
    parser.add_argument("--config", default=None,
                        help="JSON config file. 'parameters' override command defaults; 'colors' override initial HTML colors.")
    parser.add_argument("--write-config-template", default=None,
                        help="Write an example JSON config file and exit.")
    parser.add_argument("--help-all", action="help", help="Show all advanced and compatibility options, then exit.")
    parser.add_argument("--explain-config", action="store_true", help="Explain parameter values, sources and activation without running analysis.")
    parser.add_argument("--print-effective-config", nargs="?", const="-", default=None, metavar="PATH",
                        help="Write pre-input configuration JSON to PATH or stdout (no PATH), then exit.")

    # Genome inputs. The same mode is used for two or more genomes.
    parser.add_argument("--genomes", nargs="+", default=None,
                        help="Two or more genome files. Accepts FASTA, samtools .fai, or BED-like chr/start/end files. FASTA is required when PAF is not provided.")
    parser.add_argument("positional_genomes", nargs="*", metavar="FASTA",
                        help="Basic workflow: two or more FASTA files for synteny; centromere analysis is opt-in with --centromeres.")
    parser.add_argument("--genome-labels", default=None,
                        help="Comma-separated labels for --genomes, same order and same count.")
    parser.add_argument("--pafs", default=None,
                        help="Comma-separated existing PAF files for adjacent genome pairs. Count must be N-1, including one PAF for two genomes.")
    parser.add_argument("--centromeres", nargs="?", const="__AUTO__", default=None, metavar="TSV",
                        help="Activate centromere analysis: omit TSV after this flag to run EasyCen on FASTA, or provide a normalized candidate TSV (species, sequence_id, start_native, end_native; 0-based half-open). Required ModDotPlot matrices and linked HTML are generated in one run. Place this flag after positional FASTAs.")
    parser.add_argument("--centromere-matrices", metavar="JSON", default=None,
                        help="Compatibility input: reuse only validated inline self cells; missing/stale self records are automatically computed with ModDotPlot.")
    add_feature_bed_argument(parser)
    parser.add_argument("--region-manifest", metavar="JSON", help=
                        "Also generate a linked local complex-region HTML using the manifest's PAF and tracks")

    # Legacy aliases kept for old scripts; hidden from --help.
    parser.add_argument("--top-genome", default=None, help=argparse.SUPPRESS)
    parser.add_argument("--bottom-genome", default=None, help=argparse.SUPPRESS)
    parser.add_argument("--paf", default=None, help=argparse.SUPPRESS)
    parser.add_argument("--top-label", default="Top genome", help=argparse.SUPPRESS)
    parser.add_argument("--bottom-label", default="Bottom genome", help=argparse.SUPPRESS)

    # Output
    parser.add_argument("-o", "--outdir", default="wg_html_multi_synteny")
    parser.add_argument("--prefix", default="multi_genome_synteny")
    parser.add_argument("--title", default="Multi-genome synteny")

    # Minimap2
    parser.add_argument("--threads", type=int, default=32)
    parser.add_argument("--minimap2", default="minimap2")
    parser.add_argument("--preset", choices=["auto", "asm5", "asm10", "asm20"], default="auto",
                        help="Default auto evaluates asm5, asm10 and asm20; ranks final mean chromosome union fill, chromosome coverage, then noise ratio. Ties keep the earlier preset.")
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--pair-workers", type=int, default=4,
                        help="Parallel adjacent genome pair workers")
    parser.add_argument("--tune-workers", type=int, default=8,
                        help="Deprecated compatibility option; current ASA proposals are serial within each pair.")

    # Filters
    parser.add_argument("--min-chr-len", type=int, default=3_000_000,
                        help="Minimum selected sequence length (bp), default 3Mb. Use 0 for the data-derived cutoff; an empty selection retains the longest sequence and reports the fallback.")
    parser.add_argument("--auto-min-chr-len-floor", type=int, default=2_000_000,
                        help="Auto contig length floor. Used only when --min-chr-len 0. Default: 2Mb.")
    parser.add_argument("--auto-min-chr-len-ratio", type=float, default=0.01,
                        help="Auto contig length ratio of the longest sequence. Used only when --min-chr-len 0. Default: 0.01.")
    parser.add_argument("--min-block", type=int, default=50_000,
                        help="Manual minimum alignment block length (bp), default 50000. In full/redesigned ASA, an explicitly supplied value is an admission floor; the default remains diagnostic only.")
    parser.add_argument("--min-mapq", type=int, default=60,
                        help="Manual minimum MAPQ, default 60; initial diagnostic only under ASA.")
    parser.add_argument("--min-identity", type=float, default=0.90,
                        help="Manual minimum PAF identity, default 0.90; initial diagnostic only under ASA.")
    parser.add_argument("--min-pair-aln", type=int, default=10_000_000,
                        help="Manual minimum summed alignment length per chromosome pair (bp), default 10000000; initial diagnostic only under ASA.")
    parser.add_argument("--min-pair-blocks", type=int, default=0)
    parser.add_argument("--max-bottom-per-top", type=int, default=0)
    parser.add_argument("--max-blocks", type=int, default=0)
    parser.add_argument("-block", "--block", dest="block", action="store_true", default=False,
                        help="Small-output mode: stop optimization when scored blocks reach --block-limit, then run a local noise-reduction pass.")
    parser.add_argument("--block-limit", type=int, default=5000,
                        help="Block count limit used by -block/--block mode. Default: 5000.")

    # Auto-tuning for PAF post-processing
    parser.add_argument("--auto-tune-paf", dest="auto_tune_paf", action="store_true", default=True,
                        help="Use skeleton-guided adaptive filtering and partner-cap pruning. Enabled by default.")
    parser.add_argument("--asa-method", type=canonical_asa_method, choices=METHODS, default=SYNTENY_GUIDED,
                        help="ASA filtering method. synteny-guided (default) scores the synteny skeleton and chromosome coverage. Experimental information-constrained protects independent alignments and enforces retention thresholds. synteny-constrained adds a dominant-pair skeleton proposal under the same constraints.")
    parser.add_argument("--asa-retention", type=float, default=.95,
                        help="Experimental constrained ASA: minimum per-chromosome, per-stratum and protected-pair input-information retention in (0,1].")
    parser.add_argument("--asa-pair-support", type=float, default=.10,
                        help="Experimental partner support fraction in [0,1]; exclusive projected information also protects a pair.")
    parser.add_argument("--seed", type=int, default=0,
                        help="Reproducible optimizer random seed; adjacent pair i uses seed+i. Default: 0.")
    parser.add_argument("--no-auto-tune-paf", dest="auto_tune_paf", action="store_false",
                        help="Disable automatic PAF post-filter tuning and use manual filter values.")
    parser.add_argument("--target-blocks", type=int, default=0,
                        help="Legacy total target. In new auto mode, --target-blocks-per-pair is preferred.")
    parser.add_argument("--target-blocks-per-pair", type=int, default=5000,
                        help="Per-pair drawing cap only with --cap-to-target-blocks; otherwise reporting metadata, not an ASA stopping target. Default: 5000.")
    parser.add_argument("--target-chr-fill", type=float, default=0.90,
                        help="Reporting threshold for chromosome interval-union fill; not an ASA termination target. Default: 0.90.")
    parser.add_argument("--auto-rounds", type=int, default=4,
                        help="Deprecated compatibility option; not used by the current ASA search.")
    parser.add_argument("--auto-min-block-values", default="1000,2000,5000,10000,20000,50000",
                        help="Deprecated compatibility option; current ASA does not use this candidate list.")
    parser.add_argument("--auto-min-identity-values", default="0.55,0.58,0.60,0.62,0.65,0.70,0.75,0.80",
                        help="Deprecated compatibility option; current ASA does not use this candidate list.")
    parser.add_argument("--auto-min-mapq-values", default="0,5,10,20,30,40,60",
                        help="Deprecated compatibility option; current ASA does not use this candidate list.")
    parser.add_argument("--auto-min-pair-blocks-values", default="0,2,5,10,20,50,100",
                        help="Deprecated compatibility option; current ASA does not use this candidate list.")
    parser.add_argument("--auto-max-bottom-per-top-values", default="0",
                        help="Legacy option. New auto mode uses --max-partners-per-chr instead.")
    parser.add_argument("--auto-min-pair-aln-values", default="0,50000,100000,200000,500000,1000000,2000000",
                        help="Deprecated compatibility option; current ASA does not use this candidate list.")
    parser.add_argument("--partner-cap-mode", choices=["upper", "lower", "both"], default="both",
                        help="How to apply --max-partners-per-chr. Default both means each chromosome on both sides keeps at most N partners.")
    parser.add_argument("--auto-min-coverage", type=float, default=0.65,
                        help="Soft lower bound on chromosome coverage during auto parameter selection. Default: 0.65.")
    parser.add_argument("--clean-weak-pairs", dest="clean_weak_pairs", action="store_true", default=False,
                        help="Clean tiny off-target chromosome links using dominant-pair relative filtering. Disabled by default in v6 because partner-cap pruning is the primary cleaner.")
    parser.add_argument("--no-clean-weak-pairs", dest="clean_weak_pairs", action="store_false",
                        help="Disable dominant-pair weak-link cleaning.")
    parser.add_argument("--weak-pair-ratio", type=float, default=0.05,
                        help="Drop chr-pairs whose aligned length is < this fraction of the dominant partner. Default: 0.05.")
    parser.add_argument("--max-partners-per-chr", type=int, default=4,
                        help="New auto partner cap: each chromosome keeps at most N partner chromosomes, ranked by block count. Default: 4.")
    parser.add_argument("--min-weak-pair-blocks", type=int, default=2,
                        help="Minimum block count retained for a chr-pair during clean-mode filtering. Default: 2.")
    parser.add_argument("--cap-to-target-blocks", dest="cap_to_target_blocks", action="store_true", default=False,
                        help="After auto-tuning and weak-pair pruning, keep only the longest --target-blocks blocks if the count is still higher. Disabled by default in v6.")
    parser.add_argument("--no-cap-to-target-blocks", dest="cap_to_target_blocks", action="store_false",
                        help="Disable final capping to --target-blocks.")
    parser.add_argument("--final-noise-filter", dest="final_noise_filter", action="store_true", default=True,
                        help="Apply dominant-pair noise filtering during scoring and before drawing. Enabled by default.")
    parser.add_argument("--no-final-noise-filter", dest="final_noise_filter", action="store_false",
                        help="Disable dominant-pair noise filtering in both ASA scoring and final cleanup; partner caps still apply.")
    parser.add_argument("--final-min-pair-blocks", type=int, default=60,
                        help="Deprecated compatibility option; dominant-pair noise cleanup does not use this count cutoff.")
    parser.add_argument("--final-keep-top-partners", type=int, default=2,
                        help="Deprecated compatibility option; not used by current dominant-pair noise cleanup.")
    parser.add_argument("--final-min-block-ratio", type=float, default=0.05,
                        help="Deprecated compatibility option; not used by current dominant-pair noise cleanup.")
    parser.add_argument("--final-min-fill-rate", type=float, default=0.90,
                        help="Deprecated compatibility option; not used by current dominant-pair noise cleanup.")
    parser.add_argument("--final-noise-continuity-gap", type=int, default=5_000_000,
                        help="Final dominant-pair noise filter continuity gap in bp. Default: 5000000.")
    parser.add_argument("--final-noise-borderline-ratio", type=float, default=1.25,
                        help="Final dominant-pair noise filter threshold-borderline ratio. Default: 1.25.")
    # SV detection
    add_evidence_options(parser)
    add_caller_options(parser)
    from .sv_import import add_import_options
    add_import_options(parser)
    parser.add_argument("--event-input", choices=["retained", "pre-prune"], default="pre-prune",
                        help="Legacy-mode input selector: retained anchors, or valid selected PAF anchors (default) before plot "
                             "filters. Both are restricted to the selected chromosomes. Neither uses the drawing cap.")
    parser.add_argument("--detect-sv", dest="detect_sv", action="store_true", default=False,
                        help="Annotate orientation, partner-switch, reciprocal-exchange-like and asymmetric-gap candidates in retained blocks.")
    parser.add_argument("--no-detect-sv", dest="detect_sv", action="store_false",
                        help="Do not output structural-candidate labels; retain V3 display orientation (default).")
    parser.add_argument("--min-inv-size", type=int, default=50,
                        help="Legacy non-inversion compatibility threshold; GitHub INV/FRAG_INV uses fixed 5 blocks and 1 Mb. Typed mode uses --typed-min-event-size.")
    parser.add_argument("--min-partner-coverage", type=int, default=1000000,
                        help="Minimum nonredundant support on both axes of each arm for a partner-switch candidate (bp).")
    parser.add_argument("--min-gap-size", type=int, default=1000000,
                        help="Legacy-mode minimum anchor-gap size. Default: 1000000. Typed mode uses its separate profile.")
    parser.add_argument("--final-dominant-min-blocks", type=int, default=10,
                        help="Deprecated compatibility option; the current dominant noise cleanup does not use this rescue count.")
    parser.add_argument("--fill-mode-block-threshold", type=int, default=300,
                        help="Deprecated compatibility option; current ASA does not switch objectives using this cutoff.")

    # Display
    parser.add_argument("--order", choices=["synteny", "input", "name", "length"], default="synteny",
                        help="Chromosome order. Default synteny orders lower rows by dominant partners in the row above.")
    parser.add_argument("--turn", default="",
                        help="Display-only flipping. Examples: 'chr1,chr2' flips row 0; '0:chr1;2:chr5'; 'T2T:chr1;Pub:chr2'.")

    parser.add_argument("--width", type=int, default=3500)
    parser.add_argument("--height", type=int, default=0,
                        help="SVG height. 0 means auto based on number of genomes.")
    parser.add_argument("--margin-left", type=int, default=None,
                        help="Left margin in pixels. Default auto-expands from the longest genome label.")
    parser.add_argument("--margin-right", type=int, default=70)
    parser.add_argument("--top-y", type=int, default=150)
    parser.add_argument("--row-gap", type=int, default=260)
    parser.add_argument("--bar-height", type=int, default=24)
    parser.add_argument("--gap-ratio", type=float, default=0.012)
    parser.add_argument("--curvature", type=float, default=80.0)
    parser.add_argument("--link-opacity", type=float, default=0.58)
    parser.add_argument("--min-line-width", type=float, default=0.45)
    parser.add_argument("--max-line-width", type=float, default=3.0)
    parser.add_argument("--wide-ribbon-threshold", type=int, default=300,
                        help="Draw scaled wide ribbons only when the current visible block count is below this value. Default: 300.")

    from .effective_config import INACTIVE, configure_help, resolve_optimizer, describe, explanation, write_json, record_resolution, explicit_destinations
    configure_help(parser, full="--help-all" in sys.argv[1:])
    base_defaults = {action.dest: parser.get_default(action.dest) for action in parser._actions}
    pre_args, _ = parser.parse_known_args()
    if pre_args.write_config_template:
        template_path = write_config_template(pre_args.write_config_template)
        print(f"[config template] {template_path}", file=sys.stderr)
        return

    user_config = load_user_config(pre_args.config)
    config_parameters = dict(user_config.get("parameters", {}) or {})
    valid_dests = {
        action.dest
        for action in parser._actions
        if action.dest and action.dest != argparse.SUPPRESS
    }
    unknown_config_params = sorted(k for k in config_parameters if k not in valid_dests)
    if unknown_config_params:
        raise ValueError(
            "Unknown config parameter(s): "
            + ", ".join(unknown_config_params)
            + ". Use argparse dest names, for example min_block, target_chr_fill, width."
        )
    if "asa_method" in config_parameters:
        try:
            config_parameters["asa_method"] = canonical_asa_method(config_parameters["asa_method"])
        except ValueError as exc:
            parser.error(str(exc))
    if config_parameters:
        parser.set_defaults(**config_parameters)
    args = parser.parse_args()
    if args.centromere_matrices and args.centromeres is None:
        parser.error("--centromere-matrices only applies within an activated centromere flow; add --centromeres (bare for EasyCen or with a TSV path)")
    try:
        optimizer_values, optimizer_metadata = resolve_optimizer(user_config)
    except ValueError as exc:
        parser.error(str(exc))
    for key, value in optimizer_values.items():
        setattr(args, key, value)
    if args.sv_mode not in ("legacy","typed-experimental"): parser.error("Unknown SV mode")
    if args.sv_mode == "typed-experimental":
        if not args.detect_sv: parser.error("--sv-mode typed-experimental requires --detect-sv")
        if set(args.sv_caller or ["autokys"]) - {"autokys"}: parser.error("typed-experimental cannot be combined with external --sv-caller; run separate outputs")
        if args.typed_min_event_size <= 0 or args.typed_inv_flank_bp <= 0 or not 0 <= args.typed_min_mapq <= 254: parser.error("Invalid experimental typed profile")
    inactive = INACTIVE
    explicit = explicit_destinations(parser, sys.argv[1:])
    min_block_from_config = "min_block" in config_parameters
    args.asa_min_block_explicit = "min_block" in explicit or min_block_from_config
    args.asa_min_block_source = ("command_line" if "min_block" in explicit else
                                 "config.parameters" if min_block_from_config else "default")
    ignored = sorted(action.dest for action in parser._actions if action.dest in inactive and
                     (action.dest in explicit or action.dest in config_parameters))
    if ignored:
        print("[warning] Inactive compatibility parameters: " + ", ".join(ignored), file=sys.stderr)
    if min(args.min_inv_size, args.min_gap_size, args.min_partner_coverage) <= 0:
        parser.error("Event size and coverage thresholds must be positive.")
    args.color_config = user_config.get("colors", {})
    effective_configuration = describe(parser, args, base_defaults, config_parameters,
                                       sys.argv[1:], optimizer_metadata)
    if args.explain_config or args.print_effective_config:
        if args.explain_config and args.print_effective_config:
            parser.error("Choose --explain-config or --print-effective-config for one inspection format")
        if args.explain_config:
            print(explanation(effective_configuration), end="")
        elif args.print_effective_config == "-":
            print(json.dumps(effective_configuration, indent=2, default=str))
        else:
            write_json(args.print_effective_config, effective_configuration)
        return

    print(
        "[auto defaults] "
        f"config={args.config or 'none'} "
        f"auto_tune_paf={args.auto_tune_paf} "
        f"target_blocks={args.target_blocks} "
        f"target_blocks_per_pair={args.target_blocks_per_pair} "
        f"target_chr_fill={args.target_chr_fill} "
        f"clean_weak_pairs={args.clean_weak_pairs} "
        f"weak_pair_ratio={args.weak_pair_ratio} "
        f"max_partners_per_chr={args.max_partners_per_chr} "
        f"partner_cap_mode={getattr(args, 'partner_cap_mode', 'both')} "
        f"preset={args.preset} "
        f"min_chr_len={args.min_chr_len if args.min_chr_len > 0 else 'auto'} "
        f"cap_to_target_blocks={args.cap_to_target_blocks}",
        file=sys.stderr,
    )

    outdir = Path(args.outdir).expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    prefix = safe_name(args.prefix)
    html_file = outdir / f"{prefix}.multi_synteny.html"
    blocks_tsv = outdir / f"{prefix}.filtered_blocks.tsv"
    chr_pair_count_tsv = outdir / f"{prefix}.chr_pair_block_counts.tsv"
    chr_pair_dominance_tsv = outdir / f"{prefix}.chr_pair_dominance.tsv"
    chromosome_correspondence_tsv = outdir / f"{prefix}.chromosome_correspondence.tsv"
    dropped_chr_pair_tsv = outdir / f"{prefix}.dropped_chr_pairs.tsv"
    final_noise_filter_tsv = outdir / f"{prefix}.final_noise_filter_report.tsv"
    dominant_chr_pair_init_tsv = outdir / f"{prefix}.dominant_chr_pair_init.tsv"
    auto_tune_tsv = outdir / f"{prefix}.auto_tune_report.tsv"
    optimizer_selected_steps_tsv = outdir / f"{prefix}.optimizer_selected_steps.tsv"
    optimizer_trace_pdf = outdir / f"{prefix}.optimizer_trace.pdf"
    partner_pruning_tsv = outdir / f"{prefix}.partner_pruning_report.tsv"
    dropped_partner_blocks_tsv = outdir / f"{prefix}.dropped_partner_blocks.tsv"
    initial_chr_block_counts_tsv = outdir / f"{prefix}.initial_chr_block_counts.tsv"

    genome_paths, labels = prepare_genome_inputs(args)
    auto_centromeres = (args.centromeres == "__AUTO__")
    annotation_path = None if auto_centromeres else args.centromeres
    if args.centromeres is not None and not auto_centromeres:
        annotation_path = str(Path(args.centromeres).expanduser().resolve())
    if auto_centromeres and not all(is_fasta_input(path) for path in genome_paths):
        raise RuntimeError("Bare --centromeres requires FASTA inputs so EasyCen can run; provide a TSV path for legacy coordinate inputs.")
    if auto_centromeres and shutil.which("easycen") is None:
        raise RuntimeError(
            "Bare --centromeres requires the installed EasyCen executable ('easycen'); provide --centromeres CANDIDATES.tsv instead."
        )
    callers, caller_exes = prepare_callers(args, genome_paths)
    n = len(genome_paths)
    required_margin_left = auto_margin_left_for_labels(labels)
    if args.margin_left is None:
        args.margin_left = required_margin_left
        print(f"[display] auto margin-left={args.margin_left}", file=sys.stderr)
    elif args.margin_left < required_margin_left:
        print(
            f"[display] margin-left increased from {args.margin_left} to {required_margin_left} "
            "to avoid clipping row labels",
            file=sys.stderr,
        )
        args.margin_left = required_margin_left

    print(f"[genomes] {n}", file=sys.stderr)
    for i, (path, label) in enumerate(zip(genome_paths, labels)):
        print(f"  [{i}] {label}: {path}", file=sys.stderr)

    records_all = [read_fasta_records(path) for path in genome_paths]
    from .sv_import import load_files, attach_imports
    imported_sv = load_files(args.sv_caller_file, labels, records_all, args.sv_caller_file_format) if args.sv_caller_file else None
    from . import __version__
    run_manifest = dict(version=__version__, argv=sys.argv, parameters=vars(args),
        configuration=effective_configuration,
        seed_rule="adjacent pair i uses seed+i", genomes=[
            dict(label=label, path=str(path), sequences=len(records),
                 sequence_table_sha256=hashlib.sha256(json.dumps(records, sort_keys=True).encode()).hexdigest(),
                 checksum_scope="sequence identifiers and declared lengths, not FASTA bases")
            for label, path, records in zip(labels, genome_paths, records_all)],
        source_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                       for p in sorted(Path(__file__).parent.glob("*.py"))})
    (outdir / f"{prefix}.run_manifest.json").write_text(json.dumps(run_manifest, indent=2, default=str) + "\n")
    write_json(outdir / f"{prefix}.effective_config.json", effective_configuration)
    min_chr_lens = []
    records_kept = []
    for i, rs in enumerate(records_all):
        if args.min_chr_len and args.min_chr_len > 0:
            cutoff = int(args.min_chr_len)
            mode = "manual"
        else:
            cutoff = auto_min_chr_len_for_records(
                rs,
                floor=args.auto_min_chr_len_floor,
                ratio=args.auto_min_chr_len_ratio,
            )
            mode = "auto"
        kept = filter_records_by_length(rs, cutoff)
        if not kept:
            # Guardrail for fragmented assemblies: keep the longest sequence rather than stopping immediately.
            longest = max(rs, key=lambda x: x["length"])
            kept = [longest]
            print(
                f"[warning] {labels[i]}: auto/manual min_chr_len={cutoff:,} kept nothing; "
                f"fallback to longest sequence {longest['seq_id']} ({longest['length']:,} bp)",
                file=sys.stderr,
            )
        min_chr_lens.append(cutoff)
        records_kept.append(kept)
        print(
            f"[records kept] {labels[i]}: {len(kept)} / {len(rs)} "
            f"using {mode} min_chr_len={cutoff:,}",
            file=sys.stderr,
        )

    # ============================================================
    # PAF inputs / automatic minimap2 preset ladder
    # ============================================================
    # Evaluate each requested preset, then compare final union coverage.
    #
    # Existing PAF mode cannot switch preset, because the PAF has already been generated.

    preset_selection_tsv = outdir / f"{prefix}.preset_selection_report.tsv"
    if args.paf and not args.pafs:
        if n != 2:
            raise ValueError("--paf is a legacy alias only for two genomes. Use --pafs for unified input.")
        print("[warning] --paf is a legacy alias. Please use --pafs pair.paf.", file=sys.stderr)
        args.pafs = args.paf

    use_existing_paf = bool(args.pafs)

    if args.pafs:
        fixed_paf_files = [str(Path(x).expanduser().resolve()) for x in split_csv(args.pafs)]
        if len(fixed_paf_files) != n - 1:
            raise ValueError("--pafs must contain exactly N-1 PAF files for --genomes, including one PAF for two genomes")
    else:
        fixed_paf_files = None

    if not use_existing_paf:
        non_fasta_inputs = [p for p in genome_paths if not is_fasta_input(p)]
        if non_fasta_inputs:
            raise ValueError(
                "FASTA input is required when PAF is not provided, because AutoKaryoScope must run minimap2. "
                "Use .fai or BED only together with --paf/--pafs. Non-FASTA inputs: "
                + ", ".join(non_fasta_inputs)
            )

    if use_existing_paf:
        preset_candidates_base = ["existing_paf"]
    else:
        preset_candidates_base = ["asm5", "asm10", "asm20"] if args.preset == "auto" else [args.preset]

    n_adjacent_pairs = max(1, n - 1)
    pair_target_blocks = (
        int(args.target_blocks_per_pair)
        if getattr(args, "target_blocks_per_pair", 0) and int(args.target_blocks_per_pair) > 0
        else max(1, (int(args.target_blocks) + n_adjacent_pairs - 1) // n_adjacent_pairs)
    )

    print(
        f"[pairwise tuning] total_target={args.target_blocks:,} "
        f"adjacent_pairs={n_adjacent_pairs} pair_target={pair_target_blocks:,}",
        file=sys.stderr,
    )

    preset_results = []
    selected_presets = []
    raw_blocks = []
    all_blocks = []
    all_before_prune_blocks = []
    tune_history = []
    paf_files = []
    caller_inputs = {}
    all_dropped_partner_blocks = []
    all_partner_pruning_rows = []
    all_initial_chr_block_count_rows = []
    all_dominant_chr_pair_keys = set()
    all_dominant_chr_pair_records = []
    pair_filter_params = {}

    # Tune and select minimap2 preset independently for each adjacent genome pair.
    # This prevents one easy pair, e.g. G1-G2, from consuming all target blocks and leaving G3/G4 empty.
    pair_workers = max(1, min(int(args.pair_workers), n_adjacent_pairs))
    threads_per_pair = max(1, int(args.threads) // pair_workers)
    print(
        f"[pair parallel] workers={pair_workers} total_threads={args.threads} "
        f"threads_per_pair={threads_per_pair}",
        file=sys.stderr,
    )

    pair_outputs = []
    with ProcessPoolExecutor(max_workers=pair_workers) as executor:
        futures = [
            executor.submit(
                process_adjacent_pair,
                i,
                genome_paths,
                labels,
                records_kept,
                args,
                outdir,
                prefix,
                preset_candidates_base,
                pair_target_blocks,
                use_existing_paf,
                fixed_paf_files,
                threads_per_pair,
                records_all,
            )
            for i in range(n - 1)
        ]
        for future in as_completed(futures):
            pair_outputs.append(future.result())

    pair_outputs = sorted(pair_outputs, key=lambda x: x["adjacent_pair"])

    for pair_output in pair_outputs:
        preset_results.extend(pair_output.get("pair_results", []))
        all_initial_chr_block_count_rows.extend(pair_output.get("initial_chr_block_count_rows", []))

        chosen_pair = pair_output.get("selected_result")
        if not chosen_pair:
            continue

        i = int(chosen_pair["adjacent_pair"])
        pair_label = chosen_pair["pair_label"]
        selected_presets.append(f"pair{i}:{chosen_pair['preset']}")
        raw_blocks.extend(chosen_pair["raw_blocks"])
        all_blocks.extend(chosen_pair["blocks"])
        all_before_prune_blocks.extend(chosen_pair.get("before_prune_blocks", chosen_pair["blocks"]))
        tune_history.extend(chosen_pair["tune_history"])
        pair_filter_params[i] = {k: v for k, v in (chosen_pair.get("best_params", {}) or {}).items() if k not in {"alignment_trace", "candidate_trace"}}
        for key in chosen_pair.get("dominant_chr_pair_keys", []):
            if len(key) >= 3:
                all_dominant_chr_pair_keys.add((int(key[0]), str(key[1]), str(key[2])))
        for r in chosen_pair.get("dominant_chr_pair_records", []):
            rr = dict(r)
            rr["adjacent_pair"] = i
            rr["pair_label"] = pair_label
            rr["preset"] = chosen_pair["preset"]
            all_dominant_chr_pair_records.append(rr)

        for b in chosen_pair.get("dropped_partner_blocks", []):
            b["preset"] = chosen_pair["preset"]
            b["adjacent_pair"] = i
            b["pair_label"] = pair_label
            all_dropped_partner_blocks.append(b)
        for r in chosen_pair.get("partner_report", []):
            r["preset"] = chosen_pair["preset"]
            r["adjacent_pair"] = i
            r["pair_label"] = pair_label
            all_partner_pruning_rows.append(r)
        paf_files.append(chosen_pair["paf_file"])
        caller_inputs[i] = (chosen_pair["paf_file"], chosen_pair["preset"])

    selected_preset = ";".join(selected_presets) if selected_presets else "none"
    record_resolution(effective_configuration, "resolved_after_analysis",
                      selected_chromosome_cutoffs=min_chr_lens,
                      selected_sequences=[[r["seq_id"] for r in row] for row in records_kept],
                      selected_presets=selected_presets,
                      per_pair_filter_parameters=pair_filter_params)
    write_json(outdir / f"{prefix}.effective_config.json", effective_configuration)
    run_manifest["configuration"] = effective_configuration
    (outdir / f"{prefix}.run_manifest.json").write_text(json.dumps(run_manifest, indent=2, default=str) + "\n")
    best_params = {}
    best_score = 0.0
    best_cov = 0.0

    write_preset_selection_report(preset_results, selected_preset, preset_selection_tsv)
    pair_cov, pair_counts = adjacent_pair_coverage(all_blocks, n)
    print(
        "[preset selected] "
        f"selected={selected_preset} "
        f"blocks={len(all_blocks):,} "
        f"total_target={args.target_blocks:,} "
        f"pair_target={pair_target_blocks:,} "
        f"adjacent_pair_coverage={pair_cov:.4f} "
        f"pair_counts={pair_counts}",
        file=sys.stderr,
    )
    print(f"[preset selection report] {preset_selection_tsv}", file=sys.stderr)

    if args.auto_tune_paf:
        write_auto_tune_report(tune_history, auto_tune_tsv)
        write_optimizer_selected_steps_tsv(tune_history, optimizer_selected_steps_tsv)
        if write_optimizer_trace_pdf(tune_history, optimizer_trace_pdf):
            print(f"[optimizer trace pdf] {optimizer_trace_pdf}", file=sys.stderr)
        else:
            print(f"[optimizer trace pdf] failed; see {optimizer_trace_pdf.with_suffix('.plot_error.txt')}", file=sys.stderr)
        print(
            "[auto best] "
            f"mode=pairwise "
            f"selected={selected_preset} "
            f"blocks={len(all_blocks):,} "
            f"total_target={args.target_blocks:,} "
            f"pair_target={pair_target_blocks:,} "
            f"adjacent_pair_coverage={pair_cov:.4f}",
            file=sys.stderr,
        )
        print(f"[auto report] {auto_tune_tsv}", file=sys.stderr)
        print(f"[optimizer selected steps] {optimizer_selected_steps_tsv}", file=sys.stderr)
        write_partner_pruning_report(all_partner_pruning_rows, partner_pruning_tsv)
        write_dropped_partner_blocks_tsv(all_dropped_partner_blocks, dropped_partner_blocks_tsv)
        write_chr_block_counts_tsv(all_initial_chr_block_count_rows, initial_chr_block_counts_tsv)
        write_dominant_chr_pair_init_tsv(all_dominant_chr_pair_records, dominant_chr_pair_init_tsv)
        print(f"[partner pruning report] {partner_pruning_tsv}", file=sys.stderr)
        print(f"[dropped partner blocks] {dropped_partner_blocks_tsv}", file=sys.stderr)
        print(f"[initial chr block counts] {initial_chr_block_counts_tsv}", file=sys.stderr)
        print(f"[dominant chr pair init] {dominant_chr_pair_init_tsv}", file=sys.stderr)
    else:
        print(f"[all blocks after manual filters] {len(all_blocks):,}", file=sys.stderr)

    postprocess_trace = []
    before_weak_clean = list(all_blocks)
    dropped_chr_pairs = []
    if args.clean_weak_pairs and (not args.auto_tune_paf or args.asa_method == SYNTENY_GUIDED):
        before_clean = len(all_blocks)
        all_blocks, dropped_chr_pairs, clean_info = filter_blocks_by_dominant_chr_pairs_with_report(
            all_blocks,
            weak_pair_ratio=args.weak_pair_ratio,
            max_partners_per_chr=args.max_partners_per_chr,
            min_pair_blocks=args.min_weak_pair_blocks,
            never_filter_to_zero=True,
        )
        print(
            f"[blocks after dominant-pair clean] {len(all_blocks):,} / {before_clean:,}; "
            f"status={clean_info.get('status')} "
            f"kept_pairs={clean_info.get('kept_pairs')} "
            f"dropped_pairs={clean_info.get('dropped_pairs')} "
            f"weak_pair_ratio={args.weak_pair_ratio} "
            f"max_partners_per_chr={args.max_partners_per_chr}",
            file=sys.stderr,
        )
        write_dropped_chr_pair_tsv(dropped_chr_pairs, dropped_chr_pair_tsv)
        print(f"[dropped weak chr-pairs] {dropped_chr_pair_tsv}", file=sys.stderr)
    else:
        print("[dominant-pair clean] disabled", file=sys.stderr)

    weak_stage = _stage(before_weak_clean, all_blocks, "weak_pair_cleanup", reason="dominant_pair_weak_link", seed=args.seed)
    weak_stage["status"] = "applied" if args.clean_weak_pairs and (not args.auto_tune_paf or args.asa_method == SYNTENY_GUIDED) else "skipped"
    postprocess_trace.append(weak_stage)
    before_final_noise_blocks = list(all_blocks)
    if args.final_noise_filter and (not args.auto_tune_paf or args.asa_method == SYNTENY_GUIDED):
        before_final_noise = len(all_blocks)
        all_blocks, final_noise_rows, final_noise_info = filter_non_dominant_noise_by_dominant_pairs(
            all_blocks,
            dominant_chr_pair_keys=all_dominant_chr_pair_keys,
            pair_params=pair_filter_params,
            continuity_gap_bp=args.final_noise_continuity_gap,
            borderline_ratio=args.final_noise_borderline_ratio,
            never_filter_to_zero=True,
        )
        write_final_noise_filter_report(final_noise_rows, final_noise_filter_tsv)
        print(
            f"[final noise filter] {len(all_blocks):,} / {before_final_noise:,}; "
            f"status={final_noise_info.get('status')} "
            f"kept_pairs={final_noise_info.get('kept_pairs')} "
            f"dropped_pairs={final_noise_info.get('dropped_pairs')} "
            f"dominant_pairs={len(all_dominant_chr_pair_keys)} "
            f"continuity_gap={args.final_noise_continuity_gap} "
            f"borderline_ratio={args.final_noise_borderline_ratio}",
            file=sys.stderr,
        )
        print(f"[final noise filter report] {final_noise_filter_tsv}", file=sys.stderr)
    else:
        print("[final noise filter] disabled", file=sys.stderr)

    noise_stage = _stage(before_final_noise_blocks, all_blocks, "final_noise_cleanup", reason="dominant_pair_noise", seed=args.seed)
    noise_stage["status"] = "applied" if args.final_noise_filter and (not args.auto_tune_paf or args.asa_method == SYNTENY_GUIDED) else "skipped"
    postprocess_trace.append(noise_stage)
    from .autotune import evaluate_final_metrics
    for stage, before_stage, after_stage in ((weak_stage, before_weak_clean, before_final_noise_blocks),
                                              (noise_stage, before_final_noise_blocks, all_blocks)):
        stage["scores_before_by_pair"], stage["scores_after_by_pair"], stage["score_changes_by_pair"] = {}, {}, {}
        for pair_index, parameters in pair_filter_params.items():
            if args.asa_method in (*RETENTION_METHODS, "score"):
                # These cleanup stages are skipped; the selected solver score is unchanged.
                a_score = z_score = parameters.get("absolute_score")
            else:
                baseline = [b for b in raw_blocks if b["pair"] == pair_index]
                options = dict(target_chr_fill=args.target_chr_fill, min_coverage=args.auto_min_coverage,
                               dominant_chr_pair_keys=parameters.get("dominant_chr_pair_keys"))
                a_score = evaluate_final_metrics([b for b in before_stage if b["pair"] == pair_index], baseline, parameters, **options)["absolute_score"]
                z_score = evaluate_final_metrics([b for b in after_stage if b["pair"] == pair_index], baseline, parameters, **options)["absolute_score"]
            stage["scores_before_by_pair"][str(pair_index)] = a_score
            stage["scores_after_by_pair"][str(pair_index)] = z_score
            stage["score_changes_by_pair"][str(pair_index)] = z_score - a_score if a_score is not None and z_score is not None else None
    (outdir / f"{prefix}.asa_postprocess_trace.json").write_text(json.dumps(dict(method=args.asa_method, stages=postprocess_trace), indent=2) + "\n")

    # Drawing caps may remove a flank or an intervening anchor. They must not
    # create a new biological adjacency, or erase an event from the evidence table.
    before_drawing_cap = list(all_blocks)
    evidence_blocks = (raw_blocks if args.event_input == "pre-prune" else all_blocks) if args.detect_sv else None
    if args.auto_tune_paf and args.cap_to_target_blocks and len(all_blocks) > args.target_blocks:
        before_cap = len(all_blocks)
        # First cap each adjacent pair to the pair target, then enforce the total target while preserving pair coverage.
        all_blocks = limit_blocks_per_adjacent_pair(all_blocks, pair_target_blocks)
        all_blocks = limit_blocks_balanced_by_pair(all_blocks, args.target_blocks, n)
        pair_cov_after_cap, pair_counts_after_cap = adjacent_pair_coverage(all_blocks, n)
        print(
            f"[blocks after balanced cap-to-target] {len(all_blocks):,} / {before_cap:,}; "
            f"target={args.target_blocks:,} pair_target={pair_target_blocks:,} "
            f"adjacent_pair_coverage={pair_cov_after_cap:.4f} pair_counts={pair_counts_after_cap}",
            file=sys.stderr,
        )
    else:
        all_blocks = limit_blocks(all_blocks, args.max_blocks)
        pair_cov_drawn, pair_counts_drawn = adjacent_pair_coverage(all_blocks, n)
        print(
            f"[blocks drawn] {len(all_blocks):,}; "
            f"adjacent_pair_coverage={pair_cov_drawn:.4f} pair_counts={pair_counts_drawn}",
            file=sys.stderr,
        )

    if args.auto_tune_paf:
        drawing_by_pair = {}
        for pair_index, parameters in pair_filter_params.items():
            protected = {tuple(k) for k in parameters.get("protected_chr_pair_keys", [])}
            admission = parameters.get("admission", {})
            baseline = [b for b in raw_blocks if b["pair"] == pair_index]
            if admission.get("stage") == "explicit_user_min_block_admission":
                baseline = [b for b in baseline if int(b.get("alnLen", 0) or 0) >= int(admission.get("min_block", 0) or 0)]
            minimum, ratios = _retention([b for b in all_blocks if b["pair"] == pair_index],
                                        baseline, protected)
            drawing_by_pair[str(pair_index)] = dict(minimum_retention=minimum, constraint_ratios=ratios,
                                                     retention_baseline="post_explicit_min_block_admission"
                                                     if admission.get("stage") == "explicit_user_min_block_admission"
                                                     else "asa_input")
        minimum = min((r["minimum_retention"] for r in drawing_by_pair.values()), default=1.0)
        ratios = {f"pair:{p}:{key}": value for p, result in drawing_by_pair.items() for key, value in result["constraint_ratios"].items()}
        drawing_trace = _stage(before_drawing_cap, all_blocks, "drawing_cap", reason="explicit_drawing_cap", seed=args.seed)
        drawing_trace.update(method=args.asa_method, minimum_input_retention=minimum, per_adjacent_pair=drawing_by_pair,
                             constraint_feasible=minimum + 1e-12 >= args.asa_retention,
                             constraint_ratios=ratios,
                             note="Drawing caps are user-requested display operations; constrained ASA guarantees apply before drawing caps.")
        (outdir / f"{prefix}.asa_drawing_trace.json").write_text(json.dumps(drawing_trace, indent=2) + "\n")
    write_chr_pair_count_tsv(all_blocks, chr_pair_count_tsv)
    write_chr_pair_dominance_tsv(all_blocks, chr_pair_dominance_tsv)
    write_chromosome_correspondence_tsv(all_blocks, chromosome_correspondence_tsv)
    print(f"[chr-pair block counts] {chr_pair_count_tsv}", file=sys.stderr)
    print(f"[chr-pair dominance] {chr_pair_dominance_tsv}", file=sys.stderr)
    print(f"[chromosome correspondence] {chromosome_correspondence_tsv}", file=sys.stderr)

    output_metrics = []
    for i in range(n - 1):
        stages = {}
        for stage, collection in (("before_drawing_cap", before_drawing_cap), ("drawn", all_blocks)):
            selected = [b for b in collection if b["pair"] == i]
            stages[stage] = dict(preset_coverage_metrics(selected, records_kept[i], records_kept[i+1]),
                                 blocks=len(selected), alignment_column_sum=sum(b["alnLen"] for b in selected))
        output_metrics.append(dict(pair=i, upper=labels[i], lower=labels[i+1], stages=stages))
    (outdir / f"{prefix}.output_metrics.json").write_text(json.dumps(dict(
        coordinate_system="0-based half-open", pairs=output_metrics,
        coverage_definition="Unweighted mean of per-chromosome interval-union bp / length, including zero on the selected inventory",
        alignment_sum_definition="Sum of PAF alignment columns, may include overlapping or repeated alignments",
        truth_status="No independent truth labels; no biological precision or recall is estimated"), indent=2) + "\n")

    sv_events = []
    if args.detect_sv:
        scope = ("retained_after_filtering_before_final_drawing_cap" if args.event_input == "retained" else
                 "selected_paf_before_plot_filters")
        if args.sv_mode == "typed-experimental":
            from .typed_run import call_and_report as typed_call_and_report
            print("[typed SV] Experimental native-PAF evidence before plot filters; legacy --event-input/size options do not select this profile.", file=sys.stderr)
            sv_events = typed_call_and_report(paf_files, records_all, records_kept, labels, all_blocks, args, outdir / prefix)
        else:
            sv_events = call_and_report(evidence_blocks, all_blocks, args, outdir / prefix, scope, paf_files,
                                       fasta_paths=genome_paths if args.event_input == "pre-prune" else None,
                                       inversion_blocks=all_blocks,
                                       expected_pairs=[dict(pair=i, upper=labels[i], lower=labels[i+1]) for i in range(n-1)])
            sv_tsv = outdir / f"{prefix}.sv_summary.tsv"
            write_sv_summary_tsv(sv_events, sv_tsv)
        print(f"[event evidence] {len(sv_events)} candidates on {len(evidence_blocks)} blocks ({scope}); "
              "not breakpoint-resolved calls", file=sys.stderr)

    if not all_blocks:
        raise RuntimeError("No blocks passed filters. Requested event audit was written; no drawable map.")

    # Matched IDs per row
    matched = [set() for _ in range(n)]
    for b in all_blocks:
        matched[b["pair"]].add(b["upper"])
        matched[b["pair"] + 1].add(b["lower"])

    if args.order == "synteny":
        row_orders = choose_synteny_orders(records_kept, matched, all_blocks, all_dominant_chr_pair_keys)
        print("[order] dominant-chain synteny-aware row ordering enabled", file=sys.stderr)
    else:
        row_orders = [choose_order(records_kept[i], matched[i], args.order) for i in range(n)]
        print(f"[order] {args.order}", file=sys.stderr)

    genomes = []
    for i in range(n):
        rec_map = {r["seq_id"]: r for r in records_kept[i]}
        row_records = [rec_map[x] for x in row_orders[i] if x in rec_map]
        genomes.append({"label": labels[i], "records": row_records})

    init_turns = parse_turn_spec_multi(args.turn, labels, n)
    # Remove unresolved chromosome names, but warn.
    clean_turns = []
    for i in range(n):
        valid = {r["seq_id"] for r in genomes[i]["records"]}
        requested = init_turns.get(i, set())
        missing = sorted(requested - valid)
        if missing:
            print(f"[warning] --turn names not found in row {i} ({labels[i]}): {','.join(missing)}", file=sys.stderr)
        clean_turns.append(requested & valid)

    if args.height and args.height > 0:
        height = args.height
    else:
        height = args.top_y + args.row_gap * (n - 1) + 170

    row_ys = [args.top_y + i * args.row_gap for i in range(n)]
    # V3 excludes non-syntenic evidence from the direction vote even when labels are not exported.
    orientation_events = []
    if all_dominant_chr_pair_keys:
        orientation_events = _v9_layout_events(
            all_blocks,
            min_inv_size=1_000_000,  # frozen V3 layout vote, independent of calling threshold
            min_fusion_size=args.min_partner_coverage,
            min_gap_size=args.min_gap_size,
        )
    if not args.detect_sv:
        print("[sv output] disabled; using V3 display orientation", file=sys.stderr)

    if args.detect_sv:
        annotate_blocks_with_sv_events([*evidence_blocks,*all_blocks], sv_events)
    clean_turns, auto_turn_actions = auto_turn_bottom_chromosomes_for_syn_orientation(
        all_blocks,
        clean_turns,
        all_dominant_chr_pair_keys,
        labels,
        excluded_block_ids={
            id(block) for event in orientation_events for block in event.support_blocks
        },
    )
    if auto_turn_actions:
        for action in auto_turn_actions:
            print(
                "[auto turn] "
                f"row={action['row']} label={action['label']} chr={action['chr']} "
                f"action={action['action']} "
                f"syn_fraction={action['syn_fraction']:.3f} "
                f"displayed_reverse_fraction={action['reverse_fraction']:.3f}",
                file=sys.stderr,
            )
    else:
        print("[auto turn] no dominant SYN-oriented chromosome needed display flipping", file=sys.stderr)
    write_blocks_tsv(all_blocks, blocks_tsv)

    automatic_annotation = None
    if auto_centromeres:
        from .centromere_auto import discover_easycen
        automatic_annotation = discover_easycen(
            [{"path": path, "label": label, "records": genome["records"]}
             for path, label, genome in zip(genome_paths, labels, genomes)], outdir, prefix)
    overlay = load_and_report(annotation_path or automatic_annotation, genomes, all_blocks, outdir / prefix)
    if overlay and overlay["regions"]:
        if args.centromere_matrices:
            from .centromere_moddotplot import native_self_matrices, split_imported_matrices
            imported = json.loads(Path(args.centromere_matrices).read_text(encoding="utf-8"))
            matrices, missing_regions = split_imported_matrices(imported, overlay["regions"])
            if missing_regions:
                matrices.extend(native_self_matrices(
                    html_file, missing_regions, dict(zip(labels, genome_paths))))
        else:
            from .centromere_moddotplot import native_self_matrices
            matrices = native_self_matrices(html_file, overlay["regions"], dict(zip(labels, genome_paths)))
        from .region_companions import write_companions
        write_companions(html_file, overlay, genomes, all_blocks, clean_turns, matrices)
    from .sv import unplotted_inversion_links
    html = build_html(
        inversion_links=unplotted_inversion_links(sv_events, all_blocks)
        if args.detect_sv and args.sv_mode == "legacy" and not (args.max_blocks or args.cap_to_target_blocks) else (),
        genomes=genomes,
        blocks=[{k: v for k, v in b.items() if not k.startswith("_asa_")} for b in all_blocks],
        init_turns=clean_turns,
        title=args.title,
        width=args.width,
        height=height,
        margin_left=args.margin_left,
        margin_right=args.margin_right,
        row_ys=row_ys,
        bar_height=args.bar_height,
        gap_ratio=args.gap_ratio,
        curvature=args.curvature,
        link_opacity=args.link_opacity,
        min_line_width=args.min_line_width,
        max_line_width=args.max_line_width,
        wide_ribbon_threshold=args.wide_ribbon_threshold,
        sv_events=sv_events,
        colors=args.color_config,
        dominant_chr_pair_keys=all_dominant_chr_pair_keys,
        centromeres=overlay,
        feature_tracks=load_feature_tracks(args.feature_bed, genomes) if args.feature_bed else None,
        show_sv_controls=args.detect_sv,
        chromosome_order=args.order,
    )

    if args.region_manifest:
        from .region_cli import export_region, link_overview
        region_file = outdir / (prefix + ".complex.html")
        html = link_overview(html, region_file.name)
        export_region(args.region_manifest, region_file, html_file.name, native_blocks=all_blocks if args.detect_sv else ())
        print(f"Complex-region view: {region_file}", file=sys.stderr)
    html_file.write_text(html, encoding="utf-8")

    external_table = run_external_callers(callers, caller_exes, genome_paths, labels, caller_inputs, args, outdir / prefix)
    if external_table is not None:
        external_sv = load_files([str(external_table)], labels, records_all, "tsv")
        if imported_sv is None:
            imported_sv = external_sv
        else:
            from .sv_import import merge_bundles
            imported_sv = merge_bundles(imported_sv, external_sv)

    if imported_sv is not None:
        companion_pages = []
        if overlay and overlay["regions"]:
            companion_pages.extend([html_file.with_suffix(".regions.html"), html_file.with_suffix(".centromere.html")])
        if args.region_manifest:
            companion_pages.append(outdir / (prefix + ".complex.html"))
        attach_imports(html_file, imported_sv, all_blocks, paf_files, sv_events, labels,
                       evidence_blocks=raw_blocks, companions=companion_pages)
        print(f"[imported SV] {len(imported_sv['events'])} records; {html_file}", file=sys.stderr)

    record_resolution(effective_configuration, "resolved_after_rendering",
                      initial_loaded_order=[[r["seq_id"] for r in g["records"]] for g in genomes],
                      order_provenance="Input to HTML; actual browser placement is in SVG metadata autokys-render-trace and Export layout trace JSON",
                      display_turns=[sorted(turn) for turn in clean_turns],
                      auto_turn_actions=auto_turn_actions,
                      height=height, margin_left=args.margin_left)
    write_json(outdir / f"{prefix}.effective_config.json", effective_configuration)
    run_manifest["configuration"] = effective_configuration
    (outdir / f"{prefix}.run_manifest.json").write_text(json.dumps(run_manifest, indent=2, default=str) + "\n")

    print("[done]", file=sys.stderr)
    print(f"HTML: {html_file}", file=sys.stderr)
    print(f"Blocks: {blocks_tsv}", file=sys.stderr)
    print(f"Chr-pair counts: {chr_pair_count_tsv}", file=sys.stderr)
    print(f"Chromosome correspondence: {chromosome_correspondence_tsv}", file=sys.stderr)
    print(f"Selected preset: {selected_preset}", file=sys.stderr)
    print(f"Preset selection report: {preset_selection_tsv}", file=sys.stderr)
    if args.auto_tune_paf:
        print(f"Auto-tune report: {auto_tune_tsv}", file=sys.stderr)
        print(f"Optimizer selected steps: {optimizer_selected_steps_tsv}", file=sys.stderr)
        print(f"Optimizer trace PDF: {optimizer_trace_pdf}", file=sys.stderr)
        print(f"Partner pruning report: {partner_pruning_tsv}", file=sys.stderr)
        print(f"Dropped partner blocks: {dropped_partner_blocks_tsv}", file=sys.stderr)
        print(f"Initial chr block counts: {initial_chr_block_counts_tsv}", file=sys.stderr)
    if args.clean_weak_pairs and (not args.auto_tune_paf or args.asa_method == SYNTENY_GUIDED):
        print(f"Dropped weak chr-pairs: {dropped_chr_pair_tsv}", file=sys.stderr)
        print(f"Chr-pair dominance: {chr_pair_dominance_tsv}", file=sys.stderr)
    weak_stage = _stage(before_weak_clean, all_blocks, "weak_pair_cleanup", reason="dominant_pair_weak_link", seed=args.seed)
    weak_stage["status"] = "applied" if args.clean_weak_pairs and (not args.auto_tune_paf or args.asa_method == SYNTENY_GUIDED) else "skipped"
    postprocess_trace.append(weak_stage)
    before_final_noise_blocks = list(all_blocks)
    if args.final_noise_filter and (not args.auto_tune_paf or args.asa_method == SYNTENY_GUIDED):
        print(f"Final noise filter report: {final_noise_filter_tsv}", file=sys.stderr)
    for i, paf in enumerate(paf_files):
        print(f"PAF pair {i}: {paf}", file=sys.stderr)


if __name__ == "__main__":
    main()
