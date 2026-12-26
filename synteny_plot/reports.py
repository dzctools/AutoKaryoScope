# -*- coding: utf-8 -*-
"""TSV report writers."""

from pathlib import Path

from .filters import (PARTNER_RANK_FIELDS, _rank_chr_partner_pairs, count_chr_pair_blocks,
                      summarize_chr_pair_dominance)
from .utils import natural_key

def write_blocks_tsv(blocks, path):
    with Path(path).open("w") as out:
        out.write(
            "pair\tupper_genome\tlower_genome\t"
            "upper_chr\tupper_start\tupper_end\tupper_len\t"
            "lower_chr\tlower_start\tlower_end\tlower_len\t"
            "strand\taln_len\tidentity\tmapq\tpaf_type\tpaf_line\talignment_id\n"
        )
        for b in blocks:
            out.write(
                f"{b['pair']}\t{b['upperGenome']}\t{b['lowerGenome']}\t"
                f"{b['upper']}\t{b['upperStart']}\t{b['upperEnd']}\t{b['upperLen']}\t"
                f"{b['lower']}\t{b['lowerStart']}\t{b['lowerEnd']}\t{b['lowerLen']}\t"
                f"{b['strand']}\t{b['alnLen']}\t{b['identity']:.5f}\t{b['mapq']}\t"
                f"{b.get('pafType', '')}\t{b.get('pafLine', '')}\t{b.get('alignmentId', '')}\n"
            )


def write_drawing_summary(path, before, after, protected, args, n_genomes, *, pair_parameters=None):
    """All adjacent pairs, including empty or completely hidden rows."""
    pair_limit = args.block_limit if args.block else 0
    targets = args.auto_tune_paf and args.cap_to_target_blocks
    if targets and args.target_blocks_per_pair:
        pair_limit = min(pair_limit or args.target_blocks_per_pair, args.target_blocks_per_pair)
    rows = [dict(pair=i, strategy=args.block_strategy, pair_limit=pair_limit,
                 target_total=args.target_blocks if targets else 0, max_blocks=args.max_blocks,
                 filtered=0, drawn=0, hidden=0, protected=0, protected_drawn=0,
                 protected_hidden=0, proxy_filtered=0, proxy_drawn=0)
            for i in range(n_genomes-1)]
    candidates = set()
    for row in rows:
        policy = (pair_parameters or {}).get(row["pair"], {}).get("local_protection", {})
        ids = policy.get("candidate_alignment_ids", policy.get("protected_alignment_ids", ()))
        candidates.update(ids)
        row.update(K_candidates=len(ids), K_filtered=0, K_drawn=0,
                   budget_locks=policy.get("budget_lock_count", 0),
                   proxy_locks=policy.get("proxy_lock_count", 0))
    for objects, count, k in ((before, "filtered", "protected"), (after, "drawn", "protected_drawn")):
        for b in objects:
            row = rows[b["pair"]]
            row[count] += 1
            row[k] += int(b["alignmentId"] in protected)
            row["K_" + count] += int(b["alignmentId"] in candidates)
            row["proxy_"+count] += int(not (b.get("_asa_segments") or b.get("_asa_display", {}).get("_asa_segments")))
    with Path(path).open("w") as out:
        out.write("\t".join(rows[0])+"\n")
        for row in rows:
            row["hidden"] = row["filtered"] - row["drawn"]
            row["protected_hidden"] = row["protected"] - row["protected_drawn"]
            out.write("\t".join(map(str, row.values()))+"\n")
    return rows


def write_chr_pair_dominance_tsv(blocks, path):
    stat = summarize_chr_pair_dominance(blocks)
    rows = sorted(
        stat.values(),
        key=lambda x: (x["pair"], natural_key(x["upper"]), x["upper_rank"], natural_key(x["lower"]))
    )
    fields = [
        "pair", "upperGenome", "lowerGenome", "upper", "lower",
        "block_count", "aln_sum",
        "upper_rank", "upper_ratio", "upper_count_ratio",
        "lower_rank", "lower_ratio", "lower_count_ratio",
    ]
    with Path(path).open("w") as out:
        out.write("\t".join(fields) + "\n")
        for x in rows:
            row = []
            for f in fields:
                v = x.get(f, "")
                if isinstance(v, float):
                    v = f"{v:.6f}"
                row.append(str(v))
            out.write("\t".join(row) + "\n")


def write_chr_pair_count_tsv(blocks, path):
    stat = count_chr_pair_blocks(blocks)
    rows = sorted(
        stat.values(),
        key=lambda x: (x["pair"], natural_key(x["upper"]), -x["block_count"], natural_key(x["lower"]))
    )
    with Path(path).open("w") as out:
        out.write("pair\tupper_genome\tlower_genome\tupper_chr\tlower_chr\tblock_count\taln_sum\n")
        for x in rows:
            out.write(
                f"{x['pair']}\t{x['upperGenome']}\t{x['lowerGenome']}\t"
                f"{x['upper']}\t{x['lower']}\t{x['block_count']}\t{x['aln_sum']}\n"
            )


def write_chromosome_correspondence_tsv(blocks, path):
    rows = list(_rank_chr_partner_pairs(blocks).values())
    best_by_upper = {(r["pair"], r["upper"]): r for r in rows if r["upper_partner_rank"] == 1}
    best_by_lower = {(r["pair"], r["lower"]): r for r in rows if r["lower_partner_rank"] == 1}

    fields = [
        "pair", "upper_genome", "lower_genome",
        "upper_chr", "best_lower_chr",
        "block_count", "aln_sum",
        "reciprocal_best", "lower_best_upper_chr", *PARTNER_RANK_FIELDS,
    ]
    out_rows = []
    for row in best_by_upper.values():
        lower_best = best_by_lower[row["pair"], row["lower"]]
        lower_best_upper = lower_best.get("upper", "")
        out_rows.append({
            "pair": row["pair"],
            "upper_genome": row["upperGenome"],
            "lower_genome": row["lowerGenome"],
            "upper_chr": row["upper"],
            "best_lower_chr": row["lower"],
            "block_count": row["block_count"],
            "aln_sum": row["aln_sum"],
            "reciprocal_best": int(lower_best_upper == row["upper"]),
            "lower_best_upper_chr": lower_best_upper,
            **{k: row[k] for k in PARTNER_RANK_FIELDS},
        })

    out_rows = sorted(
        out_rows,
        key=lambda x: (int(x["pair"]), natural_key(x["upper_chr"]), natural_key(x["best_lower_chr"]))
    )
    with Path(path).open("w") as out:
        out.write("\t".join(fields) + "\n")
        for row in out_rows:
            out.write("\t".join(str(row.get(f, "")) for f in fields) + "\n")


def write_dropped_chr_pair_tsv(dropped, path):
    fields = [
        "pair", "upperGenome", "lowerGenome", "upper", "lower",
        "block_count", "aln_sum",
        "upper_rank", "upper_ratio", "lower_rank", "lower_ratio",
        "reason", *PARTNER_RANK_FIELDS,
    ]
    with Path(path).open("w") as out:
        out.write("\t".join(fields) + "\n")
        for x in dropped:
            row = []
            for f in fields:
                v = x.get(f, "")
                if isinstance(v, float):
                    v = f"{v:.6f}"
                row.append(str(v))
            out.write("\t".join(row) + "\n")


def write_final_noise_filter_report(rows, path):
    fields = [
        "pair", "upperGenome", "lowerGenome", "upper", "lower",
        "block_count", "aln_sum",
        "current_block_count", "rescued_blocks", "blocks_after_rescue",
        "upper_fill_rate", "lower_fill_rate", "max_fill_rate",
        "min_fill_rate", "min_dominant_blocks", "dominant_partner",
        "block_protected", "fill_protected",
        "upper_block_rank", "lower_block_rank",
        "upper_partner_count", "lower_partner_count",
        "upper_max_block_count", "lower_max_block_count",
        "upper_block_ratio", "lower_block_ratio",
        "min_pair_blocks", "keep_top_partners", "min_block_ratio",
        "non_continuous", "continuity_gap_bp", "borderline_ratio",
        "min_block", "min_pair_aln", "min_identity", "min_mapq",
        "median_aln", "max_aln", "min_obs_identity", "min_obs_mapq",
        "status", "reason",
    ]
    with Path(path).open("w") as out:
        out.write("\t".join(fields) + "\n")
        for x in rows:
            row = []
            for f in fields:
                v = x.get(f, "")
                if isinstance(v, float):
                    v = f"{v:.6f}"
                row.append(str(v))
            out.write("\t".join(row) + "\n")


def write_dominant_chr_pair_init_tsv(rows, path):
    fields = [
        "adjacent_pair", "pair_label", "preset",
        "pair", "upper", "lower",
        "dominant_aln_sum", "dominant_block_count",
        "representative_upper_start", "representative_upper_end",
        "representative_lower_start", "representative_lower_end",
        "representative_aln_len", "representative_identity", "representative_mapq",
    ]
    with Path(path).open("w") as out:
        out.write("\t".join(fields) + "\n")
        for x in rows:
            row = []
            for f in fields:
                v = x.get(f, "")
                if isinstance(v, float):
                    v = f"{v:.6f}"
                row.append(str(v))
            out.write("\t".join(row) + "\n")


def write_partner_pruning_report(rows, path):
    fields = [
        "adjacent_pair", "preset", "pair_label", "pair", "upperGenome", "lowerGenome",
        "upper", "lower", "block_count", "aln_sum",
        "upper_block_rank", "lower_block_rank",
        "max_partners_per_chr", "partner_cap_mode", "status", "reason",
        "asa_pair_support", "support_ratio", "exclusive_projection", "coordinate_mode",
        "exact_records", "approximate_records", "exact_union_bp", "exact_paired_bp",
        "exact_redundant_bp", "approximate_union_bp", "approximate_total_bp",
        "approximate_redundant_bp", "exact_unstranded_union_bp", "exact_unstranded_redundant_bp",
        "cross_direction_intersections_bp", "exact_definition", "cross_stratum_overlap",
        *PARTNER_RANK_FIELDS,
    ]
    with Path(path).open("w") as out:
        out.write("\t".join(fields) + "\n")
        for x in rows:
            row = []
            for f in fields:
                v = x.get(f, "")
                if isinstance(v, float) and f not in {"support_ratio", "asa_pair_support"}:
                    v = f"{v:.6f}"
                row.append(str(v))
            out.write("\t".join(row) + "\n")


def write_dropped_partner_blocks_tsv(blocks, path):
    fields = [
        "adjacent_pair", "preset", "pair_label", "pair",
        "upperGenome", "lowerGenome",
        "upper", "upperStart", "upperEnd", "upperLen",
        "lower", "lowerStart", "lowerEnd", "lowerLen",
        "strand", "alnLen", "identity", "mapq",
        "upper_block_rank", "lower_block_rank", "chr_pair_block_count", "chr_pair_aln_sum",
        "source_block_index_after_filters", "reason", *PARTNER_RANK_FIELDS,
    ]
    with Path(path).open("w") as out:
        out.write("\t".join(fields) + "\n")
        for b in blocks:
            row = []
            for f in fields:
                v = b.get(f, "")
                if isinstance(v, float):
                    v = f"{v:.6f}"
                row.append(str(v))
            out.write("\t".join(row) + "\n")


def write_chr_block_counts_tsv(rows, path):
    fields = [
        "adjacent_pair", "preset", "pair_label", "stage", "row_role",
        "genome", "chr", "block_count", "partner_count", "aln_sum",
    ]
    with Path(path).open("w") as out:
        out.write("\t".join(fields) + "\n")
        for x in rows:
            out.write("\t".join(str(x.get(f, "")) for f in fields) + "\n")


def write_auto_tune_report(history, path):
    fields = [
        "adjacent_pair", "pair_label", "preset", "round", "stage", "changed_param",
        "min_block", "min_identity", "min_mapq", "min_pair_aln", "min_pair_blocks",
        "max_bottom_per_top", "max_partners_per_chr", "partner_cap_mode",
        "target_blocks", "raw_blocks", "blocks_before_partner_prune",
        "dropped_by_partner_cap", "blocks", "scored_blocks", "noise_ratio",
        "noise_filter_status", "dominant_blocks", "non_dominant_blocks",
        "delta_dominant_blocks", "delta_noise_blocks",
        "delta_dominant_aln", "delta_noise_aln", "net_gain",
        "best_blocks", "best_scored_blocks", "accepted", "is_best",
        "delta", "temperature", "target_reached", "reached_target",
        "stopped", "stop_reason",
        "rescue_rounds", "rescue_action", "guard_action",
        "init_method", "init_dominant_pairs", "init_representative_blocks",
        "init_min_block", "init_min_identity", "init_min_mapq",
        "init_min_pair_aln", "init_min_pair_blocks",
        "fill_mode_block_threshold", "score_mode", "block_mode", "block_limit",
        "chr_fill_target", "chr_fill_min", "chr_fill_mean",
        "chr_fill_pass_fraction", "chr_fill_pass_count", "chr_fill_total_chr",
        "coverage", "score",
        "seed", "score_kind", "score_direction", "score_comparison_scope", "absolute_score",
        "nonempty", "block_target_reached", "target_semantics", "noise_ratio_scope",
        "current_score", "current_blocks", "current_scored_blocks", "current_nonempty", "current_target_reached",
        "historical_best_score", "historical_best_round", "historical_best_blocks", "historical_best_scored_blocks",
        "auto_noise_filter", "auto_noise_continuity_gap", "auto_noise_borderline_ratio", "auto_noise_never_filter_to_zero",
        "asa_method", "proposal", "admitted_blocks", "canonical_blocks", "dropped_partner_blocks",
        "asa_retention", "asa_pair_support", "minimum_retention", "feasible", "selected", "fallback_to_input",
        "local_protection_status", "local_protected_count", "local_missing_count",
        "ml_target", "ml_target_met", "ml_reduction",
        "reduction", "reduction_target", "reduction_met", "protection", "fit_status",
        "cluster_fallback", "soft_retention", "relaxed_deletions", "below_95",
        "reduction_locked", "skipped_paired", "skipped_axis",
    ]
    with Path(path).open("w") as out:
        out.write("\t".join(fields) + "\n")
        for x in history:
            local = x.get("local_protection") or {}
            x = dict(x, reached_target=x.get("reached_target", x.get("target_reached", "")),
                     local_protection_status=local.get("status", ""),
                     local_protected_count=local.get("protected_count", ""),
                     local_missing_count=local.get("missing_count", ""))
            row = []
            for f in fields:
                v = x.get(f, "")
                if v is None:
                    v = ""
                if isinstance(v, float) and f not in {"minimum_retention", "asa_retention", "asa_pair_support"}:
                    v = f"{v:.6f}"
                row.append(str(v))
            out.write("\t".join(row) + "\n")


def write_optimizer_selected_steps_tsv(history, path):
    rows = [x for x in history if int(x.get("accepted", 0) or 0) == 1]
    return write_auto_tune_report(rows, path)


def write_optimizer_trace_pdf(history, path):
    path = Path(path)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.backends.backend_pdf import PdfPages
    except Exception as exc:
        path.with_suffix(".plot_error.txt").write_text(
            f"Cannot import matplotlib for PDF plotting: {exc}\n",
            encoding="utf-8",
        )
        return False

    if not history:
        path.with_suffix(".plot_error.txt").write_text("No optimizer history rows to plot.\n", encoding="utf-8")
        return False

    grouped = {}
    for row in history:
        key = (row.get("adjacent_pair", ""), row.get("pair_label", ""), row.get("preset", ""))
        grouped.setdefault(key, []).append(row)

    with PdfPages(path) as pdf:
        for (pair, pair_label, preset), rows in sorted(grouped.items(), key=lambda x: x[0]):
            rows = sorted(rows, key=lambda x: int(x.get("round", 0) or 0))
            x = [int(r.get("round", 0) or 0) for r in rows]
            blocks = [float(r.get("blocks", 0) or 0) for r in rows]
            best_blocks = [float(r["best_blocks"]) if r.get("best_blocks") is not None else float("nan") for r in rows]
            before_prune = [float(r.get("blocks_before_partner_prune", 0) or 0) for r in rows]
            accepted_x = [int(r.get("round", 0) or 0) for r in rows if int(r.get("accepted", 0) or 0) == 1]
            accepted_y = [float(r.get("blocks", 0) or 0) for r in rows if int(r.get("accepted", 0) or 0) == 1]
            target = float(rows[-1].get("target_blocks", 0) or 0)

            fig, ax = plt.subplots(figsize=(11, 7))
            ax.plot(x, before_prune, color="#9aa0a6", linewidth=1.2, label="blocks before partner prune")
            ax.plot(x, blocks, color="#1f77b4", linewidth=1.4, label="trial blocks")
            ax.plot(x, best_blocks, color="#2ca02c", linewidth=2.0, label="best/accepted blocks")
            if accepted_x:
                ax.scatter(accepted_x, accepted_y, color="#d62728", s=14, label="accepted steps")
            if target > 0:
                ax.axhline(target, color="black", linestyle="--", linewidth=1, label=f"target {int(target)}")
            ax.set_title(f"AutoKaryoScope optimizer block trace: pair {pair} {pair_label} {preset}")
            ax.set_xlabel("round")
            ax.set_ylabel("block count")
            ax.grid(True, alpha=0.25)
            ax.legend()
            pdf.savefig(fig)
            plt.close(fig)

            fig, ax = plt.subplots(figsize=(11, 5))
            score = [float(r.get("score", 0) or 0) for r in rows]
            coverage = [float(r.get("coverage", 0) or 0) for r in rows]
            ax.plot(x, score, color="#9467bd", label="score")
            ax.set_xlabel("round")
            ax.set_ylabel("score")
            ax.grid(True, alpha=0.25)
            ax2 = ax.twinx()
            ax2.plot(x, coverage, color="#ff7f0e", label="coverage")
            ax2.set_ylabel("coverage")
            lines, labels = ax.get_legend_handles_labels()
            lines2, labels2 = ax2.get_legend_handles_labels()
            ax.legend(lines + lines2, labels + labels2, loc="best")
            ax.set_title(f"AutoKaryoScope score/coverage trace: pair {pair} {pair_label} {preset}")
            pdf.savefig(fig)
            plt.close(fig)

    return True


def write_preset_selection_report(preset_results, selected_preset, path):
    fields = [
        "adjacent_pair", "pair_label", "preset", "raw_blocks", "blocks_before_partner_prune",
        "dropped_partner_blocks", "tuned_blocks", "target_blocks", "reached_target",
        "fill_mode_block_threshold", "score_mode", "block_mode", "block_limit",
        "chr_fill_target", "chr_fill_min", "chr_fill_mean",
        "chr_fill_pass_fraction", "chr_fill_pass_count", "chr_fill_total_chr",
        "score", "coverage", "min_block", "min_identity", "min_mapq",
        "min_pair_aln", "min_pair_blocks", "max_partners_per_chr", "partner_cap_mode", "selected",
        "seed", "nonempty", "mean_union_fill_common_inventory", "matched_chr_fraction_common_inventory",
        "asa_method", "score_kind", "selected_candidate", "minimum_retention", "constraint_feasible",
        "fallback_to_input", "block_target_reached", "admission_status", "admitted_blocks",
        "admission_min_block", "retention_defined",
        "exact_records", "exact_paired_bp", "exact_union_bp", "exact_paired_to_union_ratio",
    ]
    with Path(path).open("w") as out:
        out.write("\t".join(fields) + "\n")
        for x in preset_results:
            bp = x.get("best_params", {}) or {}
            target = int(x.get("target_blocks", 0) or 0)
            selected_flag = int(bool(x.get("selected", False)))
            admission = bp.get("admission", {})
            row = {
                "adjacent_pair": x.get("adjacent_pair", ""),
                "pair_label": x.get("pair_label", ""),
                "preset": x.get("preset", ""),
                "raw_blocks": len(x.get("raw_blocks", [])),
                **{k: bp.get("information_metrics", {}).get(k, "")
                   for k in ("exact_records", "exact_paired_bp", "exact_union_bp")},
                "exact_paired_to_union_ratio": (bp.get("information_metrics", {}).get("exact_paired_to_union_ratio") or "NA"),
                "admission_status": admission.get("status", ""),
                "admitted_blocks": admission.get("admitted_blocks", ""),
                "admission_min_block": admission.get("min_block") if admission.get("min_block") is not None else "",
                "retention_defined": admission.get("retention_defined", ""),
                "blocks_before_partner_prune": len(x.get("before_prune_blocks", [])),
                "dropped_partner_blocks": len(x.get("dropped_partner_blocks", [])),
                "tuned_blocks": len(x.get("blocks", [])),
                "target_blocks": target,
                **{key: bp.get(key, "") for key in ("asa_method", "score_kind", "selected_candidate",
                                                    "minimum_retention", "constraint_feasible", "fallback_to_input")},
                "block_target_reached": int(target > 0 and len(x.get("blocks", [])) >= target),
                "seed": bp.get("seed", ""),
                "nonempty": int(bool(x.get("blocks"))),
                "mean_union_fill_common_inventory": x.get("preset_metrics", {}).get("mean_union_fill", ""),
                "matched_chr_fraction_common_inventory": x.get("preset_metrics", {}).get("matched_chromosome_fraction", ""),
                "reached_target": int(x.get("target_reached", len(x.get("blocks", [])) >= target if target > 0 else 0)),
                "fill_mode_block_threshold": bp.get("fill_mode_block_threshold", ""),
                "score_mode": bp.get("score_mode", ""),
                "block_mode": bp.get("block_mode", ""),
                "block_limit": bp.get("block_limit", ""),
                "chr_fill_target": bp.get("target_chr_fill", bp.get("chr_fill_target", "")),
                "chr_fill_min": bp.get("chr_fill_min", ""),
                "chr_fill_mean": bp.get("chr_fill_mean", ""),
                "chr_fill_pass_fraction": bp.get("chr_fill_pass_fraction", ""),
                "chr_fill_pass_count": bp.get("chr_fill_pass_count", ""),
                "chr_fill_total_chr": bp.get("chr_fill_total_chr", ""),
                "score": f"{float(x.get('score', 0.0)):.6f}",
                "coverage": f"{float(x.get('coverage', 0.0)):.6f}",
                "min_block": bp.get("min_block", ""),
                "min_identity": bp.get("min_identity", ""),
                "min_mapq": bp.get("min_mapq", ""),
                "min_pair_aln": bp.get("min_pair_aln", ""),
                "min_pair_blocks": bp.get("min_pair_blocks", ""),
                "max_partners_per_chr": bp.get("max_partners_per_chr", ""),
                "partner_cap_mode": bp.get("partner_cap_mode", ""),
                "selected": selected_flag,
            }
            out.write("\t".join(str(row.get(f, "")) for f in fields) + "\n")
