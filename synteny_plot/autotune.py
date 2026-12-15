
# -*- coding: utf-8 -*-
"""Adaptive Simulated Annealing auto tuner."""

import math
import random
from collections import defaultdict

from .filters import (
    apply_filter_params,
    collect_matched_chr_ids,
    filter_non_dominant_noise_by_dominant_pairs,
    filter_blocks_by_pair_aln,
    filter_blocks_by_pair_count,
    prune_chr_partners_by_block_count,
    interval_union_length,
    known_mapq,
    mapq_rank,
    passes_mapq,
)

INITIAL_IDENTITY_CEILING = 0.99
REPRESENTATIVE_MIN_ALN_LEN = 1000
CHROMOSOME_MAX_IDENTITY_MIN_FRACTION = 0.50
CHROMOSOME_MAX_MAPQ_MIN_FRACTION = 0.50


def _clip(v, lo, hi, cast=float):
    v = max(lo, min(hi, v))
    return cast(v)


def _filter_low_quality_chromosomes(raw_blocks):
    """
    Remove chromosomes whose best alignment support is too weak before building
    the dominant skeleton.

    A chromosome whose maximum identity is less than half of the global maximum
    is usually a small contaminating contig, mis-assembled fragment, or otherwise
    unsuitable scaffold for estimating strict initial optimizer thresholds. A
    chromosome whose best mapQ is less than half of the dataset's maximum mapQ
    is also removed because it has no confidently placed alignment block for
    skeleton initialization. Unavailable MAPQ cannot supply that support; when
    no defined MAPQ exists anywhere, skip the MAPQ test and report degradation.
    """
    if not raw_blocks:
        return list(raw_blocks), {
            "init_chr_identity_global_max": 0.0,
            "init_chr_identity_threshold": 0.0,
            "init_chr_mapq_global_max": 0,
            "init_chr_mapq_threshold": 0,
            "init_mapq_status": "empty_input",
            "init_unknown_mapq_blocks": 0,
            "init_chr_identity_removed_chromosomes": 0,
            "init_chr_mapq_removed_chromosomes": 0,
            "init_chr_quality_removed_chromosomes": 0,
            "init_chr_identity_removed_blocks": 0,
            "init_chr_mapq_removed_blocks": 0,
            "init_chr_quality_removed_blocks": 0,
        }, set()

    global_max_identity = max(float(b.get("identity", 0.0) or 0.0) for b in raw_blocks)
    defined_mapqs = [known_mapq(b.get("mapq")) for b in raw_blocks]
    defined_mapqs = [q for q in defined_mapqs if q is not None]
    global_max_mapq = max(defined_mapqs, default=0)
    mapq_summary = {
        "init_mapq_status": "defined_mapq" if defined_mapqs else "unknown_only_fallback",
        "init_unknown_mapq_blocks": len(raw_blocks) - len(defined_mapqs),
    }
    identity_threshold = global_max_identity * CHROMOSOME_MAX_IDENTITY_MIN_FRACTION
    mapq_threshold = int(global_max_mapq * CHROMOSOME_MAX_MAPQ_MIN_FRACTION)

    chr_max_identity = {}
    chr_max_mapq = {}
    for b in raw_blocks:
        pair = int(b["pair"])
        identity = float(b.get("identity", 0.0) or 0.0)
        mapq = mapq_rank(b.get("mapq"))
        for chr_key in ((pair, b["upper"]), (pair + 1, b["lower"])):
            if identity > chr_max_identity.get(chr_key, -1.0):
                chr_max_identity[chr_key] = identity
            chr_max_mapq[chr_key] = max(mapq, chr_max_mapq.get(chr_key, -1))

    identity_removed_chr_keys = {
        chr_key
        for chr_key, max_identity in chr_max_identity.items()
        if max_identity < identity_threshold
    }
    mapq_removed_chr_keys = {
        chr_key
        for chr_key, max_mapq in chr_max_mapq.items()
        if defined_mapqs and max_mapq < mapq_threshold
    }
    removed_chr_keys = identity_removed_chr_keys | mapq_removed_chr_keys
    if not removed_chr_keys:
        return list(raw_blocks), {
            "init_chr_identity_global_max": global_max_identity,
            "init_chr_identity_threshold": identity_threshold,
            "init_chr_mapq_global_max": global_max_mapq,
            "init_chr_mapq_threshold": mapq_threshold,
            **mapq_summary,
            "init_chr_identity_removed_chromosomes": 0,
            "init_chr_mapq_removed_chromosomes": 0,
            "init_chr_quality_removed_chromosomes": 0,
            "init_chr_identity_removed_blocks": 0,
            "init_chr_mapq_removed_blocks": 0,
            "init_chr_quality_removed_blocks": 0,
        }, removed_chr_keys

    filtered_blocks = []
    identity_removed_blocks = 0
    mapq_removed_blocks = 0
    removed_blocks = 0
    for b in raw_blocks:
        pair = int(b["pair"])
        upper_key = (pair, b["upper"])
        lower_key = (pair + 1, b["lower"])
        removed_by_identity = upper_key in identity_removed_chr_keys or lower_key in identity_removed_chr_keys
        removed_by_mapq = upper_key in mapq_removed_chr_keys or lower_key in mapq_removed_chr_keys
        if removed_by_identity or removed_by_mapq:
            removed_blocks += 1
            if removed_by_identity:
                identity_removed_blocks += 1
            if removed_by_mapq:
                mapq_removed_blocks += 1
            continue
        filtered_blocks.append(b)

    return filtered_blocks, {
        "init_chr_identity_global_max": global_max_identity,
        "init_chr_identity_threshold": identity_threshold,
        "init_chr_mapq_global_max": global_max_mapq,
        "init_chr_mapq_threshold": mapq_threshold,
        **mapq_summary,
        "init_chr_identity_removed_chromosomes": len(identity_removed_chr_keys),
        "init_chr_mapq_removed_chromosomes": len(mapq_removed_chr_keys),
        "init_chr_quality_removed_chromosomes": len(removed_chr_keys),
        "init_chr_identity_removed_blocks": identity_removed_blocks,
        "init_chr_mapq_removed_blocks": mapq_removed_blocks,
        "init_chr_quality_removed_blocks": removed_blocks,
    }, removed_chr_keys


def _dominant_alignment_initial_state(raw_blocks):
    """
    Build data-driven initial filter thresholds from chromosome-dominant pairs.

    For every chromosome on both rows, the dominant partner is the chromosome pair
    with the largest cumulative aligned length. Each dominant chromosome pair
    contributes one best-quality representative block to the initial skeleton.
    Global thresholds are set from the minima across these representatives, so
    every chromosome contributes its dominant signal without letting weak local
    blocks inside a dominant pair drag the initial filters down.
    """
    raw_block_count = len(raw_blocks)
    raw_blocks, chromosome_quality_summary, removed_chr_keys = _filter_low_quality_chromosomes(raw_blocks)

    pair_stats = {}
    for b in raw_blocks:
        key = (int(b["pair"]), b["upper"], b["lower"])
        stat = pair_stats.setdefault(key, {
            "aln_sum": 0,
            "block_count": 0,
            "blocks": [],
        })
        stat["aln_sum"] += int(b.get("alnLen", 0) or 0)
        stat["block_count"] += 1
        stat["blocks"].append(b)

    if not pair_stats:
        return {
            "state": {
                "min_block": 1000,
                "min_identity": 0.10,
                "min_mapq": 0,
                "min_pair_aln": 0,
                "min_pair_blocks": 0,
                "max_bottom_per_top": 0,
            },
            "summary": {
                "init_method": "dominant_alignment_empty_fallback",
                "init_dominant_pairs": 0,
                "init_representative_blocks": 0,
                "init_raw_blocks_before_chr_identity_filter": raw_block_count,
                "init_raw_blocks_after_chr_identity_filter": 0,
                **chromosome_quality_summary,
            },
            "dominant_chr_pair_keys": [],
            "dominant_chr_pair_records": [],
        }

    dominant_keys = set()
    best_upper = {}
    best_lower = {}
    for key, stat in pair_stats.items():
        pair, upper, lower = key
        upper_chr_key = (pair, upper)
        lower_chr_key = (pair + 1, lower)
        if upper_chr_key not in best_upper or stat["aln_sum"] > pair_stats[best_upper[upper_chr_key]]["aln_sum"]:
            best_upper[upper_chr_key] = key
        if lower_chr_key not in best_lower or stat["aln_sum"] > pair_stats[best_lower[lower_chr_key]]["aln_sum"]:
            best_lower[lower_chr_key] = key

    dominant_keys.update(best_upper.values())
    dominant_keys.update(best_lower.values())

    skeleton_blocks = []
    skeleton_pair_aln = []
    dominant_records = []
    for key in sorted(dominant_keys):
        stat = pair_stats[key]
        display_block = max(
            stat["blocks"],
            key=lambda b: (
                mapq_rank(b.get("mapq")),
                int(b.get("alnLen", 0) or 0),
                float(b.get("identity", 0.0) or 0.0),
            )
        )
        skeleton_blocks.append(display_block)
        skeleton_pair_aln.append(int(display_block.get("alnLen", 0) or 0))
        pair, upper, lower = key
        dominant_records.append({
            "pair": pair,
            "upper": upper,
            "lower": lower,
            "dominant_aln_sum": int(stat.get("aln_sum", 0) or 0),
            "dominant_block_count": int(stat.get("block_count", 0) or 0),
            "representative_upper_start": int(display_block.get("upperStart", 0) or 0),
            "representative_upper_end": int(display_block.get("upperEnd", 0) or 0),
            "representative_lower_start": int(display_block.get("lowerStart", 0) or 0),
            "representative_lower_end": int(display_block.get("lowerEnd", 0) or 0),
            "representative_aln_len": int(display_block.get("alnLen", 0) or 0),
            "representative_identity": float(display_block.get("identity", 0.0) or 0.0),
            "representative_mapq": display_block.get("mapq"),
            "representative_mapq_status": "known" if known_mapq(display_block.get("mapq")) is not None else "unknown",
        })

    # These thresholds are inferred from one best-quality representative per
    # dominant chromosome pair. Taking each minimum independently preserves all
    # chromosome-level dominant signals without using weak local blocks inside
    # an otherwise good chromosome pair as initialization thresholds.
    min_block = max(1, min(int(b.get("alnLen", 0) or 0) for b in skeleton_blocks))
    min_identity = min(
        INITIAL_IDENTITY_CEILING,
        max(0.10, min(float(b.get("identity", 0.0) or 0.0) for b in skeleton_blocks)),
    )
    min_mapq = max(0, min(mapq_rank(b.get("mapq")) for b in skeleton_blocks))
    min_pair_aln = max(0, min(int(x) for x in skeleton_pair_aln))

    state = {
        "min_block": int(min_block),
        "min_identity": float(min_identity),
        "min_mapq": int(min_mapq),
        "min_pair_aln": int(min_pair_aln),
        "min_pair_blocks": 1,
        "max_bottom_per_top": 0,
    }
    summary = {
        "init_method": "chromosome_dominant_alignment",
        "init_dominant_pairs": len(dominant_keys),
        "init_representative_blocks": len(skeleton_blocks),
        "init_raw_blocks_before_chr_identity_filter": raw_block_count,
        "init_raw_blocks_after_chr_identity_filter": len(raw_blocks),
        **chromosome_quality_summary,
        "init_min_block": state["min_block"],
        "init_min_identity": state["min_identity"],
        "init_min_mapq": state["min_mapq"],
        "init_min_pair_aln": state["min_pair_aln"],
        "init_min_pair_blocks": state["min_pair_blocks"],
    }
    return {
        "state": state,
        "summary": summary,
        "dominant_chr_pair_keys": [list(x) for x in sorted(dominant_keys)],
        "dominant_chr_pair_records": sorted(
            dominant_records,
            key=lambda x: (x["pair"], x["upper"], x["lower"]),
        ),
    }


def _apply(raw_blocks, params, max_partners, partner_cap_mode):
    before = apply_filter_params(raw_blocks, params)

    after, dropped, report = prune_chr_partners_by_block_count(
        before,
        max_partners=max_partners,
        mode=partner_cap_mode,
    )

    return before, after, dropped, report


def _chr_fill_metrics(blocks, baseline_chr_ids, target_chr_fill, chr_lengths=None):
    baseline_chr_ids = set(baseline_chr_ids or [])
    intervals = defaultdict(list)
    chr_len = dict(chr_lengths or {})

    for b in blocks:
        upper_key = (int(b["pair"]), b["upper"])
        lower_key = (int(b["pair"]) + 1, b["lower"])
        for axis, key in (("upper", upper_key), ("lower", lower_key)):
            intervals[key].append((b.get(axis + "Start", 0) or 0, b.get(axis + "End", 0) or 0))
            if chr_lengths is None:
                chr_len[key] = max(int(chr_len.get(key, 0) or 0), int(b.get(axis + "Len", 0) or 0))

    rates = []
    passed = 0
    for key in sorted(baseline_chr_ids):
        length = int(chr_len.get(key, 0) or 0)
        rate = interval_union_length(intervals[key], length) / max(1, length)
        rates.append(rate)
        if rate >= target_chr_fill:
            passed += 1

    if not rates:
        return {
            "chr_fill_target": target_chr_fill,
            "chr_fill_method": "interval_union",
            "chr_fill_min": 0.0,
            "chr_fill_mean": 0.0,
            "chr_fill_pass_fraction": 0.0,
            "chr_fill_pass_count": 0,
            "chr_fill_total_chr": 0,
        }

    return {
        "chr_fill_target": target_chr_fill,
        "chr_fill_method": "interval_union",
        "chr_fill_min": min(rates),
        "chr_fill_mean": sum(rates) / len(rates),
        "chr_fill_pass_fraction": passed / len(rates),
        "chr_fill_pass_count": passed,
        "chr_fill_total_chr": len(rates),
    }


def _score(
    blocks,
    target_blocks,
    coverage,
    min_coverage,
    params,
    fill_metrics=None,
    target_chr_fill=0.90,
    fill_mode_block_threshold=300,
    noise_ratio=0.0,
):
    count = len(blocks)

    fill_metrics = fill_metrics or {}
    chr_fill_mean = float(fill_metrics.get("chr_fill_mean", 0.0) or 0.0)
    chr_fill_pass_fraction = float(fill_metrics.get("chr_fill_pass_fraction", 0.0) or 0.0)
    chr_fill_min = float(fill_metrics.get("chr_fill_min", 0.0) or 0.0)
    fill_shortage = max(0.0, target_chr_fill - chr_fill_min)
    pass_shortage = max(0.0, min_coverage - chr_fill_pass_fraction)
    block_reward = math.log1p(count)

    # ------------------------------------------------------------------
    # chromosome retention protection
    # prevent optimizer from deleting too many chromosomes
    # ------------------------------------------------------------------
    coverage_reward = coverage * 8.0

    coverage_penalty = max(0, min_coverage - coverage) * 12.0

    if coverage < 0.80:
        coverage_penalty += 20.0

    # ------------------------------------------------------------------
    # noise penalty
    # weaker than before to avoid over-cleaning
    # ------------------------------------------------------------------
    aln_lengths = [int(b.get("alnLen", 0) or 0) for b in blocks]
    small_blocks = sum(1 for x in aln_lengths if x < 100000)

    noise_penalty = (
        small_blocks / max(1, count)
    ) * 0.80

    # ------------------------------------------------------------------
    # continuity reward
    # encourage long synteny structures
    # ------------------------------------------------------------------
    total_aln = sum(aln_lengths)
    avg_aln = total_aln / max(1, count)
    continuity_bonus = avg_aln / 200000.0
    long_block_bonus = sum(min(x, 5000000) for x in aln_lengths) / 1000000.0

    # ------------------------------------------------------------------
    # Retained chromosome-pair diversity is not evidence of a fusion event.
    # ------------------------------------------------------------------
    chr_pairs = set()

    for b in blocks:
        chr_pairs.add((int(b["pair"]), b["upper"], b["lower"]))

    pair_diversity_bonus = len(chr_pairs) * 0.015

    # Blocks that would be removed by the final drawing noise filter should not
    # drive the optimizer. Keep this penalty light so real fusion/one-to-many
    # structures can still survive when the final filter classifies them as kept.
    post_filter_noise_penalty = max(0.0, min(1.0, float(noise_ratio or 0.0))) * 2.0

    # ------------------------------------------------------------------
    # softer complexity penalty
    # ------------------------------------------------------------------
    complexity_penalty = (
        params["min_identity"] * 0.03
        + params["min_mapq"] * 0.003
    )

    score = (
        + block_reward * 3.0
        + chr_fill_mean * 4.0
        + chr_fill_pass_fraction * 3.0
        - fill_shortage * 4.0
        - pass_shortage * 5.0
        + coverage_reward
        - coverage_penalty
        - noise_penalty
        + continuity_bonus
        + long_block_bonus
        + pair_diversity_bonus
        - post_filter_noise_penalty
        - complexity_penalty
    )

    return score


def _baseline_lengths(blocks):
    lengths = {}
    for block in blocks:
        for axis, row in (("upper", int(block["pair"])), ("lower", int(block["pair"]) + 1)):
            key = (row, block[axis])
            lengths[key] = max(lengths.get(key, 0), int(block.get(axis + "Len", 0) or 0))
    return lengths


def _target_status(blocks, coverage, fill, min_coverage):
    """Diagnostic qualification only; neither a stop rule nor a guarantee."""
    return bool(blocks and coverage >= min_coverage
                and fill.get("chr_fill_total_chr", 0) > 0
                and fill.get("chr_fill_pass_fraction", 0.0) >= min_coverage)


def evaluate_final_metrics(blocks, baseline_blocks, params, *, dominant_chr_pair_keys=None,
                           target_chr_fill=0.90, min_coverage=0.65,
                           target_blocks=1000, noise_ratio=0.0):
    """Recompute metrics on an actual output, including after external filtering.

    Coverage counts matched chromosome IDs; fill is the unweighted mean of each
    chromosome's interval union / declared length, including zero for lost IDs.
    Baseline IDs and lengths come from baseline_blocks, not the retained subset.
    For preset comparison callers must supply the same baseline and dominant
    skeleton. The score is a heuristic to maximize, not biological accuracy;
    transition net_gain values must never be compared as absolute objectives.
    """
    baseline_chr = collect_matched_chr_ids(baseline_blocks)
    lengths = _baseline_lengths(baseline_blocks)
    coverage = len(collect_matched_chr_ids(blocks) & baseline_chr) / max(1, len(baseline_chr))
    fill = _chr_fill_metrics(blocks, baseline_chr, target_chr_fill, lengths)
    dominant, non_dominant = _partition_scored_blocks(blocks, dominant_chr_pair_keys)
    score = _score(blocks, target_blocks, coverage, min_coverage, params,
                   fill_metrics=fill, target_chr_fill=target_chr_fill,
                   noise_ratio=noise_ratio) if blocks else -1e18
    return {
        **fill,
        "coverage": coverage,
        "nonempty": int(bool(blocks)),
        "target_reached": int(_target_status(blocks, coverage, fill, min_coverage)),
        "block_target_reached": int(bool(blocks) and target_blocks > 0 and len(blocks) >= target_blocks),
        "scored_blocks": len(blocks),
        "dominant_blocks": len(dominant),
        "non_dominant_blocks": len(non_dominant),
        "non_dominant_block_fraction": len(non_dominant) / max(1, len(blocks)),
        "dominant_aln_sum": _alignment_sum(dominant),
        "non_dominant_aln_sum": _alignment_sum(non_dominant),
        "dominant_chr_fill_mean": _chr_fill_metrics(dominant, baseline_chr, target_chr_fill, lengths)["chr_fill_mean"],
        "non_dominant_chr_fill_mean": _chr_fill_metrics(non_dominant, baseline_chr, target_chr_fill, lengths)["chr_fill_mean"],
        "absolute_score": score,
        "score_kind": "absolute_heuristic",
        "score_direction": "maximize",
        "score_comparison_scope": "same_raw_and_dominant_baseline",
    }


def _score_blocks_after_noise_filter(blocks, dominant_chr_pair_keys, params,
                                     enabled=True, continuity_gap_bp=5_000_000,
                                     borderline_ratio=1.25, never_filter_to_zero=True):
    if not enabled:
        return list(blocks), 0.0, {"status": "disabled", "noise_ratio": 0.0,
                                   "scored_blocks": len(blocks), "provisional_blocks": len(blocks)}
    if not blocks:
        return [], 0.0, {"status": "empty_input"}

    pair_params = {
        int(b["pair"]): params
        for b in blocks
    }
    scored_blocks, _, info = filter_non_dominant_noise_by_dominant_pairs(
        blocks,
        dominant_chr_pair_keys=dominant_chr_pair_keys,
        pair_params=pair_params,
        continuity_gap_bp=continuity_gap_bp,
        borderline_ratio=borderline_ratio,
        never_filter_to_zero=never_filter_to_zero,
    )
    noise_ratio = 1.0 - (len(scored_blocks) / max(1, len(blocks)))
    info = dict(info or {})
    info["noise_ratio"] = noise_ratio
    info["scored_blocks"] = len(scored_blocks)
    info["provisional_blocks"] = len(blocks)
    return scored_blocks, noise_ratio, info


def _block_key(block):
    return (
        int(block.get("pair", -1)),
        str(block.get("upper", "")),
        str(block.get("lower", "")),
        int(block.get("upperStart", 0) or 0),
        int(block.get("upperEnd", 0) or 0),
        int(block.get("lowerStart", 0) or 0),
        int(block.get("lowerEnd", 0) or 0),
        str(block.get("strand", "")),
    )


def _chr_pair_key(value):
    if isinstance(value, (list, tuple)) and len(value) >= 3:
        return (int(value[0]), value[1], value[2])
    if isinstance(value, (list, tuple)) and len(value) >= 2:
        return (value[0], value[1])
    return value


def _block_chr_pair_keys(block):
    pair = int(block.get("pair", -1))
    upper = block.get("upper")
    lower = block.get("lower")
    return (pair, upper, lower), (upper, lower)


def _partition_scored_blocks(blocks, dominant_chr_pair_keys):
    dominant_keys = {
        _chr_pair_key(key)
        for key in (dominant_chr_pair_keys or [])
    }
    dominant_blocks = []
    non_dominant_blocks = []
    for block in blocks:
        pair_key, legacy_pair_key = _block_chr_pair_keys(block)
        if pair_key in dominant_keys or legacy_pair_key in dominant_keys:
            dominant_blocks.append(block)
        else:
            non_dominant_blocks.append(block)
    return dominant_blocks, non_dominant_blocks


def _block_key_set(blocks):
    return {_block_key(block) for block in blocks}


def _alignment_sum(blocks):
    return sum(int(block.get("alnLen", 0) or 0) for block in blocks)


def _gain_metrics(scored_blocks, dominant_chr_pair_keys, previous_dominant_keys=None, previous_noise_keys=None):
    previous_dominant_keys = previous_dominant_keys or set()
    previous_noise_keys = previous_noise_keys or set()

    dominant_blocks, noise_blocks = _partition_scored_blocks(scored_blocks, dominant_chr_pair_keys)
    dominant_keys = _block_key_set(dominant_blocks)
    noise_keys = _block_key_set(noise_blocks)
    new_dominant_keys = dominant_keys - previous_dominant_keys
    new_noise_keys = noise_keys - previous_noise_keys

    new_dominant_blocks = [block for block in dominant_blocks if _block_key(block) in new_dominant_keys]
    new_noise_blocks = [block for block in noise_blocks if _block_key(block) in new_noise_keys]

    return {
        "scored_blocks": len(scored_blocks),
        "previous_scored_blocks": len(previous_dominant_keys) + len(previous_noise_keys),
        "dominant_blocks": dominant_blocks,
        "non_dominant_blocks": noise_blocks,
        "dominant_keys": dominant_keys,
        "noise_keys": noise_keys,
        "dominant_block_count": len(dominant_blocks),
        "non_dominant_block_count": len(noise_blocks),
        "delta_dominant_blocks": len(new_dominant_blocks),
        "delta_noise_blocks": len(new_noise_blocks),
        "delta_dominant_aln": _alignment_sum(new_dominant_blocks),
        "delta_noise_aln": _alignment_sum(new_noise_blocks),
    }


def _should_stop_relaxing(gain_metrics):
    """
    Parameter-free stop rule: stop when the accepted relaxation adds more
    non-dominant kept blocks than dominant backbone blocks, and those non-dominant
    gains also carry more aligned sequence. Blocks already removable by the final
    noise filter are not counted here.
    """
    return (
        int(gain_metrics.get("scored_blocks", 0) or 0)
        >= int(gain_metrics.get("previous_scored_blocks", 0) or 0)
        and
        int(gain_metrics.get("delta_noise_blocks", 0) or 0)
        > int(gain_metrics.get("delta_dominant_blocks", 0) or 0)
        and int(gain_metrics.get("delta_noise_aln", 0) or 0)
        > int(gain_metrics.get("delta_dominant_aln", 0) or 0)
    )


def _candidate_net_gain(gain_metrics):
    return (
        int(gain_metrics.get("delta_dominant_blocks", 0) or 0)
        - int(gain_metrics.get("delta_noise_blocks", 0) or 0)
        + (
            int(gain_metrics.get("delta_dominant_aln", 0) or 0)
            - int(gain_metrics.get("delta_noise_aln", 0) or 0)
        ) / 1000000.0
    )


def _state_snapshot(
    round_id,
    state,
    blocks,
    scored_blocks,
    before,
    dropped,
    report,
    score,
    coverage,
    fill,
    reached,
    noise_ratio,
    dominant_keys,
    noise_keys,
):
    return {
        "round": round_id,
        "state": dict(state),
        "blocks": list(blocks),
        "scored_blocks": list(scored_blocks),
        "before": list(before),
        "dropped": list(dropped),
        "report": report,
        "score": score,
        "coverage": coverage,
        "fill": dict(fill),
        "reached": reached,
        "noise_ratio": noise_ratio,
        "dominant_keys": set(dominant_keys),
        "noise_keys": set(noise_keys),
    }


def _single_param_candidates(state, param_name):
    candidates = []

    def add(value):
        candidate = dict(state)
        candidate[param_name] = value
        candidates.append(candidate)

    if param_name == "min_block":
        current = int(state.get(param_name, 1000) or 1000)
        for factor in (0.50, 0.70, 0.85, 1.15):
            add(max(1, int(current * factor)))
    elif param_name == "min_identity":
        current = float(state.get(param_name, 0.10) or 0.10)
        for step in (-0.050, -0.025, -0.010, 0.010):
            add(_clip(current + step, 0.10, 0.99, float))
    elif param_name == "min_mapq":
        current = int(state.get(param_name, 0) or 0)
        for step in (-10, -5, -2, 2):
            add(_clip(current + step, 0, 60, int))
    elif param_name == "min_pair_aln":
        current = int(state.get(param_name, 0) or 0)
        if current <= 0:
            for value in (0, 1000, 5000):
                add(value)
        else:
            for factor in (0.50, 0.70, 0.85, 1.15):
                add(max(0, int(current * factor)))
    elif param_name == "min_pair_blocks":
        current = int(state.get(param_name, 0) or 0)
        for step in (-2, -1, 1):
            add(_clip(current + step, 0, 200, int))

    unique = []
    seen = set()
    for candidate in candidates:
        key = tuple(sorted(candidate.items()))
        if key not in seen and candidate != state:
            seen.add(key)
            unique.append(candidate)
    return unique


def _random_single_param_candidate(state, param_name, rng=None):
    rng = rng if rng is not None else random.Random()
    candidates = _single_param_candidates(state, param_name)
    if not candidates:
        return None
    return rng.choice(candidates)


def _select_rollback_snapshot(snapshots, noise_events):
    if not snapshots:
        return None, None
    if not noise_events:
        return snapshots[-1], None

    worst_event = max(
        noise_events,
        key=lambda event: (
            int(event["gain"].get("delta_noise_blocks", 0) or 0),
            int(event["gain"].get("delta_noise_aln", 0) or 0),
        )
    )
    rollback_round = max(0, int(worst_event.get("round", 0) or 0) - 1)
    rollback_snapshot = snapshots[0]
    for snapshot in snapshots:
        if int(snapshot.get("round", 0) or 0) <= rollback_round:
            rollback_snapshot = snapshot
        else:
            break
    return rollback_snapshot, worst_event


def _cleanup_rank(gain_metrics, current_noise_count, block_limit):
    noise_reduction = int(current_noise_count) - int(gain_metrics.get("non_dominant_block_count", 0) or 0)
    over_limit = int(gain_metrics.get("scored_blocks", 0) or 0) - int(block_limit)
    return (
        noise_reduction,
        over_limit >= 0,
        int(gain_metrics.get("dominant_block_count", 0) or 0),
        -int(gain_metrics.get("non_dominant_block_count", 0) or 0),
        int(gain_metrics.get("scored_blocks", 0) or 0),
    )


def _perturb(state, rng=None):
    rng = rng if rng is not None else random.Random()
    new_state = dict(state)

    new_state["min_block"] = int(
        max(
            1000,
            state["min_block"] * rng.uniform(0.6, 1.4)
        )
    )

    new_state["min_identity"] = _clip(
        state["min_identity"] + rng.uniform(-0.05, 0.05),
        0.10,
        0.99,
        float,
    )

    new_state["min_mapq"] = _clip(
        state["min_mapq"] + rng.randint(-5, 5),
        0,
        60,
        int,
    )

    new_state["min_pair_aln"] = int(
        max(
            0,
            state["min_pair_aln"] * rng.uniform(0.5, 1.5)
        )
    )

    new_state["min_pair_blocks"] = _clip(
        state["min_pair_blocks"] + rng.randint(-2, 2),
        0,
        200,
        int,
    )

    return new_state


def _halve_strict_params(state):
    relaxed = dict(state)
    relaxed["min_block"] = max(1, int(int(relaxed.get("min_block", 1000)) * 0.50))
    relaxed["min_identity"] = max(0.10, float(relaxed.get("min_identity", 0.60)) * 0.50)
    relaxed["min_mapq"] = max(0, int(int(relaxed.get("min_mapq", 0)) * 0.50))
    relaxed["min_pair_aln"] = max(0, int(int(relaxed.get("min_pair_aln", 0)) * 0.50))
    relaxed["min_pair_blocks"] = max(0, int(int(relaxed.get("min_pair_blocks", 0)) * 0.50))
    relaxed["max_bottom_per_top"] = int(relaxed.get("max_bottom_per_top", 0) or 0)
    return relaxed


def _format_halving_action(reason, old_state, new_state, before_count, after_count, guard_round=None):
    prefix = f"{reason}_drop_guard"
    if guard_round is not None:
        prefix = f"{prefix}_{guard_round}"
    return (
        f"{prefix}:all_params_halved count {before_count}->{after_count};"
        f"min_block {old_state.get('min_block')}->{new_state.get('min_block')};"
        f"min_identity {old_state.get('min_identity')}->{new_state.get('min_identity')};"
        f"min_mapq {old_state.get('min_mapq')}->{new_state.get('min_mapq')};"
        f"min_pair_aln {old_state.get('min_pair_aln')}->{new_state.get('min_pair_aln')};"
        f"min_pair_blocks {old_state.get('min_pair_blocks')}->{new_state.get('min_pair_blocks')}"
    )


def _relax_empty_state(state):
    """Immediately loosen all strict filters after an empty result."""
    return _halve_strict_params(state)


def _best_single_block_state(raw_blocks):
    best = max(
        raw_blocks,
        key=lambda b: (
            int(b.get("alnLen", 0) or 0),
            float(b.get("identity", 0.0) or 0.0),
            mapq_rank(b.get("mapq")),
        )
    )
    return {
        "min_block": max(1, int(best.get("alnLen", 0) or 0)),
        "min_identity": min(INITIAL_IDENTITY_CEILING, max(0.10, float(best.get("identity", 0.0) or 0.0))),
        "min_mapq": max(0, mapq_rank(best.get("mapq"))),
        "min_pair_aln": 0,
        "min_pair_blocks": 0,
        "max_bottom_per_top": 0,
    }


def _guard_steep_drop_state(raw_blocks, state, max_drop_fraction=0.50, max_guard_rounds=6):
    """
    If a single parameter removes more than max_drop_fraction of current blocks,
    immediately halve all strict parameters and restart the step check.
    """
    guarded = dict(state)
    actions = []

    def too_steep(before_count, after_count):
        return before_count > 0 and after_count < before_count * (1.0 - max_drop_fraction)

    for guard_round in range(1, max_guard_rounds + 1):
        current = list(raw_blocks)
        triggered = False

        filter_steps = (
            ("min_block", lambda bs: [b for b in bs if int(b.get("alnLen", 0) or 0) >= int(guarded.get("min_block", 0) or 0)]),
            ("min_identity", lambda bs: [b for b in bs if float(b.get("identity", 0.0) or 0.0) >= float(guarded.get("min_identity", 0.0) or 0.0)]),
            ("min_mapq", lambda bs: [b for b in bs if passes_mapq(b.get("mapq"), int(guarded.get("min_mapq", 0) or 0))]),
            ("min_pair_aln", lambda bs: filter_blocks_by_pair_aln(bs, int(guarded.get("min_pair_aln", 0) or 0))),
            ("min_pair_blocks", lambda bs: filter_blocks_by_pair_count(bs, int(guarded.get("min_pair_blocks", 0) or 0))),
        )

        for param_name, filter_func in filter_steps:
            before_count = len(current)
            after = filter_func(current)
            if too_steep(before_count, len(after)):
                old_state = dict(guarded)
                guarded = _halve_strict_params(guarded)
                actions.append(
                    _format_halving_action(param_name, old_state, guarded, before_count, len(after), guard_round)
                )
                triggered = True
                break
            current = after

        if not triggered:
            break

    return guarded, ";".join(actions)


def _apply_with_empty_rescue(raw_blocks, params, max_partners, partner_cap_mode, max_rescue_rounds=8):
    """
    Try to rescue an empty seed by relaxing thresholds over existing records.

    The dominant-pair initialization is supposed to provide a chromosome-scale
    backbone. If the inferred thresholds are still too strict, relax them before
    optimizer scoring. Minimum admissibility requirements still apply: a
    non-empty input is not a guarantee of a non-empty or target-reaching output.
    """
    state = dict(params)
    before, blocks, dropped, report = _apply(raw_blocks, state, max_partners, partner_cap_mode)
    rescue_actions = []
    rescue_rounds = 0

    while raw_blocks and not blocks and rescue_rounds < max_rescue_rounds:
        old_state = dict(state)
        state = _relax_empty_state(state)
        rescue_rounds += 1
        before, blocks, dropped, report = _apply(raw_blocks, state, max_partners, partner_cap_mode)
        rescue_actions.append(
            _format_halving_action("empty_result", old_state, state, 0, len(blocks), rescue_rounds)
        )

    if raw_blocks and not blocks:
        old_state = dict(state)
        state = _best_single_block_state(raw_blocks)
        before, blocks, dropped, report = _apply(raw_blocks, state, max_partners, partner_cap_mode)
        rescue_rounds += 1
        rescue_actions.append(
            "empty_result_single_block_fallback:"
            f"min_block {old_state.get('min_block')}->{state.get('min_block')};"
            f"min_identity {old_state.get('min_identity')}->{state.get('min_identity')};"
            f"min_mapq {old_state.get('min_mapq')}->{state.get('min_mapq')};"
            f"min_pair_aln {old_state.get('min_pair_aln')}->{state.get('min_pair_aln')};"
            f"min_pair_blocks {old_state.get('min_pair_blocks')}->{state.get('min_pair_blocks')}"
        )

    return before, blocks, dropped, report, state, rescue_rounds, ";".join(rescue_actions), ""


def auto_tune_paf_filters(raw_blocks, args, *, seed=None):
    """Return the historical best accepted objective, then apply block cleanup/cap.

    The eight-item return tuple is unchanged. args.seed (or keyword seed) seeds
    a private RNG; absent/None generates and records a replayable integer seed.
    Target flags are diagnostic and do not terminate the existing ASA search.
    Internal noise settings use auto_noise_* overrides, falling back to the
    matching final_noise_* CLI attributes and then the historical defaults.
    """
    seed = getattr(args, "seed", None) if seed is None else seed
    if seed is None:
        seed = random.SystemRandom().getrandbits(64)
    rng = random.Random(seed)

    target_blocks = int(getattr(args, "target_blocks", 1000))
    max_partners = int(getattr(args, "max_partners_per_chr", 4))
    partner_cap_mode = getattr(args, "partner_cap_mode", "both")
    min_coverage = float(getattr(args, "auto_min_coverage", 0.65))
    target_chr_fill = float(getattr(args, "target_chr_fill", 0.90))
    if not 0.0 <= min_coverage <= 1.0 or not 0.0 <= target_chr_fill <= 1.0:
        raise ValueError("auto_min_coverage and target_chr_fill must be finite fractions in [0, 1]")
    fill_mode_block_threshold = int(getattr(args, "fill_mode_block_threshold", 300))

    optimizer_rounds = int(getattr(args, "optimizer_rounds", 200))
    start_temp = float(getattr(args, "optimizer_start_temp", 5.0))
    cooling = float(getattr(args, "optimizer_cooling", 0.97))
    block_mode = bool(getattr(args, "block", False))
    block_limit = max(1, int(getattr(args, "block_limit", 5000)))
    noise_config = {
        "enabled": bool(getattr(args, "auto_noise_filter", getattr(args, "final_noise_filter", True))),
        "continuity_gap_bp": max(0, int(getattr(args, "auto_noise_continuity_gap",
                                              getattr(args, "final_noise_continuity_gap", 5_000_000)))),
        "borderline_ratio": max(1.0, float(getattr(args, "auto_noise_borderline_ratio",
                                                 getattr(args, "final_noise_borderline_ratio", 1.25)))),
        "never_filter_to_zero": bool(getattr(args, "auto_noise_never_filter_to_zero", True)),
    }

    dominant_init = _dominant_alignment_initial_state(raw_blocks)
    initial_seed_state = dict(dominant_init["state"])
    initial_seed_state["min_pair_blocks"] = max(
        int(initial_seed_state.get("min_pair_blocks", 1)),
        int(getattr(args, "min_pair_blocks", 0)),
    )
    initial_summary = dict(dominant_init["summary"])
    initial_summary.update({
        "seed": seed,
        "score_kind": "absolute_heuristic",
        "score_direction": "maximize",
        "score_comparison_scope": "same_raw_and_dominant_baseline",
        "net_gain_kind": "transition_only",
        "historical_best_scope": "accepted_search_and_cleanup_pre_cap",
        "target_semantics": "nonempty_and_baseline_chr_fill_pass_fraction_ge_auto_min_coverage",
        "auto_min_coverage": min_coverage,
        "target_blocks": target_blocks,
        "auto_noise_filter": noise_config["enabled"],
        "auto_noise_continuity_gap": noise_config["continuity_gap_bp"],
        "auto_noise_borderline_ratio": noise_config["borderline_ratio"],
        "auto_noise_never_filter_to_zero": noise_config["never_filter_to_zero"],
    })
    dominant_chr_pair_keys = list(dominant_init.get("dominant_chr_pair_keys", []))
    dominant_chr_pair_records = list(dominant_init.get("dominant_chr_pair_records", []))

    baseline = apply_filter_params(raw_blocks, {
        "min_block": 0,
        "min_identity": 0,
        "min_mapq": 0,
        "min_pair_aln": 0,
        "min_pair_blocks": 0,
        "max_bottom_per_top": 0,
    })

    baseline_chr = collect_matched_chr_ids(baseline)
    baseline_lengths = _baseline_lengths(baseline)

    history = []

    before, current_blocks, dropped, report, initial_state, initial_rescue_rounds, initial_rescue_action, initial_guard_action = _apply_with_empty_rescue(
        raw_blocks,
        initial_seed_state,
        max_partners,
        partner_cap_mode,
    )

    current_scored_blocks, current_noise_ratio, current_noise_info = _score_blocks_after_noise_filter(
        current_blocks,
        dominant_chr_pair_keys,
        initial_state,
        **noise_config,
    )
    current_gain = _gain_metrics(current_scored_blocks, dominant_chr_pair_keys)
    current_dominant_keys = current_gain["dominant_keys"]
    current_noise_keys = current_gain["noise_keys"]
    current_cov = len(collect_matched_chr_ids(current_scored_blocks)) / max(1, len(baseline_chr))
    current_fill = _chr_fill_metrics(current_scored_blocks, baseline_chr, target_chr_fill, baseline_lengths)
    current_reached = _target_status(current_scored_blocks, current_cov, current_fill, min_coverage)

    if not current_scored_blocks:
        current_score = -1e18
        current_reached = False
    else:
        current_score = _score(
            current_scored_blocks,
            target_blocks,
            current_cov,
            min_coverage,
            initial_state,
            fill_metrics=current_fill,
            target_chr_fill=target_chr_fill,
            fill_mode_block_threshold=fill_mode_block_threshold,
            noise_ratio=current_noise_ratio,
        )

    current_state = dict(initial_state)
    current_before = before
    current_drop = dropped
    current_report = report
    stop_reason = ""
    stopped_round = 0
    noise_events = []
    block_stop_triggered = bool(block_mode and len(current_scored_blocks) >= block_limit)
    if block_stop_triggered:
        stop_reason = f"block_limit_reached:{len(current_scored_blocks)}>={block_limit}"
    accepted_snapshots = [
        _state_snapshot(
            0,
            initial_state,
            current_blocks,
            current_scored_blocks,
            before,
            dropped,
            report,
            current_score,
            current_cov,
            current_fill,
            current_reached,
            current_noise_ratio,
            current_dominant_keys,
            current_noise_keys,
        )
    ]
    historical_best = accepted_snapshots[0]

    def track_current(round_id):
        nonlocal historical_best
        improved = current_score > historical_best["score"]
        if improved:
            historical_best = _state_snapshot(
                round_id, current_state, current_blocks, current_scored_blocks,
                current_before, current_drop, current_report, current_score,
                current_cov, current_fill, current_reached, current_noise_ratio,
                current_dominant_keys, current_noise_keys)
        return improved

    def state_columns():
        return {
            "current_score": current_score,
            "current_blocks": len(current_blocks),
            "current_scored_blocks": len(current_scored_blocks),
            "current_nonempty": int(bool(current_scored_blocks)),
            "current_target_reached": int(current_reached),
            "historical_best_score": historical_best["score"],
            "historical_best_round": historical_best["round"],
            "historical_best_blocks": len(historical_best["blocks"]),
            "historical_best_scored_blocks": len(historical_best["scored_blocks"]),
            "best_blocks": len(historical_best["blocks"]),
            "best_scored_blocks": len(historical_best["scored_blocks"]),
        }

    temperature = start_temp
    history.append({
        "round": 0,
        "stage": "initial",
        "temperature": temperature,
        "score": current_score,
        "accepted": 1,
        "is_best": 1,
        "coverage": current_cov,
        "raw_blocks": len(raw_blocks),
        "blocks_before_partner_prune": len(before),
        "dropped_by_partner_cap": len(dropped),
        "blocks": len(current_blocks),
        "scored_blocks": len(current_scored_blocks),
        "noise_ratio": current_noise_ratio,
        "noise_filter_status": current_noise_info.get("status", ""),
        "dominant_blocks": current_gain["dominant_block_count"],
        "non_dominant_blocks": current_gain["non_dominant_block_count"],
        "delta_dominant_blocks": 0,
        "delta_noise_blocks": 0,
        "delta_dominant_aln": 0,
        "delta_noise_aln": 0,
        "current_blocks": len(current_blocks),
        "current_scored_blocks": len(current_scored_blocks),
        "target_reached": int(current_reached),
        "nonempty": int(bool(current_scored_blocks)),
        "fill_mode_block_threshold": fill_mode_block_threshold,
        "score_mode": "noise_aware_self_stopping",
        "block_mode": int(block_mode),
        "block_limit": block_limit,
        "stopped": 0,
        "stop_reason": "",
        "rescue_rounds": initial_rescue_rounds,
        "rescue_action": initial_rescue_action,
        "guard_action": initial_guard_action,
        **initial_summary,
        **current_fill,
        "delta": 0.0,
        **initial_state,
        **state_columns(),
    })

    for round_id in range(1, optimizer_rounds + 1):
        if block_stop_triggered:
            break

        candidate = _perturb(current_state, rng)

        before, blocks, dropped, report, candidate, rescue_rounds, rescue_action, guard_action = _apply_with_empty_rescue(
            raw_blocks,
            candidate,
            max_partners,
            partner_cap_mode,
        )

        scored_blocks, noise_ratio, noise_info = _score_blocks_after_noise_filter(
            blocks,
            dominant_chr_pair_keys,
            candidate,
            **noise_config,
        )
        gain = _gain_metrics(
            scored_blocks,
            dominant_chr_pair_keys,
            current_dominant_keys,
            current_noise_keys,
        )
        cov = len(collect_matched_chr_ids(scored_blocks)) / max(1, len(baseline_chr))
        fill = _chr_fill_metrics(scored_blocks, baseline_chr, target_chr_fill, baseline_lengths)
        reached = _target_status(scored_blocks, cov, fill, min_coverage)

        if not scored_blocks:
            score = -1e18
        else:
            score = _score(
                scored_blocks,
                target_blocks,
                cov,
                min_coverage,
                candidate,
                fill_metrics=fill,
                target_chr_fill=target_chr_fill,
                fill_mode_block_threshold=fill_mode_block_threshold,
                noise_ratio=noise_ratio,
            )

        delta = score - current_score

        accept = False
        is_best = False

        stop_relaxing = bool(scored_blocks and _should_stop_relaxing(gain))

        if stop_relaxing:
            accept = False
            stop_reason = (
                "non_dominant_gain_exceeds_dominant_gain:"
                f"blocks {gain['delta_noise_blocks']}>{gain['delta_dominant_blocks']};"
                f"aln {gain['delta_noise_aln']}>{gain['delta_dominant_aln']}"
            )
            stopped_round = round_id
            noise_events.append({
                "round": round_id,
                "state": dict(candidate),
                "gain": dict(gain),
                "score": score,
                "noise_ratio": noise_ratio,
            })
        elif not scored_blocks:
            accept = False
        elif delta > 0:
            accept = True
        else:
            prob = math.exp(delta / max(temperature, 1e-6))
            if rng.random() < prob:
                accept = True

        if accept:
            current_state = dict(candidate)
            current_blocks = blocks
            current_scored_blocks = scored_blocks
            current_score = score
            current_before = before
            current_drop = dropped
            current_report = report
            current_cov = cov
            current_fill = fill
            current_reached = reached
            current_noise_ratio = noise_ratio
            current_dominant_keys = gain["dominant_keys"]
            current_noise_keys = gain["noise_keys"]
            accepted_snapshots.append(
                _state_snapshot(
                    round_id,
                    candidate,
                    blocks,
                    scored_blocks,
                    before,
                    dropped,
                    report,
                    score,
                    cov,
                    fill,
                    reached,
                    noise_ratio,
                    current_dominant_keys,
                    current_noise_keys,
                )
            )
            is_best = track_current(round_id)

        block_limit_reached = bool(block_mode and accept and len(current_scored_blocks) >= block_limit)
        if block_limit_reached:
            block_stop_triggered = True
            stopped_round = round_id
            stop_reason = f"block_limit_reached:{len(current_scored_blocks)}>={block_limit}"

        history.append({
            "round": round_id,
            "stage": "optimizer",
            "temperature": temperature,
            "score": score,
            "accepted": int(accept),
            "is_best": int(is_best),
            "coverage": cov,
            "raw_blocks": len(raw_blocks),
            "blocks_before_partner_prune": len(before),
            "dropped_by_partner_cap": len(dropped),
            "blocks": len(blocks),
            "scored_blocks": len(scored_blocks),
            "noise_ratio": noise_ratio,
            "noise_filter_status": noise_info.get("status", ""),
            "dominant_blocks": gain["dominant_block_count"],
            "non_dominant_blocks": gain["non_dominant_block_count"],
            "delta_dominant_blocks": gain["delta_dominant_blocks"],
            "delta_noise_blocks": gain["delta_noise_blocks"],
            "delta_dominant_aln": gain["delta_dominant_aln"],
            "delta_noise_aln": gain["delta_noise_aln"],
            "current_blocks": len(current_blocks),
            "current_scored_blocks": len(current_scored_blocks),
            "target_reached": int(reached),
            "nonempty": int(bool(scored_blocks)),
            "fill_mode_block_threshold": fill_mode_block_threshold,
            "score_mode": "noise_aware_self_stopping",
            "block_mode": int(block_mode),
            "block_limit": block_limit,
            "stopped": int(stop_relaxing or block_limit_reached),
            "stop_reason": stop_reason if (stop_relaxing or block_limit_reached) else "",
            "rescue_rounds": rescue_rounds,
            "rescue_action": rescue_action,
            "guard_action": guard_action,
            **initial_summary,
            **fill,
            "delta": delta,
            **candidate,
            **state_columns(),
        })

        if stop_relaxing or block_limit_reached:
            break

        temperature *= cooling

    if noise_events:
        rollback_snapshot, worst_event = _select_rollback_snapshot(accepted_snapshots, noise_events)
        if rollback_snapshot is not None:
            current_state = dict(rollback_snapshot["state"])
            current_blocks = rollback_snapshot["blocks"]
            current_scored_blocks = rollback_snapshot["scored_blocks"]
            current_score = rollback_snapshot["score"]
            current_before = rollback_snapshot["before"]
            current_drop = rollback_snapshot["dropped"]
            current_report = rollback_snapshot["report"]
            current_cov = rollback_snapshot["coverage"]
            current_fill = rollback_snapshot["fill"]
            current_reached = rollback_snapshot["reached"]
            current_noise_ratio = rollback_snapshot["noise_ratio"]
            current_dominant_keys = set(rollback_snapshot["dominant_keys"])
            current_noise_keys = set(rollback_snapshot["noise_keys"])
            stop_reason = (
                "rollback_to_before_max_noise_gain:"
                f"noise_round={worst_event['round'] if worst_event else 0};"
                f"rollback_round={rollback_snapshot['round']}"
            )

            single_param_rounds = max(1, optimizer_rounds - int(stopped_round or 0))
            tunable_params = (
                "min_block",
                "min_identity",
                "min_mapq",
                "min_pair_aln",
                "min_pair_blocks",
            )
            previous_param = None
            no_positive_params = set()

            for local_round in range(1, single_param_rounds + 1):
                available_params = [p for p in tunable_params if p != previous_param]
                if not available_params:
                    available_params = list(tunable_params)
                param_name = rng.choice(available_params)
                candidate = _random_single_param_candidate(current_state, param_name, rng)

                if candidate is None:
                    no_positive_params.add(param_name)
                    if len(no_positive_params) >= len(tunable_params):
                        stop_message = "single_param_all_params_no_positive_net_gain"
                    else:
                        continue
                else:
                    before, blocks, dropped, report, candidate, rescue_rounds, rescue_action, guard_action = _apply_with_empty_rescue(
                        raw_blocks,
                        candidate,
                        max_partners,
                        partner_cap_mode,
                    )
                    scored_blocks, noise_ratio, noise_info = _score_blocks_after_noise_filter(
                        blocks,
                        dominant_chr_pair_keys,
                        candidate,
                        **noise_config,
                    )
                    gain = _gain_metrics(
                        scored_blocks,
                        dominant_chr_pair_keys,
                        current_dominant_keys,
                        current_noise_keys,
                    )
                    cov = len(collect_matched_chr_ids(scored_blocks)) / max(1, len(baseline_chr))
                    fill = _chr_fill_metrics(scored_blocks, baseline_chr, target_chr_fill, baseline_lengths)
                    reached = _target_status(scored_blocks, cov, fill, min_coverage)
                    if not scored_blocks:
                        score = -1e18
                    else:
                        score = _score(
                            scored_blocks,
                            target_blocks,
                            cov,
                            min_coverage,
                            candidate,
                            fill_metrics=fill,
                            target_chr_fill=target_chr_fill,
                            fill_mode_block_threshold=fill_mode_block_threshold,
                            noise_ratio=noise_ratio,
                        )
                    net_gain = _candidate_net_gain(gain)
                    delta = score - current_score
                    accept = False
                    if scored_blocks and net_gain > 0:
                        accept = True
                    elif scored_blocks:
                        prob = math.exp(min(0.0, net_gain) / max(temperature, 1e-6))
                        accept = rng.random() < prob

                    selected = {
                        "param_name": param_name,
                        "candidate": candidate,
                        "before": before,
                        "blocks": blocks,
                        "dropped": dropped,
                        "report": report,
                        "scored_blocks": scored_blocks,
                        "noise_ratio": noise_ratio,
                        "noise_info": noise_info,
                        "gain": gain,
                        "coverage": cov,
                        "fill": fill,
                        "reached": reached,
                        "score": score,
                        "net_gain": net_gain,
                        "rescue_rounds": rescue_rounds,
                        "rescue_action": rescue_action,
                        "guard_action": guard_action,
                    }

                    previous_param = param_name
                    if net_gain > 0:
                        no_positive_params.clear()
                    else:
                        no_positive_params.add(param_name)

                    is_best = False
                    if accept:
                        gain = selected["gain"]
                        current_state = dict(selected["candidate"])
                        current_blocks = selected["blocks"]
                        current_scored_blocks = selected["scored_blocks"]
                        current_score = selected["score"]
                        current_before = selected["before"]
                        current_drop = selected["dropped"]
                        current_report = selected["report"]
                        current_cov = selected["coverage"]
                        current_fill = selected["fill"]
                        current_reached = selected["reached"]
                        current_noise_ratio = selected["noise_ratio"]
                        current_dominant_keys = gain["dominant_keys"]
                        current_noise_keys = gain["noise_keys"]
                        is_best = track_current(int(stopped_round or 0) + local_round)

                    history.append({
                        "round": int(stopped_round or 0) + local_round,
                        "stage": "single_param_random",
                        "changed_param": selected["param_name"],
                        "temperature": temperature,
                        "score": selected["score"],
                        "accepted": int(accept),
                        "is_best": int(is_best),
                        "coverage": selected["coverage"],
                        "raw_blocks": len(raw_blocks),
                        "blocks_before_partner_prune": len(selected["before"]),
                        "dropped_by_partner_cap": len(selected["dropped"]),
                        "blocks": len(selected["blocks"]),
                        "scored_blocks": len(selected["scored_blocks"]),
                        "noise_ratio": selected["noise_ratio"],
                        "noise_filter_status": selected["noise_info"].get("status", ""),
                        "dominant_blocks": gain["dominant_block_count"],
                        "non_dominant_blocks": gain["non_dominant_block_count"],
                        "delta_dominant_blocks": gain["delta_dominant_blocks"],
                        "delta_noise_blocks": gain["delta_noise_blocks"],
                        "delta_dominant_aln": gain["delta_dominant_aln"],
                        "delta_noise_aln": gain["delta_noise_aln"],
                        "net_gain": selected["net_gain"],
                        "current_blocks": len(current_blocks),
                        "current_scored_blocks": len(current_scored_blocks),
                        "target_reached": int(selected["reached"]),
                        "nonempty": int(bool(selected["scored_blocks"])),
                        "fill_mode_block_threshold": fill_mode_block_threshold,
                        "score_mode": "noise_aware_rollback_random_single_param",
                        "block_mode": int(block_mode),
                        "block_limit": block_limit,
                        "stopped": 0,
                        "stop_reason": stop_reason,
                        "rescue_rounds": selected["rescue_rounds"],
                        "rescue_action": selected["rescue_action"],
                        "guard_action": selected["guard_action"],
                        **initial_summary,
                        **selected["fill"],
                        "delta": delta,
                        **candidate,
                        **state_columns(),
                    })

                    temperature *= cooling

                    if len(no_positive_params) < len(tunable_params):
                        continue
                    stop_message = "single_param_all_params_no_positive_net_gain"

                if len(no_positive_params) >= len(tunable_params):
                    history.append({
                        "round": int(stopped_round or 0) + local_round,
                        "stage": "single_param_stop",
                        "changed_param": "",
                        "temperature": temperature,
                        "score": current_score,
                        "accepted": 0,
                        "is_best": 0,
                        "coverage": current_cov,
                        "raw_blocks": len(raw_blocks),
                        "blocks_before_partner_prune": len(current_before),
                        "dropped_by_partner_cap": len(current_drop),
                        "blocks": len(current_blocks),
                        "scored_blocks": len(current_scored_blocks),
                        "noise_ratio": current_noise_ratio,
                        "noise_filter_status": "",
                        "dominant_blocks": len(current_dominant_keys),
                        "non_dominant_blocks": len(current_noise_keys),
                        "delta_dominant_blocks": 0,
                        "delta_noise_blocks": 0,
                        "delta_dominant_aln": 0,
                        "delta_noise_aln": 0,
                        "net_gain": 0,
                        "current_blocks": len(current_blocks),
                        "current_scored_blocks": len(current_scored_blocks),
                        "target_reached": int(current_reached),
                        "nonempty": int(bool(current_scored_blocks)),
                        "fill_mode_block_threshold": fill_mode_block_threshold,
                        "score_mode": "noise_aware_rollback_random_single_param",
                        "block_mode": int(block_mode),
                        "block_limit": block_limit,
                        "stopped": 1,
                        "stop_reason": stop_message,
                        "rescue_rounds": 0,
                        "rescue_action": "",
                        "guard_action": "",
                        **initial_summary,
                        **current_fill,
                        "delta": 0,
                        **current_state,
                        **state_columns(),
                    })
                    break

    search_current = {
        "params": dict(current_state), "absolute_score": current_score,
        "coverage": current_cov, "scored_blocks": len(current_scored_blocks),
        "target_reached": int(current_reached), "nonempty": int(bool(current_scored_blocks)),
        **current_fill,
    }
    # Restore the best accepted absolute objective, not the most recent gain.
    current_state = dict(historical_best["state"])
    current_blocks = list(historical_best["blocks"])
    current_scored_blocks = list(historical_best["scored_blocks"])
    current_score = historical_best["score"]
    current_before = historical_best["before"]
    current_drop = historical_best["dropped"]
    current_report = historical_best["report"]
    current_cov = historical_best["coverage"]
    current_fill = dict(historical_best["fill"])
    current_reached = historical_best["reached"]
    current_noise_ratio = historical_best["noise_ratio"]
    current_dominant_keys = set(historical_best["dominant_keys"])
    current_noise_keys = set(historical_best["noise_keys"])
    cleanup_applied = False
    if block_stop_triggered and current_scored_blocks:
        current_gain = _gain_metrics(current_scored_blocks, dominant_chr_pair_keys)
        current_noise_count = current_gain["non_dominant_block_count"]
        best_cleanup = None
        tunable_params = (
            "min_block",
            "min_identity",
            "min_mapq",
            "min_pair_aln",
            "min_pair_blocks",
        )

        for param_name in tunable_params:
            for candidate in _single_param_candidates(current_state, param_name):
                before, blocks, dropped, report, candidate, rescue_rounds, rescue_action, guard_action = _apply_with_empty_rescue(
                    raw_blocks,
                    candidate,
                    max_partners,
                    partner_cap_mode,
                )
                scored_blocks, noise_ratio, noise_info = _score_blocks_after_noise_filter(
                    blocks,
                    dominant_chr_pair_keys,
                    candidate,
                    **noise_config,
                )
                if len(scored_blocks) < block_limit:
                    continue
                gain = _gain_metrics(scored_blocks, dominant_chr_pair_keys)
                noise_reduction = current_noise_count - gain["non_dominant_block_count"]
                if noise_reduction <= 0:
                    continue
                cov = len(collect_matched_chr_ids(scored_blocks)) / max(1, len(baseline_chr))
                fill = _chr_fill_metrics(scored_blocks, baseline_chr, target_chr_fill, baseline_lengths)
                score = _score(
                    scored_blocks,
                    target_blocks,
                    cov,
                    min_coverage,
                    candidate,
                    fill_metrics=fill,
                    target_chr_fill=target_chr_fill,
                    fill_mode_block_threshold=fill_mode_block_threshold,
                    noise_ratio=noise_ratio,
                )
                rank = _cleanup_rank(gain, current_noise_count, block_limit)
                cleanup = {
                    "param_name": param_name,
                    "candidate": candidate,
                    "before": before,
                    "blocks": blocks,
                    "dropped": dropped,
                    "report": report,
                    "scored_blocks": scored_blocks,
                    "noise_ratio": noise_ratio,
                    "noise_info": noise_info,
                    "gain": gain,
                    "coverage": cov,
                    "fill": fill,
                    "score": score,
                    "rank": rank,
                    "noise_reduction": noise_reduction,
                    "rescue_rounds": rescue_rounds,
                    "rescue_action": rescue_action,
                    "guard_action": guard_action,
                }
                if best_cleanup is None or rank > best_cleanup["rank"]:
                    best_cleanup = cleanup

        if best_cleanup is not None:
            cleanup_applied = True
            old_score = current_score
            gain = best_cleanup["gain"]
            current_state = dict(best_cleanup["candidate"])
            current_blocks = best_cleanup["blocks"]
            current_scored_blocks = best_cleanup["scored_blocks"]
            current_score = best_cleanup["score"]
            current_before = best_cleanup["before"]
            current_drop = best_cleanup["dropped"]
            current_report = best_cleanup["report"]
            current_cov = best_cleanup["coverage"]
            current_fill = best_cleanup["fill"]
            current_reached = _target_status(current_scored_blocks, current_cov, current_fill, min_coverage)
            current_noise_ratio = best_cleanup["noise_ratio"]
            current_dominant_keys = gain["dominant_keys"]
            current_noise_keys = gain["noise_keys"]
            cleanup_round = history[-1]["round"] + 1
            is_best = track_current(cleanup_round)
            history.append({
                "round": cleanup_round,
                "stage": "block_cleanup",
                "changed_param": best_cleanup["param_name"],
                "temperature": temperature,
                "score": current_score,
                "accepted": 1,
                "is_best": int(is_best),
                "coverage": current_cov,
                "raw_blocks": len(raw_blocks),
                "blocks_before_partner_prune": len(current_before),
                "dropped_by_partner_cap": len(current_drop),
                "blocks": len(current_blocks),
                "scored_blocks": len(current_scored_blocks),
                "noise_ratio": current_noise_ratio,
                "noise_filter_status": best_cleanup["noise_info"].get("status", ""),
                "dominant_blocks": gain["dominant_block_count"],
                "non_dominant_blocks": gain["non_dominant_block_count"],
                "delta_dominant_blocks": 0,
                "delta_noise_blocks": -best_cleanup["noise_reduction"],
                "delta_dominant_aln": 0,
                "delta_noise_aln": 0,
                "net_gain": best_cleanup["noise_reduction"],
                "current_blocks": len(current_blocks),
                "current_scored_blocks": len(current_scored_blocks),
                "target_reached": int(current_reached),
                "nonempty": int(bool(current_scored_blocks)),
                "fill_mode_block_threshold": fill_mode_block_threshold,
                "score_mode": "block_limit_cleanup",
                "block_mode": int(block_mode),
                "block_limit": block_limit,
                "stopped": 1,
                "stop_reason": f"{stop_reason};cleanup_noise_reduction={best_cleanup['noise_reduction']}",
                "rescue_rounds": best_cleanup["rescue_rounds"],
                "rescue_action": best_cleanup["rescue_action"],
                "guard_action": best_cleanup["guard_action"],
                **initial_summary,
                **current_fill,
                "delta": current_score - old_score,
                **current_state,
                **state_columns(),
            })

    block_capped = False
    before_cap_count = len(current_scored_blocks)
    if block_mode and before_cap_count > block_limit:
        block_capped = True
        current_scored_blocks = sorted(
            current_scored_blocks,
            key=lambda block: (
                int(block.get("alnLen", 0) or 0),
                float(block.get("identity", 0.0) or 0.0),
                mapq_rank(block.get("mapq")),
            ),
            reverse=True,
        )[:block_limit]

    final_metrics = evaluate_final_metrics(
        current_scored_blocks, baseline, current_state,
        dominant_chr_pair_keys=dominant_chr_pair_keys,
        target_chr_fill=target_chr_fill, min_coverage=min_coverage,
        target_blocks=target_blocks, noise_ratio=current_noise_ratio)
    current_cov = final_metrics["coverage"]
    current_score = final_metrics["absolute_score"]
    current_reached = bool(final_metrics["target_reached"])
    current_fill = {k: v for k, v in final_metrics.items() if k.startswith("chr_fill_")}
    current_blocks = current_scored_blocks
    final_round = history[-1]["round"] + 1
    final_stop_reason = stop_reason
    if block_capped:
        final_stop_reason += f";cap {before_cap_count}->{len(current_scored_blocks)}"
    score_mode = (
        "block_limit_cap" if block_capped else
        "block_limit_cleanup" if cleanup_applied else
        "noise_aware_rollback_random_single_param" if noise_events else
        "noise_aware_self_stopping"
    )
    history.append({
        **initial_summary,
        **current_state,
        **final_metrics,
        **state_columns(),
        "round": final_round,
        "stage": "block_cap" if block_capped else "final",
        "changed_param": "",
        "temperature": temperature,
        "score": current_score,
        "accepted": int(block_capped),
        "is_best": 0,
        "raw_blocks": len(raw_blocks),
        "blocks_before_partner_prune": len(current_before),
        "dropped_by_partner_cap": len(current_drop),
        "blocks": len(current_scored_blocks),
        "noise_ratio": current_noise_ratio,
        "noise_ratio_scope": "selected_state_pre_cap_filter_rejection",
        "noise_filter_status": "disabled" if not noise_config["enabled"] else "selected_state",
        "delta": 0.0,
        "net_gain": 0.0,
        "score_mode": score_mode,
        "block_mode": int(block_mode),
        "block_limit": block_limit,
        "stopped": 1,
        "stop_reason": final_stop_reason,
    })

    current_state.update(initial_summary)
    current_state.update(final_metrics)
    current_state.update({
        "max_partners_per_chr": max_partners,
        "partner_cap_mode": partner_cap_mode,
        "target_chr_fill": target_chr_fill,
        "fill_mode_block_threshold": fill_mode_block_threshold,
        "score_mode": score_mode,
        "noise_ratio": current_noise_ratio,
        "noise_ratio_scope": "selected_state_pre_cap_filter_rejection",
        "block_mode": int(block_mode),
        "block_limit": block_limit,
        "block_capped": int(block_capped),
        "block_cap_removed": before_cap_count - len(current_scored_blocks),
        "auto_stop_reason": final_stop_reason,
        "auto_stopped_round": stopped_round,
        "selection_policy": "historical_best_accepted_then_block_cleanup_and_cap",
        "search_current": search_current,
        "historical_best_score": historical_best["score"],
        "historical_best_round": historical_best["round"],
        "historical_best_params": dict(historical_best["state"]),
        "historical_best_scored_blocks": len(historical_best["scored_blocks"]),
        "final_metrics": dict(final_metrics),
        "dominant_chr_pair_keys": dominant_chr_pair_keys,
        "dominant_chr_pair_records": dominant_chr_pair_records,
    })
    for row in history:
        row["absolute_score"] = row["score"]

    return (
        current_scored_blocks,
        current_state,
        history,
        current_score,
        current_cov,
        current_drop,
        current_report,
        current_before,
    )
