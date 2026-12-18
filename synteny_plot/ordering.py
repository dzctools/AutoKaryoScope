# -*- coding: utf-8 -*-
"""Chromosome ordering and display-only flip parsing."""

import sys

from .filters import count_chr_pair_blocks
from .utils import natural_key, split_csv

def choose_order(records, matched_ids, mode="input"):
    ids = [r["seq_id"] for r in records if r["seq_id"] in matched_ids]
    rec = {r["seq_id"]: r for r in records}

    if mode == "input":
        return ids
    if mode == "name":
        return sorted(ids, key=natural_key)
    if mode == "length":
        return sorted(ids, key=lambda x: rec[x]["length"], reverse=True)

    raise ValueError(f"Unknown order mode: {mode}")


def choose_synteny_orders(records_by_row, matched_by_row, blocks, dominant_chr_pair_keys=None):
    """
    Order chromosomes by passing the dominant chromosome-pair skeleton downward.

    Row 0 keeps FASTA/input order. For each lower row, chromosomes with a dominant
    partner in the row above are placed according to that already-ordered upper
    chromosome. This makes row 1 follow row 0, row 2 follow row 1, and so on.
    Non-dominant chromosomes are appended using the older strongest-block fallback.
    """
    n = len(records_by_row)
    if n == 0:
        return []

    input_index = [
        {r["seq_id"]: idx for idx, r in enumerate(records_by_row[i])}
        for i in range(n)
    ]

    dominant_keys_by_pair = {i: set() for i in range(max(0, n - 1))}
    for key in (dominant_chr_pair_keys or []):
        try:
            pair, upper, lower = int(key[0]), str(key[1]), str(key[2])
        except Exception:
            continue
        if 0 <= pair < n - 1:
            dominant_keys_by_pair[pair].add((upper, lower))

    def cluster_shared_lower(order, row):
        """Keep upper chromosomes adjacent when they share one dominant lower chromosome."""
        if row >= n - 1 or not order:
            return order

        lower_to_uppers = {}
        for upper, lower in sorted(dominant_keys_by_pair.get(row, set()),
                                   key=lambda key: (natural_key(key[1]), natural_key(key[0]))):
            if upper in order:
                lower_to_uppers.setdefault(lower, []).append(upper)

        pos = {chr_id: idx for idx, chr_id in enumerate(order)}
        upper_to_group = {}
        for lower, uppers in sorted(lower_to_uppers.items(), key=lambda item: natural_key(item[0])):
            unique = sorted(set(uppers), key=lambda x: pos.get(x, 10**9))
            if len(unique) < 2:
                continue
            for upper in unique:
                upper_to_group[upper] = lower

        if not upper_to_group:
            return order

        used = set()
        clustered = []
        for chr_id in order:
            if chr_id in used:
                continue
            lower = upper_to_group.get(chr_id)
            if lower is None:
                clustered.append(chr_id)
                used.add(chr_id)
                continue
            group = sorted(
                {x for x in lower_to_uppers.get(lower, []) if x in pos},
                key=lambda x: pos.get(x, 10**9),
            )
            for member in group:
                if member not in used:
                    clustered.append(member)
                    used.add(member)

        clustered.extend([x for x in order if x not in used])
        return clustered

    row_orders = []
    row0 = [r["seq_id"] for r in records_by_row[0] if r["seq_id"] in matched_by_row[0]]
    row_orders.append(cluster_shared_lower(row0, 0))

    for row in range(1, n):
        ids = [r["seq_id"] for r in records_by_row[row] if r["seq_id"] in matched_by_row[row]]
        prev_pos = {c: i for i, c in enumerate(row_orders[row - 1])}

        pair_blocks = [b for b in blocks if int(b["pair"]) == row - 1]
        stat = count_chr_pair_blocks(pair_blocks)

        best_upper_for_lower = {}
        for x in stat.values():
            lower = x["lower"]
            candidate = (x["upper"], x["aln_sum"], x["block_count"])
            if lower not in best_upper_for_lower:
                best_upper_for_lower[lower] = candidate
            else:
                old = best_upper_for_lower[lower]
                # Equal support follows the declared upper-row order, then ID;
                # it must not follow the order of records in the PAF.
                rank = lambda value: (-value[1], -value[2],
                                      prev_pos.get(value[0], 10**9), natural_key(value[0]))
                if rank(candidate) < rank(old):
                    best_upper_for_lower[lower] = candidate

        # Dominant skeleton is the primary ordering signal.
        dominant_best_upper_for_lower = {}
        for upper, lower in sorted(dominant_keys_by_pair.get(row - 1, set()),
                                   key=lambda key: (natural_key(key[1]), natural_key(key[0]))):
            x = stat.get((row - 1, upper, lower), {})
            candidate = (
                upper,
                int(x.get("aln_sum", 0) or 0),
                int(x.get("block_count", 0) or 0),
            )
            if lower not in dominant_best_upper_for_lower:
                dominant_best_upper_for_lower[lower] = candidate
            else:
                old = dominant_best_upper_for_lower[lower]
                # Prefer the dominant partner that is already visible above, then stronger support.
                def rank(value):
                    position = prev_pos.get(value[0], 10**9)
                    return (position == 10**9, -value[1], -value[2],
                            position, natural_key(value[0]))
                if rank(candidate) < rank(old):
                    dominant_best_upper_for_lower[lower] = candidate

        dominant_by_slot = {}
        for lower, (upper, aln_sum, block_count) in dominant_best_upper_for_lower.items():
            if lower not in ids or upper not in prev_pos:
                continue
            slot = prev_pos[upper]
            dominant_by_slot.setdefault(slot, []).append((lower, int(aln_sum), int(block_count)))

        fallback_by_slot = {}
        for lower, (upper, aln_sum, block_count) in best_upper_for_lower.items():
            if lower not in ids or lower in dominant_best_upper_for_lower or upper not in prev_pos:
                continue
            slot = prev_pos[upper]
            fallback_by_slot.setdefault(slot, []).append((lower, int(aln_sum), int(block_count)))

        used = set()
        ordered = []

        def append_group(group):
            group.sort(key=lambda x: (-x[1], -x[2], input_index[row].get(x[0], 10**9), natural_key(x[0])))
            for lower, _, _ in group:
                if lower not in used:
                    ordered.append(lower)
                    used.add(lower)

        # Walk the already ordered upper row slot by slot. Each lower chromosome is
        # inserted at the slot of its dominant upper partner, so the skeleton is
        # propagated vertically instead of merely sorted by support strength.
        for slot in range(len(row_orders[row - 1])):
            append_group(dominant_by_slot.get(slot, []))
            append_group(fallback_by_slot.get(slot, []))

        remaining = [x for x in ids if x not in used]
        remaining.sort(key=lambda x: (input_index[row].get(x, 10**9), natural_key(x)))
        ordered.extend(remaining)
        row_orders.append(cluster_shared_lower(ordered, row))

    return row_orders


def parse_turn_spec_multi(turn, labels, n_genomes):
    """
    Supported:
      --turn chr1,chr2
          flips chromosomes in genome row 0

      --turn '0:chr1,chr2;2:chr5'
          flips chr1/chr2 in row 0 and chr5 in row 2

      --turn 'top:chr1;bottom:chr2'
          aliases for row 0 and row 1

      --turn 'T2T:chr1;Pub:chr2'
          uses genome label as row selector
    """
    out = {i: set() for i in range(n_genomes)}
    turn = (turn or "").strip()

    if not turn or turn.lower() in {"none", "na", "null", "-"}:
        return out

    def row_from_key(key):
        key = key.strip()
        if key == "top":
            return 0
        if key == "bottom":
            return 1 if n_genomes > 1 else None
        if key.isdigit():
            i = int(key)
            return i if 0 <= i < n_genomes else None
        for i, lab in enumerate(labels):
            if key == lab:
                return i
        return None

    if ":" not in turn:
        for x in split_csv(turn):
            out[0].add(x)
        return out

    for part in [x.strip() for x in turn.split(";") if x.strip()]:
        if ":" not in part:
            for x in split_csv(part):
                out[0].add(x)
            continue

        key, vals = part.split(":", 1)
        row = row_from_key(key)
        if row is None:
            print(f"[warning] cannot resolve --turn group: {key}", file=sys.stderr)
            continue
        for x in split_csv(vals):
            out[row].add(x)

    return out
