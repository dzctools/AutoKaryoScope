# -*- coding: utf-8 -*-
"""Candidate coordinate patterns in retained PAF anchors (0-based, half-open)."""

from collections import defaultdict
from itertools import groupby

from .paf import _integer, sequence_lengths
from .sv_models import SVEvent
from .utils import natural_key


AXES = ("upper", "lower")
OTHER = {"upper": "lower", "lower": "upper"}
MAX_INVERSION_TERMINAL_OVERLAP = 50
GITHUB_INV_MIN_SIZE = 1_000_000
SV_PRIORITY = {"SYN": 0, "INS_DEL": 1, "INS": 2, "DEL": 2, "FRAG_INV": 2,
               "INV_LIKE": 2, "INV": 3, "TRANS": 4, "FUSION": 4, "PARTNER_SWITCH": 4,
               "RECIPROCAL_TRANSLOCATION_LIKE": 5}


def _interval(b, axis):
    return int(b[axis + "Start"]), int(b[axis + "End"])


def _union_bp(intervals):
    total, last = 0, -1
    for start, end in sorted(intervals):
        total += max(0, end - max(last, start))
        last = max(last, end)
    return total


def _bounds(run, axis):
    intervals = [_interval(b, axis) for b in run]
    return min(x for x, _ in intervals), max(y for _, y in intervals)


def _anchor(b):
    return dict(upper=[b["upper"], *_interval(b, "upper")],
                lower=[b["lower"], *_interval(b, "lower")], strand=b["strand"],
                mapq=b.get("mapq"), pafType=b.get("pafType"))


def _validate_blocks(blocks, audit=None, genome_lengths=None):
    """Reject invalid coordinates before they can supply or remove neighbors."""
    blocks = list(blocks)
    report = {"status": "validating", "genome_validation": "declared_lengths_only"}
    if audit is not None:
        audit["input_validation"] = report
    try:
        if genome_lengths is not None:
            genome_lengths = [sequence_lengths(lengths, f"genome {i}")
                              for i, lengths in enumerate(genome_lengths)]
            report["genome_validation"] = "names_and_lengths"
        declared = {}
        for i, b in enumerate(blocks, 1):
            context = f"SV block {i}"
            try:
                pair = _integer(b["pair"], f"{context} pair")
                if pair < 0 or pair != b["pair"]:
                    raise ValueError(f"{context}: pair must be a nonnegative integer")
                if b["strand"] not in {"+", "-"}:
                    raise ValueError(f"{context}: invalid strand {b['strand']!r}")
                for offset, axis in enumerate(AXES):
                    name = b[axis]
                    length = _integer(b[axis + "Len"], f"{context} {axis}Len")
                    start = _integer(b[axis + "Start"], f"{context} {axis}Start")
                    end = _integer(b[axis + "End"], f"{context} {axis}End")
                    if not isinstance(name, str) or not name or length <= 0 or not 0 <= start < end <= length:
                        raise ValueError(f"{context}: invalid {axis} interval {name!r}:[{start},{end}); "
                                         f"require 0 <= start < end <= declared length {length}")
                    key = pair + offset, name
                    if key in declared and declared[key] != length:
                        raise ValueError(f"{context}: inconsistent declared length for genome {key[0]} {name!r}")
                    declared[key] = length
                    if genome_lengths is not None:
                        if pair + offset >= len(genome_lengths):
                            raise ValueError(f"{context}: pair {pair} outside supplied genomes")
                        if genome_lengths[pair + offset].get(name) != length:
                            raise ValueError(f"{context}: {axis} sequence name/length mismatch with genome "
                                             f"{pair + offset}: {name!r}:{length}")
            except (KeyError, TypeError) as exc:
                raise ValueError(f"{context}: incomplete or invalid block: {exc}") from exc
    except ValueError as exc:
        report.update(status="rejected", error=str(exc))
        if audit is not None:
            audit["records"].append(dict(status="NOT_EVALUATED", reason="invalid_input", check="input", error=str(exc)))
            audit["counts"]["NOT_EVALUATED"] = audit["counts"].get("NOT_EVALUATED", 0) + 1
            audit["reason_counts"]["invalid_input"] = audit["reason_counts"].get("invalid_input", 0) + 1
        raise
    report.update(status="ok" if blocks else "empty", blocks=len(blocks))
    return blocks


def _quality_reason(b, min_mapq):
    """minimap2 v2.30 format.c: P/I are primary, S/i secondary; tp is optional."""
    if b.get("pafType") in ("S", "i"):
        return "secondary_alignment"
    if b.get("pafType") not in (None, "", "P", "I"):
        return "unknown_paf_type"
    mq = b.get("mapq")
    if mq is None or mq == "":
        return "missing_mapq"
    try:
        mq = int(mq)
    except (ValueError, TypeError):
        return "invalid_mapq"
    if mq == 255:
        return "unavailable_mapq"
    if not 0 <= mq < 255:
        return "invalid_mapq"
    if mq < min_mapq:
        return "low_mapq"
    if b["strand"] not in ("+", "-"):
        return "unknown_strand"
    if any(s < 0 or e <= s for s, e in (_interval(b, a) for a in AXES)):
        return "invalid_interval"
    return None


class _Index:
    """Global chromosome neighbors, including other partners and competing hits."""

    def __init__(self, blocks, min_mapq=20, audit=None,
                 max_terminal_overlap=MAX_INVERSION_TERMINAL_OVERLAP, genome_lengths=None):
        blocks = _validate_blocks(blocks, audit, genome_lengths)
        self.audit = audit
        self.weak = set()
        self.groups = {axis: defaultdict(list) for axis in AXES}
        self.prior_end = {axis: {} for axis in AXES}
        self.rank = {axis: {} for axis in AXES}
        self.overlap = {axis: set() for axis in AXES}
        self.inversion_overlap = {axis: set() for axis in AXES}
        self.pairs = defaultdict(list)
        for b in blocks:
            reason = _quality_reason(b, min_mapq)
            if reason:
                self.weak.add(id(b))
                if audit is not None:
                    self.note("NOT_EVALUATED", reason, "anchor", b, anchor=_anchor(b),
                              mapq=b.get("mapq"), pafType=b.get("pafType"))
            for axis in AXES:
                self.groups[axis][b["pair"], b[axis]].append(b)
        for axis in AXES:
            other = OTHER[axis]
            for group in self.groups[axis].values():
                group.sort(key=lambda b: (_interval(b, axis), b[other], _interval(b, other),
                                          b["strand"]))
                previous_end = -1
                nonadjacent_end = -1
                for i, b in enumerate(group):
                    self.prior_end[axis][id(b)] = previous_end
                    self.rank[axis][id(b)] = i
                    start, end = _interval(b, axis)
                    if (start < previous_end or (i + 1 < len(group) and
                                                 _interval(group[i + 1], axis)[0] < end)):
                        self.overlap[axis].add(id(b))
                    # Only a single boundary neighbor can be reconciled; a third
                    # placement spanning the same bases remains a conflict.
                    if (start < nonadjacent_end or (i + 2 < len(group) and
                                                    _interval(group[i + 2], axis)[0] < end)):
                        self.inversion_overlap[axis].add(id(b))
                    if i and start < _interval(group[i - 1], axis)[1]:
                        left = group[i - 1]
                        if not self._terminal_overlap(left, b, axis, max_terminal_overlap):
                            self.inversion_overlap[axis].update((id(left), id(b)))
                    nonadjacent_end = previous_end
                    previous_end = max(previous_end, end)
                    if axis == "upper":
                        self.pairs[b["pair"], b["upper"], b["lower"]].append(b)

    def note(self, status, reason, check, b=None, **details):
        if self.audit is None:
            return
        row = dict(status=status, reason=reason, check=check)
        if b is not None:
            row.update(pair=b["pair"], upper=b["upper"], lower=b["lower"])
        row.update(details)
        self.audit["records"].append(row)
        for key, value in (("counts", status), ("reason_counts", reason)):
            counts = self.audit[key]
            counts[value] = counts.get(value, 0) + 1

    def _terminal_overlap(self, left, right, axis, limit):
        a, b = _interval(left, axis)
        c, d = _interval(right, axis)
        overlap = b - c
        return (0 < overlap <= limit and a < c < b < d
                and 100 * overlap <= min(b - a, d - c)
                and left[OTHER[axis]] == right[OTHER[axis]]
                and {left["strand"], right["strand"]} == {"+", "-"}
                and id(left) not in self.weak and id(right) not in self.weak)

    def clear(self, run, *, inversion=False):
        overlap = self.inversion_overlap if inversion else self.overlap
        return all(id(b) not in self.weak and
                   all(id(b) not in overlap[a] for a in AXES) for b in run)

    def consecutive(self, run, axis, step):
        ranks = [self.rank[axis][id(b)] for b in run]
        return all(b - a == step for a, b in zip(ranks, ranks[1:]))


def _ordered(index, run, strand, *, inversion=False):
    return (index.clear(run, inversion=inversion) and index.consecutive(run, "upper", 1)
            and index.consecutive(run, "lower", 1 if strand == "+" else -1))


def _clear_flank_tips(index, left, right, required):
    """Only the core-facing end of each high-quality flank anchors a tight junction."""
    for block, is_left in ((left, True), (right, False)):
        if id(block) in index.weak:
            return False
        for axis in AXES:
            lo, hi = _interval(block, axis)
            if hi - lo < required:
                return False
            use_high = is_left if axis == "upper" or block["strand"] == "+" else not is_left
            a, b = (hi - required, hi) if use_high else (lo, lo + required)
            group = index.groups[axis][block["pair"], block[axis]]
            rank = index.rank[axis][id(block)]
            if index.prior_end[axis][id(block)] > a:
                return False
            if rank + 1 < len(group) and group[rank + 1][axis + "Start"] < b:
                return False
    return True


def _distance(a, b, axis):
    lo, hi = _interval(a, axis)
    x, y = _interval(b, axis)
    return max(x - hi, lo - y, 0)


def _wing(index, run, reverse, reach, *, inversion=False):
    """Walk out from one boundary; a conflict or a distant block ends support."""
    wing = []
    for b in reversed(run) if reverse else run:
        if not index.clear([b], inversion=inversion):
            break
        if wing:
            adj = [b, wing[-1]] if reverse else [wing[-1], b]
            if (not _ordered(index, adj, b["strand"], inversion=inversion)
                    or any(_distance(*adj, a) > reach for a in AXES)):
                break
        wing.append(b)
    return wing


def _coverage(run):
    return [_union_bp(_interval(b, a) for b in run) for a in AXES]


def _orientation(index, blocks, runs, min_flank, reach, *, inversion=False):
    """Infer orientation from mutually outer, collinear ends, not strand votes.

    In particular, an interior rearrangement can cover more bp (or tiles)
    than both exterior chains combined. Never reinterpret those ends as INV.
    """
    if len(blocks) == 1:
        return None, "single_anchor_no_chain"
    if any(run[0]["strand"] not in ("+", "-") for run in runs):
        return None, "unknown_strand_in_chain"
    strand = blocks[0]["strand"]
    if strand not in ("+", "-") or blocks[-1]["strand"] != strand:
        return None, "discordant_terminal_strands"
    if len(runs) == 1:
        if _ordered(index, blocks, strand):
            return strand, "collinear_retained_chain"
        return None, "noncollinear_or_competing_anchors"
    first, last = blocks[0], blocks[-1]
    low, high = (first, last) if strand == "+" else (last, first)
    if (_interval(low, "lower")[0], _interval(high, "lower")[1]) != _bounds(blocks, "lower"):
        return None, "terminal_order_conflict"
    for run, reverse in ((runs[0], False), (runs[-1], True)):
        arm = _wing(index, run, reverse, reach, inversion=inversion)
        if not arm or min(_coverage(arm)) < min_flank:
            return None, "insufficient_terminal_support"
    return strand, "concordant_outer_chains"


def _pair_events(index, min_size, min_gap, min_flank, reach, scale_local_flanks=False):
    for (pair, upper, lower), blocks in index.pairs.items():
        if all(id(b) in index.weak for b in blocks):
            index.note("NOT_EVALUATED", "no_eligible_anchors", "orientation", blocks[0])
            continue
        runs = [list(bs) for _, bs in groupby(blocks, key=lambda b: b["strand"])]
        main, why = _orientation(index, blocks, runs, min_flank, reach, inversion=True)
        if not main or len(runs) == 1:
            status = ("NO_SIGNAL" if main else
                      "NOT_EVALUATED" if len(blocks) == 1 else "UNCERTAIN")
            if index.audit is not None:
                index.note(status, why, "orientation", blocks[0], baseline_strand=main,
                           ref_interval=_bounds(blocks, "upper"), qry_interval=_bounds(blocks, "lower"))
        # A distant terminal conflict is an orientation assessment, not a veto
        # on independently bracketed local geometry. Keep all raw competitors
        # in the index; the local check still requires both axes to be clean.
        if len(runs) > 1:
            for i in range(1, len(runs) - 1):
                local_main = runs[i - 1][0]["strand"]
                if (runs[i + 1][0]["strand"] != local_main
                        or (main is not None and local_main != main)):
                    continue
                step = 1 if local_main == "+" else -1
                run = runs[i]
                spans = [_bounds(run, a) for a in AXES]
                coverage = _coverage(run)
                wings = [_wing(index, runs[i - 1], True, reach, inversion=True),
                         _wing(index, runs[i + 1], False, reach, inversion=True)]
                flank_bp = [_coverage(w) for w in wings]
                left, right = runs[i - 1][-1], runs[i + 1][0]
                full = [left, *run, right]
                bracketed = (index.clear(full, inversion=True) and index.consecutive(full, "upper", 1)
                             and index.consecutive([left, *reversed(run), right], "lower", step))
                # Facing internal ends are reversed on the query axis.
                facing = {a: [(_interval(x, a)[1], _interval(y, a)[0])
                              for x, y in edges] for a, edges in (
                                  ("upper", [(left, run[0]), (run[-1], right)]),
                                  ("lower", [(left, run[-1]), (run[0], right)] if step == 1 else
                                   [(run[-1], left), (right, run[0])]))}
                breaks = {a: [sorted(gap) for gap in ends] for a, ends in facing.items()}
                overlap = {a: [max(0, x - y) for x, y in ends] for a, ends in facing.items()}
                exclusive = [bp - sum(overlap[a]) for a, bp in zip(AXES, coverage)]
                dense = all(2 * bp >= hi - lo for bp, (lo, hi) in zip(exclusive, spans))
                flank_support = [[bp - n for bp, n in zip(wing, ends)] for wing, ends in zip(
                    flank_bp, zip(overlap["upper"], overlap["lower"] if step == 1 else overlap["lower"][::-1]))]
                # Closely joined breakpoints constrain both axes independently.
                # Long or unresolved joins retain the usual outer-chain requirement.
                required_flank = min_flank
                if scale_local_flanks and all(hi - lo <= 50 for ends in breaks.values() for lo, hi in ends):
                    required_flank = min(min_flank, max(1000, min(exclusive)))
                if not bracketed and all(hi == lo for ends in breaks.values() for lo, hi in ends):
                    if (index.clear(run) and index.consecutive(full, "upper", 1)
                            and index.consecutive([left, *reversed(run), right], "lower", step)
                            and _clear_flank_tips(index, left, right, required_flank)):
                        bracketed = True
                        flank_support = [[required_flank] * 2 for _ in (left, right)]
                if not bracketed:
                    reason = "ambiguous_or_unbracketed_reverse_chain"
                elif min(min(bp) for bp in flank_support) < required_flank:
                    reason = "insufficient_local_flanks"
                elif any(hi - lo > reach for intervals in breaks.values() for lo, hi in intervals):
                    reason = "remote_breakpoint_flanks"
                elif min(exclusive) < min_size or not dense:
                    reason = "insufficient_reverse_coverage"
                else:
                    reason = "bracketed_reverse_chain"
                evidence = dict(baseline_strand=local_main,
                                baseline_basis=why if main else "local_bracketing_flanks",
                                chromosome_orientation=main,
                                chromosome_orientation_reason=why, main_strand=local_main,
                                strand=run[0]["strand"],
                                upper_covered_bp=coverage[0], lower_covered_bp=coverage[1],
                                flank_covered_bp=flank_bp, bracketed=bracketed, dense=dense,
                                exclusive_covered_bp=dict(zip(AXES, exclusive)) if bracketed else None,
                                exclusive_flank_covered_bp=flank_support if bracketed else None,
                                breakpoint_overlap_bp=overlap if bracketed else None,
                                breakpoint_intervals=breaks if bracketed else None,
                                flanks=[_anchor(left), _anchor(right)], reason=reason,
                                internal_ends=[_anchor(run[0]), _anchor(run[-1])])
                if reason != "bracketed_reverse_chain":
                    index.note("UNCERTAIN", reason, "inversion", run[0], ref_interval=spans[0],
                               qry_interval=spans[1], evidence=evidence)
                    continue
                yield SVEvent("INV", pair, upper, spans[0][0], lower, spans[1][0],
                              spans[0][1] - spans[0][0], support_blocks=run,
                              description="Bracketed local reversal relative to outer chains",
                              evidence=evidence, ref_interval=spans[0], qry_interval=spans[1])
        # In a single-orientation group a distant conflict can invalidate the
        # chromosome-wide chain, but not an independently clean local adjacency.
        # Do not apply inversion boundary reconciliation to asymmetric gaps.
        # Gap polarity is local: two same-strand anchors ordered on BOTH axes
        # determine lower-vs-upper insertion/deletion without a chromosome-wide
        # orientation. _gaps keeps the full competitor index and rejects mixed,
        # overlapping or nonconsecutive neighbors.
        for gap_strand in sorted({b["strand"] for b in blocks}):
            yield from _gaps(index, blocks, gap_strand, min_gap)


def _gaps(index, blocks, strand, min_gap):
    for prev, curr in zip(blocks, blocks[1:]):
        if prev["strand"] != strand or curr["strand"] != strand:
            continue
        anchors = [prev, curr]
        if not _ordered(index, anchors, strand):
            index.note("UNCERTAIN", "gap_flanks_not_collinear", "gap", prev,
                       flanks=[_anchor(prev), _anchor(curr)])
            continue
        u = (_interval(prev, "upper")[1], _interval(curr, "upper")[0])
        first, second = (prev, curr) if strand == "+" else (curr, prev)
        q = (_interval(first, "lower")[1], _interval(second, "lower")[0])
        gu, gq = u[1] - u[0], q[1] - q[0]
        delta = gq - gu
        if max(gu, gq) < min_gap:
            continue
        evidence = dict(upper_gap_bp=gu, lower_gap_bp=gq, delta_bp=delta, strand=strand,
                        baseline_strand=strand, baseline_basis="local_collinear_adjacency",
                        flanks=[_anchor(b) for b in anchors])
        if abs(delta) < min_gap or 10 * min(gu, gq) > min_gap:
            index.note("UNCERTAIN", "unresolved_bilateral_gap", "gap", prev,
                       ref_interval=u, qry_interval=q, **evidence)
            continue
        kind = "INS" if delta > 0 else "DEL"
        yield SVEvent(kind, prev["pair"], prev["upper"], u[0], prev["lower"], q[0], abs(delta),
                      support_blocks=anchors, ref_interval=u, qry_interval=q,
                      description=f"{kind}-like retained-anchor gap (lower relative to upper)",
                      evidence=dict(evidence, reason="asymmetric_collinear_gap"))



def _screen_span(core, left, right, axis, background, reach, contact, flank_bp):
    """Check order on one native axis and return conservative exclusive support."""
    def oriented(b):
        lo, hi = _interval(b, axis)
        return (-hi, -lo) if axis == "lower" and background == "-" else (lo, hi)

    ordered = core if axis == "upper" else reversed(core)
    intervals = [oriented(b) for b in ordered]
    for (lo, hi), (start, end) in zip(intervals, intervals[1:]):
        if start <= lo or end <= hi or start - hi > reach:
            return None
        shared = max(0, hi - start)
        if shared > contact or 100 * shared > min(hi-lo, end-start):
            return None
    low, high = intervals[0][0], intervals[-1][1]
    a, b = oriented(left)
    c, d = oriented(right)
    if not a < low < high < d or b > c:
        return None
    gaps = [low-b, c-high]
    covered = _union_bp(_interval(b, axis) for b in core)
    for gap, length in zip(gaps, [b-a, d-c]):
        shared = max(0, -gap)
        if gap > reach or 100 * shared > min(length, covered) or length-shared < flank_bp:
            return None
    exclusive = covered - sum(max(0, -g) for g in gaps)
    if 2 * exclusive < high-low:
        return None
    return dict(exclusive_bp=exclusive, flank_gaps_bp=gaps)


def _inversion_screens(index, strict, min_size, flank_bp, reach, contact):
    """Flag a bracketed, uniquely placed primary core despite unresolved boundaries.

    The backbone nominates candidates. Every supplied placement, including weak
    hits and other chromosome partners, can veto either axis of the core.
    """
    from bisect import bisect_left, bisect_right
    from itertools import accumulate

    claimed = {id(b) for e in strict if e.sv_type == "INV" for b in e.support_blocks}
    lookup = {}
    for (pair, upper, lower), blocks in index.pairs.items():
        backbone = [b for b in blocks if id(b) not in index.weak and b.get("pafType") in {"P", "I"}
                    and all(b[a+"End"] - b[a+"Start"] >= flank_bp for a in AXES)]
        runs = [list(group) for _, group in groupby(backbone, key=lambda b: b["strand"])]
        for left_run, core, right_run in zip(runs, runs[1:], runs[2:]):
            if any(id(b) in claimed for b in core):
                continue
            left, right = left_run[-1], right_run[0]
            background = left["strand"]
            stats = {a: _screen_span(core, left, right, a, background, reach, contact, flank_bp)
                     for a in AXES}
            if any(not v or v["exclusive_bp"] < min_size for v in stats.values()):
                continue
            spans = {a: _bounds(core, a) for a in AXES}
            support = {id(b) for b in [left, *core, right]}
            conflict = False
            for axis, chromosome in (("upper", upper), ("lower", lower)):
                key = axis, pair, chromosome
                group = index.groups[axis][pair, chromosome]
                if key not in lookup:
                    lookup[key] = ([b[axis+"Start"] for b in group],
                                   list(accumulate((b[axis+"End"] for b in group), max)))
                starts, max_ends = lookup[key]
                def neighbors(lo, hi):
                    for j in range(bisect_right(max_ends, lo), bisect_left(starts, hi)):
                        other = group[j]
                        a, b = _interval(other, axis)
                        if id(other) not in support and b > lo:
                            yield other, max(lo, a), min(hi, b)

                lo, hi = spans[axis]
                for other, start, end in neighbors(lo, hi):
                    # A contained alternative is a competing placement even when short.
                    a, b = _interval(other, axis)
                    overlap = end - start
                    if (overlap > contact or lo <= a and b <= hi
                            or 100 * overlap > min(hi-lo, b-a)):
                        conflict = True
                        break
                for flank in (left, right):
                    start, end = _interval(flank, axis)
                    masked = [(a, b) for other, a, b in neighbors(start, end)
                              if id(other) not in index.weak]
                    if start < hi and lo < end:
                        masked.append((max(lo, start), min(hi, end)))
                    if end - start - _union_bp(masked) < flank_bp:
                        conflict = True
                if conflict:
                    break
            if conflict:
                continue
            yield SVEvent("INV_LIKE", pair, upper, spans["upper"][0], lower, spans["lower"][0],
                          spans["upper"][1] - spans["upper"][0], support_blocks=core,
                          description="Inversion-like primary alignment chain; breakpoints unresolved",
                          evidence=dict(reason="bracketed_primary_core", formal_call=False,
                                        boundary_precision="unresolved", strand=core[0]["strand"],
                                        baseline_strand=background, axes=stats,
                                        flanks=[_anchor(left), _anchor(right)],
                                        core_anchors=[_anchor(b) for b in core]),
                          ref_interval=spans["upper"], qry_interval=spans["lower"])


def detect_inversions(blocks, min_blocks=5, min_size=1_000_000):
    """GitHub-compatible strand-run inversion detector.

    The historical public detector is deliberately kept independent of the
    strict local-geometry screen.  It groups retained PAF blocks by native
    chromosome pair, calls the minority strand, and applies the original
    five-block/one-Mb two-tier threshold.
    """
    events = []
    grouped = defaultdict(list)
    for block in blocks:
        grouped[(block["pair"], block["upper"], block["lower"])].append(block)
    for key, group in grouped.items():
        group.sort(key=lambda b: (int(b["upperStart"]), int(b["lowerStart"])))
        plus = sum(b.get("strand") == "+" for b in group)
        minus = sum(b.get("strand") == "-" for b in group)
        if not plus or not minus:
            continue
        dominant = "+" if plus >= minus else "-"
        reverse = "-" if dominant == "+" else "+"
        i = 0
        while i < len(group):
            if group[i].get("strand") != reverse:
                i += 1
                continue
            start = i
            while i < len(group) and group[i].get("strand") == reverse:
                i += 1
            run = group[start:i]
            if len(run) < min_blocks:
                continue
            ref_start = int(run[0]["upperStart"])
            ref_end = int(run[-1]["upperEnd"])
            coord_span = ref_end - ref_start
            aln_sum = sum(int(b.get("alnLen", 0) or 0) for b in run)
            if coord_span < min_size and aln_sum < min_size:
                continue
            evidence = dict(source="github_direction_vote", reason="github_direction_vote",
                            direction_basis="original_paf_block_strand", dominant_strand=dominant,
                            reverse_strand=reverse, plus_blocks=plus, minus_blocks=minus,
                            run_blocks=len(run), coordinate_span_bp=coord_span,
                            aligned_sum_bp=aln_sum, formal_call=False,
                            boundary_precision="run_coordinates", candidate_origin="directional_run")
            events.append(SVEvent("INV", key[0], key[1], ref_start, key[2],
                                  int(run[0]["lowerStart"]), coord_span,
                                  confidence=min(1.0, len(run) / 10.0 + 0.3),
                                  support_blocks=list(run),
                                  description=(f"INV: {key[1]}→{key[2]}, {len(run)} blocks, "
                                               f"coord_span={coord_span:,}bp, strand={reverse}"),
                                  evidence=evidence,
                                  ref_interval=(ref_start, ref_end),
                                  qry_interval=(int(run[0]["lowerStart"]),
                                                int(run[-1]["lowerEnd"]))))
    return events


def detect_fragment_inversions(blocks, min_blocks=5, min_size=1_000_000):
    """GitHub-compatible minority-strand runs below formal INV thresholds."""
    # Re-run the same exact grouping rule, retaining only below-threshold runs.
    grouped = defaultdict(list)
    for block in blocks:
        grouped[(block["pair"], block["upper"], block["lower"])].append(block)
    out = []
    for key, group in grouped.items():
        group.sort(key=lambda b: (int(b["upperStart"]), int(b["lowerStart"])))
        plus = sum(b.get("strand") == "+" for b in group); minus = sum(b.get("strand") == "-" for b in group)
        if not plus or not minus: continue
        dominant = "+" if plus >= minus else "-"; reverse = "-" if dominant == "+" else "+"; i = 0
        while i < len(group):
            if group[i].get("strand") != reverse: i += 1; continue
            start = i
            while i < len(group) and group[i].get("strand") == reverse: i += 1
            run = group[start:i]; span = int(run[-1]["upperEnd"]) - int(run[0]["upperStart"])
            aln = sum(int(b.get("alnLen", 0) or 0) for b in run)
            if len(run) >= min_blocks and (span >= min_size or aln >= min_size): continue
            ev = SVEvent("FRAG_INV", key[0], key[1], int(run[0]["upperStart"]), key[2], int(run[0]["lowerStart"]), span,
                         confidence=min(0.85, max(0.25, len(run)/max(1,min_blocks)*0.45+0.25)), support_blocks=list(run),
                         description=f"FRAG_INV: {key[1]}→{key[2]}, {len(run)} blocks, strand={reverse}",
                         evidence=dict(source="github_direction_vote", reason="github_direction_vote", direction_basis="original_paf_block_strand",
                                       dominant_strand=dominant, reverse_strand=reverse, plus_blocks=plus, minus_blocks=minus,
                                       run_blocks=len(run), coordinate_span_bp=span, aligned_sum_bp=aln, formal_call=False,
                                       boundary_precision="run_coordinates", candidate_origin="directional_run"),
                         ref_interval=(int(run[0]["upperStart"]),int(run[-1]["upperEnd"])),
                         qry_interval=(int(run[0]["lowerStart"]),int(run[-1]["lowerEnd"])))
            out.append(ev)
    return out


def detect_paf_strand_inversions(blocks):
    """Call one display-only INV candidate for every retained PAF ``-`` block.

    This reads PAF column 5 directly.  It does not infer a pair-wide baseline,
    merge adjacent blocks, reverse the orientation, or apply five-block/1-Mb
    thresholds.  A negative mapping direction is not biological confirmation.
    """
    events = []
    for block in blocks:
        if block.get("strand") != "-":
            continue
        ref_start, ref_end = _interval(block, "upper")
        qry_start, qry_end = _interval(block, "lower")
        size = min(ref_end - ref_start, qry_end - qry_start)
        evidence = dict(source="native_paf_strand_direct",
                        reason="native_paf_strand_direct",
                        direction_basis="raw_paf_column5",
                        strand="-", formal_call=False,
                        boundary_precision="exact_alignment_interval",
                        candidate_origin="native_paf_block")
        events.append(SVEvent(
            "INV", block["pair"], block["upper"], ref_start,
            block["lower"], qry_start, size, confidence=None,
            support_blocks=[block],
            description=(f"INV candidate: {block['upper']}→{block['lower']}, "
                         f"native PAF strand=-, alignment={block.get('alignmentId', block.get('pafLine', ''))}"),
            evidence=evidence, ref_interval=(ref_start, ref_end),
            qry_interval=(qry_start, qry_end)))
    return events


def detect_large_gaps(blocks, min_gap=1_000_000):
    return [e for e in _pair_events(_Index(blocks), 1_000_000, min_gap, 100_000, 1_000_000)
            if e.sv_type in ("INS", "DEL")]


def _arm(run, anchored, lengths):
    data = {"blocks": len(run)}
    for a in AXES:
        lo, hi = _bounds(run, a)
        data[a] = [run[0][a], lo, hi]
        data[a + "_covered_bp"] = _union_bp(_interval(b, a) for b in run)
        key = a, run[0]["pair"], run[0][a]
        data[a + "_chr_anchored_bp"] = anchored[key]
        data[a + "_chr_length_bp"] = lengths[key]
    return data


def _switches(index, min_size, min_ratio, min_fraction):
    found = []
    anchored, lengths = {}, {}
    for axis in AXES:
        for (pair, chrom), blocks in index.groups[axis].items():
            key = axis, pair, chrom
            anchored[key] = _union_bp(_interval(b, axis) for b in blocks if index.clear([b]))
            lengths[key] = max(int(b.get(axis + "Len") or 0) for b in blocks)
    for axis in AXES:
        other = OTHER[axis]
        for pair, chrom in sorted(index.groups[axis]):
            blocks = index.groups[axis][pair, chrom]
            runs = [list(bs) for _, bs in groupby(blocks, key=lambda b: b[other])]
            if len(runs) < 2:
                continue
            by_partner = defaultdict(list)
            for b in blocks:
                intervals = by_partner[b[other]]
                if index.clear([b]):
                    intervals.append(_interval(b, axis))
            weights = {p: _union_bp(intervals) for p, intervals in by_partner.items()}
            dominant, total = max(weights.values()), sum(weights.values())
            chrom_len = lengths[axis, pair, chrom]
            arms = [_arm(run, anchored, lengths) for run in runs]
            prefix_end = -1
            for i, (left, right) in enumerate(zip(runs, runs[1:])):
                la, ra = arms[i:i + 2]
                prefix_end = max(prefix_end, la[axis][2])
                p, q = left[0][other], right[0][other]
                ends = dict(axis=axis, chromosome=chrom, partners=[p, q],
                            flanks=[_anchor(left[-1]), _anchor(right[0])])
                if not all(index.clear(run)
                           and all(b["strand"] == run[0]["strand"] for b in run)
                           and index.consecutive(run, other, 1 if run[0]["strand"] == "+" else -1)
                           for run in (left, right)):
                    index.note("UNCERTAIN", "ambiguous_partner_arms", "partner", left[-1], **ends)
                    continue
                if (min(weights[p], weights[q]) < dominant * min_ratio
                        or weights[p] + weights[q] < 0.60 * total
                        or any(min(arm[a + "_covered_bp"] for a in AXES) < min_size
                               or arm[axis][2] - arm[axis][1] < chrom_len * min_fraction
                               for arm in (la, ra))):
                    index.note("UNCERTAIN", "insufficient_partner_arms", "partner", left[-1], **ends)
                    continue
                end, start = la[axis][2], ra[axis][1]
                if prefix_end > end or end > start:
                    continue
                # The last-starting anchor need not be the one ending nearest the junction.
                lb = max(left, key=lambda b: _interval(b, axis)[1])
                rb = right[0]
                flanks = [_anchor(lb), _anchor(rb)]
                junction = dict(axis=axis, chromosome=chrom, interval=[end, start],
                                flanks=flanks, arms=[la, ra], partner_union_bp=weights,
                                chromosome_length_bp=chrom_len)
                found.append((pair, junction, left + right, len(runs) == 2))
    return found


def _reciprocal(group, index):
    """Require an isolated 2x2 cycle and the *same physical arm end* at each junction."""
    if len(group) != 4 or not all(exclusive for _, _, _, exclusive in group):
        return False
    faces = defaultdict(dict)
    for _, j, run, _ in group:
        axis = j["axis"]
        other = OTHER[axis]
        for i, arm in enumerate(j["arms"]):
            u, v = arm["upper"][0], arm["lower"][0]
            key = (u, v)
            anchors = [b for b in run if b[other] == arm[other][0]]
            strand = anchors[0]["strand"]
            if (axis in faces[key] or not index.clear(anchors)
                    or any(b["strand"] != strand for b in anchors)
                    or not index.consecutive(anchors, other, 1 if strand == "+" else -1)):
                return False
            # Left arm joins at its high end; transform lower faces into upper orientation.
            faces[key][axis] = i if axis == "upper" or strand == "+" else 1 - i
    return len(faces) == 4 and all(f.get("upper") == f.get("lower") for f in faces.values())


def _junction_event(records, reciprocal):
    pair, first, _, _ = records[0]
    juncs = [r[1] for r in records]
    axis = first["axis"]
    right = first["flanks"][1]
    other = OTHER[axis]
    # Scalar positions locate a representative flank for legacy consumers, not a breakpoint.
    pos = {axis: first["interval"][1], other: right[other][1 if right["strand"] == "+" else 2]}
    kind = "RECIPROCAL_TRANSLOCATION_LIKE" if reciprocal else "PARTNER_SWITCH"
    support = {id(b): b for _, _, blocks, _ in records for b in blocks}
    return SVEvent(kind, pair, right["upper"][0], pos["upper"], right["lower"][0], pos["lower"],
                   None, support_blocks=list(support.values()),
                   description=("Complementary retained-anchor junctions; reciprocal exchange-like"
                                if reciprocal else "Chromosome partner switch; mechanism unresolved"),
                   evidence=dict(junctions=juncs, precise_breakpoint=False, baseline_strand=None,
                                 reason="complementary_junctions" if reciprocal else "partner_change"),
                   ref_interval=first["interval"] if axis == "upper" else None,
                   qry_interval=first["interval"] if axis == "lower" else None)


def _partner_events(index, min_size, min_ratio=0.20, min_fraction=0.05):
    records = _switches(index, min_size, min_ratio, min_fraction)
    by_node = {(pair, j["axis"], j["chromosome"]): (pair, j, blocks, exclusive)
               for pair, j, blocks, exclusive in records if exclusive}
    consumed = set()
    for row in records:
        pair, j, _, exclusive = row
        if id(j) in consumed or not exclusive or j["axis"] != "upper":
            continue
        partners = [arm["lower"][0] for arm in j["arms"]]
        cols = [by_node.get((pair, "lower", p)) for p in partners]
        if not all(cols):
            continue
        uppers = [{arm["upper"][0] for arm in c[1]["arms"]} for c in cols]
        if uppers[0] != uppers[1] or j["chromosome"] not in uppers[0]:
            continue
        alt, = uppers[0] - {j["chromosome"]}
        second = by_node.get((pair, "upper", alt))
        group = [row, second, *cols]
        if second and {a["lower"][0] for a in second[1]["arms"]} == set(partners):
            if _reciprocal(group, index):
                consumed.update(id(r[1]) for r in group)
                yield _junction_event(group, True)
    for row in records:
        if id(row[1]) not in consumed:
            yield _junction_event([row], False)


def detect_fusions(blocks, min_support=10, min_size=1_000_000,
                   min_partner_ratio=0.20, min_upper_span_fraction=0.05):
    """Compatibility entry point; returns undirected partner/reciprocal candidates."""
    return list(_partner_events(_Index(blocks), min_size, min_partner_ratio, min_upper_span_fraction))


def detect_all_sv(blocks, min_inv_blocks=5, min_inv_size=50,
                  min_fusion_support=10, min_fusion_size=1_000_000, min_gap_size=1_000_000,
                  *, audit=None, min_mapq=20, min_flank_bp=None, max_flank_gap=1_000_000, fasta_paths=None,
                  max_terminal_overlap=MAX_INVERSION_TERMINAL_OVERLAP, genome_lengths=None,
                  inversion_blocks=None):
    """Return coordinate candidates only; populate an optional audit dictionary per call.

    counts and reason_counts count observation records (not independent loci).
    NO_SIGNAL applies only to the named check on retained coordinates, never to
    sequence content. NOT_EVALUATED / UNCERTAIN are not SVEvent objects. Empty
    input contains no assessable pair. Legacy block-count arguments are ignored.
    Every entry point rejects malformed/out-of-bounds anchors before indexing,
    including weak competitors. Optional genome_lengths is an ordered sequence
    of complete ID->length mappings, one per genome row, to verify actual inputs.
    """
    specified_flank = min_flank_bp
    if min_flank_bp is None:
        min_flank_bp = 100_000
    if (not 0 <= min_mapq <= 254 or min(min_inv_size, min_gap_size, min_fusion_size,
                                          min_flank_bp) <= 0 or max_flank_gap < 0 or max_terminal_overlap < 0):
        raise ValueError("Invalid evidence threshold")
    if audit is not None:
        audit.update(records=[], counts={}, reason_counts={})
        audit["thresholds"] = dict(min_inv_size=min_inv_size, min_gap_size=min_gap_size,
                                   github_inv_min_blocks=5, github_inv_min_size=GITHUB_INV_MIN_SIZE,
                                   inversion_input_scope="explicit inversion_blocks" if inversion_blocks is not None else "blocks",
                                   inversion_method="native_paf_strand_direct",
                                   min_fusion_size=min_fusion_size, min_mapq=min_mapq,
                                   min_flank_bp=min_flank_bp, scale_tightly_bracketed_flanks=specified_flank is None, max_flank_gap=max_flank_gap,
                                   max_terminal_overlap=max_terminal_overlap)
    index = _Index(blocks, min_mapq, audit, max_terminal_overlap, genome_lengths)
    if not index.pairs:
        index.note("NOT_EVALUATED", "no_retained_anchors", "input")
    # Keep rc10's non-inversion calls. Native INV candidates read PAF column 5
    # directly from the final retained drawing blocks; the older GitHub run
    # detectors remain public compatibility helpers only.
    non_inversion = [e for e in _pair_events(index, min_inv_size, min_gap_size, min_flank_bp,
                                             max_flank_gap, specified_flank is None)
                     if e.sv_type not in {"INV", "INV_LIKE", "FRAG_INV"}]
    inv_input = blocks if inversion_blocks is None else inversion_blocks
    events = [*detect_paf_strand_inversions(inv_input),
              *non_inversion, *_partner_events(index, min_fusion_size)]
    events.sort(key=lambda e: (e.pair, natural_key(e.ref_chr), e.ref_pos,
                               natural_key(e.qry_chr), e.qry_pos, e.sv_type))
    for i, e in enumerate(events, 1):
        e.event_id = f"EV{i:06d}"
        types = defaultdict(int)
        for b in e.support_blocks:
            types[b.get("pafType") or "UNREPORTED"] += 1
        e.evidence.update(status="CANDIDATE", mapping_scope=("bracketed_assembly_sequences" if e.evidence["reason"] == "sequence_verified_reverse_gap" else "retained_anchors_only"),
                          support_min_mapq=min((int(b["mapq"]) for b in e.support_blocks), default=None),
                          support_paf_type_counts=dict(types))
        index.note("CANDIDATE", e.evidence["reason"], e.sv_type, pair=e.pair,
                   event_id=e.event_id, upper=e.ref_chr, lower=e.qry_chr,
                   ref_interval=None if e.ref_start is None else [e.ref_start, e.ref_end],
                   qry_interval=None if e.qry_start is None else [e.qry_start, e.qry_end])
    return events


def support_identity(b):
    """Match drawing copies only when the source record and native geometry agree."""
    if not b.get("alignmentId"):
        return id(b)
    return (b["alignmentId"], b["pair"], b["upper"], *_interval(b, "upper"),
            b["lower"], *_interval(b, "lower"), b["strand"], b.get("mapq"), b.get("pafType"))


def unplotted_inversion_links(events, plotted):
    """Extra evidence for the SV color layer, separate from the ASA display set."""
    from .display_policy import display_evidence
    present = {support_identity(b) for b in plotted}
    extra = []
    for event in events:
        if event.sv_type not in {"INV", "FRAG_INV"}:
            continue
        if event.support_blocks:
            for b in event.support_blocks:
                key = support_identity(b)
                if key not in present:
                    extra.append({k: v for k, v in b.items() if not k.startswith("_asa_")})
                    present.add(key)
        elif event.evidence.get("sequence_identity") == 1.0:
            # Both exact FASTA sequences establish this ungapped alignment.
            b = dict(pair=event.pair, upper=event.ref_chr, lower=event.qry_chr,
                     upperStart=event.ref_start, upperEnd=event.ref_end,
                     lowerStart=event.qry_start, lowerEnd=event.qry_end,
                     strand=event.evidence["strand"], alnLen=event.size,
                     identity=1.0, mapq=None, svType=event.sv_type, displayType=event.sv_type,
                     displayStatus="sv", assessmentStatus="CANDIDATE",
                     svEventIds=[event.event_id], svDescription="Exact local FASTA alignment")
            b["svDisplayEvidence"] = display_evidence(event.to_dict(), b)
            extra.append(b)
    return extra


def annotate_blocks_with_sv_events(blocks, sv_events):
    """Decorate supported types only; keep unknown evidence outside event style."""
    from .display_policy import project_record, display_evidence
    sv_events = list(sv_events or ())
    copies = {support_identity(b): {} for event in sv_events for b in event.support_blocks}
    for b in blocks:
        if copies:
            targets = copies.get(support_identity(b))
            if targets is not None:
                targets[id(b)] = b
        b.update(svType="UNCLASSIFIED", svConfidence="", svDescription="", svEventIds=[],
                 displayStatus="normal", biologicalNormality="not_asserted")
        b.pop("svDisplayEvidence",None)
        if "displayType" in b:b["displayType"]="UNCLASSIFIED"
        if "displayReason" in b:b["displayReason"]="no_supported_type_decoration;native_alignment_only"
        b.setdefault("assessmentStatus", "NOT_CALLED")
        b.setdefault("assessmentReasons", [])
    for event in sv_events or []:
        raw=event.to_dict()
        policy=project_record(raw)
        event_id=getattr(event,"event_id","")
        confidence=getattr(event,"confidence",None)
        targets = {}
        for source in event.support_blocks:
            targets.update(copies.get(support_identity(source), {}))
        for b in targets.values():
            b["assessmentStatus"]=policy["assessmentStatus"]
            reason=event.evidence.get("reason") or policy["displayReason"]
            if reason not in b["assessmentReasons"]:b["assessmentReasons"].append(reason)
            b["assessmentConfidence"]=confidence
            if policy["displayStatus"]!="sv":b["displayType"]="UNCLASSIFIED"
            # Retained for TSV/backward compatibility; never displayed for an
            # unclassified alignment and never sufficient to allow decoration.
            b["svConfidence"]=round(confidence,4) if confidence is not None else ""
            # Net-gap candidates retain their exported association even though
            # they no longer qualify for a pure INS/DEL color.
            if policy["displayStatus"]=="sv" or event.evidence.get("reason")=="asymmetric_collinear_gap":
                if event_id and event_id not in b["svEventIds"]:b["svEventIds"].append(event_id)
            if policy["displayStatus"]!="sv":continue
            if SV_PRIORITY.get(event.sv_type,1)>=SV_PRIORITY.get(b["svType"],0):
                b.update(svType=event.sv_type,displayStatus="sv",displayType=event.sv_type,
                         svDescription=event.description or event.sv_type,
                         svDisplayEvidence=display_evidence(raw,b))
    return blocks


def classify_basic_sv(blocks, *, min_event_bp=1000, complete_genome_competition=False,
                      min_mapq=20, inv_flank_bp=100000):
    """Type-first review API; separate from legacy >=1Mb figure candidates.

    Input must retain native PAF target=upper/query=lower cg CIGAR and line IDs.
    Each original pair is assessed independently. Event IDs are pair-local;
    pair_event_id namespaces them without changing existing single-pair IDs.
    The returned records separate type, boundary and scope. No probabilities,
    ancestry or automatic fusion claims are returned. See local_sv_types.py.
    """
    from .local_sv_types import (cigar_segments, inversions, cigar_indels,
                                 gap_pairs, assess_fusion_scope)
    if any(type(v) is not int for v in (min_event_bp,min_mapq,inv_flank_bp)) or min_event_bp <= 0 or not 0 <= min_mapq <= 254 or inv_flank_bp <= 0:
        raise ValueError("Invalid review profile")
    blocks = _validate_blocks(blocks)
    prepared = []
    seen_lines = set()
    for b in blocks:
        b = dict(b)
        if not b.get("cigar") or not isinstance(b.get("pafLine"), int):
            raise ValueError("Type review requires native cg CIGAR and PAF line IDs")
        line_key = b['pair'], b['pafLine']
        if line_key in seen_lines:
            raise ValueError("Type review requires unique PAF line IDs within each pair")
        seen_lines.add(line_key)
        ops = cigar_segments(b)
        denominator = sum(x["n"] for x in ops if x["op"] in {"=", "X"})
        b["identity_aligned"] = (None if not denominator or any(x["op"] == "M" for x in ops)
                                 else sum(x["n"] for x in ops if x["op"] == "=") / denominator)
        prepared.append(b)
    from .display_policy import project_record
    by_pair = defaultdict(list)
    for b in prepared:
        by_pair[b['pair']].append(b)
    events = []
    fusion_by_pair = []
    for pair, native in sorted(by_pair.items()):
        events.extend([*inversions(native,min_event_bp,flank_matches=inv_flank_bp,min_mapq=min_mapq),
                       *cigar_indels(native,min_event_bp,min_mapq=min_mapq),
                       *gap_pairs(native,min_event_bp,min_mapq=min_mapq)])
        fusion_by_pair.append(dict(pair=pair, **project_record(
            assess_fusion_scope(native, complete_genome_competition))))
    return dict(events=[project_record(r) for r in events],
                fusion=project_record(assess_fusion_scope(prepared, complete_genome_competition)),
                fusion_by_pair=fusion_by_pair)
