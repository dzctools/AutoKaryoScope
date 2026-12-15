# -*- coding: utf-8 -*-
"""Frozen AutoKyS v1.2 display voting mask. Never use this module for biological calls."""

from collections import defaultdict
from itertools import groupby

from .sv_models import SVEvent
from .utils import natural_key


AXES = ("upper", "lower")
OTHER = {"upper": "lower", "lower": "upper"}
SV_PRIORITY = {"SYN": 0, "INS_DEL": 1, "INS": 2, "DEL": 2, "FRAG_INV": 2,
               "INV": 3, "TRANS": 4, "FUSION": 4, "PARTNER_SWITCH": 4,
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
                lower=[b["lower"], *_interval(b, "lower")], strand=b["strand"])


class _Index:
    """Global chromosome neighbors, including other partners and competing hits."""

    def __init__(self, blocks):
        self.groups = {axis: defaultdict(list) for axis in AXES}
        self.rank = {axis: {} for axis in AXES}
        self.overlap = {axis: set() for axis in AXES}
        self.pairs = defaultdict(list)
        for b in blocks:
            for axis in AXES:
                self.groups[axis][b["pair"], b[axis]].append(b)
        for axis in AXES:
            other = OTHER[axis]
            for group in self.groups[axis].values():
                group.sort(key=lambda b: (_interval(b, axis), b[other], _interval(b, other),
                                          b["strand"]))
                previous_end = -1
                for i, b in enumerate(group):
                    self.rank[axis][id(b)] = i
                    start, end = _interval(b, axis)
                    if (start < previous_end or (i + 1 < len(group) and
                                                 _interval(group[i + 1], axis)[0] < end)):
                        self.overlap[axis].add(id(b))
                    previous_end = max(previous_end, end)
                    if axis == "upper":
                        self.pairs[b["pair"], b["upper"], b["lower"]].append(b)

    def clear(self, run):
        return all(id(b) not in self.overlap[a] for b in run for a in AXES)

    def consecutive(self, run, axis, step):
        ranks = [self.rank[axis][id(b)] for b in run]
        return all(b - a == step for a, b in zip(ranks, ranks[1:]))


def _inversions(index, min_size):
    for (pair, upper, lower), blocks in index.pairs.items():
        runs = [list(bs) for _, bs in groupby(blocks, key=lambda b: b["strand"])]
        if len(runs) < 2:
            continue
        votes = {strand: [_union_bp(_interval(b, a) for b in blocks if b["strand"] == strand)
                          for a in AXES] for strand in ("+", "-")}
        if all(a > b for a, b in zip(votes["+"], votes["-"])):
            main = "+"
        elif all(a < b for a, b in zip(votes["+"], votes["-"])):
            main = "-"
        else:
            continue  # No unambiguous background orientation on both axes.
        step = 1 if main == "+" else -1
        for i, run in enumerate(runs):
            if run[0]["strand"] == main:
                continue
            left = runs[i - 1][-1] if i else None
            right = runs[i + 1][0] if i + 1 < len(runs) else None
            spans = [_bounds(run, a) for a in AXES]
            coverage = [_union_bp(_interval(b, a) for b in run) for a in AXES]
            # Both flanks must also bracket the reversed run on the other assembly.
            lower_order = [left, *reversed(run), right]
            full = [left, *run, right]
            bracketed = bool(left and right and index.clear(full)
                             and index.consecutive(full, "upper", 1)
                             and index.consecutive(lower_order, "lower", step))
            dense = all(2 * bp >= hi - lo for bp, (lo, hi) in zip(coverage, spans))
            strong = bracketed and min(coverage) >= min_size and dense
            kind = "INV" if strong else "FRAG_INV"
            evidence = dict(main_strand=main, strand=run[0]["strand"], strand_union_bp=votes,
                            upper_covered_bp=coverage[0], lower_covered_bp=coverage[1],
                            bracketed=bracketed, dense=dense,
                            flanks=[_anchor(b) if b else None for b in (left, right)],
                            internal_ends=[_anchor(run[0]), _anchor(run[-1])])
            reason = ("bracketed reverse chain" if strong else
                      "reverse match; insufficient flanking, order or coverage evidence")
            yield SVEvent(kind, pair, upper, spans[0][0], lower, spans[1][0],
                          spans[0][1] - spans[0][0], support_blocks=run,
                          description=reason, evidence=evidence,
                          ref_interval=spans[0], qry_interval=spans[1])


def detect_inversions(blocks, min_blocks=5, min_size=1_000_000):
    """Coverage, not the legacy min_blocks count, qualifies a bracketed inversion."""
    return [e for e in _inversions(_Index(blocks), min_size) if e.sv_type == "INV"]


def detect_fragment_inversions(blocks, min_blocks=5, min_size=1_000_000):
    return [e for e in _inversions(_Index(blocks), min_size) if e.sv_type == "FRAG_INV"]


def _gaps(index, min_gap):
    for (pair, upper, lower), blocks in index.pairs.items():
        for prev, curr in zip(blocks, blocks[1:]):
            strand = prev["strand"]
            anchors = [prev, curr]
            if (strand != curr["strand"] or not index.clear(anchors)
                    or not index.consecutive(anchors, "upper", 1)
                    or not index.consecutive(anchors, "lower", 1 if strand == "+" else -1)):
                continue
            u = (_interval(prev, "upper")[1], _interval(curr, "upper")[0])
            first, second = (prev, curr) if strand == "+" else (curr, prev)
            q = (_interval(first, "lower")[1], _interval(second, "lower")[0])
            gu, gq = u[1] - u[0], q[1] - q[0]
            delta = gq - gu
            if (min(gu, gq) < 0 or delta == 0 or abs(delta) < min_gap
                    or 10 * min(gu, gq) > min_gap):
                continue
            kind = "INS" if delta > 0 else "DEL"
            yield SVEvent(kind, pair, upper, u[0], lower, q[0], abs(delta),
                          support_blocks=anchors, ref_interval=u, qry_interval=q,
                          description=f"{kind}-like retained-anchor gap (lower relative to upper)",
                          evidence=dict(upper_gap_bp=gu, lower_gap_bp=gq, delta_bp=delta,
                                        strand=strand, flanks=[_anchor(b) for b in anchors]))


def detect_large_gaps(blocks, min_gap=1_000_000):
    return list(_gaps(_Index(blocks), min_gap))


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
            anchored[key] = _union_bp(_interval(b, axis) for b in blocks)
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
                by_partner[b[other]].append(_interval(b, axis))
            weights = {p: _union_bp(intervals) for p, intervals in by_partner.items()}
            dominant, total = max(weights.values()), sum(weights.values())
            chrom_len = lengths[axis, pair, chrom]
            arms = [_arm(run, anchored, lengths) for run in runs]
            prefix_end = -1
            for i, (left, right) in enumerate(zip(runs, runs[1:])):
                la, ra = arms[i:i + 2]
                prefix_end = max(prefix_end, la[axis][2])
                p, q = left[0][other], right[0][other]
                if (min(weights[p], weights[q]) < dominant * min_ratio
                        or weights[p] + weights[q] < 0.60 * total
                        or any(min(arm[a + "_covered_bp"] for a in AXES) < min_size
                               or arm[axis][2] - arm[axis][1] < chrom_len * min_fraction
                               for arm in (la, ra))):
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
                   evidence=dict(junctions=juncs, precise_breakpoint=False),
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


def detect_all_sv(blocks, *, min_inv_size=1_000_000,
                  min_fusion_size=1_000_000, min_gap_size=1_000_000):
    index = _Index(blocks)
    events = [*_inversions(index, min_inv_size), *_partner_events(index, min_fusion_size),
              *_gaps(index, min_gap_size)]
    events.sort(key=lambda e: (e.pair, natural_key(e.ref_chr), e.ref_pos,
                               natural_key(e.qry_chr), e.qry_pos, e.sv_type))
    for i, e in enumerate(events, 1):
        e.event_id = f"EV{i:06d}"
    return events


def annotate_blocks_with_sv_events(blocks, sv_events):
    """Keep every event link; the legacy primary label only controls coloring."""
    for b in blocks:
        b.update(svType="SYN", svConfidence="", svDescription="", svEventIds=[])
    for event in sv_events or []:
        event_id = getattr(event, "event_id", "")
        confidence = getattr(event, "confidence", None)
        for b in event.support_blocks:
            if event_id and event_id not in b["svEventIds"]:
                b["svEventIds"].append(event_id)
            if SV_PRIORITY.get(event.sv_type, 1) >= SV_PRIORITY.get(b["svType"], 0):
                b.update(svType=event.sv_type, svDescription=event.description or event.sv_type,
                         svConfidence=round(confidence, 4) if confidence is not None else "")
    return blocks

