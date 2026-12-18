"""Optional guided recovery of residual exact paths after normal partner voting.

The pass never removes a baseline row or transfers quality across alignments.
Projection evidence and competing exact paths are separate ablations.
"""
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from math import inf

from .filters import mapq_rank, placement_priority, block_tiebreak


def _merge(spans):
    result = []
    for lo, hi in sorted(spans):
        if result and lo <= result[-1][1]:
            result[-1] = result[-1][0], max(hi, result[-1][1])
        else:
            result.append((lo, hi))
    return result


def _uncovered(spans, lo, hi):
    first = max(0, bisect_right(spans, (lo, inf)) - 1)
    total = hi - lo
    for i in range(first, len(spans)):
        a, b = spans[i]
        if a >= hi:
            break
        total -= max(0, min(hi, b) - max(lo, a))
    return total


def _axis(b, name):
    return (b["pair"], name, b[name]), b[name+"Start"], b[name+"End"]


def _length(b, axis):
    return b[axis+"End"] - b[axis+"Start"]


def _center(b, axis):
    return (b[axis+"Start"] + b[axis+"End"]) / 2


def _anchors(by_pair):
    """Weighted orientation and intercept from independent retained anchors."""
    result = {}
    for pair, rows in by_pair.items():
        weights = Counter()
        for b in rows:
            weights[b["strand"]] += b["alnLen"]
        if not weights or len(set(weights.values())) < len(weights):
            continue
        strand = max(weights, key=weights.get)
        sign = 1 if strand == "+" else -1
        vals = sorted((_center(b,"lower") - sign*_center(b,"upper"), b["alnLen"])
                      for b in rows if b["strand"] == strand)
        mass = 0
        for offset, weight in vals:
            mass += weight
            if mass * 2 >= weights[strand]:
                result[pair] = (sign, offset)
                break
    return result


def _junction_evidence(rows, requested, conflicts, dominated):
    """Evaluate one shared boundary in O(k log² k), without listing all peers.

    Reciprocal half overlap means each span lies between half and twice
    the query length. Split the upper-span interval into disjoint binary
    ranges. In each range, count matching lower spans and sweep descending
    identity to find the greatest MAPQ of strictly better primary rows.
    """
    if len(rows) < 2 or not any(r["alignmentId"] in requested for r in rows):
        return
    ordered = sorted(rows, key=lambda b: _length(b, "upper"))
    widths = [_length(b, "upper") for b in ordered]
    size = 1 << (len(rows) - 1).bit_length()
    queries = defaultdict(list)
    for b, span in zip(ordered, widths):
        if b["alignmentId"] not in requested:
            continue
        start = size + bisect_left(widths, (span + 1) // 2)
        end = size + bisect_right(widths, 2 * span)
        while start < end:
            if start & 1:
                queries[start].append(b)
                start += 1
            if end & 1:
                end -= 1
                queries[end].append(b)
            start //= 2
            end //= 2

    counts = Counter()
    for node, batch in queries.items():
        # A complete binary node spans one aligned slice of the sorted rows.
        level = 1 << (node.bit_length() - 1)
        left = (node - level) * (size // level)
        group = ordered[left:left + size // level]
        spans = sorted(_length(b, "lower") for b in group)
        primaries = sorted((b for b in group if placement_priority(b) != 2),
                           key=lambda b: -b["identity"])
        n = len(spans)
        tree = [-1] * (2 * n)
        j = 0
        for b in sorted(batch, key=lambda r: -r["identity"]):
            aid = b["alignmentId"]
            height = _length(b, "lower")
            lo = bisect_left(spans, (height + 1) // 2)
            hi = bisect_right(spans, 2 * height)
            counts[aid] += hi - lo
            if counts[aid] > 1:  # includes the candidate itself exactly once
                conflicts.add(aid)
            while j < len(primaries) and primaries[j]["identity"] > b["identity"]:
                peer = primaries[j]
                j += 1
                pos = n + bisect_left(spans, _length(peer, "lower"))
                value = mapq_rank(peer["mapq"])
                while pos and tree[pos] < value:
                    tree[pos] = value
                    pos //= 2
            lo += n
            hi += n
            quality = mapq_rank(b["mapq"])
            while lo < hi:
                if lo & 1:
                    if tree[lo] > quality:
                        dominated.add(aid)
                        break
                    lo += 1
                if hi & 1:
                    hi -= 1
                    if tree[hi] > quality:
                        dominated.add(aid)
                        break
                lo //= 2
                hi //= 2


def recover(canonical, kept, params, protected, mode):
    from .asa import cigar_segments, pair_key, _merge_add

    if mode not in ("backbone", "projection", "path", "combined"):
        raise ValueError("Invalid guided local recovery mode")
    retained = {b["alignmentId"] for b in kept}
    have = defaultdict(list)
    anchors = defaultdict(list)
    junctions = defaultdict(list)
    partners = defaultdict(set)
    rejected = Counter()
    for b in kept:
        pair = pair_key(b)
        for name, other in (("upper","lower"), ("lower","upper")):
            key, u, v = _axis(b, name)
            have[key].append((u, v))
            partners[key].add(b[other])
        if b["alignmentId"] in protected:
            anchors[pair].append(b)
    requested = set()
    for b in canonical:
        exact = bool(cigar_segments(b))
        if exact:
            # Even rows that cannot be added may compete with another row.
            for end in ("Start", "End"):
                junctions[pair_key(b)+(end,b["upper"+end],b["lower"+end])].append(b)
        if b["alignmentId"] in retained:
            continue
        if not exact:
            rejected["no_exact_geometry"] += 1
        elif b["identity"] <= .5 or (placement_priority(b) == 2 and mapq_rank(b["mapq"]) <= 0):
            rejected["insufficient_support"] += 1
        else:
            requested.add(b["alignmentId"])
    conflicts, dominated = set(), set()
    if requested:
        for group in junctions.values():
            _junction_evidence(group, requested, conflicts, dominated)
    occupied = {key: _merge(spans) for key, spans in have.items()}
    context = _anchors(anchors)
    supported = defaultdict(list)
    for rows in anchors.values():
        for b in rows:
            pair = pair_key(b)
            if pair not in context:
                continue
            sign, offset = context[pair]
            if abs(_center(b, "lower") - sign * _center(b, "upper") - offset) <= min(
                    _length(b, "upper"), _length(b, "lower")):
                for a in ("upper", "lower"):
                    supported[pair + (a,)].append((b[a+"Start"], b[a+"End"]))
    supported = {k:_merge(v) for k,v in supported.items()}
    cap = params["max_partners_per_chr"]
    cap_mode = params["partner_cap_mode"]
    proposals = []
    for b in canonical:
        if b["alignmentId"] not in requested:
            continue
        pair = pair_key(b)
        uk,x,z = _axis(b,"upper")
        lk,y,w = _axis(b,"lower")
        u = _uncovered(occupied.get(uk, ()), x, z)/(z-x)
        l = _uncovered(occupied.get(lk, ()), y, w)/(w-y)
        primary = placement_priority(b) != 2
        quality = mapq_rank(b["mapq"])
        conflict = b["alignmentId"] in conflicts
        reason = None
        err = inf
        if pair in context:
            sign, offset = context[pair]
            # A local inversion may have the opposite strand from the backbone.
            # Only its midpoint is compared to the surrounding coordinate frame.
            err = abs(_center(b,"lower") - sign*_center(b,"upper") - offset)
        span = min(z-x,w-y)
        moderate = b["identity"] >= .90 and quality > 0
        if mode in ("path","combined") and conflict and moderate and primary:
            # A same-locus alternative with inferior confidence on both
            # measures cannot displace or join the stronger primary path.
            if b["alignmentId"] not in dominated:
                reason = "independent_exact_path"
        elif mode in ("backbone", "projection", "combined") and max(u,l) >= .5 and not conflict:
            if err <= span and b["identity"] > .5 and (primary or quality > 0):
                reason = "backbone_projection"
            elif mode != "backbone" and min(u,l) >= .5 and primary and moderate:
                reason = "two_uncovered_axes"
            elif mode != "backbone" and max(u,l) == 1 and moderate:
                if uk not in occupied or lk not in occupied:
                    reason = "unrepresented_partner"
                elif min(u,l) < .5 and pair in context:
                    donor = "upper" if u < l else "lower"
                    source = supported.get(pair + (donor,), ())
                    if 2 * _uncovered(source, b[donor+"Start"], b[donor+"End"]) <= _length(b,donor):
                        reason = "independent_copy_projection"
        if not reason:
            rejected["insufficient_support"] += 1
            continue
        rank = (not primary, reason == "independent_copy_projection", err/span, -min(u,l), -max(u,l), -b["identity"], -quality,
                block_tiebreak(b))
        proposals.append((rank, b, reason, u, l, err))

    # Only index the directed offsets present in proposals. A long retained
    # alignment may have many other offsets that cannot affect the decision.
    paths = defaultdict(dict)
    for _, b, *_ in proposals:
        offsets = paths[pair_key(b)]
        for strand, offset, _, _ in cigar_segments(b):
            offsets.setdefault((strand, offset), [])
    for b in kept:
        offsets = paths.get(pair_key(b))
        if offsets:
            for strand, offset, lo, hi in cigar_segments(b) or ():
                if (strand, offset) in offsets:
                    offsets[strand, offset].append((lo, hi))
    for offsets in paths.values():
        for key, spans in offsets.items():
            offsets[key] = _merge(spans)
    additions, details = [], []
    extended = defaultdict(list)
    for _, b, reason, u, l, err in sorted(proposals, key=lambda item:item[0]):
        pair = pair_key(b)
        axes = [_axis(b, name) for name in ("upper","lower")]
        edges = [(axes[0][0],b["lower"]), (axes[1][0],b["upper"])]
        if cap and any(other not in partners[key] and len(partners[key]) >= cap
                       for key,other in edges if cap_mode in ("both",key[1])):
            rejected["partner_cap"] += 1
            continue
        if reason != "independent_exact_path" and not any(
                _uncovered(occupied.get(k,()), a,z) for k,a,z in axes):
            rejected["covered_by_better_proposal"] += 1
            continue
        if reason == "independent_copy_projection":
            donor = "upper" if u < l else "lower"
            ext = extended[pair+(donor,)]
            if 2 * _uncovered(ext, b[donor+"Start"], b[donor+"End"]) < _length(b,donor):
                rejected["stronger_copy_projection"] += 1
                continue
        runs = cigar_segments(b)
        marginal = sum(_uncovered(paths[pair][s,o],a,z) for s,o,a,z in runs)
        if not marginal:
            rejected["no_new_directed_pair"] += 1
            continue
        if reason == "independent_copy_projection":
            _merge_add(ext, b[donor+"Start"], b[donor+"End"])
        for key,other in edges:
            partners[key].add(other)
        for key,a,z in axes:
            _merge_add(occupied.setdefault(key,[]),a,z)
        for s,o,a,z in runs:
            _merge_add(paths[pair][s,o],a,z)
        additions.append(b)
        details.append(dict(alignment_id=b["alignmentId"],paf_line=b.get("pafLine"),reason=reason,
                            novel_paired_bp=marginal,upper_new_fraction=u,lower_new_fraction=l,
                            midpoint_error_bp=err if err != inf else None))
    return additions, dict(mode=mode, considered=len(canonical)-len(kept), added=len(additions),
                           added_alignment_ids=[b["alignmentId"] for b in additions],
                           rejected=dict(rejected), records=details)
