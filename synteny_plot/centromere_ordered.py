"""Order existing centromere-window endpoint envelopes without realignment."""

from bisect import bisect_right
from typing import NamedTuple


class _Block(NamedTuple):
    index: int
    us: int
    ue: int
    ls: int
    le: int


class _Best(NamedTuple):
    score: int
    last: int
    multiple: bool


_EMPTY = _Best(0, -1, False)
_METHOD = (
    "Union coverage and maximum-weight nonoverlapping monotone paths on "
    "supplied estimated endpoint envelopes. Block weight is the smaller "
    "endpoint span. Spans are not base-resolved alignment, repeat-copy "
    "orthology, or structural-variant evidence."
)


def _merge(a, b):
    if a.score != b.score:
        return a if a.score > b.score else b
    if a.last == b.last:
        return a if a.multiple else b
    return _Best(a.score, min(a.last, b.last), True)


def _best_chain(blocks, strand):
    if not blocks:
        return _EMPTY, []
    if strand == "-":
        blocks = [_Block(i, us, ue, -le, -ls) for i, us, ue, ls, le in blocks]

    starts = sorted(blocks, key=lambda b: b.us)
    ends = sorted(blocks, key=lambda b: b.ue)
    lower_ends = sorted({block.le for block in blocks})
    rank = {end: i for i, end in enumerate(lower_ends, 1)}
    tree = [_EMPTY] * (len(rank) + 1)
    states = {}
    previous = {}
    best = _EMPTY
    ready = 0
    for block in starts:
        # Activate only upper-disjoint predecessors. The Fenwick prefix query
        # then selects those also disjoint and ordered on the lower axis.
        while ready < len(ends) and ends[ready].ue <= block.us:
            other = ends[ready]
            i = rank[other.le]
            while i < len(tree):
                tree[i] = _merge(tree[i], states[other.index])
                i += i & -i
            ready += 1

        predecessor = _EMPTY
        i = bisect_right(lower_ends, block.ls)
        while i:
            predecessor = _merge(predecessor, tree[i])
            i -= i & -i
        weight = min(block.ue - block.us, block.le - block.ls)
        current = _Best(predecessor.score + weight, block.index, predecessor.multiple)
        previous[block.index] = predecessor.last
        states[block.index] = current
        best = _merge(best, current)

    path = []
    i = best.last
    while i != -1:
        path.append(i)
        i = previous[i]
    path.reverse()
    return best, path


def _union_span(intervals):
    total = end = 0
    for start, stop in sorted(intervals):
        if stop > end:
            total += stop - max(start, end)
            end = stop
    return total


def _valid_interval(start, end):
    return type(start) is int and type(end) is int and 0 <= start < end


def summarize_comparison(comparison: dict) -> dict:
    """Summarize preprojected, in-window, 0-based half-open integer intervals.

    Coverage arrays are [upper, lower] and include envelope gaps; they are
    not aligned base counts. Same-strand coordinate duplicates use the first
    original link index. Touching intervals can chain, and reverse links go
    in decreasing native lower order. Chains use a single strand.

    A path is a deterministic representative, preferring the earliest
    original terminal index at each score tie. A positive tie between
    strands has no top-level representative. With no links, all-hit coverage
    is zero and path metrics are absent (null coverage and empty indexes).
    Neither case implies biological absence or a rearrangement. Runtime is
    O(n log n), with O(n) additional space.
    """
    windows = {}
    for side in ("upper", "lower"):
        start, end = comparison[side]["start"], comparison[side]["end"]
        if not _valid_interval(start, end):
            raise ValueError(f"{side} window must be a positive half-open integer interval")
        windows[side] = start, end
    window_bp = [end - start for start, end in windows.values()]

    links = comparison.get("links", [])
    by_strand = {"+": [], "-": []}
    unique = {}
    seen = set()
    for index, link in enumerate(links):
        strand = link["strand"]
        if strand not in by_strand:
            raise ValueError(f"link {index} strand must be '+' or '-'")
        us, ue, ls, le = (link[k] for k in ("us", "ue", "ls", "le"))
        for side, start, end in (("upper", us, ue), ("lower", ls, le)):
            lo, hi = windows[side]
            if not _valid_interval(start, end) or not lo <= start < end <= hi:
                raise ValueError(f"link {index} {side} interval must be positive and within its window")
        key = (strand, us, ue, ls, le)
        if key not in seen:
            seen.add(key)
            block = _Block(index, us, ue, ls, le)
            unique[index] = block
            by_strand[strand].append(block)

    all_coverage = [
        _union_span((b.us, b.ue) for b in unique.values()),
        _union_span((b.ls, b.le) for b in unique.values()),
    ]
    orientation_results = {}
    scores = {}
    for strand, blocks in by_strand.items():
        best, path = _best_chain(blocks, strand)
        chosen = [unique[i] for i in path]
        # Nonoverlap on both axes makes sums equal to the respective unions.
        path_coverage = [
            sum(b.ue - b.us for b in chosen),
            sum(b.le - b.ls for b in chosen),
        ] if chosen else None
        scores[strand] = best.score
        orientation_results[strand] = {
            "score": best.score,
            "pathIndices": path,
            "pathCoverageBp": path_coverage,
            "hasAlternateOptimalPaths": best.multiple,
        }

    score = max(scores.values())
    orientation = None
    path = []
    path_coverage = None
    reasons = []
    if score:
        winners = [strand for strand, value in scores.items() if value == score]
        if len(winners) == 1:
            orientation = winners[0]
            path = orientation_results[orientation]["pathIndices"]
            path_coverage = orientation_results[orientation]["pathCoverageBp"]
        else:
            reasons.append("orientation_score_tie")
        if any(orientation_results[strand]["hasAlternateOptimalPaths"] for strand in winners):
            reasons.append("alternate_optimal_paths")

    return {
        "status": ("ambiguous" if reasons else "unique") if score else "no_data",
        "coordinateBasis": "estimated_endpoints",
        "method": _METHOD,
        "linkCounts": {"input": len(links), "unique": len(unique), "duplicates": len(links) - len(unique)},
        "windowBp": window_bp,
        "allCoverageBp": all_coverage,
        "allCoverageFraction": [n / d for n, d in zip(all_coverage, window_bp)],
        "orientation": orientation,
        "score": score,
        "competingOrientationScore": min(scores.values()) if score else None,
        "pathIndices": path,
        "pathCoverageBp": path_coverage,
        "pathCoverageFraction": [n / d for n, d in zip(path_coverage, window_bp)] if path_coverage else None,
        "orientationScores": scores,
        "orientationResults": orientation_results,
        "ambiguityReasons": reasons,
    }
