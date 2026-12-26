"""Display-only selection. Never modifies ASA state or reads benchmark labels."""
from collections import defaultdict
import heapq

from .filters import drawing_rank, mapq_rank


def _runs(block):
    from .asa import cigar_segments
    try:
        return cigar_segments(block)
    except ValueError:
        # Direct library inputs may lack validated geometry. Do not invent it.
        return None


def _events(runs, rank):
    # Reversed PAF roles on the minus strand give decreasing upper coordinates.
    if runs[0][2] > runs[-1][2]:
        runs = reversed(runs)
    for _, offset, start, end in runs:
        yield start, 1, rank, offset
        yield end, 0, rank, offset


def _credit_overlap(component, paths, gains):
    """Credit each aligned coordinate pair to its best-ranked covering row once."""
    if len(component) == 1:
        return
    for i in component:
        gains[i] = 0
    tracks = {}
    # Sweep upper positions with one sorted event stream per overlapping row.
    # Pair, strand and both sequence names are already fixed. The intercept
    # therefore identifies exactly one lower coordinate for each upper base.
    for x, entering, i, offset in heapq.merge(*(_events(paths[j], j) for j in component)):
        if offset not in tracks:
            tracks[offset] = x, [], set()
        prev, heap, active = tracks[offset]
        if heap:
            gains[heap[0]] += x - prev
        if entering:
            if i not in active:
                active.add(i)
                heapq.heappush(heap, i)
        else:
            active.remove(i)
            while heap and heap[0] not in active:
                heapq.heappop(heap)
            if len(heap) > 2 * len(active):
                heap = list(active)
                heapq.heapify(heap)
        if active:
            tracks[offset] = x, heap, active
        else:
            del tracks[offset]


def _credits(rows, paths, spans):
    gains = spans.copy()
    groups = defaultdict(list)
    proxies = set()
    for i, b in enumerate(rows):
        key = (b['pair'], b['upper'], b['lower'], b['strand'])
        if paths[i]:
            groups[key].append(i)
        else:
            # Only identical proxy placements collapse. Do not compare these
            # endpoint estimates with exact runs as if they shared a path.
            placement = key + (b['upperStart'], b['upperEnd'], b['lowerStart'], b['lowerEnd'])
            if placement in proxies:
                gains[i] = 0
            proxies.add(placement)
    for group in groups.values():
        part = []
        right = -1
        for i in sorted(group, key=lambda j: rows[j]['upperStart']):
            if part and rows[i]['upperStart'] >= right:
                _credit_overlap(part, paths, gains)
                part = []
            right = max(right, rows[i]['upperEnd'])
            part.append(i)
        _credit_overlap(part, paths, gains)
    return gains


def select_blocks(blocks, limit, *, protected_ids=(), ensure_pairs=False):
    """Select up to limit records. Zero means no limit. Return original objects.

    Rank by a static, non-overlapping allocation of paired bases. This is not
    an exact maximum-coverage solver. Each occupied sequence side gets a turn
    before secondary strand representatives, subject to the available budget.
    """
    if limit < 0:
        raise ValueError("Display limit must be nonnegative.")
    if not limit or len(blocks) <= limit:
        return blocks
    protected = set(protected_ids)
    paths = [_runs(b) for b in blocks]
    spans = [sum(e-s for _, _, s, e in runs) if runs else
             min(b['upperEnd'] - b['upperStart'], b['lowerEnd'] - b['lowerStart'])
             for b, runs in zip(blocks, paths)]
    strong = [bool(runs and b.get('identity', 0) >= .95 and mapq_rank(b.get('mapq')) >= 20
                   and b.get('pafType') not in ('S', 'i')) for b, runs in zip(blocks, paths)]
    # Stable content order precedes every sweep. Never let source line number
    # or an opaque alignment ID decide between different placements.
    def rank(i):
        b = blocks[i]
        return (-spans[i], not bool(paths[i]), b.get('alignmentId') not in protected,
                not strong[i], drawing_rank(b), b.get('invalidCigarDigest', ''))
    order = sorted(range(len(blocks)), key=rank)
    rows = [blocks[i] for i in order]
    gains = _credits(rows, [paths[i] for i in order], [spans[i] for i in order])
    priority = sorted(range(len(order)), key=lambda i: (-gains[i], *rank(order[i])[1:]))
    picked = []
    used = set()
    axes = set()
    directions = set()
    pairs = set()

    def ends(b):
        return (b['pair'], 0, b['upper']), (b['pair'], 1, b['lower'])

    def direction(b):
        return (b['pair'], b['upper'], b['lower'], b['strand'])

    def take(i):
        if i in used or len(picked) >= limit:
            return False
        b = rows[i]
        picked.append(b)
        used.add(i)
        axes.update(ends(b))
        directions.add(direction(b))
        pairs.add(b['pair'])
        return True

    take(priority[0])
    if ensure_pairs:
        for i in priority:
            if rows[i]['pair'] not in pairs:
                take(i)
    for confident in (True, False):
        for required in (2, 1):
            for i in priority:
                if len(picked) == limit:
                    return picked
                if i in used or strong[order[i]] != confident:
                    continue
                a, b = ends(rows[i])
                if (a not in axes) + (b not in axes) >= required:
                    take(i)
    # An engineering ceiling for *additional* strand representatives.
    slots = limit // 16
    for i in priority:
        if not slots or len(picked) == limit:
            break
        if gains[i] and strong[order[i]] and direction(rows[i]) not in directions:
            if take(i):
                slots -= 1
    for i in priority:
        if len(picked) == limit:
            break
        take(i)
    return picked
