"""Flag multi-location alignment geometry in the displayed window, not SVs."""
from collections import defaultdict, namedtuple
from math import isfinite


_Box = namedtuple("_Box", "a b c d origin index")
_LEAF = 12


class _Index:
    """Shared-axis sorted tree with bounds for both axes and segment lengths."""
    __slots__ = ("min_a", "max_b", "min_d", "max_c", "min_len", "max_len",
                 "origin", "items", "children")

    def __init__(self, boxes, lo, hi):
        if hi - lo <= _LEAF:
            self.items = boxes[lo:hi]
            self.children = ()
            self.min_a = self.items[0].a
            self.max_b = max(p.b for p in self.items)
            self.min_d = min(p.d for p in self.items)
            self.max_c = max(p.c for p in self.items)
            lengths = [p.b - p.a for p in self.items]
            self.min_len, self.max_len = min(lengths), max(lengths)
            first = self.items[0].origin
            self.origin = first if all(p.origin == first for p in self.items) else None
        else:
            mid = (lo + hi) // 2
            l, r = _Index(boxes, lo, mid), _Index(boxes, mid, hi)
            self.children, self.items = (l, r), ()
            self.min_a, self.max_b = l.min_a, max(l.max_b, r.max_b)
            self.min_d, self.max_c = min(l.min_d, r.min_d), max(l.max_c, r.max_c)
            self.min_len, self.max_len = min(l.min_len, r.min_len), max(l.max_len, r.max_len)
            self.origin = l.origin if l.origin == r.origin else None

    def witness(self, q, bp, fraction):
        length = q.b - q.a
        possible = min(q.b, self.max_b) - max(q.a, self.min_a)
        # Even the most favorable bounds in this subtree must pass both tests.
        possible = min(possible, self.max_len)
        if (self.origin == q.origin or (self.min_d > q.c and self.max_c < q.d)
                or possible < bp or possible / max(length, self.min_len) < fraction):
            return None
        for p in self.items:
            if p.origin == q.origin or (p.d > q.c and p.c < q.d):
                continue
            overlap = min(p.b, q.b) - max(p.a, q.a)
            if overlap >= bp and overlap / max(length, p.b - p.a) >= fraction:
                return p
        for child in self.children:
            p = child.witness(q, bp, fraction)
            if p is not None:
                return p
        return None


def _interval(row, start, end):
    return {"row": row, "start": start, "end": end}


def _mark_side(links, boxes, side, other, bp, fraction):
    boxes.sort(key=lambda p: (p.a, p.b, p.c, p.d, p.origin, p.index))
    tree = _Index(boxes, 0, len(boxes))
    for q in boxes:
        p = tree.witness(q, bp, fraction)
        if p is None:
            continue
        link = links[q.index]
        start, end = max(q.a, p.a), min(q.b, p.b)
        n = end - start
        evidence = dict(shared_side=side, shared=_interval(link[side], start, end),
                        overlap_bp=n, fraction_self=n / (q.b-q.a), fraction_partner=n / (p.b-p.a),
                        opposite_self=_interval(link[other], q.c, q.d),
                        opposite_partner=_interval(link[other], p.c, p.d),
                        partner_link_index=p.index, self_source_id="%s:%s" % q.origin,
                        partner_source_id="%s:%s" % p.origin)
        link["ambiguity"] = True
        link.setdefault("ambiguity_evidence", []).append(evidence)


def mark_multimaps(data, min_overlap_bp=1000, min_fraction=0.5) -> dict:
    """Return a shallow copy with independently sourced, one-sided overlaps flagged.

    On the shared axis, the minimum fraction applies to *each* displayed span.
    Half-open intervals on the opposite axis must be disjoint (touching is OK).
    Missing PAF provenance is skipped, never inferred from a link's array index.
    Every qualifying link receives at most one witness per axis. No calls are made.
    """
    if type(min_overlap_bp) is not int or min_overlap_bp < 1:
        raise ValueError("min_overlap_bp must be a positive integer")
    if (type(min_fraction) not in (float, int) or not 0 <= min_fraction <= 1
            or not isfinite(min_fraction)):
        raise ValueError("min_fraction must be finite and between 0 and 1")
    links = [dict(link) for link in data["links"]]
    pairs = defaultdict(list)
    skipped = 0
    for i, link in enumerate(links):
        if link.get("kind") != "alignment":
            continue
        # Re-annotation with a stricter threshold must not retain stale flags.
        link.pop("ambiguity", None)
        link.pop("ambiguity_evidence", None)
        coords = tuple(link[k] for k in ("us", "ue", "ls", "le"))
        us, ue, ls, le = coords
        if (not all(type(v) is int for v in coords)
                or not (0 <= us < ue and 0 <= ls < le)):
            raise ValueError("invalid half-open coordinates at links[%d]" % i)
        source, line = link.get("source"), link.get("source_line")
        if not isinstance(source, str) or not source.strip() or type(line) is not int or line < 1:
            skipped += 1
            continue
        pairs[link["upper"], link["lower"], link.get("pair")].append(
            _Box(us, ue, ls, le, (source, line), i))
    for boxes in pairs.values():
        if len(boxes) < 2:
            continue
        for side, other in (("upper", "lower"), ("lower", "upper")):
            items = boxes if side == "upper" else [
                _Box(p.c, p.d, p.a, p.b, p.origin, p.index) for p in boxes]
            eligible = [p for p in items if p.b - p.a >= min_overlap_bp]
            if len(eligible) >= 2:
                _mark_side(links, eligible, side, other, min_overlap_bp, min_fraction)
    stats = dict(data.get("stats", {}))
    stats["multimaps"] = dict(min_overlap_bp=min_overlap_bp, min_fraction=min_fraction,
                             flagged_links=sum(link.get("kind") == "alignment" and
                                               link.get("ambiguity") is True for link in links),
                             skipped_missing_source_line=skipped)
    return dict(data, links=links, stats=stats)
