"""Associate reported SVs with existing plot links using their source PAF."""

from collections import defaultdict
import gzip
import re

CIGAR_OP = re.compile(r"([0-9]+)([=XMIDN])")


def _span(block, axis):
    return block[axis + "Start"], block[axis + "End"]


def _matches(loc, span, block_coverage=False):
    if loc is None:
        return True
    a, b = loc["start"], loc["end"]
    if a == b:
        return span[0] == span[1] and abs(a - span[0]) <= 100
    overlap = max(0, min(b, span[1]) - max(a, span[0]))
    extent = span[1] - span[0]
    if not block_coverage:
        extent = max(b - a, extent)
    # Require reciprocal half-coverage.  The old one-sided test accepted a
    # short event anywhere inside a long ribbon (or a long event touching one
    # small block), which made caller colours look like broad native calls.
    event_extent = b - a
    return (extent > 0 and event_extent > 0 and
            2 * overlap >= event_extent and 2 * overlap >= extent)


def _cigar_indels(block, row, minimum):
    direction = 1 if block["strand"] == "+" else -1
    ref = block["upperStart"]
    qry = block["lowerStart"] if direction == 1 else block["lowerEnd"]
    cigar = next((tag[5:] for tag in row[12:] if tag.startswith("cg:Z:")), "")
    for m in CIGAR_OP.finditer(cigar):
        n, op = int(m[1]), m[2]
        end_ref = ref + (n if op in "=XMDN" else 0)
        end_qry = qry + (n * direction if op in "=XMI" else 0)
        if op in "ID" and n >= minimum:
            yield ("INS" if op == "I" else "DEL", (ref, end_ref),
                   tuple(sorted((qry, end_qry))), [block["alignmentId"]])
        ref, qry = end_ref, end_qry


def _gap_indels(blocks, minimum):
    # One-sided gaps color their two flanks, as in the initial plotter.
    ordered = sorted(blocks, key=lambda b: _span(b, "upper"))
    for left, right in zip(ordered, ordered[1:]):
        if left["strand"] != right["strand"]:
            continue
        ref = left["upperEnd"], right["upperStart"]
        qry = ((left["lowerEnd"], right["lowerStart"]) if left["strand"] == "+" else
               (right["lowerEnd"], left["lowerStart"]))
        for kind, major, minor in (("DEL", ref, qry), ("INS", qry, ref)):
            if major[1] - major[0] >= minimum and abs(minor[1] - minor[0]) <= 100:
                point = round(sum(minor) / 2)
                refspan, qryspan = (major, (point, point)) if kind == "DEL" else ((point, point), major)
                yield kind, refspan, qryspan, [left["alignmentId"], right["alignmentId"]]


def _dominant_strand(blocks, axis, start, end):
    from .filters import interval_union_length
    intervals = {"+": [], "-": []}
    for block in blocks:
        lo, hi = _span(block, axis)
        lo, hi = max(start, lo), min(end, hi)
        if lo < hi:
            intervals[block["strand"]].append((lo, hi))
    plus, minus = (interval_union_length(spans) for spans in intervals.values())
    return None if plus == minus else "+" if plus > minus else "-"


def _runs_from_paf(block, row):
    """Recover exact runs for API callers that did not retain geometry."""
    from .asa import cigar_segments
    target = (row[5], int(row[6]), int(row[7]), int(row[8]))
    query = (row[0], int(row[1]), int(row[2]), int(row[3]))
    upper, lower = [(block[a], block.get(a + "Len"), *_span(block, a))
                    for a in ("upper", "lower")]

    def same(axis, placed):
        return (axis[0] == placed[0] and axis[2:] == placed[2:]
                and axis[1] in (None, placed[1]))

    normal = same(upper, target) and same(lower, query)
    if row[4] != block["strand"] or not (normal or (same(upper, query) and same(lower, target))):
        raise ValueError("PAF evidence no longer matches the selected alignment")
    cg = [tag[5:] for tag in row[12:] if tag.startswith("cg:Z:")]
    if len(cg) != 1 or not cg[0] or cg[0].startswith("cg:Z:"):
        return ()
    try:
        return cigar_segments(block, cigar=cg[0], reversed_roles=not normal,
                              paf_tags=row[12:], paf_nmatch=int(row[9]))
    except ValueError:
        return ()


def _paired_projection_matches(event, block):
    """Count only aligned base pairs inside both native half-open intervals.

    A run maps the upper base x to x + offset or offset - x. Map the
    query interval back into upper coordinates before clipping to this
    run and the reference interval. M, = and X pair bases, I/D/N do not.
    """
    from .asa import cigar_segments
    r, q = event["ref"], event["qry"]
    r0, r1 = r["start"], r["end"]
    q0, q1 = q["start"], q["end"]
    if r0 >= r1 or q0 >= q1:
        return False
    try:
        runs = cigar_segments(block)
    except ValueError:
        return False
    paired = 0
    for sign, offset, start, end in runs or ():
        lo, hi = ((q0 - offset, q1 - offset) if sign == "+" else
                  (offset - q1 + 1, offset - q0 + 1))
        paired += max(0, min(end, r1, hi) - max(start, r0, lo))
    return paired > 0 and 2 * paired >= max(r1 - r0, q1 - q0)


def _interval_links(event, blocks):
    # A native-coordinate interval without both paired ends is not enough to
    # identify an existing synteny ribbon.  In particular, do not infer a
    # caller event from a single VCF side or a breakpoint-only record.
    if not event.get("ref") or not event.get("qry"):
        return []
    matching = [b for b in blocks if
                _matches(event["ref"], _span(b, "upper"), block_coverage=True) and
                _matches(event["qry"], _span(b, "lower"), block_coverage=True) and
                _paired_projection_matches(event, b)]
    if event["type"] in {"INV", "FRAG_INV", "INV_LIKE"} and matching:
        coverage = {sign: sum(b["upperEnd"] - b["upperStart"] for b in matching
                              if b["strand"] == sign) for sign in ("+", "-")}
        # PAF '-' is relative to the pair's native orientation, not an
        # absolute biological direction.  Require the caller interval to be
        # supported by the minority strand relative to the pair-wide dominant
        # direction; this also handles pairs whose normal synteny is reversed.
        starts = [b["upperStart"] for b in blocks]
        ends = [b["upperEnd"] for b in blocks]
        dominant = _dominant_strand(blocks, "upper", min(starts), max(ends)) if starts else None
        if dominant is None:
            return []
        expected = "-" if dominant == "+" else "+"
        if coverage[expected] == 0 or coverage[expected] <= coverage[dominant]:
            return []
        matching = [b for b in matching if b["strand"] == expected]
    return [b["alignmentId"] for b in matching]


def associate_ribbons(bundle, blocks, alignment_dir):
    """Resolve native support or compatible PAF spans within each chromosome pair."""
    by_pair = defaultdict(dict)
    for b in blocks:
        if b.get("alignmentId") and b.get("pafLine"):
            by_pair[b["pair"]][b["pafLine"]] = b

    case_data = {}
    offsets = defaultdict(int)
    minimum = max(1, bundle.get("minimumStoredSizeBp", 1) // 2)
    for case in sorted(bundle["cases"], key=lambda c: (c["pair"], c.get("pafOrder", c.get("hsa", 0)))):
        pair = case["pair"]
        per_line, relevant = {}, []
        indels = defaultdict(list)
        with gzip.open(alignment_dir / (case["case"] + ".paf.gz"), "rt") as stream:
            count = 0
            for count, raw in enumerate(stream, 1):
                b = by_pair[pair].get(offsets[pair] + count)
                if not b:
                    continue
                row = raw.rstrip("\n").split("\t")
                if (b["upper"], b["lower"], *_span(b, "upper"), *_span(b, "lower"), b["strand"]) != (
                    row[5], row[0], int(row[7]), int(row[8]), int(row[2]), int(row[3]), row[4]):
                    raise ValueError(f"Plotted block disagrees with source PAF at {case['case']}:{count}")
                if (b["upper"], b["lower"]) != (case["upper_chr"], case["lower_chr"]):
                    raise ValueError(f"Plotted chromosome pair disagrees with {case['case']}")
                per_line[count] = b
                if b.get("pafType") in {"S", "i"} or not 20 <= int(b.get("mapq", 0)) < 255:
                    continue
                relevant.append(dict(b, _asa_segments=_runs_from_paf(b, row)))
                for kind, ref, qry, ids in _cigar_indels(b, row, minimum):
                    indels[kind].append((ref, qry, ids))
        for kind, ref, qry, ids in _gap_indels(relevant, minimum):
            indels[kind].append((ref, qry, ids))
        offsets[pair] += count
        case_data[case["case"]] = case, per_line, relevant, indels

    colors = {}
    for event in bundle["events"]:
        case, per_line, relevant, indels = case_data[event["case"]]
        for side, chrom in (("ref", "upper_chr"), ("qry", "lower_chr")):
            if event[side] and event[side]["chr"] != case[chrom]:
                raise ValueError(f"SV record chromosome disagrees with its comparison: {event['id']}")
        kind = event["type"]
        if kind in {"DEL", "INS"}:
            ids = [i for ref, qry, linked in indels[kind]
                   if _matches(event["ref"], ref) and _matches(event["qry"], qry) for i in linked]
        elif kind == "BND":
            ids = []  # A bare VCF breakend does not identify a paired PAF link.
        else:
            ids = _interval_links(event, relevant)
        if ids:
            colors[event["id"]] = list(dict.fromkeys(ids))
    return colors
