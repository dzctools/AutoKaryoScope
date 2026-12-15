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
    from .sv import _union_bp
    intervals = {"+": [], "-": []}
    for block in blocks:
        lo, hi = _span(block, axis)
        lo, hi = max(start, lo), min(end, hi)
        if lo < hi:
            intervals[block["strand"]].append((lo, hi))
    plus, minus = (_union_bp(spans) for spans in intervals.values())
    return None if plus == minus else "+" if plus > minus else "-"


def _paired_projection_matches(event, block):
    """Require the two event sides to map to one another on this PAF block.

    This is a conservative linear-geometry check.  CIGAR-derived indels are
    resolved separately and explicit native alignment IDs bypass this fallback;
    for interval-only records we must not accept independent half-overlaps on
    opposite sides of a block.
    """
    ref, qry = event["ref"], event["qry"]
    if ref["start"] == ref["end"] or qry["start"] == qry["end"]:
        return False
    r0 = max(ref["start"], block["upperStart"])
    r1 = min(ref["end"], block["upperEnd"])
    q0 = max(qry["start"], block["lowerStart"])
    q1 = min(qry["end"], block["lowerEnd"])
    if r0 >= r1 or q0 >= q1:
        return False
    if block["strand"] == "+":
        p0 = block["lowerStart"] + (r0 - block["upperStart"])
        p1 = block["lowerStart"] + (r1 - block["upperStart"])
    else:
        p0 = block["lowerEnd"] - (r1 - block["upperStart"])
        p1 = block["lowerEnd"] - (r0 - block["upperStart"])
    overlap = max(0, min(q1, p1) - max(q0, p0))
    return overlap > 0 and 2 * overlap >= (q1 - q0) and 2 * overlap >= (p1 - p0)


def _one_sided_inv_links(event, blocks, matching):
    # A single reported interval has no query placement. Only color an interior
    # reversal if both surrounding windows independently agree on the background.
    loc, axis = (event["ref"], "upper") if event["ref"] else (event["qry"], "lower")
    start, end = loc["start"], loc["end"]
    width = end - start
    inside = _dominant_strand(matching, axis, start, end)
    left = _dominant_strand(blocks, axis, max(0, start-width), start)
    right = _dominant_strand(blocks, axis, end, end+width)
    if not inside or not left or left != right or inside == left:
        return []
    return [b["alignmentId"] for b in matching if b["strand"] == inside]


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
                relevant.append(b)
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
        if event["caller"] == "autokys-typed":
            ids = [per_line[n]["alignmentId"] for n in event["evidence"].get("core_paf_lines") or [] if n in per_line]
        elif event["caller"] == "autokys" and kind == "INV_LIKE":
            support = {(tuple(a["upper"]), tuple(a["lower"]), a["strand"], a["mapq"], a["pafType"])
                       for a in event["evidence"].get("core_anchors", [])}
            ids = [b["alignmentId"] for b in per_line.values()
                   if ((b["upper"], *_span(b, "upper")), (b["lower"], *_span(b, "lower")),
                       b["strand"], b.get("mapq"), b.get("pafType")) in support]
        elif kind in {"DEL", "INS"}:
            ids = [i for ref, qry, linked in indels[kind]
                   if _matches(event["ref"], ref) and _matches(event["qry"], qry) for i in linked]
        elif kind == "BND":
            ids = []  # A bare VCF breakend does not identify a paired PAF link.
        else:
            ids = _interval_links(event, relevant)
        if ids:
            colors[event["id"]] = list(dict.fromkeys(ids))
    return colors
