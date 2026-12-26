"""ASA admission, guided annealing and information-constrained filtering.

Coordinate runs store direction, intercept and half-open upper intervals, never
individual bases. Exact direction-labelled information and endpoint proxies are
kept in separate strata. No truth labels are accepted by the runtime API.
"""
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from itertools import product
from types import SimpleNamespace
import hashlib
import json
import math
import re

from . import autotune
from .filters import (PARTNER_RANK_FIELDS, PARTNER_RANK_METHOD, _rank_chr_partner_pairs, collect_matched_chr_ids,
                      apply_filter_params, filter_blocks_basic, interval_union_length,
                      mapq_rank, placement_priority, prune_chr_partners)

DEFAULT_RETENTION = .95
DEFAULT_PAIR_SUPPORT = .10
SYNTENY_GUIDED = "synteny-guided"
INFORMATION_CONSTRAINED = "information-constrained"
SYNTENY_CONSTRAINED = "synteny-constrained"
RETENTION_METHODS = (INFORMATION_CONSTRAINED, SYNTENY_CONSTRAINED)
METHODS = (SYNTENY_GUIDED, *RETENTION_METHODS, "dedup", "score", "partner")
SEARCH_METHODS = (SYNTENY_GUIDED, "greedy", "coordinate", "random")
BUDGET_METHODS = ("ml", "coverage-greedy")
FILTER_METHODS = ("asa", *BUDGET_METHODS, *SEARCH_METHODS, *RETENTION_METHODS, "manual", "none")
_METHOD_ALIASES = {"original": SYNTENY_GUIDED, "full": INFORMATION_CONSTRAINED,
                   "redesigned": INFORMATION_CONSTRAINED}


def canonical_asa_method(value):
    name = _METHOD_ALIASES.get(value, value) if isinstance(value, str) else None
    if name not in METHODS:
        raise ValueError(f"Unknown ASA method {value!r}. Choose from {', '.join(METHODS)}.")
    return name


def pair_key(b):
    return int(b["pair"]), str(b["upper"]), str(b["lower"])


def _fingerprint(b, *, provenance=False):
    keys = ("pair", "upper", "lower", "upperStart", "upperEnd", "lowerStart", "lowerEnd",
            "strand", "alnLen", "identity", "mapq", "cigar", "cg", "_asa_segments", "pafType", "asaGeometry")
    fields = {k: b[k] for k in keys if k in b}
    if not provenance:
        # Preserve pair-zero tie breaks even when the comparison is moved.
        fields["pair"] = 0
        if b.get("invalidCigarDigest"):
            fields["invalidCigarDigest"] = b["invalidCigarDigest"]
    return hashlib.sha256(json.dumps(fields, sort_keys=True,
                                    separators=(",", ":")).encode()).hexdigest()[:24]


def ensure_alignment_ids(blocks):
    """Return copies with content IDs and deterministic duplicate occurrence IDs."""
    counts = Counter()
    output = []
    used = set()
    # Mixed explicit/generated IDs retain the original occurrence numbering.
    named = isinstance(blocks, (list, tuple)) and all(b.get("alignmentId") for b in blocks)
    for original in blocks:
        b = dict(original)
        if named:
            identity = str(b["alignmentId"])
        else:
            digest = _fingerprint(b, provenance=True)
            counts[digest] += 1
            identity = str(b.get("alignmentId") or f"a{digest}.{counts[digest]}")
        if identity in used:
            raise ValueError(f"Duplicate explicit alignmentId: {identity}")
        b["alignmentId"] = identity
        used.add(identity)
        output.append(b)
    return output


def cigar_segments(block, *, cigar=None, reversed_roles=False, paf_tags=(), paf_nmatch=None):
    """Return (strand, intercept, upper start, upper end) exact paired runs.

    CIGAR is in PAF target/query order. For direct synthetic blocks it is in
    upper/lower order. M, = and X contain coordinate pairs; I/D/N do not.
    Malformed CIGAR and inconsistent consumption are rejected, never labelled exact.
    """
    if cigar is None and "_asa_segments" in block:
        runs = block["_asa_segments"]
        return runs if isinstance(runs, tuple) else tuple(tuple(x) for x in runs)
    cigar = cigar if cigar is not None else block.get("cigar", block.get("cg"))
    if not cigar:
        return None
    if cigar.startswith("cg:Z:"):
        cigar = cigar[5:]
    # M, = and X all move both coordinates by the same amount. Collapse
    # adjacent paired operations before projecting them onto either axis.
    # Any positive I/D/N breaks adjacency on at least one axis.
    ops = []
    paired = parsed = equal = unspecified = 0
    for value, op in re.findall(r"([0-9]+)([MIDN=X])", cigar):
        parsed += len(value) + 1
        n = int(value)
        if n <= 0:
            raise ValueError("Unsupported or malformed PAF CIGAR")
        if op in "M=X":
            paired += n
            if op == "=":
                equal += n
            elif op == "M":
                unspecified += n
        else:
            if paired:
                ops.append((paired, "M"))
                paired = 0
            ops.append((n, op))
    # Regex matches are non-overlapping. Equal lengths prove full coverage
    # without reconstructing a second copy of a long CIGAR.
    if not parsed or parsed != len(cigar):
        raise ValueError("Unsupported or malformed PAF CIGAR")
    if paired:
        ops.append((paired, "M"))
    target, query = ("lower", "upper") if reversed_roles else ("upper", "lower")
    t = int(block[target + "Start"])
    positive = block.get("strand", "+") == "+"
    q = int(block[query + ("Start" if positive else "End")]) - (0 if positive else 1)
    runs = []
    consumed_t = consumed_q = columns = 0
    for n, op in ops:
        if op != "N":
            columns += n
        if op == "M":
            if reversed_roles:
                start, end = (q, q + n) if positive else (q - n + 1, q + 1)
                offset = t - q if positive else t + q
            else:
                start, end = t, t + n
                offset = q - t if positive else q + t
            runs.append(("+" if positive else "-", offset, start, end))
        if op != "I":
            t += n
            consumed_t += n
        if op in "MI":
            q += n if positive else -n
            consumed_q += n
    if (consumed_t != int(block[target + "End"]) - int(block[target + "Start"])
            or consumed_q != int(block[query + "End"]) - int(block[query + "Start"])):
        raise ValueError("CIGAR consumption does not match PAF endpoints")
    if not runs:
        raise ValueError("CIGAR has no paired positions")
    # Minimap2 may omit ambiguous bases from PAF column 11 but keep
    # them in cg. A generic M can be a match or mismatch, X is never a
    # match, and nn can account for ambiguous positions within an = run.
    counts = [tag[5:] for tag in paf_tags if tag.startswith("nn:i:")]
    if len(counts) > 1 or (counts and not (counts[0].isascii() and counts[0].isdecimal())):
        raise ValueError("Invalid nn tag for CIGAR column count")
    ambiguous = int(counts[0]) if counts else 0
    reported = int(block.get("alnLen", columns))
    if ambiguous > columns or columns - reported not in (0, ambiguous):
        raise ValueError("CIGAR column count does not match PAF alignment length")
    if paf_nmatch is not None and not max(0, equal - ambiguous) <= paf_nmatch <= equal + unspecified:
        raise ValueError("PAF nmatch contradicts the CIGAR match and mismatch operations")
    return tuple(runs)


def _proxy_key(b):
    return pair_key(b) + (b.get("strand", "+"), int(b["upperStart"]), int(b["upperEnd"]),
                         int(b["lowerStart"]), int(b["lowerEnd"]))


def _proxy_weight(b):
    return min(max(0, int(b["upperEnd"]) - int(b["upperStart"])),
               max(0, int(b["lowerEnd"]) - int(b["lowerStart"])))


def _exclusive_span_owners(events):
    owners = set()
    for points in events.values():
        if len(points) == 2 and points[0][2] == points[1][2] and points[0][0] < points[1][0]:
            owners.add(points[0][2])
            continue
        active = Counter()
        previous = None
        for position, change, identity in sorted(points):
            if previous is not None and position > previous and len(active) == 1:
                owners.add(next(iter(active)))
            active[identity] += change
            if active[identity] == 0:
                del active[identity]
            previous = position
    return owners


def _exact_groups(blocks):
    groups = defaultdict(list)
    for b in blocks:
        runs = cigar_segments(b)
        if runs is not None:
            for strand, offset, start, end in runs:
                groups[pair_key(b) + (strand, int(offset))].append((int(start), int(end)))
    return groups



def cross_direction_intersections(groups):
    """Count distinct coordinate pairs shared by + and - runs in O(R log R).

    Same-direction runs are unioned first. In transformed (a=y-x,b=y+x)
    coordinates, a plus run is a vertical segment and a minus run a horizontal
    segment. Equal parity enforces integer base coordinates. A Fenwick sweep
    counts intersections without allocating base objects or testing run pairs.
    """
    strata = defaultdict(lambda: [[], []])
    for (pair, upper, lower, direction, offset), spans in groups.items():
        merged = []
        for start, end in sorted(spans):
            if merged and start <= merged[-1][1]:
                merged[-1] = merged[-1][0], max(end, merged[-1][1])
            elif end > start:
                merged.append((start, end))
        target = strata[(pair, upper, lower, offset % 2)]
        for start, end in merged:
            if direction == "+":
                target[0].append((offset, 2 * start + offset, 2 * (end - 1) + offset))
            else:
                target[1].append((offset, offset - 2 * (end - 1), offset - 2 * start))
    total = 0
    for plus, minus in strata.values():
        if not plus or not minus:
            continue
        # Restrict the sweep to the bounding box of the sparser direction.
        # These inequalities are necessary, not sufficient, for intersection.
        if len(minus) < len(plus):
            lo = min(x for _,x,_ in minus)
            hi = max(x for _,_,x in minus)
            bottom = min(b for b,_,_ in minus)
            top = max(b for b,_,_ in minus)
            plus = [s for s in plus if lo <= s[0] <= hi and s[2] >= bottom and s[1] <= top]
            if not plus:
                continue
        positions = sorted({a for a, _, _ in plus})
        tree = [0] * (len(positions) + 1)
        def update(index, delta):
            index += 1
            while index < len(tree):
                tree[index] += delta
                index += index & -index
        def prefix(count):
            value = 0
            while count:
                value += tree[count]
                count -= count & -count
            return value
        events = []
        for a, start, end in plus:
            events.append((start, 0, a, 0))
            events.append((end, 2, a, 0))
        for b, start, end in minus:
            events.append((b, 1, start, end))
        for _, kind, start, end in sorted(events):
            if kind == 1:
                total += prefix(bisect_right(positions, end)) - prefix(bisect_left(positions, start))
            else:
                update(bisect_left(positions, start), 1 if kind == 0 else -1)
    return total


def information_metrics(blocks):
    """Direction-labelled exact union, with conservative separate endpoint proxies.

    approximate_union_bp only collapses equal endpoint fingerprints: it does not
    infer overlapping correspondences from different endpoint boxes. In mixed
    input, overlap between exact and proxy strata remains unresolved.
    """
    groups = _exact_groups(blocks)
    exact_total = sum(end - start for spans in groups.values() for start, end in spans)
    exact_union = sum(interval_union_length(spans) for spans in groups.values())
    intersections = cross_direction_intersections(groups)
    proxies = {}
    approximate_total = 0
    exact_records = 0
    for b in blocks:
        if cigar_segments(b) is None:
            weight = _proxy_weight(b)
            approximate_total += weight
            proxies[_proxy_key(b)] = weight
        else:
            exact_records += 1
    approximate_union = sum(proxies.values())
    return dict(exact_union_bp=exact_union, exact_paired_bp=exact_total,
                exact_paired_to_union_ratio=exact_total / exact_union if exact_union else None,
                exact_unstranded_union_bp=exact_union - intersections,
                exact_unstranded_redundant_bp=exact_total - exact_union + intersections,
                cross_direction_intersections_bp=intersections,
                exact_redundant_bp=exact_total - exact_union,
                approximate_union_bp=approximate_union, approximate_total_bp=approximate_total,
                approximate_redundant_bp=approximate_total - approximate_union,
                exact_records=exact_records, approximate_records=len(blocks) - exact_records,
                coordinate_mode="mixed_exact_and_endpoint_proxy" if exact_records and proxies else
                                "exact_direction_labelled" if exact_records else "endpoint_proxy",
                exact_definition="strand_labelled_coordinate_pair_union",
                cross_stratum_overlap="unresolved" if exact_records and proxies else "not_applicable")


def _projections(blocks):
    result = defaultdict(list)
    for b in blocks:
        pair = int(b["pair"])
        for axis, row in (("upper", pair), ("lower", pair + 1)):
            result[(row, str(b[axis]))].append((int(b[axis + "Start"]), int(b[axis + "End"])))
    return {key: interval_union_length(spans) for key, spans in result.items()}


def _merge_add(spans, start, end):
    """Insert an interval into a sorted disjoint union; return newly covered bp."""
    if end <= start:
        return 0
    i = bisect_right(spans, (start, float("inf")))
    if i and spans[i - 1][1] >= start:
        i -= 1
    j = i
    left, right, overlap = start, end, 0
    while j < len(spans) and spans[j][0] <= right:
        a, z = spans[j]
        overlap += max(0, min(end, z) - max(start, a))
        left, right = min(left, a), max(right, z)
        j += 1
    spans[i:j] = [(left, right)]
    return end - start - overlap


def deduplicate(blocks):
    """Remove zero coordinate marginal records only if projections add nothing.

    Rank by paired support and quality, then primary, unlabelled, secondary.
    Only content breaks remaining ties. Input IDs are for provenance only.
    One-to-many loci and novel short intervals cannot be called duplicates here.
    """
    groups, projections, proxies = defaultdict(list), defaultdict(list), set()
    kept, removed = [], []
    order = sorted(blocks, key=lambda b: (
        -sum(z - a for _, _, a, z in (cigar_segments(b) or ())),
        -_proxy_weight(b), -float(b.get("identity", 0)), -mapq_rank(b.get("mapq")),
        placement_priority(b), _fingerprint(b)))
    for b in order:
        runs = cigar_segments(b)
        marginal = 0
        if runs is None:
            proxy = _proxy_key(b)
            marginal = 0 if proxy in proxies else _proxy_weight(b)
            proxies.add(proxy)
        else:
            for strand, offset, start, end in runs:
                marginal += _merge_add(groups[pair_key(b) + (strand, offset)], start, end)
        projection_gain = 0
        for axis, row in (("upper", int(b["pair"])), ("lower", int(b["pair"]) + 1)):
            projection_gain += _merge_add(projections[(row, b[axis])], int(b[axis + "Start"]), int(b[axis + "End"]))
        if marginal == 0 and projection_gain == 0:
            removed.append(dict(b, reason="zero_coordinate_and_projection_marginal"))
        else:
            kept.append(b)
    return kept, removed


def partner_selection(blocks, support=DEFAULT_PAIR_SUPPORT, *, measure=information_metrics):
    """Soft support selection: retain relative support OR exclusive projection.

    No partner-count cap. Ambiguous strong alternatives remain uncertain. Exact
    and proxy support are compared within their own strata, never summed.
    """
    by_pair = defaultdict(list)
    for b in blocks:
        by_pair[pair_key(b)].append(b)
    metrics = {key: measure(vals) for key, vals in by_pair.items()}
    maxima = defaultdict(lambda: [0, 0])
    names = ("exact_union_bp", "approximate_union_bp")
    for key, values in metrics.items():
        p, u, l = key
        for side in ((p, "u", u), (p, "l", l)):
            for i, name in enumerate(names):
                maxima[side][i] = max(maxima[side][i], values[name])
    # Sweep ownership per adjacent pair and endpoint: no cross-pair leakage.
    events = defaultdict(list)
    for key, values in by_pair.items():
        for b in values:
            for axis in ("upper", "lower"):
                group = (key[0], axis, b[axis])
                events[group].append((int(b[axis + "Start"]), 1, key))
                events[group].append((int(b[axis + "End"]), -1, key))
    exclusive_keys = set()
    for values in events.values():
        active = Counter()
        previous = None
        for position, change, key in sorted(values):
            if previous is not None and position > previous and len(active) == 1:
                exclusive_keys.add(next(iter(active)))
            active[key] += change
            if active[key] == 0:
                del active[key]
            previous = position
    keep, report = set(), []
    for key in sorted(by_pair):
        p, u, l = key
        relative = max((metrics[key][name] / max(1, maxima[side][i])
                        for side in ((p, "u", u), (p, "l", l))
                        for i, name in enumerate(names)), default=0)
        exclusive = key in exclusive_keys
        protected = relative >= support or exclusive
        if protected:
            keep.add(key)
        report.append(dict(pair=p, upper=u, lower=l, status="kept" if protected else "dropped",
                           reason="exclusive_projection" if exclusive else "relative_nonredundant_support" if protected
                                  else "weak_fully_projection_redundant_uncertain_link",
                           support_ratio=relative, exclusive_projection=int(exclusive),
                           **metrics[key]))
    return [b for b in blocks if pair_key(b) in keep], [dict(b, reason="unsupported_partner") for b in blocks
                                                      if pair_key(b) not in keep], report


def _annotate_partner_report(before, report, drops, support, *, fallback=False):
    """Soft selection does not use either descriptive rank as a cap."""
    stats = _rank_chr_partner_pairs(before)
    for row in report:
        row.update(stats[pair_key(row)], max_partners_per_chr=0, asa_pair_support=support,
                   partner_cap_mode="constraint_fallback" if fallback else "soft_support")
        if fallback:
            row.update(status="kept", reason="constraint_fallback")
    if drops:
        indices = {b["alignmentId"]: i for i, b in enumerate(before)}
        for b in drops:
            stat = stats[pair_key(b)]
            b.update({k: stat[k] for k in PARTNER_RANK_FIELDS})
            b.update(source_block_index_after_filters=indices[b["alignmentId"]],
                     upper_block_rank=stat["upper_block_rank"], lower_block_rank=stat["lower_block_rank"],
                     chr_pair_block_count=stat["block_count"], chr_pair_aln_sum=stat["aln_sum"])


def _retention(blocks, baseline, protected, *, measure=information_metrics):
    ratios = {}
    projections, reference = _projections(blocks), _projections(baseline)
    for key, total in reference.items():
        if total:
            ratios[f"chr:{key!r}"] = projections.get(key, 0) / total

    def by_pair(rows):
        groups = defaultdict(list)
        for b in rows:
            groups[pair_key(b)].append(b)
        return {key: measure(group) for key, group in groups.items()}

    # Pair and chromosome IDs are part of both union keys. Their disjoint
    # totals therefore also give the global denominators exactly.
    current, full = by_pair(blocks), by_pair(baseline)
    for name in ("exact_union_bp", "approximate_union_bp"):
        total = sum(m[name] for m in full.values())
        if total:
            ratios[name] = sum(m[name] for m in current.values()) / total
        for key in sorted(protected):
            denominator = full.get(key, {}).get(name, 0)
            if denominator:
                ratios[f"pair:{key!r}:{name}"] = current.get(key, {}).get(name, 0) / denominator
    return min(ratios.values(), default=1.0), ratios


def _threshold_grid(blocks):
    def choices(values, default=0):
        values = sorted(set(values))
        return sorted({default, values[(len(values) - 1) // 2], values[(3 * (len(values) - 1)) // 4]}) if values else [default]
    for length, identity, quality in product(choices([int(b["alnLen"]) for b in blocks]),
                                             choices([float(b["identity"]) for b in blocks]),
                                             choices([mapq_rank(b.get("mapq")) for b in blocks if mapq_rank(b.get("mapq")) >= 0])):
        yield dict(min_block=length, min_identity=identity, min_mapq=quality,
                   min_pair_aln=0, min_pair_blocks=0, max_bottom_per_top=0)


def _trusted_local_row(b):
    return (float(b.get("identity", 0) or 0) >= .95 and mapq_rank(b.get("mapq")) >= 20
            and b.get("pafType") not in {"S", "i"} and bool(cigar_segments(b)))


def _local_protection_ids(blocks):
    """Trusted exact rows with paired marginal and a noncompeting endpoint.

    Confidence cutoffs are conservative engineering heuristics, not calibrated
    probabilities. Competition is measured among trusted rows only, so a weak
    alternative cannot veto a stronger row. Runs retain direction and offset.
    """
    trusted = [(b, cigar_segments(b)) for b in blocks if _trusted_local_row(b)]

    # Exact paired marginal ownership. Each interval is visited only at its
    # endpoints; an ID owns a run slice when it is the only trusted owner.
    events = defaultdict(list)
    for b, runs in trusted:
        for strand, offset, start, end in runs:
            if end > start:
                key = pair_key(b) + (strand, int(offset))
                events[key].append((int(start), 1, b["alignmentId"]))
                events[key].append((int(end), -1, b["alignmentId"]))
    marginal_ids = _exclusive_span_owners(events)

    # Endpoint projection exclusivity is keyed by sequence and endpoint axis.
    # Alignment IDs distinguish overlapping competing hits within one
    # chromosome pair; a one-to-many row can still qualify via its unique side.
    projection_events = defaultdict(list)
    for b, _ in trusted:
        owner = b["alignmentId"]
        for axis in ("upper", "lower"):
            key = (int(b["pair"]), axis, str(b[axis]))
            projection_events[key].append((int(b[axis + "Start"]), 1, owner))
            projection_events[key].append((int(b[axis + "End"]), -1, owner))
    exclusive = _exclusive_span_owners(projection_events)
    return {b["alignmentId"] for b, _ in trusted
            if b["alignmentId"] in marginal_ids and b["alignmentId"] in exclusive}


def _stage(before, after, stage, *, score=None, score_before=None, reason="filtered", parameters=None, seed=0):
    kept = {b["alignmentId"] for b in after}
    removed = [b["alignmentId"] for b in before if b["alignmentId"] not in kept]
    return dict(stage=stage, score_before=score_before, score_after=score,
                score_change=score - score_before if score is not None and score_before is not None else None, kept_alignment_ids=sorted(kept), deleted_alignment_ids=removed,
                deletion_reasons={identity: reason for identity in removed}, score=score,
                parameters=parameters or {}, seed=seed, before=len(before), after=len(after))


def _guided_equivalents(blocks):
    """One vote per equivalent placement. Never subtract overlapping segments.

    With no exact geometry, collapse only equal endpoint/quality/length
    evidence. An invalid CIGAR is distinguished by its original digest.
    """
    winners = {}
    for b in blocks:
        runs = cigar_segments(b)
        geometry = (("exact", tuple(sorted(runs))) if runs else
                    ("proxy", b.get("asaGeometry"), b.get("invalidCigarDigest"),
                     b.get("alnLen"), b.get("identity"), b.get("mapq")))
        key = _proxy_key(b), geometry
        rank = (-float(b.get("identity", 0)), -mapq_rank(b.get("mapq")),
                placement_priority(b), _fingerprint(b))
        if key not in winners or rank < winners[key][0]:
            winners[key] = rank, b
    return [b for _, b in sorted(winners.values(), key=lambda item: item[0])]


def _resolve_local_evidence(admitted, canonical, trace, seed, *, restore_subsumed=False, preserve_directions=False):
    """Resolve trusted ownership separately from the quality-ranked first vote.

    A higher-scoring secondary may have won the original geometric comparison.
    An admitted trusted row with identical directed runs and endpoints can
    represent that placement if it independently earns local protection. Never
    copy quality, status or coordinates between records. Keep the original vote
    for all other classes, including endpoint proxies and contested positions.
    Budget filters also need a trusted representative for each trusted direction.
    In those filters only, prefer actual trusted rows within each exact class
    even when they do not meet the additional K exclusivity criteria.
    """
    def key(row):
        return _proxy_key(row), tuple(sorted(cigar_segments(row)))

    # Constrained deduplication may have removed an entire short placement
    # covered by a longer, weaker row. Include every *trusted* class in the
    # ownership test. A nested strong hit cannot bypass a stronger competitor.
    unresolved = {key(b): b for b in canonical if cigar_segments(b) and not _trusted_local_row(b)}
    restore_subsumed = restore_subsumed and len(canonical) < len(admitted)
    if not unresolved and not restore_subsumed:
        return canonical, _local_protection_ids(canonical)
    represented = {key(b) for b in canonical if _trusted_local_row(b)} if restore_subsumed else set()
    alternatives, subsumed = {}, {}
    for b in admitted:
        if not _trusted_local_row(b):
            continue
        geometry = key(b)
        if geometry in represented:
            continue
        winner = unresolved.get(geometry)
        if winner is None and not restore_subsumed:
            continue
        group, ident = (subsumed, geometry) if winner is None else (alternatives, winner["alignmentId"])
        rank = (-float(b["identity"]), -mapq_rank(b["mapq"]), placement_priority(b), _fingerprint(b))
        if ident not in group or rank < group[ident][0]:
            group[ident] = rank, b
    if not alternatives and not subsumed:
        return canonical, _local_protection_ids(canonical)

    trial = [alternatives[b["alignmentId"]][1] if b["alignmentId"] in alternatives else b
             for b in canonical]
    omitted = [b for _, b in sorted(subsumed.values(), key=lambda x: x[0])]
    trusted = _local_protection_ids(trial + omitted)
    resolved = [b if preserve_directions or b["alignmentId"] in trusted else orig for orig,b in zip(canonical,trial)]
    changes = {old["alignmentId"]: new["alignmentId"] for old,new in zip(canonical,resolved)
               if old["alignmentId"] != new["alignmentId"]}
    restored = [b for b in omitted if b["alignmentId"] in trusted]
    resolved.extend(restored)
    stage = _stage(canonical, resolved, "local_evidence_representatives", seed=seed,
                   reason=("equivalent_trusted_direction_representative" if preserve_directions
                           else "equivalent_trusted_row_with_independent_support"))
    restored_ids = sorted(b["alignmentId"] for b in restored)
    stage.update(replaced_by=changes, added_alignment_ids=sorted(list(changes.values()) + restored_ids),
                 considered_classes=len(alternatives), subsumed_classes=len(omitted),
                 restored_subsumed_alignment_ids=restored_ids)
    trace.append(stage)
    return resolved, trusted


def _guided_result(canonical, args, seed, trace, candidates, method):
    # Keep the annealing trajectory independent of final local exceptions.
    # Compute ownership on the complete admitted, equivalent-collapsed input.
    search, params, history, search_score, _, _, _, ordinary = autotune._guided_search(
        canonical, args, seed=seed, canonical_ids=True, search=method)
    selected = {b["alignmentId"] for b in search}
    ordinary_ids = {b["alignmentId"] for b in ordinary}
    eligible = ordinary_ids | candidates
    before = [b for b in canonical if b["alignmentId"] in eligible]
    ranked, dropped, report = prune_chr_partners(
        before, params["max_partners_per_chr"], params["partner_cap_mode"])
    excluded = {b["alignmentId"] for b in dropped} & candidates
    protected = candidates - excluded
    # Reassess noise after partner voting. Only protected rows receive exceptions.
    kept, noise, info = autotune._score_blocks_after_noise_filter(
        ranked, params["dominant_chr_pair_keys"], params, enabled=params["auto_noise_filter"],
        continuity_gap_bp=params["auto_noise_continuity_gap"],
        borderline_ratio=params["auto_noise_borderline_ratio"],
        never_filter_to_zero=params["auto_noise_never_filter_to_zero"], protected_ids=protected)
    output = {b["alignmentId"] for b in kept}
    if not protected <= output:
        raise RuntimeError("Guided local protection lost a partner-admitted alignment")
    mode = getattr(args, "guided_local_recovery", "off")
    baseline = kept
    if mode != "off":
        from .local_recovery import recover
        additions, recovery = recover(canonical, baseline, params, protected, mode)
        kept = baseline + additions
        params["local_recovery"] = recovery
    metrics = autotune.evaluate_final_metrics(
        kept, canonical, params, dominant_chr_pair_keys=params["dominant_chr_pair_keys"],
        target_chr_fill=params["target_chr_fill"], min_coverage=getattr(args, "auto_min_coverage", .65),
        target_blocks=params["target_blocks"], noise_ratio=noise)
    score = metrics["absolute_score"]
    thresholds = {k: params[k] for k in ("min_block", "min_identity", "min_mapq", "min_pair_aln", "min_pair_blocks")}
    policy = dict(rule="trusted_exact_positive_paired_marginal_plus_exclusive_endpoint",
                  identity_min=.95, mapq_min=20, excluded_paf_types=["S", "i"],
                  candidate_count=len(candidates), candidate_alignment_ids=sorted(candidates),
                  excluded_by_partner_cap=sorted(excluded), excluded_partner_count=len(excluded),
                  protected_count=len(protected), protected_alignment_ids=sorted(protected),
                  restored_from_search=sorted(protected - selected),
                  adaptive_filter_exceptions=sorted(protected - ordinary_ids),
                  scope="after_partner_cap_before_explicit_cleanup_and_drawing")
    trace.extend([
        _stage(canonical, before, "selected_thresholds_with_local_exceptions",
               parameters=thresholds, seed=seed, reason="adaptive_threshold_or_pair_filter"),
        _stage(before, ranked, "partner_cap", seed=seed, reason="partner_rank_above_limit"),
        _stage(ranked, baseline, "guided_noise_cleanup", seed=seed, score=score if mode=="off" else None, reason="non_dominant_noise")])
    if mode != "off":
        stage = _stage(baseline, kept, "guided_local_recovery", seed=seed, score=score)
        stage.update(added_alignment_ids=recovery["added_alignment_ids"], parameters={"mode": mode})
        trace.append(stage)
    params.update(metrics)
    params.update(partner_rank_method=PARTNER_RANK_METHOD, local_protection=policy, final_metrics=metrics, noise_ratio=noise,
                  selection_policy="historical_best_then_local_exceptions_with_partner_cap",
                  search_selected_alignment_ids=sorted(selected), search_selected_score=search_score)
    history[-1].update(metrics, score=score, blocks=len(kept), noise_ratio=noise,
                       blocks_before_partner_prune=len(before), dropped_by_partner_cap=len(dropped),
                       noise_filter_status=info["status"], selected=1, asa_method=method,
                       local_protection=dict(status="post_partner_cap", protected_count=len(protected),
                                             missing_count=len(excluded)))
    return kept, params, history, score, metrics["coverage"], dropped, report, before


def _direct_filter(method, args, raw, source, admission, trace, seed):
    canonical = kept = raw
    locked = set()
    params = dict(min_block=admission["min_block"] or 0, min_identity=0., min_mapq=0,
                  min_pair_aln=0, min_pair_blocks=0, max_bottom_per_top=0,
                  max_partners_per_chr=0, partner_cap_mode="disabled", seed=seed)
    if method in BUDGET_METHODS:
        from .ml_filter import select
        canonical = _guided_equivalents(raw)
        trace.append(_stage(raw, canonical, "equivalent_placements", seed=seed,
                            reason="same_direction_and_equivalent_geometry"))
        canonical, local = _resolve_local_evidence(raw, canonical, trace, seed, preserve_directions=True)
        kept, locked, audit = select(raw, canonical, local, getattr(args, "min_reduction", .2),
                                     getattr(args, "protection", "balanced"), cluster=method == "ml")
        params[method.replace("-", "_")] = audit
        params.update(minimum_retention=audit["minimum_retention"],
                      fallback_to_input=audit["fallback_to_input"])
        stage = _stage(canonical, kept, method + "_evidence_budget", seed=seed, reason=method + "_budget")
        stage["added_alignment_ids"] = sorted({b["alignmentId"] for b in kept}
                                              - {b["alignmentId"] for b in canonical})
        trace.append(stage)
    else:
        trace.append(_stage(raw, kept, "pass_through", seed=seed))
    target = int(getattr(args, "target_blocks", 0) or 0)
    metrics = autotune.evaluate_final_metrics(kept, raw, params, target_blocks=target)
    params["target_blocks"] = target
    score = metrics["coverage"]
    params.update(metrics)
    params.update(score_kind="matched_axis_fraction", absolute_score=score,
                  asa_method=method, admission=admission, alignment_trace=trace,
                  admission_status=admission["status"], retention_defined=bool(raw),
                  information_metrics=information_metrics(kept), canonical_blocks=len(canonical),
                  local_protection=dict(rule=method + "_evidence_locks" if method in BUDGET_METHODS else "none",
                                        protected_count=len(locked), protected_alignment_ids=sorted(locked)))
    if method in BUDGET_METHODS:
        # Preserve the old protected_* fields as the full set of budget locks.
        # K is measured independently and is not an alias for the lock count.
        params["local_protection"].update(
            candidate_count=len(local), candidate_alignment_ids=sorted(local),
            retained_K_count=len(local) - len(audit["old_K_lost"]),
            budget_lock_count=len(locked), proxy_lock_count=audit["proxy_representatives"])
    row = {k:v for k,v in params.items() if isinstance(v, (int, float, str))}
    row.update(round=0, stage=method, score=score, blocks=len(kept), accepted=1, selected=1,
               raw_blocks=len(source), admitted_blocks=len(raw), noise_filter_status="disabled")
    if method in BUDGET_METHODS:
        if method == "ml":
            row.update(stop_reason=audit["stop_reason"], ml_reduction=audit["reduction"],
                   ml_target_met=audit["target_met"], ml_target=audit["min_reduction"])
        row.update(stop_reason=audit["stop_reason"], reduction=audit["reduction"],
                   reduction_target=audit["min_reduction"], reduction_met=audit["target_met"],
                   protection=audit["protection"], fit_status=audit["model"]["status"],
                   cluster_fallback=audit.get("cluster_fallback", False),
                   soft_retention=audit.get("soft_retention", False),
                   relaxed_deletions=audit.get("relaxed_deletions", 0),
                   below_95=json.dumps(audit.get("below_95", {}), sort_keys=True),
                   reduction_locked=audit["locked_count"], skipped_paired=audit["skipped_paired"],
                   skipped_axis=audit["skipped_axis"])
    return kept, params, [row], score, score, [], [], kept


def run_asa(blocks, args=None, *, method=INFORMATION_CONSTRAINED, seed=None):
    """Run the selected ASA method with the shared eight-item return contract.

    dedup = zero-marginal prepass + untouched original; score = constrained fixed
    grid with original partner/noise; partner = original search thresholds then
    soft-support partner replacement; information-constrained combines deduplication,
    constrained threshold selection and soft partner selection.
    """
    requested_method = method
    if method == "asa":
        method = SYNTENY_GUIDED
    elif method not in (*SEARCH_METHODS, *BUDGET_METHODS, "none"):
        method = canonical_asa_method(method)
    alias_of = method if requested_method != method else None
    args = args or SimpleNamespace()
    seed = getattr(args, "seed", 0) if seed is None else seed
    seed = 0 if seed is None else seed
    source = ensure_alignment_ids(blocks)
    hybrid = method == SYNTENY_CONSTRAINED
    explicit_min_block = bool(getattr(args, "asa_min_block_explicit", False))
    if explicit_min_block:
        floor = max(0, int(getattr(args, "min_block", 0) or 0))
        raw = [b for b in source if int(b.get("alnLen", 0) or 0) >= floor]
    else:
        raw = source
    rho = float(getattr(args, "asa_retention", DEFAULT_RETENTION))
    support = float(getattr(args, "asa_pair_support", DEFAULT_PAIR_SUPPORT))
    if not math.isfinite(rho) or not 0 < rho <= 1 or not math.isfinite(support) or not 0 <= support <= 1:
        raise ValueError("asa_retention must be in (0,1] and asa_pair_support in [0,1]")
    trace = [_stage(source, source, "input", seed=seed)]
    if explicit_min_block:
        trace.append(_stage(source, raw, "explicit_user_min_block_admission", reason="explicit_user_min_block",
                            parameters={"min_block": floor, "source": getattr(args, "asa_min_block_source", "unknown")}, seed=seed))
    admission = dict(stage="explicit_user_min_block_admission" if explicit_min_block else "all_parser_admitted_rows",
                     min_block=floor if explicit_min_block else None, admitted_blocks=len(raw),
                     status="admitted" if raw else "empty_admission" if source else "empty_input",
                     retention_defined=bool(raw),
                     source=getattr(args, "asa_min_block_source", "default") if explicit_min_block else "default")
    if method in (*BUDGET_METHODS, "none"):
        return _direct_filter(method, args, raw, source, admission, trace, seed)
    if method in SEARCH_METHODS:
        canonical = _guided_equivalents(raw)
        trace.append(_stage(raw, canonical, "equivalent_placements", seed=seed,
                            reason="same_direction_and_equivalent_geometry"))
        canonical, candidates = _resolve_local_evidence(raw, canonical, trace, seed)
        result = _guided_result(canonical, args, seed, trace, candidates, method)
        params, history = result[1:3]
        params.update(asa_method=method, asa_alias_of=alias_of, admission=admission, alignment_trace=trace,
                      information_metrics=information_metrics(result[0]), canonical_blocks=len(canonical))
        params.update(admission_status=admission["status"], retention_defined=bool(raw))
        history[-1].update(admitted_blocks=len(raw), canonical_blocks=len(canonical))
        return result
    if method in {"dedup", "partner"}:
        input_blocks = raw
        if method == "dedup":
            input_blocks, _ = deduplicate(raw)
            trace.append(_stage(raw, input_blocks, "deduplicate", reason="zero_coordinate_and_projection_marginal", seed=seed))
        result = autotune._guided_search(input_blocks, args, seed=seed)
        kept, params, history, score, coverage, dropped, report, before = result
        params = dict(params)
        if method == "partner":
            before = apply_filter_params(raw, params)
            kept, dropped, report = partner_selection(before, support)
            _annotate_partner_report(before, report, dropped, support)
            metrics = autotune.evaluate_final_metrics(
                kept, raw, params, target_chr_fill=getattr(args, "target_chr_fill", .9),
                min_coverage=getattr(args, "auto_min_coverage", .65), target_blocks=params["target_blocks"])
            params.update(metrics)
            params.update(final_metrics=dict(metrics), partner_cap_mode="soft_support", max_partners_per_chr=0)
            score, coverage = metrics["absolute_score"], metrics["coverage"]
            history = list(history) + [dict(round=len(history), stage="partner_replacement", score=score,
                                          absolute_score=score, coverage=coverage, blocks=len(kept), seed=seed,
                                          target_blocks=params["target_blocks"], asa_method=method,
                                          block_target_reached=metrics["block_target_reached"],
                                          accepted=1, **{k: params[k] for k in ("min_block", "min_identity", "min_mapq", "min_pair_aln", "min_pair_blocks")})]
            trace.append(_stage(raw, before, "original_selected_thresholds", seed=seed, parameters={k: params[k] for k in ("min_block", "min_identity", "min_mapq", "min_pair_aln", "min_pair_blocks")}))
            trace.append(_stage(before, kept, "soft_partner_replacement", score=score, reason="unsupported_partner", seed=seed))
        else:
            trace.append(_stage(input_blocks, kept, "original_search_final", score=score,
                                reason="original_filter_partner_or_noise", seed=seed))
        history[-1].update(asa_method=method, selected=1)
        params.update(asa_method=method, asa_alias_of=alias_of, admission=admission, alignment_trace=trace,
                      retention_defined=bool(raw), admission_status=admission["status"],
                      information_metrics=information_metrics(kept), asa_retention=rho, asa_pair_support=support,
                      trace_granularity="input_dedup_if_enabled_and_original_final_only",
                      original_internal_stage_ids_available=False)
        return kept, params, history, score, coverage, dropped, report, before

    canonical, dedup_drops = deduplicate(raw)
    if method == "score":
        canonical = raw
    else:
        trace.append(_stage(raw, canonical, "deduplicate", reason="zero_coordinate_and_projection_marginal", seed=seed))
    # The grid often selects exactly the same set under different thresholds.
    # IDs are unique within this call. Never share metrics between inputs.
    metric_cache = {}

    def measure(rows):
        key = tuple(b["alignmentId"] for b in rows)
        if key not in metric_cache:
            metric_cache[key] = information_metrics(rows)
        return metric_cache[key]

    _, _, pair_report = partner_selection(raw, support, measure=measure)
    protected = {(r["pair"], r["upper"], r["lower"]) for r in pair_report if r["status"] == "kept"}
    local_enabled = method in RETENTION_METHODS
    local_protected = set()
    if local_enabled:
        canonical, local_protected = _resolve_local_evidence(raw, canonical, trace, seed, restore_subsumed=True)
    dominant = autotune._dominant_alignment_initial_state(raw) if method == "score" else None
    skeleton = autotune._dominant_alignment_initial_state(canonical) if hybrid else None
    skeleton_keys = {tuple(key) for key in skeleton["dominant_chr_pair_keys"]} if skeleton else set()
    protected.update(skeleton_keys)
    history = []
    best = None
    # Fallback is the raw/canonical input; it guarantees a feasible candidate.
    baseline_chromosomes = collect_matched_chr_ids(raw)
    grid = list(_threshold_grid(canonical))
    if hybrid:
        grid = [dict(p, proposal="all_pairs") for p in grid]
        if skeleton_keys:
            seed_thresholds = skeleton["state"]
            grid.insert(0, dict(min_block=seed_thresholds["min_block"], min_identity=seed_thresholds["min_identity"],
                                min_mapq=seed_thresholds["min_mapq"], min_pair_aln=0, min_pair_blocks=0,
                                max_bottom_per_top=0, proposal="dominant_skeleton"))
    for index, parameters in enumerate(grid):
        before = filter_blocks_basic(canonical, parameters["min_block"], parameters["min_mapq"], parameters["min_identity"])
        if hybrid:
            # Score every proposal against the same admitted PAF, including off-skeleton evidence.
            passing = {b["alignmentId"] for b in before
                       if parameters["proposal"] == "all_pairs" or pair_key(b) in skeleton_keys}
            passing.update(local_protected)
            before = [b for b in canonical if b["alignmentId"] in passing]
        if method == "score":
            candidate, drops, partner_report = prune_chr_partners(
                before, getattr(args, "max_partners_per_chr", 4), getattr(args, "partner_cap_mode", "both"))
            candidate, _, _ = autotune._score_blocks_after_noise_filter(candidate, dominant["dominant_chr_pair_keys"], parameters,
                                             enabled=getattr(args, "final_noise_filter", True),
                                             continuity_gap_bp=getattr(args, "final_noise_continuity_gap", 5_000_000),
                                             borderline_ratio=getattr(args, "final_noise_borderline_ratio", 1.25))
        else:
            candidate, drops, partner_report = partner_selection(before, support, measure=measure)
        missing_local = (sorted(local_protected - {b["alignmentId"] for b in candidate})
                         if local_enabled else [])
        local_ok = not missing_local
        before_minimum, _ = _retention(before, raw, protected, measure=measure)
        before_score = (len(canonical) - len(before)) / max(1, len(canonical)) if before_minimum + 1e-12 >= rho else -1.0
        minimum, ratios = _retention(candidate, raw, protected, measure=measure)
        feasible = minimum + 1e-12 >= rho and local_ok
        rank = (len(candidate), -minimum, hybrid and parameters["proposal"] != "dominant_skeleton",
                parameters["min_block"], parameters["min_identity"], parameters["min_mapq"])
        improved = feasible and (best is None or rank < best[0])
        score = (len(canonical) - len(candidate)) / max(1, len(canonical)) if feasible else -1.0
        threshold_stage = _stage(canonical, before, "thresholds", parameters=parameters, seed=seed,
                                 reason="outside_skeleton_or_below_threshold" if parameters.get("proposal") == "dominant_skeleton"
                                 else "below_candidate_threshold", score_before=0.0, score=before_score)
        if local_enabled and not local_ok:
            threshold_stage.update(score_before=before_score, score_after=-1.0,
                                   score_change=-1.0 - before_score, score=-1.0,
                                   score_note="Candidate rejected because it removes protected local alignments.")
        candidate_stages = [threshold_stage,
                            _stage(before, candidate, "partner_and_noise" if method == "score" else "soft_partner",
                                   score=score, seed=seed, score_before=before_score,
                                   reason="original_partner_noise" if method == "score" else "unsupported_partner")]
        history_row = dict(round=index, stage="constraint_grid", **parameters, blocks=len(candidate),
                            scored_blocks=len(candidate), score=score, absolute_score=score, seed=seed,
                            coverage=len(collect_matched_chr_ids(candidate)) / max(1, len(baseline_chromosomes)),
                            blocks_before_partner_prune=len(before), dropped_partner_blocks=len(drops),
                            accepted=int(improved), is_best=int(improved), feasible=int(feasible),
                            minimum_retention=minimum, score_kind="feasible_normalized_record_reduction",
                            score_direction="maximize", target_reached=int(feasible),
                            constraint_ratios=ratios, kept_alignment_ids=sorted(b["alignmentId"] for b in candidate),
                            stages=candidate_stages)
        if local_enabled:
            history_row["local_protection"] = dict(
                status="pass" if local_ok else "rejected_candidate",
                protected_count=len(local_protected), missing_count=len(missing_local),
                missing_alignment_ids_sample=missing_local[:20],
                sample_note="First 20 sorted missing alignment IDs; full set is in selected parameters.")
        history.append(history_row)
        if improved:
            best = rank, candidate, parameters, drops, partner_report, before, index
    fallback = best is None
    if fallback:
        parameters = dict(min_block=0, min_mapq=0, min_identity=0, min_pair_aln=0, min_pair_blocks=0, max_bottom_per_top=0)
        if hybrid:
            parameters["proposal"] = "deduplicated_fallback"
        if local_enabled and local_protected - {b["alignmentId"] for b in canonical}:
            raise RuntimeError("ASA fallback violates local protection baseline")
        best = (len(canonical), -1, False, 0, 0, 0), canonical, parameters, [], pair_report, canonical, len(history)
        history.append(dict(round=len(history), stage="constraint_fallback", **parameters, blocks=len(canonical),
                            score=0.0, absolute_score=0.0, seed=seed, accepted=1, is_best=1,
                            feasible=1, minimum_retention=1.0, target_reached=1,
                            kept_alignment_ids=sorted(b["alignmentId"] for b in canonical)))
    _, kept, parameters, drops, report, before, selected = best
    minimum, ratios = _retention(kept, raw, protected, measure=measure)
    metrics = autotune.evaluate_final_metrics(kept, raw, parameters, dominant_chr_pair_keys=skeleton_keys if hybrid else None,
                                              target_chr_fill=getattr(args, "target_chr_fill", .9),
                                              min_coverage=getattr(args, "auto_min_coverage", .65))
    score = (len(canonical) - len(kept)) / max(1, len(canonical))
    params = dict(parameters, **metrics)
    params.update(asa_method=method, asa_alias_of=alias_of,
                  seed=seed, asa_retention=rho, asa_pair_support=support,
                  admission=admission, admission_status=admission["status"], retention_defined=bool(raw),
                  minimum_retention=minimum, constraint_ratios=ratios, constraint_feasible=True,
                  score_kind="feasible_normalized_record_reduction", absolute_score=score,
                  selection_policy="min_records_then_max_minimum_retention_then_fixed_threshold_order",
                  selected_candidate=selected, fallback_to_input=fallback,
                  protected_chr_pair_keys=[list(k) for k in sorted(protected)],
                  dominant_chr_pair_keys=[list(k) for k in sorted(protected)], dominant_chr_pair_records=[],
                  max_partners_per_chr=0 if method != "score" else getattr(args, "max_partners_per_chr", 4),
                  partner_cap_mode="soft_support" if method != "score" else getattr(args, "partner_cap_mode", "both"),
                  noise_ratio=0.0, information_metrics=information_metrics(kept))
    # Report the actual winning input and partner strategy. A fallback bypasses
    # partner pruning, including proposals that would have dropped weak pairs.
    if fallback:
        _, _, report = partner_selection(before, support, measure=measure)
        params.update(partner_cap_mode="constraint_fallback", max_partners_per_chr=0)
        history[selected].update(scored_blocks=len(kept), minimum_retention=minimum,
                                 constraint_ratios=ratios, coverage=metrics["coverage"],
                                 blocks_before_partner_prune=len(before), dropped_partner_blocks=0,
                                 score_kind=params["score_kind"], score_direction="maximize")
        if local_enabled:
            history[selected]["local_protection"] = dict(
                status="pass", protected_count=len(local_protected), missing_count=0)
    if local_enabled or fallback:
        _annotate_partner_report(before, report, drops, support, fallback=fallback)
    best_count = None
    target = int(getattr(args, "target_blocks", 0) or 0)
    for row in history:
        is_fallback = row["stage"] == "constraint_fallback"
        if row["accepted"]:
            best_count = row["blocks"]
        row.setdefault("proposal", "canonical_fallback" if is_fallback else "all_pairs")
        row.update(asa_method=method, asa_retention=rho, asa_pair_support=support,
                   raw_blocks=len(source), admitted_blocks=len(raw), canonical_blocks=len(canonical),
                   selected=int(row["round"] == selected), fallback_to_input=int(is_fallback),
                   partner_cap_mode=("constraint_fallback" if is_fallback else
                                     "soft_support" if local_enabled else getattr(args, "partner_cap_mode", "both")),
                   max_partners_per_chr=0 if local_enabled or is_fallback else getattr(args, "max_partners_per_chr", 4),
                   target_semantics="constraint_feasible_before_drawing", nonempty=int(bool(row["blocks"])),
                   target_blocks=target, block_target_reached=int(target > 0 and row["blocks"] >= target),
                   score_comparison_scope="same_admitted_input_and_canonical_baseline",
                   best_blocks=best_count, best_scored_blocks=best_count)
    params.update(score_comparison_scope="same_admitted_input_and_canonical_baseline",
                  block_target_reached=int(target > 0 and len(kept) >= target))
    if hybrid:
        params["dominant_chr_pair_keys"] = skeleton["dominant_chr_pair_keys"]
        params["dominant_chr_pair_records"] = skeleton["dominant_chr_pair_records"]
        params["skeleton_initialization"] = skeleton["summary"]
        params["selection_policy"] = "min_records_then_max_minimum_retention_then_skeleton_then_threshold_order"
    if local_enabled:
        params["local_protection"] = dict(
            rule="trusted_exact_positive_paired_marginal_plus_exclusive_endpoint",
            identity_min=0.95, mapq_min=20, excluded_paf_types=["S", "i"],
            protected_count=len(local_protected), protected_alignment_ids=sorted(local_protected))
    trace.append(_stage(canonical, before, "selected_thresholds", seed=seed, reason="outside_skeleton_or_below_threshold"
                        if parameters.get("proposal") == "dominant_skeleton" else "below_selected_threshold", parameters=parameters))
    trace.append(_stage(before, kept, "selected_partner_strategy", score=score, seed=seed,
                        reason="original_partner_noise" if method == "score" else "unsupported_partner"))
    by_id = {b["alignmentId"]: b for b in raw}
    previous = raw
    for stage in trace:
        if stage["stage"] in {"input", "explicit_user_min_block_admission"}:
            stage.update(score_before=None, score_after=None, score_change=None, score=None,
                         minimum_retention=None,
                         score_note="Admission/source scope stage; optimizer score is not evaluated here.")
            continue
        after_stage = [by_id[i] for i in stage["kept_alignment_ids"]]
        before_minimum, _ = _retention(previous, raw, protected, measure=measure)
        after_minimum, _ = _retention(after_stage, raw, protected, measure=measure)
        stage["score_before"] = (len(canonical) - len(previous)) / max(1, len(canonical)) if before_minimum + 1e-12 >= rho else -1.0
        stage["score_after"] = (len(canonical) - len(after_stage)) / max(1, len(canonical)) if after_minimum + 1e-12 >= rho else -1.0
        stage["score_change"] = stage["score_after"] - stage["score_before"]
        stage["score"] = stage["score_after"]
        stage["minimum_retention"] = after_minimum
        previous = after_stage
    params["alignment_trace"] = trace
    params["candidate_trace"] = history
    return kept, params, history, score, metrics["coverage"], drops, report, before
