"""Per-comparison clustering with a pre-drawing evidence budget.

No truth, drawing settings, or pre-trained parameters are used. Each base has
one designated witness. If a slice disappears, its witness was necessarily
removed. Charging the witness's full allocation thus bounds loss even if all
other overlapping rows are removed together.
"""
from collections import Counter, defaultdict
from decimal import Decimal, ROUND_CEILING
import heapq
import math

from . import asa
from .display_budget import _credits
from .filters import drawing_rank, mapq_rank

FEATURES = ("log1p_alignment_columns", "identity", "mapq_capped_at_60",
            "not_secondary", "paired_column_fraction")


def _fit(rows, lengths, max_iter=32):
    mq = [mapq_rank(b.get("mapq")) for b in rows]
    known = [min(v, 60) for v in mq if v >= 0]
    fill = sum(known) / max(1, len(known))
    model = dict(features=FEATURES, unknown_mapq=len(rows)-len(known),
                 mapq_imputation=fill, iterations=0, training_rows=len(rows))
    if len(rows) < 2:
        return dict(model, status="too_few_exact_rows"), []
    data = [(math.log1p(b["alnLen"]), float(b.get("identity", 0)),
             min(q, 60) if q >= 0 else fill, int(b.get("pafType") not in ("S", "i")),
             n / b["alnLen"]) for b, q, n in zip(rows, mq, lengths)]
    mean = [math.fsum(v)/len(data) for v in zip(*data)]
    sd = [math.sqrt(math.fsum((x-m)**2 for x in col)/len(data))
          if min(col) != max(col) else 0.0 for m, col in zip(mean, zip(*data))]
    points = [tuple((x-m)/s if s else 0. for x, m, s in zip(v, mean, sd)) for v in data]
    centers = [func(points, key=lambda v: (sum(v), v)) for func in (min, max)]
    model.update(mean=mean, sd=sd, initialization=centers)
    if centers[0] == centers[1]:
        return dict(model, status="constant_features"), []

    def distance(x, y):
        return sum((a-b)**2 for a, b in zip(x, y))

    previous = None
    for step in range(1, max_iter + 1):
        model["iterations"] = step
        distances = [(distance(v, centers[0]), distance(v, centers[1])) for v in points]
        labels = [int(b < a) for a, b in distances]
        if labels == previous:
            break
        previous = labels
        centers = []
        for k in (0, 1):
            cluster = [v for v, label in zip(points, labels) if k == label]
            if not cluster:
                return dict(model, status="empty_cluster"), []
            centers.append(tuple(math.fsum(v)/len(cluster) for v in zip(*cluster)))
    else:
        return dict(model, status="no_convergence"), []
    means = list(map(sum, centers))
    if abs(means[0]-means[1]) <= 1e-12:
        return dict(model, status="indistinguishable_support"), []
    high = int(means[1] > means[0])
    assignments = [(int(label == high), d[1-high]/sum(d)) for label, d in zip(labels, distances)]
    model.update(status="fit", centers=centers, high_center=high, high_count=labels.count(high),
                 low_count=labels.count(1-high))
    return model, assignments


def _axis_credits(rows):
    events = defaultdict(list)
    costs = [dict() for b in rows]
    for i, b in enumerate(rows):
        for axis in ("upper", "lower"):
            key = axis, b[axis]
            events[key].extend(((b[axis+"Start"], 1, i), (b[axis+"End"], 0, i)))
    totals = {}
    for key, stream in events.items():
        heap, active, previous, total = [], set(), 0, 0
        for x, entering, i in sorted(stream):
            if heap and x > previous:
                d = costs[heap[0]]
                d[key] = d.get(key, 0) + x - previous
                total += x - previous
            if entering:
                heapq.heappush(heap, i)
                active.add(i)
            else:
                active.remove(i)
                while heap and heap[0] not in active:
                    heapq.heappop(heap)
            previous = x
        totals[key] = total
    return costs, totals


def _protect(rows, lengths, local, strict):
    ends, directions, support = {}, {}, Counter()
    for i, b in enumerate(rows):
        key = asa.pair_key(b) + (b["strand"],)
        support[key] += lengths[i]
        if asa._trusted_local_row(b):
            directions.setdefault(key, i)
            for side in ("upper", "lower"):
                ends.setdefault((side, b[side]), i)
    locked = {i for i, length in enumerate(lengths) if not length}
    for i, b in enumerate(rows):
        for side in ("upper", "lower"):
            ends.setdefault((side, b[side]), i)
        if b["alignmentId"] in local:
            key = asa.pair_key(b)
            opposite = "-" if b["strand"] == "+" else "+"
            if strict or support[key + (b["strand"],)] <= support[key + (opposite,)]:
                locked.add(i)
    return locked | set(directions.values()) | set(ends.values())


def select(raw, canonical, local, target, protection, *, cluster=True):
    soft = protection == "target-first"
    if soft and not cluster:
        raise ValueError("target-first is available only for ml")
    if not 0 <= target <= 1 or protection not in ("balanced", "strict", "target-first"):
        raise ValueError("min_reduction must be in [0,1] and protection balanced, strict or target-first")
    goal = int((Decimal(str(target))*len(raw)).to_integral_value(rounding=ROUND_CEILING))
    def length(b):
        return sum(e-s for _, _, s, e in (asa.cigar_segments(b) or ()))
    rows = sorted(canonical, key=lambda b: (-length(b), not asa._trusted_local_row(b),
                                             drawing_rank(b), asa._fingerprint(b)))
    paths = [asa.cigar_segments(b) for b in rows]
    spans = [length(b) for b in rows]
    exact = len(rows)-spans.count(0)
    protected = _protect(rows, spans, local, protection == "strict")
    gains = _credits(rows, paths, spans)
    total = sum(gains)
    costs, totals = _axis_credits(rows)
    if not cluster:
        model, assignments = {"status": "no_cluster_control"}, [(0, 0.)]*exact
    elif soft:
        model, assignments = _fit(rows[:exact], spans[:exact], max_iter=256)
        if model["status"] in {"too_few_exact_rows", "constant_features", "empty_cluster",
                               "no_convergence", "indistinguishable_support"}:
            assignments = [(0, 0.)]*exact
    else:
        model, assignments = _fit(rows[:exact], spans[:exact])
    ungrouped = not cluster or (soft and model["status"] != "fit")
    candidates = sorted((k, gains[i]*(1+s), s, gains[i], i)
                        for i, (k, s) in enumerate(assignments) if i not in protected)
    excluded = Counter()
    spent, removed, records, counts = Counter(), set(), [], [0, 0]
    removed_mass = 0
    pending = []
    for k, cost, support, credit, i in candidates:
        if len(raw) - len(rows) + len(removed) >= goal:
            break
        if 20*(removed_mass+credit) > total:
            why = "paired_budget"
        elif any(20*(spent[key]+v) > totals[key] for key, v in costs[i].items()):
            why = "axis_budget"
        else:
            why = "remove"
            counts[k] += 1
            removed.add(i)
            spent.update(costs[i])
            removed_mass += credit
        excluded[why] += 1
        records.append([rows[i]["alignmentId"], None if ungrouped else k,
                        None if ungrouped else support, credit, cost, why])
        if soft and why != "remove":
            pending.append((i, k, records[-1]))
    additional = 0
    for i, k, record in pending:
        if len(raw) - len(rows) + len(removed) >= goal:
            break
        removed.add(i)
        additional += 1
        counts[k] += 1
        record[-1] = "relaxed_" + record[-1]
    kept = [b for i, b in enumerate(rows) if i not in removed]
    locked = {rows[i]["alignmentId"] for i in protected}
    minimum, ratios = asa._retention(kept, raw, set())
    # Recheck against admission, not just canonical representatives. A higher
    # quality secondary may share a path with the only trusted row on a strand.
    def trusted_directions(items):
        return {asa.pair_key(b) + (b["strand"],) for b in items if asa._trusted_local_row(b)}
    required = trusted_directions(raw)
    missing = required - trusted_directions(kept)
    fallback = (not soft and minimum < .95) or bool(missing) or not locked <= {b["alignmentId"] for b in kept}
    if fallback:
        kept = list(raw)
        minimum, ratios = asa._retention(kept, raw, set())
    actual = len(raw) - len(kept)
    met = actual >= goal
    reason = ("empty_admission" if not raw else "safety_fallback" if fallback else "target_met" if met
              else "no_separation" if not assignments else "protected_or_budget_exhausted")
    audit = dict(model=model, protection=protection, min_reduction=target, target_count=goal,
                 admitted=len(raw), canonical=len(rows), retained=len(kept), removed=actual,
                 trusted_direction_count=len(required), missing_directions_before_fallback=sorted(missing),
                 reduction=actual / len(raw) if raw else None, target_met=met if raw else None,
                 stop_reason=reason, fallback_to_input=fallback, locked_count=len(locked),
                 proxy_representatives=len(rows)-exact, minimum_retention=minimum, ratios=ratios,
                 eligible_candidates=len(candidates), skipped_paired=excluded["paired_budget"],
                 skipped_axis=excluded["axis_budget"], low_removed=0 if fallback else counts[0],
                 high_removed=0 if fallback else counts[1], old_K=len(local),
                 old_K_lost=sorted(local-{b["alignmentId"] for b in kept}),
                 proposal_columns=["alignment_id", "high_cluster", "support", "credit", "cost", "action"],
                 proposals=records)
    if soft or not cluster:
        shortfalls = {key:value for key,value in ratios.items() if value < .95}
        audit.update(soft_retention=soft, below_95=shortfalls,
                     relaxed_deletions=0 if fallback else additional,
                     cluster_fallback=cluster and ungrouped, uses_clustering=cluster and not ungrouped,
                     unclustered_removed=0 if fallback or not ungrouped else len(removed))
        if ungrouped:
            audit.update(low_removed=0, high_removed=0)
    return kept, locked, audit
