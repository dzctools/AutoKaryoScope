"""Audit local strand changes in an assembly-pair PAF; never emit SV calls."""

import argparse
import csv
import gzip
import hashlib
import json
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from itertools import groupby
from pathlib import Path


WHOLE_PERCENT = 90
INTERNAL_PERCENT = 50
OVERLAP_PERCENT = 1


@dataclass(frozen=True)
class Rules:
    min_mapq: int = 20
    min_anchor_bp: int = 10000
    max_gap_bp: int = 100000
    max_overlap_bp: int = 50


@dataclass(frozen=True)
class Block:
    line: int
    q: str
    qlen: int
    qs: int
    qe: int
    strand: str
    t: str
    tlen: int
    ts: int
    te: int
    mapq: int
    tp: str

    @property
    def secondary(self):
        return self.tp in ("S", "i")

    def eligible(self, rules):
        return (self.tp in (".", "P", "I") and
                rules.min_mapq <= self.mapq < 255 and
                min(self.qe - self.qs, self.te - self.ts) >= rules.min_anchor_bp)


def open_text(path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def read_paf(path):
    blocks = []
    sizes = {}
    with open_text(path) as src:
        for n, text in enumerate(src, 1):
            if not text.strip() or text.startswith("#"):
                continue
            f = text.rstrip("\r\n").split("\t")
            try:
                q, ql, qs, qe, s, t, tl, ts, te, matches, alen, mq = f[:12]
                ql, qs, qe, tl, ts, te, matches, alen, mq = map(
                    int, (ql, qs, qe, tl, ts, te, matches, alen, mq))
                if not (q and t and s in ("+", "-") and 0 <= qs < qe <= ql and
                        0 <= ts < te <= tl and 0 <= matches <= alen and alen > 0 and
                        0 <= mq <= 255):
                    raise ValueError("invalid PAF coordinates/strand/quality")
                for key, size in ((("q", q), ql), (("t", t), tl)):
                    if sizes.setdefault(key, size) != size:
                        raise ValueError("inconsistent sequence length")
                types = [tag for tag in f[12:] if tag.startswith("tp:")]
                if types and (len(types) != 1 or not types[0].startswith("tp:A:") or
                              len(types[0]) != 6):
                    raise ValueError("invalid placement type tag")
                tp = types[0][-1] if types else "."
                blocks.append(Block(n, q, ql, qs, qe, s, t, tl, ts, te, mq, tp))
            except ValueError as exc:
                raise ValueError(f"{path}:{n}: {exc}") from exc
    return blocks


class SpanIndex:
    """Half-open intervals, indexed by start and prefix maximum end."""

    def __init__(self, triples):
        self.entries = sorted(triples)
        self.starts = [s for s, _, _ in self.entries]
        self.ends = []
        end = 0
        for _, e, _ in self.entries:
            end = max(end, e)
            self.ends.append(end)

    def hits(self, start, end):
        lo = bisect_right(self.ends, start)
        hi = bisect_left(self.starts, end)
        return {key for _, e, key in self.entries[lo:hi] if e > start}


def read_bed(path):
    if path is None:
        return None
    groups = defaultdict(list)
    with open_text(path) as src:
        for n, line in enumerate(src, 1):
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            try:
                chrom, s, e = line.split()[:3]
                s, e = int(s), int(e)
                if not 0 <= s < e:
                    raise ValueError("invalid BED interval")
                groups[chrom].append((s, e, n))
            except ValueError as exc:
                raise ValueError(f"{path}:{n}: {exc}") from exc
    return {c: SpanIndex(v) for c, v in groups.items()}


def cen_stratum(bed, chrom, start, end):
    if bed is None:
        return "not_supplied"
    if chrom not in bed:
        return "chrom_not_listed"
    return "overlap" if bed[chrom].hits(start, end) else "no_overlap"


def span(blocks, axis):
    return (min(getattr(b, axis + "s") for b in blocks),
            max(getattr(b, axis + "e") for b in blocks))


def union_bp(intervals):
    end = total = 0
    for s, e in sorted(intervals):
        total += max(0, e - max(s, end))
        end = max(end, e)
    return total


def oriented(b, strand):
    return (b.ts, b.te) if strand == "+" else (b.tlen - b.te, b.tlen - b.ts)


def ids(items):
    return ",".join(str(i) for i in sorted(items)) or "."


FIELDS = """pair query_label target_label query_chr target_chr query_start query_end
target_start target_end grade reason background_strand run_strand run_lines
left_query_flank_line right_query_flank_line internal_order query_support_bp
target_support_bp query_length target_length query_eligible_support_bp target_eligible_support_bp
left_query_gap right_query_gap left_target_gap right_target_gap
left_boundary right_boundary competing_lines query_cen target_cen""".split()


def base_row(run, bg, rules):
    b = run[0]
    qs, qe = span(run, "q")
    ts, te = span(run, "t")
    eligible = [x for x in run if x.eligible(rules)]
    return dict(query_chr=b.q, target_chr=b.t, query_start=qs, query_end=qe,
                target_start=ts, target_end=te, background_strand=bg,
                run_strand=b.strand if all(x.strand == b.strand for x in run) else ".",
                run_lines=ids(x.line for x in run),
                query_length=b.qlen, target_length=b.tlen,
                query_eligible_support_bp=union_bp((x.qs, x.qe) for x in eligible),
                target_eligible_support_bp=union_bp((x.ts, x.te) for x in eligible),
                query_support_bp=union_bp((x.qs, x.qe) for x in run),
                target_support_bp=union_bp((x.ts, x.te) for x in run))


def ordered(run):
    sign = run[0].strand
    return all(a.qe <= b.qs and oriented(a, sign)[1] <= oriented(b, sign)[0]
               for a, b in zip(run, run[1:]))


def bounded_gap(gap, a, b, axis, rules):
    # Tiny terminal overlaps only, bounded also by 1% of each block.
    shorter = min(getattr(x, axis+"e") - getattr(x, axis+"s") for x in (a, b))
    return -min(rules.max_overlap_bp, shorter * OVERLAP_PERCENT // 100) <= gap <= rules.max_gap_bp


def inspect_run(run, left, right, bg, established, indexes, rules):
    row = base_row(run, bg, rules)
    b = run[0]
    sign = "-" if b.strand == "+" else "+"
    obstacles, missing = [], []
    row["internal_order"] = "single_block" if len(run) == 1 else (
        "consistent" if ordered(run) else "conflict")
    if not ordered(run):
        obstacles.append("internal_order_conflict")
    if not established:
        missing.append("unresolved_background")
    if not all(x.eligible(rules) for x in run):
        missing.append("weak_internal_anchor")
    for axis, name in (("q", "query"), ("t", "target")):
        s, e = span(run, axis)
        if 100 * row[name+"_eligible_support_bp"] < INTERNAL_PERCENT * (e-s):
            missing.append("sparse_"+name+"_support")
        intervals = sorted((getattr(x,axis+"s"), getattr(x,axis+"e")) for x in run)
        if any(y[0]-x[1] > rules.max_gap_bp for x,y in zip(intervals, intervals[1:])):
            missing.append("internal_"+name+"_gap")

    lo = min(run, key=lambda x: oriented(x, sign)[0])
    hi = max(run, key=lambda x: oriented(x, sign)[1])
    for side, wing in (("left", left), ("right", right)):
        row[side+"_boundary"] = 0
        if wing is None:
            missing.append("missing_"+side+"_flank")
            continue
        row[side+"_query_flank_line"] = wing.line
        if side == "left":
            qinner, tinner = run[0], lo
            qgap = qinner.qs - wing.qe
            tgap = oriented(tinner, sign)[0] - oriented(wing, sign)[1]
        else:
            qinner, tinner = max(run, key=lambda x: x.qe), hi
            qgap = wing.qs - qinner.qe
            tgap = oriented(wing, sign)[0] - oriented(tinner, sign)[1]
        row[side+"_query_gap"], row[side+"_target_gap"] = qgap, tgap
        geometry = (bounded_gap(qgap, wing, qinner, "q", rules) and
                    bounded_gap(tgap, wing, tinner, "t", rules))
        if not geometry:
            (obstacles if min(qgap,tgap) < -rules.max_overlap_bp or
             (max(qgap,tgap) <= rules.max_gap_bp and min(qgap,tgap) < 0)
             else missing).append(side+"_flank_geometry")
        if not wing.eligible(rules):
            missing.append("weak_"+side+"_flank")
        row[side+"_boundary"] = int(geometry and wing.eligible(rules)
                                    and qinner.eligible(rules) and tinner.eligible(rules))

    neighborhood = run + [x for x in (left, right) if x is not None]
    excluded = {x.line for x in neighborhood}
    competitors = set()
    for axis, chrom in (("q", b.q), ("t", b.t)):
        competitors.update(indexes[axis, chrom].hits(*span(neighborhood, axis)) - excluded)
    row["competing_lines"] = ids(competitors)
    if competitors:
        obstacles.append("competing_placement")
    # Two outer anchors must not share any bases, even in the overlap exception.
    if left and right and (left.qe > right.qs or
                           oriented(left, sign)[1] > oriented(right, sign)[0]):
        obstacles.append("flank_order_conflict")
    row["grade"] = ("ambiguous" if obstacles else "directional_only" if missing
                    else "two_boundary_support")
    row["reason"] = ";".join(obstacles + missing) or "bracketed_opposite_orientation"
    return row


def audit(blocks, rules=Rules(), query_cen=None, target_cen=None):
    pairs, raw = defaultdict(list), defaultdict(list)
    for b in blocks:
        pairs[b.q, b.t].append(b)
        raw["q", b.q].append((b.qs, b.qe, b.line))
        raw["t", b.t].append((b.ts, b.te, b.line))
    indexes = {key: SpanIndex(items) for key, items in raw.items()}

    for key, group in sorted(pairs.items()):
        primary = sorted((b for b in group if not b.secondary),
                         key=lambda b: (b.qs, b.qe, b.ts, b.te, b.strand, b.line))
        runs = [list(g) for _, g in groupby(primary, key=lambda b: b.strand)]
        rows = []
        if len(runs) <= 1:
            row = base_row(primary or group, ".", rules)
            competitors = set()
            if primary:
                own = {x.line for x in primary}
                for axis, chrom in zip(("q", "t"), key):
                    competitors.update(indexes[axis, chrom].hits(*span(primary, axis)) - own)
            row["competing_lines"] = ids(competitors)
            if not any(x.eligible(rules) for x in primary):
                grade, reason = "not_evaluable", "no_eligible_primary"
            elif not ordered(primary):
                grade, reason = "ambiguous", "uniform_strand_order_conflict"
            elif any(x.secondary and x.strand != primary[0].strand for x in group):
                grade, reason = "ambiguous", "secondary_opposite_strand"
            elif competitors:
                grade, reason = "ambiguous", "competing_placement"
            elif primary[0].strand == "-":
                full = all(100 * row[name+"_eligible_support_bp"] >= WHOLE_PERCENT * row[name+"_length"]
                           for name in ("query", "target"))
                grade, reason = (("no_local_signal", "whole_pair_reverse_orientation")
                                 if full else ("directional_only", "unbracketed_reverse"))
            else:
                grade, reason = "no_local_signal", "uniform_forward_in_supplied_paf"
            row.update(grade=grade, reason=reason)
            rows.append(row)
        else:
            a, z = primary[0], primary[-1]
            bg = a.strand if a.strand == z.strand else "."
            established = (bg != "." and a.eligible(rules) and z.eligible(rules) and
                           oriented(a,bg)[1] <= oriented(z,bg)[0] and
                           all(oriented(a,bg)[0] <= oriented(x,bg)[0] and
                               oriented(x,bg)[1] <= oriented(z,bg)[1] for x in primary))
            for i, run in enumerate(runs):
                if run[0].strand == (bg if bg != "." else "+"):
                    continue
                rows.append(inspect_run(run, runs[i-1][-1] if i else None,
                                        runs[i+1][0] if i+1 < len(runs) else None,
                                        bg, established, indexes, rules))
        for row in rows:
            row["query_cen"] = cen_stratum(query_cen, key[0], row["query_start"], row["query_end"])
            row["target_cen"] = cen_stratum(target_cen, key[1], row["target_start"], row["target_end"])
            yield row


def provenance(path):
    h = hashlib.sha256()
    with path.open("rb") as src:
        for chunk in iter(lambda: src.read(2**20), b""):
            h.update(chunk)
    return {"path": str(path.resolve()), "sha256": h.hexdigest()}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--paf", type=Path, required=True, help="column 1=query, column 6=target (.paf[.gz])")
    p.add_argument("--pair", required=True, help="one assembly pair ID per PAF")
    p.add_argument("--query-label", required=True)
    p.add_argument("--target-label", required=True)
    p.add_argument("--out-prefix", required=True)
    p.add_argument("--query-cen-bed", type=Path)
    p.add_argument("--target-cen-bed", type=Path)
    for k, v in asdict(Rules()).items():
        p.add_argument("--"+k.replace("_","-"), type=int, default=v)
    a = p.parse_args(argv)
    rules = Rules(**{k: getattr(a,k) for k in asdict(Rules())})
    if not (0 <= rules.min_mapq < 255 and rules.min_anchor_bp > 0 and
            rules.max_gap_bp >= 0 and rules.max_overlap_bp >= 0):
        p.error("invalid audit thresholds")
    table = Path(a.out_prefix+".inversion_evidence.tsv")
    manifest = Path(a.out_prefix+".inversion_evidence.json")
    try:
        for path in (table, manifest):
            if path.exists() or path.is_symlink():
                raise ValueError(f"output already exists: {path}; use a new prefix")
        blocks = read_paf(a.paf)
        inputs = {k: provenance(v) for k,v in
                  (("paf", a.paf), ("query_cen_bed", a.query_cen_bed),
                   ("target_cen_bed", a.target_cen_bed)) if v is not None}
        labels = dict(pair=a.pair, query_label=a.query_label, target_label=a.target_label)
        counts = Counter()
        qb, tb = read_bed(a.query_cen_bed), read_bed(a.target_cen_bed)
        table.parent.mkdir(parents=True, exist_ok=True)
        with table.open("x", newline="") as dst:
            writer = csv.DictWriter(dst, FIELDS, delimiter="\t", restval=".", lineterminator="\n")
            writer.writeheader()
            for row in audit(blocks, rules, qb, tb):
                writer.writerow(dict(row, **labels))
                counts[row["grade"]] += 1
        with manifest.open("x") as dst:
            json.dump(dict(schema="inversion_evidence.v1", **labels, inputs=inputs,
                           module_sha256=provenance(Path(__file__))["sha256"],
                           parameters=asdict(rules), paf_records=len(blocks),
                           fixed_percent=dict(min_whole_eligible_axis=WHOLE_PERCENT,
                                              min_internal_eligible_axis=INTERNAL_PERCENT,
                                              max_terminal_overlap_each_anchor=OVERLAP_PERCENT),
                           grade_counts=dict(counts), output=provenance(table),
                           coordinates="native PAF; 0-based half-open",
                           competition_scope="as supplied; missing alignments not evaluated"),
                      dst, indent=2, sort_keys=True)
            dst.write("\n")
    except (OSError, ValueError, EOFError) as exc:
        p.exit(2, f"{p.prog}: {exc}\n")


if __name__ == "__main__":
    main()
