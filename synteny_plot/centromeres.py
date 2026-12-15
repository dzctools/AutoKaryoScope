"""Map EasyCen candidate regions onto filtered, adjacent-row PAF blocks."""

import csv
from collections import defaultdict
from pathlib import Path

from .utils import open_maybe_gzip


def _species_key(label):
    # Accommodate display labels written with spaces, never guess from a seq_id.
    return " ".join(label.replace("_", " ").split())


def _integer(value, location):
    if isinstance(value, str):
        try:
            return int(value)
        except ValueError:
            pass
    elif type(value) is int:
        return value
    raise ValueError(f"{location}: expected an integer, got {value!r}")


def _interval(start, end, location, length=None):
    start = _integer(start, f"{location} start")
    end = _integer(end, f"{location} end")
    if not 0 <= start < end or (length is not None and end > length):
        bound = "" if length is None else f", sequence length {length}"
        raise ValueError(f"{location}: invalid half-open interval [{start},{end}){bound}")
    return start, end


def _canvas(genomes):
    rows, lengths = {}, {}
    for row, genome in enumerate(genomes):
        key = _species_key(genome["label"])
        if not key or key in rows:
            raise ValueError(f"genomes[{row}]: empty or ambiguous genome label {genome['label']!r}")
        rows[key] = row
        for rec in genome["records"]:
            chrom = rec["seq_id"]
            length = _integer(rec["length"], f"genomes[{row}] {chrom} length")
            if not chrom or (row, chrom) in lengths or length < 0:
                raise ValueError(f"genomes[{row}]: invalid or duplicate record {chrom!r}")
            lengths[row, chrom] = length
    return rows, lengths


def _read_regions(path, genomes, rows, lengths, stats):
    required = {"species", "sequence_id", "start_native", "end_native"}
    regions, seen = [], {}
    unmatched_species, unmatched_seq = defaultdict(int), defaultdict(int)
    with open_maybe_gzip(path, "rt") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = None
        for fields in reader:
            if not fields or (len(fields) == 1 and not fields[0].strip()):
                continue
            if fields[0].lstrip().startswith("#"):
                continue
            location = f"{path}:{reader.line_num}"
            if header is None:
                header = [f.strip().lstrip("\ufeff") for f in fields]
                missing = sorted(required.difference(header))
                if missing:
                    raise ValueError(f"{location}: missing EasyCen TSV columns: {', '.join(missing)}")
                if len(set(header)) != len(header):
                    raise ValueError(f"{location}: duplicate column names")
                continue
            if len(fields) != len(header):
                raise ValueError(f"{location}: expected {len(header)} tab-separated fields, got {len(fields)}")
            data = dict(zip(header, (f.strip() for f in fields)))
            species, chrom = data["species"], data["sequence_id"]
            if not species or not chrom:
                raise ValueError(f"{location}: empty species or sequence_id")
            stats["inputRows"] += 1
            row = rows.get(_species_key(species))
            if row is None:
                unmatched_species[species] += 1
                continue
            if (row, chrom) not in lengths:
                unmatched_seq[row, chrom] += 1
                continue
            start, end = _interval(data["start_native"], data["end_native"],
                                   f"{location} ({species}/{chrom})", lengths[row, chrom])
            name, score, strand = (data.get(k, "") for k in ("name", "score", "strand"))
            key = row, chrom, start, end, name, score, strand
            if key in seen:
                seen[key]["sourceLines"].append(reader.line_num)
                stats["duplicateRows"] += 1
                continue
            region = dict(id=f"cen:{reader.line_num}", row=row, chr=chrom, start=start, end=end,
                          species=species, name=name, score=score, strand=strand,
                          sourceLines=[reader.line_num])
            seen[key] = region
            regions.append(region)
        if header is None:
            raise ValueError(f"{path}: missing EasyCen TSV header")

    stats["unmatchedSpecies"] = dict(unmatched_species)
    stats["unmatchedSpeciesRows"] = sum(unmatched_species.values())
    stats["unmatchedSequenceRows"] = sum(unmatched_seq.values())
    stats["unmatchedSequences"] = [dict(row=r, chr=c, count=n)
                                   for (r, c), n in sorted(unmatched_seq.items())]
    present = {reg["row"] for reg in regions}
    stats["labelsWithoutRegions"] = [g["label"] for i, g in enumerate(genomes) if i not in present]
    return regions


class _RegionIndex:
    """Centered interval tree for one sequence. Input sorted by start."""

    def __init__(self, ordered):
        self.center = ordered[len(ordered) // 2]["start"]
        left, middle, right = [], [], []
        for reg in ordered:
            if reg["end"] <= self.center:
                left.append(reg)
            elif reg["start"] > self.center:
                right.append(reg)
            else:
                middle.append(reg)
        self.by_start = middle
        self.by_end = sorted(middle, key=lambda r: -r["end"])
        self.left = _RegionIndex(left) if left else None
        self.right = _RegionIndex(right) if right else None

    def hits(self, start, end):
        if end <= self.center:
            for reg in self.by_start:
                if reg["start"] >= end:
                    break
                yield reg
        elif start >= self.center:
            for reg in self.by_end:
                if reg["end"] <= start:
                    break
                yield reg
        else:
            yield from self.by_start
        if self.left and start < self.center:
            yield from self.left.hits(start, end)
        if self.right and end > self.center:
            yield from self.right.hits(start, end)


def _project(a, b, x0, x1, y0, y1, strand):
    """Map a clipped positive interval to integer bins touched by its image."""
    width, scale = x1 - x0, y1 - y0
    lo, hi = (a - x0, b - x0) if strand == "+" else (x1 - b, x1 - a)
    return y0 + lo * scale // width, y0 + (hi * scale + width - 1) // width


def _union_bp(intervals):
    total = last = 0
    for a, b in sorted(intervals):
        total += max(0, b - max(a, last))
        last = max(b, last)
    return total


def _links(blocks, genomes, lengths, regions, stats):
    groups = defaultdict(list)
    for reg in regions:
        groups[reg["row"], reg["chr"]].append(reg)
    index = {k: _RegionIndex(sorted(v, key=lambda r: r["start"])) for k, v in groups.items()}
    seen, evidence = set(), {}
    for n, block in enumerate(blocks, 1):
        loc = f"filtered block {n}"
        stats["inputBlocks"] += 1
        try:
            row = _integer(block["pair"], f"{loc} pair")
            upper, lower, strand = block["upper"], block["lower"], block["strand"]
            if not 0 <= row < len(genomes) - 1:
                raise ValueError(f"{loc}: invalid adjacent row pair {row}")
            for i, side in ((row, "upper"), (row + 1, "lower")):
                label = block.get(side + "Genome")
                if label is not None and _species_key(label) != _species_key(genomes[i]["label"]):
                    raise ValueError(f"{loc}: {side}Genome {label!r} does not match row {i}")
            if (row, upper) not in lengths or (row + 1, lower) not in lengths:
                stats["offCanvasBlocks"] += 1
                continue
            if strand not in ("+", "-"):
                raise ValueError(f"{loc}: expected PAF strand '+' or '-', got {strand!r}")
            x0, x1 = _interval(block["upperStart"], block["upperEnd"], f"{loc} upper {upper}",
                               lengths[row, upper])
            y0, y1 = _interval(block["lowerStart"], block["lowerEnd"], f"{loc} lower {lower}",
                               lengths[row + 1, lower])
        except KeyError as exc:
            raise ValueError(f"{loc}: missing field {exc}") from exc
        geometry = (row, upper, lower, x0, x1, y0, y1, strand)
        if geometry in seen:
            stats["duplicateBlocks"] += 1
            continue
        seen.add(geometry)
        left, right = index.get((row, upper)), index.get((row + 1, lower))
        if left is None or right is None:
            continue
        supported = False
        for src in left.hits(x0, x1):
            a, b = max(x0, src["start"]), min(x1, src["end"])
            p, q = _project(a, b, x0, x1, y0, y1, strand)
            # Integer target boundaries: intersecting these bins is equivalent to
            # positive overlap with the unrounded linear image, even on '-'.
            for tgt in right.hits(p, q):
                c, d = max(p, tgt["start"]), min(q, tgt["end"])
                u, v = _project(c, d, y0, y1, x0, x1, strand)
                key = src["id"], tgt["id"]
                if key not in evidence:
                    evidence[key] = ([], [], {"+": 0, "-": 0})
                source_spans, target_spans, strands = evidence[key]
                source_spans.append((max(a, u), min(b, v)))
                target_spans.append((c, d))
                strands[strand] += 1
                supported = True
        stats["supportingBlocks"] += int(supported)

    return [dict(source=s, target=t, blockCount=sum(counts.values()), strandCounts=counts,
                 sourceBp=_union_bp(xs), targetBp=_union_bp(ys))
            for (s, t), (xs, ys, counts) in sorted(evidence.items())]


def build_centromere_overlay(path, genomes, blocks):
    """Return JSON-ready regions, links, source metadata, counts and warnings.

    path: EasyCen combined TSV, with the native BED coordinates unchanged.
    genomes: ordered {label, records: [{seq_id, length}]} rows as drawn.
    blocks: final PAF block dicts from parse_paf_for_pair (pair is zero-based).
    Only exact sequence IDs match; genome labels allow spaces for underscores.
    Duplicate annotation rows retain their source lines; different annotations
    are separate candidates. Input scores and prediction strands remain text.

    Each link joins region IDs. blockCount counts distinct on-canvas block
    geometries (including strand); sourceBp/targetBp are per-link unions of
    base bins touched by their joint linear projections, not aligned bases.
    No CIGAR or sequence-level centromere homology is inferred. An absent
    region is missing overlay data, not evidence of a biological absence.
    Raises OSError for unreadable files or ValueError for invalid data.
    """
    path = Path(path)
    rows, lengths = _canvas(genomes)
    stats = dict(inputRows=0, duplicateRows=0, inputBlocks=0, duplicateBlocks=0,
                 offCanvasBlocks=0, supportingBlocks=0)
    regions = _read_regions(path, genomes, rows, lengths, stats)
    links = _links(blocks, genomes, lengths, regions, stats)
    stats.update(regionCount=len(regions), linkCount=len(links))
    warnings = []
    if not stats["inputRows"]:
        warnings.append("The EasyCen TSV has a header but no candidate rows.")
    elif not regions:
        warnings.append("No candidates matched any displayed genome/sequence. Check species labels, "
                        "exact sequence IDs, and chromosome filters.")
    for field, reason in (("unmatchedSpeciesRows", "candidate rows from unmatched species"),
                          ("unmatchedSequenceRows", "candidate rows on non-displayed sequences"),
                          ("offCanvasBlocks", "filtered blocks with non-displayed endpoints")):
        if stats[field]:
            warnings.append(f"Skipped {stats[field]} {reason}.")
    return dict(regions=regions, links=links, stats=stats, warnings=warnings,
                source=str(path), coordinateSystem="0-based half-open",
                method="Strand-aware linear projection within the same filtered PAF block; "
                       "candidate correspondence only, not base-level alignment or centromere homology.")


def build_centromere_positions(path, genomes, label):
    """Project interval annotations onto visible sequences without evaluating pairs."""
    layer = build_centromere_overlay(path, genomes, ())
    layer.update(positionOnly=True, label=label, source=Path(path).name,
                 method="Midpoint of each native 0-based half-open interval")
    return layer
