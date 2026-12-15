"""Optional, species-scoped annotation tracks (UTF-8 BED or BED.gz).

One file = one independently switchable track. The first line is a # header
of shell-quoted key=value fields: type (required, e.g. gene, CNE, repeat,
QTL), species (exact --genome-labels value), name, color (#RRGGBB).
After the header, ignore blanks/comments; separate data columns with tabs.
Use 0-based half-open BED3-6: chrom, start, end, [name, [score, [strand]]].
Without species in the header, prefix EVERY row with its exact genome label.
Examples (the data lines below are tab-separated):

    #type=gene species=Seal name="Seal genes" color=#0072B2
    chr1	100	900	GENE1	960	+

    #type=CNE name="Conserved elements"
    Seal	chr1	150	175	CNE1
    Dog	chr1	200	226	CNE1

Only chromosomes present in the standalone plot are drawable. Report skipped
records; reject unknown/ambiguous species, invalid bounds and unmatched files.
Duplicates and original BED fields are retained.
"""

import gzip
import re
import shlex
import sys
from collections import defaultdict
from pathlib import Path


def add_feature_bed_argument(parser):
    parser.add_argument("--feature-bed", action="append", metavar="PATH", default=None,
                        help="Repeat for additional BED[.gz] tracks. First line: "
                        "'#type=gene species=Seal' (any type; optional name and color). "
                        "Tab-separated 0-based half-open BED3-6. Omit species in the "
                        "header to prefix every row with an exact genome label.")


def _parse_header(line):
    if not line.startswith("#"):
        raise ValueError("missing first-line #type=... header")
    meta = {}
    for token in shlex.split(line[1:], comments=False):
        key, sep, value = token.partition("=")
        if key not in {"type", "species", "name", "color"} or not sep or not value or key in meta:
            raise ValueError(f"invalid or duplicate header field: {token!r}")
        meta[key] = value
    if not meta.get("type"):
        raise ValueError("missing required header field type")
    if "color" in meta and not re.fullmatch("#[a-fA-F0-9]{6}", meta["color"]):
        raise ValueError("color must be #RRGGBB")
    return meta


def load_feature_tracks(paths, genomes):
    if not paths:
        return []
    if isinstance(paths, (str, Path)):
        paths = [paths]
    rows = defaultdict(list)
    lengths = []
    for row, genome in enumerate(genomes):
        rows[genome["label"]].append(row)
        lengths.append({r["seq_id"]: r["length"] for r in genome["records"]})

    def resolve(label):
        matches = rows.get(label, ())
        if len(matches) != 1:
            raise ValueError(f"{'ambiguous' if matches else 'unknown'} species label: {label!r}")
        return matches[0]

    tracks = []
    for path in map(Path, paths):
        path = path.expanduser()
        opener = gzip.open if path.suffix.lower() == ".gz" else open
        groups = defaultdict(list)
        skipped = 0
        number = 1
        try:
            with opener(path, "rt", encoding="utf-8-sig") as bed:
                meta = _parse_header(bed.readline())
                fixed_row = resolve(meta["species"]) if "species" in meta else None
                for number, line in enumerate(bed, 2):
                    if not line.strip() or line.startswith("#"):
                        continue
                    fields = line.rstrip("\r\n").split("\t")
                    row = fixed_row if fixed_row is not None else resolve(fields.pop(0))
                    if not 3 <= len(fields) <= 6:
                        raise ValueError("expected 3-6 tab-separated BED fields after species selection")
                    chrom, left, right, *extra = fields
                    if not chrom or not (re.fullmatch("[0-9]+", left) and re.fullmatch("[0-9]+", right)):
                        raise ValueError("expected chromosome and nonnegative integer BED coordinates")
                    start, end = int(left), int(right)
                    if start >= end:
                        raise ValueError("require start < end (0-based half-open)")
                    if len(extra) >= 2 and extra[1] != "." and not (
                        re.fullmatch("[0-9]+", extra[1]) and int(extra[1]) <= 1000
                    ):
                        raise ValueError("BED score must be 0-1000 or '.'")
                    if len(extra) == 3 and extra[2] not in {"+", "-", "."}:
                        raise ValueError("BED strand must be '+', '-' or '.'")
                    if chrom not in lengths[row]:
                        skipped += 1
                        continue
                    if end > lengths[row][chrom]:
                        raise ValueError(f"{chrom}: end {end} exceeds chromosome length {lengths[row][chrom]}")
                    groups[row, chrom].append([start, end, *extra])
            if not groups:
                raise ValueError(f"no matched BED intervals ({skipped} on chromosomes outside plot)")
        except ValueError as exc:
            raise ValueError(f"{path}:{number}: {exc}") from exc
        count = sum(map(len, groups.values()))
        print(f"[feature BED] {path}: {count} matched; {skipped} outside plot", file=sys.stderr)
        tracks.append({"type": meta["type"], "name": meta.get("name", path.name),
                       "color": meta.get("color"), "skipped": skipped,
                       "groups": [{"row": row, "chr": chrom, "items": sorted(items, key=lambda v: v[0])}
                                  for (row, chrom), items in groups.items()]})
    return tracks


if __name__ == "__main__":
    print(__doc__)
