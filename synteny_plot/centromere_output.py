"""Optional centromere layer and machine-readable companion tables."""

import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

from .centromeres import build_centromere_overlay


def attach_easycen_statistics(root, regions):
    """Join optional one-row-per-chromosome metrics only to their verified interval."""
    keys = ("Cent_Size_Mb", "Rel_Pos", "GC_Content", "CpG_Density", "Periodicity", "Size_Change_%")
    groups = defaultdict(list)
    for region in regions:
        groups[region["species"]].append(region)
    joined = 0
    for name, candidates in groups.items():
        if Path(name).name != name or name in (".", ".."):
            continue
        run = root / "continuation" / name
        if not run.is_dir():
            run = root / "results" / name
        stats = run / "refined" / "centromere_statistics.csv"
        bed = run / "refined" / "optimized_centromeres.bed"
        if not stats.is_file() or not bed.is_file():
            continue
        native = defaultdict(list)
        with bed.open(encoding="utf-8") as handle:
            for number, line in enumerate(handle, 1):
                if not line.strip() or line.lstrip().startswith("#"):
                    continue
                fields = line.rstrip("\r\n").split("\t") if "\t" in line else line.split()
                if len(fields) < 3 or not all(v.isascii() and v.isdecimal() for v in fields[1:3]):
                    raise ValueError(f"{bed}:{number}: invalid EasyCen BED coordinates")
                native[fields[0]].append((int(fields[1]), int(fields[2])))
        metrics = defaultdict(list)
        with stats.open(encoding="utf-8-sig", newline="") as handle:
            for row in csv.DictReader(handle):
                metrics[row.get("Chromosome", "")].append(row)
        for reg in candidates:
            chrom = reg["chr"]
            if native.get(chrom) != [(reg["start"], reg["end"])] or len(metrics[chrom]) != 1:
                continue
            values = {}
            for k in keys:
                try:
                    v = float(metrics[chrom][0].get(k))
                except (TypeError, ValueError):
                    continue
                if math.isfinite(v):
                    values[k] = v
            if values:
                reg["easycenStats"] = values
                joined += 1
    return joined


def _table(path, rows, primary):
    fields = primary + sorted({k for row in rows for k in row}.difference(primary))
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: json.dumps(v, ensure_ascii=False, separators=(",", ":"))
                             if isinstance(v, (dict, list)) else v for k, v in row.items()})


def load_and_report(annotation_path, genomes, blocks, output_prefix):
    if not annotation_path:
        return None
    overlay = build_centromere_overlay(Path(annotation_path).expanduser(), genomes, blocks)
    regions = overlay["regions"]
    overlay["stats"]["regionsWithEasycenStats"] = attach_easycen_statistics(
        Path(annotation_path).expanduser().resolve().parent, regions)
    by_id = {r["id"]: r for r in regions}
    links = []
    for link in overlay["links"]:
        record = dict(link)
        for side in ("source", "target"):
            region = by_id[link[side]]
            record[side + "Species"] = genomes[region["row"]]["label"]
            record[side + "Chr"] = region["chr"]
            record[side + "Start0"] = region["start"]
            record[side + "End0"] = region["end"]
        links.append(record)
    records = [dict(r, species=genomes[r["row"]]["label"]) for r in regions]
    _table(Path(str(output_prefix) + ".centromere_regions.tsv"), records,
           ["id", "row", "species", "chr", "start", "end"])
    _table(Path(str(output_prefix) + ".centromere_links.tsv"), links,
           ["source", "sourceSpecies", "sourceChr", "sourceStart0", "sourceEnd0",
            "target", "targetSpecies", "targetChr", "targetStart0", "targetEnd0", "blockCount"])
    metadata = {k: v for k, v in overlay.items() if k not in ("regions", "links")}
    metadata["input"] = str(annotation_path)
    metadata["plottedRegions"] = len(records)
    metadata["supportedLinks"] = len(links)
    Path(str(output_prefix) + ".centromere_summary.json").write_text(
        json.dumps(metadata, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"[centromeres] {len(regions)} regions; {len(links)} supported links; "
          f"tables: {output_prefix}.centromere_*", file=sys.stderr)
    for warning in overlay.get("warnings", []):
        print(f"[centromeres] {warning}", file=sys.stderr)
    return overlay
