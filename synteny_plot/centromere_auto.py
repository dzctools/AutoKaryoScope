"""Automatic EasyCen candidate discovery for the positional FASTA workflow."""
import csv
import json
import shutil
import subprocess
import re
import os
from pathlib import Path

from .fasta import is_fasta_input
from .utils import open_maybe_gzip


def _selected_fasta(source, records, destination):
    wanted = {r["seq_id"] for r in records}
    destination.parent.mkdir(parents=True, exist_ok=True)
    with open_maybe_gzip(source, "rt") as inp, destination.open("w", encoding="utf-8") as out:
        name = None
        active = False
        def flush():
            if name in wanted:
                out.write("\n")
        for line in inp:
            if line.startswith(">"):
                if name is not None:
                    flush()
                name = line[1:].split()[0]
                active = name in wanted
                if active:
                    out.write(">" + name + "\n")
            elif active:
                out.write(line.strip())
        if name is not None:
            flush()


def _read_primary_candidates(summary, genome, log):
    lengths = {r["seq_id"]: int(r["length"]) for r in genome["records"]}
    rows, in_primary = [], False
    seen_primary, seen_header, seen_detail = False, False, False
    for line in summary.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if "PRIMARY CENTROMERE REGIONS" in stripped:
            in_primary = seen_primary = True
            continue
        if "DETAILED CANDIDATE REGIONS" in stripped:
            seen_detail = True
            break
        if not in_primary or not stripped or stripped.startswith("-"):
            continue
        fields = re.split(r"\s+", stripped)
        if tuple(fields[:5]) == ("Chromosome", "Type", "Start", "End", "Length"):
            seen_header = True
            continue
        if not seen_header or len(fields) < 5:
            raise RuntimeError(f"Malformed EasyCen PRIMARY table for {genome['label']}: {line}; see {log}")
        chrom = fields[0]
        if chrom not in lengths:
            raise RuntimeError(f"EasyCen PRIMARY chromosome {chrom!r} is not a selected sequence for {genome['label']}; see {log}")
        try:
            start, end, length = (int(fields[i].replace(",", "")) for i in (2, 3, 4))
        except ValueError as exc:
            raise RuntimeError(f"Malformed EasyCen PRIMARY row for {genome['label']}: {line}; see {log}") from exc
        if not 0 <= start < end <= lengths[chrom] or end - start != length:
            raise RuntimeError(f"Invalid EasyCen PRIMARY interval for {genome['label']}: {line}; see {log}")
        if any(row["sequence_id"] == chrom for row in rows):
            raise RuntimeError(f"Duplicate EasyCen PRIMARY chromosome {chrom!r} for {genome['label']}; see {log}")
        rows.append(dict(species=genome["label"], sequence_id=chrom, start_native=start, end_native=end,
                         name="EasyCen automatic primary candidate", source=str(summary), selection="automatic_primary"))
    if not (seen_primary and seen_header and seen_detail):
        raise RuntimeError(f"EasyCen summary is incomplete for {genome['label']}; see {log}")
    return rows


def discover_easycen(genomes, outdir, prefix, executable="easycen"):
    """Run the installed EasyCen CLI on selected chromosomes and normalize BED output."""
    if shutil.which(executable) is None:
        raise RuntimeError("Positional FASTA workflow requires an installed EasyCen executable ('easycen'); provide --centromeres for an explicit annotation or install EasyCen from its official source.")
    root = Path(outdir) / (prefix + f".easycen_auto.{os.getpid()}")
    root.mkdir(parents=True, exist_ok=True)
    rows, logs = [], []
    for index, genome in enumerate(genomes):
        if not is_fasta_input(genome["path"]):
            raise ValueError("Automatic EasyCen discovery requires FASTA inputs; use --genomes with --pafs for legacy FAI/BED workflows.")
        safe = "".join(c if c.isalnum() or c in ".-_" else "_" for c in genome["label"])
        run = root / f"{index:02d}_{safe}"
        selected = run / "selected.fa"
        analysis = run / "analysis"
        _selected_fasta(genome["path"], genome["records"], selected)
        commands = [[executable, "analyze", "--fasta", str(selected), "--output", str(analysis), "--processes", "1", "--window", "100000", "--step", "10000", "--min-centromere-size", "100000", "--adaptive-expand"]]
        log = run / "easycen.log"
        with log.open("w", encoding="utf-8") as handle:
            for command in commands:
                handle.write("$ " + " ".join(command) + "\n")
                result = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, text=True)
                if result.returncode:
                    raise RuntimeError(f"EasyCen failed for {genome['label']} (exit {result.returncode}); see {log}")
        summary = analysis / "centromere_summary.txt"
        if not summary.is_file():
            raise RuntimeError(f"EasyCen did not produce its canonical centromere_summary.txt for {genome['label']}; see {log}")
        rows.extend(_read_primary_candidates(summary, genome, log))
        selected.unlink()
        logs.append(str(log))
    tsv = root / "all_species.centromeres.tsv"
    with tsv.open("w", encoding="utf-8", newline="") as handle:
        fields = ["species", "sequence_id", "start_native", "end_native", "name", "source", "selection"]
        writer = csv.DictWriter(handle, fields, delimiter="\t"); writer.writeheader(); writer.writerows(rows)
    (root / "run.json").write_text(json.dumps({"status": "complete", "candidateCount": len(rows), "message": "No EasyCen primary candidates detected" if not rows else "EasyCen primary candidates detected", "logs": logs}, indent=2) + "\n", encoding="utf-8")
    return tsv
