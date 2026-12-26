"""Import ModDotPlot 1.0.1 static BEDPE into the AutoKyS matrix schema."""

import argparse
import base64
import gzip
from importlib import metadata
import json
import shutil
import subprocess
import sys
import tempfile
import csv
import math
from pathlib import Path
import re

from .matrix_provenance import validate_matrix_provenance
from .centromere_similarity import LIMITS, _integer, _load_manifest, _sha


HEADER = ["#query_name", "query_start", "query_end", "reference_name",
          "reference_start", "reference_end", "perID_by_events"]
METHOD = "ModDotPlot 1.0.1 canonical k-mer containment ANI estimate"


def split_imported_matrices(matrices, regions, *, genomes=None):
    """Keep cross matrices and validated self matrices; return candidates to compute."""
    if not isinstance(matrices, list):
        raise ValueError("--centromere-matrices must contain a JSON list")
    by_id = {r["id"]: r for r in regions}
    lengths = None
    if genomes is not None:
        lengths = {g["label"]: {r["seq_id"]: r["length"] for r in g["records"]} for g in genomes}
        by_id = {r["id"]: dict(r, species=genomes[r["row"]]["label"]) for r in regions}
    valid_self, cross = [], []
    covered = set()
    for matrix in matrices:
        if not isinstance(matrix, dict):
            raise ValueError("--centromere-matrices contains a non-object record")
        upper_id, lower_id = matrix.get("upperId"), matrix.get("lowerId")
        if not isinstance(upper_id, str) or not isinstance(lower_id, str):
            raise ValueError("Matrix needs two candidate IDs")
        is_self = upper_id == lower_id and upper_id in by_id
        # The legacy two-argument API only partitions inputs. Actual reuse
        # requires the native assembly inventory, including for cross matrices.
        if lengths is not None:
            if is_self and not matrix.get("cells"):
                print(f"[warning] Recomputing empty or non-inline self matrix for {upper_id}", file=sys.stderr)
                continue  # Empty or shard-only self matrices must be recomputed.
            validate_matrix_provenance(matrix, by_id, lengths, native_scope=True, require_inline=True)
            if matrix.get("parameters", {}).get("identityUnits", "fraction") != "fraction":
                raise ValueError("Overview matrix imports need fraction units")
            if matrix.get("status", "complete") != "complete":
                raise ValueError("Incomplete imported matrix")

        if not is_self:
            cross.append(matrix)
            continue
        region = by_id[upper_id]
        uw, lw = matrix.get("upperWindow"), matrix.get("lowerWindow")
        shape, cells = matrix.get("shape"), matrix.get("cells")
        source = matrix.get("source", {})
        if not isinstance(source, dict):
            raise ValueError("Invalid self matrix source")
        drawable = (isinstance(cells, list) and any(
            isinstance(cell, dict) and isinstance(cell.get("estimatedIdentity"), (int, float))
            and math.isfinite(cell["estimatedIdentity"]) and 0 <= cell["estimatedIdentity"] <= 1
            for cell in cells))
        window_ok = (isinstance(uw, list) and len(uw) == 2 and isinstance(lw, list) and len(lw) == 2
                     and all(isinstance(v, (int, float)) and math.isfinite(v) for v in [*uw, *lw]))
        valid = (matrix.get("status") == "complete" and matrix.get("selfHalf") in ("upper", "lower")
                 and isinstance(shape, list) and len(shape) == 2 and all(isinstance(n, int) and n > 0 for n in shape)
                 and drawable and window_ok
                 and uw == lw and uw[0] <= region["start"] and uw[1] >= region["end"]
                 and source.get("upperChrom", region["chr"]) == region["chr"]
                 and source.get("lowerChrom", region["chr"]) == region["chr"]
                 and source.get("upperSpecies", region["species"]) == region["species"]
                 and source.get("lowerSpecies", region["species"]) == region["species"]
                 and (matrix.get("method") == METHOD or source.get("officialVersion") == "1.0.1"))
        if lengths is not None and valid:
            if (matrix.get("method", METHOD) != METHOD or
                    source.get("officialVersion", "1.0.1") != "1.0.1" or
                    matrix.get("measureKind", "estimatedIdentity") != "estimatedIdentity"):
                raise ValueError("Contradictory ModDotPlot self matrix metadata")
            if upper_id in covered:
                raise ValueError(f"Duplicate imported self matrix for {upper_id}")
        if valid and upper_id not in covered:
            valid_self.append(matrix)
            covered.add(upper_id)
        elif not valid:
            if lengths is not None:
                print(f"[warning] Recomputing unusable self matrix for {upper_id}", file=sys.stderr)
            # A stale/empty self record must never suppress a real run.
            continue
    return cross + valid_self, [r for r in regions if r["id"] not in covered]


def _bin(start, end, length, window):
    # The upstream v1.0.1 static writer uses 1-based inclusive coordinates.
    start, end = int(start) - 1, int(end)
    if not 0 <= start < end <= length or start % window or end != min(length, start + window):
        raise ValueError("BEDPE cell does not match the supplied native FASTA binning")
    return start // window


def matrix_from_bedpe(path, upper, lower, window, identity_floor):
    self_comparison = upper["id"] == lower["id"]
    a, b = upper["sequence"], lower["sequence"]
    nx, ny = ((len(seq) + window - 1) // window for seq in (a, b))
    missing = [{i for i in range(n) if not re.search("[ACGT]", seq[i*window:(i+1)*window])}
               for n, seq in ((nx, a), (ny, b))]
    cells, seen = [], set()
    skipped = 0
    with Path(path).open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        if next(reader, None) != HEADER:
            raise ValueError(f"Unsupported ModDotPlot 1.0.1 BEDPE header: {path}")
        for q, a0, a1, r, b0, b1, raw in reader:
            if q != upper["seqName"] or r != lower["seqName"]:
                raise ValueError(f"BEDPE sequence identifiers/order do not match supplied FASTAs: {path}")
            i, j = _bin(a0, a1, len(a), window), _bin(b0, b1, len(b), window)
            score = float(raw)
            if (i, j) in seen or not identity_floor - 1e-9 <= score <= 100 or (self_comparison and i > j):
                raise ValueError(f"Invalid score, duplicate cell or unreported self half: {path}")
            seen.add((i, j))
            if i in missing[0] or j in missing[1]:
                skipped += 1
                continue
            cells.append(dict(i=i, j=j, estimatedIdentity=score / 100))
    if self_comparison:
        # Count only the imported triangular domain, never the discarded half.
        domains = nx * (nx + 1) // 2
        available = nx - len(missing[0])
        available = available * (available + 1) // 2
    else:
        domains = nx * ny
        available = (nx - len(missing[0])) * (ny - len(missing[1]))
    return dict(id=f'moddotplot:{upper["id"]}:{lower["id"]}',
                title=f'{upper["chrom"]} / {lower["chrom"]} | ModDotPlot',
                upperId=upper["id"], lowerId=lower["id"], binSize=window, shape=[nx, ny],
                upperWindow=[upper["start"], upper["end"]], lowerWindow=[lower["start"], lower["end"]],
                method=METHOD, status="complete", selfHalf="upper" if self_comparison else None,
                measureKind="estimatedIdentity", absentCellStatus="not_reported",
                parameters=dict(identityUnits="fraction", reportingFloorPercent=identity_floor,
                                coordinates="full-window FASTA; 1-based inclusive BEDPE to native 0-based half-open",
                                axes="i=BEDPE query; j=BEDPE reference, as named by ModDotPlot",
                                measure="Canonical k-mer containment estimate; not PAF alignment identity",
                                missingPolicy="Mask bins with no A/C/G/T bases; do not treat unreported bins as zero"),
                source=dict(file=str(Path(path).resolve()), sha256=_sha(path), upperFasta=upper["fasta"],
                            lowerFasta=lower["fasta"], upperChrom=upper["chrom"], lowerChrom=lower["chrom"],
                            upperSpecies=upper.get("species"), lowerSpecies=lower.get("species"),
                            publication="https://doi.org/10.1093/bioinformatics/btae493"),
                missingBins=dict(upper=sorted(missing[0]), lower=sorted(missing[1]), reason="no_called_bases"),
                counts=dict(reported=len(cells), masked=domains-available, notReported=available-len(cells),
                            discardedMaskedScores=skipped), cells=cells)


def native_self_matrices(overview, regions, fasta_by_species):
    """Measure native FASTA intervals during a normal plot run with ModDotPlot 1.0.1."""
    from .centromere_profiles import iter_native_sequences, profile
    from .centromeres import _species_key
    labels = {_species_key(label): label for label in fasta_by_species}

    try:
        version = metadata.version("moddotplot")
    except metadata.PackageNotFoundError as exc:
        raise RuntimeError(
            "ModDotPlot 1.0.1 is required when centromere candidates and FASTA are supplied; "
            "install AutoKaryoScope with its normal dependencies (moddotplot==1.0.1)."
        ) from exc
    if version != "1.0.1":
        raise RuntimeError(
            f"Unsupported ModDotPlot version {version!r}; AutoKaryoScope requires exactly 1.0.1."
        )
    directory = overview.parent / (overview.stem + ".centromere_data")
    matrices = []
    expected = {r["id"] for r in regions}
    observed = set()
    for index, (region, source, sequence) in enumerate(iter_native_sequences(regions, fasta_by_species)):
        observed.add(region["id"])
        measured = profile(sequence, with_similarity=False)
        region["sequenceProfile"] = measured
        directory.mkdir(exist_ok=True)
        # Derive safe filenames from the current run. Source coordinates stay native.
        name = f"region_{index:05d}"
        with tempfile.TemporaryDirectory(dir=directory) as scratch:
            work = Path(scratch)
            fasta = work / (name + ".fa")
            fasta.write_bytes(b">" + name.encode() + b"\n" + sequence + b"\n")
            args = ["static", "-f", str(fasta), "--window", "20000", "--identity", "86",
                    "--kmer", "21", "--modimizer", "1000", "--delta", "0.5", "--processes", "1",
                    "--memory-limit", "8", "--no-plot", "--no-hist", "-o", str(work)]
            log = directory / (name + ".log")
            with log.open("w") as output:
                result = subprocess.run([sys.executable, "-m", "moddotplot", *args], stdout=output, stderr=output)
            bedpe = work / name / (name + ".bedpe")
            if result.returncode or not bedpe.is_file():
                message = (f"ModDotPlot produced no matrix for {region['species']}/{region['chr']} "
                           f"[{region['start']}, {region['end']}); see {log}.")
                raise RuntimeError(message)
            native_row = dict(id=region["id"], species=labels.get(_species_key(region["species"]), region["species"]),
                          chrom=region["chr"], start=region["start"], end=region["end"],
                          seqName=name, sequence=sequence.upper().decode("ascii"),
                          fasta=dict(path=str(source), header=region["chr"], length=len(sequence),
                                     sequenceSha256=measured["sequenceSha256"]))
            saved = directory / bedpe.name
            shutil.copyfile(bedpe, saved)
            matrix = matrix_from_bedpe(saved, native_row, native_row, 20000, 86)
        if not matrix["cells"]:
            raise RuntimeError(
                f"ModDotPlot returned an empty matrix for {region['species']}/{region['chr']} "
                f"[{region['start']}, {region['end']}); see {directory / (name + '.log')}."
            )
        matrix["parameters"].update(kmer=21, modimizer=1000, delta=0.5)
        matrix["source"]["officialVersion"] = "1.0.1"
        shard = directory / (name + ".js")
        matrix["dataFile"] = shard.relative_to(overview.parent).as_posix()
        data = json.dumps({"cells": matrix.pop("cells")}, separators=(",", ":")).encode()
        packed = dict(encoding="gzip-base64", payload=base64.b64encode(gzip.compress(data, mtime=0)).decode())
        shard.write_text("window.AutoKySMatrixData=window.AutoKySMatrixData||{};\n"
                         + "window.AutoKySMatrixData[" + json.dumps(matrix["id"]) + "]=" + json.dumps(packed) + ";\n")
        matrices.append(matrix)
    missing = expected - observed
    if missing:
        details = ", ".join(sorted(missing))
        raise ValueError(
            "No complete native FASTA sequence was available for centromere candidate(s): "
            f"{details}. Supply the source FASTA for every candidate."
        )
    if len(matrices) != len(regions):
        raise RuntimeError(
            f"ModDotPlot produced {len(matrices)} matrices for {len(regions)} centromere candidates; "
            "every candidate must have a non-empty self-similarity matrix."
        )
    return matrices


def import_matrices(manifest, bedpe_directory, window, identity_floor):
    _integer(window, "window", 1, LIMITS["maxWindowBp"])
    if not isinstance(identity_floor, (int, float)) or not math.isfinite(identity_floor) or not 0 < identity_floor <= 100:
        raise ValueError("Reporting floor must be a percentage in (0, 100]")
    manifest = Path(manifest).resolve()
    rows, pairs, _, digest = _load_manifest(manifest, window, all_vs_all=False)
    by_id = {r["id"]: r for r in rows}
    names = set()
    for row in rows:
        name = row["fasta"]["header"].split()[0]
        if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9._-]*", name) or name in names:
            raise ValueError("FASTA identifiers must be safe, unique names without coordinate suffixes")
        names.add(name)
        row["seqName"] = name
    matrices = []
    for i, j in pairs:
        upper, lower = by_id[i], by_id[j]
        a, b = upper["seqName"], lower["seqName"]
        path = (Path(bedpe_directory) / a / f"{a}.bedpe" if i == j else
                Path(bedpe_directory) / f"{a}_{b}" / f"{a}_{b}_COMPARE.bedpe")
        matrix = matrix_from_bedpe(path, upper, lower, window, identity_floor)
        matrix["source"].update(manifest=str(manifest), manifestSha256=digest)
        matrices.append(matrix)
    return matrices


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("bedpe_directory", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--window", type=int, required=True)
    parser.add_argument("--identity-floor", type=float, required=True,
                        help="Reporting percent used by ModDotPlot static (86 is its default)")
    args = parser.parse_args(argv)
    if args.output.exists() or args.output.is_symlink():
        parser.error("Output JSON already exists")
    try:
        matrices = import_matrices(args.manifest, args.bedpe_directory, args.window, args.identity_floor)
        with args.output.open("x", encoding="utf-8") as out:
            json.dump(matrices, out, indent=2, ensure_ascii=True, allow_nan=False)
            out.write("\n")
    except (ValueError, OSError) as exc:
        parser.exit(1, f"ModDotPlot import failed: {exc}\n")
    print(f"Imported {len(matrices)} ModDotPlot matrices.")


if __name__ == "__main__":
    main()
