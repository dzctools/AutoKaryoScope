"""Independent, local-window repeat similarity using real minimap2 alignments.

``run_matrices`` accepts 0-based half-open genomic windows, each supplied as a
single-record FASTA of exactly end-start bases. Paths are manifest-relative.
It returns self matrices and the explicitly requested directed cross matrices.
Cell i indexes the upper (target) row; j indexes the lower (query) row.

Every bin is an independent target in one union index, not a projection of a
long alignment. Identity is 100 * canonical matching bases / alignment columns
(substitutions and indel bases included) in ONE best local alignment per cell.
It is aligned-column weighted, NOT a whole-window identity, an average across
placements, or a sum of overlapping records. Coverage and spans are separate.
All chains passing minimap2 heuristics are retained (-P); no MAPQ filter or
secondary-count cap is applied. A result is not an exhaustive homology test.

Sparse absence in a completed matrix means no_match, never zero identity.
Absence involving an all-ambiguous bin is missing (see missingBins). Validation
or backend failures raise; run.json records backend failure, and matrices.json
is never published for a failed run. No diagonal or reciprocal cells are made up.

Inspired by ape-genome Fig. 6 and StainedGlass, NOT equivalent to StainedGlass.
The v0.5 workflow uses window FASTAs, ava-ont, --dual=yes and --eqx. Here the
ava-ont seeding/chaining settings are explicit, without -D (diagonal masking).
The requested 5kb/-f30000/-s1000 defaults are also documented in the human
genome paper linked below; they are not asserted to be verified ape parameters.
Unlike StainedGlass we use a best-record sparse PAF reduction, ambiguity-aware
base identity, explicit missing states and bounded single-machine execution.
"""

import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import time


REFERENCES = {
    "apeFigure6": "https://doi.org/10.1038/s41586-025-08816-3",
    "workflow": "https://github.com/vollgerlab/StainedGlass/blob/"
                "2307b12bb67298e833f2f9b22017b72bb7192f39/workflow/Snakefile",
    "workflowVersion": "StainedGlass v0.5 (read for design, not executed)",
    "parameterExample": "https://doi.org/10.1038/s41586-025-09140-6",
}
LIMITS = {
    "maxRows": 32, "maxPairs": 128, "maxTotalBp": 10000000,
    "maxUnionCells": 1000000, "maxWindowBp": 100000,
    "maxManifestBytes": 1048576, "maxFastaBytes": 32000000,
    "maxArtifactBytes": 1073741824, "maxPafRecords": 1000000,
    "commandTimeoutSeconds": 180, "maxThreads": 4,
}
METHOD = "window-minimap2-stainedglass-inspired-v1"
MM_OPTIONS = ["-k", "15", "-w", "5", "-e", "0", "-m", "100",
              "-r", "2000", "-P", "--dual=yes", "--no-long-join",
              "-f", "30000", "-s", "1000", "--secondary=yes",
              "--cap-sw-mem=100m", "--cap-kalloc=100m", "-K", "2m"]
_CS = re.compile(r":[1-9][0-9]*|=[ACGTN]+|\*[acgtn][acgtn]|[+-][acgtn]+", re.I)
_CG = re.compile(r"([1-9][0-9]*)([=XID])")
_DNA = set("ACGTRYSWKMBDHVN")


def _sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1048576), b""):
            digest.update(block)
    return digest.hexdigest()


def _json(path, data):
    with Path(path).open("w", encoding="utf-8") as handle:
        json.dump(data, handle, indent=2, ensure_ascii=True, allow_nan=False)
        handle.write("\n")


def _integer(value, name, minimum, maximum):
    if type(value) is not int or not minimum <= value <= maximum:
        raise ValueError("{} must be an integer in [{}, {}]".format(name, minimum, maximum))
    return value


def _label(value, name):
    if not isinstance(value, str) or not value.strip() or any(ord(c) < 32 for c in value):
        raise ValueError(name + " must be a nonempty string without control characters")
    return value


def _fasta(path, expected):
    if path.stat().st_size > LIMITS["maxFastaBytes"]:
        raise ValueError("FASTA exceeds maxFastaBytes: " + str(path))
    # Read once: the digest and parsed sequence describe the same input bytes.
    raw = path.read_bytes()
    header = None
    parts = []
    length = 0
    for line in raw.decode("ascii").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None or not line[1:].strip():
                raise ValueError("FASTA must contain exactly one named sequence: " + str(path))
            header = line[1:].strip()
        else:
            if header is None or not set(line.upper()) <= _DNA:
                raise ValueError("Invalid FASTA sequence/header: " + str(path))
            parts.append(line.upper())
            length += len(line)
            if length > expected:
                raise ValueError("FASTA length exceeds end-start: " + str(path))
    if header is None or length != expected:
        raise ValueError("FASTA length must equal end-start: " + str(path))
    seq = "".join(parts)
    return seq, {"path": str(path), "header": header, "length": length,
                 "sha256": hashlib.sha256(raw).hexdigest(),
                 "sequenceSha256": hashlib.sha256(seq.encode("ascii")).hexdigest()}


def _load_manifest(path, window, *, all_vs_all=True):
    if path.stat().st_size > LIMITS["maxManifestBytes"]:
        raise ValueError("Manifest exceeds maxManifestBytes")
    raw = path.read_bytes()
    data = json.loads(raw)
    if not isinstance(data, dict) or not isinstance(data.get("rows"), list):
        raise ValueError("Manifest requires a rows list")
    rows = data["rows"]
    pairs = data.get("pairs", [])
    if not 1 <= len(rows) <= LIMITS["maxRows"]:
        raise ValueError("rows must contain 1..{} entries".format(LIMITS["maxRows"]))
    if not isinstance(pairs, list) or len(pairs) > LIMITS["maxPairs"]:
        raise ValueError("pairs must be a list within maxPairs")
    validated, seen, total, n_bins = [], set(), 0, 0
    for row in rows:
        if not isinstance(row, dict):
            raise ValueError("Each row must be an object")
        r = {key: _label(row.get(key), key) for key in ("id", "species", "chrom", "window_fasta")}
        if r["id"] in seen:
            raise ValueError("Duplicate row id: " + r["id"])
        seen.add(r["id"])
        r["start"] = _integer(row.get("start"), "start", 0, 2**53 - 1)
        r["end"] = _integer(row.get("end"), "end", r["start"] + 1, 2**53 - 1)
        length = r["end"] - r["start"]
        total += length
        n_bins += (length + window - 1) // window
        validated.append(r)
    requested = [(r["id"], r["id"]) for r in validated]
    for pair in pairs:
        if not isinstance(pair, dict):
            raise ValueError("Each pair must be an object")
        upper, lower = pair.get("upper"), pair.get("lower")
        if not isinstance(upper, str) or not isinstance(lower, str) or upper not in seen or lower not in seen:
            raise ValueError("Pair references an unknown row id")
        if (upper, lower) in requested:
            raise ValueError("Duplicate or redundant self pair")
        requested.append((upper, lower))
    bins_per_row = {r["id"]: (r["end"] - r["start"] + window - 1) // window for r in validated}
    n_cells = n_bins * n_bins if all_vs_all else sum(bins_per_row[a] * bins_per_row[b] for a, b in requested)
    if total > LIMITS["maxTotalBp"] or n_cells > LIMITS["maxUnionCells"]:
        raise ValueError("Resource limit: maxTotalBp or maxUnionCells exceeded; use smaller local windows")
    for row in validated:
        fasta = Path(row["window_fasta"])
        fasta = (path.parent / fasta).resolve() if not fasta.is_absolute() else fasta.resolve()
        row["sequence"], row["fasta"] = _fasta(fasta, row["end"] - row["start"])
        row["window_fasta"] = str(fasta)
    return validated, requested, data, hashlib.sha256(raw).hexdigest()


def _make_chunks(rows, window, output):
    chunks, bins = {}, {}
    with (output / "windows.fa").open("w", encoding="ascii") as handle:
        for row_index, row in enumerate(rows):
            bins[row["id"]] = []
            for i, offset in enumerate(range(0, len(row["sequence"]), window)):
                seq = row["sequence"][offset:offset + window]
                name = "r{:04d}_b{:06d}".format(row_index, i)
                called = sum(seq.count(base) for base in "ACGT")
                info = {"name": name, "rowId": row["id"], "index": i,
                        "start": row["start"] + offset, "end": row["start"] + offset + len(seq),
                        "length": len(seq), "calledBp": called, "unknownBp": len(seq) - called,
                        "_sequence": seq}
                chunks[name] = info
                bins[row["id"]].append(info)
                # Names are synthetic and never interpreted as user coordinates.
                handle.write(">" + name + "\n" + seq + "\n")
    _json(output / "bins.json", {name: {k: v for k, v in info.items() if k != "_sequence"}
                                 for name, info in chunks.items()})
    return chunks, bins


def _run(command, stdout, stderr, audit, output):
    entry = {"argv": command, "cwd": str(output), "stdout": str(stdout),
             "stderr": str(stderr), "status": "running"}
    audit["commands"].append(entry)
    _json(output / "run.json", audit)
    start = time.monotonic()
    try:
        with stdout.open("wb") as out, stderr.open("wb") as err:
            with subprocess.Popen(command, stdout=out, stderr=err, cwd=str(output), shell=False) as process:
                try:
                    while True:
                        if time.monotonic() - start > LIMITS["commandTimeoutSeconds"]:
                            raise RuntimeError("minimap2 command exceeded commandTimeoutSeconds")
                        if any(p.stat().st_size > LIMITS["maxArtifactBytes"] for p in (stdout, stderr)):
                            raise RuntimeError("minimap2 output exceeded maxArtifactBytes")
                        try:
                            code = process.wait(timeout=0.1)
                            break
                        except subprocess.TimeoutExpired:
                            continue
                    entry["returncode"] = code
                    if code != 0:
                        raise RuntimeError("minimap2 exited {}; see {}".format(code, stderr))
                    if max(stdout.stat().st_size, stderr.stat().st_size) > LIMITS["maxArtifactBytes"]:
                        raise RuntimeError("minimap2 output exceeded maxArtifactBytes")
                except BaseException:
                    process.kill()
                    process.wait()
                    entry["returncode"] = process.returncode
                    raise
        entry["status"] = "complete"
    except BaseException as exc:
        entry.update(status="failed", error=str(exc))
        raise
    finally:
        entry["elapsedSeconds"] = round(time.monotonic() - start, 3)
        entry["sha256"] = {str(p.name): _sha(p) for p in (stdout, stderr) if p.exists()}
        _json(output / "run.json", audit)


def _evidence(cigar, cs, target_sequence=None, target_start=0):
    """Count alignment columns from base-level evidence, including unknowns."""
    cg = Counter()
    pos = 0
    for match in _CG.finditer(cigar):
        if match.start() != pos:
            raise ValueError("Invalid EQX CIGAR")
        cg[match[2]] += int(match[1])
        pos = match.end()
    if pos != len(cigar) or not cg:
        raise ValueError("Missing/invalid EQX CIGAR")
    counts = Counter()
    known_matches = unknown = pos = 0
    target_pos = target_start
    for match in _CS.finditer(cs):
        if match.start() != pos:
            raise ValueError("Invalid cs evidence")
        token = match[0].upper()
        op, bases = token[0], token[1:]
        if op == ":":
            length = int(bases)
            if target_sequence is None or target_pos + length > len(target_sequence):
                raise ValueError("Short cs match requires exact target sequence")
            bases = target_sequence[target_pos:target_pos + length].upper()
            op = "="
        known = sum(bases.count(base) for base in "ACGT")
        if op == "*":
            counts["X"] += 1
            unknown += int(known != 2)
            target_pos += 1
        else:
            counts[{"=": "=", "+": "I", "-": "D"}[op]] += len(bases)
            unknown += len(bases) - known
            if op != "+":
                target_pos += len(bases)
            if op == "=":
                known_matches += known
        pos = match.end()
    if pos != len(cs) or not counts or counts != cg:
        raise ValueError("CIGAR/cs evidence mismatch")
    return known_matches, sum(counts.values()), unknown, cg


def _parse_record(line, chunks, line_number):
    fields = line.rstrip("\n").split("\t")
    if len(fields) < 12:
        raise ValueError("PAF requires at least 12 columns")
    query, target = chunks[fields[0]], chunks[fields[5]]
    qlen, qs, qe = map(int, fields[1:4])
    tlen, ts, te, nmatch, block, mapq = map(int, fields[6:12])
    if (qlen != query["length"] or tlen != target["length"]
            or not 0 <= qs < qe <= qlen or not 0 <= ts < te <= tlen
            or fields[4] not in ("+", "-") or not 0 <= mapq <= 255
            or not 0 <= nmatch <= block or block <= 0):
        raise ValueError("PAF names/lengths/coordinates/metrics inconsistent with window bins")
    tags = {}
    for field in fields[12:]:
        key, kind, value = field.split(":", 2)
        if key in tags:
            raise ValueError("Duplicate PAF tag")
        tags[key] = (kind, value)
    if any(key not in tags or tags[key][0] != kind for key, kind in (("cg", "Z"), ("cs", "Z"), ("AS", "i"))):
        raise ValueError("PAF lacks CIGAR/cs/alignment-score evidence")
    matches, aligned, unknown, cg = _evidence(tags["cg"][1], tags["cs"][1], target.get("_sequence"), ts)
    if qe - qs != cg["="] + cg["X"] + cg["I"] or te - ts != cg["="] + cg["X"] + cg["D"]:
        raise ValueError("CIGAR does not consume PAF spans")
    # Some minimap2 versions exclude ambiguous bases from PAF column 11;
    # use explicit CIGAR/cs columns as denominator, never the approximate PAF ratio.
    cell = {"i": target["index"], "j": query["index"], "identity": 100.0 * matches / aligned,
            "alignedBp": aligned, "matchedBp": matches, "unknownAlignedBp": unknown,
            "mapq": mapq, "strand": fields[4], "queryCoverage": (qe - qs) / qlen,
            "targetCoverage": (te - ts) / tlen, "querySpan": [qs, qe], "targetSpan": [ts, te],
            "queryGenomicSpan": [query["start"] + qs, query["start"] + qe],
            "targetGenomicSpan": [target["start"] + ts, target["start"] + te],
            "alignmentScore": int(tags["AS"][1]), "pafLine": line_number,
            "pafType": tags.get("tp", ("A", "unknown"))[1], "status": "aligned"}
    return (target["rowId"], query["rowId"]), cell


def _rank(cell):
    return (cell["alignmentScore"], cell["matchedBp"], cell["alignedBp"],
            -1 if cell["mapq"] == 255 else cell["mapq"], cell["identity"],
            cell["strand"], tuple(cell["targetSpan"]), tuple(cell["querySpan"]))


def _reduce(paf, chunks, requested):
    selected = {pair: {} for pair in requested}
    records = Counter()
    with paf.open(encoding="ascii") as handle:
        for number, line in enumerate(handle, 1):
            if number > LIMITS["maxPafRecords"]:
                raise RuntimeError("PAF exceeds maxPafRecords")
            try:
                pair, cell = _parse_record(line, chunks, number)
            except (ValueError, KeyError) as exc:
                raise ValueError("Invalid PAF line {}: {}".format(number, exc)) from exc
            records["all"] += 1
            if pair not in selected:
                continue
            records["requested"] += 1
            key = (cell["i"], cell["j"])
            previous = selected[pair].get(key)
            count = 1 if previous is None else previous["placementCount"] + 1
            if previous is None or _rank(cell) > _rank(previous):
                selected[pair][key] = cell
            selected[pair][key]["placementCount"] = count
    return selected, dict(records)


def run_matrices(manifest_path, output_dir, window=5000, threads=2, minimap2="minimap2"):
    """Run bounded all-window alignments; return a JSON-serializable matrix list.

    The output directory must be new or empty. No input files are modified.
    Failures raise ValueError/OSError/RuntimeError rather than returning no_match.
    Limits are fixed and recorded in run.json; reduce windows/rows if exceeded.
    ``threads`` is 1..4 mapping workers (minimap2 may also use an I/O thread).
    Output includes matrices.json, run.json, raw.paf, stderr, bins, index and FASTA.
    """
    _integer(window, "window", 1, LIMITS["maxWindowBp"])
    _integer(threads, "threads", 1, LIMITS["maxThreads"])
    manifest_path = Path(manifest_path).resolve()
    rows, requested, original, manifest_sha = _load_manifest(manifest_path, window)
    output = Path(output_dir).resolve()
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        raise FileExistsError("Output directory must be new or empty: " + str(output))
    params = {"window": window, "threads": threads, "mm_f": 30000, "mm_s": 1000,
              "minimapOptions": MM_OPTIONS, "limits": dict(LIMITS),
              "identityUnits": "percent", "coverageUnits": "fraction",
              "coordinates": "0-based half-open; bin-local spans and forward genomic spans",
              "axes": "i=upper target bin; j=lower query bin",
              "selection": "maximum AS, matchedBp, alignedBp, mapq, identity; deterministic ties",
              "identityDefinition": "100 * canonical matches / (= + X + I + D) in one best local record",
              "unknownPolicy": "Ambiguous aligned bases stay in denominator, never count as matches",
              "multiPlacementPolicy": "-P retains chains; placementCount counts records per cell, not independent loci",
              "absencePolicy": "missing if either bin has zero called bases; otherwise no_match, not 0%",
              "limitations": ["Local aligned portions only; inspect both coverage fractions",
                              "Heuristic and threshold-limited, including short final bins",
                              "MAPQ may be uninformative with -P; no uniqueness claim",
                              "No forced diagonal, symmetry, projection, or imputed identity",
                              "Independent implementation, not exact StainedGlass equivalence"]}
    audit = {"status": "running", "method": METHOD, "parameters": params,
             "startedUtc": datetime.now(timezone.utc).isoformat(),
             "implementation": {"path": str(Path(__file__).resolve()), "sha256": _sha(__file__)},
             "manifest": {"path": str(manifest_path), "sha256": manifest_sha},
             "references": REFERENCES, "commands": [],
             "rows": [{k: v for k, v in row.items() if k != "sequence"} for row in rows]}
    _json(output / "input_manifest.json", original)
    _json(output / "run.json", audit)
    try:
        executable = shutil.which(str(minimap2))
        if executable is None:
            raise FileNotFoundError("minimap2 executable not found: " + str(minimap2))
        executable = str(Path(executable).resolve())
        audit["executable"] = {"path": executable, "sha256": _sha(executable)}
        _run([executable, "--version"], output / "version.txt", output / "version.stderr", audit, output)
        audit["executable"]["version"] = (output / "version.txt").read_text().strip()
        if not re.fullmatch(r"[0-9]+\.[0-9]+(?:-r[0-9]+)?[^\r\n]*", audit["executable"]["version"]):
            raise RuntimeError("Executable did not report a minimap2 version")
        chunks, bins = _make_chunks(rows, window, output)
        fasta, index, paf = (output / name for name in ("windows.fa", "windows.mmi", "raw.paf"))
        _run([executable, *MM_OPTIONS, "-t", str(threads), "-I", "20m", "-d", str(index), str(fasta)],
             output / "index.stdout", output / "index.stderr", audit, output)
        if not index.is_file() or index.stat().st_size == 0:
            raise RuntimeError("minimap2 did not produce a nonempty union index")
        _run([executable, *MM_OPTIONS, "-t", str(threads), "-c", "--eqx", "--cs=short", str(index), str(fasta)],
             paf, output / "alignment.stderr", audit, output)
        selected, counts = _reduce(paf, chunks, requested)
        by_id = {r["id"]: r for r in rows}
        matrices = []
        for number, (upper, lower) in enumerate(requested):
            a, b = by_id[upper], by_id[lower]
            cells = [selected[upper, lower][key] for key in sorted(selected[upper, lower])]
            missing_upper = [v["index"] for v in bins[upper] if not v["calledBp"]]
            missing_lower = [v["index"] for v in bins[lower] if not v["calledBp"]]
            missing_count = (len(missing_upper) * len(bins[lower])
                             + len(missing_lower) * (len(bins[upper]) - len(missing_upper)))
            if any(c["i"] in missing_upper or c["j"] in missing_lower for c in cells):
                raise ValueError("Backend emitted alignment for an all-ambiguous bin")
            matrices.append({"id": "similarity:{:04d}".format(number),
                             "title": "{} {} vs {} {}".format(a["species"], upper, b["species"], lower),
                             "upperId": upper, "lowerId": lower,
                             "upperWindow": [a["start"], a["end"]], "lowerWindow": [b["start"], b["end"]],
                             "binSize": window, "shape": [len(bins[upper]), len(bins[lower])], "cells": cells,
                             "method": METHOD, "parameters": params,
                             "source": {"runManifest": str(output / "run.json"), "rawPaf": str(paf),
                                        "upperChrom": a["chrom"], "lowerChrom": b["chrom"],
                                        "upperSpecies": a["species"], "lowerSpecies": b["species"],
                                        "upper": a["fasta"], "lower": b["fasta"], "references": REFERENCES},
                             "status": "complete", "absentCellStatus": "no_match",
                             "missingBins": {"upper": missing_upper, "lower": missing_lower,
                                             "reason": "no_called_bases"},
                             "counts": {"aligned": len(cells), "missing": missing_count,
                                        "noMatch": len(bins[upper]) * len(bins[lower]) - missing_count - len(cells)}})
        pending = output / "matrices.pending.json"
        _json(pending, matrices)
        audit.update(status="complete", pafRecords=counts, matrixCount=len(matrices),
                     finishedUtc=datetime.now(timezone.utc).isoformat())
        audit["artifacts"] = {("matrices.json" if p == pending else p.name):
                              {"sha256": _sha(p), "bytes": p.stat().st_size}
                              for p in output.iterdir() if p.is_file() and p.name != "run.json"}
        _json(output / "run.json", audit)
        pending.replace(output / "matrices.json")
        return matrices
    except BaseException as exc:
        audit.update(status="failed", error="{}: {}".format(type(exc).__name__, exc))
        _json(output / "run.json", audit)
        raise


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("manifest_path")
    parser.add_argument("output_dir")
    parser.add_argument("--window", type=int, default=5000)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--minimap2", default="minimap2")
    args = parser.parse_args(argv)
    try:
        matrices = run_matrices(**vars(args))
    except (ValueError, OSError, RuntimeError) as exc:
        parser.exit(1, "Similarity failed: {}\n".format(exc))
    print(json.dumps({"matrices": len(matrices), "output": str(Path(args.output_dir).resolve())}))


if __name__ == "__main__":
    main()
