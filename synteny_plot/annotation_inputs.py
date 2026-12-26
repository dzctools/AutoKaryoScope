"""Import predictor candidates and repeat coordinates without running callers."""
import csv
import gzip
import re
from array import array
from collections import defaultdict
from pathlib import Path

TOOLS = {"easycen": ("EasyCen", "#ffd43b"), "quartet": ("Quartet CentroMiner", "#e77645"),
         "bed": ("BED candidates", "#2a9e88")}
REPEATS = (("known/repeatmasker", "RepeatMasker known", "#a45d30", "known.RepeatMasker"),
           ("known/trf", "TRF tandem repeats", "#25817a", "TRF"),
           ("denovo/repeatmasker", "RepeatMasker de novo", "#616fb1", "denovo.RepeatMasker"))


def _text(p):
    return (gzip.open if p.suffix == ".gz" else open)(p, "rt", encoding="utf-8-sig")


def candidate_files(tool, path, species, explicit=False):
    if path.is_file():
        return [path]
    if not path.is_dir():
        return []
    if tool == "easycen":
        for run in (path / "continuation" / species, path / "results" / species, path / species,
                    *((path,) if explicit else ())):
            for p in (run / "refined/optimized_centromeres.bed", run / "optimized_centromeres.bed",
                      run / f"{species}.centromeres.bed", run / "analysis_centromeres.bed",
                      run / "centromeres.bed"):
                if p.is_file():
                    return [p]
        return []
    run = path if explicit else path / species
    if tool == "quartet":
        return sorted({p for directory in (run, run / "Candidates")
                       for pattern in ("*.candidate", "*.candidate.gz") for p in directory.glob(pattern)})
    return [p for p in (run / f"{species}.bed", run / f"{species}.bed.gz") if p.is_file()][:1]


def read_candidates(tool, path, species):
    with _text(path) as handle:
        if tool == "easycen" and path.name.removesuffix(".gz").endswith(".tsv"):
            for row in csv.DictReader(handle, delimiter="\t"):
                if row["species"] == species:
                    yield row["sequence_id"], int(row["start_native"]), int(row["end_native"]), row.get("name", ""), ""
            return
        rank = 0
        for n, line in enumerate(handle, 1):
            if not line.strip() or line.lstrip().startswith(("#", "track ", "browser ")):
                continue
            if tool == "quartet" and line.startswith("\t"):
                continue  # Nested subTR monomer row, not a candidate interval.
            # A missing BED coordinate must not consume the next field.
            f = line.rstrip("\r\n").split("\t") if "\t" in line and tool != "quartet" else line.split()
            try:
                chrom, a, b = f[:3]
                if not chrom.strip() or not all(v.isascii() and v.isdecimal() for v in (a, b)):
                    raise ValueError("expected chromosome, start and end")
                start, end = int(a), int(b)
                if tool == "quartet":
                    if len(f) < 6 or int(f[3]) != end-start+1 or start < 1:
                        raise ValueError("expected a CentroMiner candidate row with inclusive coordinates")
                    rank += 1
                    start -= 1
                    yield chrom, start, end, f"Candidate {rank}", f"TR coverage {f[5]}"
                else:
                    yield chrom, start, end, f[3] if len(f) > 3 else "", ""
            except (IndexError, ValueError) as exc:
                raise ValueError(f"{path}:{n}: {exc}") from exc


def repeat_path(root, species, sub, stem):
    directory = root / species / sub
    suffixes = (".gff", ".gff3", ".dat") if stem == "TRF" else (".out", ".gff", ".gff3")
    for ext in suffixes:
        for suffix in (ext, ext + ".gz"):
            path = directory / (f"{species}.{stem}" + suffix)
            if path.is_file():
                return path
    return None


def iter_repeats(path):
    ext = Path(path.name.removesuffix(".gz")).suffix
    chrom = None
    with _text(path) as handle:
        for line in handle:
            if ext in (".gff", ".gff3"):
                if line.startswith("##FASTA"):
                    break
                if not line.strip() or line.startswith("#"):
                    continue
                f = line.split("\t", 5)
                if len(f) < 5:
                    raise ValueError(f"Malformed GFF in {path}")
                yield f[0], int(f[3])-1, int(f[4])
            elif ext == ".out":
                f = line.split(None, 8)
                if f and f[0].isdigit():
                    if len(f) < 8:
                        raise ValueError(f"Malformed RepeatMasker row in {path}")
                    yield f[4], int(f[5])-1, int(f[6])
            elif ext == ".dat":
                if line.startswith("Sequence:"):
                    chrom = line.split()[1]
                elif re.match(r"^\s*\d+\s+\d+\s+\d+\s", line):
                    _, *rest = line.split(None, 3)
                    yield chrom, int(line.split(None, 1)[0])-1, int(rest[0])


def repeat_runs(path, lengths):
    packed = defaultdict(lambda: array("Q"))
    seen = skipped = 0
    aliases = {}
    for seq, a, b in iter_repeats(path):
        if seq not in aliases:
            native = seq if seq in lengths else None
            offset, size = 0, lengths.get(seq,0)
            m = re.fullmatch(r"(.+)_chunk\d+_(\d+)_(\d+)",seq or "") if native is None else None
            if m and m[1] in lengths:
                native, left, right = m[1], int(m[2]), int(m[3])
                if not 1 <= left <= right <= lengths[native]:
                    raise ValueError(f"{path}: chunk {seq} would map outside {native}")
                offset, size = left-1, right-left+1
            aliases[seq] = native,offset,size
        chrom,offset,size = aliases[seq]
        if chrom is None:
            skipped += 1
            continue
        if not 0 <= a < b <= size or b+offset >= 2**32:
            raise ValueError(f"{path}: invalid interval {seq}:{a}-{b} for length {size}")
        seen += 1
        packed[chrom].append(((a+offset) << 32) | (b+offset))
    runs = {}
    for chrom in list(packed):
        merged = []
        for x in sorted(packed.pop(chrom)):
            a, b = x >> 32, x & (2**32 - 1)
            if merged and a <= merged[-1][1]:
                if b > merged[-1][1]:
                    merged[-1] = (merged[-1][0], b)
            else:
                merged.append((a, b))
        runs[chrom] = merged
    return runs, seen, skipped


def coverage(runs, start, end, step):
    """Nonempty bins: native interval and unique covered bases."""
    lo, hi = 0, len(runs)
    while lo < hi:
        mid = (lo + hi)//2
        if runs[mid][1] <= start:
            lo = mid + 1
        else:
            hi = mid
    i = lo
    for a in range(start, end, step):
        b = min(end, a+step)
        bp = 0
        while i < len(runs) and runs[i][0] < b:
            p, q = runs[i]
            bp += min(q,b)-max(p,a)
            if q > b:
                break
            i += 1
        if bp:
            yield a, b, bp
