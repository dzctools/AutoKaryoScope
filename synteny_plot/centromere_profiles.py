"""Sequence composition for the exact native interval underlying each overview marker."""
import hashlib
import math
from collections import defaultdict
from pathlib import Path
import shutil
import subprocess

from .centromeres import _species_key
from .fasta import is_fasta_input
from .utils import open_maybe_gzip


_BASES = b"ACGT"
_CODES = bytes(_BASES.index(i) if i in _BASES else 255 for i in range(256))


def _canonical(i):
    rev = 0
    for _ in range(4):
        rev = (rev << 2) | (3 - (i & 3))
        i >>= 2
    return rev


_CANON = [min(i, _canonical(i)) for i in range(256)]


def _spectrum(seq):
    counts = [0] * 256
    code = run = 0
    for nt in seq.translate(_CODES):
        if nt == 255:
            code = run = 0
            continue
        code = ((code << 2) | nt) & 255
        run = min(4, run + 1)
        if run == 4:
            counts[_CANON[code]] += 1
    return counts


def profile(sequence, *, with_similarity=True):
    seq = sequence.upper()
    if not seq:
        raise ValueError("Empty centromere sequence")
    # Optional acceleration; the CLI also works with the Python standard library.
    try:
        import numpy as np
    except ImportError:
        np = None
    bins = min(32, max(1, len(seq) // 4))
    bases, spectra = [], []
    for i in range(bins):
        part = seq[i*len(seq)//bins:(i+1)*len(seq)//bins]
        counts = [part.count(base) for base in _BASES]
        bases.append(counts + [len(part)-sum(counts)])
        if not with_similarity:
            continue
        if np is None or len(part) < 4:
            spectra.append(_spectrum(part))
        else:
            x = np.frombuffer(part.translate(_CODES), dtype=np.uint8)
            valid = (x[:-3] | x[1:-2] | x[2:-1] | x[3:]) < 4
            code = (x[:-3]<<6) | (x[1:-2]<<4) | (x[2:-1]<<2) | x[3:]
            spectra.append(np.bincount(np.asarray(_CANON)[code[valid]], minlength=256).tolist())
    if not with_similarity:
        return dict(bases=bases, sequenceSha256=hashlib.sha256(seq).hexdigest())
    norms = [math.sqrt(sum(v*v for v in row)) for row in spectra]
    # Store the lower triangle. A bin without a canonical 4-mer has no similarity value.
    similarity = []
    for i, row in enumerate(spectra):
        for j in range(i+1):
            similarity.append(min(1.0, round(sum(a*b for a,b in zip(row,spectra[j])) /
                             (norms[i]*norms[j]), 4)) if norms[i] and norms[j] else None)
    return dict(bases=bases, similarity=similarity, sequenceSha256=hashlib.sha256(seq).hexdigest())


def _stream_intervals(path, regions):
    by_chrom = defaultdict(list)
    for region in regions:
        by_chrom[region["chr"]].append(region)
    with open_maybe_gzip(path, "rb") as handle:
        pending, active = [], []
        for line in handle:
            if line.startswith(b">"):
                if pending or active:
                    raise ValueError(f"Interval exceeds record length in {path}")
                chrom = line[1:].split()[0].decode()
                pending = sorted(by_chrom.pop(chrom, []), key=lambda r:-r["start"])
                pos = 0
            elif pending or active:
                line = line.strip()
                end = pos + len(line)
                while pending and pending[-1]["start"] < end:
                    active.append((pending.pop(), bytearray()))
                remaining = []
                for region, buf in active:
                    buf.extend(line[max(0,region["start"]-pos):max(0,region["end"]-pos)])
                    if region["end"] <= end:
                        yield region, bytes(buf)
                    else:
                        remaining.append((region,buf))
                active = remaining
                pos = end
    if by_chrom or pending or active:
        raise ValueError(f"Missing or incomplete centromere interval in {path}")


def iter_native_sequences(regions, fasta_by_species):
    """Yield exact native intervals with their source FASTA and bases."""
    grouped = defaultdict(list)
    for region in regions:
        grouped[region["species"]].append(region)
    paths = {_species_key(name): path for name, path in fasta_by_species.items()}
    for species, group in grouped.items():
        path = paths.get(_species_key(species))
        if path is None or not is_fasta_input(path):
            continue
        if shutil.which("samtools") and Path(str(path)+".fai").is_file():
            for r in group:
                locus = f"{r['chr']}:{r['start']+1}-{r['end']}"
                data = subprocess.check_output(["samtools","faidx",str(path),locus]).splitlines()
                if not data or data[0] != (">"+locus).encode():
                    raise ValueError(f"FASTA header mismatch for {species}/{locus}")
                seq = b"".join(data[1:])
                if len(seq) != r["end"]-r["start"]:
                    raise ValueError(f"Incomplete sequence for {species}/{locus}")
                yield r, path, seq
        else:
            for region, seq in _stream_intervals(path, group):
                yield region, path, seq


def attach_profiles(regions, fasta_by_species, *, with_similarity=True):
    for region, _, sequence in iter_native_sequences(regions, fasta_by_species):
        region["sequenceProfile"] = profile(sequence, with_similarity=with_similarity)


def restore_profiles(regions, saved):
    """Join cached sequence measurements by assembly and exact native coordinates."""
    def key(region):
        return tuple(region[k] for k in ("species", "chr", "start", "end"))
    profiles = {key(r): r["sequenceProfile"] for r in saved}
    for r in regions:
        p = profiles[key(r)]
        n = len(p["bases"])
        if not n or sum(map(sum,p["bases"])) != r["end"]-r["start"] or len(p["similarity"]) != n*(n+1)//2:
            raise ValueError(f"Invalid sequence profile for {key(r)}")
        r["sequenceProfile"] = p
