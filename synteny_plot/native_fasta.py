"""Use run-local indexes so a sibling .fai cannot select the wrong sequence."""
from contextlib import contextmanager
from pathlib import Path
import subprocess
import tempfile


@contextmanager
def fresh_indexes(paths, samtools, directory=None):
    """Build once per distinct input, before any parallel window extraction."""
    with tempfile.TemporaryDirectory(prefix="autokys-faidx-", dir=directory) as tmp:
        indexes = {}
        for path in paths:
            path = Path(path).resolve()
            if path in indexes:
                continue
            local = Path(tmp) / (str(len(indexes)) + ".fa" + (".gz" if path.suffix.lower() == ".gz" else ""))
            local.symlink_to(path)
            result = subprocess.run([samtools, "faidx", str(local)], stderr=subprocess.PIPE,
                                    text=True, errors="replace")
            if result.returncode or not Path(str(local) + ".fai").is_file() or "duplicate" in result.stderr.lower():
                raise ValueError(f"Cannot build an unambiguous temporary FASTA index for {path}: "
                                 f"{result.stderr.strip()}")
            indexes[path] = local
        yield indexes


def indexed_window(path, chrom, start, end, samtools, indexes=None):
    path = Path(path).resolve()
    if indexes is None:
        with fresh_indexes([path], samtools) as temporary:
            return indexed_window(path, chrom, start, end, samtools, temporary)
    locus = f"{chrom}:{start+1}-{end}"
    data = subprocess.check_output([samtools, "faidx", str(indexes[path]), locus]).splitlines()
    if not data or data[0] != (">" + locus).encode():
        raise ValueError(f"FASTA header mismatch for {path}/{locus}")
    sequence = b"".join(data[1:])
    if len(sequence) != end - start:
        raise ValueError(f"Incomplete sequence for {path}/{locus}")
    return sequence
