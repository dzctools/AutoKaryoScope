"""Verified automatic minimap2 cache. Explicit --pafs bypasses this module."""
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from functools import lru_cache
from pathlib import Path

_SCHEMA = "autokys.minimap2.v1"


def _stamp(path):
    s = path.stat()
    return s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_ctime_ns


@lru_cache(maxsize=32)
def _digest(path, stamp):
    # A worker may try three presets against the same two multi-GB FASTAs.
    digest = hashlib.sha256()
    with path.open("rb") as src:
        for chunk in iter(lambda: src.read(1024 * 1024), b""):
            digest.update(chunk)
    if _stamp(path) != stamp:
        raise RuntimeError(f"File changed while computing SHA-256: {path}")
    return digest.hexdigest()


def _read_metadata(path, sidecar):
    if not path.is_file() or not sidecar.is_file():
        return None
    try:
        meta = json.loads(sidecar.read_text(encoding="utf-8"))
    except (ValueError, OSError):
        return None
    if (isinstance(meta, dict) and meta.get("schema") == _SCHEMA
            and isinstance(meta.get("key"), dict)
            and meta.get("paf_sha256") == _digest(path, _stamp(path))):
        return meta
    return None


def run_minimap2(target_fa, query_fa, paf_out, minimap2="minimap2",
                 threads=16, preset="asm5", force=False, *,
                 target_lengths=None, query_lengths=None, audit=None):
    """Publish a validated PAF and bind it to both input files and mapper settings."""
    from .paf import iter_paf_records, paf_role_matches

    path = Path(paf_out)
    sidecar = Path(str(path) + ".cache.json")
    if (target_lengths is None) != (query_lengths is None):
        raise ValueError("Supply both target_lengths and query_lengths")
    if target_lengths is None:
        from .fasta import read_fasta_records
        target_lengths, query_lengths = (
            {r["seq_id"]: r["length"] for r in read_fasta_records(fa)}
            for fa in (target_fa, query_fa)
        )
    exe = shutil.which(str(minimap2))
    if not exe:
        raise RuntimeError(f"Cannot find minimap2: {minimap2}. "
                           "Load minimap2 into PATH or provide existing PAFs with --pafs.")
    mapper = Path(exe).absolute()
    target, query = Path(target_fa).absolute(), Path(query_fa).absolute()
    inputs = (mapper, target, query)
    if any(f.is_symlink() or (f.exists() and not f.is_file()) or f.absolute() in inputs
           for f in (path, sidecar)):
        raise ValueError(f"Unsafe minimap2 cache destination: {path}")
    old = _read_metadata(path, sidecar)
    conflict = old is None and (path.exists() or sidecar.exists())
    if conflict and not force:
        raise FileExistsError(f"Unverified PAF cache at {path}. Choose a new prefix or output directory, "
                              "provide a trusted PAF with --pafs, or use --force to back up and regenerate.")
    stamps = [_stamp(p) for p in inputs]
    version = subprocess.check_output([str(mapper), "--version"], text=True, timeout=30).strip()
    if not version:
        raise RuntimeError(f"Cannot verify minimap2 version: {mapper}")
    command = [str(mapper), "-x", preset, "--secondary=no", "--cs", "-c", "--eqx",
               "-t", str(threads), str(target), str(query)]
    key = dict(command=command, version=version,
               **{role + "_sha256": _digest(p, s)
                  for role, p, s in zip(("mapper", "target", "query"), inputs, stamps)})

    def check_inputs():
        if [_stamp(p) for p in inputs] != stamps:
            raise RuntimeError("Mapper or FASTA input changed during minimap2 processing")

    check_inputs()
    if audit is not None:
        audit.update(metadata=str(sidecar), key=key)
    if old and old["key"] == key and not force:
        print(f"[reuse] verified PAF: {path}", file=sys.stderr)
        if audit is not None:
            audit.update(status="reused", paf_sha256=old["paf_sha256"])
        return

    print("[run]", " ".join(command), ">", path, file=sys.stderr)
    with tempfile.TemporaryDirectory(dir=path.parent, prefix=".minimap2-") as tmp:
        staged = Path(tmp) / path.name
        meta = Path(tmp) / sidecar.name
        with staged.open("wb") as out:
            subprocess.run(command, stdout=out, check=True)
        check_inputs()
        # Zero records can be a legitimate result of one preset. Invalid rows or
        # swapped genome roles must never become a trusted cache entry.
        for lineno, row in iter_paf_records(staged):
            if not paf_role_matches(row, target_lengths, query_lengths)[0]:
                raise ValueError(f"minimap2 PAF {path}:{lineno}: target/query mismatch with FASTAs")
        digest = _digest(staged, _stamp(staged))
        meta.write_text(json.dumps(dict(schema=_SCHEMA, key=key, paf_sha256=digest),
                                   indent=2) + "\n", encoding="utf-8")
        if conflict:
            backup = Path(tempfile.mkdtemp(dir=path.parent, prefix=".unverified-paf-"))
            for f in (path, sidecar):
                if f.exists():
                    f.rename(backup / f.name)
            print(f"[backup] unverified PAF files: {backup}", file=sys.stderr)
            if audit is not None:
                audit["backup"] = str(backup)
        # If interrupted between replacements the old digest cannot validate
        # a different PAF, so the next invocation fails closed.
        staged.replace(path)
        meta.replace(sidecar)
        if audit is not None:
            audit.update(status="generated", paf_sha256=digest)
