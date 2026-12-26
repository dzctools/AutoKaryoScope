# -*- coding: utf-8 -*-
"""Sequence record parsing and chromosome/contig filtering."""

from contextlib import contextmanager
import gzip
import re
import zlib
from pathlib import Path

FASTA_SUFFIXES = {".fa", ".fasta", ".fna", ".fas"}


def _path_suffixes(path):
    name = Path(path).name.lower()
    if name.endswith(".gz"):
        name = name[:-3]
    return Path(name).suffixes


def is_fasta_input(path):
    suffixes = _path_suffixes(path)
    return bool(suffixes and suffixes[-1] in FASTA_SUFFIXES)


# Accept soft masks and gap symbols. Count supplied positions without
# silently stripping embedded spaces or numbering.
_BASES = re.compile(r"[A-Za-z.*?-]+")


@contextmanager
def _open(path):
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    try:
        with opener(path, "rt", encoding="utf-8") as src:
            yield src
    except (UnicodeDecodeError, gzip.BadGzipFile, EOFError, zlib.error) as exc:
        raise ValueError(f"{path}: unreadable or truncated sequence file: {exc}") from exc


def _check_records(records, path):
    if not records:
        raise ValueError(f"No sequence records found in {path}")
    seen = set()
    duplicates = set()
    for record in records:
        name = record["seq_id"]
        if name in seen:
            duplicates.add(name)
        seen.add(name)
    if duplicates:
        raise ValueError(f"Duplicated sequence IDs found in {path}: {sorted(duplicates)[:20]}")
    return records


def _name(value, path, line):
    if not value or value == "*" or not value.isprintable() or len(value.split()) != 1 or value.strip() != value:
        raise ValueError(f"{path}:{line}: invalid sequence ID {value!r}")
    return value


def _read_fasta_records(path):
    records = []
    header = 0
    with _open(path) as src:
        for line_no, raw in enumerate(src, 1):
            line = raw.rstrip("\r\n")
            if not line:
                continue
            if line.startswith(">"):
                if records and not records[-1]["length"]:
                    raise ValueError(f"{path}:{header}: empty sequence for {records[-1]['seq_id']}")
                header = line_no
                fields = line[1:].split(None, 1)
                name = _name(fields[0] if fields else "", path, line_no)
                records.append({"seq_id": name, "length": 0, "order": len(records)})
            elif not records:
                raise ValueError(f"{path}:{line_no}: sequence before first FASTA header")
            elif not _BASES.fullmatch(line):
                raise ValueError(f"{path}:{line_no}: invalid FASTA sequence line")
            else:
                records[-1]["length"] += len(line)
    if records and not records[-1]["length"]:
        raise ValueError(f"{path}:{header}: empty sequence for {records[-1]['seq_id']}")
    return _check_records(records, path)


def _size_comment(raw, fields):
    # Preserve prose comments and conventional headers, but never hide a
    # malformed tabular record just because its ID starts with '#'.
    if len(fields) == 1:
        return True
    if raw.lstrip().startswith("# "):
        # A literal '#' is also a valid ID in a space-delimited size table.
        return not ("\t" not in raw and fields[1].isascii() and fields[1].isdecimal())
    header = [field.lower() for field in fields]
    return (header[0] in {"#name", "#chrom", "#chr", "#chromosome", "#seq_id", "#seqid"}
            and header[1] in {"length", "size", "chromsize"}
            and header[2:] in ([], ["offset", "linebases", "linewidth"],
                               ["offset", "linebases", "linewidth", "qualoffset"]))


def _rows(path, *, bed=False):
    with _open(path) as src:
        for line_no, raw in enumerate(src, 1):
            if not raw.strip():
                continue
            # Preserve empty tab-separated fields so a missing coordinate
            # cannot shift the following column into its place.
            fields = raw.rstrip("\r\n").split("\t") if "\t" in raw else raw.split()
            if raw.lstrip().startswith("#") and (bed or _size_comment(raw, fields)):
                continue
            _name(fields[0], path, line_no)
            yield line_no, fields


def _uint(value, path, line_no):
    if not value.isascii() or not value.isdecimal():
        raise ValueError(f"{path}:{line_no}: expected a nonnegative integer, found {value!r}")
    return int(value)


def _read_fai_records(path):
    records = []
    width = None
    for line_no, fields in _rows(path):
        if len(fields) not in (2, 5, 6) or (width is not None and len(fields) != width):
            raise ValueError(f"{path}:{line_no}: expected a consistent two-column size table or FAI index")
        width = len(fields)
        length, *index = [_uint(v, path, line_no) for v in fields[1:]]
        if not length:
            raise ValueError(f"{path}:{line_no}: sequence length must be positive")
        if index:
            offset, bases, line_width, *quality = index
            if not bases or line_width < bases or (quality and quality[0] <= offset):
                raise ValueError(f"{path}:{line_no}: invalid FAI line dimensions or offsets")
        records.append({"seq_id": fields[0], "length": length, "order": len(records)})
    return _check_records(records, path)


def _read_bed_records(path):
    # PAF coordinates use a zero origin. Preserve first-appearance order.
    spans = {}
    for line_no, fields in _rows(path, bed=True):
        if len(fields) < 3:
            raise ValueError(f"{path}:{line_no}: expected BED chromosome, start and end")
        chrom = fields[0]
        start, end = [_uint(v, path, line_no) for v in fields[1:3]]
        if start >= end:
            raise ValueError(f"{path}:{line_no}: expected BED start < end")
        a, b = spans.get(chrom, (start, end))
        spans[chrom] = min(a, start), max(b, end)
    records = []
    for name, (start, end) in spans.items():
        if start != 0:
            raise ValueError(f"{path}: BED chromosome {name!r} must include a row starting at 0. "
                             "Provide complete chromosome sizes or convert BED and PAF to window-relative coordinates.")
        records.append({"seq_id": name, "length": end, "order": len(records)})
    return _check_records(records, path)


def read_fasta_records(genome_path):
    """Read FASTA, samtools .fai, two-column sizes or BED chromosome spans."""
    path = Path(genome_path)
    if not path.is_file():
        raise FileNotFoundError(f"Genome/record file not found: {path}")
    suffixes = _path_suffixes(path)
    suffix = suffixes[-1] if suffixes else ""
    if suffix in FASTA_SUFFIXES:
        return _read_fasta_records(path)
    if suffix in {".fai", ".sizes"}:
        return _read_fai_records(path)
    if suffix == ".bed":
        return _read_bed_records(path)

    # A generic two-column table may consist entirely of hash-prefixed IDs.
    # Prefer a non-comment BED row for detection when one is present.
    hash_sizes = False
    with _open(path) as src:
        for line in src:
            if not line.strip():
                continue
            if line.lstrip().startswith("#"):
                if len(line.split()) == 2:
                    hash_sizes = True
                continue
            if line.startswith(">"):
                return _read_fasta_records(path)
            if len(line.split()) >= 3:
                return _read_bed_records(path)
            return _read_fai_records(path)
    if hash_sizes:
        return _read_fai_records(path)
    raise ValueError(f"Cannot detect input format for {path}; use FASTA, .fai, or BED")


def filter_records_by_length(records, min_chr_len):
    return [r for r in records if r["length"] >= min_chr_len]


def auto_min_chr_len_for_records(records, floor=2_000_000, ratio=0.01):
    """
    Automatically choose a chromosome-like contig length threshold.

    Default rule:
      max(floor, longest_contig * ratio)

    This removes small contigs/scaffolds before PAF parsing and plotting.
    """
    if not records:
        return int(floor)
    longest = max(int(r["length"]) for r in records)
    return int(max(floor, longest * ratio))
