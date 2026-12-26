"""Shared checks for external call files, independent of coordinate conventions."""

import hashlib
import re


def fingerprint(path):
    """Digest the source bytes, including compression, for local provenance."""
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def check_header(columns):
    if columns[:8] != ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]:
        raise ValueError("invalid VCF header")
    if len(columns) > 8 and (columns[8] != "FORMAT" or not all(columns[9:])
                             or len(columns[9:]) != len(set(columns[9:]))):
        raise ValueError("invalid FORMAT or duplicate/empty VCF sample name")


def coordinate(value, label):
    if type(value) is int or (isinstance(value, str) and re.fullmatch("[0-9]+", value)):
        return int(value)
    raise ValueError(f"{label} must be an integer")


def _vcf_fields(filt, info):
    """Reject contradictory filter states and ambiguous INFO keys before using coordinates."""
    codes = filt.split(";")
    if (any(not x or x == "0" or any(c.isspace() for c in x) for x in codes)
            or len(codes) != len(set(codes))
            or len(codes) > 1 and {"PASS", "."}.intersection(codes)):
        raise ValueError("invalid VCF FILTER: expected PASS, . or unique failed filter codes")
    tags = {}
    if info == ".":
        return tags
    for field in info.split(";"):
        key, has_value, value = field.partition("=")
        if not key or key == "." or any(c.isspace() for c in key):
            raise ValueError("empty or malformed VCF INFO key")
        if key in tags:
            raise ValueError(f"duplicate VCF INFO key {key}")
        if key == "IMPRECISE" and has_value:
            raise ValueError("INFO/IMPRECISE must be a flag without a value")
        if (has_value and not value) or (not has_value and key in {"END", "SVLEN", "SVTYPE"}):
            raise ValueError(f"missing VCF INFO/{key} value")
        tags[key] = value if has_value else True
    return tags
