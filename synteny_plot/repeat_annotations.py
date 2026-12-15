"""Detailed repeat imports, independent of the legacy annotation_inputs API.

All feature intervals are 0-based, half-open. Missing names/classes/families
are ``unknown``; a name, consensus, or period never implies a satellite family.
Recorded values such as ``Unspecified`` are retained, not reclassified.

API:
* iter_repeat_features(path, source=None, errors='raise'): streaming .out,
  .gff/.gff3, .dat, or .bed reader (also .gz). Each dict has chr/start/end,
  name/type/family/strand, source, source_file, source_path, line, and format.
  ``type`` is an explicit repeat class or informative GFF feature type, not
  the caller name. Optional period/copies/consensus are never estimated.
  ``source`` defaults to the basename and can be overridden per import.
  errors='warn' emits path:line diagnostics and skips malformed records.
* normalise_chunk_feature(feature, lengths): return a new native-coordinate
  dict, or None for an unknown chromosome; bounds match repeat_runs.
* summarize_repeats(features, start, end, group_by=('type','family','name')):
  return sorted dicts grouped by source AND chromosome AND the requested
  labels, with union bp, overlapping-record count, and bp/(end-start).
  Filter to the desired chromosome before calling for a single-locus view.
  Groups overlap: their fractions are NOT exclusive composition or additive.
* iter_quartet_details(path, source=None, errors='raise'): one candidate dict
  with nested ``subrepeats`` per header. Only the candidate has coordinates;
  subTR rows report coverage, not mapped hits. They cannot be summarized as
  genomic repeat intervals. Memory is bounded by one candidate's details.

BED uses standard BED3-12 coordinates/name/strand (not custom positional
class columns). Explicit trailing key=value attributes may supply type,
class, family, period, copies, or consensus. GFF2 and GFF3 attributes are
retained as ``attributes``. GFF FASTA tails are not parsed as features.

Format references (Quartet writer verified against v1.3.1):
https://github.com/aaranyue/quarTeT/blob/main/quartet/centrominer.py
https://github.com/Dfam-consortium/RepeatMasker/blob/master/util/rmOutToGFF3.pl
https://tandem.bu.edu/trf/definitions
"""

import gzip
import math
import re
import shlex
import warnings
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote


UNKNOWN = "unknown"
_CHUNK = re.compile(r"(.+)_chunk\d+_(\d+)_(\d+)")
_GENERIC_TYPES = {".", "repeat", "repeat_region", "similarity", "dispersed_repeat",
                  "match", "nucleotide_match"}


def _text(path):
    return (gzip.open if path.suffix.lower() == ".gz" else open)(
        path, "rt", encoding="utf-8-sig")


def _label(value):
    return UNKNOWN if value is None or str(value).strip() in {"", "."} else str(value).strip()


def _integer(value, field):
    if isinstance(value, bool) or not re.fullmatch(r"[+-]?\d+", str(value)):
        raise ValueError(f"{field} must be an integer, got {value!r}")
    return int(value)


def _number(value, field, minimum=0, maximum=None):
    try:
        number = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{field} must be numeric, got {value!r}") from exc
    if not math.isfinite(number) or number < minimum or (maximum is not None and number > maximum):
        raise ValueError(f"invalid {field}: {value!r}")
    return number


def _strand(value):
    if value == "C":
        return "-"
    if value == "?":
        return "."
    if value not in {"+", "-", "."}:
        raise ValueError(f"invalid strand: {value!r}")
    return value


def _span(chrom, start, end):
    if not chrom or chrom == "." or not 0 <= start < end:
        raise ValueError(f"invalid interval {chrom}:{start}-{end}; require 0 <= start < end")


def _feature(chrom, start, end, one_based=False, strand="."):
    start = _integer(start, "start") - int(one_based)
    end = _integer(end, "end")
    _span(chrom, start, end)
    return dict(chr=chrom, start=start, end=end, name=UNKNOWN, type=UNKNOWN,
                family=UNKNOWN, strand=_strand(strand))


def _provenance(path, line, source, fmt):
    return dict(source=path.name if source is None else source,
                source_file=path.name, source_path=str(path), line=line, format=fmt)


def _error(path, line, exc, errors):
    message = f"{path}:{line}: {exc}"
    if errors == "raise":
        raise ValueError(message) from exc
    # An explicit warning without a persistent registry stays bounded even if
    # millions of distinct malformed rows are skipped by a bulk import.
    warnings.warn_explicit(message, RuntimeWarning, str(path), line)


def _check_errors(errors):
    if errors not in {"raise", "warn"}:
        raise ValueError("errors must be 'raise' or 'warn'")


def _classification(feature, value, family=None):
    value = _label(value)
    repeat_type, sep, repeat_family = value.partition("/")
    feature["type"] = _label(repeat_type)
    feature["family"] = _label(family if family is not None else repeat_family if sep else None)
    if value != UNKNOWN:
        feature["classification"] = value


def _attributes(text):
    # GFF3 escapes delimiters; GFF2 may quote delimiters inside attribute values.
    if '"' in text:
        lexer = shlex.shlex(text, posix=True, punctuation_chars=";")
        lexer.whitespace = ";"
        lexer.whitespace_split = True
        lexer.commenters = ""
        parts = list(lexer)
    else:
        parts = text.split(";")
    attrs = {}
    for part in parts:
        part = part.strip()
        if not part or part == ".":
            continue
        match = re.fullmatch(r"([^=\s]+)(?:\s*=\s*|\s+)(.*)", part)
        if match is None:
            raise ValueError(f"malformed attribute: {part!r}")
        key, value = match.groups()
        key, value = key.strip(), value.strip()
        if not key or key in attrs:
            raise ValueError(f"empty or duplicate attribute: {key!r}")
        attrs[key] = value
    return attrs


def _metadata(feature, attrs):
    lookup = {re.sub(r"[_-]", "", key).lower(): value for key, value in attrs.items()}

    def get(*keys):
        return next((unquote(lookup[k]) for k in keys if k in lookup and lookup[k] not in {"", "."}), None)

    classification = get("class", "classification", "repeatclass", "repeattype", "rpttype", "type")
    family = get("family", "repeatfamily", "rptfamily")
    if classification is not None:
        _classification(feature, classification, family)
    elif family is not None:
        feature["family"] = _label(family)
    # A published category such as CenSat "mon/hor" is a literal label,
    # not a RepeatMasker class/family separator.
    if get("classliteral") is not None:
        feature["type"] = _label(get("classliteral"))
    target = lookup.get("target", "").split()
    target_name = unquote(target[0]).removeprefix("Motif:") if target else None
    feature["name"] = _label(get("name", "repeatname", "rptname") or target_name or get("id"))
    if get("id") is not None:
        feature["id"] = get("id")
    period = get("periodsize", "period", "periodlength")
    if period is not None:
        feature["period"] = _integer(period, "period")
        if feature["period"] <= 0:
            raise ValueError("period must be positive")
    copies = get("copynumber", "copies", "copynum")
    if copies is not None:
        feature["copies"] = _number(copies, "copies")
    consensus = get("consensus", "consensussequence", "repeatpattern")
    if consensus is not None:
        feature["consensus"] = consensus
    feature["attributes"] = {key: unquote(value) for key, value in attrs.items()}


def _repeatmasker(fields):
    if len(fields) < 14:
        raise ValueError("expected at least 14 RepeatMasker .out fields (ID is optional)")
    f = _feature(fields[4], fields[5], fields[6], True, fields[8])
    f["name"] = _label(fields[9])
    _classification(f, fields[10])
    f["score"] = _number(fields[0], "score")
    for key, value in zip(("percent_divergence", "percent_deletions", "percent_insertions"), fields[1:4]):
        f[key] = _number(value, key, maximum=100)
    f["repeat_coordinates"] = fields[11:14]
    extra = fields[14:]
    if extra and extra[0] != "*":
        f["id"] = extra.pop(0)
    f["overlap_flag"] = "*" in extra
    if any(value != "*" for value in extra):
        raise ValueError("unexpected fields after RepeatMasker ID")
    return f


def _gff(line):
    fields = line.rstrip("\r\n").split("\t")
    if len(fields) != 9:
        raise ValueError("expected 9 tab-separated GFF fields")
    f = _feature(unquote(fields[0]), fields[3], fields[4], True, fields[6])
    f.update(provider=fields[1], feature_type=fields[2])
    if fields[2].lower() not in _GENERIC_TYPES:
        f["type"] = _label(fields[2])
    _metadata(f, _attributes(fields[8]))
    if fields[5] != ".":
        f["score"] = _number(fields[5], "score", minimum=-math.inf)
    return f


def _trf(fields, chrom):
    if chrom is None:
        raise ValueError("TRF data row before Sequence: or @ header")
    if len(fields) < 15:
        raise ValueError("expected at least 15 TRF .dat fields")
    f = _feature(chrom, fields[0], fields[1], True)
    f.update(type="TandemRepeat", period=_integer(fields[2], "period"),
             copies=_number(fields[3], "copies"),
             consensus_size=_integer(fields[4], "consensus_size"), consensus=fields[13])
    if f["period"] <= 0 or f["consensus_size"] <= 0:
        raise ValueError("period and consensus_size must be positive")
    f["percent_matches"] = _number(fields[5], "percent_matches", maximum=100)
    f["percent_indels"] = _number(fields[6], "percent_indels", maximum=100)
    f["score"] = _number(fields[7], "score")
    f["base_percentages"] = [_number(v, "base percentage", maximum=100) for v in fields[8:12]]
    f["entropy"] = _number(fields[12], "entropy")
    # Do not retain the potentially megabase-sized repeat sequence or flanks.
    return f


def _bed(line):
    fields = line.rstrip("\r\n").split("\t") if "\t" in line else line.split()
    if len(fields) < 3:
        raise ValueError("expected at least 3 BED fields")
    f = _feature(*fields[:3], strand=fields[5] if len(fields) > 5 else ".")
    if len(fields) > 3:
        f["name"] = _label(fields[3])
    attrs = ";".join(value for value in fields[6:] if "=" in value)
    if attrs:
        name = f["name"]
        _metadata(f, _attributes(attrs))
        if f["name"] == UNKNOWN:
            f["name"] = name
    return f


def iter_repeat_features(path, *, source=None, errors="raise"):
    """Yield detailed repeats lazily; warn mode skips bad rows without buffering."""
    _check_errors(errors)
    path = Path(path)
    suffix = Path(path.stem if path.suffix.lower() == ".gz" else path.name).suffix.lower()
    formats = {".out": "RepeatMasker.out", ".gff": "GFF", ".gff3": "GFF",
               ".dat": "TRF.dat", ".bed": "BED"}
    if suffix not in formats:
        raise ValueError(f"{path}: unsupported repeat format {suffix!r}")
    chrom = None
    with _text(path) as handle:
        for number, line in enumerate(handle, 1):
            stripped = line.strip()
            if suffix in {".gff", ".gff3"} and stripped.startswith("##FASTA"):
                break
            if not stripped or stripped.startswith(("#", "track ", "browser ")):
                continue
            try:
                if suffix == ".dat" and stripped.startswith(("Sequence:", "@")):
                    chrom = None  # A bad header must not reuse the previous sequence.
                    header = stripped[9:] if stripped.startswith("Sequence:") else stripped[1:]
                    if not header.split():
                        raise ValueError("empty TRF sequence header")
                    chrom = header.split()[0]
                    continue
                if suffix == ".out":
                    if stripped.startswith(("SW ", "score ", "There were no repetitive sequences")):
                        continue
                    feature = _repeatmasker(stripped.split())
                elif suffix == ".dat":
                    if stripped.startswith(("Tandem Repeats Finder", "Gary Benson", "Department of",
                                            "Program in Bioinformatics", "Mount Sinai School of Medicine",
                                            "Boston University", "Version ", "Copyright", "Parameters:")):
                        continue
                    feature = _trf(stripped.split(), chrom)
                elif suffix == ".bed":
                    feature = _bed(line)
                else:
                    feature = _gff(line)
                feature.update(_provenance(path, number, source, formats[suffix]))
            except ValueError as exc:
                _error(path, number, exc, errors)
                continue
            yield feature


def normalise_chunk_feature(feature, lengths):
    """Validate/map a repeat without modifying it; unknown sequences return None.

    Literal sequence names take priority over chunk interpretation. Chunk
    suffixes encode 1-based inclusive bounds. As in repeat_runs, end must be
    below 2**32. Unknown chromosomes are skipped before span validation.
    """
    seq = feature.get("chr")
    native, offset = seq if seq in lengths else None, 0
    size = lengths.get(seq, 0)
    match = _CHUNK.fullmatch(seq or "") if native is None else None
    context = f"{feature.get('source_path', feature.get('source', '<feature>'))}:{feature.get('line', '?')}"
    if match and match[1] in lengths:
        native, left, right = match[1], int(match[2]), int(match[3])
        if not 1 <= left <= right <= lengths[native]:
            raise ValueError(f"{context}: chunk {seq} would map outside {native}")
        offset, size = left - 1, right - left + 1
    if native is None:
        return None
    try:
        start, end = _integer(feature.get("start"), "start"), _integer(feature.get("end"), "end")
        if not 0 <= start < end <= size or end + offset >= 2**32:
            raise ValueError(f"invalid interval {seq}:{start}-{end} for length {size}")
    except ValueError as exc:
        raise ValueError(f"{context}: {exc}") from exc
    result = dict(feature, chr=native, start=start + offset, end=end + offset)
    if native != seq:
        result.update(input_chr=seq, input_start=start, input_end=end)
    return result


def summarize_repeats(features, start, end, *, group_by=("type", "family", "name")):
    """Union clipped intervals per group; counts include duplicate input rows.

    source and chr are mandatory grouping keys; group_by=() gives independent
    per-source unions. Only overlapping intervals are stored. Do not sum the
    output rows for an exclusive total, even when only one source is present.
    """
    start, end = _integer(start, "start"), _integer(end, "end")
    _span("window", start, end)
    group_by = tuple(group_by)
    if len(set(group_by)) != len(group_by) or any(k not in {"type", "family", "name"} for k in group_by):
        raise ValueError("group_by must contain distinct type/family/name keys")
    keys = ("source", "chr") + group_by
    groups = defaultdict(list)
    files = defaultdict(set)
    for f in features:
        if f.get("record_kind") == "quartet_candidate":
            raise ValueError("Quartet candidate spans are not repeat intervals")
        a, b = _integer(f.get("start"), "feature start"), _integer(f.get("end"), "feature end")
        _span(f.get("chr"), a, b)
        a, b = max(a, start), min(b, end)
        if a >= b:
            continue
        group = tuple(_label(f.get(key)) for key in keys)
        groups[group].append((a, b))
        if f.get("source_file"):
            files[group].add(f["source_file"])
    rows = []
    for group, intervals in sorted(groups.items()):
        bp, right = 0, start
        for a, b in sorted(intervals):
            bp += max(0, b - max(a, right))
            right = max(right, b)
        rows.append(dict(zip(keys, group), bp=bp, count=len(intervals),
                         fraction=bp / (end - start), source_files=sorted(files[group])))
    return rows


def _percent(value):
    if not value.endswith("%"):
        raise ValueError(f"expected percentage ending in '%', got {value!r}")
    return _number(value[:-1], "coverage percentage", maximum=100) / 100


def iter_quartet_details(path, *, source=None, errors="raise"):
    """Yield candidates with subrepeats, never inventing subTR hit coordinates.

    Candidate tr_bp/tr_fraction and nested bp/fraction use the recorded union
    lengths and candidate span. reported_fraction preserves the rounded input
    percentage. SubTR groups can overlap and must not be added together.
    """
    _check_errors(errors)
    path, candidate, rank = Path(path), None, 0
    with _text(path) as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            nested = line.startswith(("\t", " "))
            if not nested:
                if candidate is not None:
                    yield candidate
                candidate = None
            try:
                fields = line.split()
                provenance = _provenance(path, number, source, "Quartet.candidate")
                if nested:
                    if candidate is None:
                        raise ValueError("subTR row without a valid candidate header")
                    if len(fields) != 5:
                        raise ValueError("expected 5 subTR fields: name period bp coverage consensus")
                    period, bp = _integer(fields[1], "period"), _integer(fields[2], "subTR bp")
                    length = candidate["end"] - candidate["start"]
                    if period <= 0 or not 0 <= bp <= candidate["tr_bp"]:
                        raise ValueError("invalid subTR period or bp outside candidate TR coverage")
                    detail = dict(name=fields[0], type="TandemRepeat", family=UNKNOWN, strand=".",
                                  period=period, bp=bp, fraction=bp / length,
                                  reported_fraction=_percent(fields[3]), consensus=fields[4],
                                  raw_fields=fields, **provenance)
                    candidate["subrepeats"].append(detail)
                else:
                    if len(fields) != 6:
                        raise ValueError("expected 6 Quartet candidate header fields")
                    f = _feature(fields[0], fields[1], fields[2], True)
                    length = f["end"] - f["start"]
                    bp = _integer(fields[4], "TR bp")
                    if _integer(fields[3], "candidate length") != length or not 0 <= bp <= length:
                        raise ValueError("candidate length or TR bp inconsistent with inclusive coordinates")
                    reported_fraction = _percent(fields[5])
                    rank += 1
                    f.update(name=f"Candidate {rank}", type="centromere_candidate",
                             record_kind="quartet_candidate", tr_bp=bp, tr_fraction=bp / length,
                             reported_fraction=reported_fraction, subrepeats=[], raw_fields=fields,
                             **provenance)
                    candidate = f
            except ValueError as exc:
                _error(path, number, exc, errors)
        if candidate is not None:
            yield candidate
