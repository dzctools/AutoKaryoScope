# -*- coding: utf-8 -*-
"""Minimap2 execution and PAF parsing."""

import shutil
import hashlib
import json
import subprocess
import sys
from collections.abc import Mapping
from numbers import Integral
from pathlib import Path

from .filters import passes_mapq


def _integer(value, context):
    if isinstance(value, bool) or not isinstance(value, (Integral, str)):
        raise ValueError(f"{context}: expected an integer, got {value!r}")
    try:
        return int(value)
    except ValueError as exc:
        raise ValueError(f"{context}: expected an integer, got {value!r}") from exc


def sequence_lengths(lengths, context):
    """Validate an explicit complete sequence-ID -> length mapping."""
    if not isinstance(lengths, Mapping):
        raise ValueError(f"{context}: expected a sequence-ID -> length mapping")
    result = {}
    for name, value in lengths.items():
        length = _integer(value, f"{context} {name!r} length")
        if not isinstance(name, str) or not name or length <= 0:
            raise ValueError(f"{context}: invalid sequence name or length: {name!r}={value!r}")
        result[name] = length
    return result


def iter_paf_records(paf_file):
    """Yield (line number, record), rejecting malformed rows before filtering."""
    fields = ("qname", "qlen", "qstart", "qend", "strand", "tname", "tlen",
              "tstart", "tend", "nmatch", "alnlen", "mapq")
    numeric = ("qlen", "qstart", "qend", "tlen", "tstart", "tend", "nmatch", "alnlen", "mapq")
    declared = {}
    with Path(paf_file).open() as src:
        for lineno, line in enumerate(src, 1):
            if not line.strip():
                continue
            context = f"PAF {paf_file}:{lineno}"
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 12:
                raise ValueError(f"{context}: incomplete row; expected at least 12 columns")
            row = dict(zip(fields, parts))
            for field in numeric:
                row[field] = _integer(row[field], f"{context} {field}")
            if row["strand"] not in {"+", "-"}:
                raise ValueError(f"{context}: invalid strand {row['strand']!r}")
            for axis in ("q", "t"):
                name, length = row[axis + "name"], row[axis + "len"]
                start, end = row[axis + "start"], row[axis + "end"]
                if not name or name == "*" or length <= 0 or not 0 <= start < end <= length:
                    raise ValueError(f"{context}: invalid {axis} interval {name!r}:[{start},{end}); "
                                     f"require 0 <= start < end <= declared length {length}")
                key = axis, name
                if key in declared and declared[key] != length:
                    raise ValueError(f"{context}: inconsistent declared length for {axis} {name!r}: "
                                     f"{length} != {declared[key]}")
                declared[key] = length
            if row["alnlen"] <= 0 or not 0 <= row["nmatch"] <= row["alnlen"]:
                raise ValueError(f"{context}: require 0 <= nmatch <= alnlen and alnlen > 0")
            if not 0 <= row["mapq"] <= 255:
                raise ValueError(f"{context}: MAPQ must be in 0..255")
            row["tags"] = parts[12:]
            yield lineno, row


def paf_role_matches(row, reference_lengths, query_lengths):
    """Return compatibility in forward and reversed PAF axis roles, not strand."""
    normal = (reference_lengths.get(row["tname"]) == row["tlen"]
              and query_lengths.get(row["qname"]) == row["qlen"])
    reverse = (reference_lengths.get(row["qname"]) == row["qlen"]
               and query_lengths.get(row["tname"]) == row["tlen"])
    return normal, reverse


def run_minimap2(target_fa, query_fa, paf_out,
                 minimap2="minimap2",
                 threads=16,
                 preset="asm5",
                 force=False):
    paf_out = Path(paf_out)

    if paf_out.exists() and paf_out.stat().st_size > 0 and not force:
        print(f"[reuse] PAF exists: {paf_out}", file=sys.stderr)
        return

    if shutil.which(minimap2) is None:
        raise RuntimeError(
            f"Cannot find minimap2: {minimap2}. "
            "Load minimap2 into PATH or provide existing PAFs with --pafs."
        )

    cmd = [
        minimap2,
        "-x", preset,
        "--secondary=no",
        "--cs",
        "-c",
        "--eqx",
        "-t", str(threads),
        str(target_fa),
        str(query_fa),
    ]

    print("[run]", " ".join(cmd), ">", paf_out, file=sys.stderr)
    with paf_out.open("w") as out:
        subprocess.run(cmd, stdout=out, stderr=sys.stderr, check=True)


def parse_paf_for_pair(paf_file, upper_ids, lower_ids,
                       pair_index,
                       upper_label,
                       lower_label,
                       min_block=10000,
                       min_mapq=0,
                       min_identity=0.65,
                       *, upper_lengths=None, lower_lengths=None, audit=None, retain_asa_geometry=False, retain_inv_cigar=False):
    """
    PAF:
      normal orientation:
        query  = lower genome of this pair
        target = upper genome of this pair
      reversed orientation is also accepted:
        query  = upper genome
        target = lower genome

    Returned block fields are generalized:
      pair, upper, lower, upperStart, lowerStart, ...

    upper_ids/lower_ids select displayed chromosomes, while upper_lengths and
    lower_lengths must describe the COMPLETE input genomes (before selection).
    ID->length mappings can also be supplied as upper_ids/lower_ids. Names-only
    legacy calls cannot verify genome lengths and emit a warning. Ambiguous
    plotting roles retain the historical target=upper convention, with audit;
    this convention is NOT sufficient proof for an external SV caller.
    audit is filled even on rejection; no partial block list is returned.
    """
    report = audit if audit is not None else {}
    report.update(pair=pair_index, source=str(paf_file), status="validating",
                  genome_validation="declared_lengths_only", input_records=0,
                  retained_records=0, excluded_chromosomes=0, filtered_records=0,
                  normal_records=0, reversed_records=0, ambiguous_role_records=0)
    report.pop("error", None)
    blocks = []
    try:
        if upper_lengths is None and isinstance(upper_ids, Mapping):
            upper_lengths = upper_ids
        if lower_lengths is None and isinstance(lower_ids, Mapping):
            lower_lengths = lower_ids
        if (upper_lengths is None) != (lower_lengths is None):
            raise ValueError("Supply both upper_lengths and lower_lengths, not only one genome")
        upper_ids, lower_ids = set(upper_ids), set(lower_ids)
        if upper_lengths is not None:
            upper_lengths = sequence_lengths(upper_lengths, "upper genome")
            lower_lengths = sequence_lengths(lower_lengths, "lower genome")
            if not upper_ids <= upper_lengths.keys() or not lower_ids <= lower_lengths.keys():
                raise ValueError("Selected chromosome IDs are absent from the supplied genome lengths")
            report["genome_validation"] = "names_and_lengths"
        else:
            print(f"[warning] PAF {paf_file}: genome lengths not supplied; only declared lengths "
                  "are checked. Pass complete upper_lengths/lower_lengths for genome validation.", file=sys.stderr)
        for lineno, row in iter_paf_records(paf_file):
            report["input_records"] += 1
            if upper_lengths is not None:
                is_normal, is_reversed = paf_role_matches(row, upper_lengths, lower_lengths)
                if not is_normal and not is_reversed:
                    raise ValueError(f"PAF {paf_file}:{lineno}: sequence name/length mismatch with input genomes "
                                     f"in both roles: query={row['qname']!r}:{row['qlen']}, "
                                     f"target={row['tname']!r}:{row['tlen']}")
            else:
                is_normal = row["tname"] in upper_ids and row["qname"] in lower_ids
                is_reversed = row["qname"] in upper_ids and row["tname"] in lower_ids
                if not is_normal and not is_reversed:
                    report["excluded_chromosomes"] += 1
                    continue
            if is_normal and is_reversed:
                report["ambiguous_role_records"] += 1
            report["normal_records" if is_normal else "reversed_records"] += 1
            u, l = ("t", "q") if is_normal else ("q", "t")
            if row[u + "name"] not in upper_ids or row[l + "name"] not in lower_ids:
                report["excluded_chromosomes"] += 1
                continue
            identity = row["nmatch"] / row["alnlen"]
            if (row["alnlen"] < min_block or not passes_mapq(row["mapq"], min_mapq)
                    or identity < min_identity):
                report["filtered_records"] += 1
                continue
            block = {
                "pair": pair_index,
                "upperGenome": upper_label,
                "lowerGenome": lower_label,
                "upper": row[u + "name"],
                "upperStart": row[u + "start"],
                "upperEnd": row[u + "end"],
                "upperLen": row[u + "len"],
                "lower": row[l + "name"],
                "lowerStart": row[l + "start"],
                "lowerEnd": row[l + "end"],
                "lowerLen": row[l + "len"],
                "strand": row["strand"],
                "alnLen": row["alnlen"],
                "identity": round(identity, 5),
                "mapq": row["mapq"],
            }
            record_hash = hashlib.sha256(json.dumps(block, sort_keys=True).encode()).hexdigest()[:16]
            block["alignmentId"] = f"p{pair_index}:l{lineno}:{record_hash}"
            block["pafLine"] = lineno
            if retain_asa_geometry:
                cg = next((tag[5:] for tag in row["tags"] if tag.startswith("cg:Z:")), None)
                if cg:
                    from .asa import cigar_segments
                    try:
                        block["_asa_segments"] = cigar_segments(block, cigar=cg, reversed_roles=not is_normal)
                        block["asaGeometry"] = "exact_direction_labelled"
                    except ValueError as exc:
                        block["asaGeometry"] = "endpoint_proxy_invalid_cigar"
                        block["asaGeometryReason"] = str(exc)
                else:
                    block["asaGeometry"] = "endpoint_proxy_missing_cigar"
            if retain_inv_cigar and "_asa_segments" not in block:
                cg = next((tag[5:] for tag in row["tags"] if tag.startswith("cg:Z:")), None)
                if cg:
                    block["_asa_inv_cigar"] = cg
                    block["_asa_inv_reversed_roles"] = not is_normal
            # Keep placement type for evidence checks; do not embed long cg/cs tags.
            for tag in row["tags"]:
                if tag.startswith("tp:A:"):
                    block["pafType"] = tag[5:]
                    break
            blocks.append(block)
            report["retained_records"] += 1
    except (OSError, ValueError) as exc:
        report.update(status="rejected", error=str(exc))
        raise
    report["status"] = "empty" if report["input_records"] == 0 else "ok" if blocks else "no_selected_anchors"
    if report["ambiguous_role_records"]:
        print(f"[warning] PAF {paf_file}: {report['ambiguous_role_records']} ambiguous role records; "
              "using target=upper for plotting only, not external SV role proof.", file=sys.stderr)
    if upper_lengths is None and report["excluded_chromosomes"]:
        print(f"[warning] PAF {paf_file}: {report['excluded_chromosomes']} records outside selected IDs; "
              "cannot distinguish excluded chromosomes from unknown genome IDs without full lengths.", file=sys.stderr)
    return blocks
