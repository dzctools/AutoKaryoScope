"""Validate declared matrix provenance, native scope and bin geometry."""

import re


def validate_matrix_structure(matrix, *, require_inline=False):
    """Validate a fraction-valued matrix or the metadata of a trusted local shard."""
    width = matrix.get("binSize")
    if type(width) is not int or width < 1:
        raise ValueError("Matrix binSize must be a positive integer")
    shape, masks = [], []
    missing = matrix.get("missingBins", {})
    if not isinstance(missing, dict):
        raise ValueError("Invalid matrix missingBins")
    for side in ("upper", "lower"):
        interval = matrix.get(side + "Window")
        if (not isinstance(interval, (list, tuple)) or len(interval) != 2
                or any(type(x) is not int for x in interval)
                or not 0 <= interval[0] < interval[1] <= 2**53 - 1):
            raise ValueError("Invalid matrix " + side + "Window")
        size = (interval[1] - interval[0] + width - 1) // width
        shape.append(size)
        mask = missing.get(side, [])
        if (not isinstance(mask, (list, tuple))
                or any(type(i) is not int or not 0 <= i < size for i in mask)
                or len(set(mask)) != len(mask)):
            raise ValueError("Invalid matrix missingBins." + side)
        masks.append(set(mask))
    given = matrix.get("shape", shape)
    if (not isinstance(given, (tuple, list)) or any(type(n) is not int for n in given)
            or list(given) != shape):
        raise ValueError(f"Matrix shape {given} disagrees with native bin counts {shape}")
    half = matrix.get("selfHalf")
    if half is not None:
        if (half not in ("upper", "lower") or matrix.get("upperId") != matrix.get("lowerId")
                or matrix["upperWindow"] != matrix["lowerWindow"] or masks[0] != masks[1]):
            raise ValueError("Matrix selfHalf needs matching candidates, windows and masks")
    if not require_inline and "cells" not in matrix and matrix.get("dataFile"):
        return
    cells = matrix.get("cells")
    if not isinstance(cells, list) or (require_inline and matrix.get("dataFile")):
        raise ValueError("Expected inline matrix cells without a shard reference")
    seen = set()
    for cell in cells:
        if not isinstance(cell, dict):
            raise ValueError("Expected matrix cell object")
        i, j = cell.get("i"), cell.get("j")
        if (type(i) is not int or type(j) is not int or not 0 <= i < shape[0]
                or not 0 <= j < shape[1] or (i, j) in seen):
            raise ValueError(f"Invalid or duplicate matrix bin ({i}, {j})")
        seen.add((i, j))
        if (half == "upper" and i > j) or (half == "lower" and i < j):
            raise ValueError(f"Matrix bin ({i}, {j}) contradicts selfHalf")
        for field in ("identity", "estimatedIdentity"):
            value = cell.get(field)
            if value is None:
                continue
            if type(value) not in (int, float) or not 0 <= value <= 1:
                raise ValueError(f"Invalid matrix {field} in bin ({i}, {j})")
            if i in masks[0] or j in masks[1]:
                raise ValueError(f"Score in masked matrix bin ({i}, {j})")


def validate_matrix_provenance(matrix, candidates, lengths=None, *, native_scope=False,
                               require_inline=False):
    """Use native_scope only before expanding the display around a supplied candidate."""
    source = matrix.get("source")
    if not isinstance(source, dict):
        raise ValueError("Matrix needs explicit source.upperChrom and source.lowerChrom")
    validate_matrix_structure(matrix, require_inline=require_inline)
    for side in ("upper", "lower"):
        cid = matrix.get(side + "Id")
        candidate = candidates.get(cid) if isinstance(cid, str) else None
        if candidate is None:
            raise ValueError("Matrix references a candidate ID absent from this bundle")
        chrom = source.get(side + "Chrom")
        if not chrom:
            raise ValueError("Matrix needs explicit source." + side + "Chrom; do not infer it from a candidate ID")
        if chrom != candidate["chr"]:
            raise ValueError("Matrix assembly sequence identifier mismatch")
        species = source.get(side + "Species")
        if species is not None and species != candidate["species"]:
            raise ValueError("Matrix species label mismatch")
        a, b = matrix[side + "Window"]
        if native_scope:
            if lengths is None:
                raise ValueError("Native matrix validation requires an assembly inventory")
            if species is None and sum(chrom in seqs for seqs in lengths.values()) > 1:
                raise ValueError("Ambiguous matrix sequence name; supply source." + side + "Species")
            if not a <= candidate["start"] < candidate["end"] <= b:
                raise ValueError("Matrix window does not cover its candidate")
        else:
            window = candidate.get("window") or candidate
            if not 0 <= window["start"] <= a < b <= window["end"]:
                raise ValueError("Matrix window extends beyond this candidate's bundled region")
        if lengths is not None and b > lengths.get(candidate["species"], {}).get(chrom, 0):
            raise ValueError("Matrix window is outside its native sequence")
        fasta = source.get(side + "Fasta", source.get(side))
        if isinstance(fasta, dict):
            if fasta.get("length") is not None and fasta["length"] != b - a:
                raise ValueError("Matrix FASTA length does not match its genomic window")
            for key in ("sha256", "sequenceSha256"):
                if key in fasta and not re.fullmatch(r"[0-9a-fA-F]{64}", str(fasta[key])):
                    raise ValueError("Invalid matrix FASTA checksum: " + key)
    # This verifies declared coordinate provenance, not biological sequence origin.
    matrix["provenanceValidation"] = "declared_accessions_and_windows_checked"
