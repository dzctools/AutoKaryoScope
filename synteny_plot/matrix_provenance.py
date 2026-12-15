"""Validate the identity and genomic scope of imported similarity matrices."""

import re


def validate_matrix_provenance(matrix, candidates, lengths=None):
    source = matrix.get("source")
    if not isinstance(source, dict):
        raise ValueError("Matrix needs explicit source.upperChrom and source.lowerChrom")
    for side in ("upper", "lower"):
        candidate = candidates.get(matrix.get(side + "Id"))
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
        interval = matrix.get(side + "Window")
        if (not isinstance(interval, (list, tuple)) or len(interval) != 2
                or any(type(x) is not int for x in interval)):
            raise ValueError("Matrix window must contain two integer genomic coordinates")
        a, b = interval
        window = candidate.get("window") or candidate
        if not 0 <= window["start"] <= a < b <= window["end"]:
            raise ValueError("Matrix window extends beyond this candidate's bundled region")
        if lengths is not None and b > lengths[candidate["species"]][candidate["chr"]]:
            raise ValueError("Matrix window is outside its native sequence")
        fasta = source.get(side + "Fasta", source.get(side))
        if isinstance(fasta, dict):
            if fasta.get("length") is not None and fasta["length"] != b - a:
                raise ValueError("Matrix FASTA length does not match its genomic window")
            for key in ("sha256", "sequenceSha256"):
                if key in fasta and not re.fullmatch(r"[0-9a-fA-F]{64}", str(fasta[key])):
                    raise ValueError("Invalid matrix FASTA checksum: " + key)
    # This verifies declared coordinate provenance, not the biological origin of a FASTA.
    matrix["provenanceValidation"] = "declared_accessions_and_windows_checked"
