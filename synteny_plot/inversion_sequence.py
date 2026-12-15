"""Verify opposite orientation in unmapped intervals between collinear PAF anchors."""
from collections import defaultdict

from .centromere_profiles import _stream_intervals
from .fasta import is_fasta_input
from .sv_models import SVEvent

_COMPLEMENT = bytes.maketrans(b"ACGT", b"TGCA")


def _strand_probes(ref, qry, strand):
    """Unique 31-mers must support one orientation and span both interiors in order."""
    width = 31
    if min(len(ref), len(qry)) < 12 * width:
        return None
    step = max(width, (len(ref) - width) // 64)
    hits = []
    for i in range(0, len(ref) - width + 1, step):
        word = ref[i:i + width]
        if set(word) - set(b"ACGT") or ref.find(word) != i or ref.find(word, i + 1) >= 0:
            continue
        opposite = word.translate(_COMPLEMENT)[::-1]
        if ref.find(opposite) >= 0:
            continue
        want, other = (opposite, word) if strand == "-" else (word, opposite)
        j = qry.find(want)
        contrary = qry.find(other)
        if j < 0:
            if contrary >= 0 and qry.find(other, contrary + 1) < 0:
                return None
            continue
        if contrary >= 0 or qry.find(want, j + 1) >= 0:
            continue
        hits.append((i, len(qry) - j - width if strand == "-" else j))
    if len(hits) < 12 or any(b[1] <= a[1] for a, b in zip(hits, hits[1:])):
        return None
    for k, n in enumerate((len(ref), len(qry))):
        if hits[0][k] > n / 4 or hits[-1][k] + width < 3 * n / 4:
            return None
    return len(hits)


def _unique_interior(index, left, core, right, axis, required, reach):
    if left[axis + "Start"] > right[axis + "Start"]:
        left, right = right, left
    group = index.groups[axis][left["pair"], left[axis]]
    if not index.consecutive([left, core, right], axis, 1):
        return None
    ls, le = left[axis+"Start"], left[axis+"End"]
    cs, ce = core[axis+"Start"], core[axis+"End"]
    rs, re = right[axis+"Start"], right[axis+"End"]
    low, high = max(cs, le), min(ce, rs)
    after = index.rank[axis][id(right)] + 1
    outside_end = min(re, group[after][axis+"Start"]) if after < len(group) else re
    outside_start = max(ls, index.prior_end[axis][id(left)])
    if min(cs, le) - outside_start < required or outside_end - max(ce, rs) < required:
        return None
    if high <= low or max(cs-le, rs-ce, 0) > min(reach, (high-low) / 4):
        return None
    return low, high


def _paired_interior(core, upper, lower):
    """Clip both coordinates simultaneously on actual CIGAR columns."""
    from .asa import cigar_segments
    segments = core.get("_asa_segments")
    if segments is None:
        try:
            segments = cigar_segments(core, cigar=core.get("_asa_inv_cigar"),
                                      reversed_roles=core.get("_asa_inv_reversed_roles", False))
        except ValueError:
            return None
    if not segments:
        return None
    pairs = []
    for sign, offset, start, end in segments:
        if sign == "+":
            a, b = max(start, upper[0], lower[0]-offset), min(end, upper[1], lower[1]-offset)
            q = (a+offset, b+offset)
        else:
            a = max(start, upper[0], offset-lower[1]+1)
            b = min(end, upper[1], offset-lower[0]+1)
            q = (offset-b+1, offset-a+1)
        if a < b:
            pairs.append((a, b, *q))
    if not pairs:
        return None
    return ((min(x[0] for x in pairs), max(x[1] for x in pairs)),
            (min(x[2] for x in pairs), max(x[3] for x in pairs)))


def _boundary_estimate(left, core, right, axis):
    if left[axis+"Start"] > right[axis+"Start"]:
        left, right = right, left
    ci = [sorted([left[axis+"End"], core[axis+"Start"]]),
          sorted([core[axis+"End"], right[axis+"Start"]])]
    return tuple((lo+hi)//2 for lo,hi in ci), ci


def assembly_inversions(index, paths, minimum, flank_bp, reach, claimed):
    from .sv import _anchor, _clear_flank_tips
    requests = defaultdict(list)
    candidates = []
    def add(left, right, u, q, core=None):
        pos = len(candidates)
        candidates.append((left, right, u, q, core))
        for genome, chrom, span in ((left["pair"], left["upper"], u),
                                    (left["pair"] + 1, left["lower"], q)):
            requests[genome].append(dict(chr=chrom, start=span[0], end=span[1], candidate=pos))

    for (pair, upper, lower), blocks in index.pairs.items():
        if not paths or not all(is_fasta_input(p) for p in paths[pair:pair + 2]):
            continue
        for left, right in zip(blocks, blocks[1:]):
            baseline = left["strand"]
            if (right["strand"] != baseline or not index.consecutive([left, right], "upper", 1)
                    or not index.consecutive([left, right], "lower", 1 if baseline == "+" else -1)):
                continue
            u = left["upperEnd"], right["upperStart"]
            qleft, qright = (left, right) if baseline == "+" else (right, left)
            q = qleft["lowerEnd"], qright["lowerStart"]
            lengths = [u[1]-u[0], q[1]-q[0]]
            size = min(lengths)
            if size < minimum or max(lengths) > reach or 2 * size < max(lengths):
                continue
            required = flank_bp if flank_bp is not None else min(100_000, max(1000, size))
            if not _clear_flank_tips(index, left, right, required):
                continue
            add(left, right, u, q)

        # Repeated termini may align in both orientations. Verify only the
        # interior uniquely placed on BOTH axes, with independent sequence probes.
        for left, core, right in zip(blocks, blocks[1:], blocks[2:]):
            if (id(core) in claimed or left["strand"] != right["strand"] or
                    left["strand"] == core["strand"] or
                    any(id(b) in index.weak or b.get("pafType") not in {"P", "I"}
                        for b in (left, core, right))):
                continue
            step = 1 if left["strand"] == "+" else -1
            if not index.consecutive([left, core, right], "lower", step):
                continue
            size = min(core[a+"End"] - core[a+"Start"] for a in ("upper", "lower"))
            required = flank_bp if flank_bp is not None else min(100_000, max(1000, size))
            u, q = (_unique_interior(index, left, core, right, axis, required, reach)
                    for axis in ("upper", "lower"))
            if u and q and min(u[1]-u[0], q[1]-q[0]) >= minimum:
                paired = _paired_interior(core, u, q)
                if paired:
                    u, q = paired
                if min(u[1]-u[0], q[1]-q[0]) >= minimum:
                    add(left, right, u, q, core)

    # Read just the nominated slices, in one FASTA pass per genome. Never infer
    # gap orientation when only FAI / BED / alignment endpoints are available.
    pending = {}
    for genome in sorted(requests):
        for region, sequence in _stream_intervals(paths[genome], requests[genome]):
            pos = region["candidate"]
            seq = sequence.upper()
            if pos not in pending:
                pending[pos] = seq
                continue
            ref = pending.pop(pos)
            left, right, u, q, core = candidates[pos]
            strand = "-" if left["strand"] == "+" else "+"
            reverse = ref.translate(_COMPLEMENT)[::-1]
            expected, background = (reverse, ref) if strand == "-" else (ref, reverse)
            exact = seq == expected and not set(ref) - set(b"ACGT")
            if exact:
                # A strand-specific homopolymer or short tandem motif can also
                # arise as an unrelated replacement at the same site.
                words = {ref[i:i+11] for i in range(0, len(ref)-10, max(1, len(ref)//64))}
                if len(words) < 8:
                    continue
                if sum(a != b for a, b in zip(seq, background)) < max(4, len(seq) / 10):
                    continue
                proof = dict(sequence_identity=1.0)
            else:
                count = _strand_probes(ref, seq, strand)
                if count is None:
                    continue
                proof = dict(ordered_unique_31mers=count)
            precision = "supported_interior_only"
            if core is not None:
                proof.update(overlapping_primary_alignment=_anchor(core),
                             verified_upper=u, verified_lower=q)
                u, ref_bounds = _boundary_estimate(left, core, right, "upper")
                q, qry_bounds = _boundary_estimate(left, core, right, "lower")
                proof["breakpoint_intervals"] = {"upper": ref_bounds, "lower": qry_bounds}
                precision = "midpoints_of_alignment_boundary_intervals"
            yield SVEvent("INV", left["pair"], left["upper"], u[0], left["lower"], q[0],
                          u[1]-u[0], ref_interval=u, qry_interval=q,
                          support_blocks=[core] if core is not None else [],
                          description="Local orientation reversal verified within the bracketed assembly interval",
                          evidence=dict(reason="sequence_verified_reverse_gap", strand=strand,
                                        baseline_strand=left["strand"], **proof,
                                        boundary_precision=precision,
                                        flank_min_mapq=min(left["mapq"], right["mapq"]),
                                        flanks=[_anchor(left), _anchor(right)]))
