"""Import completed SV calls into the ordinary native-coordinate viewer."""

import csv
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

from .external_sv import SYRI_EVENTS, SYRI_NON_EVENTS, parse_syri, parse_svim, _breakend
from .utils import open_maybe_gzip

MISSING = {None, "", ".", "-"}
VCF_CALLERS = ("sniffles", "cutesv", "pbsv", "manta", "delly", "svim",
               "paftools", "svanalyzer", "dipcall", "pav", "gsalign")
ASSEMBLY_FORMATS = {"assemblytics-bed": "assemblytics", "mumandco-vcf": "mumandco",
                    "nucdiff-gff": "nucdiff", "svmu-tsv": "svmu", "smartie-sv-bed": "smartie-sv"}
FORMATS = ("auto", "tsv", "syri-out", "svim-asm-vcf", "vcf",
           *(name + "-vcf" for name in VCF_CALLERS), *ASSEMBLY_FORMATS)
REQUIRED = ("reference", "query", "caller", "native_type", "id",
            "ref_chr", "ref_start", "ref_end", "query_chr", "query_start", "query_end")


def _configure_csv_field_limit():
    """Allow evidence-bearing TSV cells larger than csv's 128 KiB default.

    External caller tables may carry full native-coordinate JSON or long
    sequence/support evidence.  Raise the parser limit without imposing a
    truncation policy, while retaining the documented platform-safe fallback
    for runtimes where ``sys.maxsize`` cannot fit the C integer argument.
    """
    target = sys.maxsize
    while target > 0:
        try:
            csv.field_size_limit(target)
            return target
        except OverflowError:
            target //= 10
    raise RuntimeError("Unable to configure a safe CSV field-size limit")


CSV_FIELD_LIMIT = _configure_csv_field_limit()


def add_import_options(parser):
    parser.add_argument("--sv-caller-file", action="append", default=[],
                        metavar="FILE",
                        help="Plot completed SV results. Repeat for multiple files. Accepts SyRI .out, "
                             "SVIM-asm VCF, standard SV VCF (Sniffles, cuteSV, pbsv, Manta, Delly, SVIM), "
                             "assembly caller BED/GFF/TSV, custom event TSV or a multi-pair source TSV. "
                             "Calls are imported without running their callers.")
    parser.add_argument("--sv-caller-file-format", choices=FORMATS, default="auto",
                        help="Format for directly supplied SV files. Default: auto. "
                             "A source TSV can specify a different format for each file.")


def _table(path, required=()):
    with open_maybe_gzip(path, "rt") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        if not fields or len(fields) != len(set(fields)) or not set(required).issubset(fields):
            raise ValueError(f"{path}: missing required columns or duplicate TSV header")
        for row in reader:
            if None in row or any(v is None for v in row.values()):
                raise ValueError(f"{path}:{reader.line_num}: expected {len(fields)} TSV fields")
            yield reader.line_num, row


def _format(path):
    with open_maybe_gzip(path, "rt") as handle:
        first = None
        vcf = False
        for line in handle:
            if re.match(r"##source=.*MUMandCo", line, re.I):
                return "mumandco-vcf"
            if line.startswith("#reference\tref_start\t"):
                return "assemblytics-bed"
            if line.startswith("#target_name\ttarget_start_0\t"):
                return "smartie-sv-bed"
            if line.startswith("##fileformat=VCF"):
                vcf = True
            if re.match(r"##source=.*SVIM-asm", line, re.I):
                return "svim-asm-vcf"
            if line.startswith("#CHROM\t"):
                return "vcf"
            if not line.strip() or line.startswith("#"):
                continue
            first = line.rstrip("\r\n").split("\t")
            break
    if vcf:
        return "vcf"
    fields = set(first or [])
    if {"REF_CHROM", "REF_START", "REF_END", "SV_TYPE"} <= fields:
        return "svmu-tsv"
    if first and len(first) == 9 and first[1].startswith("NucDiff"):
        return "nucdiff-gff"
    if {"reference", "query", "format", "path"} <= fields:
        return "sources"
    if set(REQUIRED) <= fields:
        return "tsv"
    if first and len(first) >= 11 and first[10] in SYRI_EVENTS | SYRI_NON_EVENTS:
        return "syri-out"
    raise ValueError(f"{path}: unrecognized SV format; use --sv-caller-file-format or a source TSV")


def _assembly_native(path, fmt):
    from .assembly_callers import _bed, _mumandco, _nucdiff, _svmu
    caller = ASSEMBLY_FORMATS[fmt]
    events = (_mumandco(path) if caller == "mumandco" else _nucdiff([path]) if caller == "nucdiff"
              else _svmu(path) if caller == "svmu" else _bed(path, caller))
    for index, event in enumerate(events, 1):
        kind, ident, filt, rc, rs, re_, qc, qs, qe, rg, qg, size, raw = event
        yield json.loads(raw).get("line", index), dict(caller=caller, native_type=kind, id=ident, filter=filt,
                         ref_chr=rc, ref_start=rs, ref_end=re_, query_chr=qc, query_start=qs, query_end=qe,
                         ref_geometry=rg, query_geometry=qg, size_bp=size, native_coordinates_json=raw)


def _native(path, fmt):
    # Existing caller parsers implement their own event-specific coordinate conventions.
    parser = parse_syri if fmt == "syri-out" else parse_svim
    for record in parser(path, include_details=True):
        kind, ident, filt, rc, rs, re_, qc, qs, qe, rg, qg, size, raw = record
        original = json.loads(raw)
        yield original["line"], dict(caller="syri" if fmt == "syri-out" else "svim-asm",
            native_type=kind, id=ident, filter=filt, ref_chr=rc, ref_start=rs, ref_end=re_,
            query_chr=qc, query_start=qs, query_end=qe, ref_geometry=rg,
            query_geometry=qg, size_bp=size, native_coordinates_json=raw)


def _sequence_allele(ref, alt, kind, pos, svlen):
    """Return the changed reference interval, excluding shared VCF padding."""
    if not re.fullmatch("[ACGTNacgtn]+", ref) or not re.fullmatch("[ACGTNacgtn]+", alt):
        raise ValueError("unsupported explicit VCF allele")
    a, b = ref.upper(), alt.upper()
    base = kind.split(":")[0].upper()
    delta = len(b) - len(a)
    if base not in {"", "INS", "DEL", "DELINS"}:
        # Caller-specific explicit inversions and duplications include the
        # whole REF span. Their size need not be the net allele length change.
        return kind, pos - 1, pos - 1 + len(a), abs(svlen) if svlen is not None else len(a)
    if (base == "INS" and delta <= 0) or (base == "DEL" and delta >= 0):
        raise ValueError("explicit allele length disagrees with SVTYPE")
    if not kind and delta == 0:
        return None  # Untyped SNVs and ordinary substitutions.
    if svlen is not None and abs(svlen) != abs(delta):
        raise ValueError(f"SVLEN={svlen} disagrees with explicit ALT minus REF length {delta}")
    left = right = 0
    limit = min(len(a), len(b))
    while left < limit and a[left] == b[left]:
        left += 1
    while left + right < limit and a[-right-1] == b[-right-1]:
        right += 1
    start = pos - 1 + left
    stop = pos - 1 + len(a) - right
    if not kind:
        kind = "INS" if start == stop else "DEL" if left + right == len(b) else "DELINS"
    return kind, start, stop, abs(delta)


def _symbolic_span(base, pos, end, length, *, modern, shared, imprecise, native, context):
    """VCF 4.4+ specifies span per ALT. Older INV/DUP can report net length change."""
    if base == "INS":
        return pos, length
    per_allele = base == "DEL" or (modern and base in {"INV", "DUP", "CNV"})
    if shared:
        if not length:
            raise ValueError("multi-allelic symbolic span needs its own SVLEN; shared END is ambiguous")
        return pos + length, length
    if end is None:
        if not length:
            raise ValueError("symbolic SV requires END > POS or a nonzero SVLEN")
        return pos + length, length
    if end <= pos:
        raise ValueError(f"symbolic {base} requires END={end} > POS={pos}")
    if per_allele and length is not None and end - pos != length:
        message = f"{base} POS={pos}, END={end} imply {end - pos} bp but |SVLEN|={length}"
        if not imprecise:
            raise ValueError(message)
        native["size_warning"] = message
        print(f"[warning] {context}: IMPRECISE {message}; size unknown", file=sys.stderr)
        return end, None
    if base == "INV" and not modern and length == 0:
        length = None  # Legacy SVLEN=0 can mean no net length change.
    return end, end - pos if length is None else length


def _vcf_visible(fmt, status, evidence):
    # Runtime adapters round-trip their original VCF provenance through calls.tsv.
    if fmt.endswith("vcf") or (fmt == "tsv" and evidence.get("coordinate_system") in {
            "VCF", "SVIM-asm VCF", "MUM&Co reported 1-based regions; INS left anchor boundary"}):
        return status in {"PASS", "."}  # '.' is unassessed, never relabel it PASS.
    return status in MISSING or status in {"PASS", "CANDIDATE", "TYPE_SUPPORTED"}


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


def _vcf(path, caller=None):
    """Decode VCF padding and ALT alleles; retain sample fields without interpreting GT."""
    header = None
    modern = False
    with open_maybe_gzip(path, "rt") as handle:
        for lineno, text in enumerate(handle, 1):
            if text.startswith("##"):
                version = re.match(r"##fileformat=VCFv(\d+)\.(\d+)", text)
                if version:
                    modern = tuple(map(int, version.groups())) >= (4, 4)
                if caller is None and text.lower().startswith("##source="):
                    source = text.lower()
                    caller = next((c for c in VCF_CALLERS if c in source), None)
                continue
            if text.startswith("#CHROM\t"):
                if header is not None:
                    raise ValueError(f"{path}:{lineno}: duplicate VCF header")
                header = text.rstrip("\r\n").split("\t")
                if header[:8] != ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]:
                    raise ValueError(f"{path}:{lineno}: invalid VCF header")
                if len(header) > 8 and (header[8] != "FORMAT" or not all(header[9:])
                                        or len(header[9:]) != len(set(header[9:]))):
                    raise ValueError(f"{path}:{lineno}: invalid FORMAT or duplicate/empty VCF sample name")
                continue
            if not text.strip():
                continue
            try:
                if header is None:
                    raise ValueError("missing #CHROM VCF header")
                row = text.rstrip("\r\n").split("\t")
                if len(row) != len(header):
                    raise ValueError("VCF field count disagrees with header")
                chrom, position, ident, ref, alternatives, quality, filt, info = row[:8]
                if not re.fullmatch("[0-9]+", position):
                    raise ValueError("VCF POS must be an integer")
                pos = int(position)
                if pos < 1:
                    raise ValueError("VCF POS must be positive")
                tags = _vcf_fields(filt, info)
                alts = alternatives.split(",")
                shared_end = len(alts) > 1 and "," not in str(tags.get("END", "."))
                # Only validate the record-wide END if all alleles have known,
                # standard spans. A gVCF <*> block can extend beyond every ALT.
                record_ends = []
                for ai, alt in enumerate(alts):
                    if alt in {".", "*", "<NON_REF>", "<*>"}:
                        continue
                    def value(key):
                        values = str(tags.get(key, ".")).split(",")
                        if key == "SVLEN" and len(alts) > 1 and len(values) == 1 and values[0] != ".":
                            raise ValueError("SVLEN must have one value per ALT allele")
                        if len(values) not in (1, len(alts)):
                            raise ValueError(f"{key} must have one value or one per ALT allele")
                        return values[ai] if len(values) > 1 else values[0]
                    def integer(key):
                        v = value(key)
                        if v == ".":
                            return None
                        if not re.fullmatch("[+-]?[0-9]+", v):
                            raise ValueError(f"VCF INFO/{key} must be an integer")
                        return int(v)
                    if not alt or not ref or ref == ".":
                        raise ValueError("missing REF or ALT allele")
                    symbolic = alt.startswith("<") and alt.endswith(">")
                    kind = value("SVTYPE")
                    if kind == ".":
                        bnd = "[" in alt or "]" in alt or alt.startswith(".") or alt.endswith(".")
                        kind = alt[1:-1] if symbolic else "BND" if bnd else ""
                    base = kind.split(":")[0].upper()
                    symbol = alt[1:-1].split(":")[0].upper() if symbolic else None
                    if symbol in {"INS", "DEL", "DUP", "INV"} and base != symbol:
                        raise ValueError("symbolic allele disagrees with SVTYPE")
                    native = dict(line=lineno, coordinate_system="VCF", record=dict(zip(header, row)),
                                  allele_index=ai + 1, alt=alt)
                    end, svlen = integer("END"), integer("SVLEN")
                    size = abs(svlen) if svlen is not None else None
                    if base in {"BND", "TRA"}:
                        if base == "BND":
                            start, extra = _breakend(pos, alt)
                            native.update(extra)
                        else:
                            start = pos
                            if tags.get("CHR2") and end is not None:
                                native["remote_reference"] = dict(chromosome=tags["CHR2"], pos_1based=end)
                        stop = start
                        size = None
                    elif symbolic:
                        if modern and base == "INS" and "IMPRECISE" not in tags:
                            if size == 0:
                                raise ValueError("symbolic INS needs a nonzero SVLEN or unknown size")
                            if not shared_end and end is not None and end != pos + len(ref) - 1:
                                raise ValueError("symbolic INS END disagrees with the reference anchor")
                        stop, size = _symbolic_span(
                            base, pos, end, size, modern=modern, shared=shared_end,
                            imprecise="IMPRECISE" in tags, native=native,
                            context=f"{path}:{lineno}: ALT {ai + 1}")
                        start = pos
                        if base in {"DEL", "INV", "DUP", "CNV", "INS"}:
                            record_ends.append(stop if base != "INS" else pos + len(ref) - 1)
                    else:
                        decoded = _sequence_allele(ref, alt, kind, pos, svlen)
                        record_ends.append(pos + len(ref) - 1)
                        if decoded is None:
                            continue
                        kind, start, stop, size = decoded
                        if base in {"", "INS", "DEL", "DELINS"}:
                            native["size_basis"] = "absolute_allele_length_difference"
                            if end is not None and not shared_end and end != record_ends[-1]:
                                raise ValueError(f"END={end} disagrees with explicit REF end {record_ends[-1]}")
                    yield lineno, dict(caller=caller or "vcf", native_type=kind, id=ident,
                        filter=filt, ref_chr=chrom, ref_start=start, ref_end=stop,
                        query_chr=".", query_start=".", query_end=".",
                        size_bp=size if size is not None else ".", native_coordinates_json=json.dumps(native))
                if (modern and shared_end and "IMPRECISE" not in tags and len(record_ends) == len(alts)
                        and tags.get("END", ".") != "." and int(tags["END"]) != max(record_ends)):
                    raise ValueError(f"shared END={tags['END']} disagrees with longest ALT end {max(record_ends)}")
            except (ValueError, KeyError, IndexError) as exc:
                raise ValueError(f"{path}:{lineno}: {exc}") from exc
    if header is None:
        raise ValueError(f"{path}: missing #CHROM VCF header")


def _coordinate_sides(row, comp, lengths):
    sides = {}
    for side, prefix, assembly in (("ref", "ref", comp[0]), ("qry", "query", comp[1])):
        values = [row.get(prefix+"_"+key) for key in ("chr", "start", "end")]
        if all(v in MISSING for v in values):
            sides[side] = None
            continue
        if any(v in MISSING for v in values):
            raise ValueError(f"incomplete {prefix} coordinates")
        chrom, a, b = values[0], int(values[1]), int(values[2])
        if chrom not in lengths[assembly]:
            raise ValueError(f"unknown sequence {assembly}/{chrom}")
        if not 0 <= a <= b <= lengths[assembly][chrom]:
            raise ValueError(f"invalid interval {assembly}/{chrom}:{a}-{b}")
        geometry = row.get(prefix+"_geometry") or ("breakpoint" if a == b else "interval")
        sides[side] = dict(species=assembly, chr=chrom, start=a, end=b, geometry=geometry)
    if not any(sides.values()):
        raise ValueError("event needs at least one coordinate side")
    return sides


def _validate_remote(evidence, comp, lengths):
    remote = evidence.get("remote_reference")
    if remote is not None:
        if not isinstance(remote, dict) or remote.get("chromosome") not in lengths[comp[0]]:
            raise ValueError("unknown remote reference sequence")
        if not 1 <= int(remote["pos_1based"]) <= lengths[comp[0]][remote["chromosome"]]:
            raise ValueError("remote reference position outside sequence")


def load_files(paths, labels, records, fmt="auto"):
    """Validate all imported coordinates against the original assembly inventories."""
    from .sv_visualization import validate_bundle
    if not paths or len(labels) < 2 or len(labels) != len(records):
        raise ValueError("SV import needs files and at least two matching assembly inventories")
    lengths = {label: {r["seq_id"]: r["length"] for r in inventory}
               for label, inventory in zip(labels, records)}
    if len(set(labels)) != len(labels):
        raise ValueError("SV import needs unique assembly labels")
    pairs = {(labels[i], labels[i+1]): i for i in range(len(labels)-1)}
    events, sources = [], []
    def read(path, selected_format, comparison=None, caller=None):
        path = Path(path).expanduser().resolve()
        format_ = _format(path) if selected_format == "auto" else selected_format
        if format_ == "sources":
            before = len(sources)
            for line, row in _table(path, ("reference", "query", "format", "path")):
                if row["format"] not in FORMATS:
                    raise ValueError(f"{path}:{line}: unknown format {row['format']}")
                child = (path.parent / row["path"]).resolve()
                if child == path or (row["format"] == "auto" and _format(child) == "sources"):
                    raise ValueError(f"{path}:{line}: nested source tables are unsupported")
                read(child, row["format"], (row["reference"], row["query"]), row.get("caller") or None)
            if before == len(sources):
                raise ValueError(f"{path}: empty SV source table")
            return
        if format_ != "tsv" and comparison is None:
            if len(labels) != 2:
                raise ValueError(f"{path}: raw SV files for multiple pairs need a source TSV with reference/query labels")
            comparison = (labels[0], labels[1])
        if comparison is not None and comparison not in pairs:
            raise ValueError(f"{path}: reference/query must name an adjacent pair in --genomes order")
        pair = pairs.get(comparison, 0)
        if format_ == "tsv":
            rows = _table(path, REQUIRED)
        elif format_ in {"syri-out", "svim-asm-vcf"}:
            rows = _native(path, format_)
        elif format_ in ASSEMBLY_FORMATS:
            rows = _assembly_native(path, format_)
        elif format_ == "vcf" or format_.endswith("-vcf"):
            rows = _vcf(path, caller or (format_[:-4] if format_ != "vcf" else None))
        else:
            raise ValueError(f"{path}: unsupported SV format {format_}")
        source_index = len(sources)
        source = dict(file=str(path), format=format_, reference=comparison[0] if comparison else None,
                      query=comparison[1] if comparison else None, count=0)
        sources.append(source)
        for line, row in rows:
            try:
                ref, qry = row.get("reference"), row.get("query")
                comp = (ref, qry) if format_ == "tsv" else comparison
                if comp not in pairs or (comparison is not None and comp != comparison):
                    raise ValueError("reference/query must match the declared adjacent comparison")
                pair = pairs[comp]
                if row.get("pair") not in MISSING and int(row["pair"]) != pair:
                    raise ValueError("pair index disagrees with reference/query")
                sides = _coordinate_sides(row, comp, lengths)
                if format_ == "tsv" and caller and caller != row.get("caller"):
                    raise ValueError("caller disagrees with the source table")
                name = caller or row.get("caller")
                if name in MISSING or name.strip().lower() in {"", "autokys", "autokys-typed"}:
                    raise ValueError("an external caller name is required")
                kind = row.get("native_type")
                if kind in MISSING or not kind.strip() or "id" not in row:
                    raise ValueError("caller, native_type and id columns are required")
                size = row.get("size_bp")
                size = None if size in MISSING else int(size)
                native = row.get("native_coordinates_json")
                evidence = json.loads(native) if native not in MISSING else {}
                if not isinstance(evidence, dict):
                    raise ValueError("native_coordinates_json must be a JSON object")
                basis = "reported" if size is not None else "unknown"
                if evidence.get("size_basis") == "absolute_allele_length_difference":
                    basis = evidence["size_basis"]
                size_side = sides["qry"] if kind == "INS" else sides["ref"]
                if (size is None and not evidence.get("size_warning") and
                        kind in {"INV", "INV_LIKE", "DEL", "DUP", "INS"} and
                        size_side and size_side["geometry"] == "interval"):
                    size = size_side["end"] - size_side["start"]
                    basis = "query_span" if kind == "INS" else "reference_span"
                _validate_remote(evidence, comp, lengths)
                event = dict(id=f"import{source_index}:line{line}:allele{evidence.get('allele_index',1)}",
                    case=f"pair{pair}", pair=pair, reference=comp[0], query=comp[1],
                    caller=name, nativeId=row.get("id"), nativeType=kind,
                    type="DUP" if kind.startswith("DUP:") else kind,
                    status=row.get("filter") or "reported", ref=sides["ref"], qry=sides["qry"],
                    sizeBp=size, sizeBasis=basis,
                    source=dict(file=str(path), line=line), evidence=evidence,
                    imported=True, defaultVisible=_vcf_visible(format_, row.get("filter"), evidence))
                validate_bundle(dict(schemaVersion=1, events=[event]))
                events.append(event)
                source["count"] += 1
            except (ValueError, KeyError, TypeError) as exc:
                raise ValueError(f"{path}:{line}: {exc}") from exc
    for path in paths:
        read(path, fmt)
    counts = dict(Counter(e["caller"] for e in events))
    return dict(schemaVersion=1, coordinateSystem="0-based half-open", importedFiles=True, events=events,
        assessments=[], cases=[dict(case=f"pair{i}", pair=i, reference=labels[i], query=labels[i+1])
                               for i in range(len(labels)-1)],
        callers=[dict(id=c) for c in counts], minimumStoredSizeBp=0, sources=sources,
        counts=dict(events=len(events), byCaller=counts))


def merge_bundles(imported, runtime):
    """Combine validated input and runtime calls without conflating caller events."""
    from copy import deepcopy
    merged = deepcopy(imported)
    for event in runtime["events"]:
        event = deepcopy(event)
        event["id"] = "runtime:" + event["id"]
        merged["events"].append(event)
    merged["sources"].extend(deepcopy(runtime["sources"]))
    counts = dict(Counter(event["caller"] for event in merged["events"]))
    merged["callers"] = [dict(id=caller) for caller in counts]
    merged["counts"] = dict(events=len(merged["events"]), byCaller=counts)
    return merged


def _paired_indels(block, fields):
    """Read cg in PAF target/query order, then project to the displayed axes."""
    from .asa import cigar_segments
    from .sv_ribbons import _cigar_indels
    cg = next((tag[5:] for tag in fields[12:] if tag.startswith("cg:Z:")), None)
    if not cg or cg.startswith("cg:Z:") or not ("I" in cg or "D" in cg):
        return
    target = (fields[5], int(fields[6]), int(fields[7]), int(fields[8]))
    query = (fields[0], int(fields[1]), int(fields[2]), int(fields[3]))
    upper, lower = [(block[axis], block[axis+"Len"], block[axis+"Start"], block[axis+"End"])
                    for axis in ("upper", "lower")]
    if fields[4] != block["strand"] or (target, query) not in ((upper, lower), (lower, upper)):
        raise ValueError("PAF evidence no longer matches the selected alignment")
    reversed_roles = target != upper
    try:
        cigar_segments(block, cigar=cg, reversed_roles=reversed_roles, paf_tags=fields[12:],
                       paf_nmatch=int(fields[9]))
    except ValueError:
        return  # Unsupported or inconsistent CIGAR cannot support a ribbon.
    if not reversed_roles:
        yield from _cigar_indels(block, fields, 1)
        return
    swapped = dict(block, upperStart=lower[2], upperEnd=lower[3],
                   lowerStart=upper[2], lowerEnd=upper[3])
    for kind, ref, qry, ids in _cigar_indels(swapped, fields, 1):
        yield ("INS" if kind == "DEL" else "DEL"), qry, ref, ids


def associate_imported(bundle, blocks, paf_files, evidence_blocks=None):
    """Link only existing two-sided calls. Drawing caps affect visible links only."""
    from .sv_ribbons import _interval_links, _matches, _gap_indels
    grouped = defaultdict(list)
    indel_keys = set()
    for event in bundle["events"]:
        if not event.get("ref") or not event.get("qry") or event["type"] in {"BND", "TRA"}:
            continue
        key = event["pair"], event["ref"]["chr"], event["qry"]["chr"]
        grouped[key].append(event)
        if event["type"] in {"INS", "DEL"}:
            indel_keys.add(key)
    by_key = defaultdict(list)
    lookup = defaultdict(dict)
    for block in (blocks if evidence_blocks is None else evidence_blocks):
        if not (block.get("alignmentId") and 20 <= int(block.get("mapq", 0)) < 255
                and block.get("pafType") not in {"S", "i"}):
            continue
        key = block["pair"], block["upper"], block["lower"]
        if key in grouped:
            by_key[key].append(block)
        if key in indel_keys and block.get("pafLine"):
            lookup[key[0]][block["pafLine"]] = (key, block)
    indels = defaultdict(list)
    for pair, lines in lookup.items():
        with open_maybe_gzip(paf_files[pair], "rt") as handle:
            for line, text in enumerate(handle, 1):
                if line in lines:
                    key, block = lines[line]
                    for kind, ref, qry, ids in _paired_indels(block, text.rstrip().split("\t")):
                        indels[key, kind].append((ref, qry, ids))
    for key in indel_keys:
        for kind, ref, qry, ids in _gap_indels(by_key[key], 1):
            indels[key, kind].append((ref, qry, ids))
    visible = {b["alignmentId"] for b in blocks if b.get("alignmentId")}
    links = {}
    for key, events in grouped.items():
        for event in events:
            if event["type"] in {"INS", "DEL"}:
                ids = [ident for ref, qry, linked in indels[key, event["type"]]
                       if _matches(event["ref"], ref) and _matches(event["qry"], qry)
                       for ident in linked]
            else:
                ids = _interval_links(event, by_key[key])
            ids = list(dict.fromkeys(i for i in ids if i in visible))
            if ids:
                links[event["id"]] = ids
    bundle["alignmentLinks"] = links


def attach_imports(html_file, bundle, blocks, paf_files, *, labels=(),
                   evidence_blocks=None, companions=()):
    bundle["counts"] = dict(events=len(bundle["events"]),
                          byCaller=dict(Counter(e["caller"] for e in bundle["events"])))
    associate_imported(bundle, blocks, paf_files, evidence_blocks)
    html_file = Path(html_file)
    attach_cached_imports(html_file, bundle, companions)
    output = html_file.parent / (html_file.name.removesuffix(".multi_synteny.html") + ".imported_sv.json")
    output.write_text(json.dumps(bundle, ensure_ascii=True, allow_nan=False, indent=2))


def attach_cached_imports(html_file, bundle, companions=()):
    """Use existing event and link IDs for derived maps with unchanged alignment geometry."""
    from .sv_visualization import attach_overview, attach_complex, attach_centromere, attach_region

    html_file = Path(html_file)
    # Caller intervals stay visible even if their ribbons are absent or capped.
    pages = {html_file: attach_overview(html_file.read_text(), draw_intervals=True, color_links=True)}
    for page in companions:
        page = Path(page)
        transform = attach_region if page.name.endswith(".complex.html") else (
            attach_complex if page.name.endswith(".regions.html") else attach_centromere)
        pages[page] = transform(page.read_text())
    embed_pages(pages, bundle)


def embed_pages(pages, bundle):
    from .sv_view_assets import SV_VIEW_JS, SV_VIEW_CSS
    from .sv_visualization import bundled_loader, validate_bundle

    validate_bundle(bundle)
    loader = bundled_loader(bundle)
    def embed(text):
        text = text.replace('<link rel="stylesheet" href="sv_view.css">', '<style>'+SV_VIEW_CSS+'</style>')
        for name, script in (("sv_evidence_data.js", loader), ("sv_view.js", SV_VIEW_JS)):
            text = text.replace(f'<script src="{name}"></script>',
                                '<script>'+script.replace("</script", "<\\/script")+'</script>')
        return text
    for path, text in pages.items():
        marker = '<script type="application/json" id="catalog">'
        if marker in text:
            before, tail = text.split(marker, 1)
            raw, after = tail.split("</script>", 1)
            catalog = json.loads(raw)
            catalog["frame"] = [embed(part) for part in catalog["frame"]]
            payload = json.dumps(catalog, ensure_ascii=True).replace("<", "\\u003c")
            text = before + marker + payload + "</script>" + after
        path.write_text(embed(text), encoding="utf-8")
