"""Assembly-only caller command adapters. External packages remain optional.

Each adapter keeps its native output and executes argv lists, never shell text.
"""

import csv
import gzip
import hashlib
import json
import shutil
from functools import lru_cache
from pathlib import Path
from urllib.parse import unquote

from .fasta import is_fasta_input, read_fasta_records
from .utils import open_maybe_gzip
from .sv_validation import _vcf_fields, check_header, coordinate

ASSEMBLY_CALLERS = ("paftools", "assemblytics", "mumandco", "nucdiff", "svanalyzer",
                    "dipcall", "pav", "svmu", "gsalign", "smartie-sv")
EXECUTABLES = {
    "paftools": "paftools.js", "k8": "k8", "assemblytics": "assemblytics",
    "mumandco": "mumandco.sh", "nucdiff": "nucdiff", "svanalyzer": "SVrefine",
    "dipcall": "run-dipcall", "snakemake": "snakemake", "svmu": "svmu",
    "gsalign": "GSAlign", "nucmer": "nucmer", "delta-filter": "delta-filter",
    "show-coords": "show-coords", "show-snps": "show-snps", "make": "make",
    "lastz": "lastz", "sort": "sort", "bash": "bash",
    "blasr": "blasr", "sawriter": "sawriter", "printgaps": "printgaps",
}
REQUIREMENTS = {
    "paftools": ("paftools", "k8", "minimap2", "sort"),
    "assemblytics": ("assemblytics", "nucmer"),
    "mumandco": ("mumandco", "bash", "nucmer", "delta-filter", "show-coords", "show-snps", "samtools"),
    "nucdiff": ("nucdiff", "nucmer", "delta-filter", "show-coords", "show-snps"),
    "svanalyzer": ("svanalyzer", "nucmer"),
    "dipcall": ("dipcall", "make"),
    "pav": ("snakemake",),
    "svmu": ("svmu", "nucmer", "lastz"),
    "gsalign": ("gsalign",),
    "smartie-sv": ("blasr", "sawriter", "printgaps"),
}


@lru_cache(maxsize=128)
def executable_digest(filename, size, modified_ns):
    """Identify exact optional binaries/scripts without unsafe --version probes."""
    digest = hashlib.sha256()
    with open(filename, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def add_options(parser):
    group = parser.add_argument_group("Optional assembly FASTA SV callers")
    for key, default in EXECUTABLES.items():
        group.add_argument(f"--{key}-bin", default=default, help=f"{key} executable/script (default: %(default)s).")
    group.add_argument("--pav-dir", help="Installed PAV source directory containing Snakefile and pavlib; activate its environment.")
    group.add_argument("--sv-query-hap2", action="append", default=[], metavar="FASTA",
                       help="dipcall second query haplotype. Repeat in adjacent-pair order; one per comparison. Required for dipcall.")
    group.add_argument("--external-sv-min-size", type=int, default=50,
                       help="Minimum known event size imported from new assembly callers (bp; default: 50). Unknown-size rearrangements remain.")
    group.add_argument("--external-sv-max-size", type=int, default=3000000,
                       help="Assemblytics maximum event size and GSAlign maximum alignment indel (bp; default: 3000000). Not a shared filter for other callers.")


def requests(callers, args, genomes):
    selected = set(callers) & set(ASSEMBLY_CALLERS)
    if not selected:
        return {}
    if args.external_sv_min_size < 1:
        raise ValueError("External SV minimum must be positive.")
    if selected & {"assemblytics", "gsalign"} and args.external_sv_max_size < args.external_sv_min_size:
        raise ValueError("Assemblytics and GSAlign require minimum size <= maximum size.")
    if "dipcall" in selected:
        if len(args.sv_query_hap2) != len(genomes) - 1:
            raise ValueError("dipcall requires one --sv-query-hap2 FASTA per adjacent genome pair; haplotypes cannot be duplicated automatically.")
        args.sv_query_hap2 = [str(Path(p).expanduser().resolve()) for p in args.sv_query_hap2]
        for qry, hap2 in zip(genomes[1:], args.sv_query_hap2):
            if not is_fasta_input(hap2) or not Path(hap2).is_file():
                raise ValueError(f"dipcall second haplotype is not a FASTA file: {hap2}")
            if Path(qry).samefile(hap2):
                raise ValueError("dipcall requires a distinct second haplotype assembly.")
    if "pav" in selected:
        if not args.pav_dir or not (Path(args.pav_dir).expanduser() / "Snakefile").is_file():
            raise ValueError("PAV requires --pav-dir pointing to its installed source tree (Snakefile).")
        args.pav_dir = str(Path(args.pav_dir).expanduser().resolve())
    requested = {}
    for caller in ASSEMBLY_CALLERS:
        if caller not in selected:
            continue
        for key in REQUIREMENTS[caller]:
            requested[key] = (args.minimap2 if key == "minimap2" else args.sv_samtools if key == "samtools"
                              else getattr(args, key.replace("-", "_") + "_bin"))
    return requested


def _event(kind, ident, chromosome, start, end, size, native, *, query="", qs="", qe="", filt="."):
    return (kind, ident, filt, chromosome, start, end, query, qs, qe,
            "breakpoint" if start == end else "interval",
            "" if qs == "" else "breakpoint" if qs == qe else "interval",
            size, json.dumps(native, separators=(",", ":")))


def _bed(path, caller):
    with open_maybe_gzip(path, "rt") as src:
        reader = csv.DictReader(src, delimiter="\t")
        required = {"#reference", "ref_start", "ref_stop", "ID", "size", "type"} if caller == "assemblytics" else {
            "#target_name", "target_start_0", "target_end_0", "sv_type", "sv_len"}
        if not required <= set(reader.fieldnames or []) or len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(f"{caller}: unsupported BED header in {path}")
        for i, row in enumerate(reader, 2):
            if None in row or None in row.values():
                raise ValueError(f"Malformed external table in {path}:{i}")
            native = dict(line=i, record=row, coordinate_system="native BED; reference coordinates 0-based")
            if caller == "assemblytics":
                kind = row["type"].upper()
                kind = {"INSERTION": "INS", "DELETION": "DEL"}.get(kind, kind)
                start, end = int(row["ref_start"]), int(row["ref_stop"])
                # Assemblytics reports anchor-to-anchor gap intervals, not resolved alleles.
                yield _event(kind, row["ID"], row["#reference"], start,
                             start if kind == "INS" else end, abs(int(row["size"])), native)
            else:
                kind = {"insertion": "INS", "deletion": "DEL"}.get(row["sv_type"], row["sv_type"])
                # printgaps subtracts one from query offsets even at zero. Keep its
                # query fields as provenance only, rather than introducing negative loci.
                native["query_coordinates"] = "not projected: legacy printgaps offset convention"
                yield _event(kind, f"line{i}", row["#target_name"], int(row["target_start_0"]),
                             int(row["target_end_0"]), abs(int(row["sv_len"])), native)


def _nucdiff(paths, *, audit=None):
    for path in paths:
        with open_maybe_gzip(path, "rt") as src:
            header = False
            for i, text in enumerate(src, 1):
                if text.startswith("##gff-version 3"):
                    header = True
                if text.startswith("#") or not text.strip():
                    continue
                f = text.rstrip().split("\t")
                if not header or len(f) != 9:
                    raise ValueError(f"Malformed NucDiff GFF3: {path}:{i}")
                if audit is not None:
                    audit["input_records"] += 1
                attrs = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
                name = unquote(attrs.get("Name", f[2]))
                # Names are defined relative to the query, even in *_ref_*.gff.
                kind = {"insertion": "INS", "deletion": "DEL", "inversion": "INV",
                        "duplication": "DUP", "tandem_duplication": "DUP:TANDEM"}.get(name, name)
                if name in {"substitution", "gap", "unaligned_beginning", "unaligned_end"}:
                    continue
                start, end = int(f[3]) - 1, int(f[4])
                value = attrs.get("length", attrs.get("ins_len", attrs.get("del_len")))
                size = (abs(int(value)) if value is not None else end - start
                        if kind in {"INS", "DEL", "INV", "DUP", "DUP:TANDEM"} else "")
                native = dict(file=path.name, line=i, record=f, attributes=attrs,
                              coordinate_system="GFF3 1-based inclusive; reported region, not resolved breakpoint")
                # Preserve GFF regions; an insertion anchor is not a resolved cut.
                yield _event(kind, path.stem + ":" + attrs.get("ID", str(i)), f[0], start, end, size, native)
            if not header:
                raise ValueError(f"Missing NucDiff GFF3 header: {path}")


def _svmu(path):
    with open_maybe_gzip(path, "rt") as src:
        reader = csv.DictReader(src, delimiter="\t")
        required = {"REF_CHROM", "REF_START", "REF_END", "SV_TYPE", "ID", "LEN"}
        if not required <= set(reader.fieldnames or []) or len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(f"Unsupported SVMU header: {path}")
        for i, row in enumerate(reader, 2):
            if None in row or None in row.values():
                raise ValueError(f"Malformed external table in {path}:{i}")
            # SVMU mixes gap flank coordinates, CNV spans and INV boundary markers.
            # Represent the native left boundary only. Do not turn its known INV
            # breakpoint-only output into an invented inversion interval.
            kind = row["SV_TYPE"]
            boundary = min(int(row["REF_START"]), int(row["REF_END"]))
            native = dict(line=i, record=row, coordinate_system="native MUMmer-derived coordinates",
                          display="left boundary marker only; no resolved span or query projection")
            yield _event(kind, row["ID"], row["REF_CHROM"], boundary, boundary, "", native)


def _mumandco(path, *, audit=None):
    """MUM&Co uses a symbolic REF for INS; it is not standard VCF padding."""
    with open_maybe_gzip(path, "rt") as src:
        header = None
        for i, line in enumerate(src, 1):
            if line.startswith("#CHROM\t"):
                columns = line.rstrip("\r\n").split("\t")
                try:
                    check_header(columns)
                except ValueError as exc:
                    raise ValueError(f"MUM&Co VCF {path}:{i}: {exc}") from exc
                if header:
                    raise ValueError(f"Malformed MUM&Co VCF header: {path}:{i}")
                header = columns
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip().split("\t")
            if not header or len(f) != len(header):
                raise ValueError(f"Malformed MUM&Co VCF: {path}:{i}")
            if audit is not None:
                audit["input_records"] += 1
            try:
                tags = _vcf_fields(f[6], f[7])
                pos = coordinate(f[1], "POS")
                if pos < 1:
                    raise ValueError("POS must be positive")
            except ValueError as exc:
                raise ValueError(f"MUM&Co VCF {path}:{i}: {exc}") from exc
            if not {"SVTYPE", "END", "SVLEN"} <= tags.keys():
                raise ValueError(f"Incomplete MUM&Co SV record: {path}:{i}")
            kind, end = tags["SVTYPE"], int(tags["END"])
            start = pos if kind == "INS" else min(pos, end) - 1
            stop = start if kind == "INS" else max(pos, end)
            native = dict(line=i, record=f, coordinate_system="MUM&Co reported 1-based regions; INS left anchor boundary",
                          note="Reported alignment regions; not refined breakpoints")
            yield _event(kind, f[2] if f[2] != "." else f"line{i}", f[0], start, stop,
                         abs(int(tags["SVLEN"])), native, filt=f[6])
        if not header:
            raise ValueError(f"Missing MUM&Co VCF header: {path}")


def run_pair(caller, ref, qry, preset, args, exes, work, manifest, run, *, reference_lengths=None):
    """Execute one assembly comparison, then yield the common event tuples."""
    ref, qry, work = Path(ref).resolve(), Path(qry).resolve(), Path(work).resolve()
    n = max(1, args.threads)
    manifest.update(alignment_scope="independent_assembly_alignment",
                    dependencies={key: exes[key] for key in REQUIREMENTS[caller]},
                    adapter="assembly-fasta-v1", minimum_import_size=args.external_sv_min_size)
    manifest["dependency_sha256"] = {}
    for name in REQUIREMENTS[caller]:
        path = Path(exes[name])
        if path.is_file():
            stat = path.stat()
            manifest["dependency_sha256"][name] = executable_digest(str(path), stat.st_size, stat.st_mtime_ns)
    def plain(path, filename):
        path = Path(path)
        if path.suffix != ".gz":
            return path
        destination = work / filename
        with gzip.open(path, "rb") as src, destination.open("wb") as dst:
            shutil.copyfileobj(src, dst)
        manifest.setdefault("decompressed_inputs", []).append(dict(source=str(path), destination=str(destination)))
        return destination
    ref, qry = plain(ref, "uncompressed_reference.fa"), plain(qry, "uncompressed_query.fa")
    def command(argv, **kw):
        run(argv, work, manifest, **kw)
    if caller in {"assemblytics", "svanalyzer", "svmu"}:
        command([exes["nucmer"], "--maxmatch", "-l", 100, "-c", 500, "-t", n, "-p", "align", ref, qry], stdout="nucmer.stdout.log")
    fmt = "vcf"
    if caller == "paftools":
        preset = args.sv_alignment_preset or (preset if preset in {"asm5", "asm10", "asm20"} else "asm5")
        command([exes["minimap2"], "-x", preset, "--secondary=no", "--cs", "-c", "--eqx", "-t", n, ref, qry], stdout="align.paf")
        if not (work / "align.paf").stat().st_size:
            raise RuntimeError("No assembly alignments for paftools; variants not assessed")
        command([exes["sort"], "-k6,6", "-k8,8n", work / "align.paf"], stdout="sorted.paf")
        command([exes["k8"], exes["paftools"], "call", "-f", ref, work / "sorted.paf"], stdout="calls.vcf")
        output = work / "calls.vcf"
    elif caller == "assemblytics":
        command([exes[caller], "-d", work / "align.delta", "-o", work / "assemblytics", "-min", args.external_sv_min_size,
                 "-max", args.external_sv_max_size])
        output, fmt = work / "assemblytics/assemblytics_structural_variants.bed", "bed"
    elif caller == "mumandco":
        size = sum(r["length"] for r in read_fasta_records(ref))
        command([exes["bash"], exes[caller], "-r", ref, "-q", qry, "-g", size, "-t", n, "-p", "calls"])
        output, fmt = work / "calls_output/calls.SVs_all.vcf", "mumandco"
    elif caller == "nucdiff":
        command([exes[caller], ref, qry, work / "nucdiff", "calls", "--proc", n])
        output, fmt = work / "nucdiff/results/calls_ref_struct.gff", "gff"
    elif caller == "svanalyzer":
        output = work / "calls.vcf"
        command([exes[caller], "--delta", work / "align.delta", "--ref_fasta", ref, "--query_fasta", qry, "--outvcf", output])
    elif caller == "dipcall":
        manifest["second_query_haplotype"] = args.sv_query_hap2[manifest["pair"]]
        hap2 = plain(args.sv_query_hap2[manifest["pair"]], "uncompressed_hap2.fa")
        command([exes[caller], "calls", ref, qry, hap2], stdout="calls.mak")
        command([exes["make"], "-j", n, "-f", work / "calls.mak"])
        output = work / "calls.dip.vcf.gz"
    elif caller == "pav":
        (work / "config.json").write_text(json.dumps({"reference": str(ref)}))
        with (work / "assemblies.tsv").open("w", newline="") as dst:
            writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
            writer.writerows([("NAME", "HAP_h1"), ("query", str(qry))])
        command([exes["snakemake"], "--snakefile", Path(args.pav_dir) / "Snakefile", "--directory", work, "--cores", n, "query.vcf.gz"])
        output = work / "query.vcf.gz"
    elif caller == "svmu":
        command([exes["lastz"], str(ref) + "[multiple]", str(qry) + "[multiple]", "--chain",
                 "--format=general:name1,strand1,start1,end1,name2,strand2,start2,end2"], stdout="align.lastz")
        command([exes[caller], work / "align.delta", ref, qry, "l", work / "align.lastz", "calls"])
        output, fmt = work / "sv.calls.txt", "svmu"
    elif caller == "gsalign":
        # Keep reference indexes in the run directory, beside a local symlink.
        local_ref = work / "reference.fa"
        local_ref.symlink_to(ref)
        command([exes[caller], "-r", local_ref, "-q", qry, "-o", work / "calls", "-t", n, "-ind", args.external_sv_max_size])
        output = work / "calls.vcf"
    elif caller == "smartie-sv":
        local_ref = work / "reference.fa"
        local_ref.symlink_to(ref)
        command([exes["sawriter"], local_ref])
        command([exes["blasr"], qry, local_ref, "-clipping", "hard", "-alignContigs", "-sam", "-minMapQV", 30,
                 "-nproc", n, "-minPctIdentity", 50, "-out", work / "align.sam"])
        command([exes["printgaps"], local_ref, work / "calls"], stdin=work / "align.sam")
        output, fmt = work / "calls.svs.bed", "bed"
    else:
        raise ValueError(f"Unknown assembly caller: {caller}")
    if not output.is_file() or not output.stat().st_size:
        raise RuntimeError(f"{caller} did not produce {output}; see {work / 'stderr.log'}")
    manifest["native_output"] = str(output)
    manifest.update(input_records=0, skipped_reference_genotype=0, skipped_min_size=0)
    if fmt == "vcf":
        from .sv_import import _vcf
        manifest["genotype_filter_scope"] = "record: skip if all parsed GT are 0, 0/0 or 0|0; no per-ALT GT filtering"
        manifest["skipped_reference_genotype_unit"] = "normalized alleles"
        def records():
            for _, row in _vcf(output, caller, audit=manifest, reference_lengths=reference_lengths):
                native = json.loads(row["native_coordinates_json"])
                # A known homozygous-reference genotype is not an observed variant.
                raw = native.get("record", {})
                samples = [v for k, v in raw.items() if k not in {"#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"}]
                keys = raw.get("FORMAT", "").split(":")
                if samples and "GT" in keys:
                    genotypes = [s.split(":")[keys.index("GT")] for s in samples if len(s.split(":")) > keys.index("GT")]
                    if genotypes and all(g.replace("|", "/") in {"0", "0/0"} for g in genotypes):
                        manifest["skipped_reference_genotype"] += 1
                        continue
                yield _event(row["native_type"], row["id"], row["ref_chr"], row["ref_start"], row["ref_end"],
                             row["size_bp"], native, filt=row["filter"])
        events = records()
    elif fmt == "gff":
        snps = output.with_name("calls_ref_snps.gff")
        if not snps.is_file():
            raise RuntimeError(f"NucDiff did not produce {snps}")
        manifest["additional_native_outputs"] = [str(snps)]
        events = _nucdiff([output, snps], audit=manifest)
    elif fmt == "svmu":
        events = _svmu(output)
    elif fmt == "mumandco":
        events = _mumandco(output, audit=manifest)
    else:
        events = _bed(output, caller)
    count = 0
    for event in events:
        if fmt in {"svmu", "bed"}:
            manifest["input_records"] += 1
        size = event[-2]
        if size not in {None, "", "."} and int(size) < args.external_sv_min_size:
            manifest["skipped_min_size"] += 1
            continue
        count += 1
        yield event
    manifest["normalized_calls"] = count
