# SV result import guide

[Back to the project README](../../README.md)

Import completed structural-variant results into AutoKaryoScope without rerunning the SV caller.

[Caller arguments](#caller-specific-arguments) | [Commands](#complete-commands) | [Multiple files](#several-files-or-callers) | [Multiple pairs](#several-assembly-pairs) | [File structures](#file-contents-and-coordinates) | [Input checklist](#input-checklist)

> **Software availability:** this guide describes the prepared local software, not the older source currently on GitHub main. The initial importer is implemented in revision `cdf9014`; the additional assembly-caller formats below are present in the subsequent local working tree and are not yet a published release. Publishing this documentation does not publish those code changes.

## Two different workflows

| Option | Action |
| --- | --- |
| `--sv-caller syri` | Run the external caller; the tool and its dependencies must be installed. |
| `--sv-caller-file syri.out` | Import an existing output file; do not run its caller. |
| `--sv-caller-file-format syri-out` | Choose the parser and its coordinate conventions. The default is `auto`. |

The result filename is an example, not a required name. Substitute the path to your completed result. Different tools can use different coordinate conventions even when both produce VCF.

## Caller-specific arguments

### Assembly-based tools

| Software | Import arguments |
| --- | --- |
| SyRI | `--sv-caller-file syri.out --sv-caller-file-format syri-out` |
| SVIM-asm | `--sv-caller-file variants.vcf --sv-caller-file-format svim-asm-vcf` |
| paftools.js | `--sv-caller-file calls.vcf --sv-caller-file-format paftools-vcf` |
| Assemblytics | `--sv-caller-file assemblytics_structural_variants.bed --sv-caller-file-format assemblytics-bed` |
| MUM&Co | `--sv-caller-file calls.SVs_all.vcf --sv-caller-file-format mumandco-vcf` |
| NucDiff | `--sv-caller-file calls_ref_struct.gff --sv-caller-file-format nucdiff-gff` |
| SVanalyzer / SVrefine | `--sv-caller-file calls.vcf --sv-caller-file-format svanalyzer-vcf` |
| dipcall | `--sv-caller-file calls.dip.vcf.gz --sv-caller-file-format dipcall-vcf` |
| PAV | `--sv-caller-file query.vcf.gz --sv-caller-file-format pav-vcf` |
| SVMU | `--sv-caller-file sv.calls.txt --sv-caller-file-format svmu-tsv` |
| GSAlign | `--sv-caller-file calls.vcf --sv-caller-file-format gsalign-vcf` |
| smartie-sv | `--sv-caller-file calls.svs.bed --sv-caller-file-format smartie-sv-bed` |

### Other completed VCF results

These profiles import existing results. They do not imply that AutoKaryoScope can automatically run the read-based callers.

| Software | Import arguments |
| --- | --- |
| Sniffles | `--sv-caller-file sniffles.vcf --sv-caller-file-format sniffles-vcf` |
| cuteSV | `--sv-caller-file cutesv.vcf --sv-caller-file-format cutesv-vcf` |
| pbsv | `--sv-caller-file pbsv.vcf --sv-caller-file-format pbsv-vcf` |
| Manta | `--sv-caller-file manta.vcf.gz --sv-caller-file-format manta-vcf` |
| DELLY | `--sv-caller-file delly.vcf --sv-caller-file-format delly-vcf` |
| SVIM | `--sv-caller-file svim.vcf --sv-caller-file-format svim-vcf` |

The standard VCF profiles retain caller labels and decode standard SV fields. They do not interpret every caller-specific annotation or establish biological accuracy.

### Common formats

| Input | Import arguments |
| --- | --- |
| Automatic detection | `--sv-caller-file results.vcf --sv-caller-file-format auto` |
| Standard SV VCF | `--sv-caller-file results.vcf --sv-caller-file-format vcf` |
| Normalized event TSV | `--sv-caller-file events.tsv --sv-caller-file-format tsv` |
| Native AutoKyS summary | `--sv-caller-file result.sv_summary.tsv --sv-caller-file-format autokys-summary` |

Text and gzip-compressed input are supported. Convert binary BCF to VCF before import.

## Complete commands

Import SyRI results:

```bash
AutoKaryoScope --genomes human.fa orangutan.fa --sv-caller-file syri.out --sv-caller-file-format syri-out -o result
```

Reuse a PAF while importing SVIM-asm results:

```bash
AutoKaryoScope --genomes A.fa B.fa --pafs AB.paf --sv-caller-file variants.vcf --sv-caller-file-format svim-asm-vcf -block --block-limit 8000 -o result
```

The earlier assembly is the reference; the next assembly is the query. The PAF target must belong to the reference, and its query must belong to the query assembly. Without `--pafs`, alignment generation still requires minimap2. With existing PAF, FAI/BED inventories can replace FASTA for import-only drawing. Sequence-based native verification still needs FASTA.

## Several files or callers

Repeat `--sv-caller-file` to retain separate result sources:

```bash
AutoKaryoScope --genomes A.fa B.fa --pafs AB.paf --sv-caller-file syri.out --sv-caller-file variants.vcf -block --block-limit 8000 -o result
```

With `auto`, the SVIM-asm file should retain its `##source=SVIM-asm...` header. If it is absent, use a source table with explicit formats. The single `--sv-caller-file-format` value applies to all directly supplied files; it is not a per-file positional setting. For mixed formats, use automatic detection or a source table. Calls from different sources are not merged into consensus calls.

For NucDiff, include both reference outputs when needed:

```bash
AutoKaryoScope --genomes A.fa B.fa --pafs AB.paf --sv-caller-file calls_ref_struct.gff --sv-caller-file calls_ref_snps.gff --sv-caller-file-format nucdiff-gff -o nucdiff_result
```

## Several assembly pairs

Raw caller files usually do not identify both assembly labels. Direct raw-file import is bound to the supplied pair only for two assemblies. For four assemblies, use a source table or normalized event TSV.

```bash
AutoKaryoScope --genomes A.fa B.fa C.fa D.fa --pafs AB.paf,BC.paf,CD.paf --sv-caller-file sources.tsv -block --block-limit 8000 -o four_genomes
```

The Tab-separated `sources.tsv` names each pair explicitly. Paths are relative to the table directory. Multiple rows may describe different callers for the same pair.

```tsv
reference	query	format	path
A	B	syri-out	AB.syri.out
A	B	svim-asm-vcf	AB.variants.vcf
B	C	mumandco-vcf	BC.SVs_all.vcf
C	D	pav-vcf	CD.vcf.gz
```

The labels must match `--genome-labels`, or the default labels derived from the input filenames. Four inputs represent A/B, B/C and C/D, not all six possible pairs. Pairs without files have no imported assessment. A multi-pair native AutoKyS summary requires explicit pair selection in a source table using its original genome order.

| Source-table column | Required content |
| --- | --- |
| `reference` | Exact label of the earlier assembly in an adjacent pair. |
| `query` | Exact label of the next assembly. |
| `format` | One parser name from the caller-specific or common-format tables above. |
| `path` | Path to the existing result; relative paths start at the source-table directory. |
| `caller` (optional) | Override the displayed source label without changing the parser. |

Use Tab separators and retain the header. A source table may list several callers for one pair, but cannot contain nested source tables. Do not select a single raw VCF with four assemblies and assume its pair can be inferred from chromosome names.

## File contents and coordinates

### VCF

VCF (Variant Call Format) contains variant location, type, size, quality and other annotations. This excerpt describes an approximately 20 kb deletion:

```vcf
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100000	del1	N	<DEL>	.	PASS	SVTYPE=DEL;END=120000;SVLEN=-20000
```

A complete VCF also contains `##` metadata. Do not manually convert its coordinates to BED before import; the selected parser performs the conversion. SVIM-asm has event-specific coordinate handling, and MUM&Co uses a dedicated decoder, including its nonstandard insertion encoding.

| VCF field | Meaning for import |
| --- | --- |
| `#CHROM` | Reference sequence ID, exactly matching the input assembly. |
| `POS` | Original VCF position; leave it in the caller's native convention. |
| `ID` | Original record identifier; `.` can represent an unavailable ID. |
| `REF`, `ALT` | Reference and alternate alleles, including symbolic SV alleles such as `<DEL>`. |
| `QUAL` | Original quality, or `.` when unavailable. |
| `FILTER` | Original filter status, such as `PASS`; it is retained for inspection. |
| `INFO` | SV annotations such as `SVTYPE`, `END` and `SVLEN`. |

The generic parser requires END or SVLEN to determine a symbolic interval. It can retain FORMAT/sample columns without performing sample selection or genotype interpretation. SVIM-asm auto-detection needs its `##source=SVIM-asm...` header; otherwise select `svim-asm-vcf` explicitly. A `.vcf` filename alone does not establish the caller-specific coordinate rules.

### Normalized event TSV

Use this format for custom callers or several assembly pairs. Fields are Tab-separated, with an exact header:

```tsv
reference	query	caller	native_type	id	ref_chr	ref_start	ref_end	query_chr	query_start	query_end
A	B	syri	INV	inv1	chr1	1000000	2200000	chr1	1100000	2300000
A	B	custom	DEL	del1	chr3	400000	430000	.	.	.
```

TSV coordinates are **0-based, half-open**. For a breakpoint use `start=end`. An unknown side has three separate `.` fields. At least one complete side is required. Sequence IDs must match the original assembly exactly. Optional fields include `size_bp`, `filter`, `ref_geometry`, `query_geometry`, `pair` and `native_coordinates_json`.

| Required columns | Meaning |
| --- | --- |
| `reference`, `query` | Assembly labels identifying one adjacent comparison, not chromosome names. |
| `caller` | Name of the caller or custom source to display. |
| `native_type` | Original type, such as INV, INS, DEL, DUP or BND. Unknown types retain their labels. |
| `id` | Source event ID; use `.` if unavailable. Records retain separate file/line identities. |
| `ref_chr`, `ref_start`, `ref_end` | Reference sequence and ascending native coordinates. |
| `query_chr`, `query_start`, `query_end` | Query sequence and ascending native coordinates, or three `.` fields for an unknown side. |

| Optional column | Meaning |
| --- | --- |
| `size_bp` | Nonnegative reported SV size; an unknown size is not automatically zero. |
| `filter` | Original filtering status. |
| `ref_geometry`, `query_geometry` | `interval`, `breakpoint` or `anchor`. An anchor spans one base. |
| `pair` | Zero-based adjacent-pair index; it must agree with the assembly labels. |
| `native_coordinates_json` | JSON object preserving original source coordinates or other evidence. |

For example, `400000,430000` describes a 30,000 bp interval. A cut after the first 100 bases is `100,100`. Even for an inversion or an interactively flipped chromosome, store ascending coordinates from the original assembly. A BED3 file alone lacks the assembly pair, caller and event type; provide those fields in the normalized TSV instead.

### Native format limits

- Assemblytics and MUM&Co reported regions may include flanks; they are not necessarily breakpoint-resolved alleles.
- NucDiff uses reference GFF reported regions and preserves native class labels.
- SVMU is displayed as a native reference boundary marker; no resolved span or event length is inferred.
- smartie-sv reference coordinates are displayed; legacy query offsets remain provenance only.
- Missing query coordinates are not fabricated from reference coordinates.
- Ordinary SNPs/substitutions without an SV class are not SV records. Retaining a caller label does not make every reported event independently validated.

## Input checklist

1. Use actual Tab characters in TSV/VCF files and retain the required headers.
2. Match assembly labels to the command and sequence IDs to the original input inventory, including version suffixes.
3. Confirm reference/query orientation and the order of adjacent PAFs. For A/B, PAF target is A and query is B.
4. Keep native caller coordinates in raw files. Only normalized event TSV uses the common 0-based, half-open convention.
5. Do not mix a chromosome name with missing endpoints. For an absent side, use three `.` fields.
6. Keep coordinates within the original sequence length. Filtering a sequence out of the view does not change its native coordinates.
7. For mixed explicit formats, use a source table; one `--sv-caller-file-format` applies to every directly supplied file.
8. Convert BCF to text VCF first. Do not rename a binary file to `.vcf`.

A missing result file is not a zero-call result. A valid call with no displayed ribbon is not necessarily absent: check the imported report, the displayed chromosome selection and the available PAF support.

## Drawing and reports

Imported calls add coordinate marks and caller-labelled records. Ribbon coloring additionally requires compatible PAF evidence; a coordinate record need not have a colored ribbon. Off-screen coordinates remain in the imported report. The viewer retains original labels, FILTER and provenance; filtered records can be inspected separately.

`<prefix>.imported_sv.json` records normalized events, sources and matched alignment IDs. Importing a result does not rerun or validate the originating caller. These views support inspection, not fine-scale breakpoint or biological validation.
