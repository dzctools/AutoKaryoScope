# External structural variant evidence

The overview can import completed calls, launch external assembly tools, or use both. With neither option it draws alignments only. Each event retains a caller and source. A browser color, a reverse alignment and an overlap with a ribbon are display features. They do not establish a biological event. Multiple callers can report the same locus independently.

## Import completed results

```sh
AutoKaryoScope A.fa B.fa --pafs AB.paf --sv-caller-file syri.out --sv-caller-file variants.vcf -o AB
AutoKaryoScope A.fa B.fa --sv-caller-file results.vcf.gz --sv-caller-file-format svim-asm-vcf -o AB_svim
AutoKaryoScope A.fa B.fa C.fa --genome-labels A,B,C --pafs AB.paf,BC.paf --sv-caller-file sources.tsv -o ABC
```

The default is content-based format detection. Use `--sv-caller-file-format` for an explicit parser. The same explicit format applies to all direct files. A filename extension cannot identify the caller. For multiple pairs or mixed formats, pass a tab-separated source table with the following header and leave format detection on auto. Source paths are relative to the table. The last column is optional.

```tsv
reference	query	format	path	caller
A	B	syri-out	AB/syri.out	syri
B	C	svim-asm-vcf	BC/variants.vcf	svim-asm
```

Each row must name an adjacent pair in assembly order. For precomputed tabular calls, use [events.tsv](../examples/events.tsv) with format `tsv`. Coordinates are **0-based and half-open**. Keep all 11 header fields. Mark all three unknown coordinate fields on one side with dots. At least one side must be known. Use an extra `size_bp` column to provide a reported size, especially for insertions. Event IDs and original coordinates are retained in the imported evidence. The bundled example is synthetic.

Import formats include `syri-out`, `svim-asm-vcf`, `vcf`, `assemblytics-bed`, `mumandco-vcf`, `nucdiff-gff`, `svmu-tsv`, `smartie-sv-bed`, and named VCF profiles listed in `--help`. Profiles for Sniffles, cuteSV, pbsv, Manta, Delly and SVIM accept already created files. Standard VCF uses 1-based POS and caller-specific conventions. AutoKyS normalizes intervals and preserves filter and source information. Check upstream filters, genotypes and nested SyRI annotations before counting independent variants. Supplying a reference-only call does not infer a query interval.

## VCF coordinates and filters

For VCF auto-detection, a native SVIM-asm or MUM&Co parser requires a complete `##source` name, optionally followed by a numeric version (for example `SVIM-asm-v1.0.3`). A name containing only a substring, such as `synthetic-merge-not-SVIM-asm`, uses generic VCF coordinates. Conflicting sources that include a native parser require an explicit format. Check the original producer before specifying `vcf`, `svim-asm-vcf` or `mumandco-vcf`.

With an inventory, the generic VCF reader checks POS and the full REF span before trimming. SyRI import checks original event coordinates before removing padding. For INS and DEL, when supplied, the anchor must span one base and the padded allele must span more than one base. Recognized non-event rows such as SYN and SYNAL are counted separately and skipped. See `skipped_non_event_rows` and `coordinate_validation_scope` in the source metadata.

Since rc19 the general VCF reader rejects duplicate INFO keys, empty or contradictory FILTER states and assignments such as `IMPRECISE=0`. Use a bare `IMPRECISE` flag when warranted. A precise symbolic insertion in VCF 4.4 or newer does not extend the reference anchor by the inserted length. Check [the VCF specification](https://samtools.github.io/hts-specs/VCFv4.5.pdf) and your original caller before editing an input. Dedicated native parsers retain their caller-specific conventions.

Try `AutoKaryoScope examples/A.fai examples/B.fai --pafs examples/AB.paf --sv-caller-file examples/calls.vcf -o calls`. The [example VCF](../examples/calls.vcf) contains this synthetic deletion.

```tsv
chrA	3000001	id1	N	<DEL>	.	PASS	SVTYPE=DEL;END=4000001;SVLEN=-1000000
```

The padding base is at POS. The deleted interval is `[3000001,4000001)` in 0-based coordinates. A precise deletion with END 4000000 instead would span only 999999 bp. Since rc17 this discrepancy raises an error with the file and line. Check the original caller and reference before correcting a copy. Avoid blanket one-base shifts. Use the dedicated SyRI, MUM&Co or SVIM-asm parser for those tools' conventions.

- In [VCF 4.4 and later](https://github.com/samtools/hts-specs/blob/master/VCFv4.4.tex#L629-L668), END is shared by the record. The importer uses the corresponding ALT's SVLEN for each symbolic DEL, INV, DUP or CNV span. INS uses a breakpoint at POS. Ambiguous spans without allele-specific lengths are rejected. Older [VCF 4.2](https://github.com/samtools/hts-specs/blob/master/VCFv4.2.tex#L237-L260) files may express net length change, including zero for an inversion. Files without a version use legacy conventions.
- The generic parser checks precise deletion spans and explicit insertion/deletion lengths. If an IMPRECISE deletion reports conflicting END and SVLEN estimates, the event keeps its reported interval and evidence, emits a warning and has unknown size. A positive size threshold excludes unknown sizes. Confidence intervals remain in the INFO evidence.
- A single breakend such as `.A` or `A.` needs no SVTYPE. Its mate remains unknown. Unequal sequence replacements without SVTYPE are retained as DELINS when both trimmed sequences remain nonempty. Their size is the absolute net length change. Untyped SNVs and equal-length substitutions are skipped.
- VCF FILTER values PASS and `.` are visible by default. The latter means filters have not been applied. All failed codes, including CANDIDATE and TYPE_SUPPORTED, require **Include filtered calls**. For a PASS-only analysis filter the original VCF or use `status=PASS` in the exported records. Plain event TSVs retain their separate status conventions.

## Run an external program

```sh
AutoKaryoScope A.fa B.fa --sv-caller paftools --threads 8 -o new_calls
AutoKaryoScope A.fa B.fa --sv-caller syri --sv-caller svim-asm --threads 8 -o two_callers
```

Use actual assembly FASTAs even when providing PAF. The table lists executable checks made directly by AutoKyS. Install the external packages and their own dependencies separately. Use `--help-all` to locate binary overrides.

| Value of `--sv-caller` | Tools and inputs |
| --- | --- |
| `syri` | syri and the original adjacent-pair PAF with a valid =/X CIGAR. Generate using minimap2 -c --eqx. The reference must be the target. Ambiguous roles based on IDs and lengths are rejected. The integrated SyRI command uses `--nosnp` and skips intra-alignment variants. Inspect the recorded command and original caller output before interpreting an empty result. |
| `svim-asm` | svim-asm, minimap2 and samtools. Runs a fresh haploid alignment. |
| `paftools` | paftools.js, k8, minimap2 and sort. |
| `assemblytics` | assemblytics and nucmer. |
| `mumandco` | mumandco.sh, bash, nucmer, delta-filter, show-coords, show-snps and samtools. |
| `nucdiff` | nucdiff, nucmer, delta-filter, show-coords and show-snps. |
| `svanalyzer` | SVrefine and nucmer. |
| `dipcall` | run-dipcall, make and one distinct `--sv-query-hap2` FASTA per adjacent pair. |
| `pav` | snakemake and `--pav-dir` pointing to the installed PAV source tree. |
| `svmu` | svmu, nucmer and lastz. |
| `gsalign` | GSAlign. |
| `smartie-sv` | blasr, sawriter and printgaps. |

`--external-sv-min-size` defaults to 50 bp for known-size records generated through the ten adapters from paftools through smartie-sv in this table. It does not filter file imports, SyRI or SVIM-asm. Unknown-size records can remain. `--external-sv-max-size` applies only to Assemblytics and GSAlign. `--svim-asm-max-size` is an upstream SVIM-asm option. No shared minimum inversion threshold is applied. Configure scientific thresholds in the relevant caller.

For launched adapters using the common VCF genotype filter, the decision applies to the entire record. If every parsed GT is `0`, `0/0` or `0|0`, all its normalized alleles are skipped. At a two-ALT site, `0/1`, `0/2` and `1/2` can each retain both alleles before size filtering. See `genotype_filter_scope` and `skipped_reference_genotype_unit` in the run record. This is not evidence of sample support for every allele. File imports do not apply this runtime rule.

## Validation scope

The earlier rc22 checks ran the installed **SyRI 1.8.2**, **SVIM-asm 1.0.3** and **paftools.js** (via k8) on synthetic assemblies. This verifies the invocation and import paths for the tested settings. In one input, SyRI with `--nosnp` produced only SYN and SYNAL annotations, so the overlay correctly contained zero events. A separate input exercised an inversion call.

Assemblytics, MUM&Co, NucDiff, SVanalyzer, dipcall, PAV, SVMU, GSAlign and Smartie-SV had **parser-only** tests using minimal fixtures. Named profiles that use the generic VCF parser share the same synthetic VCF test. No end-to-end or biological accuracy claim follows from a parser test.

## Read the results

Check the command exit status and the current prefix's `*.run_manifest.json` for the corresponding successful run. A failed launched job is recorded as failed, with partial files under `.autokys-history`. Invalid arguments or an output/input conflict can stop before a new run starts and leave a prior manifest intact. Rebuilding an overview without either SV flag omits the layer. Adding tracks to an existing HTML intentionally retains its embedded evidence.

The manifest's `sv.sources` records paths, zero-based source indices, SHA-256 digests of input bytes (compressed bytes for gzip), source table rows if used, data rows and normalized event counts. For newly launched programs the immediate source is `calls.tsv`. Follow its `runs` and the adapter's `runs.json` for native rows, original outputs, hashes and applicable size or genotype exclusions. A data row can yield multiple events or none.

| Source status | Meaning |
| --- | --- |
| `empty_input` | Valid header, no data records. A missing required header fails validation. |
| `no_importable_events` | Data rows were present but yielded no events, for example untyped SNVs. |
| `no_normalized_calls` | External execution succeeded with no rows in the normalized event table. Inspect the run details. |
| `all_hidden_by_status` | Events are stored but their statuses hide all of them initially. Try **Include filtered calls**. |
| `events` | At least one event passes the initial status test. Current axes and viewer selections can still hide it. |

Neither an empty display nor an empty table establishes absence. A parser failure, unsupported format or failed program is an error. The HTML and event JSON use file basenames with source indices. The importer does not anonymize user annotations, VCF samples, sequence names or other assets. Review these before sharing. Keep manifests, caller logs and raw evidence locally.

- `*.external_sv/run-*/runs.json` and `calls.tsv` describe newly executed calls. Failed external jobs cannot publish a successful summary.
- `*.imported_sv.json` contains all imported events, indexed source references and `alignmentLinks` to matched visible ribbons. At fixed input and caller output, limiting the drawing leaves the event list unchanged. The number of links and the subset within visible axes may change.
- **SV calls** toggles the overlay. **Sources / status** and **Records** provide details. CSV and TSV exports reflect the active view and filters. Use the JSON for the full list. A modern browser with gzip DecompressionStream support is required.

### Interpreting ribbon colors

Only two-sided events can link to existing ribbons. BND and TRA are excluded. Candidate blocks need MAPQ 20–254 and a type other than S/i. For an interval link, the event and block must first overlap by at least half of each span on each axis. A validated CIGAR must place at least half of each event side in paired columns simultaneously within both intervals. M, = and X count as paired. Touching a boundary contributes zero. Inversions also require the expected minority orientation relative to the chromosome pair. Without a verified path there is no interval link. INS and DEL use validated CIGAR gaps or compatible same-strand adjacent flanks instead. Nonzero spans require reciprocal half-overlap. Two point coordinates may differ by up to 100 bp.

Check `alignmentLinkPolicy` and its `unverifiedIntervalBlocks` count in `*.imported_sv.json`. That count refers to eligible blocks in sequence pairs with two-sided interval calls. It does not count rejected events. Review the caller's own record even if a ribbon is colored.

## Migrating from rc15

Remove `--detect-sv`, `--sv-mode`, `--event-input`, `--min-inv-size`, other native thresholds and native caller names from old commands and JSON configurations. Omit all SV options or choose an external source. Retired flags trigger an error. Native event summary and decision tables have been retired. Read `strand`, `paf_type`, `paf_line` and `alignment_id` from `*.filtered_blocks.tsv` for alignment provenance. Historical native-screen results remain tied to their original executable and parameters.
