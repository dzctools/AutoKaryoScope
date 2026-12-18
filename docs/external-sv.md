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

## Run an external program

```sh
AutoKaryoScope A.fa B.fa --sv-caller paftools --threads 8 -o new_calls
AutoKaryoScope A.fa B.fa --sv-caller syri --sv-caller svim-asm --threads 8 -o two_callers
```

Use actual assembly FASTAs even when providing PAF. The table lists executable checks made directly by AutoKyS. Install the external packages and their own dependencies separately. Use `--help-all` to locate binary overrides.

| Value of `--sv-caller` | Tools and inputs |
| --- | --- |
| `syri` | syri and the original adjacent-pair PAF with a valid =/X CIGAR. Generate using minimap2 -c --eqx. The reference must be the target. Ambiguous roles based on IDs and lengths are rejected. |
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

## Read the results

- `*.external_sv/run-*/runs.json` and `calls.tsv` describe newly executed calls. Failed external jobs cannot publish a successful summary.
- `*.imported_sv.json` contains all imported events, original source references and `alignmentLinks` to matched visible ribbons. At fixed input and caller output, limiting the drawing leaves the event list unchanged. The number of links and the subset within visible axes may change.
- **SV calls** toggles the overlay. **Sources / status** and **Records** provide details. CSV and TSV exports reflect the active view and filters. Use the JSON for the full list. A modern browser with gzip DecompressionStream support is required.

## Migrating from rc15

Remove `--detect-sv`, `--sv-mode`, `--event-input`, `--min-inv-size`, other native thresholds and native caller names from old commands and JSON configurations. Omit all SV options or choose an external source. Retired flags trigger an error. Native event summary and decision tables have been retired. Read `strand`, `paf_type`, `paf_line` and `alignment_id` from `*.filtered_blocks.tsv` for alignment provenance. Historical native-screen results remain tied to their original executable and parameters.
