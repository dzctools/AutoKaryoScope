# Working with alignments

## Inputs

Supply two or more assemblies in comparison order. With A, B and C, pass `--genome-labels A,B,C --pafs AB.paf,BC.paf`. Each PAF should use the upper assembly as target (PAF columns 6–9) and lower assembly as query (columns 1–4). Use unique assembly labels and exact sequence names. The same chromosome name may occur in different assemblies. Compare reference and query inventories before reusing an old PAF. Names and lengths alone cannot prove sequence provenance.

FASTA inputs can end in .fa, .fna, .fas or .fasta, optionally gzipped. Without `--pafs`, minimap2 generates alignments and `--preset auto` evaluates assembly presets. With supplied PAFs, each assembly can also be represented by a .fai index, two-column .fai size file or a chromosome-size BED. In a BED size file, each chromosome must start at 0 in at least one row. The largest end is its length. Use `--feature-bed` for annotations. Use `--min-chr-len 1` to retain short sequences during chromosome selection (default cutoff 3,000,000 bp).

PAF input requires all 12 core columns. Unknown MAPQ 255 is unavailable for quality ranking. Malformed intervals and inconsistent declared lengths fail validation. Use `minimap2 -x asm5 -c --eqx A.fa B.fa > AB.paf` when appropriate for the assemblies. Missing or incompatible CIGARs cannot yield exact paired positions. ASA records their approximate contribution separately. A missing base-level path cannot support exact local protection.

## Choose a filtering method

| Setting | Meaning |
| --- | --- |
| `--asa-method synteny-guided` | Default adaptive search using dominant partners and coverage. |
| `--asa-method information-constrained` | Evaluate candidates using information retention and local protection. The historical `full` alias maps here. |
| `--asa-method synteny-constrained` | Add the synteny backbone proposal to the constrained search. |
| `--no-auto-tune-paf` | Apply manual filters. Set `--min-block`, `--min-identity`, `--min-mapq` and pair thresholds explicitly for your data. |
| `dedup`, `score`, `partner` | Partial methods for ablation experiments. |

Both constrained methods use the admitted alignment set as the retention baseline. Explicit `--min-block N` (or JSON `min_block`) removes shorter rows before this baseline is formed. The implicit 50,000 bp manual default does not impose this floor in constrained runs. `--asa-retention` defaults to 0.95 and `--asa-pair-support` to 0.10. These are filtering parameters. They do not establish sensitivity or specificity. Set `--seed` to control optimizer sampling.

Coordinate ties are resolved by paired support and quality, then placement class and stable content. Input line numbers are retained for provenance and can change after shuffling. Inspect `*.pair*.asa_trace.json` and `*.asa_postprocess_trace.json` for filtering and fallback decisions.

## Drawing and configuration

- `--block --block-limit N` caps each adjacent pair in manual and automatic modes (default N = 5000 when enabled). `-block` is an alias. This option also enables early stopping in guided optimization.
- `--cap-to-target-blocks` activates the automatic drawing targets. Positive per-pair and total targets apply at their respective scopes. `--max-blocks N` sets an overall drawing ceiling in all modes. Zero disables that ceiling. Use this last option to isolate the effect of reducing the final drawing.
- Check `*.asa_drawing_trace.json` after limiting. A high retained fraction can coexist with missing protected rows. Inspect `protected_not_drawn` per pair and `constraint_feasible`.
- `--write-config-template settings.json` writes a JSON example. Use `--config settings.json --explain-config` to inspect activation. CLI arguments override JSON parameters, including lists. Use arrays for repeatable options. Read `*.effective_config.json` for resolution after input loading.

## Local analysis

Omit `--centromeres` to skip it. After the FASTAs, use bare `--centromeres` to run EasyCen, or supply a normalized TSV with columns `species`, `sequence_id`, `start_native`, `end_native` (0-based, half-open). Use exact assembly labels. Positive regions require ModDotPlot self matrices. Missing self matrices require sequence FASTAs. Keep the linked HTML files and the sibling `*.multi_synteny.centromere_data` directory together.

For an independent window, run `AutoKaryoScope region --manifest examples/region.json -o window.html`, or add `--region-manifest examples/region.json` to the overview example. A row's `species` identifies its assembly for external calls and defaults to its display label. PAF paths in the manifest are relative to that file. A row's coordinates are 0-based, half-open. Each adjacent pair specifies a PAF and `space` (`genome` or `window`), external links, or an explicit skip. See `region --help`, `region-plate --help`, `annotate --help` and `centromere-details --help` for additional workflows.

## Reruns

Check the process exit status, the current `*.run_manifest.json` run ID, `status=complete` and its output list before reading results. `*.filtered_blocks.tsv` contains the drawn alignments with strand and PAF provenance. `*.imported_sv.json` exists only for external evidence. The overview is `*.multi_synteny.html`.

After analysis starts, a same-prefix rerun archives known prior products under `.autokys-history/<run-id>/previous/`. Handled failures record `failed` and move partial products to `failed/`. A hard interruption can leave `running`. Usage errors before analysis leave existing runs untouched. Avoid using a reserved output path as an input. Use different prefixes for concurrent runs and when reading files from another result directory.

Automatic PAF reuse requires verified input, mapper, command and output fingerprints in a `.cache.json` sidecar. Old unverifiable files require a new prefix, explicit `--pafs` or `--force` to back them up and regenerate. Explicit PAFs bypass automatic cache reuse. Verify their original assembly versions independently.
