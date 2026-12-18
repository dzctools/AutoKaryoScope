# Working with alignments

## Inputs

Supply two or more assemblies in comparison order. With A, B and C, pass `--genome-labels A,B,C --pafs AB.paf,BC.paf`. Each PAF should use the upper assembly as target (PAF columns 6–9) and lower assembly as query (columns 1–4). Use unique assembly labels and exact sequence names. The same chromosome name may occur in different assemblies. Compare reference and query inventories before reusing an old PAF. Names and lengths alone cannot prove sequence provenance.

FASTA inputs can end in .fa, .fna, .fas or .fasta, optionally gzipped. Without `--pafs`, minimap2 generates alignments and `--preset auto` evaluates assembly presets. With supplied PAFs, each assembly can also be represented by a .fai index, two-column .fai size file or a chromosome-size BED. In a BED size file, each chromosome must start at 0 in at least one row. The largest end is its length. Use `--feature-bed` for annotations. Use `--min-chr-len 1` to retain short sequences during chromosome selection (default cutoff 3,000,000 bp).

PAF input requires all 12 core columns. Unknown MAPQ 255 is unavailable for quality ranking. Malformed intervals and inconsistent declared lengths fail validation. Use `minimap2 -x asm5 -c --eqx A.fa B.fa > AB.paf` when appropriate for the assemblies. Missing or incompatible CIGARs cannot yield exact paired positions. ASA records their approximate contribution separately. A missing base-level path cannot support exact local protection.

## Choose a filtering method

| Setting | Meaning |
| --- | --- |
| `--asa-method synteny-guided` | Default adaptive search using dominant partners and coverage, with local protection after partner ranking. |
| `--asa-method information-constrained` | Evaluate candidates using information retention and local protection. The historical `full` alias maps here. |
| `--asa-method synteny-constrained` | Add the synteny backbone proposal to the constrained search. |
| `--no-auto-tune-paf` | Apply manual filters. Set `--min-block`, `--min-identity`, `--min-mapq` and pair thresholds explicitly for your data. |
| `dedup`, `score`, `partner` | Partial methods for ablation experiments. |

In all three ASA modes, explicitly setting `--min-block N` or JSON `min_block` excludes shorter alignments before filtering, including from local protection and retention baselines. The cutoff uses alignment block length (PAF column 11). The 50,000 bp manual default does not apply automatically in ASA. Search may select a stricter length cutoff. Passing the admission floor alone does not guarantee a ribbon.

Both constrained methods use the admitted alignment set as the retention baseline. `--asa-retention` defaults to 0.95 and `--asa-pair-support` to 0.10. These are filtering parameters. They do not establish sensitivity or specificity. Set `--seed` to control optimizer sampling.

With `synteny-guided`, equivalent placements count once. Alignments with distinct paired paths or directions can overlap and still contribute separately. For equivalent paths of equal quality, a primary placement wins over a secondary one. If the initial representative is ineligible for local protection, all three ASA modes check eligible rows with the same endpoints and directed CIGAR path. A replacement must earn protection independently. The trace records the original and replacement IDs under `local_evidence_representatives`.

A locally protected alignment needs identity ≥ 0.95, MAPQ 20–254, a valid paired CIGAR and a placement other than `tp:A:S` or `tp:A:i`. Among rows passing these checks it must contribute both a unique directed coordinate pair and some exclusive span on at least one assembly axis. A valid `M` operation establishes coordinate pairing without resolving individual mismatches. Missing or inconsistent `cg` permits approximate evidence only. These criteria can preserve short alignments on either strand. They do not identify rearrangements.

In guided mode these candidates can bypass selected adaptive thresholds. The partner limit can still exclude them. The default noise filter preserves eligible survivors, but explicit `--clean-weak-pairs` and drawing caps can remove them. Check the pair trace under `parameters.local_protection`, including `excluded_by_partner_cap` and `restored_from_search`.

Coordinate ties are resolved by paired support and quality, then placement class and stable content. Input line numbers are retained for provenance and can change after shuffling. Inspect `*.pair*.asa_trace.json` and `*.asa_postprocess_trace.json` for filtering and fallback decisions.

### Reading the retention reports

Identity thresholds use PAF matches divided by alignment length (columns 10 and 11). The table rounds identity to five decimal places. Check the original columns at a cutoff. The two constrained modes assess trusted local alignments against the admitted set, including when a weaker long alignment covers a shorter, independently supported path. The local protection rule still requires an exact path. A missing or contradictory CIGAR can provide only approximate endpoint evidence. Duplicate placement/CIGAR tags, invalid tag types and physically impossible mandatory columns fail input validation.

In the preset report, check `admission_status`, `admitted_blocks` and `admission_min_block` separately from the optimizer's `min_block`. For `empty_input` or `empty_admission`, `retention_defined` is false. The constraint calculation can return its neutral value 1 on an empty set. Exclude such pairs from retention estimates and report their count. Check `parameters.admission` in the ASA trace and `pairs_without_retention_baseline` in the drawing trace.

## Experimental local recovery

Use this option only with automatic `synteny-guided`. Compare the same supplied PAF in separate output directories, keeping sequence selection and drawing limits fixed.

```sh
AutoKaryoScope ref.fai query.fai --pafs pair.paf --asa-method synteny-guided \
  --guided-local-recovery off -o baseline
AutoKaryoScope ref.fai query.fai --pafs pair.paf --asa-method synteny-guided \
  --guided-local-recovery combined -o recovered
```

Omitting the option selects `off`. A bare `--guided-local-recovery` selects `combined`. For a JSON configuration, use `{"parameters": {"guided_local_recovery": "combined"}}`. Use an explicit mode name to distinguish the following rules.

- `backbone` uses only the backbone projection rule. Trusted anchors on the same chromosome pair determine the dominant strand by total aligned length and the length-weighted median offset on that strand. At least half the span on one axis must be uncovered. The midpoint must fall within one shorter-axis span of the predicted position. The candidate needs identity above 0.50 and either a nonsecondary placement or MAPQ 1–254. It cannot share both start coordinates or both end coordinates with another exact path of comparable spans (each axis within a factor of two).
- `projection` includes the backbone rule and considers alignments with at least half their span uncovered on one axis. It checks support from the local backbone, coverage on both axes or evidence for a new partner or copy.
- `path` looks for an alternative alignment with a shared boundary on both axes and comparable spans. Candidates need identity ≥ 0.90, MAPQ 1–254 and a placement other than `S` or `i`. A competing nonsecondary alignment with both higher identity and higher MAPQ blocks this addition.
- `combined` applies the `projection` and `path` rules.

In all four recovery modes, each addition must contribute a new directed coordinate pair from a valid CIGAR. The pass uses the surviving partner sets and respects the configured cap, explicit admission floor and sequence selection. A missing or inconsistent `cg` prevents recovery.

Recovery runs after guided search and partner ranking. It can admit weaker evidence than local protection. For example, a placement consistent with the backbone can qualify with identity above 0.50 and MAPQ 0 or unknown (255) if it is nonsecondary. Additional matches may be false, especially in repeats. Inspect the original alignments before interpreting a change. More rows can increase rendering time and memory use. Choose `information-constrained` if you need explicit information retention constraints.

Review `parameters.local_recovery.records` in `*.pair*.asa_trace.json` for source lines, reasons and novel paired bases, separately from `parameters.local_protection`. The default noise filter preserves additions. Explicit weak-pair cleanup or drawing limits can still exclude them. Inspect `recovered_excluded_by_cleanup` and `recovered_not_drawn` per pair in `*.asa_drawing_trace.json`.

## Short scaffolds and chromosome partners

Choose `--min-chr-len` explicitly for fragmented assemblies. The default is 3,000,000 bp. To inspect short scaffolds, use `--min-chr-len 1`. A sequence excluded at this stage cannot be recovered by changing the alignment length cutoff.

Guided mode ranks partners by block count, breaking ties by summed alignment length. With the defaults `--max-partners-per-chr 4 --partner-cap-mode both`, a pair must rank in the top four on both sides. Even a unique, high-quality link to a short scaffold may fall below this cutoff. Compare an uncapped run using `--max-partners-per-chr 0` and a different output prefix. This disables the partner rank limit, potentially retaining many weak or repetitive links and increasing rendering cost. Review `parameters.local_protection.excluded_by_partner_cap` in the per-pair ASA trace and the partner pruning report.

Manual mode uses this limit only with `--clean-weak-pairs`. That optional cleanup in manual and guided modes applies its own two-sided ranking and still uses the weak-pair ratio and minimum count when the rank limit is zero. The two constrained methods use the count limit only for initial diagnostics. Their final partner decisions rely on support and retention.

## Drawing and configuration

- `--block --block-limit N` caps each adjacent pair in manual and automatic modes (default N = 5000 when enabled). `-block` is an alias. Since rc17 the cap applies only at drawing time, after preset selection and filtering. Enabling it no longer triggers early stopping in guided search.
- `--cap-to-target-blocks` activates the automatic drawing targets. Positive per-pair and total targets apply at their respective scopes. `--max-blocks N` sets an overall drawing ceiling in all modes. Zero disables that ceiling. Use this last option to isolate the effect of reducing the final drawing.
- Check `*.asa_drawing_trace.json` after limiting. A high retained fraction can coexist with missing protected rows. Inspect `protected_not_drawn` per pair and `constraint_feasible`.
- `--write-config-template settings.json` writes a JSON example. Use `--config settings.json --explain-config` to inspect activation. CLI arguments override JSON parameters, including lists. Use arrays for repeatable options. Read `*.effective_config.json` for resolution after input loading.

## Local analysis

Omit `--centromeres` to skip it. After the FASTAs, use bare `--centromeres` to run EasyCen, or supply a normalized TSV with columns `species`, `sequence_id`, `start_native`, `end_native` (0-based, half-open). Use exact assembly labels. Positive regions require ModDotPlot self matrices. Missing self matrices require sequence FASTAs. Keep the linked HTML files and the sibling `*.multi_synteny.centromere_data` directory together.

For an independent window, run `AutoKaryoScope region --manifest examples/region.json -o window.html`, or add `--region-manifest examples/region.json` to the overview example. A row's `species` identifies its assembly for external calls and defaults to its display label. PAF paths in the manifest are relative to that file. A row's coordinates are 0-based, half-open. Each adjacent pair specifies a PAF and `space` (`genome` or `window`), external links, or an explicit skip. See `region --help`, `region-plate --help`, `annotate --help` and `centromere-details --help` for additional workflows.

## Reproducing older analyses

The rc19 candidate is local and unpublished. Historical aliases `original` and `full` select the current `synteny-guided` and `information-constrained` implementations. For an exact rerun retain the original executable, environment, command, configuration, assemblies, PAFs and external results. Changes to placement ranking, admission, local protection and drawing limits can alter the selected rows even under the same method name. See [VCF migration](external-sv.md#vcf-coordinates-and-filters) before reusing caller files.

## Reruns

Check the process exit status, the current `*.run_manifest.json` run ID, `status=complete` and its output list before reading results. `*.filtered_blocks.tsv` contains the drawn alignments with strand and PAF provenance. `*.imported_sv.json` exists only for external evidence. The overview is `*.multi_synteny.html`.

After analysis starts, a same-prefix rerun archives known prior products under `.autokys-history/<run-id>/previous/`. Handled failures record `failed` and move partial products to `failed/`. A hard interruption can leave `running`. Usage errors before analysis leave existing runs untouched. Avoid using a reserved output path as an input. Use different prefixes for concurrent runs and when reading files from another result directory.

Automatic PAF reuse requires verified input, mapper, command and output fingerprints in a `.cache.json` sidecar. Old unverifiable files require a new prefix, explicit `--pafs` or `--force` to back them up and regenerate. Explicit PAFs bypass automatic cache reuse. Verify their original assembly versions independently.

## Input and output safety

Choose a new file for `--write-config-template` and `--print-effective-config PATH`. For inspection without a file use `--print-effective-config` at the end of the command. CLI assembly paths and PAFs take precedence over their corresponding JSON defaults. Avoid specifying two spellings of the same input on the command line. Use a fresh prefix when using a previous product as an input. Failed runs identify the archived diagnostics in stderr and the run manifest.

For `region atlas`, match the inventory species exactly to `species` on each regional row. The separate `label` is for display. To use `annotate`, place the full genome overview and the local atlas in a separate bundle as `dolphin.overview.html` and `dolphin.html` (legacy filenames for any species). Preserve sibling pages referenced by the atlas. The local file must contain an atlas catalog, not a single region page. `centromere-details` also accepts custom filenames via `--overview` and `--complex`. Use a new output directory outside the input bundle. These annotations are caller-supplied candidates.
