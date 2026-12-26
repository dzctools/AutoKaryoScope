# Working with alignments

## Inputs

Supply two or more assemblies in comparison order. With A, B and C, pass `--genome-labels A,B,C --pafs AB.paf,BC.paf`. Each PAF should use the upper assembly as target (PAF columns 6–9) and lower assembly as query (columns 1–4). Use unique assembly labels and exact sequence names. The same chromosome name may occur in different assemblies. Compare reference and query inventories before reusing an old PAF. Names and lengths alone cannot prove sequence provenance.

FASTA inputs can end in .fa, .fna, .fas or .fasta, optionally gzipped. Without `--pafs`, minimap2 generates alignments and `--preset auto` evaluates assembly presets. With supplied PAFs, each assembly can also be represented by a .fai index, two-column .fai size file or a chromosome-size BED. In a BED size file, each chromosome must start at 0 in at least one row. The largest end is its length. Use `--feature-bed` for annotations. Use `--min-chr-len 1` to retain short sequences during chromosome selection (default cutoff 3,000,000 bp).

Use tabs for sequence names such as `#chrB` or a literal `#`. Use `.fai` for five- or six-column indexes and `.fai` or `.sizes` for two-column length tables. In these tables, start prose comments with `# ` followed by words. Avoid comments that resemble records. A conventional header such as `#chrom` and `length` is recognized. Each nonblank PAF line must be a record, including in region and flank inputs. BED, GFF and VCF retain their format-specific conventions. For a hash-prefixed sequence name, use FASTA, FAI or a size table instead of a BED size file.

PAF input requires all 12 core columns. Unknown MAPQ 255 is unavailable for quality ranking. Malformed intervals and inconsistent declared lengths fail validation. Use `minimap2 -x asm5 -c --eqx A.fa B.fa > AB.paf` when appropriate for the assemblies. Missing or incompatible CIGARs cannot yield exact paired positions. ASA records their approximate contribution separately. A missing base-level path cannot support exact local protection.

## Choose a filtering method

The standard command still defaults to `--filter-method asa`. Choose one selector. Explicit command-line selection overrides the JSON selector. Use `--asa-method` for earlier names and ablations. Supplying both method flags at the same level is an error. Do not combine an automatic method with `--no-auto-tune-paf` in the same layer. With a CLI manual override of a JSON ASA method, the configuration retains `requested` and `requested_source` and reports a null ASA `effective` value. `--filter-method manual` invokes the existing manual filters. `none` keeps every admitted row including duplicates. All automatic modes, including `none`, respect the sequence inventory and an explicit `--min-block`. Drawing limits remain independent.

| New selector | Role |
| --- | --- |
| `asa` or `synteny-guided` | Original guided search. Only this method accepts experimental guided local recovery. |
| `greedy` | Guided proposals with strict improvement only. The rollback phase tests net gain. |
| `random` | Sample each threshold independently from a data-derived grid, seeded per comparison. |
| `coordinate` | Search that grid one dimension at a time until a sweep fails to improve the score or the budget is exhausted. |
| `information-constrained`, `synteny-constrained` | Same constrained methods as the legacy switch. |
| `coverage-greedy` | Remove inexpensive paired evidence under explicit retention limits, without clustering. |
| `ml` | Fit two clusters per adjacent comparison and use cluster membership and distance to prioritize removals. |
| `manual`, `none` | Fixed thresholds and cleanup, or admitted rows without filtering or cleanup, respectively. |

The four guided searches share the same placement, partner, local protection and cleanup rules. Random and coordinate search use the initial state, zero, and empirical quantiles 0, 5, 10, 25, 50, 75, 90, 95 and 100% of length, identity, known MAPQ, pair length sum and pair count. The proposal budget is 200 by default. The initial state counts as a proposal. Repeated grid proposals are skipped before rescue. Rescue can map different proposals to the same evaluated state. The best absolute heuristic score is retained. The grid searches and strict-improvement search use the current guided pipeline and can give different results from earlier standalone experiments.

### Reduction targets

```sh
AutoKaryoScope ref.fai query.fai --pafs pair.paf --filter-method coverage-greedy --no-block -o direct
AutoKaryoScope ref.fai query.fai --pafs pair.paf --filter-method ml --min-reduction 0.20 --no-block -o model
AutoKaryoScope ref.fai query.fai --pafs pair.paf --filter-method ml --protection strict --min-reduction 0.50 --no-block -o strict
```

Only `ml` and `coverage-greedy` use `--min-reduction` (fraction 0–1, default 0.20) and `--protection balanced|strict`. A per-comparison target of ceil(admitted rows × fraction) includes equivalent placements collapsed before fitting. Equivalence removal can exceed the target even at zero. The denominator follows explicit admission and precedes deduplication. Each input is processed independently. These strategies skip guided partner limits and secondary cleanup. Explicit manual cutoffs apart from admission, partner and noise settings, and constrained-mode thresholds are incompatible. Legacy JSON templates with unchanged default partner/noise values are accepted with those settings inactive. To set a different drawing policy use the main command. JSON example:

```json
{"parameters":{"filter_method":"ml","min_reduction":0.2,"protection":"balanced","block":false}}
```

- **Hard locks.** Keep one representative per sequence end and trusted sequence-pair direction, and every endpoint-proxy representative. Check directions against admitted trusted records before drawing. Within an equivalent placement the representative for a trusted direction must itself be trusted, even if a secondary record has higher MAPQ. This direction lock is independent of exclusive projection. For an exact record to qualify for the conventional independent local set K, identity must be at least 0.95, known MAPQ at least 20, type other than S/i, with a unique paired contribution and at least one exclusive projection among trusted records. Balanced protection also locks K on the less-supported orientation within each sequence pair, or both orientations on a tie. Support here sums paired columns. Strict locks all K. The default guided four-partner limit does not apply to these two strategies.
- **Evidence accounting.** Assign each exact directed base pair and each projected position to one witness, preferring larger paired spans. Charge its full allocation on removal, even if other records still cover the same position. This upper bound allows simultaneous deletions without charging the same position twice. Stop when the target is reached or no eligible removals remain. Recheck 95% of the exact directed paired union, the separate endpoint-proxy stratum and each single-axis projected union against admitted input, reverting to admitted input on safety failure. These conditions apply before drawing. There is no guarantee for every individual sequence pair, variant or local interval.
- **Ordering.** Direct cost uses exact paired allocation in ascending order. ML uses standardized log(1 + alignment columns), identity, known MAPQ capped at 60 (missing values use the known mean or zero), a non-S/i indicator and paired-column fraction. Only usable CIGARs enter the model. Constant features contribute zero. Two-means starts from extreme feature sums and minimizes squared Euclidean distances. The larger centroid sum defines the high-support cluster. Try the low cluster first, then the high cluster. Within each cluster sort by allocated paired bases times (1 + support), where support is squared distance to the low centroid divided by the sum of squared distances. This deterministic score is uncalibrated and uses no training labels. Identical or degenerate inputs and failure to stabilize within 32 iterations retain the canonical set.
- **Exploratory exception.** Only `--filter-method ml --protection target-first` can relax 95%. It allows up to 256 iterations and falls back to direct costs on model degeneracy or nonconvergence. If the first pass falls short, it revisits rows blocked by the budget in proposal order, with all balanced locks intact. It can lose a substantial fraction of the aligned span. Even this mode can miss the requested target.
- **Audit.** Inspect stderr and `*.auto_tune_report.tsv` for reduction, target, stopping reason, locks, fit status, fallback, budget skips and below-95 ratios. The per-preset `*.asa_trace.json` contains the detailed `parameters.ml` or `parameters.coverage_greedy` object with removals, costs, ratios and lost conventional local IDs. `*.drawing_summary.tsv` counts visible rows separately. Use the complete table for downstream review. Input retention is a coordinate statistic and does not establish biological accuracy.

### Legacy filtering options

| Setting | Meaning |
| --- | --- |
| `--asa-method synteny-guided` | Default adaptive search using dominant partners and coverage, with local protection after partner ranking. |
| `--asa-method information-constrained` | Evaluate candidates using information retention and local protection. The historical `full` alias maps here. |
| `--asa-method synteny-constrained` | Add the synteny backbone proposal to the constrained search. |
| `--no-auto-tune-paf` | Apply manual filters. Set `--min-block`, `--min-identity`, `--min-mapq` and pair thresholds explicitly for your data. |
| `dedup`, `score`, `partner` | Partial methods for ablation experiments. |

In all three ASA modes, explicitly setting `--min-block N` or JSON `min_block` excludes shorter alignments before filtering, including from local protection and retention baselines. The cutoff uses alignment block length (PAF column 11). The 50,000 bp manual default does not apply automatically in ASA. Search may select a stricter length cutoff. Passing the admission floor alone does not guarantee a ribbon.

Both constrained methods use the admitted alignment set as the retention baseline. `--asa-retention` defaults to 0.95 and `--asa-pair-support` to 0.10. These are filtering parameters. They do not establish sensitivity or specificity. Each adjacent pair starts an independent search with the same `--seed` value (default 0). rc22 added the zero-based pair index. Use the per-pair trace and preset report to check the seed. Input order still determines pair identities and the order used by global drawing limits.

With `synteny-guided`, equivalent placements count once. Alignments with distinct paired paths or directions can overlap and still contribute separately. For equivalent paths of equal quality, a primary placement wins over a secondary one. If the initial representative is ineligible for local protection, all three ASA modes check eligible rows with the same endpoints and directed CIGAR path. A replacement must earn protection independently. The trace records the original and replacement IDs under `local_evidence_representatives`.

A locally protected alignment needs identity ≥ 0.95, MAPQ 20–254, a valid paired CIGAR and a placement other than `tp:A:S` or `tp:A:i`. Among rows passing these checks it must contribute both a unique directed coordinate pair and some exclusive span on at least one assembly axis. A valid `M` operation establishes coordinate pairing without resolving individual mismatches. Missing or inconsistent `cg` permits approximate evidence only. These criteria can preserve short alignments on either strand. They do not identify rearrangements.

In guided mode these candidates can bypass selected adaptive thresholds. The partner limit can still exclude them. The default noise filter preserves eligible survivors, but explicit `--clean-weak-pairs` and drawing caps can remove them. Check the pair trace under `parameters.local_protection`, including `excluded_by_partner_cap` and `restored_from_search`.

Coordinate ties are resolved by paired support and quality, then placement class and stable content. Input line numbers are retained for provenance and can change after shuffling. Inspect `*.pair*.asa_trace.json` and `*.asa_postprocess_trace.json` for filtering and fallback decisions.

### Reading the retention reports

Identity thresholds use PAF matches divided by alignment length (columns 10 and 11). The table rounds identity to five decimal places. Check the original columns at a cutoff. The two constrained modes assess trusted local alignments against the admitted set, including when a weaker long alignment covers a shorter, independently supported path. The local protection rule still requires an exact path. A missing or contradictory CIGAR can provide only approximate endpoint evidence. Duplicate placement/CIGAR tags, invalid tag types and physically impossible mandatory columns fail input validation.

In the preset report, check `admission_status`, `admitted_blocks` and `admission_min_block` separately from the optimizer's `min_block`. For `empty_input` or `empty_admission`, `retention_defined` is false. The constraint calculation can return its neutral value 1 on an empty set. Exclude such pairs from retention estimates and report their count. Check `parameters.admission` in the ASA trace and `pairs_without_retention_baseline` in the drawing trace.

Read `exact_records`, `exact_paired_bp`, `exact_union_bp` and `exact_paired_to_union_ratio` in `*.preset_selection_report.tsv` for each preset before separate weak-pair cleanup and drawing. The ratio divides the sum of paired columns by the union of directed coordinate pairs. It excludes endpoint proxies. A zero denominator gives `NA` in TSV and `null` in the trace. The score is unchanged. For example, 100 alignments of 4 Mb shifted by 1 bp per row can contribute 400,000,000 paired columns with a union of only 4,000,099. A high score alone does not establish independent support.

`block_target_reached` requires a positive target and at least that many rows at the reported filtering stage. Use the drawing summary for the actual plotted count.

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

Choose `--min-chr-len` explicitly for fragmented assemblies. The default is 3,000,000 bp. To inspect short scaffolds, use `--min-chr-len 1`. This is a pre-search selection. Zero requests an automatic cutoff. If the cutoff removes an entire assembly, its longest sequence is retained with a warning. Changing the alignment length cutoff cannot restore excluded sequences.

For each chromosome pair, guided mode merges the upper native half-open spans, then independently merges the lower spans. It ranks partners by `partner_support_bp = min(upper_union_bp, lower_union_bp)` in descending order, with natural then literal sequence-name ties. Both strands contribute to the same endpoint unions. Gaps inside a span are included. Read `upper_partner_rank`, `lower_partner_rank` and `reason` for the decision. The old block-count ranks are descriptive. Splitting an otherwise identical span preserves this support, but can change count thresholds, score and search results. With the defaults `--max-partners-per-chr 4 --partner-cap-mode both`, a pair must rank in the top four on both sides. Even a unique, high-quality link to a short scaffold may fall below this cutoff. Compare an uncapped run using `--max-partners-per-chr 0` and a different output prefix. This disables the partner rank limit, potentially retaining many weak or repetitive links and increasing rendering cost. Review `parameters.local_protection.excluded_by_partner_cap` in the per-pair ASA trace and the partner pruning report.

Manual mode uses this limit only with `--clean-weak-pairs`. That optional cleanup in manual and guided modes applies its own two-sided ranking and still uses the weak-pair ratio and minimum count when the rank limit is zero. The two constrained methods use the count limit only for initial diagnostics. Their final partner decisions rely on support and retention.

For optional weak-pair cleanup and final noise cleanup, a stage that would remove every remaining row of an adjacent assembly pair rolls back for that pair alone. It cannot restore rows lost in earlier stages. Inspect `per_pair_status` in `*.asa_postprocess_trace.json`.

## Drawing and configuration

The guided optimizer rewards retained block count with `3 ln(1 + n)` alongside coverage, chromosome fill, length, pair diversity and penalty terms. Its five search thresholds concern block length, identity, MAPQ, summed pair length and pair block count. The reported block target does not enter that objective or stop annealing. Unless `--cap-to-target-blocks` is active, `--target-blocks` and `--target-blocks-per-pair` are metadata only. When active they limit drawing after filtering.

Default drawing in rc24 limits each adjacent genome pair to 10,000 rows in both manual and automatic modes. The budget is applied **after** preset choice, filtering and cleanup. It does not shorten ASA search or limit the number of external SV records. With no overflow the original rows and order are retained.

```sh
AutoKaryoScope examples/A.fai examples/B.fai --pafs examples/AB.paf -o standard
AutoKaryoScope examples/A.fai examples/B.fai --pafs examples/AB.paf --no-block -o full
AutoKaryoScope examples/A.fai examples/B.fai --pafs examples/AB.paf --block-limit 2 --block-strategy coverage -o subset
```

- `-block` and `--block` enable the per-pair cap. Use a positive `--block-limit N`. `--no-block` turns off this cap. For the original rc19 default, leave other limits disabled. To reproduce the old rc19 `-block` default, use `--block --block-limit 5000 --block-strategy length`. The older rc10 early stopping rule is not part of rc24.
- With automatic filtering, `--cap-to-target-blocks` applies a positive `--target-blocks-per-pair` even when `--no-block` is present. If both per-pair limits are enabled, the smaller one applies. A positive `--target-blocks` then allocates a balanced total across active pairs, reserving one per pair when possible and favoring earlier pairs if there are too few slots. Independent `--max-blocks N` applies last to the whole plot in both modes. Zero disables each target or the global ceiling separately. To clear all caps including those inherited from JSON, use `--no-block --no-cap-to-target-blocks --max-blocks 0`.
- `--block-strategy length` ranks by PAF alignment length, identity, known MAPQ and stable placement ties. A small global limit can hide entire adjacent pairs. Use the drawing summary to check each pair.
- `--block-strategy coverage` is an optional display heuristic. It may devote a slot to a short or weak link on an otherwise unrepresented sequence. It can improve representation while reducing the total number of coordinate pairs visible, precision or F1. It has no 95% guarantee. For valid CIGAR paths, each directed coordinate pair contributes once to the covering row with the most paired columns, using protection, confidence and the length ranking to break ties. This static allocation is not recomputed after each selection. M, = and X all count as paired coordinates. For missing or invalid paths, the shorter endpoint span is a proxy. Identical proxy placements receive one shared contribution and cannot prove exact overlap.
- Coverage first takes the highest credited row. For the global maximum it also represents active adjacent pairs in contribution order as space permits. Within a budget it favors rows connecting unrepresented sequence ends on both sides, then one side, first among reliable records and then among others. Reliable means a valid path, identity at least 0.95, known MAPQ at least 20 and type other than S/i. At most `floor(budget / 16)` additional reliable representatives can show unseen sequence-pair directions. This engineering allowance is zero below 16 and has not been optimized. Remaining slots use credited span. The path sweep requires extra processing and memory. Neither strategy promises to show all locally protected rows.
- `--write-config-template settings.json` writes a JSON example. The relevant fields are `{"parameters":{"block":true,"block_limit":10000,"block_strategy":"length","max_blocks":0}}`. Set `block` to false for no per-pair cap. Explicit CLI options override the corresponding JSON fields. Inspect `--explain-config` or `--print-effective-config` before running.

### Checking the result

`*.all_filtered_blocks.tsv` contains every row after filtering and cleanup. `*.filtered_blocks.tsv` retains the earlier format and contains the initial plotted rows. They are both written, even if identical, so allow disk space for a second table. Neither table replaces the raw PAF. Use its alignment ID, pair index and one-based PAF line number to inspect the source. Exporting all rows does not make previously filtered alignments visible.

`*.drawing_summary.tsv` reports each zero-based adjacent pair. `filtered`, `drawn` and `hidden` count rows before drawing, shown and omitted. `protected`, `protected_drawn` and `protected_hidden` count protected rows remaining after cleanup and their visible and hidden subsets. For budget methods these include all locks. Compare `K_candidates`, `K_filtered` and `K_drawn` for the conventional local set with `budget_locks` (total) and `proxy_locks` (subset). `proxy_filtered` and `proxy_drawn` count rows lacking validated exact geometry. A zero `pair_limit` indicates no active per-pair ceiling. Check `*.effective_config.json` and `*.run_manifest.json` for the final drawing summary. In automatic mode, `*.asa_drawing_trace.json` lists hidden protected IDs and each constraint ratio. These retention ratios describe input evidence and do not estimate biological accuracy.

Wide ribbons and the two tooltip fill percentages use the native start and end on each axis independently. A span can contain gaps. Subpixel ribbons can be difficult to see. Thin links show midpoints with stylized stroke widths. The scale label identifies the applicable row and panel. A requested `--height` too small for the layout is increased with a warning. Inspect requested and effective values in the configuration.

In synteny order, the viewer keeps the partner order and reduces the preferred spacing if the gaps cannot fit. With `--gap-ratio 0`, neighboring bars can touch. In either order, if the requested gaps would leave less than one pixel per sequence on average, bars receive at least the smaller of one pixel per sequence in total and half the panel. This budget is shared in proportion to length. Individual bars can be much narrower than one pixel. The toolbar flags reduced gaps and subpixel bars. Widen the canvas or focus on fewer sequences to inspect them. A raster export can merge distinct subpixel features.

Each trace row has a `layout_fit` entry. `base_gap_px` describes spacing before partner placement. `gap_capped` records a reduction of the requested gap budget and `preferred_gap_reduced` flags a reduced synteny separation when present. `subpixel_count` covers all bars in the row. `precision_floor_count` identifies endpoints adjusted at floating-point resolution. An extra scaffold panel has its own fit details under `additional_panel`. Inspect chromosome endpoints for final positions.

In a current SVG export, `metadata#autokys-render-trace` records layout and per-pair drawing counts, including pairs hidden by limits. Check `filtered`, `drawn`, `visible`, `hidden_by_view` and `initial_status`. Match the ribbon's `data-alignment-id`, `data-pair`, `data-paf-line`, `data-native-strand` and `data-display-strand` with the corresponding run. A flipped display does not alter the native interval. Keep the tables and SVG alongside a raster export.

## Local analysis

Omit `--centromeres` to skip it. After the FASTAs, use bare `--centromeres` to run EasyCen, or supply a normalized TSV with columns `species`, `sequence_id`, `start_native`, `end_native` (0-based, half-open). Use exact assembly labels. Positive regions require ModDotPlot self matrices. Missing self matrices require sequence FASTAs. Keep the linked HTML files and the sibling `*.multi_synteny.centromere_data` directory together.

For an independent window, run `AutoKaryoScope region --manifest examples/region.json -o window.html`, or add `--region-manifest examples/region.json` to the overview example. A row's `species` identifies its assembly for external calls and defaults to its display label. PAF paths in the manifest are relative to that file. A row's coordinates are 0-based, half-open. Each adjacent pair specifies a PAF and `space` (`genome` or `window`), external links, or an explicit skip. See `region --help`, `region-plate --help`, `annotate --help` and `centromere-details --help` for additional workflows.

A region can read an unfiltered PAF independently of the overview. In `*.audit.json`, `inputs` records the row pair, coordinate space, path, SHA-256 and counts where applicable. Distinguish `skipped`, `empty`, `not_drawn` and `drawn`. Region and flank readers validate the core PAF fields and supplied paths. Missing CIGARs cannot provide exact links. SyRI preflight additionally requires an explicit =/X path. Supply all tab-separated BED coordinates. Region plates identify comparisons by the unordered pair of assembly, sequence and native interval, independent of local row IDs.

Indexed FASTA window extraction uses samtools. Centromere profiling can also stream the FASTA if samtools or the sibling index is absent. Temporary indexes are built beside temporary symlinks, leaving the input's sibling index unchanged. Allow temporary space and symlink support. Imported self and cross matrices must match their native candidate axes, boundaries, shape, bins and missing cells. Use explicit assembly labels for ambiguous sequence names. Structural checks cannot prove how a matrix was generated.

An exact registered sequence name takes precedence over a chunk alias. In the repeat audit, compare `unknownSequenceRecords`, `outsideWindowRecords`, `assignedRecords` and `windowAssignments`. One record may hit several windows. Flank comparisons include `partner_selection` and `flank_bp`. Keep candidate and matrix shards together when publishing an atlas. Refreshing a standard overview can inline reusable matrices, increasing page size. Check reported exclusions and recompute incompatible matrices from the original assemblies.

## Reproducing older analyses

Historical aliases `original` and `full` select the current `synteny-guided` and `information-constrained` implementations. For an exact rerun retain the original executable, environment, command, configuration, assemblies, PAFs and external results. Changes to placement ranking, admission, local protection and drawing limits can alter the selected rows even under the same method name. See [VCF migration](external-sv.md#vcf-coordinates-and-filters) before reusing caller files.

## Reruns

Check the process exit status, the current `*.run_manifest.json` run ID, `status=complete` and its output list before reading results. `*.filtered_blocks.tsv` contains the drawn alignments with strand and PAF provenance. `*.imported_sv.json` exists only for external evidence. The overview is `*.multi_synteny.html`.

After analysis starts, a same-prefix rerun archives known prior products under `.autokys-history/<run-id>/previous/`. Handled failures record `failed` and move partial products to `failed/`. A hard interruption can leave `running`. Usage errors before analysis leave existing runs untouched. Avoid using a reserved output path as an input. Use different prefixes for concurrent runs and when reading files from another result directory.

Automatic PAF reuse requires verified input, mapper, command and output fingerprints in a `.cache.json` sidecar. Old unverifiable files require a new prefix, explicit `--pafs` or `--force` to back them up and regenerate. Explicit PAFs bypass automatic cache reuse. Verify their original assembly versions independently.

## Input and output safety

Choose a new file for `--write-config-template` and `--print-effective-config PATH`. For inspection without a file use `--print-effective-config` at the end of the command. CLI assembly paths and PAFs take precedence over their corresponding JSON defaults. Avoid specifying two spellings of the same input on the command line. Use a fresh prefix when using a previous product as an input. Failed runs identify the archived diagnostics in stderr and the run manifest.

For `region atlas`, match the inventory species exactly to `species` on each regional row. The separate `label` is for display. To use `annotate`, place the full genome overview and the local atlas in a separate bundle as `dolphin.overview.html` and `dolphin.html` (legacy filenames for any species). Preserve sibling pages referenced by the atlas. The local file must contain an atlas catalog, not a single region page. `centromere-details` also accepts custom filenames via `--overview` and `--complex`. Use a new output directory outside the input bundle. These annotations are caller-supplied candidates.
