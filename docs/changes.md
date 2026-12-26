# Changes in 1.3.0rc21

Compared with rc20, the standard guided search, default drawing cap and experimental recovery defaults remain unchanged.

- Added a shared `--filter-method` selector, guided search alternatives, manual and pass-through modes. Legacy `--asa-method` remains available.
- Added direct paired-cost filtering and deterministic two-cluster filtering. Both use pre-display evidence budgets. The separate experimental ML target-first mode may go below 95% retention.
- Added per-pair reduction, protection and fallback records. See [usage](usage.md#reduction-targets) before interpreting a record count.
- Added the fixed `AutoKyS20` source launcher for a 20% reduction goal with no drawing cap.

# Changes in 1.3.0rc20

Unpublished local candidate. Automatic `synteny-guided`, its optimizer, local protection and recovery defaults are unchanged.

- Enable a final display limit of 10,000 blocks per adjacent genome pair. Use `--no-block` to turn off this limit. A positive `--max-blocks` or an enabled drawing target remains independent.
- Retain the rc19 length ranking by default. Add optional `--block-strategy coverage` for sequence and strand representatives. It can hide long or locally protected blocks and may cost more time.
- Save all filtered rows and the drawn subset in separate files. Report hidden and protected counts for every pair, including those with no plotted blocks.

## Earlier changes in 1.3.0rc19

Automatic `synteny-guided` remains the default. Experimental recovery remains off.

- Recheck mandatory PAF fields, exact CIGAR support and unrounded identity. Both constrained methods retain eligible short paths even when a weaker long row covers their coordinates.
- Distinguish empty admission sets from measurable retention in the per-pair reports.
- Require new files for configuration exports and protect input paths during reruns. Failed external jobs now identify the archived diagnostic files.
- Validate VCF status and INFO fields. Match region atlases to explicit species identifiers and support imported annotation tracks in current atlases.

See [usage](usage.md), [external calls](external-sv.md) and [中文说明](使用说明.md).

## Earlier changes in 1.3.0rc18

Local experimental candidate. The default remains automatic `synteny-guided` with local recovery off.

- Added [optional recovery](usage.md#experimental-local-recovery) for residual alignments with exact CIGAR paths. The `backbone`, `projection`, `path` and `combined` modes share the original admission and partner limits. Weaker evidence can add false matches. Use separate output directories when comparing methods.
- Added per-pair recovery reasons and separate reporting of recovered rows excluded by cleanup or drawing limits.
- Reduced repeated work during CIGAR parsing. A valid `M` still supplies coordinate pairing only. Unknown MAPQ 255 remains unavailable for ranking.

Record the exact version, command, configuration, assemblies and PAFs. For a historical rerun use the original installation. See [Chinese usage notes](使用说明.md).
