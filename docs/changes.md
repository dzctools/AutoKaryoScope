# Changes in 1.3.0rc19

Unpublished local candidate. Automatic `synteny-guided` remains the default. Experimental recovery remains off.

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
