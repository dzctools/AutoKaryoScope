<p align="center">
  <img src="docs/assets/synteny-banner-header-centromeres.svg" alt="AutoKaryoScope: two schematic chromosomes with gold centromere markers, conserved synteny ribbons and a local inversion" width="100%">
</p>

<p align="center">
  <a href="#quick-start"><strong>Quick Start</strong></a> &nbsp; / &nbsp;
  <a href="#demo"><strong>Interactive Demos</strong></a> &nbsp; / &nbsp;
  <a href="#parameters"><strong>Parameters</strong></a> &nbsp; / &nbsp;
  <a href="#configuration-file"><strong>Configuration</strong></a> &nbsp; / &nbsp;
  <a href="#citation"><strong>Citation</strong></a>
</p>

# AutoKaryoScope

**Chromosome-scale comparisons, in an interactive view.**

AutoKaryoScope (AutoKyS) compares two or more chromosome assemblies. It filters alignments between adjacent genomes, draws interactive synteny maps and local regions, and can overlay centromeres and structural variants from external callers. A reverse alignment shows orientation; it does not by itself establish an inversion.

| Compare | Inspect | Export |
| :--- | :--- | :--- |
| Two or more ordered assemblies | Focus regions and reverse chromosome orientation | SVG, PNG and PDF |
| Reuse PAF or align FASTA with minimap2 | Inspect alignment coordinates and SV-colored links | Interactive HTML and tabular reports |

[**Release v1.3.0rc24**](https://github.com/dzctools/AutoKaryoScope/releases/tag/v1.3.0rc24) | [User guide](docs/usage.md) | [中文使用说明](docs/使用说明.md) | [Changes](docs/changes.md)

**What changed since rc21?** Guided ASA still runs by default, and the viewer still draws up to 10,000 blocks per adjacent pair. Partner ranking, cleanup and input validation have changed, so the retained rows can differ. rc24 fits crowded chromosome rows within the plot and preserves sequence names starting with `#` in indexes, size tables and regional PAFs. **Regenerate HTML from your original inputs** to apply these fixes.

## Quick Start

Use Python 3.10 or newer (3.12 recommended). The source includes small example inputs and the `AutoKyS20` shortcut.

```bash
git clone --depth 1 --branch v1.3.0rc24 https://github.com/dzctools/AutoKaryoScope.git
cd AutoKaryoScope
python -m pip install ".[plots]"
AutoKaryoScope --version
```

Alternatively, from the source directory run `conda env create -f environment.yml` and `conda activate autokys`. This also installs minimap2. The [wheel](https://github.com/dzctools/AutoKaryoScope/releases/download/v1.3.0rc24/autokaryoscope-1.3.0rc24-py3-none-any.whl) installs the standard command, without the source examples or shortcut.

### Try the bundled example

```bash
AutoKaryoScope examples/A.fai examples/B.fai --genome-labels A,B --pafs examples/AB.paf \
  --sv-caller-file examples/events.tsv --sv-caller-file examples/calls.vcf \
  --prefix overview --title "Synthetic example of imported structural variants" -o demo
```

Open `demo/overview.multi_synteny.html`. The three ribbons show alignments. **Records** lists two synthetic events imported from files: a two-sided inversion and a reference-only deletion. Neither was inferred from the ribbons. Omit both `--sv-caller-file` options for synteny alone. This example needs no external tools.

From source, replace `AutoKaryoScope` with `python AutoKaryoScope.py`. For a local window, run `AutoKaryoScope region --manifest examples/region.json -o window.html`.

### Compare your assemblies

```bash
# Align FASTA inputs with minimap2
AutoKaryoScope ref.fa query.fa --threads 8 -o map

# Reuse an existing PAF
AutoKaryoScope ref.fa.fai query.fa.fai --pafs pair.paf -o pair

# Compare G1-G2, G2-G3 and G3-G4 in order
AutoKaryoScope --genomes genome1.fa genome2.fa genome3.fa genome4.fa \
  --genome-labels G1,G2,G3,G4 --pafs G1_vs_G2.paf,G2_vs_G3.paf,G3_vs_G4.paf \
  --block-limit 8000 --prefix four_genomes -o four
```

Supply one PAF per adjacent pair, with the **earlier assembly as target** and the later one as query. With existing PAFs, use FASTA, FAI, two-column `.sizes` or [BED chromosome sizes](docs/usage.md#inputs). For IDs such as `#chrB`, use FASTA or tab-separated FAI/size tables, not BED. Every nonblank PAF line must be a record. For assemblies with short scaffolds, review `--min-chr-len` (default 3,000,000 bp) before adjusting alignment filters.

## Parameters

### Choose a filter

Use one `--filter-method` value. The legacy `--asa-method` selector still works; do not set both on the same command line or in the same JSON configuration. Do not combine automatic filtering with `--no-auto-tune-paf`.

| Goal | `--filter-method` | What it does |
| --- | --- | --- |
| Standard comparison | `asa` (default) or `synteny-guided` | Tunes thresholds by guided simulated annealing. |
| Reduce rows without fitting a model | `coverage-greedy` | Removes rows with low evidence cost first. |
| Reduce rows by clustering | `ml` | Fits two clusters independently for each adjacent pair. |
| Constrain retained evidence | `information-constrained` or `synteny-constrained` | The latter also tests a backbone proposal. |
| Compare search strategies | `greedy`, `random`, `coordinate` | Changes the threshold search, not the drawing strategy. |
| Apply fixed cutoffs | `manual` | Uses manual thresholds such as `--min-identity` and `--min-mapq`. |
| Inspect all admitted rows | `none` | Skips filtering and cleanup, including deduplication. Drawing caps still apply. |

**Guided ASA defaults:** each adjacent comparison starts independently with `--seed 0`. With `--max-partners-per-chr 4 --partner-cap-mode both`, each chromosome must rank among the other's top four partners. Ranking uses the smaller of the two merged alignment spans (union length on each axis), not block count. To inspect excluded partners, compare a separate run with `--max-partners-per-chr 0`. This can also admit weak matches. See [partner ranking](docs/usage.md#short-scaffolds-and-chromosome-partners).

Sequence selection and an explicit `--min-block` apply before automatic filtering. For guided ASA, [experimental local recovery](docs/usage.md#experimental-local-recovery) is off by default. Additional alignments can include false matches.

### Target a 20% reduction

```bash
AutoKaryoScope ref.fai query.fai --pafs pair.paf \
  --filter-method coverage-greedy --min-reduction 0.20 --no-block -o reduced

# Same preset from the unpacked source, with fixed filtering and drawing options
python AutoKyS20 ref.fai query.fai --pafs pair.paf -o shortcut

# Alternative: fit two clusters per comparison
AutoKaryoScope ref.fai query.fai --pafs pair.paf \
  --filter-method ml --min-reduction 0.20 --protection balanced --no-block -o clustered
```

Only `coverage-greedy` and `ml` use `--min-reduction` (default 0.20) and `--protection`. The target is a fraction of admitted rows per pair, **not a guarantee**. Deduplication counts; hiding rows in the viewer does not. Check `reduction`, `reduction_met` and `stop_reason` in `*.auto_tune_report.tsv`.

- `balanced` (default) and `strict` enforce pre-drawing coverage constraints. Strict also protects all qualifying independent local alignments.
- `target-first` is experimental and **ML only**. It can drop below 95% evidence retention. Retention measures input coordinates, not biological accuracy. See [reduction rules](docs/usage.md#reduction-targets).

### Control drawing separately

| Option | Effect after filtering |
| --- | --- |
| `--block-limit 8000` | Draw at most 8,000 blocks per adjacent pair. The cap is on by default; `-block` is no longer required. |
| `--block-strategy length` | Prefer longer alignments (default). |
| `--block-strategy coverage` | Favor representation of sequence ends and alignment paths. This is not the `coverage-greedy` filter. |
| `--no-block` | Disable only the standard per-pair cap. |
| `--max-blocks N` | Limit the whole plot across pairs. Zero disables this limit. |
| `--no-block --no-cap-to-target-blocks --max-blocks 0` | Clear all drawing caps, including those set in JSON. |

For crowded rows, `--gap-ratio 0` allows neighboring bars to touch. Increase `--width` to inspect very short sequences. The toolbar flags reduced spacing and subpixel bars. See [layout checks and SVG metadata](docs/usage.md#checking-the-result).

To reproduce rc19's explicit `-block` budget, use `--block-limit 5000 --block-strategy length`. Large uncapped views may require more browser memory.

### Centromeres and external SV calls

```bash
# Run EasyCen on FASTA, or import existing candidates
AutoKaryoScope ref.fa query.fa --centromeres -o predicted
AutoKaryoScope ref.fa query.fa --centromeres candidates.tsv -o imported_centromeres

# Run installed callers as separate layers
AutoKaryoScope ref.fa query.fa --sv-caller paftools --threads 8 -o paftools_run
AutoKaryoScope ref.fa query.fa --sv-caller syri --sv-caller svim-asm -o called

# Import completed calls without running a caller
AutoKaryoScope ref.fa query.fa --sv-caller-file calls.vcf --sv-caller-file-format vcf -o imported
AutoKaryoScope ref.fa query.fa --sv-caller-file variants.vcf \
  --sv-caller-file-format svim-asm-vcf -o imported_sv
```

Omit `--centromeres` to skip centromere analysis. The bare flag requires EasyCen. See [TSV columns, matrices and linked files](docs/usage.md#local-analysis).

Repeat `--sv-caller` to run multiple installed tools or `--sv-caller-file` to read multiple existing results. External callers need FASTA even when PAFs are supplied. The [12 adapters](docs/external-sv.md#validation-scope) have different test coverage. An empty overlay does not establish absence of variants.

**Migrating from rc15:** native SV screening (`--detect-sv`, `--sv-mode`, `--sv-caller autokys`) and the `autokys-summary` importer are no longer supported. Reverse orientation alone is not an inversion call. See [external caller dependencies](docs/external-sv.md) and [SV import formats](docs/sv-import/README.md).

## Configuration File

```bash
AutoKaryoScope --write-config-template settings.json
AutoKaryoScope examples/A.fai examples/B.fai --pafs examples/AB.paf \
  --config settings.json --block-limit 8000 -o configured
```

Choose a new filename for the template. Edit `parameters` and `colors` in JSON; explicit command-line values take precedence. Append `--print-effective-config` to inspect the settings before running. See [drawing and configuration](docs/usage.md#drawing-and-configuration).

## Output Files

| File | Contents |
| --- | --- |
| `*.multi_synteny.html` | Interactive overview. Keep linked centromere pages and their data directory together. |
| `*.all_filtered_blocks.tsv` | All rows retained after filtering and cleanup, before drawing limits. |
| `*.filtered_blocks.tsv` | Rows shown in the initial view. |
| `*.drawing_summary.tsv` | Filtered, drawn and hidden counts per adjacent pair. |
| `*.auto_tune_report.tsv` | Automatic filtering decisions and reduction status. |
| `*.run_manifest.json` | Run status and output inventory. |

Use `AutoKaryoScope --help-all` for all options. See [the reporting guide](docs/usage.md#checking-the-result) for diagnostics. Keep the original PAF for provenance.

## Demo

Two historical interactive HTML demos (generated with earlier versions) are included directly in this repository, so users can open them without downloading the large demo data package.

### Demo 1: seal, sea lion, and walrus

Repository path:

```text
demo/seal_hailion_waruls/seal_hai_lion_walrus.multi_synteny.html
```

Online preview:

[Open demo: seal_hai_lion_walrus.multi_synteny.html](https://htmlpreview.github.io/?https://github.com/dzctools/AutoKaryoScope/blob/main/demo/seal_hailion_waruls/seal_hai_lion_walrus.multi_synteny.html)

### Demo 2: 5 animals

Repository path:

```text
demo/5animals/animal_5species_test9_block10000.multi_synteny.html
```

Online preview:

[Open demo: animal_5species_test9_block10000.multi_synteny.html](https://htmlpreview.github.io/?https://github.com/dzctools/AutoKaryoScope/blob/main/demo/5animals/animal_5species_test9_block10000.multi_synteny.html)

Large demo resources are distributed separately from the source code so that the software package remains lightweight. Download the complete demo package, including compressed PAF files and generated result reports, from GitHub Releases:

```text
https://github.com/dzctools/AutoKaryoScope/releases/tag/demo-data-v1.0.1
```

Direct demo package asset:

```text
https://github.com/dzctools/AutoKaryoScope/releases/download/demo-data-v1.0.1/AutoKaryoScope_demo.zip
```

The direct demo package provides data for 10 animal genomes. The 5-animal HTML demo included in this repository uses the first five genomes from this dataset as a lightweight example. The order from first to last is also the adjacent PAF order used by `--pafs`.

```text
GCA_030062865.2
GCF_951394435.1
GCF_949774975.1
GCF_964270905.1
GCF_964374135.1
GCF_963455315.2
GCF_039906515.1
GCF_937001465.1
GCF_963924675.1
GCF_008692025.1
```

`Neophocaena_sunameri` is our newly assembled T2T genome and has not yet been published, so the genome assembly itself is not included in this repository. The seal, sea lion, and walrus genomes used for the seal/sea-lion/walrus demo are also T2T genomes from our ongoing manuscript and will be released after the manuscript is accepted.

## Citation

Please acknowledge AutoKaryoScope and link to this repository. Report the software version, assemblies, filter method, seed, drawing limits and external caller versions.
