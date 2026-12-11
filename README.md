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

AutoKaryoScope is a Python toolkit for drawing pairwise and multi-genome synteny maps from genome FASTA/FAI/BED records and PAF alignments. Explore chromosome correspondences, inspect rearrangement-like patterns, and compare T2T and non-T2T assemblies.

| Compare | Inspect | Export |
| :--- | :--- | :--- |
| Two or more ordered assemblies | Focus regions and reverse chromosome orientation | SVG, PNG and PDF |
| Reuse PAF or align FASTA with minimap2 | Inspect alignment coordinates and SV-colored links | Interactive HTML and tabular reports |

The opening graphic is a schematic, not an experimental result. Commands for prepared, unpublished source revisions are explicitly marked below.

---

## Quick Start

Clone only the current software snapshot from GitHub. This avoids downloading old large PAF files that may exist in repository history:

```bash
git clone --depth 1 https://github.com/dzctools/AutoKaryoScope.git
cd AutoKaryoScope
```

Large demo data and example PAF files are provided separately through GitHub Releases, not through the recommended software clone.

Create the recommended conda environment:

```bash
conda env create -f environment.yml
conda activate synteny_plot
```

Install the package in editable mode:

```bash
pip install -e .
```

Unless necessary, please use the default parameters whenever possible. AutoKaryoScope uses one unified input style for both two-genome and multi-genome analyses: provide two or more files with `--genomes`, and provide adjacent PAF files with `--pafs`.

Run a two-genome example from an existing PAF:

```bash
python AutoKaryoScope.py \
  --genomes genomeA.fa genomeB.fa \
  --genome-labels Genome_A,Genome_B \
  --pafs A_vs_B.paf \
  -o ./autokaryoscope_out \
  --prefix A_vs_B
```

Run a multi-genome example:

```bash
python AutoKaryoScope.py \
  --genomes genome1.fa genome2.fa genome3.fa genome4.fa \
  --genome-labels G1,G2,G3,G4 \
  --pafs G1_vs_G2.paf,G2_vs_G3.paf,G3_vs_G4.paf \
  -o ./autokaryoscope_out \
  --prefix four_genomes \
  --title "Four-genome synteny"
```

When existing PAF files are provided, `--genomes` can use FASTA, samtools `.fai`, or BED-like chromosome coordinate files for synteny plotting. Full FASTA files are required for automatic minimap2 alignment, external SV callers, and sequence-based inversion verification.

```bash
python AutoKaryoScope.py \
  --genomes genome1.fa.fai genome2.fa.fai genome3.fa.fai genome4.fa.fai \
  --genome-labels G1,G2,G3,G4 \
  --pafs G1_vs_G2.paf,G2_vs_G3.paf,G3_vs_G4.paf \
  -o ./autokaryoscope_out \
  --prefix four_genomes \
  --title "Four-genome synteny"
```

BED-like input requires at least three columns: chromosome name, start coordinate, and end coordinate.

For large datasets or ordinary desktop computers, use block-limited mode:

```bash
python AutoKaryoScope.py \
  --genomes genome1.fa genome2.fa genome3.fa genome4.fa \
  --genome-labels G1,G2,G3,G4 \
  --pafs G1_vs_G2.paf,G2_vs_G3.paf,G3_vs_G4.paf \
  -o ./autokaryoscope_out \
  --prefix four_genomes_block8000 \
  -block \
  --block-limit 8000
```

Open the output HTML file in a browser:

```text
autokaryoscope_out/<prefix>.multi_synteny.html
```

The SV-caller example below targets prepared revision `8b9f0ec`; SV-file import requires `cdf9014`. The centromere workflow described below targets the newer **rc15 candidate**, revision `1475eda`. These source updates have not yet been published in this repository. Updating this README does not update the software.

Run SV callers and load existing centromere annotations:

```bash
python AutoKaryoScope.py \
  --genomes genome1.fa genome2.fa genome3.fa genome4.fa \
  --genome-labels G1,G2,G3,G4 \
  --pafs G1_vs_G2.paf,G2_vs_G3.paf,G3_vs_G4.paf \
  -o ./autokaryoscope_out \
  --prefix four_genomes_block8000 \
  -block \
  --block-limit 8000 \
  --sv-caller syri \
  --sv-caller svim-asm \
  --centromeres centromeres.tsv
```

Supported SV callers in the prepared revision include `autokys` (built-in candidate screening), `syri`, and `svim-asm`. Repeat `--sv-caller` to run multiple callers; results are retained separately, not merged into consensus calls. Install external callers and their dependencies separately.

### Centromere analysis

**rc15 candidate only:** centromere analysis is opt-in. Choose one of the following:

```bash
# Synteny only; skip centromere analysis
AutoKaryoScope A.fa B.fa

# Run installed EasyCen, then compute matrices and produce linked HTML
AutoKaryoScope A.fa B.fa --centromeres

# Import existing candidates, then compute matrices and produce linked HTML
AutoKaryoScope A.fa B.fa --centromeres centromeres.tsv
```

The bare `--centromeres` option requires genome FASTA files and an installed EasyCen executable. ModDotPlot 1.0.1 is required in the AutoKyS Python environment to calculate self-similarity matrices; missing dependencies or failed calculations are reported as errors. Supplied valid precomputed self matrices may be reused with `--centromere-matrices matrices.json` together with `--centromeres`. Keep the generated output directory and its companion data together when moving or viewing the result.

For existing predictions, `centromeres.tsv` requires a header and at least four Tab-separated columns:

```tsv
species	sequence_id	start_native	end_native
A	chr1	1000000	2500000
B	chr1	1200000	2800000
```

`species` must match the assembly labels and `sequence_id` the corresponding FASTA sequence ID. Coordinates are **0-based and half-open**. With labels `G1,G2,G3,G4` in the four-genome command above, replace `A` and `B` accordingly. For FAI/BED inventories with existing PAF files, the candidate retains legacy coordinate-only behavior; FASTA is needed for sequence-based heatmaps. EasyCen candidates are predictions, not confirmed centromere locations.

You can plot existing SV results without rerunning the caller (requires prepared source revision `cdf9014`):

```bash
AutoKaryoScope --genomes A.fa B.fa --sv-caller-file variants.vcf --sv-caller-file-format svim-asm-vcf -o result
```

For supported callers, file structures, coordinate conventions and multi-file examples, read the **[documentation](docs/README.md)** and the **[SV import guide](docs/sv-import/README.md)**.

## Demo

Two lightweight interactive HTML demos are included directly in this repository, so users can open them without downloading the large demo data package.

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

## Recommended Workflow Before Running

### 1. For multi-genome analysis, run minimap2 yourself first

For multi-species datasets, it is recommended to generate PAF files before running AutoKaryoScope. This makes the plotting step reproducible and easier to parallelize.

Recommended minimap2 command:

```bash
minimap2 -x <preset> --secondary=no --cs -c --eqx -t <threads> target.fa query.fa > output.paf
```

Common presets:

```text
asm5   closely related assemblies
asm10  moderately diverged assemblies
asm20  more diverged assemblies
```

For `N` genomes, provide `N - 1` PAF files. The PAF files must match adjacent genome pairs in the same order:

```text
genome1.fa genome2.fa genome3.fa genome4.fa
G1_vs_G2.paf,G2_vs_G3.paf,G3_vs_G4.paf
```

The PAF file names themselves are not used to determine the genome relationship. They can have any name, but the order passed to `--pafs` must follow the adjacent genome order exactly:

```text
--genomes G1.fa G2.fa G3.fa G4.fa
--pafs   first_pair.paf,second_pair.paf,third_pair.paf

first_pair.paf  = G1 vs G2
second_pair.paf = G2 vs G3
third_pair.paf  = G3 vs G4
```

### 2. Limit block number for large HTML output

By default, AutoKaryoScope does not force a fixed final block limit. It tries to keep the best syntenic matches after optimization. For large or noisy datasets, this can produce very large HTML files.

If your computer has limited memory or the browser is slow, use:

```bash
-block --block-limit 8000
```

In block-limited mode, the algorithm first searches for a good syntenic solution, then uses rollback and cleanup steps to reduce noisy links and cap the result near the requested block count.

Recommended starting value:

```text
8000 blocks per adjacent genome pair
```

Increase this value for publication-quality dense figures, or decrease it for faster interactive browsing.

### 3. Try the demo HTML

This repository can include a demo HTML result file. Open it directly in a browser to test the interface and interactive operations:

```text
demo/*.html
```

If the demo file is hosted online, open the provided GitHub Pages or release link in your browser.

### 4. Test with example PAF files

Example PAF files used in our tests can be provided through a release, cloud storage link, or project data directory. After downloading them, run AutoKaryoScope with `--pafs`.

Expected layout for a multi-genome test:

```text
data/
  genome1.fa
  genome2.fa
  genome3.fa
  G1_vs_G2.paf
  G2_vs_G3.paf
```

Command:

```bash
python AutoKaryoScope.py \
  --genomes data/genome1.fa data/genome2.fa data/genome3.fa \
  --genome-labels G1,G2,G3 \
  --pafs data/G1_vs_G2.paf,data/G2_vs_G3.paf \
  -o ./test_out \
  --prefix test
```

## What This Software Can Do

AutoKaryoScope can:

- Draw two-genome and multi-genome synteny maps.
- Use existing PAF files or automatically run minimap2.
- Compare adjacent genomes in a user-defined order.
- Build chromosome-scale dominant synteny skeletons.
- Automatically optimize PAF filtering parameters with an optimizer-inspired algorithm.
- Reduce non-dominant noisy chromosome-pair links.
- Annotate inversion, fusion, translocation, insertion, and deletion-like events.
- Focus on selected chromosomes in the HTML viewer.
- Flip chromosome direction interactively.
- Adjust chromosome colors manually in the browser.
- Export the current browser view as SVG, PNG, or PDF.
- Configure default colors and parameters through JSON.

The tool is useful for chromosome-scale comparative genomics, T2T/non-T2T comparison, assembly inspection, multi-species chromosome conservation, and structural variation visualization.

## Environment

The recommended environment is provided in `environment.yml`.

```yaml
name: synteny_plot
channels:
  - bioconda
  - conda-forge
  - defaults
dependencies:
  - python>=3.8
  - minimap2
  - pip
  - pip:
    - -e .
```

Install with:

```bash
conda env create -f environment.yml
conda activate synteny_plot
```

If you already have a Python environment:

```bash
pip install -e .
```

`minimap2` is required only when the software is asked to generate PAF files automatically. If you provide `--pafs`, minimap2 is not required during plotting.

## Output Files

The output directory contains files such as:

```text
<prefix>.multi_synteny.html
<prefix>.filtered_blocks.tsv
<prefix>.chr_pair_block_counts.tsv
<prefix>.chromosome_correspondence.tsv
<prefix>.preset_selection_report.tsv
<prefix>.auto_tune_report.tsv
<prefix>.optimizer_selected_steps.tsv
<prefix>.optimizer_trace.pdf
<prefix>.final_noise_filter_report.tsv
<prefix>.sv_summary.tsv
```

Important files:

- `multi_synteny.html`: main interactive result.
- `filtered_blocks.tsv`: final blocks used for drawing.
- `chromosome_correspondence.tsv`: dominant chromosome correspondence table.
- `auto_tune_report.tsv`: full automatic filtering history.
- `optimizer_selected_steps.tsv`: selected optimizer and rollback steps.
- `final_noise_filter_report.tsv`: non-dominant noise filtering report.
- `sv_summary.tsv`: structural variation summary.

## HTML Viewer

The HTML viewer supports:

- Zooming and scrolling in the browser.
- Selecting chromosomes for focused display.
- Showing only the selected chromosome and its corresponding adjacent chromosome.
- Flipping chromosome direction.
- Coloring chromosomes manually.
- Showing SV-colored synteny links.
- Exporting the current view to SVG, PNG, or PDF.

The output is self-contained and can usually be opened without a web server.

## Configuration File

AutoKaryoScope supports a JSON configuration file for default parameters and colors.

Generate a template:

```bash
python AutoKaryoScope.py --write-config-template configure.example.json
```

Run with a configuration file:

```bash
python AutoKaryoScope.py \
  --config configure.json \
  --genomes genome1.fa genome2.fa genome3.fa \
  --pafs G1_vs_G2.paf,G2_vs_G3.paf \
  -o ./out
```

Example structure:

```json
{
  "parameters": {
    "width": 3500,
    "height": 0,
    "margin_left": null,
    "margin_right": 70,
    "min_chr_len": 3000000,
    "min_block": 50000,
    "min_mapq": 60,
    "min_identity": 0.9,
    "max_partners_per_chr": 4,
    "final_noise_filter": true
  },
  "colors": {
    "page_background": "#ffffff",
    "text_color": "#111827",
    "chromosome": "#1a2847",
    "link_forward": "rgba(180, 180, 180, 0.50)",
    "link_reverse": "rgba(214, 120, 95, 0.62)",
    "sv_colors": {
      "SYN": "#b0b0b0",
      "INV": "#dc2626",
      "FUSION": "#dc2626",
      "TRANS": "#dc2626",
      "INS": "#16a34a",
      "DEL": "#f59e0b"
    }
  }
}
```

Command-line arguments override values in the configuration file.

For example:

```bash
python AutoKaryoScope.py --config configure.json --width 5000 ...
```

Here `--width 5000` overrides the width stored in `configure.json`.

## Automatic Filtering Algorithm

The automatic mode is enabled by default:

```bash
--auto-tune-paf
```

The algorithm:

1. Parses raw PAF blocks.
2. Removes low-quality chromosomes before skeleton construction.
3. Builds dominant chromosome-pair skeletons.
4. Initializes filtering parameters from dominant representative blocks.
5. Uses optimizer-inspired parameter search.
6. Rolls back when noisy links increase too much.
7. Runs single-parameter cleanup near the block limit.
8. Applies final non-dominant chromosome-pair noise filtering.
9. Annotates SV events and writes the HTML viewer.

The initialization step is designed to start from reliable chromosome-scale matches, not from arbitrary local blocks.

## ASA Redesign: Release Candidate

> **Availability:** the descriptions and `--asa-method` options in this section refer to the local **1.3.0rc13 final candidate**, revision `11a4eb2`. This candidate has not been published in this repository; the current GitHub software does not yet provide these options. Updating this README does not change the installed software.

AutoKyS selects alignment blocks separately for each adjacent genome pair. The candidate provides three approaches:

| Mode | Role | Method |
| --- | --- | --- |
| `synteny-guided` | CLI default | Builds dominant chromosome-pair correspondences and uses simulated annealing to tune filtering based on synteny and coverage. |
| `information-constrained` | Experimental | Deduplicates redundant alignment evidence and searches threshold combinations subject to information-retention and independent local-alignment protection constraints. |
| `synteny-constrained` | Experimental | Adds a dominant-pair skeleton proposal to the same constrained search, while considering alternatives across chromosome pairs and protected alignments outside the skeleton. |

Use a mode explicitly with the candidate software:

```bash
AutoKaryoScope --genomes A.fa B.fa --pafs AB.paf --asa-method synteny-constrained -o result
```

The constrained approaches measure coverage as interval unions and, for usable CIGAR alignments, distinct strand-specific paired coordinates. Records without usable CIGAR are assessed separately using an endpoint-based proxy; this is not equivalent to exact paired-base evidence. They protect qualifying independent local alignments and supported chromosome pairs, evaluate a finite set of length, identity and mapping-quality thresholds, and choose a feasible proposal with fewest retained records. If no proposal qualifies, the deduplicated input is returned.

The candidate defaults are `--asa-retention 0.95` and `--asa-pair-support 0.10` for the constrained modes. These are configurable empirical settings, not proof of universal optimality. The retention baseline is admitted input after chromosome selection and an explicitly requested minimum block length; it is **not ground truth**. A downstream display limit such as `-block --block-limit` can hide retained evidence.

**Interpretation and validation:** preserving input information does not establish that a mapping is biologically correct, and no filter can recover relationships missing from upstream alignment. The constrained modes are experimental; comparisons have shown trade-offs, including retention of incorrect competing mappings, and do not establish general accuracy superiority over the default. The combined `synteny-constrained` mode needs its own same-input independent benchmark before broad performance claims. Review the output traces and independently validate candidate rearrangements.

## Manual Parameter Control

Disable automatic tuning:

```bash
--no-auto-tune-paf
```

Then manually set filtering parameters:

```bash
python AutoKaryoScope.py \
  --genomes g1.fa g2.fa g3.fa \
  --genome-labels G1,G2,G3 \
  --pafs g1_g2.paf,g2_g3.paf \
  --no-auto-tune-paf \
  --min-identity 0.90 \
  --min-block 50000 \
  --min-mapq 30 \
  --min-pair-aln 1000000 \
  --min-pair-blocks 2 \
  -o ./manual_out
```

Example strict setting:

```bash
--no-auto-tune-paf \
--min-identity 0.95 \
--min-block 500000 \
--min-mapq 50
```

Example loose setting:

```bash
--no-auto-tune-paf \
--min-identity 0.80 \
--min-block 10000 \
--min-mapq 10
```

## Parameters

### Input and output

| Parameter | Description |
|---|---|
| `--genomes` | Two or more genome record files. Accepts FASTA, samtools `.fai`, or BED-like chromosome coordinate files. |
| `--genome-labels` | Comma-separated labels for `--genomes`. |
| `--pafs` | Comma-separated PAF files for adjacent genome pairs. For N genomes, provide N - 1 PAF files; for two genomes, provide one PAF file. |
| `-o`, `--outdir` | Output directory. |
| `--prefix` | Output file prefix. |
| `--title` | HTML title. |
| `--config` | JSON configuration file. |
| `--write-config-template` | Write a configuration template and exit. |

### Alignment

| Parameter | Description |
|---|---|
| `--threads` | Total minimap2 threads. |
| `--minimap2` | minimap2 executable path. |
| `--preset` | `auto`, `asm5`, `asm10`, or `asm20`. |
| `--force` | Regenerate minimap2 PAF files. |
| `--pair-workers` | Number of adjacent genome pairs processed in parallel. |
| `--tune-workers` | Number of workers used in parameter tuning. |

### Basic filtering

| Parameter | Description |
|---|---|
| `--min-chr-len` | Minimum sequence length retained as chromosome/scaffold. |
| `--auto-min-chr-len-floor` | Floor for automatic chromosome length filtering. |
| `--auto-min-chr-len-ratio` | Ratio for automatic chromosome length filtering. |
| `--min-block` | Minimum alignment block length. |
| `--min-mapq` | Minimum PAF MAPQ. |
| `--min-identity` | Minimum alignment identity. |
| `--min-pair-aln` | Minimum cumulative aligned length for chromosome pair. |
| `--min-pair-blocks` | Minimum block count for chromosome pair. |
| `--max-bottom-per-top` | Limit lower partners per upper chromosome. |
| `--max-blocks` | Maximum total blocks after filtering. |

### Automatic tuning and block limit

| Parameter | Description |
|---|---|
| `--auto-tune-paf` | Enable automatic PAF filtering. Default. |
| `--no-auto-tune-paf` | Disable automatic tuning and use manual thresholds. |
| `-block`, `--block` | Enable block-limited mode. |
| `--block-limit` | Block limit per adjacent genome pair in block-limited mode. |
| `--target-blocks` | Legacy compatibility option. New block-limited runs should use `-block --block-limit`. |
| `--target-blocks-per-pair` | Legacy compatibility option. New block-limited runs should use `-block --block-limit`. |
| `--target-chr-fill` | Target chromosome fill rate. |
| `--auto-rounds` | Number of automatic search rounds. |
| `--auto-min-block-values` | Candidate minimum block lengths. |
| `--auto-min-identity-values` | Candidate identities. |
| `--auto-min-mapq-values` | Candidate MAPQ values. |
| `--auto-min-pair-blocks-values` | Candidate chromosome-pair block counts. |
| `--auto-min-pair-aln-values` | Candidate chromosome-pair aligned lengths. |
| `--auto-min-coverage` | Minimum adjacent-pair coverage target. |

### Partner and noise filtering

| Parameter | Description |
|---|---|
| `--partner-cap-mode` | `upper`, `lower`, or `both`. |
| `--max-partners-per-chr` | Maximum partners retained per chromosome. |
| `--clean-weak-pairs` | Enable weak chromosome-pair cleaning. |
| `--no-clean-weak-pairs` | Disable weak chromosome-pair cleaning. |
| `--weak-pair-ratio` | Ratio threshold for weak pair removal. |
| `--min-weak-pair-blocks` | Minimum weak-pair block count. |
| `--final-noise-filter` | Enable final non-dominant noise filtering. Default. |
| `--no-final-noise-filter` | Disable final noise filtering. |
| `--final-min-pair-blocks` | Minimum pair blocks in final filtering. |
| `--final-keep-top-partners` | Number of top partners kept during final filtering. |
| `--final-min-block-ratio` | Minimum block ratio in final filtering. |
| `--final-min-fill-rate` | Minimum fill rate in final filtering. |
| `--final-noise-continuity-gap` | Continuity gap for noise filtering. |
| `--final-noise-borderline-ratio` | Borderline ratio for final noise filtering. |

### SV detection

| Parameter | Description |
|---|---|
| `--detect-sv` | Enable SV detection. Default. |
| `--no-detect-sv` | Disable SV detection. |
| `--min-inv-blocks` | Minimum blocks for inversion call. |
| `--min-inv-size` | Minimum inversion size. |
| `--min-fusion-support` | Minimum support for fusion call. |
| `--min-gap-size` | Minimum gap size for insertion/deletion-like event. |
| `--final-dominant-min-blocks` | Minimum dominant blocks for final SV-aware logic. |
| `--fill-mode-block-threshold` | Threshold for fill-mode behavior. |

### Layout and display

| Parameter | Description |
|---|---|
| `--order` | Genome/chromosome order: `synteny`, `input`, `name`, or `length`. |
| `--turn` | Manual chromosome turning/flipping specification. |
| `--width` | SVG canvas width. |
| `--height` | SVG canvas height. `0` means automatic. |
| `--margin-left` | Left margin. Useful for long species names. |
| `--margin-right` | Right margin. |
| `--top-y` | Top row y position. |
| `--row-gap` | Vertical distance between genome rows. |
| `--bar-height` | Chromosome bar height. |
| `--gap-ratio` | Gap ratio between chromosomes. |
| `--curvature` | Link curvature. |
| `--link-opacity` | Link opacity. |
| `--min-line-width` | Minimum link width. |
| `--max-line-width` | Maximum link width. |
| `--wide-ribbon-threshold` | Threshold for drawing wide ribbons. |

## Performance Tips

- Use existing PAF files for multi-genome projects.
- Use `-block --block-limit 8000` for large datasets.
- Increase `--min-chr-len` to remove small scaffolds.
- Use `--order input` when you want the plot to follow your input species order.
- Increase `--margin-left` if species names are clipped.
- For very large HTML files, reduce block limit or disable dense SV display.

## Citation

If this tool is useful for your work, please cite or acknowledge AutoKaryoScope and include the GitHub repository link.
