# AutoKaryoScope (AutoKyS) 1.3.0rc19

Unpublished local candidate for interactive comparison of chromosome assemblies. AutoKyS filters adjacent-genome alignments with ASA, displays synteny and local regions, and optionally overlays centromeres and **external** structural variant (SV) calls. The default is `synteny-guided`. [Experimental local recovery](docs/usage.md#experimental-local-recovery) is off by default. Use `--guided-local-recovery backbone` to inspect candidates supported by the backbone or `--guided-local-recovery combined` for broader recovery. Both can admit false matches. A reverse alignment records orientation only.

## Install and try

Use Python 3.10 or later (3.12 recommended). From the unpacked source directory, install with `python -m pip install ".[plots]"` or use `conda env create -f environment.yml` followed by `conda activate autokys`. Install minimap2 on PATH for FASTA alignment. The following synthetic example uses a supplied PAF and requires no external program.

```sh
AutoKaryoScope examples/A.fai examples/B.fai --pafs examples/AB.paf \
  --asa-method synteny-constrained --sv-caller-file examples/events.tsv \
  --block --block-limit 2 --prefix demo -o demo
```

Open `demo/demo.multi_synteny.html`. The drawing contains two ribbons. The imported interval remains available under **Records**. Remove the SV option for synteny alone. From a source checkout, `python AutoKaryoScope.py` also works as the entry point.

## Compare assemblies

```sh
AutoKaryoScope ref.fa query.fa --threads 8 -o map
AutoKaryoScope ref.fa query.fa --centromeres candidates.tsv -o centromeres
AutoKaryoScope ref.fa query.fa --sv-caller-file calls.vcf --sv-caller-file-format vcf -o imported
AutoKaryoScope ref.fa query.fa --sv-caller paftools --threads 8 -o called
```

For newly executed SV calls, install the selected external software first. The former AutoKyS native screen, including `--detect-sv` and `--sv-mode`, has been removed. Use the original software version to reproduce historical native-screen results.

- [Inputs, ASA modes, drawing limits and outputs](docs/usage.md)
- [VCF validation, external callers and migration](docs/external-sv.md)
- [中文使用说明和版本差异](docs/使用说明.md)
- [Changes in this candidate](docs/changes.md)
- [License](LICENSE)

Use `AutoKaryoScope --help-all` for the full option list. Run the regression suite from the source directory with `python -m unittest discover -s tests -v`. For reproducible analyses, report the version, ASA method, drawing limits, assembly versions and external caller versions.
