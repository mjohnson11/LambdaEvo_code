# Conda Environments

`basic_data_analysis_mamba.yml` is the **default environment** used for all scripts and notebooks in this repository unless listed below.

To recreate an environment:

```bash
conda env create -f envs/<env_name>.yml
```

## Scripts and Notebooks Using Other Environments

### `breseq_env.yml` (`breseq=0.40.2`, `isescan=1.7.3`, `blast=2.17.0`)
- `WGS_Pipeline/references/run_isescan.sh` (`isescan.py`, `breseq CONVERT-REFERENCE`)
- `WGS_Pipeline/scripts/run_breseq_round_1.py` (`breseq`)
- `WGS_Pipeline/scripts/run_gd_merge.py` (`gdtools merge`)
- `WGS_Pipeline/scripts/run_breseq_round_2.py` (`breseq`)

### `bio_mappy.yml` (`mappy=2.31`, `pysam=0.24.1`, `blast=2.17.0`)
- `plotting_etc/supp_recomb_figure.ipynb` (`mappy`)
- `plotting_etc/T0_lib_composition_alignment_method.ipynb` (`mappy`)
- `WGS_Pipeline/scripts/count_codon_frequencies.py` (`pysam`)
- `WGS_Pipeline/notebooks/misalignment_work.ipynb` (`blastn` — also available in `breseq_env`)

### `codfreq_env.yml` (`codfreq==0.2`, `samtools=1.25`, `pysam=0.24.1`)
- `WGS_Pipeline/scripts/run_sam2codfreq.py` (`sam2codfreq`, `samtools`)

### `umap_env.yml` (`umap-learn==0.6.0`)
- `plotting_etc/supp_umap_diversity_figure.ipynb` (`umap-learn`)

## Notes
- `WGS_Pipeline/scripts/kmer_counter2.py` was run on the cluster and requires the `ahocorasick_rs` Python package (not included in the local environments exported here).
- `plotting_etc/making_figure1_v2.ipynb` composites the final PDF using `svgutils`, `svglib`, `reportlab`, and macOS `swift` (CoreGraphics).
- Exported with `conda env export --no-builds` with local `prefix:` lines removed.
