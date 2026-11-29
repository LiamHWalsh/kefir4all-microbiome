# Kefir4All: kefir microbiome analysis

Analysis code, data and figures for the Kefir4All manuscript.

## Structure

- **`scripts/unix_scripts/`** -- command-line pipeline run on the sequencing
  data: read pre-processing, assembly, binning and MAG classification,
  taxonomic and functional profiling, and strain profiling.
- **`scripts/r_scripts/`** -- R analysis and figure scripts, organised by
  pipeline stage (`03_mag_classification/`, `04_taxonomic_profiling/`,
  `05_functional_profiling/`, `06_strain_profiling/`, `07_metabolomics/`).
  [`scripts/README.md`](scripts/README.md) records the status of each figure.
- **`scripts/plotting/`** -- shared plotting helper that saves each figure with
  its provenance record.
- **`data/`** -- input data used by the R scripts.
- **`figures/`** -- generated figures, one folder per manuscript figure. Each
  figure has a TIFF, a PDF, a PNG preview and a JSON provenance record (source
  data hash and package versions).
- **`output/`** -- statistical model results (Bayesian turnover and diversity
  models), one folder per run.
- **`output_reviewed/`** -- the data plotted in each figure, as CSV or TSV.
- **`docker/`** -- the Docker image definition the scripts are run in.

## Script -> figure mapping

| Figure | Script |
|---|---|
| Figure 2 | `04_taxonomic_profiling.R` |
| Figure 3 | `community_changes_v3.R` |
| Figure 4 | `04_community_types.R` |
| Figure 5 | `04_environmental_microbes_v2.R` |
| Figure 6 | `06_figure6_method_comparison.R` |
| Figure 7 | `06_strain_profiling.R` |
| Figure 8 | `06_instrain_temporal_alluvial.R` |
| Extended Data Figure 1 | `04_community_stability_v2.R` |
| Extended Data Figure 2 | `06_supp_strainphlan_ani.R` |
| Extended Data Figure 3 | `04_supp_taxonomic_profiling.R` |
| Supplementary Figure 1 | `04_supp_superfocus_t0_boxplot.R` |
| Supplementary Figure 2 | `05_resistome.R` |
| Supplementary Figure 3 | `07_metabolomics.R` |
| Supplementary Figure 4 | `04_supp_mantel_gower.R` |
| Supplementary Figure 5 | `06_supp_instrain_pointrange.R` |
| Supplementary Figure S6B | `03_drep_cluster_breakdown.R` |
| Supplementary Figure S6E | `06_supp_strain_profiling.R` |
| Supplementary Table S1 | `03_mag_taxonomy.R` |

## Running the scripts with Docker

The R scripts run inside a Docker image that contains R 4.4.2 and every package
they use, so nothing needs to be installed in R.

1. **Install Docker.** Download Docker Desktop (Windows, macOS) or Docker
   Engine (Linux) from <https://docs.docker.com/get-docker/>, install it and
   start it. Check it works:

   ```
   docker --version
   ```

2. **Get the code and data.**

   ```
   git clone https://github.com/LiamHWalsh/kefir4all-microbiome.git
   cd kefir4all-microbiome
   ```

3. **Download the image** (about 1.3 GB; no login needed):

   ```
   docker pull ghcr.io/liamhwalsh/kefir4all:4.4.2-slim
   ```

4. **Run a script** from the repository folder. This example makes Figure 4:

   ```
   docker run --rm -v "$(pwd):/home/rstudio/kefir4all" -w /home/rstudio/kefir4all \
     ghcr.io/liamhwalsh/kefir4all:4.4.2-slim \
     /opt/R/4.4.2/bin/Rscript scripts/r_scripts/04_taxonomic_profiling/04_community_types.R
   ```

   Figures are written to `figures/`, and the data behind them to
   `output_reviewed/`.

   - **Windows (Git Bash):** put `MSYS_NO_PATHCONV=1` before `docker run`, and
     use `$(pwd -W)` in place of `$(pwd)`, or the container paths are rewritten.
   - **Windows (PowerShell):** use `${PWD}` in place of `$(pwd)`, and a backtick
     in place of the trailing `\`.

To work interactively in RStudio inside the same image, see
[`docker/README.md`](docker/README.md).

## Data

Raw sequencing reads are deposited at the European Nucleotide Archive under
project accession **PRJEB77409**.

The `data/` folder contains the numerical source data for every figure in the
manuscript and supplementary materials. Each file is loaded by name from the
figure scripts in `scripts/`.

## Data protection

This repository contains **no individual citizen-scientist identifiers, no
household-level metadata that could be re-identifying, and no participant raw
response files**. Aggregated, anonymised metadata used as figure inputs (e.g.
`kefir4all_sample_metadata_v2.csv`) is included where it appears as a column
input to figure code; participant-identifying files are excluded by
`.gitignore`.
