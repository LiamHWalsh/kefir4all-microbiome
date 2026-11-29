# Reproducibility with Docker

The container has R 4.4.2 and every package the analysis scripts use — no
installation needed. Two tags exist:

- `4.4.2-slim` — recommended; only the packages the scripts use
- `4.4.2` — original full image (553 packages), kept for completeness


## Run a script directly (no RStudio)

You need the repo's `data/` and `scripts/` directories. Everything else in
the repo (manuscript, logs, figures, Docker build files) is irrelevant.

```bash
# Clone only what you need
git clone --depth 1 --filter=blob:none --sparse https://github.com/LiamHWalsh/kefir4all-microbiome.git
cd kefir4all-microbiome
git sparse-checkout set data scripts
docker pull ghcr.io/liamhwalsh/kefir4all:4.4.2-slim

# Run any script
docker run --rm \
  -v $(pwd):/home/rstudio/kefir4all \
  -w /home/rstudio/kefir4all \
  ghcr.io/liamhwalsh/kefir4all:4.4.2-slim \
  /opt/R/4.4.2/bin/Rscript scripts/r_scripts/04_taxonomic_profiling/04_taxonomic_profiling.R

# Figure appears at: figures/Figure_2/
```

## Run with RStudio (interactive)

```bash
docker run --rm -p 8787:8787 \
  -v $(pwd):/home/rstudio/kefir4all \
  -w /home/rstudio/kefir4all \
  -e PASSWORD=kefir4all \
  ghcr.io/liamhwalsh/kefir4all:4.4.2-slim
```

Open **http://localhost:8787** — login with:
- **Username:** `rstudio`
- **Password:** `kefir4all`

> **In a GitHub Codespace?** Open the **Ports** tab in VS Code, set port 8787 visibility to **Public**, and use the forwarded URL (e.g. `https://YOUR_CODESPACE-8787.app.github.dev`).

The `-w` flag makes RStudio open straight into the project folder — you should see `data/` and `scripts/` in the Files pane immediately. If not, click **Home** (`~`) in the Files pane, then the **kefir4all** folder.

Open any `.R` file in `scripts/r_scripts/` and click **Source**.

## What's inside

| Component | Version |
|---|---|
| R | 4.4.2 |
| RStudio Server | 2024.12.1 |
| CRAN + Bioconductor | 427 packages (slim) / 553 packages (full, 2025-06-15 snapshot) |


## Troubleshooting

| Problem | Fix |
|---|---|
| Port in use | `-p 8788:8787` |
| Permission errors | Add `-u $(id -u):$(id -g)` |
| Missing packages | Report to authors — all required packages are pre-installed (427 slim / 553 full) |