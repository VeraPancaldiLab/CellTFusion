# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Package Overview

CellTFusion is an R package for integrating immune-cell type deconvolution with transcription factor (TF)–gene regulatory networks to characterize immune cell states in the tumor microenvironment using bulk RNAseq data.

## Development Commands

This is a standard R package using the devtools workflow:

```r
devtools::load_all()      # Load package in development
devtools::document()      # Regenerate NAMESPACE and Rd files from roxygen2
devtools::check()         # Full package check (CRAN-style)
devtools::test()          # Run unit tests (testthat)
devtools::install()       # Install package locally
devtools::build()         # Build source tarball
```

Unit tests (`testthat`, edition 3) are in `tests/testthat/`: they use the tutorial data, need no download and take about 5 minutes (`helper-data.R` builds the shared objects). Run a single file with:
```r
testthat::test_file("tests/testthat/test-<name>.R")
```

Launch the Shiny app (there is no exported `launch_app()` wrapper — run it directly):
```r
shiny::runApp(system.file("shiny", package = "CellTFusion"))
# or, from a source checkout:
shiny::runApp("inst/shiny")
```

Documentation uses **roxygen2** with Markdown enabled (`Roxygen: list(markdown = TRUE)`). Always run `devtools::document()` after modifying roxygen comments.

## Architecture

### Pipeline Flow

The package implements a multi-step pipeline (see `vignettes/CellTFusion.Rmd` for the authoritative step/function/tutorial mapping):

1. **Normalization** — log-TPM normalization of raw counts (`ADImpute::NormalizeTPM`)
2. **Cell-type deconvolution** — multiple algorithms via `multideconv::compute.deconvolution()` (Quantiseq, Epidish, DeconRNASeq, DWLS, CIBERSORTx)
3. **TF activity inference** — `compute.TFs.activity()`: CollecTRI/Dorothea/ARACNe regulons scored via `decoupleR` (`method = "ulm"` by default; `"mlm"`, `"wsum"`, `"consensus"`)
4. **TF module construction** — `compute.WTCNA()`: WGCNA-based weighted co-expression networks
5. **Pathway scoring** — `compute.pathway.activity()`: PROGENy-based pathway activities via `decoupleR` (`method = "ulm"` by default)
6. **Cell group construction** — `construct_cell_groups()`: TF module–deconvolution correlation, dendrogram cutting and CCA composite scores
7. **Latent factor extraction** — `compute.latent_factors()`: NMF-based latent factors; `compute_cells_niches()` for cell niche derivation
8. **Statistical analysis** — clinical trait association (`scores.stat.analysis()` and the `scores.*` family), survival analysis (`compute.survival.analysis()`)
9. **Test-set / batch projection** — apply a trained model to new data (`compute.test.set()` for cell group scores; `project_factors()` to project those scores onto trained NMF factors), run leakage-aware cross-validation with `pipeML` (`pipeML::train_models(custom_features = pipeML::prepare_celltfusion_folds(raw_counts = ...))`; CellTFusion's own `prepare_celltfusion_folds()` was removed on 2026-12-23), or run multi-cohort analysis via `batch` (cohort of each sample) in `CellTFusion()`

### Key Source Files

- `R/CellTFusion.R` — All core logic (~4,700 lines); single monolithic file containing every exported function
- `inst/shiny/server.R` / `ui.R` — Shiny app backend and frontend
- `vignettes/CellTFusion.Rmd` — Getting-started overview (installation, quick start, pipeline step table, tutorial list)
- `vignettes/a1_feature_computation.Rmd` … `a6_batch_analysis.Rmd` — In-depth tutorials (feature computation, cell groups, statistical analysis, machine learning, multi-cohort; there is no `a3` since the TME state functions were removed on 2026-10-16). They are package vignettes (same layout as `multideconv`); heavy code chunks use `eval = FALSE` and figures live in `vignettes/figures/`. The pkgdown article menu is defined in `_pkgdown.yml`.

### Main Exported Functions

| Function | Purpose |
|---|---|
| `CellTFusion()` | Full pipeline wrapper (single-cohort and multi-cohort/batch modes) |
| `compute.TFs.activity()` | TF activity scoring via `decoupleR` |
| `compute.WTCNA()` | WGCNA module construction |
| `compute.pathway.activity()` | PROGENy pathway scoring |
| `construct_cell_groups()` | Cell group construction and composite scores |
| `compute.latent_factors()` | NMF-based latent factor extraction from cell group scores |
| `compute.test.set()` / `project_factors()` | Score new samples on trained cell groups / project cell group scores onto trained NMF factors |
| `identify_hub_TFs()` | Identify driver TFs from modules |
| `compute.metadata.association()` | Clinical trait association + visualization |
| `compute.survival.analysis()` | Kaplan-Meier / log-rank survival analysis (requires `survival`, `survminer`, `gridExtra`) |
| `compute.modules.relationship()` | Correlate TF modules with other continuous features (pathways, deconvolution features); returns correlations, p-values and significant pairs |
| `compute.modules.enrichment()` | Pathway enrichment of TF modules |

This is a curated subset — see `NAMESPACE` or the [pkgdown reference](https://verapancaldilab.github.io/CellTFusion/reference/index.html) for the full list, which also includes the `scores.*` statistical-test family and lower-level helpers (`cell.groups.computation()`, `compute_composite_score()`, etc.).

### Tutorial Data (in `data/`)

Pre-built `.rda` objects for examples and testing: `raw.counts.tuto`, `counts.norm.tuto`, `traitdata.tuto`, `tfs.tuto`, `network.tuto`, `deconv.tuto`, `deconv_subgroups.tuto`. `data-raw/tutorial_data.R` rebuilds the ones that depend on the package defaults (`traitdata.tuto` with overall survival, `tfs.tuto`, `network.tuto`).

## Dependencies

Heavy dependencies are in `Imports` (always installed): `multideconv` (>= 0.2.0), `pipeML` (>= 0.0.3; not called by the package code, it is there so that it is installed with CellTFusion for the ML vignette), `decoupleR`, `WGCNA`, `GSVA`, `ggplot2`, and several tidyverse packages (`dplyr`, `tidyr`, `tibble`). `multideconv` functions are imported via `@importFrom` in `R/CellTFusion.R`.

`OmnipathR` (needed by `decoupleR` to fetch CollecTRI and PROGENy), `dorothea` (Dorothea TF collection), `RcppML` (NMF), `ReactomePA`/`enrichplot` (`compute.modules.enrichment()`), `survival`/`survminer`/`gridExtra` (survival analysis), `caret` (machine-learning vignette) and `shiny` (the app in `inst/shiny`) are in `Suggests` (optional, loaded only when the relevant code path is used).

## CI/CD

GitHub Actions (`.github/workflows/pkgdown.yaml`) builds and deploys the pkgdown documentation site to `gh-pages` on push to `main`. The pkgdown site config is in `_pkgdown.yml`.
