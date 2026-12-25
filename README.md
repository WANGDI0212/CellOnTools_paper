# CellOnTools paper

This repository contains the analysis scripts and selected reference outputs for *CellOnTools: An integrated R workflow for applying the Cell Ontology to single-cell analysis*. The [CellOnTools R package](https://github.com/WANGDI0212/CellOnTools) is maintained separately.

The two case studies map existing cell labels to reviewed Cell Ontology (CL) terms and compare those mappings with marker enrichment results. Concordance measures internal agreement between these two sources of evidence. It does not estimate annotation accuracy against an independent ground truth.

## Case studies

| Study | Data and analysis | Reviewed labels | Distinct CL IDs | Reporting groups |
| --- | --- | ---: | ---: | ---: |
| [PBMC3K](pbmc3k_20261113/) | QC on 2,700 cells from `pbmc3k`. Downstream analysis uses the 2,638 cells and stored coordinates in `pbmc3k.final`. | 9 | 9 | 4 |
| [panc8](panc8_20261113/) | 14,890 pancreatic cells across five technologies. The workflow uses reciprocal PCA integration and normalized RNA expression for marker analysis. | 13 | 12 | 7 |

Activated and quiescent stellate cells retain separate labels in panc8 and share one reviewed CL ID.

## Browse the reference outputs

| Output | PBMC3K | panc8 |
| --- | --- | --- |
| Archived Ontology Lookup Service (OLS) candidates and review records | [Review](pbmc3k_20261113/pbmc3k_results/review/) | [Review](panc8_20261113/panc8_results/review/) |
| Reviewed label mappings | [Dictionary](pbmc3k_20261113/pbmc3k_results/tables/pbmc3k_reviewed_cl_dictionary.csv) | [Dictionary](panc8_20261113/panc8_results/tables/panc8_reviewed_cl_dictionary.csv) |
| Marker concordance | [Summary](pbmc3k_20261113/pbmc3k_results/tables/pbmc3k_concordance_summary.csv) | [Summary](panc8_20261113/panc8_results/tables/panc8_concordance_summary.csv) |
| Sensitivity analyses | [Summary](pbmc3k_20261113/pbmc3k_results/tables/pbmc3k_sensitivity_summary.csv) | [Summary](panc8_20261113/panc8_results/tables/panc8_sensitivity_summary.csv) |
| Ontology release comparison | [Tables](pbmc3k_20261113/pbmc3k_results/version_comparison/) | [Tables](panc8_20261113/panc8_results/version_comparison/) |
| Script-generated PDF panels | [Figures](pbmc3k_20261113/pbmc3k_results/figures/) | [Figures](panc8_20261113/panc8_results/figures/) |
| Archived validation results | [Checks](pbmc3k_20261113/pbmc3k_results/validation/) | [Checks](panc8_20261113/panc8_results/validation/) |
| R environment | [Session information](pbmc3k_20261113/pbmc3k_results/sessionInfo.txt) | [Session information](panc8_20261113/panc8_results/sessionInfo.txt) |

Each results directory also contains `run_parameters.R`, a marker background RDS file and `tables/run_provenance.csv`. The PDF files are individual analysis outputs. The final manuscript layouts are outside this repository.

## Set up R

The reference analyses used R 4.4.2 on Windows, Seurat 5.2.1, SeuratData 0.2.2.9001 and [CellOnTools 0.2.1](https://github.com/WANGDI0212/CellOnTools/releases/tag/v0.2.1). The scripts require CellOnTools 0.2.1. Use an R installation with Cairo PDF support.

The following R commands install the main dependencies and public datasets. Package repositories may supply newer versions. For a close reproduction, compare installed versions with both session records and use the recorded versions where available.

```r
install.packages(c(
  "remotes", "BiocManager", "Seurat", "ggplot2", "ggrepel", "ggraph",
  "igraph", "pheatmap", "scales", "stringr", "ontologyIndex",
  "ontologySimilarity", "pdftools"
))
BiocManager::install(c("clusterProfiler", "enrichplot", "qvalue"),
                     update = FALSE, ask = FALSE)
remotes::install_github("satijalab/seurat-data", upgrade = "never")
remotes::install_github("WANGDI0212/CellOnTools", ref = "v0.2.1", upgrade = "never")
SeuratData::InstallData("pbmc3k")
SeuratData::InstallData("panc8")
```

The reference objects `pbmc3k` and `pbmc3k.final` came from `pbmc3k.SeuratData` 3.1.4. The `panc8` object came from `panc8.SeuratData` 3.0.2. Both data packages are distributed through [SeuratData](https://github.com/satijalab/seurat-data).

## Reproduce the analyses

Run the following commands from the repository root **in a separate working copy**. Each main script writes into its results directory and can overwrite archived outputs. The two studies can be run independently. Complete the full analysis for a study before running its validator.

```sh
Rscript --vanilla pbmc3k_20261113/pbmc3k_cellontools_case_study.R
Rscript --vanilla pbmc3k_20261113/validate_pbmc3k.R

Rscript --vanilla panc8_20261113/panc8_cellontools_case_study.R
Rscript --vanilla panc8_20261113/validate_panc8.R
```

- Leave `PBMC3K_CL_RELEASE` and `PANC8_CL_RELEASE` unset to use the reference releases. The scripts download missing CL files for 2026-11-13 and 2026-06-08 and verify their SHA-256 checksums. The initial download requires internet access.
- Keep the archived OLS candidate files in `review/`. The default workflow uses fixed reviewed mappings and does not require a live OLS query. The optional `--review-only` mode refreshes candidates and may change the review records.
- The full runs regenerate the large annotated Seurat objects and ontology files omitted from this repository. The panc8 `--figures-only` option requires the regenerated object.
- Inspect `validation/checks.csv` and the detailed validation tables after each run. Some comparisons depend on external historical runs and may be skipped when those files are unavailable.

## Provenance and limitations

The archived validation tables describe the original runs. In both copies of `tables/run_provenance.csv`, the ontology path is relative to the repository root. The original checksums are preserved.

The PBMC3K run recorded script MD5 `414597e7b629b2ae5de5feeefed69ec6`. The script distributed here had MD5 `b1e3c6f521fbd47273c8d6f3b841b7bd` when packaged. The archived checks therefore cannot establish that this script reproduces every original output. Run the analysis and validator in a separate copy to compare results. Line-ending conversion can also affect file checksums.
