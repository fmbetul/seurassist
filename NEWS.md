# seurassist (development version)

## New
* Per-sample processing helpers for snRNA-seq / Multiome: `run_rna_embedding()`,
  `run_atac_embedding()`, `run_wnn_embedding()`, `call_doublets()`,
  `build_atac_assay()`, `add_atac_qc_metrics()`, `flag_mito_features()`,
  `percent_of_features()` and `write_run_info()`.
* Ensembl-keyed gene-symbol harmonisation of Cell Ranger matrices:
  `read_harmonized_counts()`, `build_ensembl_symbol_map()`,
  `harmonize_counts_by_ensembl()`, `read_cellranger_features()`,
  `write_harmonization_logs()`, `strip_ensembl_version()`.
* `Signac`, `scDblFinder`, `SingleCellExperiment`, `org.Hs.eg.db`, `limma` and
  `AnnotationDbi` added to `Suggests` (needed only by the functions above).
* `extract_metadata()` / `read_metadata()` save and load a lightweight object
  (`meta.data` + all reduction embeddings, no expression), written as
  `<name>_metadata.rds`. `count_percent_by()`, `sort_clusters()`,
  `sort_all_clusters()`, `plot_cells_from_sample()`,
  `plot_cells_from_integrated()` and the QC table functions now accept it in
  place of a full Seurat object. Functions needing expression
  (`save_qc_file()`, feature/violin/dot plots, `apply_qc_thresholds()`) still
  need the full object.
* `export_qc_sample()` writes a lightweight per-sample QC file (a few per-cell
  columns, the verdict, summary and optional threshold/flag tables) instead of
  a Seurat object.
* `build_qc_report()` combines the exported samples into summary, removal
  breakdown, threshold and flag CSVs and one self-contained `qc_report.html`.
  Adding or re-thresholding a sample only needs a re-export and a rebuild.
* `rmarkdown` and `knitr` added to `Suggests` (needed to render the report).

# seurassist 0.2.0

First release under the name `seurassist` (formerly `bioinfotools`).

## New
* Two-tier QC thresholding: `flag_bad_qc_groups()`, `compute_qc_thresholds()`,
  `qc_fail_reasons()`, `apply_qc_thresholds()`, with input validators
  `validate_qc_metrics()` and `validate_qc_remove_statuses()`.
* QC plots: `qc_violin_panel()`, `qc_violin_stack()`, `qc_status_umap()`,
  `qc_metric_label()`, `theme_qc()`.
* `choose_dims()` for data-driven PCA/LSI dimension selection.
* `sort_clusters()` / `sort_all_clusters()` for numeric-aware cluster ordering.
* `make_DotPlot()` for grouped dot plots with named gene panels.
* `count_percent_by()` for metadata count/percentage summaries.
* A testthat test suite.

## Fixes
* Bug fixes in `generate_scaled_FPs()` and `make_DotPlot()`.
* Removed non-ASCII characters from code and silenced undefined-variable notes
  reported by `R CMD check`.

## Other
* README rewritten to cover all exported functions.
