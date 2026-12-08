# Per-project QC configuration: all QC parameters of a project live in one YAML
# file, so the same scripts serve several projects (different species, tissue,
# thresholds, manual cluster calls) without editing code.

.qc_config_defaults <- list(
  project = NA_character_,
  species = "human",
  resolutions = c(0.1, 0.3, 0.5),   # clustering resolutions computed per sample
  n_hvg = 2000L, n_pcs = 50L, dim_cap = 30L, lsi_start_dim = 2L, seed = 42L,
  min_umi_cellbender = 50L,          # CellBender calls with fewer UMIs are dropped
  rna_qc_res = list(default = "0.3"),
  atac_qc_res = list(default = "0.5"),
  n_mad = 3, rna_n_mad_across = 2, atac_n_mad_across = 3, min_group_size = 15,
  remove_statuses = c("low_qc", "possible_doublet", "review_small_n"),
  remove_doublets = TRUE,
  upper_quantile = 0.99, upper_quantile_off = NULL,
  ccre_classes = c("PLS", "pELS", "CA-CTCF", "CA-H3K4me3"),
  manual_status_overrides = list()
)

#' Read a project QC configuration (YAML)
#'
#' Scalars fall back to defaults; the metric blocks (`rna_metrics`,
#' `rna_tier1_metrics`, `atac_metrics_tier1`, `atac_metrics_extra`) have no
#' defaults and must be given. Metric entries take `direction` (`low_bad` /
#' `high_bad`), `scale` (`raw` / `log2`), optional `n_mad` (default: the global
#' `n_mad`), `hard_floor`, `hard_ceiling`.
#'
#' @param file Path to the YAML file.
#' @return A list: the scalars above plus `rna_metrics`, `rna_tier1_metrics`
#'   (names), `atac_metrics_tier1`, `atac_metrics` (tier 1 followed by the extra
#'   ones) as ready-to-use metric specs, and `manual_status_overrides`.
#' @examples
#' f <- tempfile(fileext = ".yaml")
#' writeLines(c("project: demo", "rna_metrics:",
#'   "  nCount_RNA: {direction: low_bad, scale: log2, hard_floor: 400}",
#'   "rna_tier1_metrics: [nCount_RNA]",
#'   "atac_metrics_tier1: {}", "atac_metrics_extra: {}"), f)
#' read_qc_config(f)$rna_metrics$nCount_RNA$n_mad
#' @export
read_qc_config <- function(file) {
  if (!requireNamespace("yaml", quietly = TRUE)) stop("package 'yaml' is required", call. = FALSE)
  if (!file.exists(file)) stop("QC config not found: ", file, call. = FALSE)
  y <- yaml::read_yaml(file)
  unknown <- setdiff(names(y), c(names(.qc_config_defaults), "rna_metrics",
                                 "rna_tier1_metrics", "atac_metrics_tier1",
                                 "atac_metrics_extra"))
  if (length(unknown)) stop("unknown key(s) in ", file, ": ", paste(unknown, collapse = ", "),
                            call. = FALSE)
  cfg <- .qc_config_defaults
  for (k in names(.qc_config_defaults)) if (k %in% names(y)) cfg[k] <- list(y[[k]])
  for (k in c("rna_metrics", "rna_tier1_metrics", "atac_metrics_tier1", "atac_metrics_extra"))
    if (!k %in% names(y)) stop("QC config ", file, " lacks '", k, "'", call. = FALSE)
  spec <- function(blk) lapply(blk, function(s) {
    s$n_mad <- as.numeric(s$n_mad %||% cfg$n_mad)
    for (k in c("hard_floor", "hard_ceiling")) if (!is.null(s[[k]])) s[[k]] <- as.numeric(s[[k]])
    s
  })
  cfg$rna_metrics <- spec(y$rna_metrics)
  cfg$rna_tier1_metrics <- as.character(unlist(y$rna_tier1_metrics))
  cfg$atac_metrics_tier1 <- spec(y$atac_metrics_tier1 %||% list())
  cfg$atac_metrics <- c(cfg$atac_metrics_tier1, spec(y$atac_metrics_extra %||% list()))
  cfg$atac_metrics_extra <- NULL
  cfg$resolutions <- as.numeric(unlist(cfg$resolutions))
  cfg$remove_statuses <- as.character(unlist(cfg$remove_statuses))
  cfg$ccre_classes <- as.character(unlist(cfg$ccre_classes))
  for (k in c("n_hvg", "n_pcs", "dim_cap", "lsi_start_dim", "seed", "min_umi_cellbender"))
    cfg[[k]] <- as.integer(cfg[[k]])
  for (k in c("n_mad", "rna_n_mad_across", "atac_n_mad_across", "min_group_size", "upper_quantile"))
    cfg[[k]] <- as.numeric(cfg[[k]])
  cfg$rna_qc_res <- lapply(cfg$rna_qc_res, as.character)
  cfg$atac_qc_res <- lapply(cfg$atac_qc_res, as.character)
  missing_t1 <- setdiff(cfg$rna_tier1_metrics, names(cfg$rna_metrics))
  if (length(missing_t1))
    stop("rna_tier1_metrics not defined in rna_metrics: ", paste(missing_t1, collapse = ", "),
         call. = FALSE)
  validate_qc_metrics(cfg$rna_metrics, what = "rna_metrics")
  validate_qc_metrics(cfg$atac_metrics, what = "atac_metrics")
  validate_qc_remove_statuses(cfg$remove_statuses)
  cfg
}

#' Clustering resolution to use for QC groups, with per-sample override
#'
#' @param res_list A `rna_qc_res` / `atac_qc_res` element of [read_qc_config()]:
#'   a list with `default` and optional sample-specific entries.
#' @param sample_id Sample ID.
#' @return The resolution as a character string, e.g. `"0.3"`.
#' @examples
#' qc_res_for(list(default = "0.3", S2 = "0.5"), "S2")
#' @export
qc_res_for <- function(res_list, sample_id) {
  if (!is.null(res_list[[sample_id]])) res_list[[sample_id]] else res_list[["default"]]
}
