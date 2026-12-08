# CellBender (ambient-RNA removal) helpers shared by all single-cell projects.
# Nothing here is project specific: a project supplies the raw matrix, the
# expected cell count and the output directory.

#' Is an NVIDIA GPU visible to this machine?
#'
#' @return `TRUE` when `nvidia-smi -L` lists at least one device.
#' @examples
#' cellbender_gpu_available()
#' @export
cellbender_gpu_available <- function() {
  if (!nzchar(Sys.which("nvidia-smi"))) return(FALSE)
  out <- suppressWarnings(tryCatch(system2("nvidia-smi", "-L", stdout = TRUE,
                                           stderr = FALSE),
                                   error = function(e) character(0)))
  isTRUE(attr(out, "status") %||% 0L == 0L) && any(grepl("^GPU", out))
}

#' Run CellBender `remove-background` on one raw 10x matrix
#'
#' Thin wrapper around the `cellbender` command line tool, so the same call works
#' on a laptop (CPU) and on a GPU instance. Output goes to `out_dir`, named
#' `cb_<sample_id>*` (the filtered matrix is `cb_<sample_id>_filtered.h5`).
#' Nothing is deleted; an existing filtered output is reused unless
#' `overwrite = TRUE`.
#'
#' @param input_h5 Raw feature-barcode matrix (`raw_feature_bc_matrix.h5`).
#' @param out_dir Output directory (created if needed).
#' @param sample_id Used in the output file names.
#' @param expected_cells,total_droplets CellBender's `--expected-cells` and
#'   `--total-droplets-included`, chosen per sample from the UMI-rank curve.
#' @param epochs Training epochs (default 150; fewer is only for tests).
#' @param fpr False positive rate(s) passed to `--fpr`.
#' @param cuda `TRUE`, `FALSE`, or `NA` (default) to use the GPU when one is found.
#' @param cellbender_bin Path to the executable. Default: `$CELLBENDER_BIN`, else
#'   `cellbender` on the `PATH`.
#' @param threads Value for `--cpu-threads` (`NULL` = CellBender's default).
#' @param extra_args Further arguments appended verbatim.
#' @param overwrite Re-run even if the filtered output already exists.
#' @param dry_run Do not run; return the command only.
#' @return A list with `filtered_h5`, `out_dir`, `log`, `command`, `ran`.
#' @examples
#' run_cellbender("raw_feature_bc_matrix.h5", tempdir(), "S1", 5000, 20000,
#'                cellbender_bin = "cellbender", cuda = FALSE, dry_run = TRUE)$command
#' @export
run_cellbender <- function(input_h5, out_dir, sample_id, expected_cells,
                           total_droplets, epochs = 150L, fpr = 0.01,
                           cuda = NA, cellbender_bin = NULL, threads = NULL,
                           extra_args = character(), overwrite = FALSE,
                           dry_run = FALSE) {
  stopifnot(is.character(sample_id), length(sample_id) == 1L, nzchar(sample_id),
            is.numeric(expected_cells), length(expected_cells) == 1L, expected_cells > 0,
            is.numeric(total_droplets), length(total_droplets) == 1L,
            total_droplets > expected_cells, is.numeric(epochs), epochs >= 1)
  bin <- cellbender_bin %||% {
    e <- Sys.getenv("CELLBENDER_BIN", "")
    if (nzchar(e)) e else unname(Sys.which("cellbender"))
  }
  use_cuda <- if (is.na(cuda)) cellbender_gpu_available() else isTRUE(cuda)
  out_dir <- normalizePath(out_dir, mustWork = FALSE)
  filtered <- file.path(out_dir, paste0("cb_", sample_id, "_filtered.h5"))
  args <- c("remove-background",
            "--input", normalizePath(input_h5, mustWork = FALSE),
            "--output", paste0("cb_", sample_id, ".h5"),
            "--expected-cells", format(expected_cells, scientific = FALSE),
            "--total-droplets-included", format(total_droplets, scientific = FALSE),
            "--fpr", format(fpr),
            "--epochs", format(epochs, scientific = FALSE),
            if (!is.null(threads)) c("--cpu-threads", threads),
            if (use_cuda) "--cuda", extra_args)
  cmd <- paste(c(bin, shQuote(args)), collapse = " ")
  res <- list(filtered_h5 = filtered, out_dir = out_dir,
              log = file.path(out_dir, paste0("cb_", sample_id, ".log")),
              command = cmd, ran = FALSE)
  if (dry_run) return(res)
  if (file.exists(filtered) && !overwrite) {
    message("CellBender output exists, reusing: ", filtered)
    return(res)
  }
  if (!nzchar(bin) || !(file.exists(bin) || nzchar(Sys.which(bin))))
    stop("cellbender executable not found; set `cellbender_bin` or $CELLBENDER_BIN",
         call. = FALSE)
  if (!file.exists(input_h5)) stop("input not found: ", input_h5, call. = FALSE)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  old <- setwd(out_dir); on.exit(setwd(old), add = TRUE)
  status <- system2(bin, args, stdout = res$log, stderr = res$log)
  if (!identical(status, 0L) || !file.exists(filtered))
    stop("cellbender failed for ", sample_id, " (see ", res$log, ")", call. = FALSE)
  res$ran <- TRUE
  res
}

#' Read the count matrix from a CellBender `*_filtered.h5`
#'
#' CellBender's h5 holds extra top-level groups that `Seurat::Read10X_h5()` trips
#' over; this reads only the 10x-style `/matrix` group.
#'
#' @param filtered_h5 Path to `cb_<id>_filtered.h5`.
#' @param feature_type Feature type to keep (`NULL` keeps all).
#' @return A `dgCMatrix` (features x barcodes) with Ensembl IDs as row names.
#' @examples
#' \dontrun{
#' m <- read_cellbender_filtered("cb_S1_filtered.h5")
#' }
#' @export
read_cellbender_filtered <- function(filtered_h5, feature_type = "Gene Expression") {
  if (!requireNamespace("hdf5r", quietly = TRUE)) stop("package 'hdf5r' is required", call. = FALSE)
  if (!file.exists(filtered_h5)) stop("file not found: ", filtered_h5, call. = FALSE)
  f <- hdf5r::H5File$new(filtered_h5, mode = "r")
  on.exit(f$close_all(), add = TRUE)
  g <- f[["matrix"]]
  m <- Matrix::sparseMatrix(i = g[["indices"]][] + 1L, p = g[["indptr"]][],
                            x = as.numeric(g[["data"]][]), dims = g[["shape"]][],
                            dimnames = list(g[["features/id"]][], g[["barcodes"]][]))
  if (!is.null(feature_type))
    m <- m[g[["features/feature_type"]][] == feature_type, , drop = FALSE]
  m
}

#' Convert a CellBender filtered h5 into a 10x matrix directory
#'
#' @param filtered_h5 Path to `cb_<id>_filtered.h5`.
#' @param out_dir Directory to write (an existing `out_dir` is replaced).
#' @param feature_names Optional named character vector, Ensembl ID -> symbol
#'   (e.g. from the Cell Ranger `features.tsv.gz`); IDs without a name use the ID.
#' @param feature_type Feature type to keep.
#' @return A list with `dir`, `n_cells`, `n_features`.
#' @examples
#' \dontrun{
#' cellbender_to_10x("cb_S1_filtered.h5", "counts_10x")
#' }
#' @export
cellbender_to_10x <- function(filtered_h5, out_dir, feature_names = NULL,
                              feature_type = "Gene Expression") {
  if (!requireNamespace("DropletUtils", quietly = TRUE))
    stop("package 'DropletUtils' is required", call. = FALSE)
  m <- read_cellbender_filtered(filtered_h5, feature_type)
  sym <- rownames(m)
  if (!is.null(feature_names)) {
    hit <- unname(feature_names[rownames(m)])
    sym <- ifelse(is.na(hit), rownames(m), hit)
  }
  unlink(out_dir, recursive = TRUE)
  DropletUtils::write10xCounts(out_dir, m, gene.id = rownames(m), gene.symbol = sym,
                               barcodes = colnames(m), type = "sparse", version = "3",
                               gene.type = feature_type %||% "Gene Expression",
                               overwrite = TRUE)
  list(dir = out_dir, n_cells = ncol(m), n_features = nrow(m))
}
