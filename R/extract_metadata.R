# Lightweight "metadata" objects: list(meta.data, embeddings) saved next to the
# full Seurat object, so plotting/summary steps do not have to load it. Gene
# expression is NOT included -- FeaturePlots, violins of genes, markers etc.
# still need the full object.

#' Extract a lightweight metadata object from a Seurat object
#'
#' Keeps only `meta.data` and every reduction's cell embeddings (no expression
#' data), giving a small object that [count_percent_by()],
#' [plot_cells_from_sample()], [plot_cells_from_integrated()],
#' [sort_clusters()] and the QC table functions accept in place of the full
#' Seurat object. Adapted from `save_metadata_umap()`.
#'
#' By convention, save it next to the full object with a `_metadata` suffix,
#' e.g. `S1_metadata.rds` beside `S1.rds`; `file` does this for you.
#'
#' @param obj A Seurat object.
#' @param file Optional. Either a full `.rds` path, or a path without
#'   extension/suffix (e.g. `"out/S1"`) to which `_metadata.rds` is appended.
#'   If `NULL` (default) nothing is written.
#' @return A list with `meta.data` (data.frame) and `embeddings` (named list of
#'   matrices, one per reduction), invisibly if written to `file`.
#' @seealso [read_metadata()]
#' @examples
#' obj <- SeuratObject::pbmc_small
#' md <- extract_metadata(obj)
#' names(md)
#' names(md$embeddings)
#' f <- tempfile("S1")
#' extract_metadata(obj, f)          # writes <f>_metadata.rds
#' md2 <- read_metadata(paste0(f, "_metadata.rds"))
#' identical(md$meta.data, md2$meta.data)
#' @export
extract_metadata <- function(obj, file = NULL) {
  if (!isTRUE(methods::is(obj, "Seurat")))
    stop("`obj` must be a Seurat object", call. = FALSE)
  red <- SeuratObject::Reductions(obj)
  md <- list(meta.data  = obj@meta.data,
             embeddings = stats::setNames(
               lapply(red, function(r) SeuratObject::Embeddings(obj, r)), red))
  if (is.null(file)) return(md)
  if (!is.character(file) || length(file) != 1L || !nzchar(file))
    stop("`file` must be a single path", call. = FALSE)
  path <- if (grepl("_metadata\\.rds$", file)) file else
    paste0(sub("\\.rds$", "", file), "_metadata.rds")
  saveRDS(md, path)
  message("Saved ", path)
  invisible(md)
}

#' Read a lightweight metadata object
#'
#' @param file Path to an `.rds` written by [extract_metadata()].
#' @return The metadata list (`meta.data`, `embeddings`).
#' @seealso [extract_metadata()]
#' @examples
#' f <- tempfile("S1")
#' extract_metadata(SeuratObject::pbmc_small, f)
#' md <- read_metadata(paste0(f, "_metadata.rds"))
#' dim(md$meta.data)
#' @export
read_metadata <- function(file) {
  if (!is.character(file) || length(file) != 1L || !file.exists(file))
    stop("file not found: ", paste(file, collapse = ", "), call. = FALSE)
  md <- readRDS(file)
  if (!.is_metadata(md))
    stop("not a metadata object (needs `meta.data` and `embeddings`)",
         call. = FALSE)
  md
}

# TRUE for the list produced by extract_metadata().
.is_metadata <- function(x) {
  is.list(x) && !is.data.frame(x) && is.data.frame(x$meta.data) &&
    is.list(x$embeddings)
}

# meta.data from a Seurat object or metadata object.
.meta_of <- function(x) {
  if (.is_metadata(x)) return(x$meta.data)
  if (isTRUE(methods::is(x, "Seurat"))) return(x@meta.data)
  stop("expected a Seurat object or a metadata object from extract_metadata(), ",
       "got: ", paste(class(x), collapse = "/"), call. = FALSE)
}

# Placeholder Seurat object (one dummy gene, real meta.data and embeddings),
# purely so Seurat::DimPlot() has something to draw from. Seurat objects pass
# through unchanged.
.lite_seurat <- function(x) {
  if (isTRUE(methods::is(x, "Seurat"))) return(x)
  if (!.is_metadata(x))
    stop("expected a Seurat object or a metadata object from extract_metadata()",
         call. = FALSE)
  meta <- x$meta.data
  ph <- Matrix::Matrix(0, nrow = 1, ncol = nrow(meta), sparse = TRUE,
                       dimnames = list("placeholder", rownames(meta)))
  obj <- SeuratObject::CreateSeuratObject(counts = ph, meta.data = meta)
  for (r in names(x$embeddings))
    obj[[r]] <- SeuratObject::CreateDimReducObject(
      x$embeddings[[r]], key = paste0(gsub("_", "", r), "_"), assay = "RNA")
  obj
}
