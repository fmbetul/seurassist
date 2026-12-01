#' Reorder a cluster column so numeric-looking levels sort numerically
#'
#' Lexical factor order puts cluster 10 between 1 and 2. This reorders a factor
#' metadata column numerically. Non-factor columns, and factors with any
#' non-numeric level, are returned untouched, so it is safe to apply across a
#' whole metadata table.
#'
#' @param obj Seurat object, or a metadata object from [extract_metadata()].
#' @param col Metadata column name.
#' @return The input object with `col` re-levelled.
#' @seealso [sort_all_clusters()], [sorted_levels()]
#' @examples
#' \dontrun{
#' obj <- sort_clusters(obj, "seurat_clusters")
#' }
#' @export
sort_clusters <- function(obj, col) {
  meta <- .meta_of(obj)
  if (!col %in% colnames(meta))
    stop("column '", col, "' not found in the object metadata", call. = FALSE)
  lvls <- levels(meta[[col]])
  if (is.null(lvls) || anyNA(suppressWarnings(as.numeric(lvls)))) return(obj)
  meta[[col]] <- factor(meta[[col]], levels = lvls[order(as.numeric(lvls))])
  if (.is_metadata(obj)) obj$meta.data <- meta else obj@meta.data <- meta
  obj
}

#' Apply [sort_clusters()] to every metadata column matching a pattern
#'
#' @param obj Seurat object, or a metadata object from [extract_metadata()].
#' @param pattern Regular expression matched against metadata column names.
#' @return The input object with all matching columns re-levelled.
#' @examples
#' \dontrun{
#' obj <- sort_all_clusters(obj, pattern = "_clusters_res")
#' }
#' @export
sort_all_clusters <- function(obj, pattern = "_clusters_res") {
  for (cl in grep(pattern, colnames(.meta_of(obj)), value = TRUE))
    obj <- sort_clusters(obj, cl)
  obj
}
