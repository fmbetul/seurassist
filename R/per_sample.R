# Per-sample processing steps shared by the single-cell projects (snRNA-seq and
# 10x Multiome): QC metrics, RNA / ATAC / WNN embeddings with clustering at
# several resolutions, doublet calls and run provenance. Each function takes and
# returns a Seurat object (plus a few facts), sets the seed it needs, and does
# one thing, so a script is a short sequence of calls.

#' Flag mitochondrial features from Ensembl gene IDs
#'
#' After [read_harmonized_counts()] the row names are approved symbols, and
#' org.Hs.eg.db resolves the 13 mitochondrial protein-coding genes to bare NCBI
#' symbols (`MT-ND1` -> `ND1`), so a `"^MT-"` pattern would match nothing. The
#' Ensembl IDs of the chrM genes (from the annotation) are the reliable key.
#'
#' @param ensembl_gene_ids Character vector, one element per feature; each may
#'   hold several IDs separated by `;` (the `ensembl_gene_ids` column of the
#'   harmonisation `feature_meta`).
#' @param mito_ids Ensembl IDs of the mitochondrial genes (versions ignored).
#' @return Logical vector, `TRUE` where any ID of the feature is mitochondrial.
#' @examples
#' flag_mito_features(c("ENSG1.2;ENSG9", "ENSG3"), c("ENSG1", "ENSG7"))
#' @export
flag_mito_features <- function(ensembl_gene_ids, mito_ids) {
  mito_ids <- strip_ensembl_version(mito_ids)
  vapply(strsplit(ensembl_gene_ids, ";", fixed = TRUE),
         function(x) any(strip_ensembl_version(x) %in% mito_ids), logical(1))
}

#' Percent of counts from a set of features
#'
#' @param obj Seurat object.
#' @param is_feature Logical vector over `rownames(obj[[assay]])` (e.g. from
#'   [flag_mito_features()]), or a character vector of feature names.
#' @param assay Assay holding the counts.
#' @return Numeric vector (one value per cell), 0 where a cell has no counts.
#' @examples
#' obj <- SeuratObject::pbmc_small
#' summary(percent_of_features(obj, c("CD3D", "CD3E")))
#' @export
percent_of_features <- function(obj, is_feature, assay = "RNA") {
  cnt <- SeuratObject::LayerData(obj, assay = assay, layer = "counts")
  if (is.character(is_feature)) {
    unknown <- setdiff(is_feature, rownames(cnt))
    if (length(unknown))
      warning(length(unknown), " feature(s) not in the assay: ",
              paste(utils::head(unknown, 5), collapse = ", "), call. = FALSE)
    is_feature <- rownames(cnt) %in% is_feature
  }
  if (length(is_feature) != nrow(cnt))
    stop("`is_feature` must cover every feature of the assay", call. = FALSE)
  if (!any(is_feature)) stop("no features selected", call. = FALSE)
  tot <- Matrix::colSums(cnt)
  out <- 100 * Matrix::colSums(cnt[is_feature, , drop = FALSE]) / tot
  out[tot == 0] <- 0
  as.numeric(out)
}

.resolution_name <- function(prefix, res) paste0(prefix, "_clusters_res", res)

.cluster_all <- function(obj, graph, prefix, resolutions) {
  for (r in resolutions)
    obj <- Seurat::FindClusters(obj, graph.name = graph, resolution = r,
                                cluster.name = .resolution_name(prefix, r),
                                algorithm = 1, verbose = FALSE)
  sort_all_clusters(obj, pattern = paste0("^", prefix, "_clusters_res"))
}

#' RNA embedding and clustering for one sample
#'
#' Log-normalise, 2000 variable features, scale, PCA, data-driven dimension
#' choice ([choose_dims()]), UMAP, neighbour graph and Louvain clusters at
#' several resolutions (`<prefix>_clusters_res<r>`). Never SCTransform, so the
#' same recipe can be reused at every later merge.
#'
#' @param obj Seurat object with an `assay` holding counts.
#' @param assay Assay to use.
#' @param resolutions Clustering resolutions.
#' @param n_hvg Number of variable features.
#' @param n_pcs Number of PCs computed (capped at `ncol(obj) - 1`).
#' @param dim_cap Maximum number of PCs used downstream.
#' @param seed Random seed.
#' @param prefix Cluster/graph name prefix.
#' @param reduction,umap_name Names of the PCA and UMAP reductions.
#' @return A list: `obj`, `dims` (integer PCs used).
#' @examples
#' \donttest{
#' set.seed(1)
#' m <- Matrix::rsparsematrix(300, 200, 0.2, rand.x = function(n) rpois(n, 3) + 1)
#' dimnames(m) <- list(paste0("g", 1:300), paste0("c", 1:200))
#' obj <- Seurat::CreateSeuratObject(abs(m))
#' res <- run_rna_embedding(obj, resolutions = 0.5, n_hvg = 100, n_pcs = 20)
#' res$dims
#' }
#' @export
run_rna_embedding <- function(obj, assay = "RNA",
                              resolutions = c(0.1, 0.2, 0.3, 0.5, 0.8),
                              n_hvg = 2000, n_pcs = 50, dim_cap = 30L,
                              seed = 42L, prefix = "RNA",
                              reduction = "pca", umap_name = "umap_rna") {
  if (ncol(obj) < 20)
    stop("need at least 20 cells for an embedding, got ", ncol(obj),
         call. = FALSE)
  set.seed(seed)
  Seurat::DefaultAssay(obj) <- assay
  obj <- Seurat::NormalizeData(obj, normalization.method = "LogNormalize",
                               scale.factor = 1e4, verbose = FALSE)
  obj <- Seurat::FindVariableFeatures(obj, selection.method = "vst",
                                      nfeatures = min(n_hvg, nrow(obj)),
                                      verbose = FALSE)
  # A stale scale.data layer (from an earlier run, e.g. before cells were
  # removed) holds the old variable features; ScaleData would warn and mix them.
  if ("scale.data" %in% SeuratObject::Layers(obj[[assay]]))
    SeuratObject::LayerData(obj, assay = assay, layer = "scale.data") <- NULL
  obj <- Seurat::ScaleData(obj, verbose = FALSE)
  obj <- Seurat::RunPCA(obj, npcs = min(n_pcs, ncol(obj) - 1L),
                        reduction.name = reduction, verbose = FALSE)
  dims <- choose_dims(Seurat::Stdev(obj, reduction), start = 1, cap_dims = dim_cap)
  obj <- Seurat::RunUMAP(obj, dims = dims, reduction = reduction,
                         reduction.name = umap_name,
                         reduction.key = paste0(gsub("_", "", umap_name), "_"),
                         seed.use = seed, verbose = FALSE)
  obj <- Seurat::FindNeighbors(obj, dims = dims, reduction = reduction,
                               graph.name = paste0(prefix, c("_nn", "_snn")),
                               verbose = FALSE)
  list(obj = .cluster_all(obj, paste0(prefix, "_snn"), prefix, resolutions),
       dims = dims)
}

#' ATAC (TF-IDF / LSI) embedding and clustering for one sample
#'
#' TF-IDF, top features (`q10`), SVD, LSI dimensions from [choose_dims()]
#' (component 1 skipped by default: it tracks depth), UMAP, graph and clusters
#' (`ATAC_clusters_res<r>`). Needs Signac.
#'
#' @inheritParams run_rna_embedding
#' @param assay ChromatinAssay name.
#' @param lsi_start First LSI component used (2 skips the depth component).
#' @param min_cutoff Passed to `Signac::FindTopFeatures`.
#' @param prefix Cluster/graph name prefix.
#' @param reduction,umap_name Names of the LSI and UMAP reductions.
#' @return A list: `obj`, `dims`, `depth_cor` (named correlation of LSI 1-5
#'   with sequencing depth; a large value at the first used component means
#'   depth structure survives).
#' @export
run_atac_embedding <- function(obj, assay = "ATAC_cCRE",
                               resolutions = c(0.1, 0.2, 0.3, 0.5, 0.8),
                               n_pcs = 50, dim_cap = 30L, lsi_start = 2L,
                               min_cutoff = "q10", seed = 42L, prefix = "ATAC",
                               reduction = "lsi", umap_name = "umap_atac") {
  .need_pkg("Signac", "for the ATAC embedding")
  if (ncol(obj) < 20)
    stop("need at least 20 cells for an embedding, got ", ncol(obj),
         call. = FALSE)
  set.seed(seed)
  prev <- Seurat::DefaultAssay(obj)
  Seurat::DefaultAssay(obj) <- assay
  obj <- Signac::RunTFIDF(obj, verbose = FALSE)
  obj <- Signac::FindTopFeatures(obj, min.cutoff = min_cutoff, verbose = FALSE)
  obj <- Signac::RunSVD(obj, n = min(n_pcs, ncol(obj) - 1L),
                        reduction.name = reduction, verbose = FALSE)
  dims <- choose_dims(Seurat::Stdev(obj, reduction), start = lsi_start,
                      cap_dims = dim_cap)
  dc <- tryCatch(Signac::DepthCor(obj, reduction = reduction, n = 5)$data$counts,
                 error = function(e) rep(NA_real_, 5))
  names(dc) <- paste0("LSI", seq_along(dc))
  obj <- Seurat::RunUMAP(obj, dims = dims, reduction = reduction,
                         reduction.name = umap_name,
                         reduction.key = paste0(gsub("_", "", umap_name), "_"),
                         seed.use = seed, verbose = FALSE)
  obj <- Seurat::FindNeighbors(obj, dims = dims, reduction = reduction,
                               graph.name = paste0(prefix, c("_nn", "_snn")),
                               verbose = FALSE)
  obj <- .cluster_all(obj, paste0(prefix, "_snn"), prefix, resolutions)
  Seurat::DefaultAssay(obj) <- prev
  list(obj = obj, dims = dims, depth_cor = dc)
}

#' Weighted nearest neighbour (RNA + ATAC) embedding and clustering
#'
#' @param obj Seurat object with PCA and LSI reductions.
#' @param pca_dims,lsi_dims Dimensions of each reduction.
#' @param resolutions Clustering resolutions (`WNN_clusters_res<r>`).
#' @param seed Random seed.
#' @param reductions Names of the two reductions.
#' @return The object with `weighted.nn`, `wsnn`, `umap_wnn`, `RNA.weight`
#'   and the WNN cluster columns.
#' @export
run_wnn_embedding <- function(obj, pca_dims, lsi_dims,
                              resolutions = c(0.1, 0.2, 0.3, 0.5, 0.8),
                              seed = 42L, reductions = c("pca", "lsi")) {
  set.seed(seed)
  obj <- Seurat::FindMultiModalNeighbors(
    obj, reduction.list = as.list(reductions),
    dims.list = list(pca_dims, lsi_dims),
    modality.weight.name = "RNA.weight", verbose = FALSE)
  obj <- Seurat::RunUMAP(obj, nn.name = "weighted.nn",
                         reduction.name = "umap_wnn", reduction.key = "umapwnn_",
                         seed.use = seed, verbose = FALSE)
  .cluster_all(obj, "wsnn", "WNN", resolutions)
}

#' scDblFinder doublet calls on one sample
#'
#' Runs per sample, so the expected doublet rate is estimated on the population
#' it should be. Adds `scDblFinder.score` and `scDblFinder.class`.
#'
#' @param obj Seurat object (one sample).
#' @param cluster_col Metadata column with clusters to inform the call, or
#'   `NULL` for scDblFinder's own clustering.
#' @param assay Assay with counts.
#' @param seed Random seed.
#' @return The object with the two columns added.
#' @export
call_doublets <- function(obj, cluster_col = "RNA_clusters_res0.3",
                          assay = "RNA", seed = 42L) {
  .need_pkg("scDblFinder", "for doublet calls")
  .need_pkg("SingleCellExperiment")
  set.seed(seed)
  cl <- if (!is.null(cluster_col)) {
    if (!cluster_col %in% colnames(obj@meta.data))
      stop("cluster column not found: ", cluster_col, call. = FALSE)
    as.character(obj@meta.data[[cluster_col]])
  }
  sce <- Seurat::as.SingleCellExperiment(obj, assay = assay)
  sce <- if (is.null(cl)) scDblFinder::scDblFinder(sce, verbose = FALSE) else
    scDblFinder::scDblFinder(sce, clusters = cl, verbose = FALSE)
  obj$scDblFinder.score <- sce$scDblFinder.score
  obj$scDblFinder.class <- as.character(sce$scDblFinder.class)
  obj
}

#' Build a ChromatinAssay on a fixed feature set (e.g. ENCODE cCREs)
#'
#' Counts fragments per feature with `Signac::FeatureMatrix` and wraps the
#' result with the fragment object and gene annotation. Using one external
#' feature set means every sample has identical ATAC features.
#'
#' @param fragments Path to the (tabix-indexed) `atac_fragments.tsv.gz`.
#' @param cells Barcodes to count (usually the RNA cells).
#' @param features GRanges of the features.
#' @param annotation Gene annotation GRanges (Signac format).
#' @param genome Seqinfo (or genome name) for the assay.
#' @return A ChromatinAssay.
#' @export
build_atac_assay <- function(fragments, cells, features, annotation, genome) {
  .need_pkg("Signac", "to build the ATAC assay")
  if (!file.exists(paste0(fragments, ".tbi")))
    stop("fragment index not found: ", fragments, ".tbi", call. = FALSE)
  frags <- Signac::CreateFragmentObject(fragments, cells = cells, verbose = FALSE)
  m <- Signac::FeatureMatrix(fragments = frags, features = features,
                             cells = cells, verbose = FALSE)
  if (sum(m) == 0)
    stop("the ATAC count matrix is all zero: fragment/feature contig names ",
         "do not match", call. = FALSE)
  Signac::CreateChromatinAssay(counts = m, fragments = frags,
                               annotation = annotation, genome = genome)
}

#' ATAC QC metrics: nucleosome signal, TSS enrichment, blacklist, FRiP
#'
#' @param obj Seurat object with a ChromatinAssay that has fragments and gene
#'   annotation.
#' @param assay ChromatinAssay name.
#' @param per_barcode_metrics Optional path to Cell Ranger ARC
#'   `per_barcode_metrics.csv`; adds `atac_fragments` and `frip` (counts in the
#'   assay / all fragments of the cell).
#' @param blacklist GRanges of blacklisted regions (default
#'   `Signac::blacklist_hg38`).
#' @param tss_fast Passed to `Signac::TSSEnrichment(fast = )`.
#' @return The object with `nucleosome_signal`, `nucleosome_percentile`,
#'   `TSS.enrichment`, `TSS.percentile`, `blacklist_ratio` (and, if given,
#'   `atac_fragments`, `frip`).
#' @export
add_atac_qc_metrics <- function(obj, assay = "ATAC_cCRE",
                                per_barcode_metrics = NULL,
                                blacklist = NULL, tss_fast = TRUE) {
  .need_pkg("Signac", "for ATAC QC metrics")
  if (is.null(blacklist)) blacklist <- Signac::blacklist_hg38
  prev <- Seurat::DefaultAssay(obj)
  Seurat::DefaultAssay(obj) <- assay
  # Signac >= 1.17 deprecates these in favour of ATACqc(), which needs the
  # external `fragtk` binary. They still work and need only R; mute just the
  # deprecation notice, not other warnings.
  quiet <- function(expr) withCallingHandlers(expr,
    deprecatedWarning = function(w) invokeRestart("muffleWarning"))
  obj <- quiet(Signac::NucleosomeSignal(obj, verbose = FALSE))
  obj <- quiet(Signac::TSSEnrichment(obj, fast = tss_fast, verbose = FALSE))
  obj[["blacklist_ratio"]] <- Signac::FractionCountsInRegion(
    obj, assay = assay, regions = blacklist)
  if (!is.null(per_barcode_metrics)) {
    pbm <- utils::read.csv(per_barcode_metrics, stringsAsFactors = FALSE)
    if (!all(c("barcode", "atac_fragments") %in% names(pbm)))
      stop("per_barcode_metrics needs columns barcode, atac_fragments",
           call. = FALSE)
    i <- match(colnames(obj), pbm$barcode)
    if (anyNA(i))
      stop(sum(is.na(i)), " cell barcode(s) absent from per_barcode_metrics",
           call. = FALSE)
    obj$atac_fragments <- pbm$atac_fragments[i]
    cnt <- obj[[paste0("nCount_", assay)]][[1]]
    obj$frip <- ifelse(obj$atac_fragments > 0, cnt / obj$atac_fragments,
                       NA_real_)
  }
  Seurat::DefaultAssay(obj) <- prev
  obj
}

#' Write run provenance: sessionInfo, git commit, parameters
#'
#' @param stage Stage label used in the file name, e.g. `"01a_S1"`.
#' @param log_dir Directory to write to (created if needed).
#' @param extra Optional named list of values (parameters, counts) to record.
#' @return The written path, invisibly.
#' @examples
#' write_run_info("demo", tempdir(), extra = list(n_cells = 10))
#' @export
write_run_info <- function(stage, log_dir, extra = NULL) {
  dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)
  path <- file.path(log_dir, paste0(stage, "_sessionInfo.txt"))
  sha <- tryCatch(system2("git", c("rev-parse", "HEAD"), stdout = TRUE,
                          stderr = FALSE), error = function(e) character(0),
                  warning = function(w) character(0))
  sha <- if (length(sha) && nzchar(sha[1])) sha[1] else NA_character_
  head <- c(paste0("stage       : ", stage),
            paste0("finished_at : ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
            paste0("git_commit  : ", sha),
            paste0("seurassist  : ", as.character(utils::packageVersion("seurassist"))),
            "")
  ex <- if (length(extra)) c("-- run context --",
    sprintf("%-26s %s", names(extra),
            vapply(extra, function(v) paste(format(v), collapse = ", "), "")), "")
  writeLines(c(head, ex, "-- sessionInfo() --",
               utils::capture.output(print(utils::sessionInfo()))), path)
  invisible(path)
}
