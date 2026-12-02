# Synthetic two-population counts: 400 genes x 240 cells. Population B
# over-expresses genes 1-40, so clustering has real structure to find.
toy_counts <- function(n_genes = 400, n_cells = 240, seed = 1) {
  set.seed(seed)
  lam <- matrix(1, n_genes, n_cells)
  lam[seq_len(min(60, n_genes %/% 5)), (n_cells / 2 + 1):n_cells] <- 20
  m <- matrix(rpois(n_genes * n_cells, lam), n_genes, n_cells,
              dimnames = list(paste0("g", seq_len(n_genes)),
                              paste0("c", seq_len(n_cells))))
  Matrix::Matrix(m, sparse = TRUE)
}
toy_obj <- function() Seurat::CreateSeuratObject(toy_counts())

test_that("flag_mito_features handles versions and multi-ID features", {
  expect_equal(flag_mito_features(c("ENSG1.2;ENSG9", "ENSG3", ""),
                                  c("ENSG1.5", "ENSG7")),
               c(TRUE, FALSE, FALSE))
})

test_that("percent_of_features is exact and validates input", {
  obj <- toy_obj()
  cnt <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
  p <- percent_of_features(obj, paste0("g", 1:5))
  expect_equal(p, as.numeric(100 * Matrix::colSums(cnt[1:5, ]) / Matrix::colSums(cnt)))
  lg <- rownames(cnt) %in% paste0("g", 1:5)
  expect_equal(percent_of_features(obj, lg), p)
  expect_error(percent_of_features(obj, lg[-1]), "cover every feature")
  expect_error(percent_of_features(obj, rep(FALSE, nrow(cnt))), "no features")
  expect_warning(percent_of_features(obj, c("g1", "nope")), "not in the assay")
})

test_that("run_rna_embedding adds reductions, graphs and sorted clusters", {
  res <- run_rna_embedding(toy_obj(), resolutions = c(0.2, 0.5), n_hvg = 100,
                           n_pcs = 20)
  o <- res$obj
  expect_true(all(c("pca", "umap_rna") %in% SeuratObject::Reductions(o)))
  expect_true(all(c("RNA_clusters_res0.2", "RNA_clusters_res0.5") %in%
                    colnames(o@meta.data)))
  expect_true(all(c("RNA_nn", "RNA_snn") %in% SeuratObject::Graphs(o)))
  expect_true(length(res$dims) >= 10)
  # the two planted populations are separated at res 0.5
  tab <- table(o$RNA_clusters_res0.5, rep(c("A", "B"), each = 120))
  expect_gt(sum(apply(tab, 1, max)) / ncol(o), 0.9)   # smoke check, not a benchmark
  # deterministic
  res2 <- run_rna_embedding(toy_obj(), resolutions = c(0.2, 0.5), n_hvg = 100,
                            n_pcs = 20)
  expect_identical(as.character(res$obj$RNA_clusters_res0.5),
                   as.character(res2$obj$RNA_clusters_res0.5))
})

test_that("re-running on a cell subset gives no scale.data warning", {
  o <- run_rna_embedding(toy_obj(), resolutions = 0.5, n_hvg = 100, n_pcs = 20)$obj
  sub <- subset(o, cells = colnames(o)[1:200])
  expect_no_warning(r <- run_rna_embedding(sub, resolutions = 0.5, n_hvg = 100,
                                           n_pcs = 20))
  expect_equal(ncol(r$obj), 200)
})

test_that("run_rna_embedding refuses tiny objects", {
  small <- Seurat::CreateSeuratObject(toy_counts(n_cells = 10))
  expect_error(run_rna_embedding(small), "at least 20 cells")
})

test_that("run_atac_embedding builds LSI, UMAP and clusters", {
  skip_if_not_installed("Signac")
  set.seed(2)
  m <- toy_counts(n_genes = 300, n_cells = 200)
  rownames(m) <- sprintf("chr1-%d-%d", seq(1, by = 1000, length.out = 300) ,
                         seq(500, by = 1000, length.out = 300))
  obj <- Seurat::CreateSeuratObject(
    Signac::CreateChromatinAssay(m, sep = c("-", "-")), assay = "ATAC_cCRE")
  res <- run_atac_embedding(obj, resolutions = 0.5, n_pcs = 20)
  expect_true(all(c("lsi", "umap_atac") %in% SeuratObject::Reductions(res$obj)))
  expect_true("ATAC_clusters_res0.5" %in% colnames(res$obj@meta.data))
  expect_equal(min(res$dims), 2L)
  expect_length(res$depth_cor, 5)
  expect_equal(SeuratObject::DefaultAssay(res$obj), "ATAC_cCRE")
})

test_that("call_doublets adds columns and validates cluster_col", {
  skip_if_not_installed("scDblFinder")
  skip_if_not_installed("SingleCellExperiment")
  obj <- run_rna_embedding(toy_obj(), resolutions = 0.5, n_hvg = 100,
                           n_pcs = 20)$obj
  out <- suppressWarnings(call_doublets(obj, "RNA_clusters_res0.5"))
  expect_true(all(c("scDblFinder.score", "scDblFinder.class") %in%
                    colnames(out@meta.data)))
  expect_true(all(out$scDblFinder.class %in% c("singlet", "doublet")))
  expect_error(call_doublets(obj, "nope"), "cluster column not found")
})

test_that("add_atac_qc_metrics validates per_barcode_metrics", {
  skip_if_not_installed("Signac")
  m <- toy_counts(n_genes = 50, n_cells = 30)
  rownames(m) <- sprintf("chr1-%d-%d", seq(1, by = 1000, length.out = 50),
                         seq(500, by = 1000, length.out = 50))
  obj <- Seurat::CreateSeuratObject(
    Signac::CreateChromatinAssay(m, sep = c("-", "-")), assay = "ATAC_cCRE")
  f <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(barcode = "x", atac_fragments = 1), f,
                   row.names = FALSE)
  # fails on the fragment-less assay before reading the file, or on the barcode
  expect_error(add_atac_qc_metrics(obj, per_barcode_metrics = f))
})

test_that("harmonize_counts_by_ensembl sums rows with the same symbol", {
  counts <- Matrix::Matrix(c(1, 2, 3, 4, 5, 6), 3, 2, sparse = TRUE,
                           dimnames = list(c("E1", "E2", "E3"), c("c1", "c2")))
  map <- data.frame(ensembl_gene_id = c("E1", "E2", "E3"),
                    symbol_cellranger = c("A", "A", "B"),
                    symbol_approved = c("A", "A", "B"),
                    resolution_tier = factor("orgdb_ensembl",
                                             levels = .HARMONIZE_TIERS))
  out <- harmonize_counts_by_ensembl(counts, map, "S1")
  expect_equal(rownames(out$counts), c("A", "B"))
  expect_equal(as.numeric(out$counts["A", ]), c(3, 9))
  expect_equal(out$merge_log$symbol, "A")
  expect_equal(out$summary$n_features_merged_away, 1)
  expect_error(harmonize_counts_by_ensembl(counts, map[1:2, ]),
               "absent from the symbol map")
  expect_error(harmonize_counts_by_ensembl(
    Matrix::Matrix(1:4, 2, 2, sparse = TRUE), map), "Ensembl ID row names")
})

test_that("build_ensembl_symbol_map resolves and rejects duplicates", {
  skip_if_not_installed("org.Hs.eg.db")
  skip_if_not_installed("limma")
  skip_if_not_installed("AnnotationDbi")
  # MT-ND1 / MT-CO1: the approved symbol depends on the org.Hs.eg.db release,
  # so check the tier and that a symbol was produced, not its spelling.
  m <- build_ensembl_symbol_map(c("ENSG00000198888.2", "ENSG00000198804.2",
                                  "ENSG00000999999.1"),
                                c("MT-ND1", "MT-CO1", "FAKE1"))
  expect_equal(as.character(m$resolution_tier[1:2]), rep("orgdb_ensembl", 2))
  expect_true(all(grepl("ND1$", m$symbol_approved[1])))
  expect_equal(as.character(m$resolution_tier[3]), "cellranger_symbol")
  expect_error(build_ensembl_symbol_map(c("E1", "E1"), c("A", "B")),
               "duplicated Ensembl")
  expect_error(build_ensembl_symbol_map("E1", c("A", "B")), "same length")
})

test_that("read_cellranger_features filters by type and errors clearly", {
  d <- tempfile(); dir.create(d)
  writeLines(c("ENSG1\tA\tGene Expression", "chr1:1-2\tchr1:1-2\tPeaks"),
             file.path(d, "features.tsv"))
  expect_equal(read_cellranger_features(d)$feature_id, "ENSG1")
  expect_equal(nrow(read_cellranger_features(d, NULL)), 2)
  expect_error(read_cellranger_features(d, "CRISPR Guide Capture"), "No features")
  expect_error(read_cellranger_features(tempfile()), "not found")
})

test_that("write_run_info records parameters", {
  d <- tempfile()
  p <- write_run_info("t1", d, extra = list(n_cells = 12, res = c(0.1, 0.5)))
  txt <- readLines(p)
  expect_true(any(grepl("^stage       : t1", txt)))
  expect_true(any(grepl("n_cells +12", txt)))
  expect_true(any(grepl("res +0.1, 0.5", txt)))
})
