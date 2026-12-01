test_that("extract_metadata keeps meta.data and embeddings, round-trips", {
  obj <- pbmc_toy()
  md <- extract_metadata(obj)
  expect_named(md, c("meta.data", "embeddings"))
  expect_true(all(c("umap", "tsne") %in% names(md$embeddings)))
  expect_equal(dim(md$embeddings$umap), c(80, 2))
  f <- withr::local_tempfile()
  expect_message(extract_metadata(obj, f), "_metadata.rds")
  md2 <- read_metadata(paste0(f, "_metadata.rds"))
  expect_equal(md2$meta.data, md$meta.data)
  # explicit suffix is not doubled
  g <- paste0(withr::local_tempfile(), "_metadata.rds")
  suppressMessages(extract_metadata(obj, g))
  expect_true(file.exists(g))
})

test_that("extract_metadata / read_metadata error paths", {
  expect_error(extract_metadata(data.frame(a = 1)), "Seurat object")
  expect_error(extract_metadata(pbmc_toy(), c("a", "b")), "single path")
  expect_error(read_metadata("nope.rds"), "not found")
  f <- withr::local_tempfile(fileext = ".rds"); saveRDS(list(1), f)
  expect_error(read_metadata(f), "not a metadata object")
})

test_that("other functions accept the lightweight object", {
  obj <- pbmc_toy(); md <- extract_metadata(obj)
  expect_equal(count_percent_by(md, "groups"), count_percent_by(obj, "groups"))
  expect_error(count_percent_by(1, "x"), "Seurat object or a metadata")
  md$meta.data$f <- factor(rep(c("1", "10", "2", "3"), 20))
  expect_equal(levels(sort_clusters(md, "f")$meta.data$f), c("1", "2", "3", "10"))
  expect_equal(levels(sort_all_clusters(md, "^f$")$meta.data$f),
               c("1", "2", "3", "10"))
  expect_equal(.qc_meta(md), md$meta.data)
  lite <- .lite_seurat(md)
  expect_equal(ncol(lite), 80)
  p <- plot_cells_from_sample(md, "0", md, cluster_col = "groups") |>
    suppressWarnings() |> capture.output() |> invisible()
})
