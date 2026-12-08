write_cfg <- function(extra = character()) {
  f <- tempfile(fileext = ".yaml")
  writeLines(c("project: demo", "n_mad: 3", "resolutions: [0.1, 0.5]",
    "rna_metrics:",
    "  nCount_RNA: {direction: low_bad, scale: log2, hard_floor: 400}",
    "  percent.mt: {direction: high_bad, scale: raw, n_mad: 2, hard_floor: 2, hard_ceiling: 5}",
    "rna_tier1_metrics: [nCount_RNA]",
    "atac_metrics_tier1:",
    "  nCount_ATAC_cCRE: {direction: low_bad, scale: log2, hard_floor: 1000}",
    "atac_metrics_extra:",
    "  TSS.enrichment: {direction: low_bad, scale: raw, hard_floor: 1}",
    "manual_status_overrides:",
    "  S1: {rna: {'1': {status: low_qc, reason: test}}}", extra), f)
  f
}

test_that("read_qc_config applies defaults and global n_mad", {
  cfg <- read_qc_config(write_cfg())
  expect_equal(cfg$rna_metrics$nCount_RNA$n_mad, 3)
  expect_equal(cfg$rna_metrics$percent.mt$n_mad, 2)
  expect_equal(cfg$resolutions, c(0.1, 0.5))
  expect_equal(cfg$seed, 42L)
  expect_equal(names(cfg$atac_metrics), c("nCount_ATAC_cCRE", "TSS.enrichment"))
  expect_equal(names(cfg$atac_metrics_tier1), "nCount_ATAC_cCRE")
  expect_equal(cfg$manual_status_overrides$S1$rna[["1"]]$status, "low_qc")
  expect_null(cfg$upper_quantile_off)
})

test_that("read_qc_config rejects bad input", {
  expect_error(read_qc_config(write_cfg("bogus_key: 1")), "unknown key")
  f <- tempfile(fileext = ".yaml"); writeLines("project: x", f)
  expect_error(read_qc_config(f), "lacks")
  expect_error(read_qc_config(write_cfg("remove_statuses: [not_a_status]")))
  expect_error(read_qc_config("nope.yaml"), "not found")
})

test_that("qc_res_for uses the per-sample override", {
  expect_equal(qc_res_for(list(default = "0.3", S2 = "0.5"), "S2"), "0.5")
  expect_equal(qc_res_for(list(default = "0.3", S2 = "0.5"), "S1"), "0.3")
})
