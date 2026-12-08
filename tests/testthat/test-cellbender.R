test_that("run_cellbender builds the command without running it", {
  r <- run_cellbender("raw.h5", tempdir(), "S1", 5000, 20000, epochs = 150,
                      cellbender_bin = "cellbender", cuda = FALSE, dry_run = TRUE)
  expect_false(r$ran)
  expect_match(r$command, "remove-background", fixed = TRUE)
  expect_match(r$command, "'--expected-cells' '5000'", fixed = TRUE)
  expect_match(r$command, "'--epochs' '150'", fixed = TRUE)
  expect_false(grepl("--cuda", r$command, fixed = TRUE))
  r2 <- run_cellbender("raw.h5", tempdir(), "S1", 5000, 20000, cellbender_bin = "cellbender",
                       cuda = TRUE, dry_run = TRUE)
  expect_match(r2$command, "--cuda", fixed = TRUE)
  expect_equal(basename(r$filtered_h5), "cb_S1_filtered.h5")
})

test_that("run_cellbender validates inputs", {
  expect_error(run_cellbender("raw.h5", tempdir(), "S1", 5000, 4000, dry_run = TRUE))
  expect_error(run_cellbender("raw.h5", tempdir(), "", 5000, 20000, dry_run = TRUE))
  expect_error(run_cellbender("missing.h5", tempdir(), "S1", 5000, 20000,
                              cellbender_bin = "definitely-not-installed"),
               "not found")
})

test_that("run_cellbender reuses an existing filtered output", {
  d <- withr::local_tempdir()
  file.create(file.path(d, "cb_S1_filtered.h5"))
  inp <- file.path(d, "raw.h5"); file.create(inp)
  bin <- file.path(d, "fake"); writeLines("#!/bin/sh\nexit 1", bin); Sys.chmod(bin, "755")
  expect_message(r <- run_cellbender(inp, d, "S1", 5000, 20000, cellbender_bin = bin),
                 "reusing")
  expect_false(r$ran)
})

test_that("run_cellbender runs the executable and checks the output", {
  d <- withr::local_tempdir()
  inp <- file.path(d, "raw.h5"); file.create(inp)
  ok <- file.path(d, "ok"); writeLines("#!/bin/sh\ntouch cb_S1_filtered.h5", ok); Sys.chmod(ok, "755")
  r <- run_cellbender(inp, file.path(d, "out"), "S1", 5000, 20000, cellbender_bin = ok, cuda = FALSE)
  expect_true(r$ran); expect_true(file.exists(r$filtered_h5))
  bad <- file.path(d, "bad"); writeLines("#!/bin/sh\nexit 3", bad); Sys.chmod(bad, "755")
  expect_error(run_cellbender(inp, file.path(d, "out2"), "S2", 5000, 20000,
                              cellbender_bin = bad, cuda = FALSE), "failed")
})
