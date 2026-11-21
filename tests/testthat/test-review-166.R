## Bioconductor review, BiocContributions#166, second round.

test_that("dmsa_reference_csv() reports its summary as a message, not print()", {
  f <- tempfile(fileext = ".csv")
  dmsa_reference_template(f)
  expect_message(ref <- dmsa_reference_csv(f), "dmsa reference")
  expect_s3_class(ref, "dmsa_reference")
  expect_silent(dmsa_reference_csv(f, quiet = TRUE))
})

test_that("the url cache uses BiocFileCache and downloads once", {
  skip_if_not_installed("BiocFileCache")
  src <- tempfile(fileext = ".tsv")
  utils::write.table(data.frame(probeID = c("cg00000029", "cg00000109"),
                                CpG_chrm = c("chr16", "chr3"),
                                CpG_beg = c(53434200L, 172198247L)),
                     src, sep = "\t", quote = FALSE, row.names = FALSE)
  dir <- tempfile("dmsa_bfc")
  ## a local path stands in for the URL: BiocFileCache copies it, which runs
  ## the same add-then-query path as a download without the network
  expect_message(p1 <- dmsa:::.coords_bfc(src, dir = dir), "downloading")
  expect_true(file.exists(p1))
  expect_message(p2 <- dmsa:::.coords_bfc(src, dir = dir), "using cached")
  expect_identical(p1, p2)
  bfc <- BiocFileCache::BiocFileCache(dir, ask = FALSE)
  expect_identical(nrow(BiocFileCache::bfcinfo(bfc)), 1L)
})
