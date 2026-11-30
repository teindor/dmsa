## A unit in which every direction call sits at an expected accuracy of .50
## (p_plus = .5) has a zero multiplier and therefore no aligned score. The main
## report lists such a unit as untested; the moderated report used to stop on
## it ("every multiplier is zero"). It now leaves the unit out and says so.

.mlo_frame <- function(p_c = .5, od = tempfile("dmsa_mlo"), ...) {
  set.seed(77)
  map <- data.frame(
    gene = rep(c("NR3C1", "FKBP5", "BAG1"), each = 2), system_id = 1L,
    system = "HPA axis", probe = sprintf("cg%02d", 1:6),
    column = sprintf("cg%02d", 1:6),
    best_direction = c(-1, -1, 1, 1, -1, -1),
    p_plus = c(.1, .15, .9, .85, p_c, p_c), stringsAsFactors = FALSE)
  n <- 80
  d <- data.frame(y = rnorm(n), sex = rep(c(1, 2), each = n / 2),
                  cov1 = rnorm(n), cID = rep(seq_len(n / 2), 2))
  for (cl in map$column) d[[cl]] <- stats::plogis(rnorm(n))
  suppressMessages(dmsa_frame(d, map = map, outcomes = "y",
    covariates = "cov1", blocks = "cID", moderation = TRUE, mod = "sex",
    B = 19, plots = FALSE, progress = FALSE, beep = FALSE, outdir = od, ...))
}

test_that("the moderated report leaves out a unit without weight and says so", {
  od <- tempfile("dmsa_mlo")
  f <- .mlo_frame(od = od)
  msgs <- character(0)
  r <- withCallingHandlers(suppressWarnings(dmsa_report(f)),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage")
    })
  expect_s3_class(r, "dmsa_report")
  lo <- r$moderation_left_out
  expect_s3_class(lo, "data.frame")
  expect_identical(names(lo), c("level", "family", "unit"))
  expect_identical(lo$unit[lo$level == "gene"], "BAG1")
  expect_setequal(lo$unit[lo$level == "probe"], c("cg05", "cg06"))
  expect_false("system" %in% lo$level)
  mo <- r$moderation
  expect_setequal(mo$unit[mo$level == "gene"], c("NR3C1", "FKBP5"))
  expect_setequal(mo$unit[mo$level == "probe"], sprintf("cg%02d", 1:4))
  expect_true(all(mo$n_family[mo$level == "gene"] == 2L))
  expect_true(all(is.finite(mo$p_composite)))
  expect_equal(sum(grepl("Left out of the moderated test", msgs)), 1L)
  sm <- readLines(r$summary)
  expect_true(any(grepl("^## Units not in the moderated test", sm)))
  expect_true(any(grepl("1 gene \\(BAG1\\); 2 probes \\(cg05, cg06\\)", sm)))
  f_csv <- file.path(od, "tables", "moderation_left_out.csv")
  expect_true(file.exists(f_csv))
  expect_equal(nrow(utils::read.csv(f_csv)), 3L)
})

test_that("with weight on every unit nothing is left out and nothing is said", {
  od <- tempfile("dmsa_mlo")
  f <- .mlo_frame(p_c = .2, od = od)
  msgs <- character(0)
  r <- withCallingHandlers(suppressWarnings(dmsa_report(f)),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage")
    })
  expect_null(r$moderation_left_out)
  expect_setequal(r$moderation$unit[r$moderation$level == "gene"],
                  c("NR3C1", "FKBP5", "BAG1"))
  expect_false(any(grepl("Left out of the moderated test", msgs)))
  expect_false(any(grepl("Units not in the moderated test",
                         readLines(r$summary))))
  expect_false(file.exists(file.path(od, "tables",
                                     "moderation_left_out.csv")))
})

test_that(".rp_units() keeps every unit unless weighted_only is asked for", {
  f <- .mlo_frame(tables = FALSE, summary = FALSE)
  u0 <- dmsa:::.rp_units(f, "gene")
  expect_setequal(names(u0[[1]]), c("NR3C1", "FKBP5", "BAG1"))
  expect_null(attr(u0, "left_out"))
  u1 <- dmsa:::.rp_units(f, "gene", weighted_only = TRUE)
  expect_setequal(names(u1[[1]]), c("NR3C1", "FKBP5"))
  expect_identical(attr(u1, "left_out")$unit, "BAG1")
  mp <- f$sets[[1]]$map
  expect_true(dmsa:::.rp_has_weight(mp, which(mp$gene == "NR3C1")))
  expect_false(dmsa:::.rp_has_weight(mp, which(mp$gene == "BAG1")))
})
