## dmsa 0.99.36: two-time change inside dmsa_frame() (PI rulings 49-53)

test_that("the sign-flip null tests a mean and refuses a slope", {
  set.seed(2); n <- 80; P <- 6
  M <- matrix(stats::rnorm(n * P), n, P, dimnames = list(NULL, paste0("cg", 1:P)))
  M <- M + .5                                   # a common positive change
  al <- suppressMessages(dmsa_align(
    data.frame(cpg = colnames(M), d = 1, p_plus = .9),
    genes = rep("G1", P), level = "gene"))
  dat <- data.frame(.change = 1, cv = stats::rnorm(n), x = stats::rnorm(n))
  r <- dmsa_triangulate(M, dat, c(".change", "cv"), ".change", rep("G1", P),
                        al, B = 99, seed = 1, null = "signflip")
  expect_lt(r$p_coherence, .05)
  expect_lt(r$p_composite, .05)
  r2 <- dmsa_triangulate(M, dat, c(".change", "cv"), ".change", rep("G1", P),
                         al, B = 99, seed = 1, null = "signflip")
  expect_identical(r, r2)
  r0 <- dmsa_triangulate(M - .5, dat, c(".change", "cv"), ".change",
                         rep("G1", P), al, B = 99, seed = 1, null = "signflip")
  expect_gt(r0$p_coherence, .01)
  expect_error(dmsa_triangulate(M, dat, c("x", "cv"), "x", rep("G1", P), al,
                                B = 49, seed = 1, null = "signflip"),
               "tests a mean")
  expect_error(dmsa_triangulate(M, dat, c(".change", "cv"), ".change",
                                rep("G1", P), al, B = 49, seed = 1,
                                null = "signflip",
                                ri_group = rep(1:10, each = 8)),
               "random intercept")
})

test_that("a change frame must name its question and the exposure timing", {
  sim <- change_sim(nc = 15)
  expect_error(change_frame(sim, exposure_timing = "after_first_time"),
               "none is a default")
  expect_error(change_frame(sim, change = "change"), "exposure_timing")
  expect_error(change_frame(sim, change = "delta",
                            exposure_timing = "after_first_time"),
               "must be one of")
  expect_error(change_frame(sim, change = "change",
                            exposure_timing = "after_first_time",
                            batch = "no_such_chip"), "is not in `data`")
})

test_that("whole-sample change: one row per person, couples flipped together", {
  sim <- change_sim(nc = 30, shift = .6)
  sim$data <- sim$data[!(sim$data$ID == 1 & sim$data$time == 4), ]
  f <- change_frame(sim, change = "change", exposure_timing = "after_first_time")
  expect_identical(f$null, "signflip")
  expect_identical(f$change$design, "whole")
  expect_identical(f$change$flip_unit, "couple")
  expect_identical(f$change$n_people_both, 59L)
  expect_identical(f$change$n_people_one_time, 1L)
  expect_identical(nrow(f$data), 59L)
  expect_true("Epi_change" %in% f$covariates)        # differs between times
  expect_true("age" %in% f$covariates)               # the same at both times
  expect_match(f$change$sentence, "Did methylation change from 1 to 4")
  r <- suppressWarnings(suppressMessages(dmsa_report(f, overwrite = TRUE)))$results
  g <- r[r$level == "gene", ]
  expect_true(any(g$p_unit_adj < .05, na.rm = TRUE))
})

test_that("a fixed role inside couples is tested on each couple's difference", {
  sim <- change_sim(nc = 32, role_shift = .8)
  sim$data <- sim$data[sim$data$ID != 3, ]          # couple 2 keeps one partner
  f <- change_frame(sim, change = "change", exposure_timing = "before_first_time",
                    predictors = "sex",
                    predictor_levels = c("1" = "Fathers", "2" = "Mothers"))
  expect_identical(f$change$design, "role")
  expect_identical(f$null, "signflip")
  expect_identical(f$change$n_couples, 31L)
  expect_identical(f$change$n_couples_one_partner, 1L)
  expect_identical(nrow(f$data), 31L)
  expect_identical(f$change$focal, "Mothers")
  expect_match(f$change$sentence, "Did Mothers change differently from Fathers")
  r <- suppressWarnings(suppressMessages(dmsa_report(f, overwrite = TRUE)))$results
  expect_gt(sum(r$p_unit[r$level == "gene"] < .05, na.rm = TRUE), 10)
})

test_that("a between-person exposure exchanges whole couples", {
  sim <- change_sim(nc = 25)
  f <- change_frame(sim, change = "change", exposure_timing = "before_first_time",
                    predictors = "ace")
  expect_identical(f$change$design, "exposure")
  expect_identical(f$null, "exchange")
  expect_identical(f$change$exchange_unit, "couple")
  expect_identical(nrow(f$data), 50L)
  expect_true(all(table(f$data$.couple) == 2L))
  sim$data$ace[sim$data$time == 4] <- sim$data$ace[sim$data$time == 4] + 1
  expect_error(change_frame(sim, change = "change",
                            exposure_timing = "before_first_time",
                            predictors = "ace"), "differs between the two times")
})

test_that("a frame built without change is unchanged", {
  sim <- change_sim(nc = 20)
  d1 <- sim$data[sim$data$time == 1, ]
  withr::local_options(dmsa.pair_table = sim$pairs)
  f <- suppressWarnings(suppressMessages(dmsa_frame(
    d1, methylation = sim$cols, direction_source = "cpgdirection",
    outcomes = "ace", covariates = "Epi", blocks = "cID", chip = FALSE,
    systems = "hpa", module = FALSE, probe = FALSE, random_sets = 0,
    plots = FALSE, tables = FALSE, summary = FALSE, progress = FALSE,
    B = 49, seed = 1, outdir = tempfile())))
  expect_null(f$change)
  expect_identical(f$null, "exchange")
})

## ---- part 2: change given baseline, change predicts (Decisions 55-57) ----

test_that("each column's own nuisance gives per-column ANCOVA and HC3", {
  set.seed(4); n <- 90; P <- 6; units <- rep(c("G1", "G2"), each = 3)
  B0 <- matrix(stats::rnorm(n * P), n, P); x <- stats::rnorm(n); z <- stats::rnorm(n)
  M <- -.4 * B0 + .3 * z + .35 * x + matrix(stats::rnorm(n * P), n, P)
  colnames(M) <- colnames(B0) <- paste0("cg", 1:P)
  al <- suppressMessages(dmsa_align(
    data.frame(cpg = colnames(M), d = 1, p_plus = .9),
    genes = units, level = "gene"))
  dat <- data.frame(x = x, z = z, .change = 1)
  r <- dmsa_triangulate(M, dat, c("x", "z"), "x", units, al, B = 49,
                        seed = 1, nuisance = B0, winsor = NULL)
  pf <- attr(r, "probe_fits"); Ys <- scale(M)
  ref <- t(vapply(1:P, function(j)
    summary(stats::lm(Ys[, j] ~ scale(x) + scale(z) + B0[, j]))$coef[2, 1:2],
    numeric(2)))
  expect_equal(pf$b, unname(ref[, 1]), tolerance = 1e-10)
  expect_equal(pf$se, unname(ref[, 2]), tolerance = 1e-10)
  D <- .3 + .5 * B0 + matrix(stats::rnorm(n * P), n, P)
  colnames(D) <- colnames(B0)
  r2 <- dmsa_triangulate(D, dat, c(".change", "z"), ".change", units, al,
                         B = 49, seed = 1, null = "signflip", nuisance = B0,
                         winsor = NULL)
  pf2 <- attr(r2, "probe_fits"); zc <- as.numeric(scale(z))
  hc3 <- vapply(1:P, function(j) {
    Xj <- cbind(1, zc, B0[, j]); f <- stats::lm.fit(Xj, D[, j])
    A <- solve(crossprod(Xj)); h <- rowSums((Xj %*% A) * Xj)
    V <- A %*% crossprod(Xj * (f$residuals / (1 - h))) %*% A
    c(f$coefficients[1], sqrt(V[1, 1])) }, numeric(2))
  expect_equal(pf2$b, unname(hc3[1, ]), tolerance = 1e-10)
  expect_equal(pf2$se, unname(hc3[2, ]), tolerance = 1e-10)
  expect_error(dmsa_triangulate(M, dat, c("x", "z"), "x", units, al, B = 9,
                                seed = 1, nuisance = B0[, 1:3]),
               "a column for each")
})

test_that("change given baseline: an exposure, a role, the timing warnings", {
  sim <- change_sim(nc = 32, role_shift = .6)
  expect_error(change_frame(sim, change = "change_given_baseline",
                            exposure_timing = "after_first_time"),
               "name it in `predictors")
  f <- change_frame(sim, change = "change_given_baseline",
                    exposure_timing = "after_first_time", predictors = "ace")
  expect_identical(f$change$design, "exposure")
  expect_identical(f$null, "exchange")
  expect_true(f$change$nuisance)
  expect_identical(dim(f$change[["baseline_values", exact = TRUE]]), dim(f$M))
  expect_match(f$change$sentence, "Among people with the same methylation at 1")
  expect_warning(
    change_frame0 <- withr::with_options(
      list(dmsa.pair_table = sim$pairs),
      suppressMessages(dmsa_frame(
        sim$data, methylation = sim$cols, direction_source = "cpgdirection",
        id = "ID", time = "time", blocks = "cID", covariates = c("Epi", "age"),
        systems = "hpa", module = FALSE, probe = FALSE, random_sets = 0,
        plots = FALSE, tables = FALSE, summary = FALSE, progress = FALSE,
        B = 49, seed = 1, outdir = tempfile(),
        change = "change_given_baseline", exposure_timing = "before_first_time",
        predictors = "sex"))),
    "direct-like")
  expect_identical(change_frame0$change$design, "role")
  expect_identical(change_frame0$null, "signflip")
  r <- suppressWarnings(suppressMessages(dmsa_report(change_frame0,
                                                     overwrite = TRUE)))$results
  expect_gt(sum(r$p_unit[r$level == "gene"] < .05, na.rm = TRUE), 10)
  sim2 <- sim
  sim2$data <- sim2$data[!(sim2$data$ID %in% 1:3 & sim2$data$time == 1), ]
  expect_warning(
    fr <- withr::with_options(
      list(dmsa.pair_table = sim2$pairs),
      suppressMessages(dmsa_frame(
        sim2$data, methylation = sim2$cols, direction_source = "cpgdirection",
        id = "ID", time = "time", blocks = "cID", covariates = "Epi",
        systems = "hpa", module = FALSE, probe = FALSE, random_sets = 0,
        plots = FALSE, tables = FALSE, summary = FALSE, progress = FALSE,
        B = 49, seed = 1, outdir = tempfile(),
        change = "change_given_baseline", exposure_timing = "randomized",
        predictors = "ace"))),
    "cLDA")
  expect_identical(fr$change$n_people_second_only, 3L)
})

test_that("change predicts a later outcome, with and without the baseline", {
  sim <- change_sim(nc = 30)
  sim$data$bsi <- ifelse(sim$data$time == 4, stats::rnorm(nrow(sim$data)), NA)
  f <- change_frame(sim, change = "change_predicts",
                    exposure_timing = "after_first_time", outcomes = "bsi")
  expect_identical(f$change$design, "predicts")
  expect_identical(f$outcome, "bsi")
  expect_false(f$change$nuisance)
  expect_null(f$change[["baseline_values", exact = TRUE]])
  expect_match(f$change$sentence, "Does the change from 1 to 4 predict bsi")
  withr::local_options(dmsa.pair_table = sim$pairs)
  expect_warning(
    fa <- suppressMessages(dmsa_frame(
      sim$data, methylation = sim$cols, direction_source = "cpgdirection",
      id = "ID", time = "time", blocks = "cID", covariates = "Epi",
      systems = "hpa", module = FALSE, probe = FALSE, random_sets = 0,
      plots = FALSE, tables = FALSE, summary = FALSE, progress = FALSE,
      B = 49, seed = 1, outdir = tempfile(), change = "change_predicts",
      exposure_timing = "after_first_time", outcomes = "bsi",
      baseline_adjust = TRUE)),
    "Sorjonen")
  expect_true(fa$change$nuisance)
  expect_error(change_frame(sim, change = "change_predicts",
                            exposure_timing = "after_first_time",
                            predictors = "ace"), "not `predictors")
  expect_error(change_frame(sim, change = "change",
                            exposure_timing = "after_first_time",
                            baseline_adjust = TRUE),
               "belongs to change")
})

## ---- part 3: the chip as a random intercept in a change frame (58) ----

test_that("the chip incidence reproduces the stacked mixed model", {
  skip_if_not_installed("lme4")
  set.seed(3); np <- 120
  c1 <- rep(1:15, each = 8); c2 <- 15 + rep(1:15, each = 8)[sample(np)]
  mv <- sample(np, 10); c2[mv] <- sample(1:5, 10, TRUE)
  x <- stats::rnorm(np); u <- stats::rnorm(30) * .6; a <- stats::rnorm(np)
  y1 <- a + u[c1] + stats::rnorm(np, 0, .7)
  y2 <- a + .3 + .2 * x + u[c2] + stats::rnorm(np, 0, .7)
  A <- matrix(0, np, 30, dimnames = list(NULL, paste0("c", 1:30)))
  A[cbind(1:np, c2)] <- A[cbind(1:np, c2)] + 1
  A[cbind(1:np, c1)] <- A[cbind(1:np, c1)] - 1
  long <- data.frame(id = factor(rep(1:np, 2)), t = rep(0:1, each = np),
                     x = rep(x, 2), chip = factor(c(c1, c2)), y = c(y1, y2))
  m <- lme4::lmer(y ~ factor(id) + t:x + t + (1 | chip), data = long,
                  REML = TRUE)
  D <- matrix(y2 - y1, ncol = 1, dimnames = list(NULL, "cg1"))
  al <- suppressMessages(dmsa_align(data.frame(cpg = "cg1", d = 1,
                                               p_plus = .9),
                                    genes = "G1", level = "gene"))
  r <- dmsa_triangulate(D, data.frame(x = x), "x", "x", "G1", al, B = 19,
                        seed = 1, winsor = NULL, ri_incidence = A)
  pf <- attr(r, "probe_fits")
  expect_equal(pf$b / pf$se,
               unname(summary(m)$coefficients["t:x", "t value"]),
               tolerance = 1e-4)
  expect_gt(attr(pf, "ri_gamma"), 0)
  expect_error(dmsa_triangulate(D, data.frame(x = x), "x", "x", "G1", al,
                                B = 9, ri_incidence = A[1:10, ],
                                seed = 1), "one row per row")
})

test_that("batch = builds the incidence, the run check and the chip balance", {
  sim <- change_sim(nc = 32, shift = .6, chip_sd = .4, n_mixed = 10)
  f <- change_frame(sim, change = "change", exposure_timing = "after_first_time",
                    batch = "chip")
  A <- f$change$chip_incidence
  expect_identical(nrow(A), nrow(f$data))
  expect_true(all(rowSums(A) == 0))           # +1 second chip, -1 first chip
  expect_true(all(rowSums(abs(A)) == 2))
  expect_gt(f$change$n_mixed_chips, 0L)
  r <- suppressWarnings(suppressMessages(dmsa_report(f, overwrite = TRUE)))
  expect_false(is.null(r$change$run_effect))
  expect_true(all(c("overall_change", "within_chip_change", "same_sign") %in%
                    names(r$change$run_effect)))
  fr <- change_frame(sim, change = "change", exposure_timing = "before_first_time",
                     predictors = "sex", batch = "chip")
  Ar <- fr$change$chip_incidence
  expect_identical(nrow(Ar), nrow(fr$data))   # a couple: focal minus reference
  expect_true(all(rowSums(Ar) == 0))
  expect_identical(nrow(fr$change$chip_balance), 2L)
})

## ---- part 4: the report's words ------------------------------------------

test_that("a change frame names its term, its corrections and its file stem", {
  sim <- change_sim(nc = 32, shift = .5)
  f <- change_frame(sim, change = "change", exposure_timing = "after_first_time")
  expect_identical(.lab(f, ".change"), "change from 1 to 4")
  expect_false("frame_role" %in% f$corrections$field)
  expect_true(any(f$corrections$field == "chip" &
                    grepl("not modeled", f$corrections$action)))
  expect_identical(.rp_oc_file(".change"), "change")
  expect_identical(.rp_oc_file("BSI_anx"), "BSI_anx")
  fr <- change_frame(sim, change = "change", exposure_timing = "before_first_time",
                     predictors = "sex")
  expect_match(.lab(fr, ".change"), "^difference in change from 1 to 4, sex = 2 minus sex = 1$")
})

test_that("the direction sentence and the null words follow the question", {
  sim <- change_sim(nc = 32, shift = .5)
  f <- change_frame(sim, change = "change", exposure_timing = "after_first_time")
  expect_match(.rp_dir_sentence(f, ".change", 1, "FKBP5"),
               "^From 1 to 4, the methylation of FKBP5 changed toward a HIGHER")
  expect_match(.chg_null_words(f$change), "one sign for both partners")
  expect_no_match(.chg_differs_words(f$change), "Lord")
  fr <- change_frame(sim, change = "change", exposure_timing = "before_first_time",
                     predictors = "sex")
  expect_match(.rp_dir_sentence(fr, ".change", -1, "FKBP5"),
               "in the sex = 2 partner changed toward a LOWER expression tone relative to the sex = 1 partner")
  expect_match(.chg_null_words(fr$change), "HC3")
  expect_false(any(grepl("singletons|none declared", fr$corrections$issue)))
  expect_match(.chg_differs_words(fr$change), "Lord's paradox")
  fq <- change_frame(sim, change = "change_given_baseline",
                     exposure_timing = "before_first_time", predictors = "ace")
  expect_match(.rp_dir_sentence(fq, "ace", 1, "FKBP5"),
               "^Among people with the same methylation of FKBP5 at 1, higher")
  expect_match(.chg_null_words(fq$change), "Freedman-Lane")
  expect_match(.chg_methods_md(fq)[1], "ANCOVA on the 4 value")
  expect_match(.chg_panel_words(fq$change), "at equal 1 value")
})

test_that("summary.md opens with the question, and every row names it", {
  sim <- change_sim(nc = 32, shift = .6, chip_sd = .3, n_mixed = 10)
  od <- tempfile("dmsa_chg_md")
  f <- change_frame(sim, change = "change", exposure_timing = "after_first_time",
                    batch = "chip", tables = TRUE, summary = TRUE, outdir = od)
  r <- suppressWarnings(suppressMessages(dmsa_report(f, overwrite = TRUE)))
  md <- readLines(file.path(od, "summary.md"), encoding = "UTF-8")
  q <- grep("^## The question", md); s <- grep("^## Summary", md)
  expect_length(q, 1L); expect_true(q < s)
  sec <- paste(md[q:s], collapse = "\n")
  expect_match(sec, "What was asked")
  expect_match(sec, "The null")
  expect_match(sec, "Composition-adjusted change: Epi_change")
  expect_match(sec, "chip\\(s\\) hold both times")
  expect_match(paste(md, collapse = "\n"), "> Change from 1 to 4: both times")
  u <- utils::read.csv(file.path(od, "tables", "units.csv"))
  expect_true("question" %in% names(u))
  expect_true(all(u$question == "change"))
  expect_true(all(r$results$question == "change"))
  if (!is.null(r$change$run_effect))
    expect_true(all(r$change$run_effect$question == "change"))
})

## Decision 61: the sign-flip null flips, with each block's sign, the
## covariates that change with time, and refits. A covariate whose change
## carries the time shift, centred and held fixed (the earlier residual
## flip), let the reduced model absorb the blocks' sign pattern; under a swap
## of each couple's two times the joint flip is exact.
sf_plasmode <- function(R, flip, mu = 3, cv_shift = 3, nc = 30, P = 16,
                        null = "signflip") {
  set.seed(11)
  n <- 2 * nc; cpl <- rep(seq_len(nc), each = 2)
  d <- rep(c(1, -1), length.out = P)
  al <- dmsa_align(data.frame(cpg = paste0("cg", seq_len(P)), d = d,
                              p_plus = ifelse(d > 0, .9, .1)),
                   genes = rep(paste0("G", 1:4), each = P / 4), level = "gene")
  Y0 <- sweep(matrix(stats::rnorm(n * P), n, P), 2, mu * d, "+")
  colnames(Y0) <- paste0("cg", seq_len(P))
  cv0 <- cv_shift + stats::rnorm(n)
  vapply(seq_len(R), function(r) {
    set.seed(1000 + r)
    s <- (2 * stats::rbinom(nc, 1, .5) - 1)[cpl]
    dat <- data.frame(.change = 1, cv = cv0 * s, cpl = cpl)
    res <- suppressWarnings(dmsa_triangulate(Y0 * s, dat,
      rhs = c(".change", "cv"), term = ".change",
      units = rep(paste0("G", 1:4), each = P / 4), alignment = al,
      block = "cpl", B = 49, seed = r, weighting = "flat", null = null,
      flip = flip))
    min(res$p_omnibus_adj, na.rm = TRUE) }, numeric(1))
}

test_that("the sign flip carries a covariate's change with the block (Decision 61)", {
  pj <- sf_plasmode(40, flip = "cv")
  pf <- sf_plasmode(40, flip = NULL)
  expect_lte(mean(pj < .05), .15)
  expect_gt(mean(pf < .1), mean(pj < .1) + .1)
  expect_error(sf_plasmode(1, flip = "cv", null = "exchange"), "flip")
})

test_that("the run-effect note says what cancels in a partners' difference", {
  sim <- change_sim(nc = 30)
  fr <- change_frame(sim, change = "change", exposure_timing = "before_first_time",
                     predictors = "sex")
  fr$change$n_mixed_chips <- 0L; fr$change$batch <- "chip"
  md <- dmsa:::.chg_report_md(fr, list())
  expect_true(any(grepl("cancels in the partners' difference", md, fixed = TRUE)))
  fw <- change_frame(sim, change = "change", exposure_timing = "after_first_time")
  fw$change$n_mixed_chips <- 0L; fw$change$batch <- "chip"
  expect_true(any(grepl("cannot separate the change", dmsa:::.chg_report_md(fw, list()),
                        fixed = TRUE)))
})

test_that("which covariates flip, a mean with no covariates, and no blocks note for couples", {
  sim <- change_sim(nc = 30)
  f <- change_frame(sim, change = "change", exposure_timing = "after_first_time")
  expect_identical(f$change$flip_covariates, "Epi_change")
  expect_identical(dmsa:::.chg_flip(f), "Epi_change")
  f0 <- change_frame(sim, change = "change", exposure_timing = "after_first_time",
                     covariates = NULL)
  expect_identical(f0$null, "signflip")
  expect_null(dmsa:::.chg_flip(f0))
  fr <- change_frame(sim, change = "change", exposure_timing = "before_first_time",
                     predictors = "sex")
  expect_setequal(fr$change$flip_covariates, fr$covariates)
  msgs <- character(0)
  withr::with_options(list(dmsa.pair_table = sim$pairs), withCallingHandlers(
    suppressWarnings(dmsa_frame(
      sim$data, methylation = sim$cols, direction_source = "cpgdirection",
      id = "ID", time = "time", blocks = "cID", covariates = "Epi",
      systems = "hpa", module = FALSE, probe = FALSE, random_sets = 0,
      plots = FALSE, tables = FALSE, summary = FALSE, progress = FALSE,
      B = 19, seed = 1, outdir = tempfile(), change = "change",
      exposure_timing = "before_first_time", predictors = "sex")),
    message = function(m) { msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage") }))
  expect_false(any(grepl("no exchangeability blocks", msgs)))
})

## the fixture pair tables above are set for one call or one test at a time;
## a table left in options() would feed every later test file of the session
## and turn cpgdirection's live answers into "no CpG x gene pair survived"
test_that("the change tests leave no pair table behind", {
  expect_null(getOption("dmsa.pair_table"))
})
