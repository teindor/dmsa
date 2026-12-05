# Four levels in mediation and moderated mediation (0.99.32): dmsa_modmed()
# opens one system role into system > module > gene > probe. The engine is
# untouched: (i) the stream statistic is .med_fl()'s; (ii) the result of a
# call is the same with and without the levels; (iii) the correction is the
# permutation maximum of Boca et al. (2014), checked against a hand
# computation; (iv) a planted gene-level mediator is found at its level.

lv_data <- function(n = 160, seed = 11) {
  set.seed(seed)
  mp <- utils::read.csv(system.file("extdata", "coverage_v4_full.csv", package = "dmsa"))
  mp <- mp[is.finite(mp$best_direction) & mp$system_id %in% c(1, 2, 15, 24), ]
  pr <- unique(mp$probe)
  B <- matrix(plogis(rnorm(n * length(pr), sd = 1.2)), n, length(pr), dimnames = list(NULL, pr))
  dat <- data.frame(EPDS = rnorm(n), age = rnorm(n), support = rnorm(n),
                    chip = factor(rep(seq_len(n / 8), each = 8)), fam = factor(rep(seq_len(n / 2), each = 2)))
  list(B = B, dat = dat)
}

test_that("the stream statistic is the engine's statistic on the same permutations", {
  set.seed(3); n <- 90
  D <- scale(cbind(x = rnorm(n), m = rnorm(n), c1 = rnorm(n), y = rnorm(n)), scale = FALSE)
  D[, "y"] <- D[, "y"] + .3 * D[, "m"]; D <- scale(D, scale = FALSE)
  So <- stats::cov(D); S <- So; S["m", "m"] <- S["m", "m"] - .2
  blk <- factor(rep(seq_len(n / 3), each = 3)); str <- factor(rep(1:2, each = n / 2))
  cases <- list(list(blocks = NULL, mode = "within", strata = NULL), list(blocks = blk, mode = "within", strata = NULL),
                list(blocks = blk, mode = "exchange", strata = NULL), list(blocks = NULL, mode = "within", strata = str),
                list(blocks = blk, mode = "exchange", strata = str))
  for (cs in cases) for (pv in c("hc", "homoscedastic")) {
    set.seed(8); e <- dmsa:::.med_fl(D, S, c("m", "x", "c1"), "y", "m", n, 59L, cs$blocks, block_mode = cs$mode, Sobs = So, pivot = pv, strata = cs$strata)
    set.seed(8); pm <- dmsa:::.lv_perms(n, 59L, cs$blocks, cs$mode, cs$strata)
    s <- dmsa:::.lv_stream_fl(D, S, So, c("m", "x", "c1"), "y", "m", n, pm, pv)
    expect_identical(s$t, e$t); expect_identical(s$p, e$p); expect_identical(s$b, e$b); expect_identical(s$se, e$se)
    expect_length(s$tn, 59L); expect_identical(s$df, n - 4L)
  }
})

test_that("the matrix form of the stream statistic equals a one-at-a-time loop", {
  ## the loop: fit + permuted residuals, centred, then the statistic of .med_fl() written out
  loop <- function(D, S, So, xn, yn, term, n, perms, pivot) {
    Sxx <- S[xn, xn, drop = FALSE]; Sxxi <- solve(Sxx); Soo <- So[xn, xn, drop = FALSE]
    A <- Sxxi %*% Soo %*% Sxxi; Ofs <- Soo - Sxx; kk <- length(xn) + 1L; j <- match(term, xn)
    Xc <- D[, xn, drop = FALSE]; y <- D[, yn]; red <- setdiff(xn, term)
    fit <- if (length(red)) as.numeric(D[, red, drop = FALSE] %*% dmsa:::.med_reg(So, red, yn, n)$b) else rep(0, n)
    r <- y - fit
    vapply(perms, function(ix) {
      yp <- fit + r[ix]; yp <- yp - mean(yp)
      Sxy <- as.numeric(crossprod(Xc, yp)) / (n - 1); b <- as.numeric(Sxxi %*% Sxy)
      if (pivot == "homoscedastic") {
        s2 <- sum(yp^2) / (n - 1) - 2 * sum(b * Sxy) + as.numeric(crossprod(b, Soo %*% b))
        b[j] / sqrt(s2 * A[j, j] / (n - kk))
      } else {
        e <- as.numeric(yp - Xc %*% b)
        Sc <- Xc * e + matrix(as.numeric(Ofs %*% b), n, length(xn), byrow = TRUE)
        V <- Sxxi %*% crossprod(Sc) %*% Sxxi / (n - 1)^2
        b[j] / sqrt(V[j, j])
      } }, numeric(1))
  }
  for (n in c(60L, 333L)) {
    set.seed(n); D <- scale(cbind(x = rnorm(n), m = rnorm(n), c1 = rnorm(n), xw = rnorm(n), y = rnorm(n)), scale = FALSE)
    D[, "y"] <- D[, "y"] + .3 * D[, "m"] * (1 + abs(D[, "x"])); D <- scale(D, scale = FALSE)
    So <- stats::cov(D); S <- So; S["m", "m"] <- S["m", "m"] - .2; S["x", "x"] <- S["x", "x"] - .1
    pm <- dmsa:::.lv_perms(n, 1500L)                         # more than one slice at n = 333
    for (pv in c("hc", "homoscedastic")) for (xn in list(c("m", "x", "c1", "xw"), "m")) {
      want <- loop(D, S, So, xn, "y", "m", n, pm, pv)
      got <- dmsa:::.lv_stream_fl(D, S, So, xn, "y", "m", n, pm, pv)
      expect_equal(got$tn, want, tolerance = 1e-10)
      expect_identical(dmsa:::.lv_stream_fl(D, S, So, xn, "y", "m", n, matrix(unlist(pm), nrow = n), pv)$tn, got$tn)
      one <- dmsa:::.lv_stream_fl(D, S, So, xn, "y", "m", n, NULL, pv)    # observed alone
      expect_identical(one[c("t", "b", "se", "df")], got[c("t", "b", "se", "df")])
      expect_true(is.na(one$p) && is.null(one$tn))
    }
  }
})

test_that("Boca's permutation maximum, by hand", {
  ra <- c(.10, .30, .05); rb <- c(.40, .20, .02)            # unit 1: a weaker; units 2 and 3: b weaker
  RA <- rbind(c(.20, .9, .01), c(-.05, .9, .30), c(.02, .9, -.01), c(.11, .9, .04))
  RB <- rbind(c(.9, .10, .9), c(.9, -.25, .9), c(.9, .05, .9), c(.9, .21, .9))
  S <- abs(ra * rb)                                           # .04, .06, .001
  SP <- cbind(abs(RA[, 1] * rb[1]), abs(ra[2] * RB[, 2]), abs(ra[3] * RB[, 3]))
  mx <- apply(SP, 1, max)
  want <- vapply(S, function(s) (1 + sum(mx >= s)) / 5, numeric(1))
  got <- dmsa:::.lv_boca(ra, rb, RA, RB, list(1:3))[[1]]
  expect_equal(got, want)
  ## Algorithm S2 of the supplement: per unit the larger of the two permuted products
  SP2 <- pmax(abs(sweep(RA, 2, rb, `*`)), abs(sweep(RB, 2, ra, `*`))); mx2 <- apply(SP2, 1, max)
  got2 <- dmsa:::.lv_boca(ra, rb, RA, RB, list(1:3), rule = "both")[[1]]
  expect_equal(got2, vapply(S, function(s) (1 + sum(mx2 >= s)) / 5, numeric(1)))
  expect_true(all(got2 >= got))
  one <- dmsa:::.lv_boca(ra, rb, RA, RB, list(1L, 2L, 3L))      # a family of one: the weaker path's own p
  expect_equal(one[[2]][2], (1 + sum(abs(RB[, 2]) >= abs(rb[2]))) / 5)
  expect_true(all(is.na(one[[1]][2:3])))
})

test_that("levels are added and nothing else in the result moves", {
  skip_if_not(nzchar(system.file("extdata", "coverage_v4_full.csv", package = "dmsa")))
  d <- lv_data()
  args <- list(d$dat, methylation = d$B, map = "alpha", x = "support", m = "hpa", y = "EPDS", covariates = "age",
               chip = "chip", block = "fam", B = 99, seed = 1)
  f <- suppressWarnings(do.call(dmsa_modmed, args))
  f0 <- suppressWarnings(do.call(dmsa_modmed, c(args, list(levels = "system"))))
  keep <- setdiff(names(f), c("levels", "call"))
  expect_identical(f[keep], f0[keep])
  expect_null(f0$levels)
  lv <- f$levels$hpa; tb <- lv$table
  expect_identical(attr(f$levels, "role"), "m")
  expect_setequal(unique(tb$level), c("system", "module", "gene", "probe"))
  expect_identical(unname(lv$families[["system"]]), 1L)
  expect_identical(as.integer(table(tb$level)[names(lv$families)]), as.integer(lv$families))
  ## the system row: the estimates of the main result; its p on the shared stream
  expect_equal(tb$a[tb$level == "system"], f$paths[["a[support]"]]$b, tolerance = 1e-12)
  expect_equal(tb$b[tb$level == "system"], f$paths[["b[hpa]"]]$b, tolerance = 1e-12)
  expect_equal(tb$estimate[tb$level == "system"], f$indices$IE$est, tolerance = 1e-12)
  expect_equal(tb$p_level[tb$level == "system"], tb$p_unit[tb$level == "system"])   # a family of one
  expect_true(all(tb$p_tree >= tb$p_level - 1e-12))
  expect_true(all(tb$p_level >= 1 / 100 & tb$p_level <= 1))
  expect_true(all(tb$rung[tb$level == "probe"] == "probe"))
  expect_true(all(tb$indicators[tb$level == "gene"] >= 2L))
  ## the conservative rule never gives a smaller p, and moves nothing else
  fc <- suppressWarnings(do.call(dmsa_modmed, c(args, list(level_correction = "boca_conservative"))))
  tc <- fc$levels$hpa$table
  expect_identical(tc[, setdiff(names(tc), c("p_level", "p_tree"))], tb[, setdiff(names(tb), c("p_level", "p_tree"))])
  expect_true(all(tc$p_level >= tb$p_level) && all(tc$p_tree >= tb$p_tree))
  ## a named unit alone
  g <- tb$unit[tb$level == "gene"][1]
  f1 <- suppressWarnings(do.call(dmsa_modmed, c(args, list(levels = c("system", "gene"), units = g))))
  expect_setequal(f1$levels$hpa$table$unit, c("hpa", g))
  ## a column in the opened role: nothing to open
  f2 <- suppressWarnings(dmsa_modmed(d$dat, methylation = d$B, map = "alpha", x = "hpa", m = "support", y = "EPDS", B = 49, seed = 1))
  expect_null(f2$levels)
  f3 <- suppressWarnings(dmsa_modmed(d$dat, methylation = d$B, map = "alpha", x = "hpa", m = "support", y = "EPDS", B = 49, seed = 1,
                                     level_role = "x", levels = c("system", "module")))
  expect_setequal(unique(f3$levels$hpa$table$level), c("system", "module"))
  expect_identical(attr(f3$levels, "role"), "x")
})

test_that("a planted gene-level mediator is named at the gene level, and moderated mediation runs", {
  skip_if_not(nzchar(system.file("extdata", "coverage_v4_full.csv", package = "dmsa")))
  d <- lv_data(n = 240, seed = 5)
  sn <- utils::read.csv(gzfile(system.file("extdata", "coverage_v6_cpgdirection.csv.gz", package = "dmsa")), stringsAsFactors = FALSE)
  sn <- sn[sn$tissue == "blood" & sn$system_id == 2 & is.finite(sn$best_direction) & sn$probe %in% colnames(d$B), ]
  g <- names(sort(table(sn$gene), decreasing = TRUE))[1]
  k <- sn$gene == g; pr <- unique(sn$probe[k]); dir <- sn$best_direction[match(pr, sn$probe)]
  set.seed(9); eta <- .6 * as.numeric(scale(d$dat$support)) + rnorm(nrow(d$dat))
  for (j in seq_along(pr)) d$B[, pr[j]] <- stats::plogis(dir[j] * 1.2 * eta + rnorm(nrow(d$dat), sd = .6))
  d$dat$EPDS <- .6 * eta + rnorm(nrow(d$dat))
  f <- suppressWarnings(dmsa_modmed(d$dat, methylation = d$B, map = "alpha", x = "support", m = "hpa", y = "EPDS", B = 199, seed = 2))
  tb <- f$levels$hpa$table; gr <- tb[tb$level == "gene", ]
  expect_identical(gr$unit[which.min(gr$p_level)], g)
  expect_lt(gr$p_level[gr$unit == g], .05)
  expect_gt(gr$omega[gr$unit == g], .5)
  ## moderated mediation, both stages: three products per unit, combined by Holm
  d$dat$w <- rnorm(nrow(d$dat))
  fm <- suppressWarnings(dmsa_modmed(d$dat, methylation = d$B, map = "alpha", x = "support", m = "hpa", w = "w", y = "EPDS",
                                     w_on = "both", B = 49, seed = 2, levels = c("system", "module", "gene")))
  tm <- fm$levels$hpa$table
  expect_setequal(unique(tm$effect), c("IE", "IMM"))
  expect_true(all(is.na(tm$a[tm$effect == "IMM"])))
  expect_true(all(tm$p_level[tm$effect == "IMM"] > 0 & tm$p_level[tm$effect == "IMM"] <= 1))
})
