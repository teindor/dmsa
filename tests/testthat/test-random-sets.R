## The comparison against random gene sets (PI ruling 2026-12-04).
##
## dmsa_report() names a system or module when its aligned score is associated
## with the outcome. p_random asks the second question: is it associated MORE
## than a random set of reference genes of the same size? It is an added
## column. These tests hold four things:
##   1. nothing dmsa_report() returned before changes, with the comparison on
##      or off;
##   2. the score is the engine's own (dmsa_test) and p_random is what an
##      independently written loop gives;
##   3. it does what it is for: when the outcome moves the whole reference,
##      units are still named, and only the unit that moves more than the
##      rest is graded "high";
##   4. the background is the whole reference, also when `systems =` selects
##      a few systems.
##   5. (0.99.34, PI rulings 2026-12-06) the comparison asks both questions
##      the report asks: p_random on the direction-aligned score,
##      p_random_diffuse on the non-directional score of the diffuse lens, on
##      the same random sets, and p_random_any as one comparison over both;
##      the grade reads p_random_any; p_random and z_random are those of
##      0.99.33, draw for draw.
## The pair table is injected through options(dmsa.pair_table = ...), so the
## tests run on made-up data whose content is known.

.rs_new <- c("p_random", "z_random", "p_random_diffuse", "p_random_any",
             "confidence")

## made-up data on the bundled Alpha reference: `per_gene` CpGs per gene,
## `global` moves every CpG along its direction call, `planted` moves the
## signed genes of one system along direction x polarity
.rs_sim <- function(n = 120, per_gene = 1, seed = 20261205, planted_sid = "2",
                    planted = 0.6, global = 0, chips = TRUE) {
  ref <- alpha_reference()
  rs <- ref$systems
  pol <- ref$polarity
  if (inherits(pol, "dmsa_polarity")) pol <- pol$polarity
  withr::local_seed(seed)
  genes <- sort(unique(rs$gene))
  pairs <- data.frame(
    cpg_id = sprintf("cg%07d", seq_len(length(genes) * per_gene)),
    target_gene = rep(genes, each = per_gene), stringsAsFactors = FALSE)
  pairs$best_direction <- sample(c(-1, 1), nrow(pairs), replace = TRUE)
  conf <- stats::runif(nrow(pairs), .6, .95)
  pairs$probability_plus1 <- ifelse(pairs$best_direction > 0, conf, 1 - conf)
  pairs$usable <- TRUE
  pairs$abstain_reason <- NA_character_
  pairs$best_evidence <- "catalogue_single"
  pairs$direction_tier <- "M"
  d <- data.frame(y = stats::rnorm(n), cov1 = stats::rnorm(n),
                  cID = rep(seq_len(n / 2), each = 2))
  if (chips) d$chip <- factor(rep(seq_len(n / 8), each = 8))
  Z <- matrix(stats::rnorm(n * nrow(pairs)), n, nrow(pairs),
              dimnames = list(NULL, pairs$cpg_id))
  ys <- as.numeric(scale(d$y))
  m <- 2 * pairs$probability_plus1 - 1
  if (global != 0) Z <- Z + outer(ys, global * sign(m))
  if (planted != 0) {
    w <- pol$w_g[match(paste(planted_sid, pairs$target_gene),
                       paste(pol$system_id, pol$gene))]
    w[is.na(w)] <- 0
    Z <- Z + outer(ys, planted * sign(m) * sign(w))
  }
  list(data = cbind(d, as.data.frame(stats::plogis(Z))), pairs = pairs,
       cols = pairs$cpg_id, systems = rs, polarity = pol)
}

.rs_frame <- function(sim, ..., chip = "chip") {
  old <- options(dmsa.pair_table = sim$pairs); on.exit(options(old))
  suppressWarnings(suppressMessages(dmsa_frame(
    sim$data, methylation = sim$cols, direction_source = "cpgdirection",
    outcomes = "y", covariates = "cov1", blocks = "cID", chip = chip,
    plots = FALSE, progress = FALSE, beep = FALSE,
    outdir = tempfile("dmsa_rs"), ...)))
}

.rs_report <- function(f) suppressWarnings(suppressMessages(dmsa_report(f)))

## M-values and per-CpG least-squares fits computed here, with lm(), from the
## raw made-up data - nothing of the package's own fits is reused
.rs_lm <- function(sim, cols, rhs = "y + cov1 + chip") {
  be <- as.matrix(sim$data[, cols, drop = FALSE])
  be <- pmin(pmax(be, 1e-4), 1 - 1e-4)
  M <- log2(be / (1 - be))
  out <- t(apply(M, 2, function(v) summary(stats::lm(
    stats::as.formula(paste("v ~", rhs)), data = sim$data))$coefficients[
      "y", c("Estimate", "Std. Error")]))
  data.frame(column = cols, b = unname(out[, 1]), se = unname(out[, 2]),
             stringsAsFactors = FALSE)
}

test_that("random_sets is validated: a whole number, FALSE or 0 turns it off", {
  expect_identical(.rs_arg(2000), 2000L)
  expect_identical(.rs_arg(TRUE), 2000L)
  expect_identical(.rs_arg(FALSE), 0L)
  expect_identical(.rs_arg(0), 0L)
  expect_identical(.rs_arg(NULL), 0L)
  expect_identical(.rs_arg(99), 99L)
  expect_error(.rs_arg(50), "below 99")
  expect_error(.rs_arg(-1), "whole number")
  expect_error(.rs_arg(1500.5), "whole number")
  expect_error(.rs_arg("many"), "whole number")
  expect_error(.rs_arg(c(100, 200)), "whole number")
  expect_identical(formals(dmsa_frame)$random_sets, 2000)
})

test_that("nothing dmsa_report() returned before changes, on or off", {
  sim <- .rs_sim()
  f_on <- .rs_frame(sim, systems = c(1, 2, 15), B = 49, seed = 5,
                    module = TRUE)
  f_off <- .rs_frame(sim, systems = c(1, 2, 15), B = 49, seed = 5,
                     module = TRUE, random_sets = FALSE)
  ## the frame: two new elements, everything else identical
  expect_identical(f_on$random_sets, 2000L)
  expect_identical(f_off$random_sets, 0L)
  expect_null(f_off$background)
  same <- setdiff(names(f_on), c("random_sets", "background", "outdir",
                                 "pilot"))
  expect_identical(unclass(f_on)[same], unclass(f_off)[same])

  set.seed(99); r_on <- .rs_report(f_on); s_on <- .Random.seed
  set.seed(99); r_off <- .rs_report(f_off); s_off <- .Random.seed
  ## the comparison and its added table leave the session's random stream
  ## exactly where the report without them leaves it (with gt installed the
  ## report writes HTML tables, and gt draws a random id for each of them)
  expect_identical(s_on, s_off)

  expect_identical(setdiff(names(r_on$results), names(r_off$results)), .rs_new)
  expect_false(any(.rs_new %in% names(r_off$results)))
  x <- r_on$results
  for (v in .rs_new) x[[v]] <- NULL
  ## every column, every row, every attribute (the permutation nulls and the
  ## per-probe fits travel as attributes of the results table)
  expect_identical(x, r_off$results)
  expect_identical(r_on$probes, r_off$probes)
  expect_identical(r_on$shape, r_off$shape)
  expect_identical(r_on$moderation, r_off$moderation)
  expect_identical(r_on$qc, r_off$qc)
  expect_null(r_off$random_sets)
  expect_s3_class(r_on$random_sets, "data.frame")

  ## files: one new table, three new columns, one new summary section
  t_on <- file.path(r_on$outdir, "tables"); t_off <- file.path(r_off$outdir,
                                                              "tables")
  expect_true(file.exists(file.path(t_on, "random_sets.csv")))
  expect_false(file.exists(file.path(t_off, "random_sets.csv")))
  u_on <- utils::read.csv(file.path(t_on, "units.csv"))
  u_off <- utils::read.csv(file.path(t_off, "units.csv"))
  expect_identical(setdiff(names(u_on), names(u_off)), .rs_new)
  expect_identical(u_on[names(u_off)], u_off)
  expect_true(all(.rs_new %in% names(utils::read.csv(file.path(t_on,
                                                              "hits.csv")))))
  sm_on <- readLines(r_on$summary); sm_off <- readLines(r_off$summary)
  expect_true(any(grepl("^## Named units against random gene sets", sm_on)))
  expect_true(any(grepl("^\\| `p_random`, `z_random`, `p_random_diffuse`", sm_on)))
  expect_false(any(grepl("random gene sets|p_random", sm_off)))
  ## the section closes the file and the glossary gains one row; every other
  ## line of the summary is the one written with the comparison off
  drop_clock <- function(z) z[!grepl("^Runtime:", z)]
  head_on <- sm_on[seq_len(grep("^## Named units against random gene sets",
                                sm_on) - 2L)]
  head_on <- head_on[!grepl("^\\| `p_random`, `z_random`, `p_random_diffuse`",
                            head_on)]
  expect_identical(drop_clock(head_on), drop_clock(sm_off))
})

test_that("the score is dmsa_test()'s and p_random is an independent loop's", {
  sim <- .rs_sim()
  f <- .rs_frame(sim, systems = c(1, 2, 15), B = 49, seed = 5, module = TRUE,
                 gene = FALSE, probe = FALSE)
  rs <- .rs_compare(f, "y", c("system", "module"))
  expect_true(all(c("system", "module") %in% rs$level))
  expect_true(all(rs$n_background == length(unique(sim$pairs$target_gene))))

  fit <- .rs_lm(sim, sim$cols)
  pr <- sim$pairs
  pr$b <- fit$b; pr$se <- fit$se
  ## the package's per-CpG fits are lm()'s (a random chip enters as a factor)
  k <- match(pr$cpg_id, f$background$fits$y$column)
  expect_false(anyNA(k))
  expect_equal(f$background$fits$y$b[k], pr$b, tolerance = 1e-9)
  expect_equal(f$background$fits$y$se[k], pr$se, tolerance = 1e-9)

  pol <- sim$polarity
  m <- 2 * pr$probability_plus1 - 1
  num <- tapply(m * pr$b / pr$se^2, pr$target_gene, sum)
  den <- tapply(m^2 / pr$se^2, pr$target_gene, sum)
  qn <- tapply(abs(m) * pr$b^2, pr$target_gene, sum)
  qw <- tapply(abs(m), pr$target_gene, sum)
  pool <- names(den)
  seed_of <- function(seed, level, sid, unit) {
    key <- utf8ToInt(paste(level, sid, unit, sep = "|"))
    (seed + 7919 + sum(key * seq_along(key))) %% 2147483647
  }
  for (i in seq_len(nrow(rs))) {
    u <- rs[i, ]
    sid <- sim$systems$system_id[match(u$system, sim$systems$system)]
    g <- unique(f$sets[[sid]]$map$gene)
    if (u$level == "system") {
      w <- sign(pol$w_g[match(paste(sid, g), paste(pol$system_id, pol$gene))])
      w[is.na(w)] <- 0
    } else {
      g <- g[g %in% f$modules$gene[f$modules$system_id == sid &
                                     f$modules$module == u$unit]]
      w <- rep(1, length(g))
    }
    g <- g[w != 0]; w <- w[w != 0]
    expect_identical(length(g), u$n_genes_random)
    if (length(g) < 2L) {
      expect_true(is.na(u$p_random)); next
    }
    ## (a) the set's score is the engine's expected-sign z on these fits
    rows <- which(pr$target_gene %in% g)
    wr <- w[match(pr$target_gene[rows], g)]
    al <- data.frame(
      probe = pr$cpg_id[rows], gene = pr$target_gene[rows],
      s = pr$best_direction[rows] * wr,
      p_s_plus = pr$probability_plus1[rows] * (wr > 0) +
        (1 - pr$probability_plus1[rows]) * (wr < 0))
    expect_equal(u$z_set,
                 dmsa_test(pr$b[rows], pr$se[rows], al, method = "expected")$z,
                 tolerance = 1e-8)
    ## (b) p_random from a loop written here, on the lm() fits
    set.seed(seed_of(5, u$level, sid, u$unit))
    zr <- numeric(2000); qr <- numeric(2000)
    for (j in seq_len(2000)) {
      ix <- sample.int(length(pool), length(g))
      zr[j] <- sum(sample(w) * num[ix]) / sqrt(sum(den[ix]))
      qr[j] <- sum(qn[ix]) / sum(qw[ix])
    }
    z0 <- sum(w * num[g]) / sqrt(sum(den[g]))
    want <- (1 + sum(abs(zr - stats::median(zr)) >=
                       abs(z0 - stats::median(zr)))) / 2001
    expect_equal(u$p_random, want, tolerance = 1e-10)
    ## (c) the non-directional score is the |m|-weighted mean of the squared
    ## lm() slopes of the unit's probes, read on the same random sets
    expect_equal(u$q_set, sum(abs(m[rows]) * pr$b[rows]^2) / sum(abs(m[rows])),
                 tolerance = 1e-8)
    q0 <- sum(qn[g]) / sum(qw[g])
    expect_equal(u$p_random_diffuse, (1 + sum(qr >= q0)) / 2001,
                 tolerance = 1e-10)
    ## (d) the joint comparison, written out without rank(): for the unit and
    ## for every random set, how many random sets are at least as extreme on
    ## each score; the smaller count is the statistic
    dr <- abs(zr - stats::median(zr))
    kd <- vapply(dr, function(v) sum(dr >= v), numeric(1))
    kq <- vapply(qr, function(v) sum(qr >= v), numeric(1))
    k0 <- min(sum(dr >= abs(z0 - stats::median(zr))) + 1, sum(qr >= q0) + 1)
    expect_equal(u$p_random_any, (1 + sum(pmin(kd, kq) <= k0)) / 2001,
                 tolerance = 1e-10)
    expect_gte(u$p_random_any, min(u$p_random, u$p_random_diffuse))
  }
})

test_that("a unit associated without a common direction stands out on the non-directional score", {
  ## the probes of one module move with the outcome, half along and half
  ## against their direction call, with weights that cancel in the aligned
  ## score: nothing for a directional comparison to see
  sim <- .rs_sim(n = 160, per_gene = 2, planted = 0, seed = 11)
  ref <- alpha_reference()
  mods <- unique(ref$systems[ref$systems$system_id == 2, c("module", "gene")])
  mo <- names(sort(table(mods$module), decreasing = TRUE))[1]
  hit <- which(sim$pairs$target_gene %in% mods$gene[mods$module == mo])
  ## equal confidence inside the module, so that the two halves cancel
  sim$pairs$probability_plus1[hit] <-
    ifelse(sim$pairs$best_direction[hit] > 0, .8, .2)
  alt <- rep(c(1, -1), length.out = length(hit))
  ys <- as.numeric(scale(sim$data$y))
  cols <- sim$pairs$cpg_id[hit]
  Z <- stats::qlogis(as.matrix(sim$data[, cols])) +
    outer(ys, 0.8 * sim$pairs$best_direction[hit] * alt)
  sim$data[, cols] <- stats::plogis(Z)
  f <- .rs_frame(sim, systems = c(1, 2, 16), B = 99, seed = 5, module = TRUE,
                 gene = FALSE, probe = FALSE)
  r <- .rs_report(f)
  u <- r$results[r$results$level == "module" & r$results$unit == mo, ]
  expect_identical(nrow(u), 1L)
  expect_lt(u$p_random_diffuse, .01)
  expect_lt(u$p_random_any, .01)
  ## the joint value pays for asking two questions, and no more than that
  expect_gte(u$p_random_any, u$p_random_diffuse)
  ## the grade reads the joint comparison
  nm <- r$results[r$results$level %in% c("system", "module") &
                    r$results$selected %in% TRUE &
                    is.finite(r$results$p_random_any), ]
  expect_gt(nrow(nm), 0)
  expect_identical(nm$confidence == "high", nm$p_random_any < f$alpha)
  if (isTRUE(u$selected)) expect_identical(u$confidence, "high")
  ## the other modules do not stand out on it more often than chance allows
  rest <- r$results[r$results$level == "module" & r$results$unit != mo &
                      is.finite(r$results$p_random_diffuse), ]
  expect_lt(mean(rest$p_random_diffuse < .05), .20)
  sm <- readLines(r$summary)
  expect_true(any(grepl("p_random_diffuse", sm)))
  expect_true(any(grepl("a relative comparison, not a calibrated", sm)))
  tb <- utils::read.csv(file.path(f$outdir, "tables", "random_sets.csv"))
  expect_true(all(c("q_set", "p_random_diffuse", "p_random_any") %in%
                    names(tb)))
})

test_that("an outcome that moves the whole reference: named, but only the unit that moves more is graded high", {
  ## every CpG moves along its direction call; system 2 moves further
  sim <- .rs_sim(n = 160, per_gene = 2, global = 0.15, planted = 0.6)
  f <- .rs_frame(sim, systems = c(1, 2, 16), B = 99, seed = 5, gene = FALSE,
                 probe = FALSE)
  msgs <- character(0)
  r <- withCallingHandlers(suppressWarnings(dmsa_report(f)),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage")
    })
  s <- r$results[r$results$level == "system", ]
  hpa <- s[grepl("^HPA axis", s$unit), ]
  rest <- s[!grepl("^HPA axis", s$unit), ]
  expect_true(hpa$selected)
  expect_lt(hpa$p_random, .01)
  expect_identical(hpa$confidence, "high")
  ## the other systems are associated with the outcome too - and are named -
  ## but not more than random gene sets of the reference
  expect_true(any(rest$selected))
  expect_true(all(rest$p_random > .05))
  expect_true(all(rest$p_random_any > .05))
  expect_true(all(rest$confidence[rest$selected] == "moderate-to-low"))
  expect_true(all(is.na(rest$confidence[!rest$selected])))
  ## nothing is removed: the naming is the report's own
  expect_identical(sum(s$selected), sum(!is.na(s$confidence)))
  expect_equal(sum(grepl("Random gene sets \\(2000 per unit\\)", msgs)), 1L)
  sm <- readLines(r$summary)
  expect_true(any(grepl("stand above random sets", sm)))
  expect_true(any(grepl("remain plausible findings, at moderate-to-low confidence",
                        sm)))
  expect_true(any(grepl("^\\| system \\| HPA axis.*\\| high \\|$", sm)))
})

test_that("without an effect p_random is spread evenly", {
  sim <- .rs_sim(planted = 0, seed = 31)
  f <- .rs_frame(sim, B = 19, seed = 5, module = TRUE, gene = FALSE,
                 probe = FALSE)
  rs <- .rs_compare(f, "y", c("system", "module"))
  p <- rs$p_random[is.finite(rs$p_random)]
  expect_gt(length(p), 150)
  expect_lt(mean(p < .05), .12)
  expect_gt(mean(p < .50), .35)
  expect_lt(mean(p < .50), .65)
  ## and so are the non-directional and the joint comparison: two questions,
  ## one chance rate
  for (v in c("p_random_diffuse", "p_random_any")) {
    p <- rs[[v]][is.finite(rs[[v]])]
    expect_gt(length(p), 150)
    expect_lt(mean(p < .05), .12)
    expect_gt(mean(p < .50), .35)
    expect_lt(mean(p < .50), .65)
  }
})

test_that("the background is the whole reference when `systems =` selects a few", {
  sim <- .rs_sim()
  f3 <- .rs_frame(sim, systems = c(1, 2, 15), B = 19, seed = 5, module = TRUE,
                  gene = FALSE, probe = FALSE)
  f4 <- .rs_frame(sim, systems = c(2, 9, 15, 1), B = 19, seed = 5,
                  module = TRUE, gene = FALSE, probe = FALSE)
  n_ref <- length(unique(sim$pairs$target_gene))
  expect_lt(length(unique(f3$map$gene)), n_ref)
  expect_identical(f3$background$n_genes, n_ref)
  expect_identical(f3$background$n_columns, length(sim$cols))
  expect_identical(f3$background$fits, f4$background$fits)
  a <- .rs_compare(f3, "y", c("system", "module"))
  b <- .rs_compare(f4, "y", c("system", "module"))
  k <- match(paste(a$level, a$system, a$unit),
             paste(b$level, b$system, b$unit))
  expect_false(anyNA(k))
  ## a unit's result does not depend on which other systems the frame holds
  expect_identical(a$p_random, b$p_random[k])
  expect_identical(a$z_set, b$z_set[k])
  ## reproducible; another seed draws other sets around the same score
  expect_identical(a, .rs_compare(f3, "y", c("system", "module")))
  f6 <- f3; f6$seed <- 6L
  a6 <- .rs_compare(f6, "y", c("system", "module"))
  expect_identical(a6$z_set, a$z_set)
  expect_false(identical(a6$random_center, a$random_center))
  ## seed = NULL draws from the session's stream and advances it; a seeded
  ## frame leaves the stream alone
  fn <- f3; fn["seed"] <- list(NULL)
  set.seed(3); s0 <- .Random.seed
  invisible(.rs_compare(fn, "y", "system"))
  expect_false(identical(s0, .Random.seed))
  set.seed(3); s0 <- .Random.seed
  invisible(.rs_compare(f3, "y", "system"))
  expect_identical(s0, .Random.seed)
})

test_that("a background column with a missing value is left out and never costs a sample", {
  sim <- .rs_sim()
  f0 <- .rs_frame(sim, systems = c(1, 2, 15), B = 19, seed = 5, gene = FALSE,
                  probe = FALSE)
  out_gene <- sim$systems$gene[sim$systems$system_id == "9"][1]
  col_na <- sim$pairs$cpg_id[sim$pairs$target_gene == out_gene][1]
  sim$data[[col_na]][c(3, 17)] <- NA
  f1 <- .rs_frame(sim, systems = c(1, 2, 15), B = 19, seed = 5, gene = FALSE,
                  probe = FALSE)
  expect_identical(rownames(f1$data), rownames(f0$data))
  expect_identical(f1$M, f0$M)
  expect_false(col_na %in% f1$background$fits$y$column)
  expect_identical(f1$background$n_columns, f0$background$n_columns - 1L)
})

test_that("replicate designs and matrix input reach the background as they reach the frame", {
  sim <- .rs_sim()
  f0 <- .rs_frame(sim, systems = c(1, 2, 15), B = 19, seed = 5, gene = FALSE,
                  probe = FALSE)
  ## matrix input: the same fits
  old <- options(dmsa.pair_table = sim$pairs)
  fm <- suppressWarnings(suppressMessages(dmsa_frame(
    sim$data[, c("y", "cov1", "cID", "chip")],
    methylation = as.matrix(sim$data[, sim$cols]),
    direction_source = "cpgdirection", outcomes = "y", covariates = "cov1",
    blocks = "cID", chip = "chip", systems = c(1, 2, 15), B = 19, seed = 5,
    gene = FALSE, probe = FALSE, plots = FALSE, progress = FALSE,
    beep = FALSE, outdir = tempfile("dmsa_rs"))))
  options(old)
  expect_equal(fm$background$fits, f0$background$fits)

  ## two probe designs of one CpG outside the chosen systems: averaged on the
  ## beta scale first, as the frame averages its own
  g9 <- sim$systems$gene[sim$systems$system_id == "9"][2]
  cg <- sim$pairs$cpg_id[sim$pairs$target_gene == g9][1]
  nm <- paste0(cg, c("_TC21", "_BC21"))
  withr::local_seed(4)
  sim$data[[nm[1]]] <- sim$data[[cg]]
  sim$data[[nm[2]]] <- stats::plogis(stats::rnorm(nrow(sim$data)))
  sim$data[[cg]] <- NULL
  sim$cols <- c(setdiff(sim$cols, cg), nm)
  fr <- .rs_frame(sim, systems = c(1, 2, 15), B = 19, seed = 5, gene = FALSE,
                  probe = FALSE)
  avg <- rowMeans(cbind(sim$data[[nm[1]]], sim$data[[nm[2]]]))
  v <- log2(pmin(pmax(avg, 1e-4), 1 - 1e-4) /
              (1 - pmin(pmax(avg, 1e-4), 1 - 1e-4)))
  want <- summary(stats::lm(v ~ y + cov1 + chip, data = sim$data))$coefficients[
    "y", c("Estimate", "Std. Error")]
  got <- fr$background$fits$y[fr$background$fits$y$column == cg, ]
  expect_identical(nrow(got), 1L)
  expect_equal(c(got$b, got$se), unname(want), tolerance = 1e-9)
})

test_that("the chip enters the background fits as the frame models it", {
  sim <- .rs_sim()
  for (ce in c("random", "fixed", "none")) {
    f <- .rs_frame(sim, systems = 2, B = 19, seed = 5, gene = FALSE,
                   probe = FALSE, chip_effect = ce,
                   chip = if (ce == "none") FALSE else "chip")
    cols <- utils::head(f$background$fits$y$column, 20)
    want <- .rs_lm(sim, cols, if (ce == "none") "y + cov1" else
      "y + cov1 + chip")
    got <- f$background$fits$y[match(cols, f$background$fits$y$column), ]
    expect_equal(got$b, want$b, tolerance = 1e-9, info = ce)
    expect_equal(got$se, want$se, tolerance = 1e-9, info = ce)
  }
})

test_that("an outcome that is not one numeric term gets no comparison, with the reason", {
  withr::local_seed(8)
  n <- 60
  base <- data.frame(y = stats::rnorm(n), cov1 = stats::rnorm(n),
                     g3 = factor(rep(c("a", "b", "c"), n / 3)))
  M <- matrix(stats::rnorm(n * 4), n, 4, dimnames = list(NULL, paste0("c", 1:4)))
  fits <- .rs_background_fits(base, M, c("y", "g3"), "cov1", "", "")
  expect_identical(names(fits), "y")
  expect_match(attr(fits, "why")[["g3"]], "not a single numeric term")
  want <- summary(stats::lm(M[, 1] ~ y + g3 + cov1, data = base))$coefficients[
    "y", c("Estimate", "Std. Error")]
  expect_equal(c(fits$y$b[1], fits$y$se[1]), unname(want), tolerance = 1e-9)
})

test_that("a reference too small for a background: columns present, empty, and said", {
  withr::local_seed(77)
  map <- data.frame(
    gene = rep(c("NR3C1", "FKBP5", "BAG1"), each = 2), system_id = 1L,
    system = "HPA axis", probe = sprintf("cg%02d", 1:6),
    column = sprintf("cg%02d", 1:6),
    best_direction = c(-1, -1, 1, 1, -1, -1),
    p_plus = c(.1, .15, .9, .85, .2, .2), stringsAsFactors = FALSE)
  n <- 80
  d <- data.frame(y = stats::rnorm(n), cov1 = stats::rnorm(n),
                  cID = rep(seq_len(n / 2), 2))
  for (cl in map$column) d[[cl]] <- stats::plogis(stats::rnorm(n))
  run <- function(...) {
    f <- suppressMessages(dmsa_frame(d, map = map, outcomes = "y",
      covariates = "cov1", blocks = "cID", B = 19, plots = FALSE,
      progress = FALSE, beep = FALSE, outdir = tempfile("dmsa_rs"), ...))
    .rs_report(f)
  }
  r <- run()
  expect_true(all(.rs_new %in% names(r$results)))
  expect_true(all(is.na(r$results$p_random)))
  expect_true(all(is.na(r$results$confidence)))
  sm <- readLines(r$summary)
  expect_true(any(grepl("comparison against random gene sets was not run",
                        sm)))
  r0 <- run(random_sets = FALSE)
  expect_false(any(.rs_new %in% names(r0$results)))
  x <- r$results
  for (v in .rs_new) x[[v]] <- NULL
  expect_identical(x, r0$results)
})

test_that("the bundled snapshot path keeps the systems it was not asked about as background", {
  mp <- .frame_maps("alpha")$full
  cols <- unique(mp$column)
  withr::local_seed(11)
  n <- 120
  d <- data.frame(y = stats::rnorm(n), cov1 = stats::rnorm(n),
                  cID = rep(seq_len(n / 2), each = 2))
  B <- matrix(stats::plogis(stats::rnorm(n * length(cols), sd = 1.2)), n,
              length(cols), dimnames = list(NULL, cols))
  d <- cbind(d, as.data.frame(B, check.names = FALSE))
  f <- suppressWarnings(suppressMessages(dmsa_frame(
    d, direction_source = "bundled", outcomes = "y", covariates = "cov1",
    blocks = "cID", chip = FALSE, systems = c(1, 2, 15), B = 19, seed = 5,
    gene = FALSE, probe = FALSE, plots = FALSE, tables = FALSE,
    summary = FALSE, progress = FALSE, beep = FALSE,
    outdir = tempfile("dmsa_rs"))))
  expect_lt(ncol(f$M), length(cols))
  expect_identical(f$background$n_columns, length(cols))
  expect_identical(f$background$n_genes, length(unique(mp$gene)))
  rs <- .rs_compare(f, "y", "system")
  expect_identical(nrow(rs), 3L)
  expect_true(all(rs$n_background == length(unique(mp$gene))))
  expect_true(all(is.finite(rs$p_random)))
})
