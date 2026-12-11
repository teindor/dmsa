## ===========================================================================
## THE COMPARISON AGAINST RANDOM GENE SETS  (PI ruling 2026-12-04)
##
## dmsa_report() names a system or a module when its aligned score is
## associated with the outcome. That test asks whether the unit moves at all.
## When an outcome moves much of the reference (age does), nearly every unit
## passes it. This file adds the second question beside the first: does the
## unit move MORE than a random set of genes of the same size?
##
## It is an ADDED column. No p value, no naming rule and no figure that
## dmsa_report() produced before reads anything computed here.
##
##   background   every gene of the active reference with a weighted direction
##                call on a measured CpG - also when `systems =` selects only
##                some systems (dmsa_frame() keeps the per-probe fits of the
##                whole reference in frame$background)
##   statistic    the inverse-variance aligned z of dmsa_test(): per pair the
##                multiplier m = 2 P(d = +1) - 1, per gene
##                num_g = sum(m b / se^2), den_g = sum(m^2 / se^2); a set is
##                z = sum(w_g num_g) / sqrt(sum(den_g))
##                system: w_g is the reference polarity (+1 / -1; a gene with
##                        w_g = 0 is not part of the signed system score)
##                module: w_g = 1 for every gene, as the module level aligns
##                        on the direction calls alone
##   random sets  the same number of genes drawn without replacement from the
##                background, carrying the unit's own w_g values in random
##                order
##   p_random     two-sided, around the median z of the random sets (the
##                median is the drift every gene set shares)
##   b, se        each probe's least-squares slope of methylation on the
##                outcome under the frame's fixed terms; a chip fitted as a
##                random intercept enters these fits as a fixed factor
## ===========================================================================

## validate the `random_sets` argument of dmsa_frame(): FALSE / 0 turns the
## comparison off, TRUE means the default number
.rs_arg <- function(random_sets) {
  if (is.null(random_sets) || isFALSE(random_sets)) return(0L)
  if (isTRUE(random_sets)) return(2000L)
  if (!is.numeric(random_sets) || length(random_sets) != 1L ||
      !is.finite(random_sets) || random_sets < 0 ||
      random_sets != round(random_sets))
    stop("`random_sets` must be a whole number of random gene sets ",
         "(default 2000), or FALSE / 0 to turn the comparison off",
         call. = FALSE)
  if (random_sets > 0 && random_sets < 99)
    stop("`random_sets` below 99 cannot give a p value under .01; use at ",
         "least 99, or FALSE / 0 to turn the comparison off", call. = FALSE)
  as.integer(random_sets)
}

## least-squares slope and standard error of every column of Y on the term
## in design column `fi`, by blocks of columns. X is the full-rank design.
.rs_ols <- function(X, fi, Y, chunk = 5000L) {
  XtXi <- solve(crossprod(X)); H <- XtXi %*% t(X)
  df <- nrow(X) - ncol(X)
  b <- se <- numeric(ncol(Y))
  for (a in seq(1L, ncol(Y), by = chunk)) {
    j <- a:min(a + chunk - 1L, ncol(Y))
    Bh <- H %*% Y[, j, drop = FALSE]
    R <- Y[, j, drop = FALSE] - X %*% Bh
    b[j] <- Bh[fi, ]
    se[j] <- sqrt(colSums(R^2) / df * XtXi[fi, fi])
  }
  list(b = b, se = se)
}

## the same per-column fits when each column has its own nuisance regressor
## (a change frame's first-time value, 0.99.36): Frisch-Waugh pieces, OLS.
## `N` has the rows and columns of `Y`.
.rs_ols_nuis <- function(X, fi, Y, N) {
  Xo <- X[, -fi, drop = FALSE]
  rz <- if (ncol(Xo)) { q <- qr(Xo); function(A) qr.resid(q, A) } else
    function(A) A
  xr <- as.numeric(rz(X[, fi, drop = FALSE]))
  Nt <- rz(as.matrix(N)); nn <- colSums(Nt^2)
  z0 <- !is.finite(nn) | nn <= 1e-12; Nt[, z0] <- 0; nn[z0] <- 1
  XR <- xr - sweep(Nt, 2, colSums(Nt * xr) / nn, "*"); xs <- colSums(XR^2)
  Yt <- rz(Y); sx <- colSums(XR * Yt); sn <- colSums(Nt * Yt)
  b <- sx / xs
  rss <- colSums(Yt^2) - sn^2 / nn - sx^2 / xs
  list(b = b, se = sqrt(pmax(rss, 0) / (nrow(X) - ncol(X) - 1L) / xs))
}

## per-probe fits of the whole reference, one list entry per outcome.
## `Mbg`: samples x measurement columns (M-values, unique column names).
## An outcome whose term is not one numeric column of the design (a factor
## with several levels) gets no entry; the reason is in attr(, "why").
.rs_background_fits <- function(base, Mbg, outcome, covariates, chip,
                                chip_random, nuisance = NULL, flip = NULL) {
  out <- list(); why <- character(0)
  for (oc in outcome) {
    rhs <- Filter(nzchar, c(oc, setdiff(outcome, oc), covariates, chip))
    dat <- base
    if (.nz(chip_random)) {
      dat[[".rs_chip"]] <- factor(dat[[chip_random]])
      if (nlevels(dat[[".rs_chip"]]) > 1L) rhs <- c(rhs, ".rs_chip")
    }
    X <- tryCatch(stats::model.matrix(
      stats::as.formula(paste("~", paste(rhs, collapse = "+"))), dat),
      error = function(e) NULL)
    ## a change frame's mean (a constant term) stands in for the intercept;
    ## the covariates entered as a change (or a partner difference) are left
    ## uncentred and the others centred, so it is the change at no change in
    ## the first and at the means of the second, as in the test (Decision 61)
    if (!is.null(X) && oc %in% colnames(X) && stats::sd(X[, oc]) == 0) {
      X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
      for (j in setdiff(colnames(X), c(oc, flip))) X[, j] <- X[, j] - mean(X[, j])
    }
    fi <- if (is.null(X)) integer(0) else which(colnames(X) == oc)
    if (length(fi) != 1L) {
      why[oc] <- "the outcome is not a single numeric term of the model"
      next
    }
    if (nrow(X) != nrow(Mbg)) {
      why[oc] <- "the design lost rows"; next
    }
    q <- qr(X)
    if (q$rank < ncol(X)) {
      ## aliased columns (a chip confounded with a covariate): drop them, keep
      ## the outcome term
      keep <- q$pivot[seq_len(q$rank)]
      if (!fi %in% keep) {
        why[oc] <- "the outcome is aliased with the other terms"; next
      }
      X <- X[, sort(keep), drop = FALSE]; fi <- which(colnames(X) == oc)
    }
    if (nrow(X) - ncol(X) < 5L) {
      why[oc] <- "too few residual degrees of freedom"; next
    }
    f <- if (is.null(nuisance)) .rs_ols(X, fi, Mbg) else
      .rs_ols_nuis(X, fi, Mbg, nuisance)
    out[[oc]] <- data.frame(column = colnames(Mbg), b = f$b, se = f$se,
                            stringsAsFactors = FALSE)
  }
  if (length(why)) attr(out, "why") <- why
  out
}

## Build the frame's background: per-probe fits for every measured CpG of the
## whole reference map (`mp_all`, the map before `systems =` narrowed it).
## The frame's own columns are read from its matrix M; the columns of systems
## that were not selected are read from the user's data on the frame's final
## rows, with the same replicate rule and the same M-value conversion. A
## background column with a missing value is left out: it is background only,
## and it must never decide which samples the frame analyses.
.rs_build_background <- function(mp_all, M, rows, data, methylation, pair_rt,
                                 converted, base, outcome, covariates, chip,
                                 chip_random, nuisance = NULL, flip = NULL) {
  need <- c("probe", "column", "gene", "system_id", "system",
            "best_direction", "p_plus")
  if (is.null(mp_all) || !all(need %in% names(mp_all))) return(NULL)
  cols_all <- unique(mp_all$column)
  own <- intersect(cols_all, colnames(M))
  Mown <- M[, match(own, colnames(M)), drop = FALSE]
  extra <- setdiff(cols_all, colnames(M))
  Mx <- NULL
  if (length(extra)) {
    if (!is.null(pair_rt)) {
      mm <- pair_rt$measurements
      mm <- mm[match(extra, mm$measurement_id), , drop = FALSE]
      mm <- mm[!is.na(mm$measurement_id), , drop = FALSE]
      phys <- unique(unlist(mm$replicates))
      src <- if (is.matrix(methylation))
        methylation[rows, intersect(phys, colnames(methylation)), drop = FALSE]
      else as.matrix(data[rows, intersect(phys, names(data)), drop = FALSE])
      mode(src) <- "numeric"
      ## one column per measurement: a site measured by one probe design is
      ## that column; several designs of one CpG average on the beta scale,
      ## na.rm = FALSE, as the frame averages its own. One match() for all
      ## measurements, since a whole reference can be tens of thousands.
      reps <- mm$replicates
      grp <- rep.int(seq_along(reps), lengths(reps))
      idx <- match(unlist(reps, use.names = FALSE), colnames(src))
      keep <- !is.na(idx) & !duplicated(cbind(grp, idx))
      grp <- grp[keep]; idx <- idx[keep]
      cnt <- tabulate(grp, nbins = length(reps))
      Mx <- matrix(NA_real_, length(rows), length(reps))
      one <- which(cnt == 1L)
      if (length(one)) Mx[, one] <- src[, idx[match(one, grp)], drop = FALSE]
      for (i in which(cnt > 1L))
        Mx[, i] <- rowMeans(src[, idx[grp == i], drop = FALSE], na.rm = FALSE)
      colnames(Mx) <- mm$measurement_id
    } else if (is.matrix(methylation)) {
      key <- ifelse(extra %in% colnames(methylation), extra,
                    mp_all$probe[match(extra, mp_all$column)])
      hit <- key %in% colnames(methylation)
      Mx <- methylation[rows, match(key[hit], colnames(methylation)),
                        drop = FALSE]
      colnames(Mx) <- extra[hit]
    } else {
      hit <- extra %in% names(data)
      Mx <- as.matrix(data[rows, extra[hit], drop = FALSE])
    }
    mode(Mx) <- "numeric"
    Mx <- Mx[, colSums(!is.finite(Mx)) == 0, drop = FALSE]
    if (isTRUE(converted) && ncol(Mx)) {
      Mx <- pmin(pmax(Mx, 1e-4), 1 - 1e-4)
      Mx <- log2(Mx / (1 - Mx))
    }
  }
  Mbg <- if (is.null(Mx) || !ncol(Mx)) Mown else cbind(Mown, Mx)
  ## one column order whatever `systems =` selected: the reference map's
  Mbg <- Mbg[, intersect(cols_all, colnames(Mbg)), drop = FALSE]
  Mbg <- Mbg[, colSums(!is.finite(Mbg)) == 0, drop = FALSE]
  if (!ncol(Mbg)) return(NULL)
  ## a change frame that adjusts each CpG for its own first-time value does
  ## the same in the background (0.99.36); rows matched by the frame's unit
  Nbg <- NULL
  if (!is.null(nuisance)) {
    r <- match(as.character(base$.unit), rownames(nuisance))
    if (anyNA(r) || !all(colnames(Mbg) %in% colnames(nuisance)))
      stop("the background has columns or rows without a first-time value",
           call. = FALSE)
    Nbg <- nuisance[r, colnames(Mbg), drop = FALSE]
  }
  fits <- .rs_background_fits(base, Mbg, outcome, covariates, chip, chip_random,
                              nuisance = Nbg, flip = flip)
  map <- mp_all[mp_all$column %in% colnames(Mbg), need, drop = FALSE]
  rownames(map) <- NULL
  list(map = map, fits = fits, why = attr(fits, "why"),
       n_columns = ncol(Mbg), n_genes = length(unique(map$gene)))
}

## the polarity signs of one system's genes, read as .rp_system_frame() reads
## them: by (system_id, gene) from the active reference, 0 when absent
.rs_polarity <- function(frame, system_id, genes) {
  pol <- frame$polarity_table
  if (inherits(pol, "dmsa_polarity")) pol <- pol$polarity
  pol <- if (is.null(pol)) NULL else as.data.frame(pol)
  if (is.null(pol) || !all(c("system_id", "gene", "w_g") %in% names(pol)))
    return(rep(0, length(genes)))
  hit <- match(paste(system_id, genes), paste(pol$system_id, pol$gene))
  w <- ifelse(is.na(hit), 0, pol$w_g[hit])
  w[!is.finite(w)] <- 0
  sign(w)
}

## the seed of one unit's random sets: the frame's seed, moved by a number
## computed from the unit's level, system id and name (no platform-dependent
## hashing), kept inside the range set.seed() accepts
.rs_unit_seed <- function(seed, level, system_id, unit) {
  key <- utf8ToInt(enc2utf8(paste(level, system_id, unit, sep = "|")))
  as.integer((as.numeric(seed) + 7919 + sum(key * seq_along(key))) %%
               2147483647)
}

## the comparison for one outcome. One row per system and module unit of the
## frame (the levels that are switched on); NULL when the frame holds no
## background for this outcome.
.rs_compare <- function(frame, oc, levels_on) {
  bg <- frame$background
  R <- as.integer(frame$random_sets %||% 0L)
  if (is.null(bg) || R < 1L || is.null(bg$fits[[oc]])) return(NULL)
  mp <- bg$map; ft <- bg$fits[[oc]]
  k <- match(mp$column, ft$column)
  b <- ft$b[k]; se <- ft$se[k]
  m <- 2 * pmin(pmax(mp$p_plus, 0), 1) - 1
  ok <- is.finite(b) & is.finite(se) & se > 0 & is.finite(m) & m != 0 &
    is.finite(mp$best_direction)
  mp <- mp[ok, , drop = FALSE]; b <- b[ok]; se <- se[ok]; m <- m[ok]
  ## a pair that sits in several systems counts once in its gene
  u <- !duplicated(paste(mp$column, mp$gene))
  num <- tapply((m * b / se^2)[u], mp$gene[u], sum)
  den <- tapply((m^2 / se^2)[u], mp$gene[u], sum)
  ## the non-directional score (0.99.34, PI rulings 2026-12-06): the diffuse
  ## lens of the report asks whether a unit's probes are associated with the
  ## outcome whichever way each one points, Q = sum |m| Sc^2 / (sum |m| x'x),
  ## which is the |m|-weighted mean of the squared slopes times a constant.
  ## Per gene: the weighted sum of squared slopes and the sum of the weights.
  qn <- tapply((abs(m) * b^2)[u], mp$gene[u], sum)
  qw <- tapply(abs(m)[u], mp$gene[u], sum)
  pool <- names(den)[den > 0]
  num <- num[pool]; den <- den[pool]; qn <- qn[pool]; qw <- qw[pool]
  res <- list()
  one <- function(level, sid, system, unit, genes, w) {
    use <- genes %in% pool & w != 0
    g <- genes[use]; w <- w[use]
    row <- data.frame(level = level, outcome = oc, system = system,
                      unit = unit, n_genes_random = length(g),
                      n_background = length(pool), z_set = NA_real_,
                      random_center = NA_real_, random_spread = NA_real_,
                      z_random = NA_real_, p_random = NA_real_,
                      q_set = NA_real_, random_center_diffuse = NA_real_,
                      random_spread_diffuse = NA_real_,
                      z_random_diffuse = NA_real_,
                      p_random_diffuse = NA_real_, p_random_any = NA_real_,
                      stringsAsFactors = FALSE)
    if (length(pool) < 50L || length(g) < 2L || length(g) >= length(pool))
      return(row)
    z0 <- sum(w * num[g]) / sqrt(sum(den[g]))
    ## both scores are read on the SAME random sets: the draws (and so the
    ## random stream, p_random and z_random) are those of 0.99.33; the
    ## non-directional score needs no draw of its own.
    draw <- function() vapply(seq_len(R), function(i) {
      j <- sample.int(length(pool), length(g))
      c(sum(sample(w) * num[j]) / sqrt(sum(den[j])), sum(qn[j]) / sum(qw[j]))
    }, numeric(2))
    ## one seed per unit, so a unit's random sets do not depend on which other
    ## units the frame holds; the caller's RNG state is restored afterwards.
    ## seed = NULL draws from the session's stream and advances it.
    zz <- if (is.null(frame$seed)) draw() else
      withr::with_seed(.rs_unit_seed(frame$seed, level, sid, unit), draw())
    zr <- zz[1L, ]; qr <- zz[2L, ]
    ctr <- stats::median(zr)
    row$z_set <- z0; row$random_center <- ctr
    row$random_spread <- stats::mad(zr)
    row$z_random <- if (row$random_spread > 0)
      (z0 - ctr) / row$random_spread else NA_real_
    dr <- abs(zr - ctr); d0 <- abs(z0 - ctr)
    c_dir <- sum(dr >= d0)
    row$p_random <- (1 + c_dir) / (R + 1)
    ## non-directional: more association than random sets, upper tail only
    q0 <- sum(qn[g]) / sum(qw[g])
    row$q_set <- q0; row$random_center_diffuse <- stats::median(qr)
    row$random_spread_diffuse <- stats::mad(qr)
    row$z_random_diffuse <- if (row$random_spread_diffuse > 0)
      (q0 - row$random_center_diffuse) / row$random_spread_diffuse else NA_real_
    c_non <- sum(qr >= q0)
    row$p_random_diffuse <- (1 + c_non) / (R + 1)
    ## ONE joint comparison (Decision 36): each score is put on the scale of
    ## its own random sets (how many random sets are at least as extreme,
    ## itself counted), the more extreme of the two is taken, and the unit is
    ## compared with the same quantity of every random set. Asking two
    ## questions therefore does not double the chance of a low p.
    k_dir <- R + 1L - rank(dr, ties.method = "min")
    k_non <- R + 1L - rank(qr, ties.method = "min")
    row$p_random_any <- (1 + sum(pmin(k_dir, k_non) <=
                                   min(c_dir + 1L, c_non + 1L))) / (R + 1)
    row
  }
  for (sid in names(frame$sets)) {
    s <- frame$sets[[sid]]
    genes <- unique(s$map$gene)
    if ("system" %in% levels_on)
      res[[length(res) + 1L]] <- one("system", sid, s$system, s$system, genes,
                                     .rs_polarity(frame, s$system_id, genes))
    if ("module" %in% levels_on && !is.null(frame$modules)) {
      mm <- frame$modules[frame$modules$system_id == as.numeric(sid), ,
                          drop = FALSE]
      md <- mm$module[match(genes, mm$gene)]
      for (mo in unique(stats::na.omit(md))) {
        gm <- genes[!is.na(md) & md == mo]
        res[[length(res) + 1L]] <- one("module", sid, s$system, mo, gm,
                                       rep(1, length(gm)))
      }
    }
  }
  if (!length(res)) return(NULL)
  out <- do.call(rbind, res); rownames(out) <- NULL
  out
}

## the two tiers, in the PI's words (ruling 2026-12-04). The names of this
## vector are internal keys; the values are what the report prints.
.rs_tier_words <- c(higher = "high", lower = "moderate-to-low")

## attach p_random, z_random and the confidence tier to the results table.
## Rows of other levels, and units the comparison could not test, carry NA.
.rs_attach <- function(RES, RS, alpha) {
  RES$p_random <- NA_real_; RES$z_random <- NA_real_
  RES$p_random_diffuse <- NA_real_; RES$p_random_any <- NA_real_
  RES$confidence <- NA_character_
  if (is.null(RS) || !nrow(RS)) return(RES)
  key <- function(d) paste(d$level, d$outcome, d$system, d$unit, sep = "\r")
  k <- match(key(RES), key(RS))
  RES$p_random <- RS$p_random[k]; RES$z_random <- RS$z_random[k]
  RES$p_random_diffuse <- RS$p_random_diffuse[k]
  RES$p_random_any <- RS$p_random_any[k]
  ## the tier reads the joint comparison (Decision 36, 2026-12-06)
  named <- RES$selected %in% TRUE & is.finite(RES$p_random_any)
  RES$confidence[named] <- ifelse(RES$p_random_any[named] < alpha,
                                  .rs_tier_words[["higher"]],
                                  .rs_tier_words[["lower"]])
  RES
}

.rs_counts <- function(RES) {
  nm <- RES[RES$level %in% c("system", "module") & RES$selected %in% TRUE &
              !is.na(RES$confidence), , drop = FALSE]
  list(named = nrow(nm),
       higher = sum(nm$confidence == .rs_tier_words[["higher"]]), rows = nm)
}

## one console line
.rs_console <- function(frame, RES) {
  cn <- .rs_counts(RES)
  if (!cn$named) return(invisible(NULL))
  message(sprintf(paste0(
    "  Random gene sets (%d per unit): %d of the %d named system(s) and ",
    "module(s) stand above random sets of the same size (%s confidence). ",
    "The other %d remain plausible findings at %s confidence."),
    frame$random_sets, cn$higher, cn$named, .rs_tier_words[["higher"]],
    cn$named - cn$higher, .rs_tier_words[["lower"]]))
}

## the summary.md section
.rs_summary_md <- function(frame, RES, RS) {
  if ((frame$random_sets %||% 0L) < 1L) return(character(0))
  a <- frame$alpha %||% .05
  out <- c("", "## Named units against random gene sets", "")
  nb <- if (is.null(RS) || !nrow(RS)) 0L else
    max(RS$n_background, na.rm = TRUE)
  if (is.null(RS) || !nrow(RS) || nb < 50L)
    return(c(out, paste0(
      "The comparison against random gene sets was not run: it needs a ",
      "reference of at least 50 genes with a weighted direction call on a ",
      "measured CpG, and an outcome that enters the model as one numeric ",
      "term. `p_random` is empty."), ""))
  cn <- .rs_counts(RES)
  out <- c(out,
    sprintf(paste0(
      "Each system and module was also compared with %d random gene sets of ",
      "the same size, drawn from the %d gene(s) of the reference that carry ",
      "a weighted direction call here. The permutation p values above ask ",
      "whether a unit is associated with the outcome at all. The comparison ",
      "asks whether it is associated **more than a random set of reference ",
      "genes of its size**, in two ways. `p_random` reads the direction-aligned ",
      "score: does the unit shift along its direction calls more than random ",
      "sets do? `p_random_diffuse` reads the non-directional score of the ",
      "diffuse lens: are its probes associated with the outcome more than ",
      "those of random sets, whichever way each one points? `p_random_any` ",
      "is one comparison over both questions, on the same random sets, so ",
      "asking two questions does not double the chance of a low value. When ",
      "an outcome moves much of the reference, many units pass the ",
      "permutation test and few stand out here."),
      frame$random_sets, nb), "")
  if (cn$named) {
    nm <- cn$rows[order(match(cn$rows$level, c("system", "module")),
                        cn$rows$p_random_any), , drop = FALSE]
    out <- c(out,
      sprintf(paste0(
        "Of the %d named system(s) and module(s), **%d stand above random ",
        "sets** (`p_random_any` < %s): %s confidence. **The other %d remain ",
        "plausible findings, at %s confidence**: they are associated with ",
        "the outcome, but not more than random gene sets of the reference. ",
        "Nothing is removed from the report; which tier to carry forward is ",
        "the analyst's decision."),
        cn$named, cn$higher, format(a), .rs_tier_words[["higher"]],
        cn$named - cn$higher, .rs_tier_words[["lower"]]), "",
      paste0("| level | unit | p_random | p_random_diffuse | p_random_any | ",
             "confidence |"), "|---|---|---|---|---|---|",
      sprintf("| %s | %s | %s | %s | %s | %s |", nm$level,
              ifelse(nm$level == "module",
                     paste0(nm$system, " > ", nm$unit), nm$unit),
              formatC(nm$p_random, format = "f", digits = 4),
              formatC(nm$p_random_diffuse, format = "f", digits = 4),
              formatC(nm$p_random_any, format = "f", digits = 4),
              nm$confidence), "")
  } else out <- c(out, paste0(
    "No system or module was named, so no confidence tier applies. ",
    "`p_random`, `p_random_diffuse` and `p_random_any` are in ",
    "`tables/units.csv` for every system and module."), "")
  c(out, paste0(
    "How to read it. A system is compared on the genes with a polarity ",
    "sign in the reference, in both scores, as in the report's own tests; a ",
    "gene the reference marks as a readout (weight 0) is not part of it. A ",
    "module is compared on every member gene. The non-directional score is ",
    "the mean of the probes' squared slopes, weighted by the confidence of ",
    "each direction call, and only its upper tail counts (more association ",
    "than random sets). The random sets are drawn from the reference, not ",
    "from the genome, and they treat genes as independent, so these values ",
    "say how far a unit stands out among the reference genes; they are a ",
    "relative comparison, not a calibrated significance test, and they are ",
    "not adjusted for the number of units. They are computed from each ",
    "probe's least-squares slope under the frame's fixed terms (a chip ",
    "fitted as a random intercept enters as a fixed factor). Gene and probe ",
    "rows carry no value. `tables/random_sets.csv` has every unit's two ",
    "scores, the center and spread of their random sets and the number of ",
    "genes used. Turn the comparison off with ",
    "`dmsa_frame(random_sets = FALSE)`."), "")
}
