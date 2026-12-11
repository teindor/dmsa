## ===========================================================================
## TWO-TIME CHANGE INSIDE dmsa_frame()  (dmsa 0.99.36; PI rulings 49-53,
## 6 Dec 2026)
##
## dmsa_frame(data, methylation, id = , time = , change = , exposure_timing = )
## turns long data (one row per person and time) into one row per person (or,
## for a fixed role inside couples, one row per couple) and hands that to the
## ordinary frame. Nothing below changes a frame built without `change`.
##
##   change = "change"   per CpG, (after - before) ~ exposure + covariates.
##     no exposure                 the mean change; the null flips the sign of
##                                 each person's change (a whole couple's when
##                                 `blocks` names couples)
##     a between-person exposure   the slope of change on the exposure; the
##                                 null exchanges whole couples (a person
##                                 without a partner exchanges with others of
##                                 the same block size)
##     a fixed role inside couples the mean of each couple's focal-minus-
##       (mother vs father)        reference change; the null flips each
##                                 couple's sign (HC3-studentized); couples
##                                 with one partner leave this contrast and
##                                 are counted
##   Both times are put on one stacked scale per CpG before the change is
##   taken, so a shift common to everyone stays a shift. A covariate that
##   differs between the two times enters as its change; one that does not
##   enters as is. Under a sign-flip null a covariate's change (and every
##   couple difference) is left uncentred and flips with the sign, and the
##   model is refit in each draw (Decision 61), so the mean tested is the
##   change at no change in the covariates. The two-step residualised change
##   is never used.
##
## Questions 2 and 3 ("change_given_baseline", "change_predicts") and the chip
## (`batch =`) arrive in later builds of 0.99.36.
## ===========================================================================

.chg_questions <- c("change", "change_given_baseline", "change_predicts")
.chg_timings <- c("before_first_time", "after_first_time", "randomized")

## the sentence each question stands for (used by the report)
.chg_sentence <- function(spec) {
  t1 <- spec$time_levels[1]; t2 <- spec$time_levels[2]
  if (identical(spec$question, "change_given_baseline"))
    return(switch(spec$design,
      role = sprintf(paste0("Among couples whose partners had the same ",
                            "methylation at %s, do %s differ from %s at %s? ",
                            "(each CpG adjusted for the couple's own %s ",
                            "difference)"),
                     t1, spec$focal, spec$reference, t2, t1),
      sprintf(paste0("Among people with the same methylation at %s, does ",
                     "methylation at %s differ by %s? (each CpG adjusted ",
                     "for its own %s value)"),
              t1, t2, spec$exposure_label, t1)))
  if (identical(spec$question, "change_predicts"))
    return(sprintf(paste0("Does the change from %s to %s predict %s?%s"),
                   t1, t2, spec$outcome,
                   if (isTRUE(spec$baseline_adjust))
                     sprintf(paste0(" (each CpG's change adjusted for its ",
                                    "own %s value)"), t1) else ""))
  switch(spec$design,
    whole = sprintf(paste0("Did methylation change from %s to %s? (the mean ",
                           "of each person's change, %s minus %s)"),
                    t1, t2, t2, t1),
    role = sprintf(paste0("Did %s change differently from %s between %s and ",
                          "%s? (the mean of each couple's change, %s minus %s)"),
                   spec$focal, spec$reference, t1, t2, spec$focal,
                   spec$reference),
    exposure = sprintf(paste0("Does the change from %s to %s depend on %s? ",
                              "(the slope of each person's change on %s)"),
                       t1, t2, spec$exposure_label, spec$exposure_label))
}

.chg_time_levels <- function(v) {
  if (is.factor(v)) return(levels(droplevels(v)))
  u <- unique(v[!is.na(v)])
  as.character(sort(u))
}

## Build the person-level (or couple-level) inputs of a change frame.
.chg_prepare <- function(data, methylation, sample_id, id, time, change,
                         exposure_timing, batch, predictors, predictor_labels,
                         predictor_levels, covariates, covariate_labels,
                         blocks, methylation_scale, outcomes, moderation,
                         type, baseline_adjust = FALSE) {
  ## ---- the declaration --------------------------------------------------
  if (is.null(change))
    stop("`id =` and `time =` declare a two-time change frame; `change =` ",
         "must then name the question, because the three questions answer ",
         "different things and none is a default:\n",
         "  change = \"change\"                 did methylation change ",
         "(and does the change depend on an exposure)?\n",
         "  change = \"change_given_baseline\"  is the later value different ",
         "for people who started at the same value?\n",
         "  change = \"change_predicts\"        does the change predict a later ",
         "outcome?\nNo analysis was run.", call. = FALSE)
  if (!is.character(change) || length(change) != 1L ||
      !change %in% .chg_questions)
    stop("`change` must be one of: ",
         paste(sprintf("\"%s\"", .chg_questions), collapse = ", "),
         call. = FALSE)
  if (is.null(exposure_timing) || !is.character(exposure_timing) ||
      length(exposure_timing) != 1L || !exposure_timing %in% .chg_timings)
    stop("`exposure_timing` is required in a change frame: when was the ",
         "exposure in place, relative to the first time?\n",
         "  \"before_first_time\"  it was already in place at the first ",
         "measurement (childhood adversity, sex, a role)\n",
         "  \"after_first_time\"   it happened between the two measurements\n",
         "  \"randomized\"         it was assigned at random after the first ",
         "measurement\nWith no exposure, give the timing of the period ",
         "itself (usually \"after_first_time\").", call. = FALSE)
  if (is.null(id) || is.null(time))
    stop("a change frame needs both `id =` (the person) and `time =` (the ",
         "two times)", call. = FALSE)
  if (change != "change_predicts" && !is.null(outcomes))
    stop("change = \"", change, "\" tests methylation against an exposure ",
         "(`predictors = `); `outcomes =` belongs to ",
         "change = \"change_predicts\"", call. = FALSE)
  if (change == "change_given_baseline" && length(predictors) != 1L)
    stop("change = \"change_given_baseline\" compares people who started at ",
         "the same value by an exposure: name it in `predictors =`",
         call. = FALSE)
  if (change == "change_predicts") {
    if (length(predictors))
      stop("change = \"change_predicts\" tests whether the change predicts ",
           "a later outcome: name it in `outcomes =`, not `predictors =`",
           call. = FALSE)
    if (length(outcomes) != 1L)
      stop("change = \"change_predicts\" takes one outcome (`outcomes =`), ",
           "measured after the second time", call. = FALSE)
  }
  if (isTRUE(baseline_adjust) && change != "change_predicts")
    stop("`baseline_adjust` belongs to change = \"change_predicts\"; to ",
         "compare people who started at the same value, use ",
         "change = \"change_given_baseline\"", call. = FALSE)
  if (isTRUE(moderation))
    stop("moderation of a change is not in this build yet", call. = FALSE)
  if (!identical(type, "linear"))
    stop("a change frame is linear in this build (type = \"linear\")",
         call. = FALSE)
  if (!is.null(batch) && (!is.character(batch) || length(batch) != 1L))
    stop("`batch` names one column: the chip of each array", call. = FALSE)
  if (length(predictors) > 1L)
    stop("a change frame takes one exposure (`predictors =`)", call. = FALSE)

  data <- as.data.frame(data)
  for (v in c(id, time, predictors, outcomes, blocks, batch))
    if (!v %in% names(data))
      stop("column '", v, "' is not in `data`", call. = FALSE)

  ## ---- the two times ----------------------------------------------------
  tl <- .chg_time_levels(data[[time]])
  if (length(tl) != 2L)
    stop("`time` ('", time, "') must have exactly two values; it has ",
         length(tl), call. = FALSE)
  tt <- as.character(data[[time]])
  key <- paste(data[[id]], tt)
  if (anyDuplicated(key[!is.na(data[[id]]) & !is.na(tt)]))
    stop("some person has two rows at the same time ('", id, "' x '", time,
         "'); a change frame needs one row per person and time", call. = FALSE)

  ## ---- methylation, row-aligned with data, on the M scale ---------------
  if (is.null(methylation)) {
    used <- c(id, time, predictors, outcomes, blocks, batch, sample_id,
              if (!identical(covariates, "contract")) covariates)
    mcols <- setdiff(grep("^(cg|ch\\.)[0-9]", names(data), value = TRUE), used)
    if (!length(mcols))
      stop("no methylation: give `methylation =`, or keep the CpG columns ",
           "(cg..., ch....) in `data`", call. = FALSE)
    MM <- as.matrix(data[, mcols, drop = FALSE])
  } else if (is.character(methylation) && is.null(dim(methylation))) {
    miss <- setdiff(methylation, names(data))
    if (length(miss))
      stop(length(miss), " methylation column(s) named in `methylation` are ",
           "not in `data` (e.g. ", miss[1], ")", call. = FALSE)
    MM <- as.matrix(data[, methylation, drop = FALSE])
  } else {
    MM <- as.matrix(methylation)
    if (!is.null(sample_id)) {
      if (!sample_id %in% names(data))
        stop("`sample_id` column '", sample_id, "' is not in `data`",
             call. = FALSE)
      if (is.null(rownames(MM)))
        stop("`methylation` needs row names to be matched by `sample_id`",
             call. = FALSE)
      i <- match(as.character(data[[sample_id]]), rownames(MM))
      if (anyNA(i))
        stop(sum(is.na(i)), " row(s) of `data` have no methylation row (by '",
             sample_id, "')", call. = FALSE)
      MM <- MM[i, , drop = FALSE]
    } else if (nrow(MM) != nrow(data))
      stop("`methylation` has ", nrow(MM), " rows and `data` ", nrow(data),
           "; give `sample_id =` to match them", call. = FALSE)
  }
  storage.mode(MM) <- "double"
  converted <- FALSE
  if (methylation_scale != "M") {
    rng <- range(MM, na.rm = TRUE)
    if (methylation_scale == "beta" || (rng[1] >= 0 && rng[2] <= 1)) {
      MM <- pmin(pmax(MM, 1e-4), 1 - 1e-4); MM <- log2(MM / (1 - MM))
      converted <- TRUE
    }
  }

  ## ---- covariates: time-varying ones enter as their change ---------------
  if (identical(covariates, "contract")) {
    covariates <- tryCatch(.frame_contract(names(data)),
                           error = function(e) character(0))
  }
  covariates <- setdiff(as.character(covariates),
                        c(time, id, predictors, outcomes, batch))
  miss <- setdiff(covariates, names(data))
  if (length(miss))
    stop("covariate(s) not in `data`: ", paste(miss, collapse = ", "),
         call. = FALSE)

  ## ---- people with both times -------------------------------------------
  ok <- !is.na(data[[id]]) & !is.na(tt) &
    stats::complete.cases(data[, unique(c(predictors, covariates, blocks,
                                          batch)), drop = FALSE])
  d <- data[ok, , drop = FALSE]; MMo <- MM[ok, , drop = FALSE]; tto <- tt[ok]
  pid <- as.character(d[[id]])
  both <- names(which(tapply(tto, pid, function(z) all(tl %in% z))))
  n_one <- length(setdiff(unique(pid), both))
  n_first_only <- length(setdiff(unique(pid[tto == tl[1]]), both))
  n_second_only <- length(setdiff(unique(pid[tto == tl[2]]), both))
  i1 <- match(paste(both, tl[1]), paste(pid, tto))
  i2 <- match(paste(both, tl[2]), paste(pid, tto))
  if (length(both) < 10L)
    stop("only ", length(both), " people have both times with complete ",
         "data; a change frame needs at least 10", call. = FALSE)
  d1 <- d[i1, , drop = FALSE]; d2 <- d[i2, , drop = FALSE]

  ## stacked scale per CpG over both times of these people; the change is
  ## measured in that unit. A column with no spread or a missing value at
  ## either time is left for the frame's own missing-value policy.
  St <- rbind(MMo[i1, , drop = FALSE], MMo[i2, , drop = FALSE])
  sdj <- apply(St, 2, stats::sd, na.rm = TRUE)
  sdj[!is.finite(sdj) | sdj <= 0] <- NA_real_
  D <- sweep(MMo[i2, , drop = FALSE] - MMo[i1, , drop = FALSE], 2, sdj, "/")
  ## ---- the chip (Decision 58): +1 for the second-time chip, -1 for the
  ## first-time chip; chip stays nominal. Arrays on chips that hold both
  ## times feed the run-effect check (Decision 53).
  INC <- NULL; MIX <- NULL
  if (!is.null(batch)) {
    c1 <- as.character(d1[[batch]]); c2 <- as.character(d2[[batch]])
    lv <- sort(unique(c(c1, c2)))
    INC <- matrix(0, length(both), length(lv), dimnames = list(both, lv))
    INC[cbind(seq_along(both), match(c2, lv))] <-
      INC[cbind(seq_along(both), match(c2, lv))] + 1
    INC[cbind(seq_along(both), match(c1, lv))] <-
      INC[cbind(seq_along(both), match(c1, lv))] - 1
    mixed <- intersect(c1, c2)
    if (length(mixed)) {
      k1 <- which(c1 %in% mixed); k2 <- which(c2 %in% mixed)
      MIX <- list(M = sweep(rbind(MMo[i1[k1], , drop = FALSE],
                                  MMo[i2[k2], , drop = FALSE]), 2, sdj, "/"),
                  time = c(rep(tl[1], length(k1)), rep(tl[2], length(k2))),
                  chip = c(c1[k1], c2[k2]))
    }
  }
  ## each CpG's first-time value on the same stacked scale: its own nuisance
  ## regressor in "change given baseline" (Decision 55) and, when asked, in
  ## "change predicts" (Decision 57)
  B1 <- sweep(MMo[i1, , drop = FALSE], 2, sdj, "/")
  ## the reliability weights read the covariance between people at each time,
  ## not the shift between the times: centre within time, then stack
  ctr <- function(A) sweep(A, 2, colMeans(A, na.rm = TRUE), "-")
  REL <- sweep(rbind(ctr(MMo[i1, , drop = FALSE]), ctr(MMo[i2, , drop = FALSE])),
               2, sdj, "/")

  ## ---- person-level table ------------------------------------------------
  P <- data.frame(.unit = both, stringsAsFactors = FALSE)
  P[[id]] <- d1[[id]]
  chg_names <- character(0); labs <- character(0)
  for (v in covariates) {
    a <- d1[[v]]; b <- d2[[v]]
    varies <- is.numeric(a) && any(is.finite(a) & is.finite(b) & a != b)
    if (varies) {
      nm <- paste0(v, "_change"); P[[nm]] <- b - a
      chg_names <- c(chg_names, nm)
      labs[nm] <- paste0("change in ",
                         if (!is.null(covariate_labels) &&
                             v %in% names(covariate_labels))
                           covariate_labels[[v]] else v)
    } else {
      P[[v]] <- a
      if (!is.null(covariate_labels) && v %in% names(covariate_labels))
        labs[v] <- covariate_labels[[v]]
    }
  }
  pcov <- intersect(c(vapply(covariates, function(v)
    if (paste0(v, "_change") %in% chg_names) paste0(v, "_change") else v,
    character(1))), names(P))
  cpl <- setdiff(blocks, id)
  if (length(cpl)) {
    P[[".couple"]] <- as.character(interaction(d1[, cpl, drop = FALSE],
                                               drop = TRUE))
  }

  ## ---- the later outcome (change_predicts) -------------------------------
  n_no_outcome <- 0L
  if (change == "change_predicts") {
    y <- d2[[outcomes]]
    if (all(is.na(y)))
      stop("the outcome '", outcomes, "' is missing at the second time for ",
           "everyone; a change frame reads it from the second time's row",
           call. = FALSE)
    P[[outcomes]] <- y
    keep <- !is.na(y); n_no_outcome <- sum(!keep)
    P <- P[keep, , drop = FALSE]; D <- D[keep, , drop = FALSE]
    B1 <- B1[keep, , drop = FALSE]; REL <- REL[c(keep, keep), , drop = FALSE]
    if (!is.null(INC)) INC <- INC[keep, , drop = FALSE]
    d1 <- d1[keep, , drop = FALSE]; d2 <- d2[keep, , drop = FALSE]
    both <- both[keep]
  }

  ## ---- which null ------------------------------------------------------
  design <- "whole"; expo <- NULL
  if (change == "change_predicts") design <- "predicts"
  if (length(predictors)) {
    a <- d1[[predictors]]; b <- d2[[predictors]]
    if (any(as.character(a) != as.character(b), na.rm = TRUE))
      stop("the exposure '", predictors, "' differs between the two times ",
           "for some people. A change frame takes an exposure fixed for each ",
           "person; to test the change of a time-varying exposure, enter its ",
           "change as a column of its own.", call. = FALSE)
    P[[predictors]] <- a
    design <- "exposure"; expo <- predictors
    ## a fixed role inside couples: two levels, and every couple of two holds
    ## one of each
    lv <- .chg_time_levels(a)
    if (length(lv) == 2L && length(cpl)) {
      cs <- tapply(as.character(a), P$.couple, function(z) length(z))
      cd <- tapply(as.character(a), P$.couple, function(z)
        length(unique(z)) == length(z))
      two <- names(cs)[cs == 2L]
      if (length(two) >= 10L && all(cd[two]) && all(cs <= 2L))
        design <- "role"
    }
  }

  lab_of <- function(v) {
    if (!is.null(predictor_labels)) {
      if (!is.null(names(predictor_labels)) && v %in% names(predictor_labels))
        return(predictor_labels[[v]])
      return(as.character(predictor_labels)[1])
    }
    v
  }
  lvl_name <- function(x) {
    if (!is.null(predictor_levels) && x %in% names(predictor_levels))
      return(as.character(predictor_levels[[x]]))
    ## a bare coded value is named with its variable ("sex = 2"), so a
    ## sentence never reads "did 2 change differently from 1"
    paste0(if (!is.null(expo)) lab_of(expo) else "group", " = ", x)
  }
  spec <- list(question = change, exposure_timing = exposure_timing,
               id = id, time = time, time_levels = tl, design = design,
               n_people_both = length(both), n_people_one_time = n_one,
               n_people_first_only = n_first_only,
               n_people_second_only = n_second_only,
               n_no_outcome = n_no_outcome, outcome = outcomes,
               baseline_adjust = isTRUE(baseline_adjust),
               covariates_change = chg_names,
               covariates_as_is = setdiff(pcov, chg_names),
               methylation_converted = converted,
               exposure = expo,
               exposure_label = if (!is.null(expo)) lab_of(expo) else NULL,
               level_names = predictor_levels)

  if (design == "role") {
    lv <- .chg_time_levels(P[[expo]])
    ref <- lv[1]; foc <- lv[2]
    k2 <- names(which(table(P$.couple) == 2L))
    ifo <- which(P$.couple %in% k2 & as.character(P[[expo]]) == foc)
    ire <- which(P$.couple %in% k2 & as.character(P[[expo]]) == ref)
    ifo <- ifo[order(P$.couple[ifo])]; ire <- ire[order(P$.couple[ire])]
    C <- data.frame(.unit = P$.couple[ifo], .change = 1,
                    stringsAsFactors = FALSE)
    keep_cov <- character(0)
    for (v in pcov) {
      if (!is.numeric(P[[v]])) next
      dv <- P[[v]][ifo] - P[[v]][ire]
      if (stats::sd(dv) > 1e-10) {
        nm <- paste0(v, "_diff"); C[[nm]] <- dv; keep_cov <- c(keep_cov, nm)
        labs[nm] <- paste0(if (!is.na(labs[v])) labs[[v]] else v, " (",
                           lvl_name(foc), " minus ",
                           lvl_name(ref), ")")
      }
    }
    DM <- D[match(P$.unit[ifo], both), , drop = FALSE] -
      D[match(P$.unit[ire], both), , drop = FALSE]
    rownames(DM) <- C$.unit
    BM <- B1[match(P$.unit[ifo], both), , drop = FALSE] -
      B1[match(P$.unit[ire], both), , drop = FALSE]
    rownames(BM) <- C$.unit
    if (!is.null(INC)) {
      INC <- INC[match(P$.unit[ifo], both), , drop = FALSE] -
        INC[match(P$.unit[ire], both), , drop = FALSE]
      rownames(INC) <- C$.unit
    }
    spec$focal <- lvl_name(foc); spec$reference <- lvl_name(ref)
    spec$n_couples <- length(k2)
    spec$n_couples_one_partner <- length(setdiff(unique(P$.couple), k2))
    spec$null <- "signflip"; spec$flip_unit <- "couple"
    spec$covariates <- keep_cov
    ## every role covariate is a partner difference: it flips with the
    ## couple's sign (Decision 61)
    spec$flip_covariates <- keep_cov
    out <- list(data = C, methylation = DM, predictors = ".change",
                predictor_labels = .chg_term_label(spec),
                covariates = keep_cov, blocks = NULL, baseline = BM)
  } else {
    rownames(D) <- P$.unit; rownames(B1) <- P$.unit
    if (design == "predicts") {
      spec$null <- "exchange"
      spec$exchange_unit <- if (length(cpl)) "couple" else "person"
      out <- list(data = P, methylation = D, predictors = NULL,
                  outcomes = outcomes, predictor_labels = NULL,
                  covariates = pcov,
                  blocks = if (length(cpl)) ".couple" else NULL, baseline = B1)
    } else if (design == "whole") {
      P[[".change"]] <- 1
      spec$null <- "signflip"
      ## a covariate entered as its change flips with the person's (or the
      ## couple's) sign; one fixed over time does not (Decision 61)
      spec$flip_covariates <- intersect(chg_names, pcov)
      spec$flip_unit <- if (length(cpl)) "couple" else "person"
      out <- list(data = P, methylation = D, predictors = ".change",
                  predictor_labels = .chg_term_label(spec),
                  covariates = pcov,
                  blocks = if (length(cpl)) ".couple" else NULL, baseline = B1)
    } else {
      spec$null <- "exchange"
      spec$exchange_unit <- if (length(cpl)) "couple" else "person"
      out <- list(data = P, methylation = D, predictors = expo,
                  predictor_labels = predictor_labels, covariates = pcov,
                  blocks = if (length(cpl)) ".couple" else NULL, baseline = B1)
    }
    spec$covariates <- pcov
  }
  ## each CpG's own first-time value enters the model (Decisions 55, 57)
  spec$nuisance <- change == "change_given_baseline" ||
    (change == "change_predicts" && isTRUE(baseline_adjust))
  if (change == "change_given_baseline" && design == "whole")
    stop("change = \"change_given_baseline\" needs an exposure", call. = FALSE)
  spec$baseline_values <- if (spec$nuisance) out$baseline else NULL
  out$baseline <- NULL
  spec$warnings <- .chg_warnings(spec)
  for (w in spec$warnings) warning(w, call. = FALSE)
  spec$sentence <- .chg_sentence(spec)
  spec$stacked <- REL
  spec$batch <- batch
  spec$chip_incidence <- INC
  spec$mixed_chips <- MIX
  spec$n_arrays_mixed_chips <- if (is.null(MIX)) 0L else length(MIX$chip)
  spec$n_mixed_chips <- if (is.null(MIX)) 0L else length(unique(MIX$chip))
  spec$chip_balance <- if (!is.null(batch) && !is.null(expo))
    .chg_chip_balance(d1, d2, expo, batch, tl) else NULL
  out$covariate_labels <- if (length(labs)) labs[intersect(names(labs),
                                                           out$covariates)]
  else NULL
  if (!length(out$covariate_labels)) out$covariate_labels <- NULL
  out$spec <- spec
  out
}

## the reliability rows for a set of columns of a change frame (NULL when the
## frame is not a change frame or the columns are not all there)
.chg_rel <- function(frame, cols) {
  R <- frame$change$stacked
  if (is.null(R) || is.null(cols) || !all(cols %in% colnames(R))) return(NULL)
  R[, cols, drop = FALSE]
}

## the warnings a change question carries (Decisions 50, 56, 57)
.chg_warnings <- function(spec) {
  w <- character(0)
  t1 <- spec$time_levels[1]
  if (identical(spec$question, "change_given_baseline") &&
      identical(spec$exposure_timing, "before_first_time"))
    w <- c(w, paste0("change given baseline, with an exposure already in place ",
                     "at ", t1, ": the ", t1, " methylation may itself carry ",
                     "part of the exposure's effect, so adjusting for it asks ",
                     "about the remaining (direct-like) part and can be biased ",
                     "by baseline measurement error; change = \"change\" ",
                     "answers the effect on the change itself (Glymour et al. ",
                     "2005; Tennant et al. 2023)"))
  if (identical(spec$question, "change_given_baseline") &&
      identical(spec$exposure_timing, "randomized") &&
      isTRUE(spec$n_people_second_only > 0))
    w <- c(w, paste0(spec$n_people_second_only, " people have the second ",
                     "time but not the first; with two times this ANCOVA ",
                     "equals constrained longitudinal analysis (cLDA) on the ",
                     "complete pairs, and cLDA would also use these people ",
                     "(Coffman et al. 2016; Lu 2010)"))
  if (identical(spec$question, "change_predicts") &&
      isTRUE(spec$baseline_adjust))
    w <- c(w, paste0("change predicts, adjusted for each CpG's ", t1, " value: ",
                     "this asks whether the change predicts the outcome among ",
                     "people who started at the same value; with measurement ",
                     "error it can show an association when only the ", t1,
                     " level predicts the outcome (Cain et al. 1992; Sorjonen ",
                     "et al. 2019)"))
  w
}

## each CpG's own first-time value for the rows and columns a test uses
## (NULL when the question does not adjust for it)
.chg_nuis <- function(frame, cols) {
  N <- frame$change[["baseline_values", exact = TRUE]]
  if (is.null(N) || is.null(cols)) return(NULL)
  r <- match(as.character(frame$data$.unit), rownames(N))
  if (anyNA(r) || !all(cols %in% colnames(N))) return(NULL)
  N[r, cols, drop = FALSE]
}

## for a two-level exposure or a role: do both groups sit on the same chips at
## each time? (Decision 53; reported, not corrected)
.chg_chip_balance <- function(d1, d2, expo, batch, tl) {
  g <- as.character(d1[[expo]]); lv <- sort(unique(g))
  if (length(lv) != 2L) return(NULL)
  do.call(rbind, lapply(1:2, function(k) {
    ch <- as.character(if (k == 1L) d1[[batch]] else d2[[batch]])
    a <- unique(ch[g == lv[1]]); b <- unique(ch[g == lv[2]])
    data.frame(time = tl[k], group_1 = lv[1], group_2 = lv[2],
               chips_group_1 = length(a), chips_group_2 = length(b),
               chips_both = length(intersect(a, b)),
               arrays_group_1 = sum(g == lv[1]),
               arrays_group_2 = sum(g == lv[2]),
               arrays_on_shared_chips = sum(ch %in% intersect(a, b)),
               stringsAsFactors = FALSE)
  }))
}

## the chip incidence for the rows a test uses (NULL without `batch`)
## the covariates that flip with the sign-flip null's unit (Decision 61);
## NULL for frames without a change or with an exchange null
.chg_flip <- function(frame) {
  sp <- frame$change
  if (is.null(sp) || !identical(frame$null, "signflip")) return(NULL)
  f <- sp$flip_covariates
  f <- intersect(f, frame$covariates)
  if (length(f)) f else NULL
}

.chg_inc <- function(frame) {
  A <- frame$change$chip_incidence
  if (is.null(A)) return(NULL)
  r <- match(as.character(frame$data$.unit), rownames(A))
  if (anyNA(r)) return(NULL)
  A[r, , drop = FALSE]
}

## Run-effect check (Decision 53): for each named unit, the second-minus-first
## contrast of its aligned score inside chips that hold both times (people
## differ, the chip does not) against the overall mean change. A flag, not a
## correction.
.chg_run_effect <- function(frame, res) {
  MX <- frame$change$mixed_chips
  if (is.null(MX) || is.null(res) || !nrow(res)) return(NULL)
  sel <- res[res$selected %in% TRUE & res$level %in% c("gene", "module",
                                                       "system"), ,
             drop = FALSE]
  if (!nrow(sel)) return(NULL)
  t2 <- frame$change$time_levels[2]
  out <- lapply(seq_len(nrow(sel)), function(i) {
    lvl <- sel$level[i]; sid <- as.character(sel$system_id[i])
    s <- frame$sets[[sid]]; if (is.null(s)) return(NULL)
    mp <- s$map
    k <- switch(lvl,
                gene = which(mp$gene == sel$unit[i]),
                module = if ("module" %in% names(mp))
                  which(mp$module == sel$unit[i]) else integer(0),
                system = seq_len(nrow(mp)))
    k <- k[mp$column[k] %in% colnames(MX$M) & mp$column[k] %in% colnames(frame$M)]
    if (!length(k)) return(NULL)
    sg <- sign(2 * mp$p_plus[k] - 1)
    sg[!is.finite(sg)] <- 0
    if (!any(sg != 0)) return(NULL)
    sc <- function(A) as.numeric(A[, mp$column[k], drop = FALSE] %*% sg) /
      sum(abs(sg))
    overall <- mean(sc(frame$M))
    a <- sc(MX$M)
    by <- split(seq_along(a), MX$chip)
    d <- vapply(by, function(j) {
      j2 <- j[MX$time[j] == t2]; j1 <- j[MX$time[j] != t2]
      if (!length(j1) || !length(j2)) return(NA_real_)
      mean(a[j2]) - mean(a[j1]) }, numeric(1))
    h <- vapply(by, function(j) {
      n2 <- sum(MX$time[j] == t2); n1 <- sum(MX$time[j] != t2)
      if (!n1 || !n2) 0 else 1 / (1 / n1 + 1 / n2) }, numeric(1))
    ok <- is.finite(d) & h > 0
    within <- if (any(ok)) sum(d[ok] * h[ok]) / sum(h[ok]) else NA_real_
    data.frame(level = lvl, unit = sel$unit[i], system_id = sid,
               overall_change = overall, within_chip_change = within,
               n_mixed_chips = sum(ok), n_arrays = length(a),
               same_sign = sign(overall) == sign(within),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out)
  if (is.null(out) || !nrow(out)) return(NULL)
  out
}

## ===========================================================================
## THE REPORT'S WORDS FOR A CHANGE FRAME (0.99.36 part 4). Nothing below
## changes a statistic; it decides what summary.md, the tables and the
## figure files call things.
## ===========================================================================

## the label of the tested term of a change frame
.chg_term_label <- function(spec) {
  t1 <- spec$time_levels[1]; t2 <- spec$time_levels[2]
  if (identical(spec$design, "role"))
    return(sprintf("difference in change from %s to %s, %s minus %s",
                   t1, t2, spec$focal, spec$reference))
  sprintf("change from %s to %s", t1, t2)
}

## cell-composition estimates in the model: names whose stem is a reference
## cell type (EpiDISH and the usual blood deconvolutions)
.chg_cell_pat <- "^(Epi|Fib|IC|B|NK|CD4T|CD8T|Mono|Neutro|Neu|Eosino|Eos|Gran|Lymph|Baso|Treg|Bmem|Bnv|CD4mem|CD4nv|CD8mem|CD8nv)(_|$)"
.chg_composition <- function(spec) {
  cv <- spec$covariates %||% character(0)
  st <- sub("_(change|diff)$", "", cv)
  is_cell <- grepl(.chg_cell_pat, st)
  list(changed = cv[is_cell & grepl("_(change|diff)$", cv)],
       as_is = cv[is_cell & !grepl("_(change|diff)$", cv)])
}

## The direction sentence of a change frame, by question and design.
.chg_dir_sentence <- function(frame, oc, direction, what) {
  sp <- frame$change; t1 <- sp$time_levels[1]; t2 <- sp$time_levels[2]
  tone <- .rp_tone(direction)
  k <- (frame$outcome_kind %||% list())[[oc]]
  two <- !is.null(k) && identical(k$kind, "binary")
  lv <- if (two) .rp_level_names(frame, oc) else NULL
  if (identical(sp$question, "change_predicts")) {
    if (two)
      return(sprintf(paste0("A change in the methylation of %s from %s to %s ",
                            "toward %s went with %s rather than %s (measured ",
                            "at %s)."), what, t1, t2, tone, lv[2], lv[1], t2))
    return(sprintf(paste0("A change in the methylation of %s from %s to %s ",
                          "toward %s went with higher %s (measured at %s)."),
                   what, t1, t2, tone, .lab(frame, oc), t2))
  }
  if (identical(sp$question, "change_given_baseline")) {
    if (identical(sp$design, "role"))
      return(sprintf(paste0("Among couples whose partners had the same ",
                            "methylation of %s at %s, the %s partner's ",
                            "methylation at %s was consistent with %s ",
                            "relative to the %s partner's."),
                     what, t1, sp$focal, t2, tone, sp$reference))
    if (two)
      return(sprintf(paste0("Among people with the same methylation of %s at ",
                            "%s, %s had methylation at %s consistent with %s, ",
                            "relative to %s."), what, t1, lv[2], t2, tone,
                     lv[1]))
    return(sprintf(paste0("Among people with the same methylation of %s at ",
                          "%s, higher %s went with methylation at %s ",
                          "consistent with %s."), what, t1, .lab(frame, oc),
                   t2, tone))
  }
  switch(sp$design,
    whole = sprintf(paste0("From %s to %s, the methylation of %s changed ",
                           "toward %s."), t1, t2, what, tone),
    role = sprintf(paste0("From %s to %s, the methylation of %s in the %s ",
                          "partner changed toward %s relative to the %s ",
                          "partner (the mean of each couple's difference in ",
                          "change)."), t1, t2, what, sp$focal, tone,
                   sp$reference),
    if (two)
      sprintf(paste0("From %s to %s, the methylation of %s in %s changed ",
                     "toward %s, relative to %s."), t1, t2, what, lv[2], tone,
              lv[1])
    else
      sprintf(paste0("Higher %s went with a change in the methylation of %s ",
                     "from %s to %s toward %s."), .lab(frame, oc), what, t1,
              t2, tone))
}

## what the null does, in one sentence, and why it is the right one
.chg_null_words <- function(sp) {
  who <- function(u) if (identical(u, "couple")) "couple" else "person"
  ## Decision 61: what flips with the sign, and the refit
  with_flip <- function(role) {
    what <- c(if (length(sp$flip_covariates))
                if (role) "the covariates (each a couple difference)" else
                  "the covariates entered as their change",
              if (role && identical(sp$question, "change_given_baseline"))
                "each CpG's own first-time difference")
    if (!length(what)) return("")
    paste0("; ", paste(what, collapse = " and "), " flip with the same sign ",
           "and the model is refit in every draw, as a swap of the two times ",
           "would do") }
  if (identical(sp$design, "whole"))
    return(sprintf(paste0("Under no change, each %s's change is as likely to ",
                          "be negative as positive, so the null flips its ",
                          "sign%s%s."), who(sp$flip_unit),
                   if (identical(sp$flip_unit, "couple"))
                     paste0(" - one sign for both partners, because partners' ",
                            "changes are not independent") else "",
                   with_flip(FALSE)))
  if (identical(sp$design, "role"))
    return(paste0("Under no difference between the partners, each couple's ",
                  sp$focal, "-minus-", sp$reference, " change is as likely to ",
                  "be negative as positive, so the null flips each couple's ",
                  "sign", with_flip(TRUE), "; the per-CpG statistic is ",
                  "HC3-studentized, because the couples' differences need not ",
                  "share one variance."))
  if (identical(sp$question, "change_predicts"))
    return(sprintf(paste0("Under no association, the outcome is exchangeable ",
                          "between %ss, so the null exchanges whole %ss%s."),
                   who(sp$exchange_unit), who(sp$exchange_unit),
                   if (isTRUE(sp$baseline_adjust))
                     paste0("; each CpG keeps its own first-time value as a ",
                            "nuisance (Freedman-Lane with test-specific ",
                            "nuisance; Winkler et al. 2014)") else ""))
  sprintf(paste0("Under no association, the exposure is exchangeable between ",
                 "%ss, so the null exchanges whole %ss (both partners move ",
                 "together)%s."), who(sp$exchange_unit), who(sp$exchange_unit),
          if (identical(sp$question, "change_given_baseline"))
            paste0("; each CpG keeps its own first-time value as a nuisance ",
                   "(Freedman-Lane with test-specific nuisance; Winkler et al. ",
                   "2014)") else "")
}

## how this question differs from the other two (and Lord's paradox where
## the change and the change given baseline can part)
.chg_differs_words <- function(sp) {
  t1 <- sp$time_levels[1]
  q <- sp$question
  lord <- paste0("When the groups already differed at ", t1, ", \"change\" ",
                 "and \"change given baseline\" can disagree, and neither is ",
                 "wrong: they answer different questions (Lord's paradox; ",
                 "Lord 1967). Run the other one before reading a difference ",
                 "between them as a finding.")
  if (identical(q, "change")) {
    out <- paste0("This is the change itself: did methylation move between ",
                  "the two times",
                  switch(sp$design,
                    role = ", and did it move more in one partner than in the other",
                    exposure = paste0(", and does how far it moved depend on ",
                                      sp$exposure_label),
                    ""),
                  "? Two other questions use the same data. ",
                  "\"change_given_baseline\" compares people who started at ",
                  "the same value at ", t1, "; \"change_predicts\" asks ",
                  "whether the change predicts a later outcome.")
    if (sp$design != "whole") out <- paste(out, lord)
    return(out)
  }
  if (identical(q, "change_given_baseline"))
    return(paste(paste0("This compares people who started at the same ",
                        "value at ", t1, " (each CpG adjusted for its own ",
                        t1, " value). \"change\" asks about the change ",
                        "itself; \"change_predicts\" asks whether the change ",
                        "predicts a later outcome. With a randomized ",
                        "exposure the first two estimate the same effect and ",
                        "the adjustment only adds precision."), lord))
  paste0("Here the change is the predictor: does it go with ",
         sp$outcome, "? \"change\" and \"change_given_baseline\" ask the ",
         "reverse, what goes with the change itself.")
}

## the "The question" section of summary.md for a change frame
.chg_report_md <- function(frame, CHG) {
  sp <- frame$change
  if (is.null(sp)) return(character(0))
  t1 <- sp$time_levels[1]; t2 <- sp$time_levels[2]
  md <- c("## The question", "",
          sprintf("**What was asked.** %s", sp$sentence), "",
          sprintf("**How it differs from the other questions.** %s",
                  .chg_differs_words(sp)), "",
          sprintf("**The null.** %s", .chg_null_words(sp)), "")
  cnt <- sprintf("%d people have both times", sp$n_people_both)
  if (isTRUE(sp$n_people_one_time > 0))
    cnt <- paste0(cnt, sprintf(paste0("; %d have one time only (%d only %s, ",
                                      "%d only %s) and do not enter the ",
                                      "change"), sp$n_people_one_time,
                               sp$n_people_first_only %||% 0L, t1,
                               sp$n_people_second_only %||% 0L, t2))
  if (identical(sp$design, "role"))
    cnt <- paste0(cnt, sprintf(paste0("; %d couples with both partners enter ",
                                      "the test, %d couple(s) with one ",
                                      "partner are left out of this contrast"),
                               sp$n_couples %||% 0L,
                               sp$n_couples_one_partner %||% 0L))
  if (isTRUE(sp$n_no_outcome > 0))
    cnt <- paste0(cnt, sprintf("; %d have no outcome at %s and are left out",
                               sp$n_no_outcome, t2))
  md <- c(md, sprintf("**Who entered.** %s.", cnt), "")
  comp <- .chg_composition(sp)
  md <- c(md, sprintf("**Cell composition.** %s", if (length(comp$changed))
    sprintf(paste0("Composition-adjusted change: %s entered as the change ",
                   "between the two times, so a shift in composition is ",
                   "taken out of the change measured."),
            paste(comp$changed, collapse = ", "))
    else if (length(comp$as_is))
      sprintf(paste0("%s entered as measured once (it did not differ between ",
                     "the times), so this is change in bulk tissue at fixed ",
                     "composition."), paste(comp$as_is, collapse = ", "))
    else paste0("Change in bulk tissue: no cell-composition estimate is in ",
                "the model, so a shift in composition between the two times ",
                "is part of the change measured.")), "")
  if (!is.null(sp$batch)) {
    md <- c(md, sprintf(paste0(
      "**Chip.** `batch = \"%s\"`: each chip has its own random shift, and a ",
      "person's change carries the shift of the %s chip minus that of the %s ",
      "chip (the chip stays nominal). The chip variance was estimated by REML ",
      "pooled over each family's direction-called CpGs, and the test ran on ",
      "the GLS-transformed change. %d chip(s) hold both times (%d array(s))."),
      sp$batch, t2, t1, sp$n_mixed_chips %||% 0L,
      sp$n_arrays_mixed_chips %||% 0L), "")
    re <- CHG$run_effect
    if (!isTRUE(sp$n_mixed_chips > 0))
      md <- c(md, if (identical(sp$design, "role"))
        paste0("**Run-effect check.** No chip holds both times, so each ",
               "person's change also carries the difference between the ",
               "runs. A shift common to everyone measured in the same run ",
               "cancels in the partners' difference; the chips' own shifts ",
               "are left to the chip model, which assumes they are random.")
      else
        paste0("**Run-effect check.** No chip holds both times, so ",
               "the data cannot separate the change from a ",
               "difference between the runs; the chip model ",
               "assumes chip shifts are random."), "")
    else if (is.null(re) || !nrow(re))
      md <- c(md, paste0("**Run-effect check.** No unit was named, so there ",
                         "was nothing to check."), "")
    else {
      opp <- re[!(re$same_sign %in% TRUE), , drop = FALSE]
      md <- c(md, sprintf(paste0(
        "**Run-effect check** (`tables/run_effect.csv`). Inside the chips ",
        "that hold both times the people differ but the chip does not. For ",
        "%d of %d named unit(s) the change measured there has the same sign ",
        "as the overall change.%s"), sum(re$same_sign %in% TRUE), nrow(re),
        if (nrow(opp)) sprintf(paste0(" Opposite sign: %s. Read these with ",
                                      "care: a run effect may be part of ",
                                      "their change."),
                               paste(opp$unit, collapse = ", ")) else ""), "")
    }
    cb <- CHG$chip_balance %||% sp$chip_balance
    if (!is.null(cb) && nrow(cb)) {
      md <- c(md, sprintf("**Chip balance** (`tables/chip_balance.csv`). %s",
        { gl <- function(g) vapply(as.character(g), function(x)
            if (!is.null(sp$level_names) && x %in% names(sp$level_names))
              as.character(sp$level_names[[x]])
            else paste0(sp$exposure_label %||% "group", " = ", x), character(1))
          paste(sprintf(paste0("At time %s: %s on %d chip(s), %s on %d; %d ",
                               "chip(s) hold both, with %d of the %d arrays."),
                        cb$time, gl(cb$group_1), cb$chips_group_1,
                        gl(cb$group_2), cb$chips_group_2, cb$chips_both,
                        cb$arrays_on_shared_chips,
                        cb$arrays_group_1 + cb$arrays_group_2),
                collapse = " ") }), "")
      if (any(cb$chips_both == 0))
        md <- c(md, paste0("At time ", paste(cb$time[cb$chips_both == 0],
                                         collapse = " and "),
                           " the two groups share no chip, so there the ",
                           "group difference and a chip effect are told apart ",
                           "only by the chip model."), "")
    }
  } else {
    md <- c(md, paste0("**Chip.** No `batch =` was given, so chip effects ",
                       "that differ between the two times stay in the ",
                       "change. Give `batch =` to model them."), "")
  }
  if (length(sp$warnings))
    md <- c(md, "**Warnings.**", "", paste0("- ", sp$warnings), "")
  md
}

## the Methods sentences of a change frame
.chg_methods_md <- function(frame) {
  sp <- frame$change
  if (is.null(sp)) return(character(0))
  t1 <- sp$time_levels[1]; t2 <- sp$time_levels[2]
  what <- switch(sp$question,
    change = switch(sp$design,
      whole = "the tested quantity was the mean change (a constant term in place of the intercept)",
      role = sprintf(paste0("each couple contributed the difference between ",
                            "its partners' changes (%s minus %s), and the ",
                            "tested quantity was the mean of that difference"),
                     sp$focal, sp$reference),
      sprintf("the change was regressed on %s", sp$exposure_label)),
    change_given_baseline = if (identical(sp$design, "role"))
      sprintf(paste0("each couple's difference in change (%s minus %s) was ",
                     "adjusted for the couple's own %s difference in that CpG ",
                     "(equivalent to ANCOVA on the %s difference), and the ",
                     "tested quantity was its mean"), sp$focal, sp$reference,
              t1, t2)
    else sprintf(paste0("the change was regressed on %s with each CpG's own ",
                        "%s value as a covariate (equivalent to ANCOVA on the ",
                        "%s value)"), sp$exposure_label, t1, t2),
    change_predicts = sprintf(paste0(
      "the association between each CpG's change and %s (measured at %s) ",
      "was tested%s"), sp$outcome, t2,
      if (isTRUE(sp$baseline_adjust))
        sprintf(", with each CpG's own %s value as a covariate", t1) else ""))
  cv <- if (identical(sp$design, "role") && length(sp$covariates))
    sprintf(" Covariates entered as each couple's difference (%s).",
            paste(sp$covariates, collapse = ", "))
  else if (length(sp$covariates_change))
    sprintf(" Covariates that differed between the times entered as their change (%s); the others as measured.",
            paste(sp$covariates_change, collapse = ", ")) else ""
  chip <- if (!is.null(sp$batch))
    paste0(" Chip was modeled as a random shift per chip on the change (V = ",
           "I + gamma A A', A the chip incidence: +1 for the ", t2, " chip, -1 ",
           "for the ", t1, " chip), with gamma estimated by REML pooled over ",
           "each family's direction-called CpGs and the response, design and ",
           "nuisance transformed by the resulting GLS weights before the null ",
           "draws.") else " Chip was not modeled."
  c(sprintf(paste0("> Change from %s to %s: both times of each CpG were ",
                   "winsorised and standardised on one scale stacked over the ",
                   "two times, so a shift common to everyone stays a shift, ",
                   "and each %s's change (%s minus %s) entered the model; %s.",
                   "%s %s%s"),
            t1, t2, "person", t2, t1, what, cv, .chg_null_words(sp), chip), "")
}

## the test-drive notes a change frame replaces: frame_role is set by the
## wrapper, and the chip is the change's own model, not a fixed effect
.chg_corrections <- function(cor, sp) {
  if (is.null(cor) || !nrow(cor)) cor <- data.frame(field = character(0),
    issue = character(0), action = character(0), stringsAsFactors = FALSE)
  cor <- cor[!cor$field %in% c("frame_role", "chip"), , drop = FALSE]
  ## a role frame has one row per couple: each row is its own exchange unit
  ## by construction, so the "no blocks declared" notes do not apply
  if (identical(sp$design, "role"))
    cor <- cor[!(cor$field %in% c("blocks", "") &
                   grepl("none declared|singletons", cor$issue)), ,
               drop = FALSE]
  .frame_note(cor, "chip", if (is.null(sp$batch)) "no batch =" else
                sprintf("batch = \"%s\"", sp$batch),
              if (is.null(sp$batch))
                "not modeled: chip effects that differ between the two times stay in the change"
              else "a random shift per chip on the change (second-time chip minus first-time chip), REML-pooled per family")
}

## what the locus panel's per-probe bars are in a change frame
.chg_panel_words <- function(sp) {
  t1 <- sp$time_levels[1]; t2 <- sp$time_levels[2]
  base <- switch(sp$question,
    change = switch(sp$design,
      whole = sprintf("each probe's mean change from %s to %s", t1, t2),
      role = sprintf(paste0("each probe's mean difference in change between ",
                            "partners, %s minus %s"), sp$focal, sp$reference),
      sprintf("each probe's change from %s to %s per SD of %s", t1, t2,
              sp$exposure_label)),
    change_given_baseline = if (identical(sp$design, "role"))
      sprintf("each probe's mean %s-minus-%s difference at %s, at equal %s difference",
              sp$focal, sp$reference, t2, t1)
    else sprintf("each probe's %s difference per SD of %s at equal %s value",
                 t2, sp$exposure_label, t1),
    change_predicts = sprintf("each probe's change from %s to %s per SD of %s%s",
                              t1, t2, sp$outcome,
                              if (isTRUE(sp$baseline_adjust))
                                sprintf(" at equal %s value", t1) else ""))
  paste0(base, ", on the scale stacked over both times, with the test's own ",
         "adjustment", if (!is.null(sp$batch)) " and chip GLS transform" else "")
}
