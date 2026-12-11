## Long two-time data on couples for the change frame (dmsa 0.99.36), on the
## bundled Alpha reference through an injected pair table: one row per person
## and time, two partners per couple, methylation as beta values.
change_sim <- function(nc = 40, per_gene = 2, seed = 1, shift = 0,
                       role_shift = 0, sid = "2", genes_from = c("2"),
                       chip_sd = 0, n_mixed = 0) {
  ref <- alpha_reference(); rs <- ref$systems
  pol <- ref$polarity; if (inherits(pol, "dmsa_polarity")) pol <- pol$polarity
  set.seed(seed)
  genes <- sort(unique(rs$gene[as.character(rs$system_id) %in% genes_from]))
  pairs <- data.frame(cpg_id = sprintf("cg%07d", seq_len(length(genes) * per_gene)),
                      target_gene = rep(genes, each = per_gene),
                      stringsAsFactors = FALSE)
  pairs$best_direction <- sample(c(-1L, 1L), nrow(pairs), replace = TRUE)
  conf <- stats::runif(nrow(pairs), .6, .95)
  pairs$probability_plus1 <- ifelse(pairs$best_direction > 0, conf, 1 - conf)
  pairs$usable <- TRUE; pairs$abstain_reason <- NA_character_
  pairs$best_evidence <- "catalogue_single"; pairs$direction_tier <- "M"
  np <- 2L * nc; P <- nrow(pairs)
  ppl <- data.frame(ID = seq_len(np), cID = rep(seq_len(nc), each = 2),
                    sex = rep(1:2, nc), ace = stats::rnorm(np))
  A <- matrix(stats::rnorm(np * P), np, P) * .75
  long <- rbind(transform(ppl, time = 1), transform(ppl, time = 4))
  long$Epi <- stats::rnorm(nrow(long))
  long$age <- rep(stats::runif(np, 20, 40), 2)
  Z <- rbind(A, A) + matrix(stats::rnorm(2 * np * P), 2 * np, P) * .66
  t4 <- long$time == 4
  m <- sign(2 * pairs$probability_plus1 - 1)
  w <- pol$w_g[match(paste(sid, pairs$target_gene),
                     paste(pol$system_id, pol$gene))]
  w[is.na(w)] <- 0
  if (shift != 0) Z[t4, ] <- sweep(Z[t4, ], 2, shift * m * sign(w), "+")
  if (role_shift != 0) {
    k <- t4 & long$sex == 2
    Z[k, ] <- sweep(Z[k, ], 2, role_shift * m * sign(w), "+")
  }
  ## chips of 8 arrays: first-time arrays on their own chips, second-time
  ## arrays on new chips, partners never on one chip; `n_mixed` second-time
  ## arrays moved onto first-time chips (chips holding both times)
  o1 <- sample(np); c1 <- integer(np); c1[o1] <- (seq_len(np) - 1L) %/% 8L + 1L
  o2 <- sample(np); c2 <- integer(np); c2[o2] <- max(c1) + (seq_len(np) - 1L) %/% 8L + 1L
  if (n_mixed > 0) { mv <- sample(np, n_mixed); c2[mv] <- sample(max(c1), n_mixed, TRUE) }
  long$chip <- paste0("chip", c(c1, c2))
  if (chip_sd > 0) {
    U <- matrix(stats::rnorm(max(c2) * P), max(c2), P) * chip_sd
    Z <- Z + U[c(c1, c2), , drop = FALSE]
  }
  colnames(Z) <- pairs$cpg_id
  list(data = cbind(long, as.data.frame(stats::plogis(Z))), pairs = pairs,
       cols = pairs$cpg_id)
}

change_frame <- function(sim, ..., B = 49L) {
  old <- options(dmsa.pair_table = sim$pairs); on.exit(options(old))
  a <- list(sim$data, methylation = sim$cols, direction_source = "cpgdirection",
            id = "ID", time = "time", blocks = "cID", covariates = c("Epi", "age"),
            systems = "hpa", module = FALSE, gene = TRUE, probe = FALSE,
            random_sets = 0, plots = FALSE, tables = FALSE, summary = FALSE,
            progress = FALSE, beep = FALSE, B = B, seed = 1,
            outdir = tempfile("dmsa_chg"))
  a <- utils::modifyList(a, list(...))
  suppressWarnings(suppressMessages(do.call(dmsa_frame, a)))
}
