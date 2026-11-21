## One rule for random numbers in every function with a `seed` argument
## (Bioconductor review, BiocContributions#166): an integer seed reproduces the
## draws and leaves the session's random-number state as it was; seed = NULL
## draws from the session's stream and advances it, as sample() does.
## dmsa_omnibus(), dmsa_change() and dmsa_power_surface() used to restore the
## state under seed = NULL; they now follow the rule.

.rng_omnibus <- function(seed) {
  withr::with_seed(1, {
    n <- 40
    d <- data.frame(style = factor(sample(c("a", "b", "c"), n, TRUE)),
                    age = stats::rnorm(n), cID = rep(seq_len(n / 2), each = 2))
    Y <- matrix(stats::plogis(stats::rnorm(n * 4)), n, 4)
  })
  des <- dmsa_design(focal = "style", fixed = "age", exchangeable = "cID")
  dmsa_omnibus(d, Y, des, B = 19, seed = seed)$p_perm
}

.rng_change <- function(seed) {
  withr::with_seed(5, {
    n <- 40; g <- rep(c("g1", "g2"), each = 2); P <- length(g)
    d <- rep(c(1, -1), length.out = P); E <- stats::rnorm(n); y <- stats::rnorm(n)
    M0 <- matrix(stats::rnorm(n * P), n)
    M1 <- 0.6 * M0 + matrix(stats::rnorm(n * P), n) * .8
    dat <- data.frame(y = y, E = E, cv = stats::rnorm(n))
  })
  al <- dmsa_align(data.frame(cpg = paste0("cg", seq_len(P)), d = d,
                              p_plus = ifelse(d > 0, 0.9, 0.1)), genes = g)
  r <- suppressMessages(suppressWarnings(
    dmsa_change(M0, M1, dat, outcome = "y", exposure = "E", units = g,
                alignment = al, covariates = "cv", B = 19, seed = seed)))
  r
}

.rng_surface <- function(seed)
  dmsa_power_surface(n = 60, a4 = 0.3, reps = 5, mode = "t", seed = seed)

for (nm in c("omnibus", "change", "surface")) {
  fn <- get(paste0(".rng_", nm))
  test_that(paste0("seed = <integer> reproduces and restores: ", nm), {
    set.seed(99); before <- .Random.seed
    a <- fn(7)
    expect_identical(.Random.seed, before)
    b <- fn(7)
    expect_identical(a, b)
  })
  test_that(paste0("seed = NULL draws from and advances the stream: ", nm), {
    set.seed(99); before <- .Random.seed
    a <- fn(NULL)
    expect_false(identical(.Random.seed, before))
    ## the same session state gives the same draws
    set.seed(99); b <- fn(NULL)
    expect_identical(a, b)
  })
}
