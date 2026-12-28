# Power for moderated mediation (and plain mediation) through the package estimator

Simulates the structural model `M = a1 X + a2 W + a3 XW + e`,
`Y = b1 M + c1 X + c2 W + b3 MW + e` with unit-variance latents, adds
measurement error to every role by its reliability, and runs the
package's corrected-moments estimator (the core of
[`dmsa_modmed`](https://teindor.github.io/dmsa/reference/dmsa_modmed.md))
on every replicate. Power per path, for the indirect effect `IE` (joint
significance of a1 and b1) and for the index of moderated mediation
`IMM` (`w_on = "a"`: a3 with b1; `"b"`: a1 with b3; `"both"`: the Holm
union over the three products - the registered test). `mode = "t"` reads
the engine's HC errors-in-variables t against a normal reference
(seconds per cell); `mode = "perm"` runs the Freedman-Lane permutation
test itself with `B` permutations (minutes). Plain mediation:
`a3 = b3 = 0`, `w_on = "a"` and read `IE`. Also returns the mean
estimate of every path (the corrected estimator is unbiased in the mean;
the bootstrap CI note of the gate reports applies) and the rate at which
the conditioning guard shrank the offsets.

## Usage

``` r
dmsa_power_modmed(
  n,
  a1,
  a3 = 0,
  b1,
  b3 = 0,
  a2 = 0.2,
  c1 = 0.2,
  c2 = 0.1,
  rxw = 0.3,
  rel = c(X = 0.7, M = 0.7, W = 1, Y = 1),
  w_on = c("both", "a", "b"),
  quadratic = FALSE,
  k_cov = 0L,
  families = FALSE,
  reps = 500L,
  mode = c("t", "perm"),
  B = 199L,
  alpha = 0.05,
  seed = 1L,
  moderator = TRUE,
  outcome_type = c("gaussian", "binary"),
  prevalence = NULL
)
```

## Arguments

- n:

  sample size (rows).

- a1, a3, b1, b3:

  latent-scale paths: X -\> M, XW -\> M, M -\> Y, MW -\> Y.

- a2, c1, c2:

  nuisance paths W -\> M, X -\> Y, W -\> Y.

- rxw:

  correlation of X and W.

- rel:

  named reliabilities of `X, M, W, Y` (1 = observed).

- w_on:

  where the moderator acts (`"a"`, `"b"`, `"both"`).

- quadratic:

  run the estimator with the quadratic safeguard (its power price).

- k_cov:

  number of nuisance covariates in both equations.

- families:

  rows come in exchangeable pairs (family blocks; the permutation
  exchanges blocks, as in the registered runs).

- reps:

  replicates.

- mode, B:

  the test engine: `"t"` reads the HC errors-in-variables t against a
  normal reference; `"perm"` runs the Freedman-Lane permutation test
  with `B` permutations.

- alpha:

  two-sided level.

- seed:

  Optional integer. An integer makes the draws reproducible and leaves
  the session's random-number state unchanged; `NULL` draws from the
  session's stream and advances it, as
  [`sample()`](https://rdrr.io/r/base/sample.html) does.

- moderator:

  `FALSE` drops W from the model (plain mediation: `M ~ X`, `Y ~ M + X`,
  read `IE`).

- outcome_type:

  `"gaussian"` (default) or `"binary"`. With `"binary"` the outcome is
  drawn in the logistic world of the package's binary gate,
  `logit P(Y = 1) = a0 + b1 M + c1 X + c2 W + b3 MW`, with `a0` solved
  for `prevalence`, and is analyzed as
  `dmsa_modmed(outcome_type = "binary")` analyzes it. `b1`, `b3`, `c1`
  and `c2` are then log-odds per unit; the estimates of `b1` and `b3`
  are risk differences, so their truth row is `NA`; and `rel["Y"]` must
  be 1.

- prevalence:

  the share of events, for `outcome_type = "binary"`.

## Value

a `dmsa_power` object: `$power` (a1, a3, b1, b3, IE, IMM), `$estimates`
(mean corrected estimates against the truth), `$design`.

## Examples

``` r
## moderated mediation through the package estimator, 20 replicates
## (use 500 or more in a power analysis)
dmsa_power_modmed(n = 200, a1 = 0.3, a3 = 0.2, b1 = 0.3, reps = 20)
#> Power for moderated mediation through the package estimator (t mode; 20 reps, n = 200, alpha 0.05)
#>   paths (latent scale): a1 0.30  a3 0.20  b1 0.30  b3 0.00   w_on both   rel X 0.70 M 0.70 W 1.00 Y 1.00
#>   power: a1 0.90   a3 0.65   b1 0.90   b3 0.15   IE 0.80   IMM 0.40
#>   mean estimate / truth: a1 0.272/0.30   a3 0.212/0.20   b1 0.261/0.30   b3 0.024/0.00   guard fired in 0% of reps
```
