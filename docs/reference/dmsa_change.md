# Two-wave change-score DMSA on a common longitudinal scale

Builds aligned scores for both waves using one stacked-wave transform,
then tests either outcome ~ Delta-S \* exposure or Delta-S ~ exposure.
For fixed two-person roles such as mother/father, use `paired = TRUE`;
the method then tests focal-minus-reference change across independent
pairs with an HC3 studentised Rademacher wild bootstrap and maxT across
units.

## Usage

``` r
dmsa_change(
  M_before,
  M_after,
  data,
  outcome = NULL,
  exposure,
  mod2 = NULL,
  units,
  alignment,
  covariates = NULL,
  baseline = FALSE,
  role = c("predictor", "outcome"),
  block = NULL,
  paired = FALSE,
  pair_focal = NULL,
  winsor = 3,
  B = 1999,
  correction = c("maxT", "minP"),
  weighting = NULL,
  w_floor = 1.5,
  seed = 1
)
```

## Arguments

- M_before, M_after:

  numeric matrices, same probes in the same order (rows = the same
  people in the same order).

- data:

  data.frame with outcome, exposure, moderators and covariates.

- outcome:

  outcome column (role = "predictor").

- exposure:

  exposure/moderator column. With `paired = TRUE`, this is the two-level
  within-pair role variable.

- mod2:

  optional second moderator. Not currently available in paired mode.

- units:

  unit label per probe column (genes, modules, or one system).

- alignment:

  alignment as in
  [`dmsa_triangulate`](https://teindor.github.io/dmsa/reference/dmsa_triangulate.md).

- covariates:

  optional change-scale nuisance covariates. Adjusting for Delta-cell
  composition estimates composition-adjusted, not total bulk, change and
  should be a scientific choice rather than an automatic default.

- baseline:

  include the before-wave aligned score. Default FALSE because this
  changes the estimand to baseline-adjusted/residualised change.

- role:

  "predictor": outcome ~ dS \* E (\* mod2) + covariates; "outcome": dS ~
  E (\* mod2) + covariates.

- block:

  exchangeability block. With `paired = TRUE`, identifies the pair and
  must contain exactly two rows per block.

- paired:

  logical. Use pair-level focal-minus-reference inference instead of
  whole-block Freedman-Lane permutation.

- pair_focal:

  explicit focal exposure level in paired mode (e.g. 1 for mother when
  exposure is a 0/1 mother indicator).

- winsor:

  MADs for winsorisation on the STACKED two-wave matrix; NULL disables.
  The same cut points are therefore applied to both waves.

- B, correction, seed:

  permutation/bootstrap controls; correction applies across the units of
  the tested family. `seed`: an integer makes the draws reproducible and
  leaves the session's random-number state unchanged; `NULL` draws from
  the session's stream and advances it.

- weighting:

  Probe weighting engine. NULL chooses "combined" when methylation
  change is a predictor and "flat" when methylation change is the
  outcome. Outcome-side reliability weighting is currently refused until
  dedicated null-calibration simulations support it.

- w_floor:

  lower bound for reliability weighting; ignored for flat.

## Value

data.frame of class "dmsa_change": unit, n, n_probes, b, t, p, p_adj;
attributes describe the estimand and inference mode.

## Examples

``` r
set.seed(5)
n <- 80; g <- rep(c("g1", "g2"), each = 4); P <- length(g)
d <- rep(c(1, -1), length.out = P); E <- rnorm(n); y <- rnorm(n)
M0 <- matrix(rnorm(n * P), n); M1 <- 0.6 * M0 + matrix(rnorm(n * P), n) * .8
M1[, g == "g1"] <- M1[, g == "g1"] + outer(0.5 * y * E, d[g == "g1"])
al <- dmsa_align(data.frame(cpg = paste0("cg", 1:P), d = d,
                            p_plus = ifelse(d > 0, 0.9, 0.1)), genes = g)
dat <- data.frame(y = y, E = E, cv = rnorm(n))
dmsa_change(M0, M1, dat, outcome = "y", exposure = "E", units = g,
            alignment = al, covariates = "cv", B = 99, seed = 1)
#> DMSA change-score test - dS x E (two-wave change on common scale) 
#>   scale: probe and score transforms estimated once on stacked before+after waves 
#>   inference: Freedman-Lane residual permutation (approximate unless null exchangeability is exact) 
#>   baseline adjustment: NO 
#>   family of 2 unit(s), maxT across the family
#>   g1                           n   80  probes   4  b +0.518  t +7.34  p 0.0100  adj 0.0200  *
#>   g2                           n   80  probes   4  b -0.213  t -1.68  p 0.0800  adj 0.1500
```
