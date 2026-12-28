# Three complementary lenses on the same family

Three complementary lenses on the same family

## Usage

``` r
dmsa_triangulate(
  M,
  data,
  rhs,
  term,
  units,
  alignment,
  block = NULL,
  id = NULL,
  B = 1999,
  winsor = 3,
  method = c("expected", "fixed"),
  correction = c("maxT", "minP"),
  weighting = c("combined", "reliability", "flat"),
  w_floor = 1.5,
  seed = NULL,
  ri_group = NULL,
  null = c("exchange", "signflip"),
  rel_data = NULL,
  nuisance = NULL,
  ri_incidence = NULL,
  flip = NULL
)
```

## Arguments

- M:

  Numeric matrix, samples x probes, methylation on the analysis scale
  (probes are the responses).

- data:

  data.frame of predictors, rows aligned to `M`.

- rhs:

  Right-hand-side terms, e.g. `c("anx","avo","sex_c","chip_f")` or with
  an interaction `c("anx*ace", ...)`.

- term:

  Design column to test, as `model.matrix` names it.

- units:

  Character vector, one entry per column of `M`, naming the unit that
  column belongs to (typically the gene).

- alignment:

  [`dmsa_align()`](https://teindor.github.io/dmsa/reference/dmsa_align.md)
  result covering `M`'s columns.

- block:

  Permutation blocks: a column name of `data` (or several, combined by
  interaction), or a vector of labels, one per row. Rows in the same
  block travel together under permutation.

- id:

  Optional participant identifier - a column name or per-row vector.
  Purely a safety declaration: if any participant contributes more than
  one row, `block` must keep those rows together, and this stops the
  analysis when it would not.

- B:

  Permutations.

- winsor:

  MADs for winsorisation; `NULL` to disable.

- method:

  Pooling method for
  [`dmsa_test()`](https://teindor.github.io/dmsa/reference/dmsa_test.md).

- correction:

  `"maxT"` (default; keeps the information advantage of a unit with many
  concordant probes) or `"minP"`.

- weighting:

  Character. Probe weighting engine within a unit: `"combined"`
  (default) fuses the flat and reliability statistics on one shared
  permutation stream, `"flat"` weights every usable aligned probe
  equally, `"reliability"` weights each probe by its item-rest
  correlation with the rest of its unit. Weights are computed from
  methylation alone, so the permutation null is unaffected.

- w_floor:

  Numeric. Lower bound applied to reliability weights before
  normalisation, so a single poorly behaved probe cannot be driven to
  zero influence. Ignored when `weighting = "flat"`.

- seed:

  Optional integer. An integer makes the draws reproducible and leaves
  the session's random-number state unchanged; `NULL` draws from the
  session's stream and advances it, as
  [`sample()`](https://rdrr.io/r/base/sample.html) does.

- ri_group:

  Optional grouping factor for a one-way random intercept, one entry per
  row of `M` (typically the chip). When supplied with more than one
  level, the aligned response and every design column are quasi-demeaned
  by a REML-estimated shrinkage factor before any permutation - the GLS
  solution for `(1 | group)`, at a fraction of the cost of a mixed fit
  per probe. `NULL` (default) leaves the design untouched. The transform
  is applied identically under permutation, so it moves power, not
  type-I error.

- null:

  `"exchange"` (default) exchanges whole blocks of equal size under the
  reduced model (Freedman-Lane). `"signflip"` tests a mean: `term` is
  `"(Intercept)"` or a constant design column standing for it, and the
  responses are left uncentred. Each draw gives each block one random
  sign and flips, with it, the block's responses, the design columns
  named in `flip` and the `nuisance` values, then refits the whole
  model; standard errors are HC3. This is the randomization a swap of
  each block's two times performs, so the null is exact under it
  (Decision 61). Used by the two-time change frame.

- rel_data:

  Optional matrix with the columns of `M` on other rows (the change
  frame passes the two times stacked); the reliability weights are then
  measured on it and frozen across draws.

- nuisance:

  Optional matrix with the rows and columns of `M`: a nuisance regressor
  of each column's own (the change frame passes each CpG's first-time
  value). Each column's model is then the shared design plus its own
  nuisance column; the composite lens adds the unit's aligned score of
  the nuisance; the null keeps each column's own reduced model and moves
  the residuals by one shared rearrangement (Freedman-Lane with
  test-specific regressors, Winkler et al. 2014). Not with `ri_group`.

- ri_incidence:

  Optional row-by-group incidence matrix (entries such as +1 and -1) for
  random intercepts that enter a row through several groups: \\V = I +
  \gamma AA'\\. The change frame passes each person's chips (+1 second
  time, -1 first time). \\\gamma\\ by REML pooled over the family's
  directed columns, then the GLS transform before any draw. Not with
  `ri_group`.

- flip:

  Optional names of `rhs` variables that change sign with the tested
  mean when a block's two times are swapped (the change frame passes the
  covariates entered as their change, and a role frame every covariate,
  since each is a partner difference). Only with `null = "signflip"`.
  They are scaled but not centred, so the tested mean is the change at
  no change in them; the other covariates are centred and stay fixed
  under the draws.

## Value

data.frame, one row per unit: the raw and family-adjusted p under each
lens, the ACAT omnibus, the direction, and how many probes agreed.
`p_union_exact` is the second-level Westfall-Young minP calibration of
the any-lens rule: an EXACT family-wise p for the claim "some lens
carries this unit", computed by ranking the unit's smallest per-lens
family-adjusted p against the null distribution of the family-wide best
adjusted p (one value per permutation draw, min over units and lenses;
returned as `attr(., "union_null_min")`). It adapts to the measured lens
dependence - perfectly correlated lenses cost nothing extra, independent
ones the full threefold - and `mean(union_null_min < alpha)` is the
realized family-wise error of naming at the per-lens adjusted-p
threshold `alpha`. References: Westfall & Young (1993); Ge, Dudoit &
Speed (2003). `p_omnibus_adj` family-corrects the ACAT omnibus the same
way (permutation minP over each draw's per-unit omnibus,
`attr(., "omnibus_null_min")`): an exact family-wise p that defends
against BOTH multiplicities - the cross-lens combination is absorbed by
ACAT (Liu & Xie 2020), the cross-unit search by the calibration - and is
most powerful when all three lenses agree. `q_unit` is the
Benjamini-Hochberg q-value of `p_unit` within the family, and
`q_unit_dep` its dependence-calibrated version: the share of permutation
draws in which BH, run at the level needed to name this unit, would have
named something in a family without signal (`attr(., "unit_null_qmin")`
holds each draw's smallest BH-adjusted p). Naming at `q_unit_dep <= fdr`
is the package's naming rule; it fires in a fraction `fdr` of null
families under the family's measured lens and unit dependence.
References: Benjamini & Hochberg (1995); Yekutieli & Benjamini (1999).
`attr(., "probe_fits")` is the per-probe fit the lenses were built from
(`column`, `b`, `se` of each standardised, covariate-adjusted,
random-intercept-transformed probe on the tested term; its own
attributes carry the residual df and the RI gamma), so a figure can draw
exactly the numbers the test used.

## Examples

``` r
set.seed(1)
n <- 100
## half the probes raise expression when methylated, half lower it: on the
## methylation scale they cancel, on the expression scale they agree
d <- rep(c(1, -1), each = 3)
f <- rnorm(n)
M <- sapply(d, function(dj) dj * .6 * f + sqrt(1 - .6^2) * rnorm(n))
colnames(M) <- paste0("cg", 1:6)
dat <- data.frame(y = .5 * f + rnorm(n), cv = rnorm(n))
al <- dmsa_align(data.frame(cpg = colnames(M), d = d,
                            p_plus = ifelse(d > 0, .9, .1)),
                 genes = rep("OXTR", 6), level = "gene")

res <- dmsa_triangulate(M, dat, rhs = c("y", "cv"), term = "y",
                        units = rep("OXTR", 6), alignment = al, B = 99, seed = 1)
res[, c("unit", "n_probes", "concordance", "direction", "p_omnibus")]
#>   unit n_probes concordance direction p_omnibus
#> 1 OXTR        6           1         1      0.01
```
