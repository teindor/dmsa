# Local false discovery rate by central matching

Efron-style two-group model on z-values: the null centre and scale are
fitted on an iteratively trimmed core (robust to a minority signal
slab), `pi0` is the observed mass inside the window that holds 50 the
fitted null, and the alternative is a wider normal. Returns one local
fdr per unit.

## Usage

``` r
dmsa_lfdr(z, prior_odds_multiplier = 1, min_n = 50L)
```

## Arguments

- z:

  numeric vector of unit-level z statistics (null approximately standard
  normal after calibration).

- prior_odds_multiplier:

  Multiplies the estimated `pi1`, bounded to `[0.01, 0.9]`. Values above
  1 encode evidence inherited from a parent.

- min_n:

  Below this many units the estimate is not attempted and `NULL` is
  returned, signalling the caller to fall back to a frequentist rule.

## Value

numeric vector of local fdr values, or NULL if not estimable.

## Details

Assumptions, stated plainly (calibrated by simulation, 2026-08-29):
signal must be a MINORITY of units - power is good to roughly a third
signal and collapses conservatively (toward selecting nothing) beyond
that; weak signal (\|z\| ~ 2) is largely invisible to the EB arm (also
conservative); and the null must be approximately GAUSSIAN. A null with
both tails significantly heavier than the fitted Gaussian - kurtosis,
which the two-group model would misread as signal - is detected by a
two-radius symmetric-tail-excess guard and the function returns `NULL`
with a warning, the callers' documented fall-back to the frequentist
rule. The guard keys on BOTH tails being in excess, so one-sided signal
does not trip it (~3 symmetric two-sided signal DOES trip it and is
handled by the frequentist arm instead - a conservative, never a silent,
outcome. Residual risk: with only a few hundred units a heavy-tailed
null is detected in about two runs of three; below that scale prefer the
frequentist engine.

## Examples

``` r
set.seed(1)
## 300 null genes and 30 carrying a real aligned effect
z <- c(rnorm(300), rnorm(30, mean = 4))
lfdr <- dmsa_lfdr(z)
round(quantile(lfdr, c(0, .5, 1)), 3)
#>    0%   50%  100% 
#> 0.000 0.993 0.995 
mean(lfdr[301:330]) < mean(lfdr[1:300])
#> [1] TRUE
## too few units to fit the two-group model: NULL asks the caller to
## fall back to a frequentist rule rather than guess
is.null(dmsa_lfdr(rnorm(10)))
#> [1] TRUE
```
