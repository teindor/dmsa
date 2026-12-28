# Power and sample size for a single (partial) slope between error-prone scores

Two-sided test of a latent (true-score) correlation `r` between two
scores of reliabilities `rel_x`, `rel_y`, with `k` other predictors in
the equation (they cost degrees of freedom); Fisher-z approximation on
the attenuated correlation `r * sqrt(rel_x * rel_y)`.

## Usage

``` r
dmsa_power_slope(r, n, rel_x = 1, rel_y = 1, k = 0, alpha = 0.05)

dmsa_n_slope(r, power = 0.8, rel_x = 1, rel_y = 1, k = 0, alpha = 0.05)
```

## Arguments

- r:

  latent correlation (or semi-partial correlation) to detect.

- n:

  sample size.

- rel_x, rel_y:

  reliabilities (1 = observed without error).

- k:

  number of other predictors in the equation.

- alpha:

  two-sided level.

- power:

  target power for `dmsa_n_slope`.

## Value

power (a probability), or the n reaching `power`.

## Examples

``` r
## a latent slope of 0.2, n = 300, the tone at reliability 0.7
dmsa_power_slope(r = 0.2, n = 300, rel_x = 0.7)
#> [1] 0.829239
## the n reaching 80% power for the same slope
dmsa_n_slope(r = 0.2, power = 0.80, rel_x = 0.7)
#> [1] 279
```
