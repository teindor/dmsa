# Sample size for a target power of the moderated-mediation index (or any estimand)

Bisection on `n` over
[`dmsa_power_modmed`](https://teindor.github.io/dmsa/reference/dmsa_power_modmed.md)
in the fast mode.

## Usage

``` r
dmsa_n_modmed(
  target = "IMM",
  power = 0.8,
  n_range = c(60, 2000),
  reps = 300L,
  ...
)
```

## Arguments

- target:

  which estimand: `"IMM"`, `"IE"`, `"a1"`, `"a3"`, `"b1"`, `"b3"`.

- power:

  target power.

- n_range:

  the search bracket for `n`.

- reps:

  replicates per evaluation.

- ...:

  further arguments to
  [`dmsa_power_modmed`](https://teindor.github.io/dmsa/reference/dmsa_power_modmed.md)
  (paths, reliabilities, `w_on`, `outcome_type` with `prevalence`, ...).

## Value

the smallest n on a grid of 10 reaching `power` (with the power found).

## Examples

``` r
## the smallest n (grid of 10) for 80% power of the indirect effect
dmsa_n_modmed(target = "IE", power = 0.80, n_range = c(100, 800),
              reps = 30, a1 = 0.3, b1 = 0.3)
#>     n power 
#> 220.0   0.9 
```
