# Power for the parent-to-child paired slope at one level of the hierarchy

Closed form for `child_u ~ mother_u + father_u + k covariates` with
latent slopes `beta_mother`, `beta_father`, parents correlated `r_mf`,
every score at reliability `rel` (1 at the probe level). With
`units > 1` the level-local maxT family is bounded by Bonferroni
(`alpha / units`, the conservative side of maxT), giving the power to
NAME the unit within its level.

## Usage

``` r
dmsa_power_transmit(
  n,
  beta_mother,
  beta_father = 0,
  r_mf = 0.2,
  rel = 0.7,
  units = 1L,
  k = 4L,
  alpha = 0.05
)
```

## Arguments

- n:

  triads.

- beta_mother, beta_father:

  latent slopes.

- r_mf:

  parents' correlation.

- rel:

  reliability of the scores.

- units:

  the family size at the level.

- k:

  number of covariates.

- alpha:

  two-sided level.

## Value

a data.frame: one row per parent with the raw and the level-named power.

## Examples

``` r
## 150 triads, maternal slope 0.25, scores at reliability 0.7
dmsa_power_transmit(n = 150, beta_mother = 0.25, rel = 0.7)
#>   parent semi_partial_r power_raw power_named units
#> 1 mother       0.244949 0.5413064   0.5413064     1
#> 2 father       0.000000 0.0500000   0.0500000     1
## the same, naming one of 5 modules (Bonferroni bound of the level's maxT)
dmsa_power_transmit(n = 150, beta_mother = 0.25, rel = 0.7, units = 5)
#>   parent semi_partial_r power_raw power_named units
#> 1 mother       0.244949 0.5413064    0.304253     5
#> 2 father       0.000000 0.0500000    0.010000     5
```
