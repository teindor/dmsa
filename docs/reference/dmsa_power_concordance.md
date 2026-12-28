# Power for dyadic concordance at one level, its outcome surface and its exposure form

`dmsa_power_concordance`: within-couple correlation `r_couple` of scores
at reliability `rel` against the re-pairing null, per unit, and the
power to name a unit within a level of `units` (Bonferroni bound of
maxT). `dmsa_power_exposure`: the slope change gamma3 read as the
difference of two within-couple correlations (`r0` unexposed, `r1`
exposed, proportion `p1`), Fisher z. `dmsa_power_surface`: simulation of
the corrected dyadic surface (curvature `a4` along the incongruence
line, partner scores at reliability `rel`, couple correlation
`r_couple`) through the MATH 1.6 offsets with the conditioning guard,
the HC contrast statistic against a normal reference; also the guard
rate and the median ratio of the corrected curvature to the truth.

## Usage

``` r
dmsa_power_concordance(
  n_couples,
  r_couple,
  rel = 0.7,
  units = 1L,
  alpha = 0.05
)

dmsa_power_exposure(n_couples, r0, r1, p1 = 0.5, rel = 0.7, alpha = 0.05)

dmsa_power_surface(
  n,
  a4,
  r_couple = 0.1,
  rel = 0.7,
  b1 = 0.2,
  b2 = 0.1,
  reps = 500L,
  alpha = 0.05,
  seed = 2L,
  mode = c("perm", "t"),
  B = 199L
)
```

## Arguments

- n_couples:

  couples.

- r_couple:

  latent within-couple correlation.

- rel:

  reliability of the scores.

- units:

  family size at the level.

- alpha:

  two-sided level.

- r0, r1:

  within-couple correlations without / with the exposure.

- p1:

  proportion exposed.

- n:

  actor rows of the surface.

- a4:

  latent curvature along the incongruence line.

- b1, b2:

  actor and partner linear effects.

- reps:

  replicates.

- seed:

  Optional integer. An integer makes the draws reproducible and leaves
  the session's random-number state unchanged; `NULL` draws from the
  session's stream and advances it, as
  [`sample()`](https://rdrr.io/r/base/sample.html) does.

- mode, B:

  `"perm"` (default) runs the Freedman-Lane contrast test with `B`
  permutations; the HC contrast statistic against a normal reference
  (`"t"`) is conservative for the corrected surface.

## Value

`dmsa_power_concordance` / `dmsa_power_exposure`: named numeric (power,
and the n for .80); `dmsa_power_surface`: named numeric (power,
guard_rate, median_a4_ratio).

## Examples

``` r
## within-couple correlation 0.2, 150 couples, reliability 0.7
dmsa_power_concordance(n_couples = 150, r_couple = 0.2)
#>   power_raw power_named    n_for_80 
#>   0.4009006   0.4009006 399.0000000 
## an exposure moving it from 0.1 to 0.3, half the couples exposed
dmsa_power_exposure(n_couples = 150, r0 = 0.1, r1 = 0.3)
#>        power     n_for_80 
#>    0.1377265 1542.0000000 
## the corrected dyadic surface by simulation (20 replicates: quick)
dmsa_power_surface(n = 150, a4 = 0.3, reps = 20, mode = "t")
#>           power      guard_rate median_a4_ratio         reps_ok 
#>       0.0000000       0.0500000       0.9737706      20.0000000 
```
