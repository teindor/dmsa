# Dyadic concordance at every level of the hierarchy, and what it predicts

Step 0: for every unit of every level, the within-couple correlation of
the two partners' scores against pseudo-couples re-paired WITHIN `batch`
(the processing plate); the re-pairing is the permutation stream, so
maxT within the level-local family and the tree-wide `p_tree` come from
the same draws. `batch` has no default: when the partners of a couple
share a processing batch, a null that ignores it names batch as
concordance (in Project Alpha an apparent oxytocin "tone concordance"
was the processing plate). Pass `batch = FALSE` to declare that no batch
is shared.

## Usage

``` r
dmsa_concordance(
  data,
  couple = "cID",
  partner_by = "sex",
  roles = c(woman = 2, man = 1),
  systems,
  levels = c("probe", "gene", "module", "system"),
  batch = NULL,
  outcome = NULL,
  exposure = NULL,
  exposed = names(roles)[1],
  map = "auto",
  composite_rel = 0.7,
  B = 1999L,
  NP = 2000L,
  seed = 1L,
  min_module_probes = 3L,
  module_weights = c("equal", "sqrt_probes", "probes"),
  module_score = c("majority", "aligned"),
  anchor = NULL,
  map_level = c("full", "confidence"),
  pairs = c("cascade", "all")
)
```

## Arguments

- data:

  a
  [`dmsa_contract`](https://teindor.github.io/dmsa/reference/dmsa_contract.md)
  (or data.frame) of the frame.

- couple:

  the couple id column.

- partner_by:

  the column that distinguishes the two partners.

- roles:

  named vector `c(a = ..., b = ...)` of the `partner_by` values (named
  as you like: `c(woman = 2, man = 1)`).

- systems:

  system short names (as in `dmsa_sets("alpha")`).

- levels:

  the levels to test.

- batch:

  the processing-batch column shared within a couple, or `FALSE`.

- outcome:

  an outcome column (of the actor rows).

- exposure:

  a 0/1 exposure column.

- exposed:

  the role (a name of `roles`) the exposure belongs to.

- map:

  `"auto"` or `"cpgdirection"` (cpgdirection pairs), `"alpha"` (the
  bundled snapshot) or a map.

- composite_rel:

  the fixed reliability of gene and module composites and of a system
  whose ladder ends at the single rung (default .70).

- B:

  permutations of the surface and exposure tests.

- NP:

  re-pairings of step 0.

- seed:

  Optional integer. An integer makes the draws reproducible and leaves
  the session's random-number state unchanged; `NULL` draws from the
  session's stream and advances it, as
  [`sample()`](https://rdrr.io/r/base/sample.html) does.

- min_module_probes, module_weights, module_score, anchor:

  the module tone builder (`module_score = "majority"`, the default,
  scores the module's majority-direction probes; `"aligned"` is the
  direction-weighted expected score).

- map_level:

  `"full"` or `"confidence"`.

- pairs:

  `"cascade"` keeps only the CpG x gene assignments of the selection
  cascade (the curated membership; a probe pairing with a second
  reference gene is not counted twice); `"all"` keeps every usable pair
  as
  [`dmsa_frame()`](https://teindor.github.io/dmsa/reference/dmsa_frame.md)
  does.

## Value

a `dmsa_concordance` object: `$step0`, `$surface`, `$exposure` (each one
row per system x level x unit), `$summary`, `$measurement` (`omega`, of
a plain average of the module tones; `reliability`, of the score that is
used), `$design`.

## Details

With `outcome`: per unit at every level, the dyadic response surface on
stacked actor-partner rows (actor, partner, actor^2, actor x partner,
partner^2 + covariates) and the incongruence-line contrast
`a4 = b3 - b4 + b5` by Freedman-Lane with the HC contrast pivot; the
probe level is observed, gene / module / system carry the measurement
offsets (MATH 1.6) with the uncorrected surface beside them. With
`exposure` (a 0/1 column of the partner named by `exposed`): the slope
change `gamma3` of the exposed partner's unit on the other partner's
unit (MATH 7.3) per unit at every level, the exposure never permuted.

## Examples

``` r
## 40 synthetic couples on the probes of the oxytocin and HPA systems of
## the bundled Alpha map, run on three plates; partners are re-paired
## within plate for the null
set.seed(3)
mp <- utils::read.csv(system.file("extdata", "coverage_v4_full.csv",
                                  package = "dmsa"))
pr <- unique(mp$probe[is.finite(mp$best_direction) & mp$system_id %in% 1:2])
nc <- 40
P <- matrix(plogis(rnorm(2 * nc * length(pr), sd = 1.2)), 2 * nc,
            length(pr), dimnames = list(NULL, pr))
par <- data.frame(cID = rep(seq_len(nc), each = 2), sex = rep(c(2, 1), nc),
                  age = rnorm(2 * nc), chip = factor(rep(1:10, each = 8)),
                  plate = factor(rep(rep(1:3, length.out = nc), each = 2)))
couples <- dmsa_contract(par, methylation = P, covariates = "age",
                         sex = "sex", chip = "chip")
## B and NP = 19 keep the example quick; the defaults are 1999 and 2000
cc <- dmsa_concordance(couples, couple = "cID", partner_by = "sex",
                       roles = c(woman = 2, man = 1), systems = "oxytocin",
                       levels = c("module", "system"), batch = "plate",
                       map = "alpha", B = 19, NP = 19)
#> Warning: the global mean is taken over 74 methylation columns, and 52 of them (70%) are probes of the systems analyzed here. With a panel this small the global-mean term removes part of the signal itself, and effects come out too small. Pass the whole methylation matrix as `methylation`; if only the panel exists, set global_mean = FALSE and report it.
cc
#> Dyadic concordance, full hierarchy (same unit in both partners)
#>   40 couples   NP = 19 re-pairings within plate (3 batches)   maxT within the level-local family; p_tree across levels
#>   map: bundled snapshot (coverage_v4_full); cascade pairs only (620 of 620)
#>   rule: tones chip quasi-demeaned, residualised on age + sex + global mean; equations carry age + sex + global mean
#>   measurement:
#>     oxytocin    single (omega 0.70); probes 52, genes NA, modules 5
#>   step 0 (2 level-local families):
#>     oxytocin    module  units    5 | max r 0.404 (null 0.041) | named 0 (min maxT p 0.100) | tree-named 0
#>     oxytocin    system  units    1 | max r 0.094 (null 0.071) | named 0 (min maxT p 0.600) | tree-named 0
#>   step 0: nothing named at any level
```
