# Parent-to-child transmission at every level of the hierarchy

Tests whether the parents' methylation in a biological system predicts
the child's methylation in the same system with the SAME UNIT on both
ends at every level: probe, gene, module, system. Per unit the estimand
is the paired slope `child_u ~ mother_u + father_u + covariates` (the
child's structural covariates plus the three arrays' global means),
tested with the engine's HC errors-in-variables pivot on one shared
permutation stream (family-block exchange), corrected by maxT within the
level-local family (all units of the system at that level, as
[`dmsa_levels()`](https://teindor.github.io/dmsa/reference/dmsa_levels.md))
and, across the four levels, by a tree-wide maxT (`p_tree`). Father
beside mother throughout: by the registered rule a father effect of the
mother's size or larger argues against intrauterine transmission
(genotype, household or the paternal germline remain).

## Usage

``` r
dmsa_transmit(
  child,
  parents,
  link = "cID",
  parent_role = "sex",
  roles = c(mother = 2, father = 1),
  systems,
  levels = c("probe", "gene", "module", "system"),
  map = "auto",
  composite_rel = 0.7,
  B = 1999L,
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

- child, parents:

  [`dmsa_contract`](https://teindor.github.io/dmsa/reference/dmsa_contract.md)s
  (or data.frames) of the child frame and the parent frame.

- link:

  the family id column present in both frames.

- parent_role:

  the column of the parent frame that says which parent a row is;
  `roles` maps its values to mother and father.

- roles:

  named vector `c(mother = ..., father = ...)` of `parent_role` values.

- systems:

  system short names (as in `dmsa_sets("alpha")`).

- levels:

  the levels to test.

- map:

  `"auto"` or `"cpgdirection"` (cpgdirection pairs), `"alpha"` (the
  bundled snapshot) or a map.

- composite_rel:

  the fixed reliability of gene and module composites and of a system
  whose ladder ends at the single rung (default .70).

- B:

  permutations of the shared stream.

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

a `dmsa_transmit` object: `$units` (one row per system x level x unit:
mother and father slopes, raw p, maxT p, tree p), `$named`, `$summary`,
`$measurement` (`omega`, of a plain average of the module tones;
`reliability`, of the score that is used), `$design`.

## Examples

``` r
## 40 synthetic families on the probes of the oxytocin and HPA systems of
## the bundled Alpha map; each child carries part of its mother's
## methylation
set.seed(3)
mp <- utils::read.csv(system.file("extdata", "coverage_v4_full.csv",
                                  package = "dmsa"))
pr <- unique(mp$probe[is.finite(mp$best_direction) & mp$system_id %in% 1:2])
nf <- 40
P <- matrix(plogis(rnorm(2 * nf * length(pr), sd = 1.2)), 2 * nf,
            length(pr), dimnames = list(NULL, pr))
par <- data.frame(cID = rep(seq_len(nf), each = 2), sex = rep(c(2, 1), nf),
                  age = rnorm(2 * nf), chip = factor(rep(1:10, each = 8)))
C0 <- matrix(rnorm(nf * length(pr), sd = 1.2), nf, length(pr),
             dimnames = list(NULL, pr))
C <- plogis(C0 + 0.4 * qlogis(P[seq(1, 2 * nf, 2), ]))
chi <- data.frame(cID = seq_len(nf), sex = rbinom(nf, 1, 0.5) + 1,
                  bw = rnorm(nf), chip = factor(rep(1:5, each = 8)))
child <- dmsa_contract(chi, methylation = C, covariates = "bw",
                       sex = "sex", chip = "chip")
parents <- dmsa_contract(par, methylation = P, covariates = "age",
                         sex = "sex", chip = "chip")
## B = 19 keeps the example quick; the default is 1999
tr <- dmsa_transmit(child, parents, link = "cID", parent_role = "sex",
                    roles = c(mother = 2, father = 1), systems = "oxytocin",
                    levels = c("module", "system"), map = "alpha", B = 19)
#> Warning: child: the global mean is taken over 74 methylation columns, and 52 of them (70%) are probes of the systems analyzed here. With a panel this small the global-mean term removes part of the signal itself, and effects come out too small. Pass the whole methylation matrix as `methylation`; if only the panel exists, set global_mean = FALSE and report it.
#> Warning: parents: the global mean is taken over 74 methylation columns, and 52 of them (70%) are probes of the systems analyzed here. With a panel this small the global-mean term removes part of the signal itself, and effects come out too small. Pass the whole methylation matrix as `methylation`; if only the panel exists, set global_mean = FALSE and report it.
tr
#> Parent -> child transmission, full hierarchy (same unit on both ends)
#>   n = 40 triads (40 families)   B = 19   pivot: hc   blocks: family-exchange   maxT within the level-local family; p_tree across levels
#>   map: bundled snapshot (coverage_v4_full); cascade pairs only (620 of 620)
#>   rule (child): tones chip quasi-demeaned, residualised on bw + sex + global mean; equations carry bw + sex + global mean
#>   rule (parents): tones chip quasi-demeaned, residualised on age + sex + global mean; equations carry age + sex + global mean
#>   4 level-local families tested (mother and father separately); no cross-family correction beyond p_tree
#>   measurement:
#>     oxytocin   child    single (omega 0.70); probes 52, genes NA, modules 5
#>     oxytocin   parents  single (omega 0.70); probes 52, genes NA, modules 5
#>   per level:
#>     oxytocin   module  units    5 | mother named 0 (min maxT p 0.100) | father named 0 (min maxT p 0.450) | tree-named 0
#>     oxytocin   system  units    1 | mother named 0 (min maxT p 0.050) | father named 0 (min maxT p 0.900) | tree-named 0
#>   nothing named at any level
```
