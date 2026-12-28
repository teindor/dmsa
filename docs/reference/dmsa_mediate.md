# Latent moderated mediation over DMSA system tones

Tests a moderated-mediation claim in which the predictors, moderator and
mediator are latent SYSTEM TONES, each measured by its module tones as
reflective indicators, and the outcome is an observed variable. The
structural model runs on measurement-error-corrected moments
(structural-after-measurement / Croon family), so the interaction paths
are not attenuated by tone unreliability; inference is
permutation-native (Freedman-Lane per path, joint-significance for
products, Holm over the declared index family).

## Usage

``` r
dmsa_mediate(
  data,
  methylation = NULL,
  map = "auto",
  x,
  m,
  w = NULL,
  outcome,
  covariates = character(),
  measurement = c("tau", "congeneric", "single"),
  min_module_probes = 3L,
  single_rel = 0.7,
  module_weights = c("equal", "sqrt_probes", "probes"),
  measure_covariates = NULL,
  sex = NULL,
  global_mean = TRUE,
  chip = NULL,
  block = NULL,
  perm_blocks = c("none", "chip"),
  model = c("7", "8"),
  map_level = c("full", "confidence"),
  tissue = "blood",
  pairs = c("cascade", "all"),
  B = 1999L,
  boot = 0L,
  alpha_ssc = 0,
  conditional_at = c(-1, 0, 1),
  beta_input = TRUE,
  seed = NULL,
  pivot = c("hc", "homoscedastic"),
  strata = NULL,
  levels = c("system", "module", "gene", "probe"),
  level_role = c("m", "x", "w", "y"),
  units = NULL,
  level_correction = c("boca", "boca_conservative"),
  confirm = NULL,
  outcome_type = c("gaussian", "binary"),
  chip_effect = c("fixed", "random"),
  chip_check = TRUE
)
```

## Arguments

- data:

  data.frame of phenotype rows, or a `dmsa_import` object.

- methylation:

  Optional samples x probes matrix aligned to `data` rows (beta scale by
  default). When `NULL`, probe columns are taken from `data` itself.

- map:

  `"auto"` (default since 0.99.14) or `"cpgdirection"`: cpgdirection
  pair directions (the source is recorded on the output as
  `$map_source`); `"alpha"` forces the bundled Alpha snapshot; a
  [`dmsa_sets()`](https://teindor.github.io/dmsa/reference/dmsa_sets.md)
  cascade or a direction-map data.frame as before.

- x:

  Character vector of predictor system short names (1+).

- m:

  Mediator system short name(s); with several M the call is handed to
  [`dmsa_modmed`](https://teindor.github.io/dmsa/reference/dmsa_modmed.md)
  (parallel mediators).

- w:

  Moderator system short name, or `NULL` for plain mediation.

- outcome:

  Outcome column in `data`.

- covariates:

  Character vector of covariate columns.

- measurement:

  Measurement model for each system's module tones: `"tau"` (essentially
  tau-equivalent - equal loadings, free uniquenesses; the small-sample
  default per Strauss 2026), `"congeneric"` (free loadings; steps down
  to tau on non-convergence or a Heywood bound - bounds are never
  patched to zero), or `"single"` (reliability-corrected single
  indicator, Savalei 2019). Systems with fewer than 3 usable modules
  fall back to `"single"` automatically.

- min_module_probes:

  A module enters as an indicator only with at least this many usable
  aligned probes (default 3).

- single_rel:

  FIXED reliability for any system that lands in single-indicator mode.
  Default `0.70`, the registered choice (Savalei 2019: fixed a-priori
  values outperform same-sample estimates in small samples). `NA`
  estimates it by Spearman-Brown over the mean inter-tone correlation
  instead - which floors at .05 whenever the module tones do not cohere,
  and a reliability of .05 makes the offsets, and every path through
  that tone, unreadable. Since 0.99.17 the fixed value is the default
  for that reason.

- module_weights:

  How module tones combine in the SINGLE-INDICATOR composite: `"equal"`
  (default - standardized tones, equal a priori weight), `"sqrt_probes"`
  or `"probes"` (precision weights by each module's usable probe count).
  Factor rungs always weight modules by lambda/theta (Bartlett);
  probe-level weighting inside each module tone is upstream and always
  on.

- measure_covariates:

  Which covariates are residualized out of the module tones BEFORE the
  measurement stage (the composition pre-adjustment). `NULL` (default)
  uses `covariates`; `character(0)` disables pre-adjustment (composition
  then acts only through the structural covariates); a subset (e.g. the
  cell fractions alone) brackets the under-/over-adjustment trade-off.

- sex:

  the sex column (measurement rule v1.2: residualised from the tones and
  a covariate of every equation). `sex = NULL` with
  `global_mean = FALSE` reproduces the 0.99.13 rule.

- global_mean:

  add the array's global mean M-value the same way as `sex`. When the
  probes of the analyzed systems make up 5% or more of those columns the
  call warns, and the result carries the text as `$global_mean_note`:
  the term then removes part of the signal.

- chip:

  Optional column in `data` naming the array chip. When given, module
  tones take the chip step of `chip_effect` BEFORE the measurement
  stage, and outcome/covariates before the structural stage.

- block:

  Optional column in `data` naming the exchangeability block (the
  family/couple identifier, cID). When given, Freedman-Lane relabels
  WHOLE blocks of equal size (row order preserved inside each block -
  the same relabelling
  [`dmsa_model()`](https://teindor.github.io/dmsa/reference/dmsa_model.md)
  uses), preserving within-family dependence under the null, and the
  bootstrap resamples blocks rather than individuals. Incompatible with
  `perm_blocks = "chip"`.

- perm_blocks:

  `"none"` permutes residuals unrestricted after the chip transform;
  `"chip"` permutes within chip blocks (Winkler et al. 2015). The
  registered simulation gate selects the scheme; both are available so
  the gate can be run.

- model:

  `"7"` (moderation on the a-paths only) or `"8"` (also on the direct
  paths).

- map_level:

  `"full"` or `"confidence"` - which analysed direction-map level
  supplies the probe universe (as in
  [`dmsa_frame()`](https://teindor.github.io/dmsa/reference/dmsa_frame.md));
  module membership joins from the cascade by gene.

- tissue:

  the tissue the cpgdirection map is resolved for.

- pairs:

  `"cascade"` keeps only the selection cascade's CpG x gene assignments
  from the cpgdirection map; `"all"` every pair.

- B:

  Permutations per path.

- boot:

  Bootstrap resamples for percentile CIs; the ENTIRE pipeline
  (measurement models included) is refit in every resample. `0`
  disables.

- alpha_ssc:

  Bogaert-Loh-Rosseel alpha for the small-sample offset correction; `0`
  (default) subtracts the full offset, with the lambda
  (positive-definiteness) shrink always active and reported.

- conditional_at:

  Moderator values (in latent SD units) at which conditional indirect
  effects are reported.

- beta_input:

  `TRUE` when `methylation` holds betas (converted to M-values
  internally).

- seed:

  Optional integer. An integer makes the draws reproducible and leaves
  the session's random-number state unchanged; `NULL` draws from the
  session's stream and advances it, as
  [`sample()`](https://rdrr.io/r/base/sample.html) does.

- pivot:

  Studentisation of the Freedman-Lane statistic: `"hc"` is the
  heteroscedasticity-consistent errors-in-variables sandwich - the
  estimating-equation sandwich of the corrected estimator with the meat
  recomputed per permutation (DiCiccio & Romano 2017; Buonaccorsi 2010);
  `"homoscedastic"` is the sandwich of 0.99.11-0.99.12 and reproduces
  those results exactly. Under a heteroscedastic mediator disturbance
  its interaction test ran at .09-.10; the HC pivot holds .05 at no cost
  under homoscedasticity.

- strata:

  Optional column in `data`: permutation stratum. With `block`,
  equal-size blocks exchange only within a stratum (each block must lie
  inside one stratum); without `block`, residuals permute within
  stratum. The registered use is the after-wave of the before/after
  builds.

- levels, level_role, units, level_correction, confirm:

  The levels at which the opened role is tested, as in
  [`dmsa_modmed`](https://teindor.github.io/dmsa/reference/dmsa_modmed.md):
  system, every module, every gene and every probe (default: all four).
  Everything this function returned before is returned unchanged; the
  levels are added as `$levels`. They are computed by the level
  functions of
  [`dmsa_modmed()`](https://teindor.github.io/dmsa/reference/dmsa_modmed.md)
  under this function's own module tones, so the system row of the table
  carries this function's system estimates (its p there is on the
  permutation streams the units share). `levels = "system"` skips them.
  `confirm` names units that get a bootstrap interval when `boot > 0`;
  the sensitivity battery for a unit is an argument of
  [`dmsa_modmed()`](https://teindor.github.io/dmsa/reference/dmsa_modmed.md),
  and so is the logistic step of a binary outcome, which needs observed
  predictors.

- outcome_type:

  `"gaussian"` (default: a continuous outcome, and every call before
  0.99.38) or `"binary"`. A binary outcome is a logical column, a factor
  with two levels (the second level is the event) or a numeric column of
  0 and 1; anything else is refused. The model is then a linear
  probability model. The estimator and its tests are the same; every
  path into the outcome, every indirect effect and every conditional
  indirect effect is a risk difference, per SD of a latent predictor and
  per unit of an observed one. The result gains `$outcome_type` and
  `$binary`: the event, the counts of events and non-events, the
  prevalence, the share of fitted risks outside 0 to 1 (from the
  least-squares linear probability fit of the outcome on the measured
  columns) and notes. Fewer than 25 events or non-events draw a warning.
  The pivot must be `"hc"`. A bootstrap resample without both classes is
  drawn again and counted (`$ci$redrawn`). A two-valued outcome that is
  not declared is analyzed as continuous, with a message; nothing
  switches by itself. Checked in simulation in a logistic world
  (prevalence .10 to .50, n of 150 to 400, mediator reliability .45 to
  .85; the scripts are in `inst/validation/gate_binary`): the
  permutation tests of the paths into the outcome ran at .03 to .07 for
  a nominal .05 (mean .05), and at a reliability of .70 with 25 or more
  events the corrected indirect effect lay within 5% of its error-free
  estimate.

- chip_effect:

  how the declared `chip` enters the model (0.99.39). `"fixed"`
  (default) centers every column within chip, which is the regression
  with one intercept per chip; `"random"` quasi-demeans each column with
  its own REML variance, the treatment up to 0.99.38, with the numbers
  it gave. When the tones of a system share chip variance, the
  measurement model reads it as common variance: under `"random"` the
  claimed reliability is then too high and the paths are too small, and
  centering removes this (gate of December 2026). Under `"fixed"` each
  standard error counts the chip means, and products are centered within
  chip after they are formed: with observed roles the model is the
  regression with chip dummies and `x * w`. A latent unit and a
  moderator SD are those within chips. Persons alone on a chip are left
  out and counted, a covariate that is constant within chips is dropped
  with a message, and a role that is constant within chips stops the
  call. Where no chip variance is shared, centering costs some power.

- chip_check:

  with a `chip`, also return `$chip$check` (per system: the chip share
  of a tone, the covariance its tones share between chips, and a
  one-sided test of that sharing against Wishart draws) and
  `$chip$beside` (every path and index under the other `chip_effect`).
  Computed last, so nothing else in the result depends on it.

## Value

An object of class `dmsa_mediate`: per-system measurement tables, path
coefficient tables with permutation p per path, indices of moderated
mediation with joint-significance + Holm p, conditional indirect
effects, bootstrap CIs when requested, and the corrected moment
machinery for inspection. In the measurement of a system, `omega` is the
reliability of a plain average of its module tones and `reliability`
that of the weighted score the model uses (see
[`dmsa_modmed`](https://teindor.github.io/dmsa/reference/dmsa_modmed.md)).

## Examples

``` r
## 120 synthetic rows on the probes of three systems of the bundled Alpha
## map: HPA (X), kynurenine (M) and oxytocin (W); 60 families of two
set.seed(11)
mp <- utils::read.csv(system.file("extdata", "coverage_v4_full.csv",
                                  package = "dmsa"))
pr <- unique(mp$probe[is.finite(mp$best_direction) &
                        mp$system_id %in% c(1, 2, 15)])
n <- 120
B <- matrix(plogis(rnorm(n * length(pr), sd = 1.2)), n, length(pr),
            dimnames = list(NULL, pr))
dat <- data.frame(EPDS = rnorm(n), age = rnorm(n),
                  chip = factor(rep(1:15, each = 8)),
                  fam = factor(rep(1:60, each = 2)))
## B = 19 keeps the example quick; use 1999 or more in an analysis
fit <- dmsa_mediate(dat, methylation = B, map = "alpha", x = "hpa",
                    m = "kynurenine", w = "oxytocin", outcome = "EPDS",
                    covariates = "age", chip = "chip", block = "fam",
                    B = 19, seed = 1)
#> Warning: the global mean is taken over 90 methylation columns, and 90 of them (100%) are probes of the systems analyzed here. With a panel this small the global-mean term removes part of the signal itself, and effects come out too small. Pass the whole methylation matrix as `methylation`; if only the panel exists, set global_mean = FALSE and report it.
fit
#> Latent DMSA moderated mediation (Hayes model 7)
#>   n = 120   B = 19 permutations   blocks: family-exchange   pivot: hc
#>   rule: tones residualised on age + global mean; equations carry age + global mean
#>   map:  bundled snapshot (coverage_v4_full)
#>   note: the global mean is taken over 90 methylation columns, and 90 of them (100%) are probes of the systems analyzed here. With a panel this small the global-mean term removes part of the signal itself, and effects come out too small. Pass the whole methylation matrix as `methylation`; if only the panel exists, set global_mean = FALSE and report it.
#>   chip: fixed: every column centered within chip (15 chips); t rescaled for the 14 chip means
#>     hpa            chip share of a tone 0.006; shared by its tones +0.025 (p = 0.2475)
#>     kynurenine     chip share of a tone 0.046; shared by its tones +0.025 (p = 0.2940)
#>     oxytocin       chip share of a tone 0.010; shared by its tones -0.006 (p = 0.6765)
#>     with chip_effect = "random" (B = 19): IMM[hpa] -0.0255 (p 0.7500)
#>   measurement (per system):
#>     hpa          2 modules  model single     omega 0.70  [stepped]
#>     kynurenine   2 modules  model single     omega 0.70  [stepped]
#>     oxytocin     5 modules  model single     omega 0.70  [stepped]
#>   collinearity M_model  max VIF 1.4 (hpa)  condition no. 1.9
#>   collinearity Y_model  max VIF 1.3 (hpa)  condition no. 1.7
#>   structural paths (Freedman-Lane p):
#>     a[hpa]           b = +0.331 (SE 0.185)  p = 0.2000
#>     a[oxytocin]      b = +0.178 (SE 0.157)  p = 0.4500
#>     a[hpa:oxytocin]  b = +0.119 (SE 0.185)  p = 0.5500
#>     b[kynurenine]    b = -0.063 (SE 0.124)  p = 0.8000
#>     c'[hpa]          b = +0.283 (SE 0.159)  p = 0.1500
#>     c'[oxytocin]     b = +0.070 (SE 0.154)  p = 0.7000
#>   indices (joint significance, Holm over the family):
#>     IMM[hpa]         est = -0.0075  p_js = 0.8000  p_holm = 0.8000
#>   levels of kynurenine (role m; 1 system, 5 modules, 7 genes, 16 probes; B = 19):
#>     IE   module named at .05 within the level: 0 of 5; best Aryl hydrocarbon receptor signalling (est +0.0102, p 0.6500, level p 1.0000, tree p 1.0000)
#>     IE   gene   named at .05 within the level: 0 of 7; best AHR (est +0.0102, p 0.6500, level p 1.0000, tree p 1.0000)
#>     IE   probe  named at .05 within the level: 0 of 16; best cg01399658 (QPRT) (est +0.0790, p 0.3500, level p 0.4500, tree p 0.5000)
#>     IMM  module named at .05 within the level: 0 of 5; best Aryl hydrocarbon receptor signalling (est -0.0262, p 0.6500, level p 0.9500, tree p 1.0000)
#>     IMM  gene   named at .05 within the level: 0 of 7; best AHR (est -0.0262, p 0.6500, level p 0.9000, tree p 1.0000)
#>     IMM  probe  named at .05 within the level: 0 of 16; best cg19089328 (NADSYN1) (est -0.0263, p 0.4000, level p 0.9500, tree p 0.9500)
#>     correction: permutation maximum of Boca et al. (2014); the full table is in $levels
#>     the system is measured from 2 module tone(s) built from probes (the registered rule); the module level tests 5 module(s), each measured from its gene tones
```
