# General moderated mediation over observed and latent roles

The general form of
[`dmsa_mediate`](https://teindor.github.io/dmsa/reference/dmsa_mediate.md):
each of the predictor(s) `x`, the mediator(s) `m`, the moderator `w` and
the outcome `y` is EITHER a methylation system (measured as a latent
tone by the ladder, or as a fixed-reliability composite) OR a column of
`data` (observed, or a fixed-reliability questionnaire composite). The
moderator can act on the a-path (Hayes model 7), the b-path (model 14)
or both (model 58, dual stage), with an optional direct-effect
moderation (models 8 / 15 / 59). `x` and `m` may be vectors: several
predictors and several PARALLEL mediators (one M-model per mediator, one
Y-model), every X_i -\> M_j -\> Y product tested by joint significance
with Holm over the products, and - with two or more latent mediators -
the connected measurement of the mediators (MATH 1.7, `theta_mm`).
Estimation is the corrected-moments (SAM / Croon) engine of
`dmsa_mediate`: latent products and, with `quadratic = TRUE`, squares
receive their fourth-moment offsets; inference is Freedman-Lane per path
with the errors-in-variables sandwich pivot and family-block exchange;
the dual-stage moderation is tested by the Holm union over the
joint-significance p of the three products. With every role a system,
`w_on = "a"` and `quadratic = FALSE` the numbers are exactly those of
`dmsa_mediate(model = "7")`.

## Usage

``` r
dmsa_modmed(
  data,
  methylation = NULL,
  map = "auto",
  x,
  m,
  w = NULL,
  y,
  roles = NULL,
  composite_rel = 0.7,
  w_on = c("both", "a", "b"),
  direct_moderation = FALSE,
  quadratic = FALSE,
  covariates = character(),
  measurement = c("congeneric", "tau", "single"),
  min_module_probes = 3L,
  single_rel = 0.7,
  module_weights = c("equal", "sqrt_probes", "probes"),
  measure_covariates = NULL,
  sex = NULL,
  global_mean = TRUE,
  chip = NULL,
  block = NULL,
  perm_blocks = c("none", "chip"),
  map_level = c("full", "confidence"),
  tissue = "blood",
  module_score = c("majority", "aligned"),
  anchor = NULL,
  pairs = c("cascade", "all"),
  B = 1999L,
  boot = 0L,
  boot_rung = c("fixed", "ladder"),
  alpha_ssc = 0,
  conditional_at = c(-1, 0, 1),
  beta_input = TRUE,
  seed = NULL,
  pivot = c("hc", "homoscedastic"),
  strata = NULL,
  theta_mm = c("auto", "none"),
  sensitivities = NULL,
  B_sens = 1999L,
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

  `"auto"` (default) or `"cpgdirection"`: cpgdirection pair directions
  (the source is recorded on the output); `"alpha"` forces the bundled
  Alpha snapshot; a data.frame is a user map.

- x, m, w, y:

  Character: a system short name (see
  [`dmsa_systems()`](https://teindor.github.io/dmsa/reference/dmsa_systems.md))
  or a column of `data`. `x` and `m` may be vectors; `w = NULL` is plain
  mediation.

- roles:

  Optional named character vector over `c("x","m","w","y")` with values
  `"latent"` (a system measured by the ladder; the default for systems),
  `"composite"` (a system as a single-indicator composite, or a column,
  at the fixed reliability `composite_rel`), or `"observed"` (a column
  treated as error-free; the default for columns). A role applies to
  every variable of that letter.

- composite_rel:

  Reliability for `"composite"` roles: a single value or a vector named
  by role (`x`, `m`, ...). The registered choice for a methylation
  composite is .70.

- w_on:

  Where the moderator acts: `"a"` (first stage), `"b"` (second stage) or
  `"both"` (dual stage).

- direct_moderation:

  Add `x:w` to the Y-model (models 8/15/59).

- quadratic:

  Add `x^2`, `w^2` to the M-model and `m^2`, `x^2`, `w^2` to the
  Y-model, with their offsets. Gate v3: an omitted curvilinear main
  effect of the size of the paths produces a spurious interaction 55% of
  the time; with the squares the level is nominal. An interaction claim
  should survive this.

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

  the sex column (rule v1.2).

- global_mean:

  add the global mean M-value (over the `methylation` matrix, or over
  every cg-site column of `data`). When the probes of the analyzed
  systems make up 5% or more of those columns the call warns, and the
  result carries the text as `$global_mean_note`: the term then removes
  part of the signal.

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

- map_level:

  `"full"` or `"confidence"` - which analysed direction-map level
  supplies the probe universe (as in
  [`dmsa_frame()`](https://teindor.github.io/dmsa/reference/dmsa_frame.md));
  module membership joins from the cascade by gene.

- tissue:

  the tissue the cpgdirection map is resolved for.

- module_score:

  `"majority"` (default since 0.99.17: the module's majority-direction
  probes, mean of the scaled M-values, signed by that direction) or
  `"aligned"` (the direction-weighted expected score, the default of
  0.99.12-16).

- anchor:

  an optional named vector of the module placed first per system.

- pairs:

  `"cascade"` (only the selection cascade's CpG x gene assignments) or
  `"all"`.

- B:

  Permutations per path.

- boot:

  Bootstrap resamples for percentile CIs; the ENTIRE pipeline
  (measurement models included) is refit in every resample. `0`
  disables.

- boot_rung:

  `"fixed"` holds every system's measurement rung at its full-sample
  value inside the bootstrap and re-estimates loadings only; `"ladder"`
  reruns the ladder per draw.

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

- theta_mm:

  `"auto"` fits the connected measurement of every pair of latent
  mediators (lavaan) and applies theta_MM by the .10 rule; `"none"`
  skips it.

- sensitivities:

  a character vector among `"homoscedastic"` (pivot), `"unrestricted"`
  (no blocks), `"composite_rel"` (every system as a .70 composite),
  `"quadratic"` (the safeguard), `"global_mean_off"` (rule v1.1): each
  is re-run at `B_sens` permutations and returned as one table
  (`$sensitivities`).

- B_sens:

  permutations of each sensitivity re-run.

- levels:

  The levels at which the opened role is tested, among `"system"`,
  `"module"`, `"gene"` and `"probe"` (default: all four). One role that
  is a biological system (`level_role`) is opened: the same model is
  fitted once per unit, the unit standing where the system stood and
  every other role as it is. Each unit is measured from its lower level:
  a gene is a latent measured from its direction-signed probes, a module
  from its gene tones, both by the ladder of `measurement` (a unit with
  fewer than three indicators is a single indicator at `single_rel`; a
  gene with one directed probe is such a unit); a probe is the observed
  CpG under the measurement rule. The system keeps its registered
  measurement: module tones built from probes, for the modules with
  `min_module_probes` or more. Its indicators are therefore not the
  module units, and the two counts can differ; both are printed and
  returned (`system_measured_from`). The result is returned in `$levels`
  (one entry per opened system: `table` with one row per unit and
  effect, the family sizes, the number of units that could not be
  fitted). Columns: `omega`, the reliability of a plain average of the
  unit's indicators, and `reliability`, the reliability of the score
  that the model uses (see the value); `p_unit`, the unit's own
  joint-significance p; `p_level`, corrected within the level-local
  family (the units of the system at that level); `p_tree`, corrected
  over all units of all levels. The correction is the permutation
  maximum of Boca et al. (2014): the unit's statistic is the product of
  its two path correlations (each path's errors-in-variables statistic
  as a partial correlation), its weaker path is permuted and the
  stronger held at the observed value, and the reference is the maximum
  over the family; a dual-stage index combines its three products by
  Holm. That rule has no proof of error control: Sampson et al. (2018)
  measured .06 to .08 for a nominal .05 when many units carry one true
  path. The units share two permutation streams, so the system row's p
  in the table is on those streams, while every other element of the
  result is exactly what `levels = "system"` returns.
  `levels = "system"` skips the levels.

- level_role:

  Which role is opened: `"m"` (default), `"x"`, `"w"` or `"y"`. A role
  that holds no system opens nothing.

- units:

  Optional character vector naming units to keep (gene symbols, module
  ids or names, probe ids); the families are then the units kept.

- level_correction:

  `"boca"` (default) is Algorithm 4 of Boca et al. (2014): the weaker
  path of each unit is permuted. `"boca_conservative"` is Algorithm S2
  of that paper's supplement, which its authors give as the more
  conservative alternative when the two path statistics do not share a
  null distribution: per unit the larger of the two permuted products.
  Its p is never below the default's.

- confirm:

  Optional character vector naming units to confirm (gene symbols,
  module ids or names, probe ids), the step that follows a screen of the
  levels. Each named unit gets, with the unit standing where the system
  stood: a bootstrap interval for every path and index when `boot > 0`
  (the system's own procedure: rows resampled, every role measured
  again, `boot_rung` as given), and a row in every model of the battery
  when `sensitivities` is given (at `B_sens`). Returned in
  `$levels[[system]]$confirm` (`intervals`, `sensitivities`). The
  intervals and the battery are not corrected for the number of units;
  naming a unit because it passed the screen makes its interval
  optimistic. Named units are kept when `units` filters the table.
  Nothing else in the result depends on `confirm`. With
  `outcome_type = "binary"` each named unit also gets the logistic step;
  see that section.

- outcome_type:

  `"gaussian"` (default) or `"binary"`, as in
  [`dmsa_mediate`](https://teindor.github.io/dmsa/reference/dmsa_mediate.md):
  a linear probability model whose paths into the outcome are risk
  differences. `y` must then be an observed column of `data` (a logical,
  a two-level factor or 0/1): not a system, and not a composite with a
  reliability. The pivot must be `"hc"`; the homoscedastic pivot stays
  available in `sensitivities`. With the moderator in the outcome
  equation (`w_on = "b"` or `"both"`, or `direct_moderation`) the
  moderation is a statement about risk differences, and the result says
  so. The levels, the battery and `confirm` run as they do for a
  continuous outcome.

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

An object of class `dmsa_modmed`: the roles and their measurement, the
paths (a-, b- and direct c-prime terms), the indices (`IE`, `IMM`, per X
-\> M pair when vectors), the conditional indirect effect over
`conditional_at`, the collinearity diagnostics, the moment guard, the
connected-measurement record, the sensitivity table, and (with
`boot > 0`) percentile and basic bootstrap intervals.

A measured set has two reliabilities. `omega` is that of a plain average
of its indicators. The model uses a score that weights each indicator by
its loading over its error variance, and `reliability` is that score's:
\\1 / (1 + V)\\, with `V` the error variance that the correction takes
out. The two agree when the loadings are alike; when they are uneven the
score is the more reliable one. The correction has always used `V`.

## Details

Measurement rule v1.2 (the package default since 0.99.14): every module
tone takes the chip step (`chip_effect`) and is residualised on
`measure_covariates` (the technical terms; `NULL` = `covariates`) PLUS
the `sex` column PLUS the array's global mean M-value, and sex and the
global mean also enter every equation as covariates. `sex = NULL` /
`global_mean = FALSE` switch the additions off; `$rule` says which rule
ran.

## The logistic step of a binary outcome

Since 0.99.41 a unit named in `confirm` gets, when
`outcome_type = "binary"`, its mediated effect from a logistic model as
well. The unit's score is replaced by its expected value given the
score, the predictors and the covariates; the error that remains is
integrated out of the logistic likelihood; and the effect is the change
in risk, averaged over the sample, when the mediator moves as it does
between two values of the predictor: half an SD below and above the
mean, or the two values of a two-valued column. With a moderator the
effect is given at 1 SD below the mean, at the mean and at 1 SD above it
(or at its two values), with the difference between the outer two. With
`boot > 0` the interval is the percentile interval of the resamples that
`confirm` draws anyway.

The table is `$levels[[system]]$confirm$logistic`; its column `linear`
holds the same quantity from the linear probability model. The
permutation test of the levels stays the test: this step adds an
estimate and an interval, no p value, and it is not corrected for the
number of units named.

In the gate of December 2026 (eight simulated designs, 170 or 394
people, `inst/validation/gate_logistic`) the effect was at most 2.4%
low, the moderated difference 3.8% low, and the 95% intervals covered
the true value in 94.2% to 97.6% of the samples. The reliability of the
unit's score was about .79 there. **With a low reliability the effects
run low**: at .45 they were 6% to 12% low with 400 people and 18% to 26%
low with 150. A named unit below .70 therefore draws a warning. A unit
at the `"single"` rung carries the reliability that `single_rel`
assumes, which the data do not check. The gate had one predictor,
continuous, and the moderator, where there was one, on both stages;
several predictors, two-valued columns, one moderated stage and a
moderated direct effect follow from the same formula and were not
simulated.

The step needs the unit in the role of the mediator, one mediator,
observed predictors and an observed moderator, no squared terms and,
with a chip, `chip_effect = "fixed"`. Otherwise it is not run, and
`$confirm$skipped_logistic` says why.

## References

Boca SM, Sinha R, Cross AJ, Moore SC, Sampson JN (2014). Testing
multiple biological mediators simultaneously. *Bioinformatics* 30,
214-220.
[doi:10.1093/bioinformatics/btt633](https://doi.org/10.1093/bioinformatics/btt633)

Sampson JN, Boca SM, Moore SC, Heller R (2018). FWER and FDR control
when testing multiple mediators. *Bioinformatics* 34, 2418-2424.
[doi:10.1093/bioinformatics/bty064](https://doi.org/10.1093/bioinformatics/bty064)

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
fit <- dmsa_modmed(dat, methylation = B, map = "alpha", x = "hpa",
                   m = "kynurenine", w = "oxytocin", y = "EPDS",
                   covariates = "age", chip = "chip", block = "fam",
                   B = 19, seed = 1)
#> Warning: the global mean is taken over 90 methylation columns, and 90 of them (100%) are probes of the systems analyzed here. With a panel this small the global-mean term removes part of the signal itself, and effects come out too small. Pass the whole methylation matrix as `methylation`; if only the panel exists, set global_mean = FALSE and report it.
fit
#> General O/L moderated mediation - dual stage (Hayes 58)
#>   n = 120   B = 19 permutations   blocks: family-exchange   pivot: hc
#>   rule: tones chip centered, residualised on age + global mean; equations carry age + global mean
#>   map:  bundled snapshot (coverage_v4_full); cascade pairs only (620 of 620)
#>   note: the global mean is taken over 90 methylation columns, and 90 of them (100%) are probes of the systems analyzed here. With a panel this small the global-mean term removes part of the signal itself, and effects come out too small. Pass the whole methylation matrix as `methylation`; if only the panel exists, set global_mean = FALSE and report it.
#>   chip: fixed: every column centered within chip (15 chips); t rescaled for the 14 chip means
#>     hpa            chip share of a tone 0.040; shared by its tones -0.006 (p = 0.5840)
#>     kynurenine     chip share of a tone 0.056; shared by its tones -0.045 (p = 0.8235)
#>     oxytocin       chip share of a tone 0.018; shared by its tones -0.002 (p = 0.5495)
#>     with chip_effect = "random" (B = 1999): IE +0.0072 (p 0.8305); IMM -0.0105 (p 1.0000)
#>   roles:
#>     hpa            L(single, omega 0.70)   3 modules  [stepped]
#>     kynurenine     L(single, omega 0.70)   2 modules  [stepped]
#>     oxytocin       L(single, omega 0.70)   5 modules  [stepped]
#>     EPDS           O                     
#>   collinearity M_model  max VIF 1.7 (oxytocin)  condition no. 2.2
#>   collinearity Y_model  max VIF 1.6 (hpa)  condition no. 2.2
#>   structural paths (Freedman-Lane p):
#>     a[hpa]               b = +0.286 (SE 0.214)  p = 0.1000
#>     a[oxytocin]          b = +0.065 (SE 0.202)  p = 0.9500
#>     a[hpa:oxytocin]      b = +0.208 (SE 0.314)  p = 0.4500
#>     b[kynurenine]        b = +0.051 (SE 0.129)  p = 0.9000
#>     c'[hpa]              b = +0.249 (SE 0.167)  p = 0.2000
#>     c'[oxytocin]         b = -0.094 (SE 0.177)  p = 0.6000
#>     b[kynurenine:oxytocin] b = -0.124 (SE 0.165)  p = 0.7500
#>   indices:
#>     IE     est = +0.0146  p = 0.9000   a1*b1 (indirect effect at W = 0)
#>     IMM    est = -0.0499  p = 1.0000   dual stage: delta theta = theta(+1 SD) - theta(-1 SD); test = Holm union over the joint-significance p of I_a, I_b, I_ab
#>       I_a   +0.0106  p_js = 0.9000  p_holm = 1.0000
#>       I_b   -0.0356  p_js = 0.7500  p_holm = 1.0000
#>       I_ab  -0.0259  p_js = 0.7500  p_holm = 1.0000
#>   conditional indirect effect:
#>     W = -1.0 SD   theta = +0.0137
#>     W = +0.0 SD   theta = +0.0146
#>     W = +1.0 SD   theta = -0.0362
#>   levels of kynurenine (role m; 1 system, 5 modules, 7 genes, 16 probes; B = 19):
#>     IE   module named at .05 within the level: 0 of 5; best Tryptophan transport and kynurenine-pathway entry (est -0.0655, p 0.2500, level p 0.4000, tree p 0.7500)
#>     IE   gene   named at .05 within the level: 0 of 7; best AFMID (est -0.1190, p 0.2500, level p 0.4000, tree p 0.7500)
#>     IE   probe  named at .05 within the level: 1 of 16; best cg01399658 (QPRT) (est +0.1082, p 0.0500, level p 0.0500, tree p 0.0500)
#>     IMM  module named at .05 within the level: 0 of 5; best 3-HK/quinolinic-acid branch and quinolinate control (est -0.0181, p 1.0000, level p 1.0000, tree p 1.0000)
#>     IMM  gene   named at .05 within the level: 0 of 7; best AFMID (est +0.1560, p 0.7500, level p 1.0000, tree p 1.0000)
#>     IMM  probe  named at .05 within the level: 0 of 16; best cg01399658 (QPRT) (est +0.3120, p 0.1500, level p 0.4500, tree p 0.6000)
#>     correction: permutation maximum of Boca et al. (2014); the full table is in $levels
#>     the system is measured from 2 module tone(s) built from probes (the registered rule); the module level tests 5 module(s), each measured from its gene tones
```
