# Declare a DMSA analysis frame

Call 1 of the two-call interface. Declares the data, the levels (system
/ module / gene / probe), the outcomes, the covariates and blocks,
optional moderation, and the direction map - validates all of it, runs
the test drive (with `autofix = TRUE` correcting what is safely
correctable, LOUDLY), and returns a `dmsa_frame` for
[`dmsa_report`](https://teindor.github.io/dmsa/reference/dmsa_report.md).

## Usage

``` r
dmsa_frame(
  data,
  methylation = NULL,
  map = "alpha",
  reference = "alpha",
  direction_source = c("auto", "cpgdirection", "bundled"),
  tissue = "blood",
  replicate_policy = c("collapse_site", "keep_correlated"),
  cpgs_include = NULL,
  cpgs_exclude = NULL,
  sample_id = NULL,
  sample_align = c("id", "positional"),
  missing_methylation = c("error", "drop_probes", "common_complete_rows"),
  methylation_scale = c("auto", "beta", "M"),
  system = TRUE,
  module = FALSE,
  gene = TRUE,
  probe = TRUE,
  systems = NULL,
  sets = "alpha",
  ...,
  outcomes = NULL,
  predictors = NULL,
  covariates = "contract",
  blocks = NULL,
  random_effects = NULL,
  chip = TRUE,
  chip_effect = c("random", "fixed", "none"),
  outcome_levels = NULL,
  predictor_levels = NULL,
  moderation = FALSE,
  mod = "",
  mod2 = "",
  outcome_label = NULL,
  predictor_labels = NULL,
  mod_label = NULL,
  mod2_label = NULL,
  covariate_labels = NULL,
  mod_levels = NULL,
  type = c("linear", "non-linear", "exponential", "quadratic", "breakpoint"),
  outcome_type = c("gaussian", "logistic", "multinomial"),
  frame_role = c("predictor", "outcome"),
  cpg_map = c("full", "confidence"),
  B = 1999,
  alpha = 0.05,
  fdr = 0.1,
  seed = 1,
  correction = c("maxT", "minP"),
  weighting = c("combined", "reliability", "flat"),
  w_floor = 1.5,
  palette = "viridis",
  plots = TRUE,
  tables = TRUE,
  summary = TRUE,
  gene_models = "auto",
  progress = interactive(),
  beep = FALSE,
  plot_type = c("png", "pdf"),
  table_type = c("html", "docx", "rtf"),
  outdir = "dmsa_output",
  autofix = TRUE,
  random_sets = 2000,
  mod_shuffles = 999,
  id = NULL,
  time = NULL,
  change = NULL,
  exposure_timing = NULL,
  batch = NULL,
  baseline_adjust = FALSE
)
```

## Arguments

- data:

  data.frame holding outcomes, covariates, ids and (by default) the
  Alpha methylation columns.

- methylation:

  NULL (auto-detect the bundled map's columns in `data`), a character
  vector of column names, or a numeric matrix whose colnames are
  probe/column ids.

- map:

  "alpha" for the bundled Project Alpha map, or a data.frame. Used by
  the BUNDLED direction source only; passing a table forces
  `direction_source = "bundled"`. A table needs `probe`, `column`,
  `gene`, `system_id`, `system`, `best_direction`, and either `p_plus`
  or `best_accuracy`; when it carries `best_accuracy` (cpgdirection's
  November 2026 builds), P(d = +1) is taken from it ahead of `p_plus`,
  and a direction without a `best_accuracy` value is unusable.

- reference:

  The biological reference (system \> module \> gene) that defines
  membership on the pair path: `"alpha"` (default, the 2026c codebook -
  30 systems, 187 modules, 1,282 genes) or a `dmsa_reference` object.
  The reference never selects CpGs: which CpGs exist is read from the
  data, which genes they support from cpgdirection, and the reference
  then says which of those genes belong to the biology being asked
  about.

- direction_source:

  Where CpG-to-gene direction comes from. `"auto"` (default) and
  `"cpgdirection"` use
  [`cpgdirection::cpg_gene_pairs()`](https://rdrr.io/pkg/cpgdirection/man/cpg_gene_pairs.html) -
  one row per CpG x gene pair, direction resolved within the pair,
  pair-specific abstention; `"auto"` becomes `"bundled"` when `map` is a
  table. `"bundled"` forces the per-column Alpha snapshot. On the pair
  path the frame keeps the full pair ledger (`$pair_ledger`; see
  [`dmsa_coverage()`](https://teindor.github.io/dmsa/reference/dmsa_coverage.md)).
  For testing, `options(dmsa.pair_table = <pair data.frame>)` injects a
  pair table in place of the live `cpg_gene_pairs()` call - the
  regression suite uses this seam to exercise the pair path on tables
  whose content is known.

- tissue:

  Tissue context for pair discovery: `"blood"` (default),
  `"nasal_epithelium"`, or `"solid_tissue"`. Pair path only.

- replicate_policy:

  `"collapse_site"` (default): several probe designs of one CpG are ONE
  measurement, averaged on the beta scale before analysis (a missing
  value in any replicate keeps the site visible to `missing_methylation`
  rather than quietly narrowing its basis); `"keep_correlated"` keeps
  every design as its own measurement. Pair path only.

- cpgs_include, cpgs_exclude:

  Optional CpG-set selection by NAME pattern, for methylation files that
  carry several biological groups in one table (in Alpha's child file,
  `"_maternal"` and `"_paternal"` mark the parents' probes; the child's
  carry no tag). Fixed substrings, not regular expressions: a CpG column
  survives `cpgs_include` if its name contains ANY of the patterns
  (`NULL` = all), and is then removed by `cpgs_exclude` if it contains
  any of those. Analysing the child is one line:
  `cpgs_exclude = c("_maternal", "_paternal")`. Only CpG-site columns
  are filtered - outcomes and covariates are never touched - and the
  drop is recorded in the corrections table. See also
  [`dmsa_cpg_columns()`](https://teindor.github.io/dmsa/reference/dmsa_cpg_columns.md)
  for the same filter as a standalone helper.

- sample_id:

  Optional column of `data` holding sample identifiers. When the
  methylation matrix carries rownames, rows are matched by identifier
  and reordered to match `data`; any mismatch or duplication is an error
  rather than a silent realignment.

- sample_align:

  "id" (default) matches a methylation matrix to `data` by sample
  identifier where identifiers exist; "positional" declares that the
  rows are already in the same order. With no identifiers on either side
  a shuffle is undetectable, so alignment falls back to positional and
  is recorded in the corrections table.

- missing_methylation:

  What to do when the methylation block contains missing or non-finite
  values. `"error"` (default) stops and reports how many probes and
  samples are affected; `"drop_probes"` removes the affected probes and
  records it; `"common_complete_rows"` keeps every probe and analyses
  the samples complete across all of them. There is no silent option:
  downstream a probe with any non-finite value is dropped from its set,
  and that must be a declared choice.

- methylation_scale:

  `"auto"` (default) treats values inside \[0, 1\] as beta and converts
  them to M-values; `"beta"` declares them beta, and values outside \[0,
  1\] are then an error rather than being clamped; `"M"` declares
  M-values and converts nothing.

- system, module, gene, probe:

  logical: which levels to analyse.

- systems:

  Optional subset of systems to analyse. Accepts the selection cascade's
  short names - `systems = c("hpa", "oxytocin")` - and also system ids
  or full names. Matching is case-insensitive and a unique prefix of a
  short name is enough. `NULL` (default) analyses every covered system.
  Everything below the system - modules, genes, probes - is taken in
  full; use
  [`dmsa_select()`](https://teindor.github.io/dmsa/reference/dmsa_select.md)
  and pass the result as `sets` to narrow a lower level. Run
  [`dmsa_systems()`](https://teindor.github.io/dmsa/reference/dmsa_systems.md)
  to print the short names.

- sets:

  The selection cascade declaring system \> module \> gene \> probe.
  `"alpha"` (default) uses the bundled, module-audited Project Alpha
  2026c cascade; a path, `data.frame`, `dmsa_sets` or `dmsa_selection`
  may be supplied instead, and `NULL` disables it (module membership
  then falls back to the legacy bundled module map). See
  [`dmsa_sets_template()`](https://teindor.github.io/dmsa/reference/dmsa_sets_template.md)
  for the schema.

- ...:

  Not for new arguments. The former `outcome` argument is accepted here
  so existing scripts keep working (it means exactly `outcomes`);
  anything else is an error. A side effect of this slot: every argument
  after `data` and `methylation` must be given by its full name.

- outcomes:

  Which column(s) of `data` the methylation is tested against - the
  phenotype side of the model. With several, each is tested in turn with
  the others entering as covariates (mutual adjustment). If your
  question runs the other way - these columns PREDICT the methylation -
  name them with `predictors =` instead and skip `frame_role` entirely.

- predictors:

  The natural spelling when METHYLATION IS YOUR OUTCOME: which column(s)
  of `data` predict the methylation frame. Passing `predictors =` sets
  `frame_role = "outcome"` for you (an explicit
  `frame_role = "predictor"` alongside it is a contradiction and
  errors). Same columns as `outcome`, opposite reading; give exactly ONE
  of outcome / outcomes / predictors.

- covariates:

  "contract" for the Alpha student contract, or a character vector. chip
  is added as a fixed factor automatically when present.

- blocks:

  The exchangeability blocks: the column(s) of `data` whose rows must
  travel TOGETHER under permutation because they are not independent -
  the participant id when a person contributes more than one row, the
  couple id for partners, the family id for relatives. There is NO
  default: if you declare none, every row is permuted independently and
  `dmsa_frame()` says so and asks you to confirm that is intended; a
  block column you DID name but that is absent from `data` is a hard
  error, because dropping it would silently change the null model.
  `covariates = "contract"` carries the Alpha build's block structure
  and is adopted when you give none. TWO factors and `dmsa_frame()`
  works out the structure itself and says so in lme4 notation: NESTED
  (e.g. couples on the same chip, `(1 | chip/cID)`) blocks on the nested
  pair, with the coarse factor's variance component left to `chip =`;
  CROSSED (partners of one couple on DIFFERENT chips,
  `(1 | cID) + (1 | chip)`) routes the finest dependence factor to the
  blocks and the other into the `(1 | .)` random intercept. Aliased
  factors are detected; three or more are refused (the engine fits one
  block structure and one intercept).

- random_effects:

  Deprecated spelling of `blocks` (it always named the exchangeability
  blocks, not lme4 random effects). Still accepted, with a message;
  giving both is an error.

- chip:

  how to handle the array/chip batch factor. `TRUE` (default) enters it
  as a fixed effect, using `chip_f` if present and otherwise building it
  from a `chip`/`chip_T*` column. `FALSE` leaves it out entirely - on
  the Alpha parent build the factor has 61 levels on about 400 arrays,
  so it costs 60 degrees of freedom that the control-probe surrogate
  variables already partly absorb, and 7 of those 61 chips hold a single
  array - fitted exactly by their own dummy (leverage 1, residual 0), so
  they are counted in `n` while contributing nothing to any estimate.
  `"pool"` keeps the batch adjustment but merges every level holding
  fewer than 3 arrays into one `chip_small` level, which recovers the
  degrees of freedom and removes the leverage-1 rows. Any other
  character string names the column to use. The before/after contracts
  forbid chip and override this argument.

- chip_effect:

  how the chip factor enters the model, once `chip` has named it.
  `"random"` (default, and what the Alpha covariate contract specifies)
  takes chip out of the fixed design and fits it as a one-way random
  intercept, `(1 | chip)`, by REML quasi-demeaning: a median of about 16
  effective degrees of freedom on the parent build, and zero on the
  probes where the chip variance is estimated as nil. `"fixed"` restores
  the pre-1.18.0 behaviour and enters chip as a fixed factor, at one
  degree of freedom per chip beyond the first. `"none"` drops the batch
  adjustment altogether, whatever `chip` says. Validity does not rest on
  the variance component being right: the permutation null is computed
  under the same transform, so the random-intercept fit moves power, not
  type-I error.

- outcome_levels:

  Optional labels for the two levels of a two-level outcome, used only
  in the written report so a sentence can say "taking pills \[1\] ...
  than not taking pills \[0\]" instead of falling back to `outcome = 0`
  / `outcome = 1`. Either a length-2 character vector - honoured when
  the frame has ONE outcome - or a named list with one such pair per
  outcome, e.g.
  `list(pills_past_T1 = c("not taking pills", "taking pills"))`, which
  works for any number of outcomes. Each pair is safest given as a NAMED
  vector matched by coded value, e.g.
  `c("0" = "not taking pills", "1" = "taking pills")` - immune to
  flipping whatever the coding (1/2, 0/1, "a"/"b"); an unnamed pair is
  taken in sorted-value order (low, high), and a name that is not one of
  the variable's two actual levels is an immediate error naming them.
  `NULL` (default) uses the coded-value fallback. Purely cosmetic: no
  level name reaches the model, the permutation or the family-wise
  correction. Spell it the way you declared the variable: with
  `outcomes = ` use this argument; with `predictors = ` use
  `predictor_levels` - same meaning, your vocabulary.

- predictor_levels:

  The same level labels, for a frame declared with `predictors = `
  (`frame_role = "outcome"`): someone who wrote
  `predictors = "pills_past_T1"` thinks of pills as a predictor, so the
  labels are asked for in those words. Exactly one of
  `predictor_levels`/`outcome_levels` may be given, and each requires
  its matching declaration.

- moderation, mod, mod2:

  moderation switch and moderator column(s); see the layout note above.
  A unit in which no direction call carries weight (every call at an
  expected accuracy of .50) has no aligned score: the moderated test
  leaves it out, as the main report does, and
  [`dmsa_report()`](https://teindor.github.io/dmsa/reference/dmsa_report.md)
  lists it in `moderation_left_out`. The moderated test uses the three
  lenses and the naming rule of the main report (`q_unit_dep <= fdr`
  within the level-local family).

- outcome_label, predictor_labels, covariate_labels, mod_label,
  mod2_label:

  Optional display NAMES used in figures and the written report instead
  of raw column names, spelled the way you declared each variable:
  `predictor_labels` names the `predictors = ` column(s),
  `outcome_label` the `outcomes = ` column(s) (the two are the same
  column - give one, matching your declaration), `covariate_labels` the
  covariates, and `mod_label`/ `mod2_label` are ONE name each for the
  moderator column(s) (a moderator's LEVEL labels go in `mod_levels`).
  Either one per column, in order, or a named vector keyed by column
  name. Purely cosmetic: no label reaches the model, the permutation or
  the family-wise correction.

- mod_levels:

  Labels for the two LEVELS of a two-level moderator, used in the
  moderation figures and prose. Safest as a named vector matched by
  coded value - `mod_levels = c("1" = "Husband", "2" = "Wife")` - which
  cannot flip whatever the coding; an unnamed pair is taken in
  sorted-value order (low, high).

- type:

  "linear", "non-linear" (linear/quadratic/threshold arms,
  ACAT-combined), or "exponential" (adds an exp arm). With
  `moderation = TRUE`, `type` names the form of the moderated effect you
  predict: "linear", "quadratic" (which adds the U-shape tests at each
  level of the moderator), "exponential" or "breakpoint" (a change of
  slope at a place the data choose, a search the permutations repeat).
  Only that form is tested, with every lower-order term in the model.
  "non-linear" tests all four and warns: each is judged on its own, with
  no correction across forms. Without moderation, "quadratic" and
  "breakpoint" run the same shape scan as "non-linear".

- outcome_type:

  The declared family of each outcome: "gaussian", "logistic", or
  "multinomial". A single value applies to every outcome. With several
  outcomes of different kinds, name them -
  `outcome_type = c(epds = "gaussian", depressed = "logistic")` - and
  every outcome must be named. An unnamed vector of several values is
  refused: a family paired positionally with the wrong outcome is not
  visible anywhere in the output. The stored value is the bare string
  for a single-outcome frame and a vector named by outcome otherwise.

- frame_role:

  Which way the SECONDARY models face. Most callers never need this
  argument: passing the phenotype columns as `predictors =` sets it for
  you. The main DMSA path is always
  `methylation ~ outcome + covariates`: a directional set statistic on
  methylation is what DMSA estimates, and no argument turns that around.
  `"predictor"` (default) faces the moderated model the same way as the
  shape scan, `outcome ~ tone score x moderator`; `"outcome"` declares
  that the named columns predict the frame, giving
  `tone score ~ outcome x moderator`. Because the shape scan cannot be
  turned around, `frame_role = "outcome"` requires `type = "linear"`.
  The resolved orientation of every path is stored on the frame as
  `model_orientation` and printed.

- cpg_map:

  "full" (default) or "confidence"; see the note above. "full" analyses
  every CpG-gene pair with a usable direction call. "confidence" is an
  opt-in sensitivity restricted to high-confidence calls (tier A or SMR
  S1); it is a strict subset of "full" and never redefines system,
  module or gene membership.

- B, alpha, seed, correction:

  inference settings (correction is applied within level-local families
  only). `seed`: an integer makes the draws reproducible and leaves the
  session's random-number state unchanged; `NULL` draws from the
  session's stream and advances it.

- fdr:

  Level of the naming rule: a unit is named when its
  dependence-calibrated Benjamini-Hochberg q-value (`q_unit_dep`, see
  [`dmsa_triangulate`](https://teindor.github.io/dmsa/reference/dmsa_triangulate.md))
  is at or below `fdr` within its level-local family. Default .10.
  `alpha` remains the level of the family-wise badges and of the
  per-lens pre-registered any-lens rule, which is reported beside the
  naming rule.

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
  zero influence. Ignored when `weighting = "flat"`. records it; FALSE:
  strict errors instead.

- palette:

  Colour palette for every figure the report draws. One of the
  viridisLite palettes - `"viridis"` (default; the colour-blind-safe
  standard), `"magma"`, `"plasma"`, `"inferno"`, `"cividis"` (designed
  for deuteranopia), `"mako"`, `"rocket"`, or `"turbo"` (vivid, not
  colour-blind-safe - avoid for publication). All are perceptually
  uniform and print safely in greyscale except `"turbo"`. If viridisLite
  is not installed, any value falls back to base R's
  `hcl.colors(..., "viridis")`, so the figures always draw. The
  per-system accent colours of the overview panels come from a separate
  fixed scheme and are not affected.

- plots, tables, summary, plot_type, table_type, outdir:

  output styling for `dmsa_report`.

- gene_models:

  Draw real exon/intron structure (with the TSS) under the probes in
  each locus panel. The default `"auto"` fetches the model from Ensembl
  for NAMED genes only - a handful of small requests, announced in the
  report log - and degrades to the bare coordinate axis with a message
  when offline. `TRUE` forces the fetch, `FALSE` never goes to the
  network, and a table built once with
  [`dmsa_gene_model`](https://teindor.github.io/dmsa/reference/dmsa_gene_model.md)
  can be passed to stay offline with the exons still drawn.

- progress:

  Show a 0-100 Defaults to
  [`interactive()`](https://rdrr.io/r/base/interactive.html): a bar
  writes carriage returns, which make a piped log unreadable, so it is
  off under `Rscript` and in tests.

- beep:

  Sound a completion signal when
  [`dmsa_report()`](https://teindor.github.io/dmsa/reference/dmsa_report.md)
  finishes. `TRUE` uses beepr sound 8; a number picks another sound;
  `FALSE` (the default) is silent. beepr is a Suggests: without it this
  is silently a no-op.

- autofix:

  TRUE: the test drive corrects what is safely correctable and

- mod_shuffles:

  Number of shuffled moderators each unit of a moderated report is
  compared with (default 999); `FALSE` or `0` turns the comparison off.
  The p values that name a unit ask whether its interaction is larger
  than chance. `p_shuffled` asks whether it is larger than the
  interaction the same unit gives when the moderator is dealt out again
  among the participants, with its own distribution kept, blocks moved
  whole and, with two moderators, each person's pair kept together. It
  is an addition: it names nothing, is not corrected for the number of
  units, and changes no other column. Computed for
  `frame_role = "predictor"`; the breakpoint form uses at most 199.

- random_sets:

  Number of random gene sets each system and module is compared with in
  [`dmsa_report`](https://teindor.github.io/dmsa/reference/dmsa_report.md)
  (default 2000); `FALSE` or `0` turns the comparison off. The
  permutation p values of the report ask whether a unit is associated
  with the outcome at all; the comparison asks whether it is associated
  more than a random set of reference genes of the same size, in two
  ways. `p_random` reads the direction-aligned score (a shift along the
  direction calls); `p_random_diffuse` reads the non-directional score
  of the diffuse lens (association whichever way each probe points;
  upper tail); `p_random_any` is one comparison over both, on the same
  random sets, so that asking two questions does not double the chance
  of a low value. The random sets are drawn from every gene of the
  reference that carries a weighted direction call on a measured CpG,
  also when `systems` selects only some systems. A named unit with
  `p_random_any` below `alpha` is labeled `"high"` confidence, the other
  named units `"moderate-to-low"`; no unit is removed, and the existing
  p values and the naming rule do not change. The grade is advisory: a
  named unit graded `"moderate-to-low"` remains a plausible finding, and
  which units to carry forward is the analyst's decision. The values say
  how far a unit stands out among the reference genes: a relative
  comparison, not a calibrated significance test, and not adjusted for
  the number of units. A reference with fewer than 50 genes has no
  usable background, and the values are then `NA`.

- id, time:

  Two-time change (0.99.36). With long data, one row per person and
  time, `id` names the person column and `time` the column holding the
  two times (the earlier value is the first time). Giving them declares
  a change frame, which then needs `change` and `exposure_timing`.

- change:

  The question a change frame answers; there is no default. `"change"`:
  did methylation change, and, with `predictors`, does the change depend
  on an exposure (the per-CpG model is after minus before on the
  exposure and the covariates). Both times are put on one stacked scale
  per CpG first, so a shift common to everyone stays a shift; a
  covariate that differs between the two times enters as its change.
  With no exposure the null flips the sign of each person's change (a
  whole couple's when `blocks` names couples); with a between-person
  exposure it exchanges whole couples; with a two-level exposure that
  every couple of two holds one of each (a fixed role, such as mother
  and father) the test is the mean of each couple's
  focal-minus-reference change, and couples with one partner are left
  out of it and counted. `"change_given_baseline"`: among people with
  the same first-time methylation, does the second time differ by the
  exposure? Each CpG is adjusted for its own first-time value (ANCOVA
  per CpG); the null keeps each CpG's own reduced model under one shared
  rearrangement. With a fixed role it compares partners who started at
  the same value. With `exposure_timing = "randomized"` this equals
  constrained longitudinal analysis (cLDA) on the complete pairs; the
  frame counts people with only the second time, whom cLDA would add.
  With `"before_first_time"` a warning says that adjusting for a
  baseline the exposure may already have shaped asks about a direct-like
  part. `"change_predicts"`: does the change predict a later outcome
  (`outcomes`, read from the second time's row)? Whole couples are
  exchanged.

- exposure_timing:

  When the exposure was in place, relative to the first time:
  `"before_first_time"`, `"after_first_time"` or `"randomized"`.
  Required in a change frame.

- batch:

  The chip column of a change frame, one chip per array. Each chip, a
  nominal category, gets its own random shift; a person's change carries
  the shift of the second-time chip minus that of the first-time chip,
  and a couple's difference the focal partner's minus the reference
  partner's. Fitted as generalized least squares with \\V = I + \gamma
  AA'\\ (A the row-by-chip incidence), which is the stacked model with
  the person fixed and the chip random; \\\gamma\\ by REML once per
  tested family, pooled over its CpGs (each with its own residual
  variance). Arrays on chips that hold both times feed a run-effect
  check, reported for every named unit (a flag, not a correction), and a
  two-level exposure or role gets a chip-balance table.

- baseline_adjust:

  For `change = "change_predicts"` only: `TRUE` adjusts each CpG's
  change for its own first-time value, which asks whether the change
  predicts the outcome among people who started at the same value.
  Default `FALSE`: with measurement error, the adjusted version can show
  an association when only the first-time level predicts the outcome
  (Cain et al. 1992; Sorjonen et al. 2019).

## Value

object of class `dmsa_frame`.

## Examples

``` r
set.seed(42)
map <- data.frame(gene = rep(paste0("G", 1:3), each = 3), system_id = 1L,
                  system = "Sim system")
map$probe <- sprintf("cg%07d", seq_len(nrow(map)))
map$column <- paste0(map$probe, "_", map$gene)
map$best_direction <- rep(c(-1, 1), length.out = nrow(map))
map$p_plus <- ifelse(map$best_direction > 0, 0.9, 0.1)
d <- data.frame(out1 = rnorm(60), cov1 = rnorm(60),
                cID = rep(1:30, each = 2))
sig <- 0.5 * outer(d$out1, map$best_direction * (map$gene == "G1"))
d[map$column] <- plogis(matrix(rnorm(60 * nrow(map)), 60) + sig)
dmsa_frame(d, map = map, outcomes = "out1", covariates = "cov1",
           blocks = "cID", B = 99, outdir = tempfile("dmsa_ex"))
#> DMSA frame - 60 rows, 9 mapped probes, 1 system(s)
#>   levels:    system > gene > probe 
#>   families:  Sim system (3 genes, 9 probes) 
#>   outcome(s): out1  
#>   model:     gaussian linear | outcome enters as a PREDICTOR of methylation  
#>               
#>   fits:      main   methylation ~ out1 + covariates
#>   sets:     Project Alpha 2026c (module-audited)
#>   module evidence: 9 High, 0 Moderate
#>   polarity: 874 signed, 360 off-axis (curated 112, database 191, literature 228, heuristic 676, none 27)
#>     190 row(s) need a decision - dmsa_polarity_review()
#>   polarity unresolved: Sim system 3 of 3 testable gene(s) (G1, G2, G3) - these genes are weighted 0 in the system score (never assumed +1); the gene level is unaffected
#>   map:      cpg_map = full (maps agree) 
#>   engine:    combined (flat + reliability fused per lens; joint-null maxT) 
#>   inference: B = 99 | maxT within level-local families | blocks: cID (~2^108 permutations)
#>   pilot:     B = 49 in 0.1s -> ETA ~0 min for the full report
#>   corrections (test drive):
#>    - methylation: beta values detected -> converted to M-values (log2 b/(1-b), eps 1e-4)
```
