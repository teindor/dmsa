# dmsa 0.99.35

The four levels in mediation and moderated mediation, completed (rulings of 6
December 2026). The system results of `dmsa_mediate()` and `dmsa_modmed()` are
unchanged.

* **`dmsa_mediate()` tests all four levels by default.** It returns exactly
  what it returned and adds `$levels`: the system, every module, every gene
  and every probe of the opened role. The levels are computed by the level
  functions of `dmsa_modmed()` under `dmsa_mediate()`'s own module tones, so
  the system row carries its system estimates. `levels = "system"` skips
  them. Asking for levels no longer hands the call over.
* **A gene with one directed probe is a gene unit**, a single indicator at
  `single_rel` (.70), as a unit with too few indicators was ruled to be. The
  gene level now holds every gene with a directed probe; before, such a gene
  was tested as a probe only. Module and probe rows are unchanged.
* **`confirm =` names units to confirm** (`dmsa_modmed()`,
  `dmsa_mediate()`): the step after a screen of the levels. With the unit
  standing where the system stood, each named unit gets a bootstrap interval
  for every path and index when `boot > 0`, and a row in every model of the
  battery when `sensitivities` is given. Returned in
  `$levels[[system]]$confirm`, printed, and written by `dmsa_report()` as
  `tables/confirm_<system>_intervals` and `confirm_<system>_battery`. They
  are not corrected for the number of units, and a unit named because it
  passed the screen has an optimistic interval; the help says so.
* **The system keeps its registered measurement**, module tones built from
  probes, while module units are measured from gene tones. The two counts
  can differ; both are now printed, returned (`system_measured_from`) and
  written in the report notes.
* Tests: `test-levels-mediation.R` (166 expectations).

# dmsa 0.99.34

The comparison against random gene sets now asks both questions the report
asks. No result that 0.99.33 returned changes except the `confidence` grade,
which now reads the joint comparison (PI rulings 2026-12-06).

* **Why.** `p_random` (0.99.33) compares a unit's direction-aligned score
  with random gene sets. The report itself also has a non-directional lens
  (diffuse): a unit's probes can be associated with the outcome without a
  common direction. Age in saliva is the case that showed it: the report
  names the ageing system, engines without direction rank it first, and the
  direction-aligned comparison alone does not.
* **New columns in `results`, `tables/units.csv` and `tables/hits.csv`:**
  `p_random_diffuse`, the unit against the same random gene sets on the
  non-directional score of the diffuse lens (the mean of the probes' squared
  slopes, weighted by the confidence of each direction call; upper tail), and
  `p_random_any`, one comparison over both scores: each score is put on the
  scale of its own random sets, the more extreme of the two is taken, and the
  unit is compared with the same quantity of every random set. Asking two
  questions therefore does not double the chance of a low value.
* **`confidence` reads `p_random_any`.** A named system or module is graded
  `high` when `p_random_any` is below `alpha`, `moderate-to-low` otherwise.
  A unit that stood out on direction alone can lose the grade, and a unit
  that stands out without a common direction can gain it.
* **Unchanged.** `p_random` and `z_random` are the values of 0.99.33, draw
  for draw: both scores are read on the same random sets and the new score
  needs no draw of its own. A system is compared on its genes with a polarity
  sign, a module on every member gene, as in the report's own tests. Every
  permutation p value, the naming rule and `random_sets = FALSE` are as
  before.
* `tables/random_sets.csv` and `report$random_sets` gain `q_set`,
  `random_center_diffuse`, `random_spread_diffuse`, `z_random_diffuse`,
  `p_random_diffuse` and `p_random_any`. The summary section and the help of
  `dmsa_frame(random_sets =)` say that these values are a relative comparison
  among the reference genes, not a calibrated significance test.
* Tests in `test-random-sets.R`.

# dmsa 0.99.33

`dmsa_report()` compares every system and module with random gene sets of the
same size, by default. No result that 0.99.32 returned changes: the
comparison adds three columns and reads nothing else.

* **Why.** The permutation p values of the report ask whether a unit is
  associated with the outcome at all. When an outcome moves much of the
  reference (age does), nearly every system and module passes that question.
  `p_random` asks the second one: is the unit associated more than a random
  set of reference genes of its size?
* **New columns in `results`, `tables/units.csv` and `tables/hits.csv`:**
  `p_random`, `z_random` and `confidence`. A named system or module with
  `p_random` below `alpha` is graded `"high"` confidence; the other named
  units are graded `"moderate-to-low"`. The grade is advisory. No unit is
  removed, and a unit graded `"moderate-to-low"` remains a plausible finding;
  which units to carry forward is the analyst's decision. Gene and probe rows,
  and units that were not named, carry no grade.
* **New argument `dmsa_frame(random_sets = 2000)`**, the number of random gene
  sets per unit. `random_sets = FALSE` (or `0`) turns the comparison off; the
  three columns are then absent and the output is that of 0.99.32.
* **How it is computed.** The score of a set is the expected-sign z of
  `dmsa_test()`, from each CpG's least-squares slope under the frame's fixed
  terms (a chip fitted as a random intercept enters these fits as a fixed
  factor). A system uses its genes with a polarity sign in the reference; a
  module is scored on its direction calls alone, as the module level is. Each
  random set has the same number of genes, drawn without replacement from
  every gene of the reference that carries a weighted direction call on a
  measured CpG, also when `systems =` selects only some systems. `p_random`
  is two-sided around the median score of the random sets.
* **Where it is reported.** A section of `summary.md`, "Named units against
  random gene sets"; one console line; the new table
  `tables/random_sets.csv` (score, center and spread of the random sets,
  number of genes used); a row of the column glossary; and the element
  `random_sets` of the returned object.
* **Limits, stated in the summary.** The random sets are drawn from the
  reference, not from the genome, and they treat genes as independent.
  `p_random` is not adjusted for the number of units. A reference with fewer
  than 50 usable genes, or an outcome that is not one numeric term of the
  model, gets no comparison, and the summary says so.
* With a seed on the frame the draws are reproducible, a unit's result does
  not depend on which other systems the frame holds, and the session's random
  stream is left where it was. With `seed = NULL` the draws advance the
  session's stream, as everywhere else in the package. The added table
  `tables/random_sets` is written without moving the session's stream (gt
  draws a random id for every HTML table it writes).
* New file `R/random_sets.R`; new tests `test-random-sets.R`.

# dmsa 0.99.32

Mediation and moderated mediation at four levels. Nothing a call returned in
0.99.31 changes: the levels are added to the result in `$levels`.

* **`dmsa_modmed(levels =, level_role =, units =)`.** One role that is a
  biological system (default the mediator) is opened into system > module >
  gene > probe: the same model is fitted once per unit, the unit standing
  where the system stood. `levels` defaults to all four; `levels = "system"`
  skips them. `units` keeps named units only.
* **Each unit is measured from its lower level.** A gene is a latent
  measured from its direction-signed probes, a module from its gene tones,
  both by the ladder of `measurement` (fewer than three indicators: a single
  indicator at `single_rel`); a probe is the observed CpG under the
  measurement rule; the system is measured as before.
* **Three p-values per unit.** `p_unit` is the unit's own joint-significance
  p; `p_level` corrects within the level-local family (the units of the
  system at that level); `p_tree` corrects over all units of all levels.
* **The correction is the permutation maximum of Boca et al. (2014,
  Bioinformatics 30:214).** The unit's statistic is the product of its two
  path correlations; its weaker path is permuted and the stronger held at
  the observed value; the reference is the maximum over the family. dmsa's
  paths are errors-in-variables statistics, each expressed as a partial
  correlation. A dual-stage index combines its three products by Holm. The
  rule has no proof of error control (Sampson et al. 2018 measured .06 to
  .08 at a nominal .05). In simulation of this implementation (n = 400,
  units correlated .3 within kind, B = 199; families of 15, 74 and 400
  units), the rate of naming any unit that is not a mediator was .005 to
  .013 with every path null and .035 to .075 when many units carry one true
  path, against a nominal .05. A second simulation added measurement error
  through the package's own code (a third of the units observed probes, a
  third two-indicator genes at the fixed `single_rel` whatever their true
  reliability, a third five-indicator modules on the ladder; true
  reliabilities from very low to high; n = 150 and 400): .005 to .025 with
  every path null and .030 to .065 with one true path in many units, in the
  level-local families and over the whole tree. In it the two path tests
  of a unit rejected a true zero at .043 to .059.
* **`level_correction = "boca_conservative"`** is Algorithm S2 of that
  paper's supplement, the authors' alternative when the two path statistics
  do not share a null distribution: per unit the larger of the two permuted
  products. Its p is never below the default's. In both simulations the
  two rules differed by at most .003 in error rate and .005 in power.
* **`dmsa_mediate(levels =)`** defaults to `"system"` and is then exactly
  as it was; asking for lower levels hands the call to `dmsa_modmed()`.
* **`dmsa_report()` and `print()`** show the levels: one table per opened
  system (`tables/levels_<system>`), and a line per level on the console.
* **Engine untouched.** `.mm_core_v()` takes an optional hook so that a path
  test can run on a permutation stream shared by the units; with no hook it
  is the code of 0.99.31. The stream statistic is tested identical to the
  engine's on the same permutations; its permuted values are computed in
  matrix form, all permutations of a slice at once, and tested against a
  one-at-a-time loop. In the levels only the paths that enter a product
  are permuted. New tests: `test-levels-mediation.R`.

# dmsa 0.99.31

A moderated report no longer stops on a unit without directional weight. No
result that 0.99.30 returned changes.

* **`dmsa_report()` on a frame with `moderation = TRUE`** leaves out a unit in
  which no direction call carries weight, as the main report already does.
  Such a unit (every call at an expected accuracy of .50, so every multiplier
  is zero) has no aligned score; before, the first one met stopped the whole
  report with "every multiplier is zero". The units left out are named once
  on the console, listed in the new element `moderation_left_out` of the
  returned object (`level`, `family`, `unit`), in a section of `summary.md`
  and in `tables/moderation_left_out.csv`. When every unit carries weight
  the element is `NULL` and nothing is written or said.
* The family of a moderated test counts the units tested, so a unit left out
  does not enter the family correction.
* The shape scan and the main report are untouched.
* New tests: `test-moderation-left-out.R`.

# dmsa 0.99.30

The cpgdirection dependency is declared
(Bioconductor/BiocContributions#166). No statistical result changes: with
cpgdirection installed, every call returns what it returned in 0.99.29.

* **cpgdirection is in `Imports`.** `cpg_gene_pairs()`,
  `cpgd_cpg_positions()` and `cpg_brain_bridge()` are imported with
  `importFrom()` and called directly. The run-time lookup of the package,
  its "not installed" branches and the install hints are removed.
* **`direction_source = "auto"` in `dmsa_frame()` and `map = "auto"` in
  `dmsa_mediate()`, `dmsa_modmed()`, `dmsa_transmit()` and
  `dmsa_concordance()` now always mean cpgdirection pairs.** Before, they
  fell back to a bundled snapshot when cpgdirection was not installed.
  `direction_source = "bundled"` and `map = "alpha"` still select the bundled
  Alpha snapshot.
* **`dmsa_probe_coords(probes)`**, called with probe ids alone, always reads
  the positions from cpgdirection.
* The bundled cascade snapshot `coverage_v6_cpgdirection.csv.gz` is no longer
  read at run time. It stays in `inst/extdata` as the frozen record of the
  pair path for the Alpha cascade.
* Tests call cpgdirection directly. The skips for an absent cpgdirection are
  gone, and the test of the "not installed" error is removed with the error.
  The live test of the probe-QC note now analyses the oxytocin system
  (cg25140571, OXTR), which carries a direction under every cpgdirection
  build; its former HPA probe has none with the cpgdirectionData 0.99.7
  lookups.

# dmsa 0.99.29

Changes for the second round of the Bioconductor review
(Bioconductor/BiocContributions#166). No statistical result changes: every
seeded call returns what it returned in 0.99.28.

* **`dmsa_frame(beep =)` now defaults to `FALSE`.** Ask for the completion
  sound with `beep = TRUE`.
* **One rule for random numbers.** In every function with a `seed`
  argument, an integer seed makes the draws reproducible and leaves the
  session's random-number state unchanged; `seed = NULL` draws from the
  session's stream and advances it, as `sample()` does. Before,
  `dmsa_omnibus()`, `dmsa_change()` and `dmsa_power_surface()` restored the
  session's state under `seed = NULL` and the other functions did not.
* **`dmsa_probe_coords(url =)` caches the download with BiocFileCache** in
  `tools::R_user_dir("dmsa", "cache")` when BiocFileCache is installed (new
  in Suggests), and in that folder as a plain file otherwise. A directory
  given as `cache =` is used as a plain folder.
* **`dmsa_reference_csv()` reports its summary as a message**, so
  `quiet = TRUE` or `suppressMessages()` silences it.
* **Runnable examples** for `dmsa_coverage()`, `dmsa_plot_locus_gviz()`
  (when Gviz is installed) and `dmsa_polarity_fetch()` (the selection step;
  the fetch itself needs the network and stays in `\donttest{}`).
* Code: no `<<-`; `seq_len()` for fixed ranges; condition messages built
  without `paste()`; internal process references removed from code
  comments.
* NEWS condensed: the pre-release series is summarized below.

# dmsa 0.99.0 to 0.99.28 (pre-release series, August to November 2026)

* **Directions.** `dmsa_align()` aligns probe effects to the direction of
  their effect on gene expression. Directions come from
  `cpgdirection::cpg_gene_pairs()` when cpgdirection is installed, and
  otherwise from bundled genome-wide maps for blood and nasal epithelium
  (`dmsa_directions()`), rebuilt from the cpgdirectionData lookups in 0.99.23
  and 0.99.27. When the direction table carries cpgdirection's validated
  accuracy (`best_accuracy`), P(d = +1) is taken from it (0.99.21). A CpG
  keeps every gene it pairs with (0.99.16).
* **The two-call interface.** `dmsa_frame()` declares the analysis (data,
  biological selection, outcomes or predictors, covariates, exchangeability
  blocks with no default, outcome family per outcome, methylation scale and
  missing-data policy); `dmsa_report()` runs it and writes `tables/`,
  `figures/` and `summary.md`, with a QC ledger of every component that
  failed or fell back, locus panels for named genes, and one overview panel
  per system. Moderation runs in addition to the main analysis.
* **Naming rule.** A unit is named by its dependence-calibrated
  Benjamini-Hochberg q within its level-local family (0.99.19); the union and
  omnibus tiers confirm, and the any-lens rule is reported beside it.
* **Path methods.** `dmsa_mediate()`, `dmsa_modmed()` (general moderated
  mediation over observed and latent roles, 0.99.12), `dmsa_transmit()` and
  `dmsa_concordance()` (0.99.14), with a heteroscedasticity-consistent
  errors-in-variables permutation pivot and permutation strata (0.99.13), and
  reported through `dmsa_report()` (0.99.17).
* **Planning.** `dmsa_power_modmed()`, `dmsa_n_modmed()`,
  `dmsa_power_slope()`, `dmsa_n_slope()`, `dmsa_power_transmit()`,
  `dmsa_power_concordance()`, `dmsa_power_exposure()` and
  `dmsa_power_surface()` (0.99.15).
* **Longitudinal change.** `dmsa_change()` (inference hardened in 0.99.18).
* **Inputs.** `dmsa_import()` reads the output of common preprocessing
  pipelines (0.99.7; vignette "One door in").
* **The p-dance test.** `dmsa_pdance()` (0.99.1).
* **Bundled Project Alpha reference.** Gene-system map, polarity table with
  a source and review flag on every row, and the system > module > gene >
  probe selection cascade; the Alpha cascade direction snapshot was rebuilt
  from cpgdirection 1.1.0 in 0.99.28.
* **Bioconductor checks.** Runnable examples, no `T`/`F`, and
  `withr::local_seed()` in place of `set.seed()` (0.99.24 and 0.99.25,
  `withr (>= 3.0.3)`).

Versions numbered 1.x were development builds before the Bioconductor
submission and are not listed.
