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
