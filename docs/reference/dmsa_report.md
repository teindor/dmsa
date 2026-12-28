# Deliver a DMSA analysis: figures, tables and summary.md

The second call of the two-call interface. Handed a `dmsa_frame` it runs
the frame and writes the report. Handed the result of one of the
structural methods -
[`dmsa_mediate`](https://teindor.github.io/dmsa/reference/dmsa_mediate.md),
[`dmsa_modmed`](https://teindor.github.io/dmsa/reference/dmsa_modmed.md),
[`dmsa_transmit`](https://teindor.github.io/dmsa/reference/dmsa_transmit.md),
[`dmsa_concordance`](https://teindor.github.io/dmsa/reference/dmsa_concordance.md) -
it writes the same three things for that result: `tables/` (csv, html
and, with gt, docx), `figures/` and `summary.md`, which opens with the
call that produced them. Nothing is recomputed: every number written is
one the method already estimated. For a binary outcome
(`outcome_type = "binary"`) the report adds the table `outcome` (event,
counts, prevalence, fitted risks outside 0 to 1), marks the scale of
every path in `paths`, and says in the summary that the paths into the
outcome are risk differences.

## Usage

``` r
dmsa_report(frame, ...)

# S3 method for class 'dmsa_modmed'
dmsa_report(
  frame,
  outdir = ".",
  overwrite = FALSE,
  plot_type = c("png", "pdf"),
  table_type = c("docx", "html", "rtf"),
  palette = "viridis",
  ...
)

# S3 method for class 'dmsa_mediate'
dmsa_report(
  frame,
  outdir = ".",
  overwrite = FALSE,
  plot_type = c("png", "pdf"),
  table_type = c("docx", "html", "rtf"),
  palette = "viridis",
  ...
)

# S3 method for class 'dmsa_transmit'
dmsa_report(
  frame,
  outdir = ".",
  overwrite = FALSE,
  plot_type = c("png", "pdf"),
  table_type = c("docx", "html", "rtf"),
  palette = "viridis",
  ...
)

# S3 method for class 'dmsa_concordance'
dmsa_report(
  frame,
  outdir = ".",
  overwrite = FALSE,
  plot_type = c("png", "pdf"),
  table_type = c("docx", "html", "rtf"),
  palette = "viridis",
  ...
)

# S3 method for class 'dmsa_frame'
dmsa_report(frame, progress = NULL, beep = NULL, overwrite = FALSE, ...)
```

## Arguments

- frame:

  A `dmsa_frame`, or the result of a structural method.

- ...:

  Passed to the method.

- outdir:

  Where to write (methods only; the frame carries its own `outdir`).
  Refuses to overwrite an existing report unless `overwrite = TRUE`.

- overwrite:

  Replace an existing report in \`outdir\`? Default FALSE: a directory
  that already holds DMSA output is refused rather than silently
  overwritten.

- plot_type, table_type, palette:

  Output options for the method reports (the frame supplies its own).

- progress:

  Show a 0-100 value declared on the frame, which itself defaults to
  [`interactive()`](https://rdrr.io/r/base/interactive.html).

- beep:

  Completion sound. `NULL` (default) takes the frame's value. `TRUE` is
  beepr sound 8; a number picks another; `FALSE` is silent. Without
  beepr installed this is a no-op.

## Value

For a frame, the report object it has always returned; for a structural
result, an invisible list of what was written.

## Details

For a `dmsa_frame` this is call 2 of the two-call interface: it runs
each requested level x outcome with the locked statistics, applies
correction ONLY within level-local families, runs the always-on
brain-bridge post-hoc on surviving probes, and writes everything under
`frame$outdir`.

## Examples

``` r
set.seed(1)
map <- data.frame(gene = rep(c("NR3C1", "FKBP5"), each = 2), system_id = 1L,
                  system = "HPA axis", probe = paste0("cg0", 1:4),
                  column = paste0("cg0", 1:4), best_direction = c(-1, 1, -1, 1),
                  p_plus = c(.1, .9, .1, .9))
dat <- data.frame(anx = rnorm(40), cov1 = rnorm(40), cID = rep(1:20, each = 2))
## methylation tracks anxiety in each probe's own expression direction
for (i in 1:4)
  dat[[map$column[i]]] <- plogis(rnorm(40) + .6 * dat$anx * map$best_direction[i])

## everything lands under outdir; figures and tables are switched off here
## only to keep the example quick
fr <- dmsa_frame(dat, map = map, outcome = "anx", covariates = "cov1",
                 B = 49, seed = 1, outdir = tempfile(),
                 plots = FALSE, tables = FALSE)
#> dmsa_frame(): no exchangeability blocks declared (blocks = NULL) - the permutation null treats every row as independent. Make sure this is intended: if any participant contributes more than one row (couples, family members, repeated measures), pass blocks = "<id column>"; if every row is a different person, nothing to do.
r <- dmsa_report(fr)
#> system level SKIPPED: no polarity entry in the active reference matches the chosen systems.
#>   A system score needs each gene's sign against the system's activation tone.
#>   Weighting every gene +1 would report a purely activating system whatever the biology says, so it is not done.
#>   Gene and probe levels are unaffected. Supply polarity with your reference to enable the system level.
#> DMSA report written to:
#>   /private/var/folders/yd/5vhpvlls31x18db51sk7y_zh0000gn/T/RtmpE5L2NN/file24357516d8b9
#>   0 figure(s), 0 table(s), summary.md
#>   1 report component(s) failed or fell back - see tables/qc_report.csv and the 'Report QC' section of summary.md (the analysis itself is unaffected)
r$results[, c("level", "unit", "n_probes", "p_omnibus")]
#>              level  unit n_probes p_omnibus
#> anx gene 1.1  gene FKBP5        2      0.02
#> anx gene 1.2  gene NR3C1        2      0.02
```
