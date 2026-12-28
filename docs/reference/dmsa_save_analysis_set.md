# Save the probes a frame actually analyses, annotated, as a CSV

One row per CpG x gene pair that entered the analysis: exactly the
probes
[`dmsa_frame()`](https://teindor.github.io/dmsa/reference/dmsa_frame.md)
selected after mapping, probe QC, replicate collapse and any
`cpgs_include`/`cpgs_exclude` filter. Each row carries the annotation
the frame resolved for it - gene, system, module, the direction call
with its evidence tier - plus genomic coordinates when the bundled
cascade covers the probe. Intended for the supplement of a paper and for
user validation; the same information, plus every pair that was *not*
used and why, is in the pair ledger (`frame$pair_ledger`, written by the
report as `tables/cpg_gene_pair_ledger.csv`).

## Usage

``` r
dmsa_save_analysis_set(frame, file = "analysis_set.csv")
```

## Arguments

- frame:

  A
  [`dmsa_frame`](https://teindor.github.io/dmsa/reference/dmsa_frame.md).

- file:

  Path of the CSV to write, or `NULL` to only return the table.

## Value

The analysis-set data frame, invisibly when `file` is given.

## Details

A report run writes this file automatically as
`tables/analysis_set.csv`; call this yourself to write it anywhere else,
or with `file = NULL` to get the table without writing.

## Examples

``` r
set.seed(1)
map <- data.frame(gene = "NR3C1", system_id = 1L, system = "HPA axis",
                  probe = c("cg01", "cg02"), column = c("cg01", "cg02"),
                  best_direction = c(-1, 1), p_plus = c(.1, .9))
dat <- data.frame(anx = rnorm(40), cov1 = rnorm(40),
                  cg01 = plogis(rnorm(40)), cg02 = plogis(rnorm(40)))
fr <- dmsa_frame(dat, map = map, outcomes = "anx", covariates = "cov1",
                 random_effects = NULL, B = 49, seed = 1, plots = FALSE,
                 tables = FALSE, summary = FALSE, progress = FALSE,
                 beep = FALSE, outdir = tempfile())
#> dmsa_frame(): no exchangeability blocks declared (blocks = NULL) - the permutation null treats every row as independent. Make sure this is intended: if any participant contributes more than one row (couples, family members, repeated measures), pass blocks = "<id column>"; if every row is a different person, nothing to do.
dmsa_save_analysis_set(fr, file = NULL)
#>   probe  gene   system direction p_plus1 direction_source
#> 1  cg01 NR3C1 HPA axis        -1     0.1          bundled
#> 2  cg02 NR3C1 HPA axis         1     0.9          bundled
```
