# Coverage report: the reference vs the testable data

What the biological reference asked for, what the data at hand can test,
and why every discovered CpG x gene pair was or was not used. Only
available for frames built on the pair path
(`direction_source = "cpgdirection"`); a frame on the bundled snapshot
has no pair ledger and gets an error saying so.

## Usage

``` r
dmsa_coverage(frame, level = c("system", "gene", "pairs"))
```

## Arguments

- frame:

  A `dmsa_frame`.

- level:

  `"system"` (default): per-system counts - reference genes, testable
  genes, untestable genes, measurements, pairs, and the gene-level
  correction family size. `"gene"`: per-gene pair counts with the
  dominant reason unused pairs were abstained. `"pairs"`: the full pair
  ledger, one row per discovered CpG x gene pair.

## Value

A data.frame (invisible its print). For `"system"` the columns are
system_id, system, n_genes_reference, n_genes_testable,
n_genes_untestable, n_measurements, n_pairs_used, n_pairs_discovered,
family_size_gene (= n_genes_testable, the size of the maxT/minP family
at the gene level).

## Examples

``` r
## A three-CpG pair table stands in for cpgdirection::cpg_gene_pairs();
## the dmsa.pair_table option injects it in place of the live call.
pairs <- data.frame(cpg_id = sprintf("cg%07d", 1:3),
                    target_gene = c("NR3C1", "FKBP5", "CRH"),
                    best_direction = c(-1, 1, 1),
                    probability_plus1 = c(.05, .9, .9), usable = TRUE,
                    abstain_reason = NA_character_,
                    best_evidence = "smr_high", direction_tier = "S1")
set.seed(1)
d <- data.frame(y = stats::rnorm(40), age = stats::rnorm(40),
                cID = rep(1:20, each = 2))
for (cl in pairs$cpg_id) d[[cl]] <- stats::plogis(stats::rnorm(40))
old <- options(dmsa.pair_table = pairs)
f <- dmsa_frame(d, methylation = pairs$cpg_id,
                direction_source = "cpgdirection", outcome = "y",
                covariates = "age", blocks = "cID", chip = FALSE,
                B = 49, progress = FALSE, outdir = tempfile("dmsa_cov"))
options(old)
dmsa_coverage(f)
#> DMSA coverage - the reference vs the testable data
#>   CpGs: 3 submitted -> 3 mapped to reference genes, 0 mapped only outside the reference, 0 unmapped, 0 QC-excluded
#>   1 system(s); reference genes 52, testable here 3
#>   family_size_gene is the size of the gene-level maxT/minP family:
#>   it grows with coverage, so adjusted p-values are not comparable
#>   across versions or datasets with different coverage.
#> 
#>  system_id                               system n_genes_reference
#>          2 HPA axis & glucocorticoid signalling                52
#>  n_genes_testable n_genes_untestable n_measurements n_pairs_used
#>                 3                 49              3            3
#>  n_pairs_discovered family_size_gene n_genes_polarity_signed
#>                   3                3                       3
#>  n_genes_polarity_unresolved genes_polarity_unresolved
#>                            0                          
dmsa_coverage(f, level = "gene")
#>   system_id                               system  gene n_pairs n_used
#> 1         2 HPA axis & glucocorticoid signalling   CRH       1      1
#> 2         2 HPA axis & glucocorticoid signalling FKBP5       1      1
#> 3         2 HPA axis & glucocorticoid signalling NR3C1       1      1
#>   n_measurements testable main_reason_not_used
#> 1              1     TRUE                 <NA>
#> 2              1     TRUE                 <NA>
#> 3              1     TRUE                 <NA>
```
