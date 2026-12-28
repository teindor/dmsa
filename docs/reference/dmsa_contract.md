# Declare one frame's analysis contract

The path functions that join two frames
([`dmsa_transmit`](https://teindor.github.io/dmsa/reference/dmsa_transmit.md))
or read one frame in two roles
([`dmsa_concordance`](https://teindor.github.io/dmsa/reference/dmsa_concordance.md))
take each frame as a contract: the data, the methylation matrix, the
structural covariates (fixed effects of the equations), the technical
terms residualised from every score before measurement, the sex column,
the chip column and the tissue the direction map is resolved for.
Measurement rule v1.2 adds the sex column and the array's global mean
M-value to both lists; `sex = NULL` or `global_mean = FALSE` switch that
off.

## Usage

``` r
dmsa_contract(
  data,
  methylation = NULL,
  covariates = character(),
  measure_covariates = NULL,
  sex = NULL,
  global_mean = TRUE,
  chip = NULL,
  block = NULL,
  strata = NULL,
  tissue = "blood",
  beta_input = TRUE
)
```

## Arguments

- data:

  data.frame (or a `dmsa_import`): ids, phenotypes, covariates and -
  unless `methylation` is given - the cg-site columns.

- methylation:

  optional numeric matrix of methylation values (rows as in `data`,
  columns named by CpG id).

- covariates:

  structural covariates: fixed effects of every equation.

- measure_covariates:

  technical terms residualised from the module, gene and probe scores
  before measurement; `NULL` = the structural covariates (as
  `dmsa_modmed`).

- sex:

  the sex column (added to both lists under rule v1.2).

- global_mean:

  add the global mean M-value to both lists (rule v1.2). When the probes
  of the analyzed systems make up 5% or more of those columns the call
  warns: the term then removes part of the signal.

- chip:

  the chip / BeadChip column: (1 \| chip) by REML quasi-demeaning.

- block:

  exchangeability blocks for the permutation (family id).

- strata:

  permutation strata.

- tissue:

  the tissue the cpgdirection map is resolved for.

- beta_input:

  `TRUE` when the methylation values are beta values.

## Value

a `dmsa_contract` list.

## Examples

``` r
## one frame's contract: 16 samples on two chips, three probes
set.seed(1)
probes <- c("cg00052046", "cg00176879", "cg00308631")
dat <- data.frame(age = rnorm(16), sex = rep(1:2, 8),
                  chip = factor(rep(1:2, each = 8)))
M <- matrix(plogis(rnorm(16 * 3)), 16, 3, dimnames = list(NULL, probes))
ct <- dmsa_contract(dat, methylation = M, covariates = "age", sex = "sex",
                    chip = "chip")
class(ct)
#> [1] "dmsa_contract"
ct[c("covariates", "sex", "global_mean", "chip", "tissue")]
#> $covariates
#> [1] "age"
#> 
#> $sex
#> [1] "sex"
#> 
#> $global_mean
#> [1] TRUE
#> 
#> $chip
#> [1] "chip"
#> 
#> $tissue
#> [1] "blood"
#> 
## ?dmsa_transmit and ?dmsa_concordance show contracts in use
```
