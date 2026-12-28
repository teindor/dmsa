# Aligned set scores, and the alternatives worth comparing against

The aligned projection is
[`dmsa_score()`](https://teindor.github.io/dmsa/reference/dmsa_score.md)'s,
restated for a matrix input and with optional winsorisation. The other
three are what competing methods implicitly use, returned so that the
comparison can be run rather than argued.

## Usage

``` r
dmsa_scores(
  M,
  alignment,
  method = c("expected", "fixed"),
  winsor = 3,
  flavours = c("aligned", "mean", "pc1", "blind"),
  weighting = c("combined", "reliability", "flat"),
  w_floor = 1.5
)
```

## Arguments

- M:

  Numeric matrix, samples x probes, on the analysis scale (M-values).
  Columns are standardised internally.

- alignment:

  A
  [`dmsa_align()`](https://teindor.github.io/dmsa/reference/dmsa_align.md)
  result for the same probes in the same order, or a numeric vector of
  multipliers.

- method:

  `"expected"` uses `2*p_s_plus - 1`; `"fixed"` uses `s`.

- winsor:

  Winsorise each probe at this many MADs first; `NULL` disables. 3 is
  the default because it won the positive-control estimator grid -
  outliers otherwise dominate the composite.

- flavours:

  Which projections to return. `aligned` is DMSA's;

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
  zero influence. Ignored when `weighting = "flat"`. `mean` is the
  unweighted mean z that "averaging the gene set" means; `pc1` is the
  regional principal component (DMRPC-style), oriented by the alignment
  so its sign stays interpretable; `blind` is mean `|z|`, the sign-blind
  control.

## Value

data.frame of standardised scores, one column per flavour.

## See also

[`dmsa_score`](https://teindor.github.io/dmsa/reference/dmsa_score.md)
for the single aligned vector on a data.frame,
[`dmsa_model`](https://teindor.github.io/dmsa/reference/dmsa_model.md)
for the upper-level model.

## Examples

``` r
## a user direction table for one gene's six probes, aligned, then scored
set.seed(1)
dcall <- data.frame(cpg = sprintf("cg%08d", 1:6),
                    d = c(1, -1, 1, -1, -1, 1),
                    p_plus = c(0.9, 0.1, 0.8, 0.2, 0.15, 0.85))
al <- dmsa_align(dcall, genes = rep("G1", 6), level = "gene")
M <- matrix(rnorm(40 * 6), 40, 6, dimnames = list(NULL, dcall$cpg))
S <- dmsa_scores(M, al)
head(S)
#>      aligned       mean        pc1       blind
#> 1 -0.5637393 -0.5340472 -0.2478580 -1.18723250
#> 2  0.4628753  0.8473160 -0.7537803 -0.12352364
#> 3 -0.2261027  1.2147666  0.1879505  0.42789725
#> 4 -0.8085212  0.3179587 -0.9475496  0.32658096
#> 5  0.2186787 -0.9662468  0.1423147  0.01424317
#> 6 -0.3938294  1.3881452 -1.5223115  1.81480723
```
