# Select CpG measurement columns by name pattern

Returns the CpG-site column names of `x` that survive an include/exclude
filter on the NAMES. Patterns are fixed substrings (not regular
expressions), matched case-sensitively; a column survives `include` if
it contains ANY of the include patterns, and is then removed by
`exclude` if it contains ANY of the exclude patterns. Only CpG-site
columns (names starting `cg...`) are considered - outcomes and
covariates are never touched. The same filter is available directly
inside
[`dmsa_frame()`](https://teindor.github.io/dmsa/reference/dmsa_frame.md)
as `cpgs_include` / `cpgs_exclude`.

## Usage

``` r
dmsa_cpg_columns(x, include = NULL, exclude = NULL)
```

## Arguments

- x:

  A data.frame, a matrix, or a character vector of column names.

- include:

  Optional character vector of fixed substrings; keep only CpG columns
  containing at least one. `NULL` keeps all.

- exclude:

  Optional character vector of fixed substrings; drop CpG columns
  containing at least one. Applied after `include`.

## Value

Character vector of surviving CpG column names.

## Examples

``` r
cols <- c("cg00247334_BC21_T4_OXTR",
          "cg00247334_BC21_maternal_T1_OXTR",
          "cg00247334_BC21_paternal_T1_OXTR",
          "EPDS_Total_T4")
## the child's probes: "not the parents'"
dmsa_cpg_columns(cols, exclude = c("_maternal", "_paternal"))
#> [1] "cg00247334_BC21_T4_OXTR"
## the mother's probes
dmsa_cpg_columns(cols, include = "_maternal")
#> [1] "cg00247334_BC21_maternal_T1_OXTR"
```
