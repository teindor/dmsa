# Import a preprocessing pipeline's result for DMSA

Takes the end object of any mainstream methylation preprocessing
pipeline (minfi, sesame, meffil, ewastools, ChAMP, RnBeads, methylprep -
see Details) and returns a `dmsa_import` object holding a
samples-by-probes beta matrix and an aligned phenotype data.frame. Pass
the result straight to
[`dmsa_frame`](https://teindor.github.io/dmsa/reference/dmsa_frame.md)
as its first argument.

## Usage

``` r
dmsa_import(x, ...)

# S3 method for class 'matrix'
dmsa_import(
  x,
  pheno = NULL,
  align_by = NULL,
  values = c("auto", "beta", "m"),
  orientation = c("auto", "probes_rows", "probes_cols"),
  id = NULL,
  format = NULL,
  source = "matrix",
  ...
)

# S3 method for class 'data.frame'
dmsa_import(
  x,
  pheno = NULL,
  align_by = NULL,
  values = c("auto", "beta", "m"),
  orientation = c("auto", "probes_rows", "probes_cols"),
  id = NULL,
  format = NULL,
  source = "data.frame",
  ...
)

# S3 method for class 'character'
dmsa_import(x, ...)

# S3 method for class 'list'
dmsa_import(x, pheno = NULL, align_by = NULL, id = NULL, format = NULL, ...)

# Default S3 method
dmsa_import(
  x,
  pheno = NULL,
  align_by = NULL,
  values = c("auto", "beta", "m"),
  id = NULL,
  format = NULL,
  source = NULL,
  ...
)
```

## Arguments

- x:

  A pipeline result: a beta/M matrix in either orientation, a
  `data.frame` export (probes in the rownames or first column), a
  `SummarizedExperiment` (covers minfi's `GenomicRatioSet`, `MethylSet`
  and relatives without needing minfi), a list of sesame `SigDF`
  objects, or a path to a `.csv`/`.rds` file.

- ...:

  Passed between methods.

- pheno:

  Optional phenotype/sample sheet: a `data.frame`, or a path to a CSV.
  When `x` is a `SummarizedExperiment` its `colData` is used
  automatically unless `pheno` overrides it. When no phenotype is
  available at all, a one-column sheet holding the sample names is built
  so the object still works, and the print method says so.

- align_by:

  Name of the `pheno` column holding the array/sample identifiers that
  match the methylation sample names (e.g. `"Basename"` or
  `"Sample_Name"`). `NULL` (default) auto-detects: each character/factor
  column is tried literally, then with directory paths stripped (minfi
  sample sheets), then the `Sentrix_ID`/`Sentrix_Position` pair pasted
  with "\_". Ambiguity or failure is an error naming what was tried -
  never a silent guess.

- values:

  `"auto"` (default) detects the value scale: everything inside \[0, 1\]
  is treated as betas; anything outside as M-values, which are converted
  to betas via `2^m / (2^m + 1)` with a note. `"beta"` and `"m"`
  override the detection.

- orientation:

  `"auto"` (default) reads the dimension names: the axis whose names
  look like probe ids (`cg`/`ch.`/`rs` prefixes) is the probe axis.
  `"probes_rows"` and `"probes_cols"` override - required when a matrix
  has no dimnames on the probe axis.

- id, format:

  Optional study-shape declaration carried to the analysis step: the
  participant-id column in `pheno` and the declared `"wide"`/`"long"`
  format, exactly as in
  [`dmsa_design`](https://teindor.github.io/dmsa/reference/dmsa_design.md).
  Stored and printed; pass them on to
  [`dmsa_design()`](https://teindor.github.io/dmsa/reference/dmsa_design.md)/[`alpha_design()`](https://teindor.github.io/dmsa/reference/alpha_design.md)
  when modelling.

- source:

  Optional label naming the pipeline the object came from (`"minfi"`,
  `"sesame"`, ...). Cosmetic: shown by the print method and recorded in
  the object; auto-filled when detectable.

## Value

An object of class `dmsa_import`: a list with `data` (the aligned
phenotype data.frame), `methylation` (samples x probes beta matrix),
`source`, `values` (scale detected), `align` (how samples were matched),
`id`, `format` and `notes`.
[`dmsa_frame()`](https://teindor.github.io/dmsa/reference/dmsa_frame.md)
accepts it directly as its first argument.

## Examples

``` r
## a probes-x-samples beta matrix, the shape most pipelines produce
set.seed(1)
B <- matrix(runif(60), nrow = 6,
            dimnames = list(sprintf("cg%08d", 1:6), paste0("S", 1:10)))
ph <- data.frame(Sample_Name = paste0("S", 1:10), age = rnorm(10))
imp <- dmsa_import(B, pheno = ph)
imp
#> dmsa_import: 10 samples x 6 probes
#>   source:    matrix 
#>   values:    betas 
#>   alignment: matched on pheno column 'Sample_Name' 
#>   alpha map: 0 of 6 probes are Alpha-mapped
#>   note:      orientation: probe ids in rownames 
#>   next:      dmsa_frame(<this object>, outcome = ..., ...)
```
