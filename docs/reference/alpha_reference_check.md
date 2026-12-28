# Integrity of the bundled Alpha biological reference

Derives the system, module and gene counts from the shipped file and
checks the reference is well formed: every gene in exactly one system
and module, no probe-derived filtering, and polarity either curated or
explicitly unresolved. Counts are DERIVED, never asserted against
literals.

## Usage

``` r
alpha_reference_check(verbose = TRUE)
```

## Arguments

- verbose:

  Print the report? Default TRUE.

## Value

Invisibly, a list with the derived counts and the check results.

## Examples

``` r
alpha_reference_check(verbose = FALSE)$counts
#> systems modules   genes    rows 
#>      30     187    1282    1282 
```
