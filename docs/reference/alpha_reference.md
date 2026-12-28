# The bundled Project Alpha biological reference

Reads the audited 2026c gene codebook that ships with the package and
returns it as a
[`dmsa_reference`](https://teindor.github.io/dmsa/reference/dmsa_reference.md):
one row per gene within its system and module, with the curated
gene-to-system polarity attached.

## Usage

``` r
alpha_reference(modules = NULL)
```

## Arguments

- modules:

  Optional data.frame with `system_id`, `gene`, `module_id`, `module` to
  add a module layer (e.g. the HPA H / P / A / negative-feedback split).

## Value

A `dmsa_reference`.

## Details

The reference is BIOLOGICAL - it defines `system > module > gene` and
stops there. Which CpGs exist is a property of the methylation data a
user supplies, not of the biology, so a gene with no probe in any
particular cohort still belongs to its system here. Genes with no
curated polarity are left UNRESOLVED; they are never silently treated as
`+1`.

## Examples

``` r
ref <- alpha_reference()
ref
#> dmsa reference: Project Alpha (2026c, biological) (2026c)
#>   1282 genes across 30 systems, 187 modules
#>   polarity: 1234 gene-system pairs, signed +-1 (583 activating, 291 braking, 360 off-axis)
#>   anchors: curated (209 genes)
#>   note: biological reference: system > module > gene. Genes with no curated polarity are UNRESOLVED (w_g absent), never treated as +1. Polarity remains a DRAFT pending per-gene citations.
# the polarity dmsa_align() consumes for one system (2 = HPA axis)
head(dmsa_polarity_for(ref, "2"), 4)
#>         gene w_g
#> 91   ADCYAP1   1
#> 92 ADCYAP1R1   1
#> 93     ARNT2   0
#> 94       CRH   1
```
