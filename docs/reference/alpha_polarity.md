# Alpha panel gene -\> system-activation polarity (bundled)

Curated w_g per gene: +1 gene product increases the system's activation
tone, -1 decreases it (e.g. NR3C1 in the HPA axis: more GR = stronger
negative feedback = LOWER axis tone), 0 = not on the activation axis
(readouts, specificity controls, ambiguous).

## Usage

``` r
alpha_polarity()
```

## Value

data.frame with system_id, system, gene, w_g, role, confidence and, for
the 2026c table, module, w_g_source, anchor, evidence and citation. The
`"status"` attribute is `"audited"` or `"draft"`.

## Details

Returns the audited 2026c table: 1,234 genes across all 30 systems. A
legacy 115-gene draft covering six systems also ships, and is used only
as a fallback if the 2026c file is missing from the installation.

The 2026c table is why a system-level alignment works at all: an
`alpha_polarity()` that covered only six systems made
`dmsa_align(level = "system")` fail on most of the panel, since a gene
with no w_g entry stops the alignment by design.

## Examples

``` r
pol <- alpha_polarity()
nrow(pol)
#> [1] 1234
head(pol[, c("system", "gene", "w_g", "role")], 4)
#>                         system   gene w_g                role
#> 1 Oxytocin, vasopressin & CICR    AVP   1     driver-adjacent
#> 2 Oxytocin, vasopressin & CICR AVPR1A   1     driver-adjacent
#> 3 Oxytocin, vasopressin & CICR AVPR1B   1     driver-adjacent
#> 4 Oxytocin, vasopressin & CICR  AVPR2   0 specificity-control
# CRH drives the HPA axis (w_g = +1); NR3C1 is its brake, so more GR means
# stronger negative feedback and LOWER axis tone (w_g = -1)
pol[pol$gene %in% c("CRH", "NR3C1") & pol$system_id == 2,
    c("gene", "w_g", "role")]
#>      gene w_g   role
#> 94    CRH   1 driver
#> 120 NR3C1  -1  brake
```
