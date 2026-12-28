# The direction calls DMSA ships with

Returns per-probe methylation-to-expression direction calls from the
maps bundled with dmsa, so an alignment can be built without obtaining a
direction resource separately.

## Usage

``` r
dmsa_directions(probes = NULL, genes = NULL, tissue = "blood")
```

## Arguments

- probes:

  Character vector of CpG identifiers. `NULL` (default) returns the
  whole map.

- genes:

  Optional character vector restricting the result. Either one gene per
  entry of `probes`, selecting those specific pairs, or a shorter vector
  naming genes to keep.

- tissue:

  Which bundled layer: `"blood"` (default) or `"epithelium"`. See
  Details for how to choose.

## Value

A `data.frame` with `probe`, `gene`, `d` (`-1` or `+1`), `p_plus` (the
probability the direction is `+1`) and `tier` (evidence grade). The
map's provenance and version are attached as the `"dmsa_direction_map"`
attribute.

## Details

Two layers of `cpgdirection` are bundled, each restricted to the
probe-gene pairs that carry an actual call. About two in three blood
rows and half the nasal rows of the full tables abstain, and an
abstention cannot be aligned to, so those rows are not shipped - which
is why the reduction costs nothing DMSA could have used.

- `"blood"`:

  Whole blood: 720,029 pairs over 314,314 probes and 6,811 genes. The
  externally validated layer, and the right calls for an
  immune-dominated sample - adult saliva by passive drool runs about 82
  immune.

- `"epithelium"`:

  Nasal epithelium: 625,937 pairs over 270,449 probes and 4,574 genes.
  The right calls for an epithelium-dominated sample - neonatal and
  infant buccal swabs run .89 to 1.00 epithelial, where blood calls
  would be the wrong tissue.

Choose the layer by what the sample is made of, not by what it is
called. The failure mode this guards against is quiet: an epithelial
sample scored against immune-derived calls reports full coverage while
every direction is drawn from the wrong tissue.

The brain bridge, the SMR causal layer, the remaining tissues and the
full 3.3M-pair table live in `cpgdirection`
([doi:10.5281/zenodo.22024185](https://doi.org/10.5281/zenodo.22024185)
), which remains the complete resource.

Map version 2026.11c is built from the cpgdirectionData 0.99.7 lookups,
in which every gene name resolves to one Ensembl gene, at a strand-aware
hg19 TSS, and the tissue models are retrained on harmonized pools. It
replaces 2026.11 (the 0.99.5 lookups), whose training pools held
wrong-end distances for Framingham's minus-strand genes and counted one
gene's several names as several genes; 2026.11 in turn replaced 2026.08,
whose lookups paired 84,117 blood and 15,313 epithelium rows with a gene
on another chromosome.

A probe may map to more than one gene - a median of two, up to seven -
and every mapped pair is returned, because which gene a probe is read
against is a modelling decision rather than a lookup.

## Examples

``` r
# What the bundled blood map knows about one gene's probes.
avp <- dmsa_directions(genes = "AVP")
nrow(avp)
#> [1] 305
head(avp, 3)
#>        probe gene  d p_plus tier
#> 1 cg00052046  AVP -1 0.2818    A
#> 2 cg00176879  AVP -1 0.0956    A
#> 3 cg00308631  AVP -1 0.3326    A

# Coverage of a probe set you care about.
probes <- c("cg00000029", "cg00000165", "not_a_real_probe")
got <- dmsa_directions(probes)
got
#>        probe       gene d p_plus tier
#> 1 cg00000029 AC007342.3 1 0.8539    A
#> 2 cg00000029      AKTIP 1 0.8015    A
#> 3 cg00000029       RBL2 1 0.6699    A
#> 4 cg00000165  LOC149351 1 0.4660    B

# The layers are not nested: each calls pairs the other declines to call,
# so coverage of the same probe set differs by tissue.
dmsa_directions(probes, tissue = "epithelium")
#>        probe         gene  d p_plus tier
#> 1 cg00000029 LOC102723373 -1  0.201    B

# Provenance travels with the map.
attr(dmsa_directions(), "dmsa_direction_map")[c("tissue", "version")]
#> $tissue
#> [1] "blood"
#> 
#> $version
#> [1] "2026.11c"
#> 
```
