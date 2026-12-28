# Probe genomic coordinates, without Bioconductor

Called with probe ids alone, reads them from
[`cpgdirection::cpgd_cpg_positions()`](https://rdrr.io/pkg/cpgdirection/man/cpgd_cpg_positions.html) -
the package the direction calls `d` come from, which dmsa imports. Given
`file` or `url` instead, reads any delimited manifest with base R. No
annotation packages either way.

## Usage

``` r
dmsa_probe_coords(
  probes,
  file = NULL,
  url = NULL,
  cache = NULL,
  probe_col = c("probeID", "Probe_ID", "probe", "IlmnID", "Name", "cpg", "cpg_id"),
  chr_col = c("CpG_chrm", "chrm", "chr", "CHR", "seqnames", "chromosome"),
  pos_col = c("CpG_beg", "start", "pos", "MAPINFO", "position", "CpG_end")
)
```

## Arguments

- probes:

  Character vector of probe ids to look up.

- file:

  Path to a local manifest (plain text or `.gz`). Takes precedence over
  `url`.

- url:

  URL of a plain-text manifest to download once. Public Infinium
  manifests in tsv form are published by the Zhou lab
  (<https://zwdzwd.github.io/InfiniumAnnotation>); any file with a probe
  column and chromosome and position columns will do.

- cache:

  Where to keep the downloaded manifest, so the download happens once.
  `NULL` (default) uses a BiocFileCache in
  `tools::R_user_dir("dmsa", "cache")` when BiocFileCache is installed,
  and that directory as a plain folder otherwise. A directory given here
  is used as a plain folder.

- probe_col, chr_col, pos_col:

  Column names in the manifest. Defaults cover the common spellings; if
  they are not found the function lists the columns it did find rather
  than guessing.

## Value

data.frame with `probe`, `chr`, `pos`, restricted to `probes` and in
that order. Probes not found come back with `NA`, which
[`dmsa_plot_locus()`](https://teindor.github.io/dmsa/reference/dmsa_plot_locus.md)
handles.

## See also

[`dmsa_plot_locus`](https://teindor.github.io/dmsa/reference/dmsa_plot_locus.md),
which needs none of this.

## Examples

``` r
## from a manifest you already have (a three-probe stand-in here)
f <- tempfile(fileext = ".tsv")
utils::write.table(data.frame(probeID = c("cg00000029", "cg00000108",
                                          "cg00000109"),
                              CpG_chrm = c("chr16", "chr3", "chr3"),
                              CpG_beg = c(53434200L, 37417715L, 172198247L)),
                   f, sep = "\t", quote = FALSE, row.names = FALSE)
dmsa_probe_coords(c("cg00000029", "cg00000109"), file = f)
#> matched 2 of 2 probes from file2435121192a.tsv
#>        probe chr       pos
#> 1 cg00000029  16  53434201
#> 2 cg00000109   3 172198248
## dmsa_probe_coords(probes) alone reads the full EPIC v2 positions from
## cpgdirection, with no file; url = "<manifest URL>" downloads a
## published manifest once into a cache.
```
