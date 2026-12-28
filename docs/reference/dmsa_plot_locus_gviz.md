# The locus panel drawn by Gviz

The same probes and the same gene model as
[`dmsa_plot_locus`](https://teindor.github.io/dmsa/reference/dmsa_plot_locus.md),
handed to Gviz instead of drawn here. Use this when you want what Gviz
gives and this package does not: a real cytoband ideogram, transcript
collapsing, and the ability to stack any other `GdObject` you already
build - CpG islands, ATAC peaks, ChIP tracks, conservation - in the same
coordinate frame.

## Usage

``` r
dmsa_plot_locus_gviz(
  probes,
  gene = "",
  gene_model = NULL,
  chrom = NA,
  genome = "hg38",
  extra = list(),
  ideogram = FALSE,
  file = NULL,
  width = 1800,
  height = 1100,
  res = 190
)
```

## Arguments

- probes:

  Data frame with `probe`, `pos`, `b`, and optionally `d`, `p`, `chr` -
  the same frame
  [`dmsa_plot_locus()`](https://teindor.github.io/dmsa/reference/dmsa_plot_locus.md)
  takes.

- gene:

  Gene symbol, used for the title and the model lookup.

- gene_model:

  A `dmsa_gene_model`, or `TRUE` to fetch one.

- chrom:

  Chromosome, e.g. `"chr5"`. Taken from the model or the probes when
  absent.

- genome:

  Genome label passed to Gviz, default `"hg38"`.

- extra:

  A list of further Gviz tracks to stack under the model.

- ideogram:

  Draw the cytoband ideogram. Needs network on first use, as Gviz
  fetches the band table from UCSC.

- file:

  Optional PNG path.

- width, height, res:

  PNG geometry.

## Value

Invisibly, the list of tracks plotted.

## Details

Gviz, GenomicRanges and IRanges are Suggests, not dependencies. This
function errors with the install line if they are absent; everything
else in the package keeps working without them.

## See also

[`dmsa_plot_locus`](https://teindor.github.io/dmsa/reference/dmsa_plot_locus.md)
for the dependency-free panel.

## Examples

``` r
## Needs Gviz, GenomicRanges and IRanges (Suggests); the gene model comes
## from a table and the ideogram is off, so nothing goes to the network.
if (requireNamespace("Gviz", quietly = TRUE) &&
    requireNamespace("GenomicRanges", quietly = TRUE) &&
    requireNamespace("IRanges", quietly = TRUE)) {
  gm <- dmsa_gene_model("AVP", source = "table", table = data.frame(
    gene = "AVP", gene_id = "ENSG00000101200", chr = "chr20",
    gene_start = 3082556, gene_end = 3084724, strand = "-",
    transcript = "ENST00000380293", transcript_biotype = "protein_coding",
    canonical = TRUE, feature = c("utr5", "cds", "cds", "utr3"),
    start = c(3084665, 3084555, 3082700, 3082556),
    end   = c(3084724, 3084664, 3082802, 3082699),
    exon_rank = c(1, 1, 3, 3), source = "gff", genome = "hg38"))
  probes <- data.frame(probe = paste0("cg", 1:5), chr = "chr20",
                       pos = c(3082600, 3082750, 3083050, 3084600, 3084700),
                       b = c(-.04, .02, .03, -.05, -.06), se = rep(.015, 5),
                       d = c(-1, 1, 1, -1, -1), p = c(.01, .3, .04, .002, .001))
  dmsa_plot_locus_gviz(probes, gene = "AVP", gene_model = gm,
                       file = tempfile(fileext = ".png"))
}
#> Warning: replacing previous import ‘S4Arrays::makeNindexFromArrayViewport’ by ‘DelayedArray::makeNindexFromArrayViewport’ when loading ‘SummarizedExperiment’
```
