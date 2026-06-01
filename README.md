# trackvizir

`trackvizir` plots sequence-track data (ChIP-seq, methylation, RNA-seq, gene
annotations, and so on) with [ggplot2]. The idea is that you compose tracks
with `+`, the same way you'd layer a ggplot, and then render or save the
result as a single stacked, aligned figure. If you've used ggplot2 before, the
pattern should feel familiar.

## Install

```r
# install.packages("remotes")
remotes::install_github("bjmt/trackvizir")
```

Dependencies (Bioconductor): `GenomicRanges`, `GenomicFeatures`, `IRanges`,
`rtracklayer`, `GenomeInfoDb`, `S4Vectors`. CRAN: `ggplot2`, `patchwork`,
`RcppRoll`, `scales`. Optional (`Suggests`): `Biostrings` (non-character
`genome` arguments to `track_dynseq()` / `track_seq()`), `png`
(`rasterize = TRUE`), `txdbmaker` (vignette).

## Quick start

```r
library(trackvizir)
library(GenomicRanges)

# Synthetic data (replace with your own bigWigs via read_bw() / read_bg()).
set.seed(1)
window <- GRanges("chr1", IRanges(1, 10000))
GenomeInfoDb::seqlengths(window) <- c(chr1 = 10000)
starts <- seq(1, 9991, by = 10)
scores <- sin(starts / 500) + rnorm(length(starts), sd = 0.2)
gr <- GRanges("chr1", IRanges(starts, starts + 9), score = scores)
GenomeInfoDb::seqlengths(gr) <- c(chr1 = 10000)

tg <- trackvizir(window, y.axis.hide = TRUE,
    y.ticks.labels.inside.hide = FALSE) +
  track_area   (gr, "area",     ylims = c(-2, 2), nbins = 400, bin.smooth.k = 5) +
  track_line   (gr, "line",     ylims = c(-2, 2), nbins = 400) +
  track_point  (gr, "points",   ylims = c(-2, 2), nbins = 200, point.size = 0.6) +
  track_lollipop(gr, "lollipop",ylims = c(-2, 2), nbins = 60) +
  track_bar    (gr, "bar",      ylims = c(-2, 2), nbins = 200) +
  track_density(gr, "density",                    nbins = 400) +
  vspace(0.2) +
  track_scalebar() +
  track_coords(rel.size = 0.5)

plot_tracks(tg)
# save_tracks(tg, "tracks.pdf", base_height = 6, base_width = 7)
```

For convenience, `ranges` also accepts a UCSC-style string, so you don't have
to build the GRanges by hand:

```r
trackvizir("chr1:1,000-10,000") + track_bar(gr)
```

## Multiple windows (horizontal facets)

If you pass a length-N GRanges (or character vector), every track expands into
N horizontal panels side by side. Panel widths default to proportional to
genomic width, which is usually what you want; you can override that with
`panel.rel.widths`, force equal sizing with `equal.panel.widths = TRUE`, or
tune the spacer between panels with `panel.gap` (set it to `0` for flush
panels).

```r
trackvizir(c("chr1:1-5,000", "chr1:8,000-10,000")) +
  track_bar(gr, "bar") +
  track_anno(txdb) +
  track_coords()
```

By default each panel auto-scales its y-axis to its own slice of the data. If
you'd rather set the limits yourself, pass `ylims` as a list of length-2 pairs
(one per panel):

```r
trackvizir(c("chr1:1-5,000", "chr1:8,000-10,000"),
    ylims = list(c(-2, 2), c(-5, 5))) +
  track_bar(gr)
```

A track that supplies its own `ranges = ...` is rendered independently of the
global ranges, which is handy when you want to zoom one row to a different
region. Note that column boundaries only align across rows whose ranges match.

## Gene annotations

For gene models, use `track_anno()` with a `TxDb`, either one you already have
from `GenomicFeatures` or one you build with `txdbmaker::makeTxDbFromGFF()`:

```r
txdb <- txdbmaker::makeTxDbFromGFF("annotations.gff3")
tg <- trackvizir(window) +
  track_anno(txdb) +
  track_coords()
plot_tracks(tg)
```

Each gene is labelled with its `gene_id` by default. The labels are
strand-aware out of the box (plus-strand names sit above their line,
minus-strand names below), but you can move them with `anno.text.position`
(`"strand"`, `"above"`, `"below"`, `"left"`, or `"right"`), add a gap between
the label and the gene with `anno.text.offset` (labels that spill past the
panel edge draw into the margin rather than clipping, and
`anno.stack.rel.height` controls how much headroom the gene band leaves for
them), nudge the alignment with
`anno.text.vjust` / `anno.text.hjust`, restyle them with the other
`anno.text.*` options, or turn them off entirely with `anno.text.hide = TRUE`.
If you'd rather label genes by something other than their `gene_id`, point
`anno.text.column` at any column of the `TxDb` (for example `"TXNAME"`):

```r
trackvizir(window) +
  track_anno(txdb, anno.text.position = "left", anno.text.offset = 0.03,
             anno.text.column = "TXNAME") +
  track_coords()
```

## Sequence and motif tracks

There are three sequence-aware tracks. `track_seq()` renders the underlying
DNA letters at a constant height; `track_dynseq()` scales each base by a
numeric score (positive points up, negative is flipped down); and
`track_logo()` draws a numeric matrix as a sequence logo at a fixed position.
These only really make sense at small zooms, where individual letters are wide
enough to read.

```r
# `genome` accepts a BSgenome, an XStringSet, or a named character vector.
dna <- c(chr1 = paste(sample(c("A","C","G","T"), 10000, TRUE), collapse = ""))

trackvizir("chr1:1-60") +
  track_seq(genome = dna, "seq") +
  track_logo(my_pwm, "logo", position = "chr1:20-30") +
  track_coords()
```

## Highlighting regions

```r
hl <- GRanges("chr1", IRanges(c(2000, 6000), c(3000, 7000)))
tg <- trackvizir(window, highlight.ranges = hl,
    highlight.colour = c("khaki", "forestgreen")) +
  track_bar(gr, "bar") +
  track_bar(gr, "no shading", highlight.hide = TRUE) +  # per-track opt-out
  track_coords()
plot_tracks(tg)
```

`highlight.ranges` can also be set per track, so you can shade a different
region on just one track (the per-track value replaces the global one for that
track only). For inline marks within a single track, `track_vline()` and
`track_hline()` draw vertical and horizontal dashed lines, and `track_box()`
draws rectangles; you'll usually want these via `overlay()`:

```r
sites <- GRanges("chr1", IRanges(c(2000, 5000, 7500), width = 1))
trackvizir(window) +
  overlay(track_bar(gr, "csRNA"),
          track_vline(sites, linetype = "dashed"),
          track_hline(c(-1, 1), colour = "red")) +
  track_coords()
```

## Overlaying tracks in one row

When you want two signals in the same panel (say a plus-strand and a
minus-strand area, drawn with some transparency so both stay visible),
`overlay()` collapses them into a single row:

```r
tg <- trackvizir(window) +
  overlay(
    track_area(gr_plus,  "+", colour.pos = "blue3", alpha = 0.5),
    track_area(gr_minus, "-", colour.pos = "red3",  alpha = 0.5),
    track.name = "+/- strand") +
  track_coords()
```

## Rasterizing dense tracks

Over wide windows, `track_density()`, `track_logo()`, or `track_dynseq()` can
produce enormous PDFs (and slow renders). To get around that, set `rasterize =
TRUE` (globally or per-track) and the data layers are rendered as an in-memory
PNG instead; highlights and `extra.ggplot` layers stay vector, so only the
heavy part is rasterized:

```r
trackvizir("chr1:1-10000000", rasterize = TRUE, rasterize.dpi = 300) +
  track_density(gr) +
  track_coords()
```

(This requires the `png` package.)

## Track types

| Constructor          | Use                                              |
| -------------------- | ------------------------------------------------ |
| `track_bar()`        | Per-bin bars (stranded or not)                   |
| `track_area()`       | Filled area plot                                 |
| `track_line()`       | Connected line over bin midpoints                |
| `track_smooth()`     | Loess-smoothed line + confidence ribbon          |
| `track_point()`      | Points at bin midpoints                          |
| `track_lollipop()`   | Stick + dot at each bin                          |
| `track_histo()`      | Single-strand histogram-style bars               |
| `track_density()`    | Single-row coloured tile strip                   |
| `track_hic()`        | Hi-C contact triangle from a `GInteractions`     |
| `track_pileup()`     | Stacked read alignments (`GRanges`/`GAlignments`) |
| `track_errorbar()`   | Vertical error bars (low/high columns)           |
| `track_linerange()`  | Error bars without caps                          |
| `track_pointrange()` | Point + range from low/mid/high columns          |
| `track_boxplot()`    | Per-bin boxplot across a `GRangesList`           |
| `track_violin()`     | Per-bin violin across a `GRangesList`            |
| `track_quantile()`   | Per-bin quantile ribbon + median line            |
| `track_anno()`       | Gene / exon model from a `TxDb`                  |
| `track_seq()`        | Per-bp letter strip (constant height)            |
| `track_dynseq()`     | Per-bp letters / bars scaled by score            |
| `track_logo()`       | Sequence logo from a numeric matrix              |
| `track_text()`       | Character labels at positions along the window   |
| `track_vline()`      | Vertical line at each `start()` (overlay-ready)  |
| `track_hline()`      | Horizontal line at each `y` (overlay-ready)      |
| `track_box()`        | Filled rectangle per range (overlay-ready)       |
| `track_coords()`     | Coordinate bracket (`style = "bracket"` or `"ticks"`) |
| `track_scalebar()`   | Labelled scale bar (e.g. "5 kb")                 |
| `overlay()`          | Render multiple tracks in a single row           |
| `vspace()`           | Vertical spacer (negative `rel.size` overlaps)   |

## Reading common file formats

For real data, the import helpers read bigWig or bedGraph files straight into
the GRanges objects the `track_*()` functions expect:

```r
csrna <- read_bw("plus.bw", "minus.bw", ranges = window, minusIsNegative = TRUE)
atac  <- read_bw("atac.bw", ranges = window)
bedgr <- read_bg("scores.bedGraph", ranges = window)
```

## Status

`trackvizir` is still under active development. Every track type listed above is
implemented now (the last reserved placeholders, `track_hic()` and
`track_pileup()`, have both landed). Contributions and suggestions are very
welcome.
