# trackvizir

Plot sequence-track data (ChIP-seq, methylation, RNA-seq, gene annotations,
etc.) with [ggplot2]. Tracks are composed with `+` in the same style as
ggplot layers, then rendered or saved as a stacked, aligned figure.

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

# Synthetic data — replace with your bigWigs via read_bw() / read_bg().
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

`ranges` also accepts a UCSC-style string for convenience:

```r
trackvizir("chr1:1,000-10,000") + track_bar(gr)
```

## Multiple windows (horizontal facets)

Pass a length-N GRanges or character vector and every track expands to N
horizontal panels side by side. Panel widths default to proportional to
genomic width; override with `panel.rel.widths`, force equal sizing with
`equal.panel.widths = TRUE`, or tune the spacer between panels with
`panel.gap` (`0` for flush).

```r
trackvizir(c("chr1:1-5,000", "chr1:8,000-10,000")) +
  track_bar(gr, "bar") +
  track_anno(txdb) +
  track_coords()
```

Each panel auto-scales its y-axis to its own slice of the data by
default. Pass `ylims` as a list of length-2 pairs (one per panel) for
explicit per-panel limits:

```r
trackvizir(c("chr1:1-5,000", "chr1:8,000-10,000"),
    ylims = list(c(-2, 2), c(-5, 5))) +
  track_bar(gr)
```

A track that supplies its own `ranges = ...` is rendered independently
of the global ranges — useful for zooming one row to a different region.
Column boundaries only align across rows whose ranges match.

## Gene annotations

Use `track_anno()` with a `TxDb` from `GenomicFeatures` or
`txdbmaker::makeTxDbFromGFF()`:

```r
txdb <- txdbmaker::makeTxDbFromGFF("annotations.gff3")
tg <- trackvizir(window) +
  track_anno(txdb, anno.exon.size = 3) +
  track_coords()
plot_tracks(tg)
```

## Sequence and motif tracks

`track_seq()` renders the underlying DNA letters at constant height;
`track_dynseq()` scales each base by a numeric score (positive up,
negative flipped down); `track_logo()` renders a numeric matrix as a
sequence logo at a fixed position.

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

`highlight.ranges` can also be set per track to shade a different region
on one track only (the per-track value replaces the global for that
track). For inline marks within a single track, `track_vline()` /
`track_hline()` draw vertical and horizontal dashed lines, and
`track_box()` draws rectangles, all typically via `overlay()`:

```r
sites <- GRanges("chr1", IRanges(c(2000, 5000, 7500), width = 1))
trackvizir(window) +
  overlay(track_bar(gr, "csRNA"),
          track_vline(sites, linetype = "dashed"),
          track_hline(c(-1, 1), colour = "red")) +
  track_coords()
```

## Overlaying tracks in one row

```r
tg <- trackvizir(window) +
  overlay(
    track_area(gr_plus,  "+", colour.pos = "blue3", alpha = 0.5),
    track_area(gr_minus, "-", colour.pos = "red3",  alpha = 0.5),
    track.name = "+/- strand") +
  track_coords()
```

## Rasterizing dense tracks

Wide windows of `track_density()`, `track_logo()`, or `track_dynseq()`
can produce huge PDFs / slow renders. Set `rasterize = TRUE` (globally
or per-track) to render data layers as an in-memory PNG — highlights
and `extra.ggplot` layers stay vector:

```r
trackvizir("chr1:1-10000000", rasterize = TRUE, rasterize.dpi = 300) +
  track_density(gr) +
  track_coords()
```

Requires the `png` package.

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

```r
csrna <- read_bw("plus.bw", "minus.bw", ranges = window, minusIsNegative = TRUE)
atac  <- read_bw("atac.bw", ranges = window)
bedgr <- read_bg("scores.bedGraph", ranges = window)
```

## Status

`trackvizir` is under active development. `track_hiC()`, `track_pileup()`,
and `track_sashimi()` are reserved placeholders that currently stop with
a "not yet implemented" message; PRs welcome.
