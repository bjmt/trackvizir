# trackvizir

<!-- badges: start -->
[![R-CMD-check](https://github.com/bjmt/trackvizir/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/bjmt/trackvizir/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

> Compose genomic tracks with `+`, the way you'd layer a ggplot, and render them
> as one stacked, aligned figure.

![A 10 kb window on chr1 drawn as ten stacked tracks: area, line, points, lollipop, bar, histogram, density, a two-signal overlay, and a gene annotation, with two highlighted regions and a scale bar.](man/figures/readme-overview.png)

`trackvizir` plots sequence-track data (ChIP-seq, methylation, RNA-seq, gene
annotations, and so on) on top of [ggplot2]. The idea is that you describe a
window, add one `track_*()` per row, and let the package handle the alignment,
the shared x-axis, and the stacking. If you've used ggplot2 before the `+`
pattern should feel familiar, and because the result really is a ggplot
underneath, you can keep styling it with the usual ggplot2 vocabulary.

Everything below is a quick tour. For the full walk-through (every track type,
every option, against small synthetic datasets) see the [vignette](vignettes/trackvizir.Rmd).

## Installation

```r
# install.packages("remotes")
remotes::install_github("bjmt/trackvizir")
```

Dependencies, from Bioconductor: `GenomicRanges`, `GenomicFeatures`, `IRanges`,
`rtracklayer`, `GenomeInfoDb`, `S4Vectors`. From CRAN: `ggplot2`, `patchwork`,
`RcppRoll`, `scales`. A few features pull in `Suggests` packages only when you
use them: `Biostrings` (for non-character `genome` arguments to `track_dynseq()`
/ `track_seq()`), `png` (for `rasterize = TRUE`), `InteractionSet` (for
`track_hic()`), and `txdbmaker` (for building a `TxDb` from a GFF, and for the
vignette).

## Quick start

```r
library(trackvizir)
library(GenomicRanges)

# Synthetic data (swap in your own bigWigs via read_bw() / read_bg()).
set.seed(1)
window <- GRanges("chr1", IRanges(1, 10000))
GenomeInfoDb::seqlengths(window) <- c(chr1 = 10000)
starts <- seq(1, 9991, by = 10)
scores <- sin(starts / 500) + rnorm(length(starts), sd = 0.2)
gr <- GRanges("chr1", IRanges(starts, starts + 9), score = scores)
GenomeInfoDb::seqlengths(gr) <- c(chr1 = 10000)

tg <- trackvizir(window, y.axis.hide = TRUE, y.ticks.labels.inside.hide = FALSE) +
  track_area    (gr, "area",     ylims = c(-2, 2), nbins = 400, bin.smooth.k = 5) +
  track_line    (gr, "line",     ylims = c(-2, 2), nbins = 400) +
  track_bar     (gr, "bar",      ylims = c(-2, 2), nbins = 200) +
  track_heatmap (gr, "heatmap",                    nbins = 400) +
  track_scalebar() +
  track_coords  (rel.size = 0.5)

plot_tracks(tg)
# save_tracks(tg, "tracks.pdf", base_height = 6, base_width = 7)
```

For convenience `ranges` also accepts a UCSC-style string, so you don't have to
build the GRanges by hand:

```r
trackvizir("chr1:1,000-10,000") + track_bar(gr)
```

## How it works

There are really only three moving parts. `trackvizir(window, ...)` opens a
plot: it holds the genomic window and every global default. Each `track_*(data,
"name", ...)` you add with `+` becomes one aligned row. Finally `plot_tracks()`
renders the stack (and `save_tracks()` is a thin wrapper that writes it
straight to a file). Any option you set globally can be overridden on a single
track just by passing it again there, so `track_bar(gr, ylims = c(0, 1))` only
changes that one panel. To see the full list of options, run `?trackvizir` or
call `trackvizir_defaults()`.

To narrow that reference, filter by option family or track:

```r
trackvizir_defaults(family = "binning")
trackvizir_defaults(track = "anno", family = "anno")
```

These show global defaults; individual constructors can supply their own
defaults. Dedicated options supplied to the wrong track now warn and are
dropped (for example, `anno.text.size` on `track_bar()`). Global defaults can
still include settings for every track type in a figure. Shared options remain
broadly accepted while their applicability is audited.

A track normally inherits a global setting when its argument is `NULL`. Use
`reset.params` to explicitly restore a global option's package default:

```r
tg <- trackvizir(window, transformation.fun = log1p) +
  track_line(gr, "transformed") +
  track_line(gr, "original", reset.params = "transformation.fun")
```

Here the second track restores `transformation.fun = NULL`. A reset wins over
both inherited and local values, including constructor defaults. It accepts
applicable global option names only; it cannot reset data, ranges, or options
that exist only on an individual constructor. Existing `NULL` arguments retain
their inheritance behaviour.

Like a ggplot, a track group draws itself when you return it at the top level
without assigning it, so `trackvizir(window) + track_bar(gr)` typed at the
console renders straight away. Once you assign it to a variable nothing is
built until you print it, render it with `plot_tracks()`, or pre-build it with
`build_tracks()` (handy when you want to draw or save the same group several
times without rebinning). This mirrors how `ComplexHeatmap` draws a heatmap on
print but leaves a captured object inert. For a quick textual overview of a
group's structure without drawing it, call `summary()`.

## A gallery of tracks

### Signal tracks

The figure at the top is the quickest summary: `track_bar()`, `track_area()`,
`track_line()`, `track_smooth()`, `track_point()`, `track_lollipop()`,
`track_histo()`, and `track_heatmap()` all read a scored `GRanges` and draw it
in a different idiom. They share the same binning (`nbins`, with optional
`bin.smooth.k` smoothing) and the same stranded colouring, so you can mix and
match freely.

### Gene annotations

`track_anno()` draws a gene model from a `TxDb`. By default each gene is shown
as a single representative transcript (the longest, configurable with
`anno.representative`), but with `anno.by = "tx"` it stacks every transcript on
its own row, which is handy for genes with multiple isoforms:

![A gene-annotation track shown twice over a 20 kb window: one representative transcript per gene on top, and every individual transcript by tx on the bottom.](man/figures/readme-anno.png)

```r
txdb <- txdbmaker::makeTxDbFromGFF("annotations.gff3")
trackvizir("chr1:1-20,000") +
  track_anno(txdb, "by gene") +
  track_anno(txdb, "by tx", anno.by = "tx") +
  track_coords()
```

Each gene is labelled with its `gene_id`, strand-aware out of the box (plus
names above the line, minus names below). You can move the labels with
`anno.text.position`, point them at a different column with `anno.text.column`,
or drop them entirely with `anno.text.hide = TRUE`.

### Sequence and motifs

Three tracks are sequence-aware, and they only really make sense at small zooms
where the letters are wide enough to read. `track_seq()` draws the underlying
DNA at a constant height; `track_dynseq()` scales each base by a score (positive
points up, negative flips down); and `track_logo()` draws a numeric matrix as a
sequence logo at a fixed position:

![A 40 bp zoom showing three sequence tracks: a sequence logo, per-base letters scaled by score, and a plain DNA letter strip.](man/figures/readme-sequence.png)

```r
# `genome` accepts a BSgenome, an XStringSet, or a named character vector.
trackvizir("chr1:498-557") +
  track_logo  (motif, "logo", position = "chr1:520-527") +
  track_dynseq(bp_scores, "dynseq", genome = dna) +
  track_seq   (genome = dna, "seq") +
  track_coords()
```

(Note that `track_logo()` draws the matrix heights verbatim, so convert your own
PPM/PCM/PWM to information content upstream if that's the scale you want.)

### Distributions and uncertainty

When you have replicates or precomputed intervals rather than a single signal,
there's a family of statistical tracks. `track_boxplot()`, `track_violin()`,
and `track_quantile()` each take a `GRangesList` and summarise the samples per
bin; `track_errorbar()`, `track_linerange()`, and `track_pointrange()` read
`low`/`score`/`high` columns and draw an interval around each estimate; and
`track_smooth()` fits a loess curve with its confidence ribbon:

![Five distributional tracks over a 10 kb window: per-bin boxplots, violins, a quartile ribbon, point-ranges, and a loess smooth.](man/figures/readme-dist.png)

### Interactions and reads

For browser-style data, `track_loop()` draws an arc between each pair of anchor
positions (Hi-C or ChIA-PET loops, enhancer-promoter links), and
`track_pileup()` stacks individual read alignments into rows, plus strand above
the centre line and minus below:

![A browser-style view: loop arcs on top, a stranded signal bar in the middle, and a stacked read pileup below.](man/figures/readme-browser.png)

`track_hic()` rounds out this group by drawing a Hi-C contact matrix as the
familiar 45-degree triangle from an `InteractionSet::GInteractions` (it isn't in
the figure above only because it needs that extra package; the vignette shows
it).

### Multiple windows

If you pass a length-N GRanges (or a character vector of strings), every track
expands into N horizontal panels side by side. Each panel gets its own x-scale,
and the y-axis is drawn only once on the left:

![Two genomic windows drawn side by side, each with a bar track, an area track, and a gene annotation; one window has a highlighted region.](man/figures/readme-multi.png)

```r
trackvizir(c("chr1:4,000-6,000", "chr1:7,000-9,000")) +
  track_bar (gr, "bar") +
  track_area(gr, "area") +
  track_anno(txdb, "genes") +
  track_coords()
```

Panel widths default to proportional to genomic width; you can override that
with `panel.rel.widths`, force equal sizing with `equal.panel.widths = TRUE`, or
close the spacer with `panel.gap = 0`. To set the y-range per panel, pass
`ylims` as a list of length-2 pairs (one per panel). A track can also carry its
own `ranges = ...` to render itself across a different region than the rest of
the plot.

### Decorators and layout

A handful of small tracks exist to annotate or arrange the others.
`track_vline()`, `track_hline()`, `track_box()`, and `track_text()` add lines,
boxes, and labels (you'll usually want these inside an `overlay()`, which
collapses two or more tracks into a single shared row). `highlight.ranges` shades
coloured stripes behind every panel at once. `track_coords()` draws the
coordinate axis (a bracket, or two ticks plus the seqname), `track_scalebar()`
adds a labelled scale bar, and `vspace()` inserts a vertical gap between tracks
(highlights drawn behind the tracks continue through it). To put two or more
tracks in a single shared row, reach for `overlay()` rather than `vspace()`.

## Reading data files

For real data, the import helpers read bigWig or bedGraph files straight into
the GRanges objects the `track_*()` functions expect:

```r
csrna <- read_bw("plus.bw", "minus.bw", ranges = window, minus.is.negative = TRUE)
atac  <- read_bw("atac.bw", ranges = window)
bedgr <- read_bg("scores.bedGraph", ranges = window)
```

For Hi-C, `read_hic()` reads a tab-delimited contact list into the
`GInteractions` that `track_hic()` draws. It takes either a named-column table
(the layout `cooler dump --join` writes) or a headerless BEDPE file:

```r
contacts <- read_hic("contacts.tsv", ranges = window)  # cooler-style, needs InteractionSet
loops    <- read_hic("loops.bedpe", format = "bedpe", ranges = window)
```

`read_loops()` reads the same table / BEDPE inputs (and a plain BED) into the
simple `GRanges` that `track_loop()` draws, collapsing each anchor to a single
coordinate. Use `anchor` to take that coordinate from the start, centre, or end
of each anchor:

```r
arcs <- read_loops("loops.bedpe", format = "bedpe", anchor = "centre",
  ranges = window)
```

## Large windows

Over very wide windows, the dense tracks (`track_heatmap()`, `track_logo()`,
`track_dynseq()`) can produce enormous PDFs and slow renders. Setting `rasterize
= TRUE` (globally or per-track) draws just the heavy data layers as an in-memory
PNG, while highlights and any `extra.ggplot` layers stay vector:

```r
trackvizir("chr1:1-10000000", rasterize = TRUE, rasterize.dpi = 300) +
  track_heatmap(gr) +
  track_coords()
```

(This needs the `png` package.)

## Track reference

| Constructor          | Use                                              |
| -------------------- | ------------------------------------------------ |
| `track_bar()`        | Per-bin bars (stranded or not)                   |
| `track_area()`       | Filled area plot                                 |
| `track_line()`       | Connected line over bin midpoints                |
| `track_smooth()`     | Loess-smoothed line + confidence ribbon          |
| `track_point()`      | Points at bin midpoints                          |
| `track_lollipop()`   | Stick + dot at each bin                          |
| `track_histo()`      | Single-strand histogram-style bars               |
| `track_heatmap()`    | Single-row coloured tile strip                   |
| `track_density()`    | Feature-density profile (counts per bin)         |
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
| `track_coords()`     | Coordinate bracket (`coords.style = "bracket"` or `"ticks"`) |
| `track_scalebar()`   | Labelled scale bar (e.g. "5 kb")                 |
| `overlay()`          | Render multiple tracks in a single row           |
| `vspace()`           | Vertical spacer between tracks                   |

## Status

`trackvizir` is still under active development, though every track type listed
above is implemented now. Contributions and suggestions are very welcome.

## Citation

A very early version of `trackvizir` produced some of the figures in:

> Tremblay BJM, Santini CP, Cheng Y, Zhang X, Rosa S, Qüesta JI (2024).
> Interplay between coding and non-coding regulation drives the Arabidopsis
> seed-to-seedling transition. *Nature Communications* 15, 1724.
> [doi:10.1038/s41467-024-46082-5](https://doi.org/10.1038/s41467-024-46082-5)

If `trackvizir` is useful in your own work, citing that paper is appreciated.
See `citation("trackvizir")` for the formatted entry.

[ggplot2]: https://ggplot2.tidyverse.org
