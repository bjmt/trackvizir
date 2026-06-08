#' Create a track group
#'
#' @description
#' Construct a `trackvizir.trackGroup` object, which holds the global plotting
#' range, the default parameters, and the list of tracks. This is the starting
#' point for any figure: tracks are added to it with the `+` operator (see
#' [track_bar()], [track_area()], and the other `track_*()` constructors).
#'
#' The options below are grouped into families by prefix. Most apply to every
#' track; those tied to one track type are also exposed as named arguments on
#' that track's own constructor (and documented there). The families are:
#'
#' - **Layout & appearance**: `alpha`, `compact`, `rel.size`, `aspect.ratio`,
#'   `extra.ggplot`, `transformation.fun`, `x.scale.expansion`,
#'   `prune.seqlevels`, `rasterize`, `rasterize.dpi`, `highlight.*`,
#'   `coord.text.*` ([track_coords()]).
#' - **Binning**: `bin.size`, `nbins`, `bin.strat`, `bin.smooth.k`, `score.col`.
#' - **Colour & strand**: `ignore.strand`, `colour.pos`, `colour.neg`,
#'   `colour.lut`.
#' - **Annotation** ([track_anno()]): `anno.*`.
#' - **Hi-C** ([track_hic()]): `hic.*`.
#' - **Loops** ([track_loop()]): `loop.*`.
#' - **Pileup** ([track_pileup()]): `pileup.*`.
#' - **Single-cell ATAC** ([track_scfrag()]): `scfrag.*`.
#' - **Side column**: `side.*`.
#' - **Axis & ticks**: `y.axis.*`, `y.ticks.*`, `ylims`, `zero.line*`.
#' - **Zoom connectors** ([zoom_lines()]): `zoom.*`.
#' - **Panels (multi-range)**: `panel.gap`, `panel.rel.widths`,
#'   `equal.panel.widths`.
#' - **Track name**: `track.name`, `track.name.*`.
#' - **Sequence & motif** ([track_seq()], [track_logo()], [track_dynseq()]):
#'   `colour.scheme`, `dynseq.*`.
#'
#' @param ranges One or more genomic windows to plot. Accepts
#'   - a [GenomicRanges::GRanges] of length N (one element per panel),
#'   - a character vector of N UCSC-style `"chr:start-end"` strings
#'     (commas / whitespace allowed, e.g. `"chr1:1,000-2,500"`; optional
#'     strand suffix `":+"` / `":-"` / `":*"`), or
#'   - `NULL` if every track supplies its own ranges.
#'   When N > 1 each track expands to N horizontal panels (see
#'   `panel.rel.widths`, `panel.gap`, `equal.panel.widths`).
#' @param alpha Numeric in `[0, 1]`. Default opacity for filled geoms.
#' @param compact Logical. If `TRUE` (the default), remove plot margins
#'   for tighter stacking. Set to `FALSE` to restore ggplot2's default
#'   per-panel margin.
#' @param rel.size Numeric > 0. Relative height of each track.
#' @param aspect.ratio Numeric or `NULL`. Optional fixed aspect ratio per track.
#' @param extra.ggplot A ggplot layer or list of layers added to every track
#'   after construction.
#' @param transformation.fun Function applied to each track's `y` vector
#'   before plotting (e.g. `log1p`).
#' @param x.scale.expansion Numeric length-2. Passed to `scale_x_continuous`
#'   via [ggplot2::expansion()].
#' @param prune.seqlevels Logical. Drop unused seqlevels before plotting.
#' @param rasterize Logical or `NULL`. `TRUE` renders the track's data layers
#'   into an in-memory PNG laid back onto the panel as a raster image; `FALSE`
#'   keeps them vector; `NULL` (the default) is automatic: vector, except when a
#'   track would otherwise draw very many polygons (e.g. a large [track_hic()]
#'   no-coverage fill), in which case it rasterises.
#'   Drops file size and draw time for tracks with many tiles / polygons
#'   (e.g. wide [track_heatmap()] or [track_logo()]) at the cost of
#'   resolution. Highlights and `extra.ggplot` layers stay vector. Requires
#'   the `png` package. Can be set globally on [trackvizir()] or
#'   per-track via `...`.
#' @param rasterize.dpi Resolution (dots per inch) for `rasterize = TRUE`.
#' @param highlight.ranges A [GenomicRanges::GRanges] of regions to shade
#'   behind / in front of all tracks. Can be overridden per track by
#'   passing `highlight.ranges = ...` to any `track_*()` constructor,
#'   the per-track value replaces the global for that track only.
#' @param highlight.alpha,highlight.colour Alpha and fill for highlights.
#'   `highlight.colour` may be a vector matching `highlight.ranges`.
#' @param highlight.hide Logical. If `TRUE`, suppress the global
#'   `highlight.ranges` layer. Useful as a per-track override (pass via
#'   `...` to any `track_*()` constructor) to opt a single track out of the
#'   global shading.
#' @param coord.text.size,coord.text.colour,coord.text.fontface,coord.text.family
#'   Text styling for the coordinate labels in [track_coords()].
#' @param bin.size,nbins Integer. Bin width (bp) or number of bins. Mutually
#'   exclusive; if neither is set, raw scored ranges are used as-is.
#' @param bin.strat One of `"avg"`, `"sum"`, `"max"`, `"min"`, or `"count"`.
#'   Aggregation strategy when computing bin values; `"count"` tallies the
#'   number of features in each bin and needs no score column (this is what
#'   [track_density()] uses).
#' @param bin.smooth.k Integer or `NULL`. Window size for per-strand rolling
#'   mean smoothing after binning.
#' @param score.col Character. Name of the metadata column in `data` to use as
#'   the score. If `NULL`, the first metadata column is used.
#' @param ignore.strand Logical. If `TRUE`, collapse `+`/`-`/`*` strands into
#'   a single value per bin, all drawn above zero. If `FALSE` (the default),
#'   the strands are kept apart: `+` data sits above zero and `-` data is
#'   flipped below it, while unstranded (`*`) data is mirrored as a pair above
#'   and below zero. So a `GRanges` with no strand set renders each value twice
#'   (once above, once below the axis); set `ignore.strand = TRUE`, or assign a
#'   strand, for a single-sided track.
#' @param colour.neg,colour.pos Colours for negative- and positive-valued
#'   regions. Negative is typically used for `-` strand data when
#'   `ignore.strand = FALSE`.
#' @param colour.lut Optional vector of colours used by tracks that map
#'   numeric values onto a palette (e.g. [track_heatmap()]).
#' @param anno.by One of `"gene"` (the default) or `"tx"` (equivalently
#'   `"transcript"`). What [track_anno()] draws one row per. In `"gene"` mode
#'   each gene is shown as a single representative transcript (see
#'   `anno.representative`), not a collapsed union of all its isoforms. In
#'   `"tx"` mode each transcript gets its own row with its own exon / intron
#'   structure, so a multi-transcript gene spreads across several rows (use
#'   `anno.max.rows` to cap dense loci), and labels default to the transcript
#'   name rather than the gene id.
#' @param anno.representative One of `"longest"` (the default) or `"first"`. In
#'   `anno.by = "gene"` mode, which transcript represents each gene: `"longest"`
#'   picks the widest-spanning transcript, `"first"` the first in TxDb order.
#'   Ignored in `"tx"` mode.
#' @param anno.buffer Numeric. Fraction of the plot range used as spacing
#'   between adjacent annotated genes on the same row. Genes are sorted by
#'   genomic start and packed into the lowest free row, so two genes share a
#'   row only when they are at least this far apart; overlapping genes always
#'   land on separate rows.
#' @param anno.exon.size,anno.gene.size,anno.utr.size Numeric. Line widths
#'   for [track_anno()] segments: `anno.gene.size` for introns (the
#'   spanning gene line), `anno.utr.size` for UTRs (exonic but
#'   non-coding), `anno.exon.size` for CDS. The default `anno.utr.size
#'   = NULL` picks a midpoint between gene and exon so UTRs render
#'   thicker than introns but thinner than CDS.
#' @param anno.stack.rel.height Numeric in `(0, 1]`. Fraction of the
#'   half-panel height that the stacked gene rows occupy. The leftover margin
#'   between the gene band and the panel edge is headroom for `"above"` /
#'   `"below"` labels. Default `0.6`; lower it for more label room, raise it
#'   (towards `1`) to spread the genes across more of the panel.
#' @param anno.max.rows Integer or `NULL`. Cap on the number of stacked rows
#'   per strand. In a dense window the rows pack tighter while the gene lines
#'   keep their (absolute) thickness, so beyond a point they crowd together;
#'   set `anno.max.rows` to keep only the innermost rows and drop the overflow
#'   genes, with a message reporting how many were hidden. Default `NULL` keeps
#'   every row.
#' @param anno.text.hide Logical. Gene-name labels are drawn by default; set
#'   `TRUE` to hide them.
#' @param anno.text.size,anno.text.colour,anno.text.fontface,anno.text.family
#'   Text styling for the gene-name labels.
#' @param anno.text.position One of `"strand"` (the default), `"above"`,
#'   `"below"`, `"left"`, or `"right"`. Where each gene-name label sits
#'   relative to its gene body. `"strand"` is strand-aware: plus-strand
#'   labels sit above their line and minus-strand labels below, so each
#'   name stays in its own half of the panel. `"above"` / `"below"` centre
#'   the label horizontally over the gene; `"left"` / `"right"` place it at
#'   the gene's start / end, off to the side.
#' @param anno.text.vjust,anno.text.hjust Override the vertical / horizontal
#'   justification that `anno.text.position` would otherwise pick. `NULL`
#'   (the default) keeps the position's natural alignment.
#' @param anno.text.offset Numeric. Extra gap between the label and the gene,
#'   on top of the automatic clearance. For `"above"` / `"below"` (and the
#'   strand-aware default) the automatic gap is carried by `vjust` in
#'   text-height units, so it renders as the same physical distance whatever
#'   the panel height (no need to retune it per figure); this parameter then
#'   adds a fraction of the distance from the centre line to the panel edge.
#'   For `"left"` / `"right"` it is a fraction of the window width, scaled down
#'   internally so the same value reads as a comparable gap on the much wider
#'   x axis. Default `0`; a positive value lifts the label further off the
#'   gene, a negative value pulls it back toward (or over) it. Labels nudged
#'   past the panel edge draw into the margin rather than being clipped, though
#'   a very large offset may overlap a neighbouring track;
#'   `anno.stack.rel.height` controls how much headroom there is before that
#'   happens.
#' @param anno.text.column Character or `NULL`. Which TxDb column supplies the
#'   label text, looked up per feature via [AnnotationDbi::mapIds()]. `NULL`
#'   (the default) uses the natural label for the level: the gene id when
#'   `anno.by = "gene"`, or the transcript name when `anno.by = "tx"`. Any
#'   other value must be one of the TxDb's columns (e.g. `"TXNAME"`, or
#'   `"GENEID"` to show the gene on each transcript row); features with no
#'   value for the column fall back to the natural label.
#' @param anno.arrow.hide Logical. Direction chevrons are drawn along each
#'   gene line by default (`>` for plus-strand genes, `<` for minus); set
#'   `TRUE` to hide them.
#' @param anno.arrow.spacing,anno.arrow.size Direction-arrow controls
#'   for [track_anno()]. `anno.arrow.spacing` is the spacing (in bp)
#'   between chevrons drawn along each gene line. `NULL` (the default) picks
#'   the spacing automatically from the track's x range, so the arrow cadence
#'   stays roughly constant on screen as you zoom; pass a number to set the
#'   bp spacing explicitly. A gene narrower than one spacing still gets a
#'   single centred chevron when it can fit one. `anno.arrow.size` sets the
#'   line width of each chevron stroke.
#' @param hic.colour.low,hic.colour.high Endpoint colours for a two-colour
#'   [track_hic()] fill. Both default to `NULL`, in which case the track uses
#'   a viridis scale; set either one to switch to a `low`-to-`high` gradient
#'   instead. Ignored when `colour.lut` is supplied.
#' @param hic.limits Numeric length-2 vector or `NULL`. Limits for the
#'   [track_hic()] colour scale; defaults to the (possibly transformed) data
#'   range.
#' @param hic.trans One of `"log10"`, `"log2"`, `"log"`, or `NULL`. Optional
#'   transform applied to [track_hic()] contact values before they are mapped
#'   to colour. Hi-C counts are heavy-tailed, so a log scale is often clearer.
#' @param hic.trans.pseudo Numeric >= 0. Pseudocount added before `hic.trans`
#'   so zero contacts survive the log.
#' @param hic.max.dist Numeric > 0 or `NULL`. Cap on the genomic distance
#'   between anchors (the triangle height); contacts farther apart than this
#'   are dropped and the triangle is drawn to this height. `NULL` (the default)
#'   keeps every contact and sizes the triangle to the maximum distance two
#'   bins overlapping the window can span (its apex), so the pyramid's tip is
#'   always shown rather than stopping at the tallest observed contact.
#' @param hic.colour.na Colour for [track_hic()] matrix cells with no recorded
#'   contact (including bins absent from the data). `NULL` (the default) draws
#'   nothing, leaving the panel background between contacts. Set a colour to
#'   fill every empty cell of the drawn triangle, so the pyramid reads as a
#'   complete matrix with explicit "no data" cells. Needs roughly uniform bin
#'   widths and at least one in-window contact (to infer the resolution).
#' @param loop.anchor One of `"bottom"` or `"top"`. Which edge of the
#'   [track_loop()] panel each arc springs from.
#' @param loop.colour,loop.size,loop.alpha,loop.linetype Default arc
#'   styling for [track_loop()]. `loop.size` is the line width;
#'   `loop.alpha` is in `[0, 1]`; `loop.linetype` is any value
#'   accepted by ggplot2 (e.g. `"solid"`, `"dashed"`).
#' @param loop.height Numeric in `(0, 1]`. Peak arc height as a
#'   fraction of the [track_loop()] panel.
#' @param loop.n Integer >= 2. Number of points sampled per arc; raise
#'   for smoother curves at the cost of draw time.
#' @param loop.colour.col,loop.size.col,loop.alpha.col Optional names
#'   of `mcols()` columns on the [track_loop()] data. When set, each
#'   loop pulls its colour / size / alpha from that column instead of
#'   the global scalar.
#' @param pileup.row.gap Numeric in `[0, 1]`. Vertical gap between
#'   [track_pileup()] rows, as a fraction of the row height. `0` (the default)
#'   makes the read bars fill their row so the pileup has no vertical gaps.
#' @param pileup.gap.size Numeric. Line width of the thin intron connector
#'   drawn across a gapped (spliced) read's span in [track_pileup()].
#' @param pileup.outline.colour,pileup.outline.size Optional outline for each
#'   [track_pileup()] read bar. `pileup.outline.colour = NULL` (the default)
#'   draws no outline; set a colour to separate touching reads, with
#'   `pileup.outline.size` as the line width.
#' @param pileup.stack.rel.height Numeric in `(0, 1]`. Fraction of the
#'   [track_pileup()] panel occupied by the read stack.
#' @param pileup.buffer Numeric. Minimum horizontal gap between two reads in the
#'   same [track_pileup()] row, as a fraction of the window width.
#' @param pileup.max.rows Integer or `NULL`. Target stack depth per strand for
#'   [track_pileup()]. Deeper pileups are randomly thinned to this depth; `NULL`
#'   draws every read. `*` / unstranded reads stack with the plus strand.
#' @param pileup.downsample.seed Integer or `NULL`. Optional seed making the
#'   [track_pileup()] downsampling reproducible.
#' @param scfrag.row.gap Numeric in `[0, 1]`. Vertical gap between
#'   [track_scfrag()] barcode rows, as a fraction of the row height. Default
#'   `0.1`.
#' @param scfrag.max.barcodes Integer or `NULL`. Cap on the number of barcode
#'   rows [track_scfrag()] draws. When more barcodes overlap the window, the
#'   lowest-count cells are dropped (with a message). `NULL` draws every
#'   barcode. Default `200`.
#' @param scfrag.fragment.min.width Numeric > 0 or `NULL`. Minimum drawn width
#'   (bp) for a [track_scfrag()] fragment, so single fragments stay visible at
#'   genome scale; narrower fragments are widened about their midpoint. `NULL`
#'   (the default) draws true widths.
#' @param scfrag.label.hide Logical. If `TRUE`, hide the per-group labels drawn
#'   down the left of a grouped [track_scfrag()]. Default `FALSE`.
#' @param scfrag.label.size Numeric. Text size of the [track_scfrag()] group
#'   labels. Default `3`.
#' @param side.plot Adds a per-track summary column to the right of the
#'   tracks. One of `"none"` (the default, no column), `"violin"`, `"boxplot"`,
#'   or `"histogram"`: each track's cell is a horizontal distribution of that
#'   track's binned signal, aligned to its row and sharing one value axis drawn
#'   once at the bottom. Set it globally and override per track (e.g.
#'   `side.plot = "none"` on a single track to blank its cell). Tracks with no
#'   signal (annotation, structural) are blank unless given `side.data`.
#' @param side.flip Logical. Orient the side cells horizontally (`FALSE`, the
#'   default: value runs left-to-right, one axis at the bottom) or vertically
#'   (`TRUE`: value runs up-down, axis on the right).
#' @param side.scale The value axis for the side cells when `side.flip = TRUE`
#'   (vertical). `"shared"` (the default) pools one range across all cells so
#'   they are comparable; `"track"` matches each cell to its own track's y-axis,
#'   so the cell reads as a marginal distribution lined up with the track's
#'   signal; `"own"` lets each cell auto-scale. Horizontal cells
#'   (`side.flip = FALSE`) always share one axis drawn at the bottom.
#' @param side.data Optional per-track values for the side cell: a numeric
#'   vector, or a GRanges (binned like a signal track). When supplied it
#'   replaces the derived signal and gives the track a side cell whatever its
#'   type, so a summary can sit beside an annotation track too.
#' @param side.fill,side.colour,side.width,side.bins,side.mean,side.alpha
#'   Styling for the side cells: fill colour (default `colour.pos`) and outline
#'   `side.colour`; `side.width` for the violin/box width; `side.bins` for the
#'   histogram; `side.mean` overlays a mean point on violins/boxplots; and
#'   `side.alpha` the fill opacity (default the global `alpha`).
#' @param y.axis.hide Logical. If `TRUE`, hide the entire y axis (line,
#'   ticks, outside labels).
#' @param y.axis.line.hide,y.axis.line.size Control the y axis line.
#' @param y.ticks.labels Character length-2. Override the printed min/max y
#'   tick labels; use `NA` to keep the computed value.
#' @param y.ticks.labels.inside.hide,y.ticks.labels.inside.hjust,y.ticks.labels.inside.rel.x,y.ticks.labels.inside.rel.y,y.ticks.labels.inside.size,y.ticks.labels.inside.vjust
#'   Control the optional inside-the-panel `"[min, max]"` text label.
#' @param y.ticks.labels.outside.hide,y.ticks.labels.outside.size
#'   Control the standard outside y tick labels.
#' @param y.ticks.labels.outside.inward When `TRUE` (the default), the two
#'   outside y tick labels are drawn within the vertical span of the axis (the
#'   max label hangs down from the top tick, the min label sits up from the
#'   bottom tick) so neither pokes past the axis line, the same way
#'   [track_coords()] keeps its end labels inside the bar. `FALSE` restores the
#'   standard centred-on-the-tick placement.
#' @param y.ticks.lines.hide,y.ticks.lines.length,y.ticks.lines.size
#'   Control the y tick lines.
#' @param y.ticks.lines.inside When `TRUE`, the y tick marks are drawn inside
#'   the panel (pointing in from the axis line) instead of outward into the
#'   margin. Default `FALSE`.
#' @param ylims Y axis limits. Accepts either a length-2 numeric (applied
#'   uniformly across all panels) or, for multi-range plots, a list of
#'   length-2 numerics matching the panel count (independent per-panel
#'   limits). Use `NA` in any slot for auto. Default `c(NA, NA)` lets each
#'   panel auto-scale to its own data.
#' @param zero.line,zero.line.colour,zero.line.size Control the y = 0
#'   reference line drawn under the data.
#' @param zoom.line.colour,zoom.line.size,zoom.line.type Style of the
#'   connector lines drawn by [zoom_lines()]: colour, line width, and line
#'   type (default a thin grey dashed line).
#' @param zoom.fill,zoom.fill.alpha Optional shaded funnel between the two
#'   [zoom_lines()] connectors. `zoom.fill = NA` (the default) draws lines
#'   only; set a colour to fill the trapezoid, at opacity `zoom.fill.alpha`.
#' @param panel.gap Numeric. Width of the blank spacer between adjacent
#'   horizontal panels (multi-range plots), expressed as a fraction of the
#'   average panel width. Set to `0` to render panels flush. Default `0.05`.
#' @param panel.rel.widths Optional numeric vector overriding the per-panel
#'   widths when plotting multiple ranges. Must match the number of ranges
#'   passed to [trackvizir()]. Takes precedence over both
#'   `equal.panel.widths` and the proportional default.
#' @param equal.panel.widths Logical. When plotting multiple ranges, force
#'   each horizontal panel to the same width regardless of the underlying
#'   genomic width. Default `FALSE` (panels are proportional to range width).
#' @param track.name Character or expression. Label printed beside each track.
#' @param track.name.angle,track.name.colour,track.name.fontface,track.name.family,track.name.hjust,track.name.rel.x,track.name.rel.y,track.name.size,track.name.vjust
#'   Styling and positioning for the track-name label. `rel.x` / `rel.y`
#'   anchor the text inside its grob box (or panel, when
#'   `track.name.inside = TRUE`); `0` is left / bottom, `1` is right /
#'   top. Default `rel.y = 0.5` centers the label vertically.
#' @param track.name.inside Logical. If `TRUE`, render the track name
#'   *inside* the panel (via `annotate("text", ...)`) instead of in a
#'   side column. Useful for stacking many tracks tightly without a
#'   wide names column. Can be set globally or per track.
#' @param colour.scheme Optional named character vector mapping sequence letters
#'   to colours, used by [track_seq()], [track_logo()], and [track_dynseq()]. A
#'   per-track `colour.scheme` argument overrides this global default.
#' @param dynseq.bar,dynseq.bar.threshold.bp Defaults for [track_dynseq()]:
#'   `"auto"` switches between letters and bars based on
#'   `dynseq.bar.threshold.bp` (bp per 1/72-inch on the output device).
#' @param ... Additional parameters. Unknown names produce a warning and are
#'   ignored (which is handy for catching typos at construction time).
#'
#' @return A `trackvizir.trackGroup` object. Add tracks to it with `+`, then
#'   build with [build_tracks()] or render with [plot_tracks()] /
#'   [save_tracks()].
#'
#' @examples
#' if (requireNamespace("GenomicRanges", quietly = TRUE)) {
#'   r <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 1000))
#'   trackvizir(r)
#' }
#'
#' @export
trackvizir <- function(ranges = NULL,
  alpha = 1,
  anno.by = "gene",
  anno.representative = "longest",
  anno.buffer = 0.001,
  anno.exon.size = 5,
  anno.gene.size = 0.4,
  anno.utr.size = NULL,
  anno.stack.rel.height = 0.6,
  anno.max.rows = NULL,
  anno.text.hide = FALSE,
  anno.text.size = 2,
  anno.text.colour = "black",
  anno.text.fontface = "plain",
  anno.text.family = "sans",
  anno.text.position = "strand",
  anno.text.vjust = NULL,
  anno.text.hjust = NULL,
  anno.text.offset = 0,
  anno.text.column = NULL,
  anno.arrow.hide = FALSE,
  anno.arrow.spacing = NULL,
  anno.arrow.size = 0.4,
  pileup.row.gap = 0,
  pileup.gap.size = 0.4,
  pileup.outline.colour = NULL,
  pileup.outline.size = 0.2,
  pileup.stack.rel.height = 0.9,
  pileup.buffer = 0.002,
  pileup.max.rows = 50,
  pileup.downsample.seed = NULL,
  scfrag.row.gap = 0.1,
  scfrag.max.barcodes = 200,
  scfrag.fragment.min.width = NULL,
  scfrag.label.hide = FALSE,
  scfrag.label.size = 3,
  aspect.ratio = NULL,
  bin.size = NULL,
  bin.smooth.k = NULL,
  bin.strat = "avg",
  colour.lut = NULL,
  colour.neg = "red3",
  colour.pos = "blue3",
  compact = TRUE,
  coord.text.size = 3,
  coord.text.colour = "black",
  coord.text.fontface = "plain",
  coord.text.family = "sans",
  equal.panel.widths = FALSE,
  extra.ggplot = NULL,
  highlight.ranges = NULL,
  highlight.alpha = 0.3,
  highlight.colour = "khaki",
  highlight.hide = FALSE,
  hic.colour.low = NULL,
  hic.colour.high = NULL,
  hic.limits = NULL,
  hic.trans = NULL,
  hic.trans.pseudo = 1,
  hic.max.dist = NULL,
  hic.colour.na = NULL,
  ignore.strand = FALSE,
  loop.anchor = "bottom",
  loop.colour = "grey30",
  loop.size = 0.5,
  loop.alpha = 0.7,
  loop.linetype = "solid",
  loop.height = 0.9,
  loop.n = 60,
  loop.colour.col = NULL,
  loop.size.col = NULL,
  loop.alpha.col = NULL,
  nbins = NULL,
  panel.gap = 0.05,
  panel.rel.widths = NULL,
  prune.seqlevels = FALSE,
  rel.size = 1,
  score.col = NULL,
  track.name = NULL,
  track.name.angle = 0,
  track.name.colour = "black",
  track.name.fontface = "plain",
  track.name.family = "sans",
  track.name.hjust = 1,
  track.name.inside = FALSE,
  track.name.rel.x = 1,
  track.name.rel.y = 0.5,
  track.name.size = 10,
  track.name.vjust = 0.5,
  transformation.fun = NULL,
  x.scale.expansion = c(0.01, 0),
  y.axis.hide = FALSE,
  y.axis.line.hide = FALSE,
  y.axis.line.size = 0.45,
  y.ticks.labels.inside.hide = TRUE,
  y.ticks.labels.inside.hjust = 0,
  y.ticks.labels.inside.size = 2,
  y.ticks.labels.inside.rel.x = 0,
  y.ticks.labels.inside.rel.y = 1,
  y.ticks.labels.inside.vjust = 1,
  y.ticks.labels.outside.hide = FALSE,
  y.ticks.labels.outside.size = 10,
  y.ticks.labels.outside.inward = TRUE,
  y.ticks.labels = c(NA, NA),
  y.ticks.lines.length = unit(0.25, "cm"),
  y.ticks.lines.hide = FALSE,
  y.ticks.lines.inside = FALSE,
  y.ticks.lines.size = 0.25,
  ylims = c(NA, NA),
  zero.line = TRUE,
  zero.line.colour = "grey50",
  zero.line.size = 0.25,
  zoom.line.colour = "grey30",
  zoom.line.size = 0.3,
  zoom.line.type = "dashed",
  zoom.fill = NA,
  zoom.fill.alpha = 0.15,
  side.plot = "none",
  side.flip = FALSE,
  side.scale = "shared",
  side.data = NULL,
  side.fill = NULL,
  side.colour = "grey30",
  side.width = NULL,
  side.bins = 30,
  side.mean = TRUE,
  side.alpha = NULL,
  colour.scheme = NULL,
  dynseq.bar = "auto",
  dynseq.bar.threshold.bp = 4,
  rasterize = NULL,
  rasterize.dpi = 150,
  ...
) {
  ranges <- check_ranges(ranges)
  if (!is.null(ranges)) ranges <- prune_seqlevels(ranges[, 0])
  if (prune.seqlevels && !is.null(ranges)) {
    message("Please note that prune.seqlevels=TRUE is ignored when ",
      "ranges are provided")
    prune.seqlevels <- FALSE
  }
  env_args <- as.list(environment())
  env_args$... <- NULL
  extra_args <- list(...)
  params <- check_params(collect_args(c(env_args, extra_args)))
  tracks <- structure(list(), class = "trackvizir.trackDataList")
  structure(list(Ranges = ranges, Params = params, Tracks = tracks),
    class = "trackvizir.trackGroup")
}

# Computed lazily on first access (R can't eval defaults that call functions
# like `unit()` at package-load time without those being already imported).
.DEFAULT_ARGS_CACHE <- new.env(parent = emptyenv())
DEFAULT_ARGS <- function() {
  if (is.null(.DEFAULT_ARGS_CACHE$value)) {
    fs <- formals(trackvizir)
    fs[["..."]] <- NULL
    .DEFAULT_ARGS_CACHE$value <- lapply(fs, function(x) {
      tryCatch(eval(x), error = function(e) NULL)
    })
  }
  .DEFAULT_ARGS_CACHE$value
}

# Per-param type validators. Returns a list of (param -> predicate) where
# predicate(value) returns NULL if OK, or an error message string.
PARAM_VALIDATORS <- function() list(
  alpha           = .v_numeric_range(0, 1),
  anno.by         = .v_choices(c("gene", "tx", "transcript")),
  anno.representative = .v_choices(c("longest", "first")),
  anno.buffer     = .v_numeric_scalar(),
  bin.size        = .v_positive_int_or_null(),
  nbins           = .v_positive_int_or_null(),
  bin.smooth.k    = .v_positive_int_or_null(),
  bin.strat       = .v_choices(c("avg", "sum", "max", "min", "count")),
  highlight.alpha = .v_numeric_range(0, 1),
  highlight.hide  = .v_logical_scalar(),
  ignore.strand   = .v_logical_scalar(),
  panel.gap       = .v_nonneg_numeric(),
  equal.panel.widths = .v_logical_scalar(),
  panel.rel.widths   = .v_positive_numeric_or_null(),
  prune.seqlevels = .v_logical_scalar(),
  rel.size        = .v_finite_numeric(),  # vspace allows negative for overlap
  ylims           = .v_ylims(),
  y.ticks.labels  = .v_length2_charNA(),
  zero.line       = .v_logical_scalar(),
  zoom.line.size  = .v_positive_numeric(),
  zoom.line.type  = .v_string_or_null(),
  zoom.fill.alpha = .v_numeric_range(0, 1),
  side.plot       = .v_choices(c("none", "violin", "boxplot", "histogram")),
  side.flip       = .v_logical_scalar(),
  side.scale      = .v_choices(c("shared", "track", "own")),
  side.data       = .v_side_data(),
  side.bins       = .v_positive_int_or_null(),
  side.mean       = .v_logical_scalar(),
  side.alpha      = .v_numeric_range_or_null(0, 1),
  compact         = .v_logical_scalar(),
  y.axis.hide     = .v_logical_scalar(),
  y.ticks.labels.outside.inward = .v_logical_scalar(),
  y.ticks.lines.inside = .v_logical_scalar(),
  rasterize       = .v_logical_scalar(),
  rasterize.dpi   = .v_positive_numeric(),
  track.name.inside  = .v_logical_scalar(),
  track.name.rel.y   = .v_numeric_scalar(),
  anno.stack.rel.height = .v_numeric_range(0, 1),
  anno.max.rows      = .v_positive_int_or_null(),
  anno.text.hide     = .v_logical_scalar(),
  anno.text.position =
    .v_choices(c("strand", "above", "below", "left", "right")),
  anno.text.vjust    = .v_numeric_scalar_or_null(),
  anno.text.hjust    = .v_numeric_scalar_or_null(),
  anno.text.offset   = .v_numeric_scalar(),
  anno.text.column   = .v_string_or_null(),
  anno.arrow.hide    = .v_logical_scalar(),
  anno.arrow.spacing = .v_positive_scalar_or_null(),
  anno.arrow.size    = .v_positive_numeric(),
  pileup.row.gap          = .v_numeric_range(0, 1),
  pileup.gap.size         = .v_positive_numeric(),
  pileup.outline.size     = .v_positive_numeric(),
  pileup.stack.rel.height = .v_numeric_range(0, 1),
  pileup.max.rows         = .v_positive_int_or_null(),
  pileup.downsample.seed  = .v_positive_int_or_null(),
  scfrag.row.gap          = .v_numeric_range(0, 1),
  scfrag.max.barcodes     = .v_positive_int_or_null(),
  scfrag.fragment.min.width = .v_positive_scalar_or_null(),
  scfrag.label.hide       = .v_logical_scalar(),
  scfrag.label.size       = .v_positive_numeric(),
  hic.limits         = .v_length2_numeric_or_null(),
  hic.trans          = .v_choices(c("log10", "log2", "log")),
  hic.trans.pseudo   = .v_nonneg_numeric(),
  hic.max.dist       = .v_positive_scalar_or_null(),
  hic.colour.na      = .v_string_or_null(),
  loop.anchor        = .v_choices(c("bottom", "top")),
  loop.size          = .v_positive_numeric(),
  loop.alpha         = .v_numeric_range(0, 1),
  loop.height        = .v_numeric_range(0, 1),
  loop.n             = .v_positive_int_min(2L),
  loop.colour.col    = .v_string_or_null(),
  loop.size.col      = .v_string_or_null(),
  loop.alpha.col     = .v_string_or_null(),
  transformation.fun = .v_function_or_null()
)

.v_numeric_range <- function(lo, hi) function(x) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x < lo || x > hi)
    paste0("must be a single numeric in [", lo, ", ", hi, "]")
}
.v_numeric_scalar <- function() function(x) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x))
    "must be a single non-NA numeric"
}
.v_positive_numeric <- function() function(x) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x <= 0)
    "must be a single positive numeric"
}
.v_nonneg_numeric <- function() function(x) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x < 0)
    "must be a single non-negative numeric"
}
.v_positive_numeric_or_null <- function() function(x) {
  if (is.null(x)) return(NULL)
  if (!is.numeric(x) || !length(x) || anyNA(x) || any(x <= 0))
    "must be NULL or a positive numeric vector"
}
.v_positive_scalar_or_null <- function() function(x) {
  if (is.null(x)) return(NULL)
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x <= 0)
    "must be NULL or a single positive numeric"
}
.v_numeric_scalar_or_null <- function() function(x) {
  if (is.null(x)) return(NULL)
  if (!is.numeric(x) || length(x) != 1 || is.na(x))
    "must be NULL or a single non-NA numeric"
}
.v_numeric_range_or_null <- function(lo, hi) function(x) {
  if (is.null(x)) return(NULL)
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x < lo || x > hi)
    paste0("must be NULL or a single numeric in [", lo, ", ", hi, "]")
}
.v_side_data <- function() function(x) {
  if (is.null(x) || is(x, "GRanges")) return(NULL)
  if (is.numeric(x) && length(x) >= 1) return(NULL)
  "must be NULL, a numeric vector, or a GRanges"
}
.v_finite_numeric <- function() function(x) {
  if (!is.numeric(x) || length(x) != 1 || !is.finite(x))
    "must be a single finite numeric"
}
.v_positive_int_or_null <- function() function(x) {
  if (is.null(x)) return(NULL)
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x <= 0 ||
      x != as.integer(x))
    "must be a single positive integer or NULL"
}
.v_positive_int_min <- function(min_val) function(x) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x != as.integer(x) ||
      x < min_val)
    paste0("must be a single integer >= ", min_val)
}
.v_string_or_null <- function() function(x) {
  if (is.null(x)) return(NULL)
  if (!is.character(x) || length(x) != 1 || is.na(x) || !nzchar(x))
    "must be NULL or a single non-empty string"
}
.v_choices <- function(opts) function(x) {
  if (!is.character(x) || length(x) != 1 || !x %in% opts)
    paste0("must be one of: ", paste(opts, collapse = ", "))
}
.v_logical_scalar <- function() function(x) {
  if (!is.logical(x) || length(x) != 1 || is.na(x))
    "must be a single TRUE or FALSE"
}
# ylims: either a length-2 numeric/NA vector (uniform across panels) OR a
# list of such pairs (one per panel). Multi-range plots can use the list
# form to set distinct y limits per panel.
.v_ylims <- function() function(x) {
  if (is.list(x)) {
    bad <- vapply(x, function(p)
      length(p) != 2 || !(is.numeric(p) || all(is.na(p))),
      logical(1))
    if (any(bad))
      return("list ylims must contain length-2 numeric vectors (NA allowed)")
    return(NULL)
  }
  if (length(x) != 2 || !(is.numeric(x) || all(is.na(x))))
    "must be a length-2 numeric vector (NA allowed) or list of such pairs"
}
.v_length2_charNA <- function() function(x) {
  if (length(x) != 2)
    return("must be a length-2 vector of strings (NA allowed)")
  if (!all(vapply(x, function(e) is.na(e) || is.character(e), logical(1))))
    "must be a length-2 vector of strings (NA allowed)"
}
.v_length2_numeric_or_null <- function() function(x) {
  if (is.null(x)) return(NULL)
  if (!is.numeric(x) || length(x) != 2 || anyNA(x))
    "must be NULL or a length-2 numeric vector"
}
.v_function_or_null <- function() function(x) {
  if (!is.null(x) && !is.function(x))
    "must be a function or NULL"
}

check_params <- function(x, where = "trackvizir") {
  defaults <- DEFAULT_ARGS()
  # Global trackvizir() calls only know the global defaults; track_*() calls
  # additionally accept their track-specific parameters (point.size, genome,
  # and so on). Anything outside the known set is a typo: warn and drop it, so
  # a mistyped name is caught at construction time rather than silently ignored.
  known <- names(defaults)
  if (!identical(where, "trackvizir"))
    known <- c(known, TRACK_SPECIFIC_PARAMS)
  badParams <- names(x)[!names(x) %in% known]
  for (p in badParams) {
    warning("[", where, "] Ignoring the following unknown parameter: ", p,
      immediate. = TRUE, call. = FALSE)
  }
  x <- x[!names(x) %in% badParams]
  validators <- PARAM_VALIDATORS()
  for (p in intersect(names(x), names(validators))) {
    msg <- validators[[p]](x[[p]])
    if (!is.null(msg))
      stop("[", where, "] Invalid `", p, "`: ", msg, call. = FALSE)
  }
  x
}

collect_args <- function(x) {
  x <- x[!vapply(x, is.null, logical(1))]
  x[!names(x) %in% c("data", "ranges")]
}

get_params <- function(local.params, global.params) {
  defaults <- DEFAULT_ARGS()
  params <- defaults
  allNames <- unique(c(names(defaults), names(local.params),
    names(global.params)))
  for (i in allNames) {
    params[[i]] <- get_arg(i, defaults[[i]], local.params, global.params)
  }
  structure(params, class = "trackvizir.argList")
}

get_arg <- function(arg, default.param, local.params, global.params) {
  if (!is.null(local.params[[arg]]))
    local.params[[arg]]
  else if (!is.null(global.params[[arg]]))
    global.params[[arg]]
  else
    default.param
}

#' Print the default values for every trackvizir parameter
#'
#' @return Invisibly returns the named list of defaults.
#' @examples
#' defaults <- trackvizir_defaults()
#' head(names(defaults))
#' @export
trackvizir_defaults <- function() {
  defaults <- DEFAULT_ARGS()
  lines <- vapply(seq_along(defaults), function(i) {
    val <- if (is.null(defaults[[i]])) "NULL"
      else paste0(format(defaults[[i]]), collapse = ", ")
    paste0(names(defaults)[i], ": ", val)
  }, character(1))
  writeLines(lines)
  invisible(defaults)
}
