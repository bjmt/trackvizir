#' Coordinate-bar track
#'
#' A small track showing the start, midpoint, and end coordinates of the
#' plotted region as a labelled bracket. Useful as the bottom track of a
#' figure. The track-name label defaults to bottom-aligned so it sits on
#' the same baseline as the coordinate numbers.
#'
#' @param data Ignored.
#' @param track.name Optional label.
#' @param rel.size Numeric height of the track relative to others.
#' @param coords.style One of `"bracket"` (default) or `"ticks"`. `"bracket"`
#'   draws a span line with start / midpoint / end coordinate labels.
#'   `"ticks"` draws two end ticks plus the seqname (e.g. `chr1`)
#'   centred between them (a leaner option for small panels, or for
#'   multi-range plots where the coords would otherwise dominate).
#' @param zero.line.size,zero.line.colour Style of the coordinate bar.
#' @param compact Whether to remove plot margins (default `TRUE`).
#' @param track.name.vjust Vertical alignment of `track.name`; defaults to 1
#'   (top of text at the anchor) so the label baselines line up with the
#'   coordinate numbers.
#' @param track.name.rel.y Vertical anchor of the side-grob name inside
#'   its row box, defaults to `0.5` so the name sits at the same height
#'   as the coordinate numbers (which are drawn at panel mid-height).
#' @param ... Any global parameter from [trackvizir()] to override for this
#'   track only.
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' trackvizir(tv_example$window) +
#'   track_area(tv_example$gr) +
#'   track_coords()
#' @export
track_coords <- function(data = NULL, track.name = NULL, rel.size = 0.5,
  coords.style = c("bracket", "ticks"),
  zero.line.size = 1, zero.line.colour = "black", compact = TRUE,
  track.name.vjust = 1, track.name.rel.y = 0.5, ...) {
  coords.style <- match.arg(coords.style)
  prep_track(c(as.list(environment()), list(...)), data, "coords")
}

build_coords <- function(data, ranges, params) {
  params$y.axis.line.hide <- TRUE
  params$y.ticks.lines.hide <- TRUE
  params$y.ticks.labels.outside.hide <- TRUE
  style <- params$coords.style %||% "bracket"
  # Numbers sit at y=0 with vjust=1 (top of text at y=0). The bracket
  # spans y=[0.5, 1]; the "ticks" style uses a single horizontal line at
  # y=1 with two short downward ticks. A single y reference for the
  # labels keeps the bottom-aligned `track.name` baselining with the
  # coordinate text in either style.
  num_y <- 0
  p <- ggplot()
  if (identical(style, "ticks")) {
    # Two end ticks at y=[0.6, 1]; no span line so the seqname text
    # underneath isn't crowded.
    p <- p +
      geom_segment(aes(y = 0.6, yend = 1, x = 1, xend = 1),
        linewidth = params$zero.line.size / 2,
        colour = params$zero.line.colour) +
      geom_segment(aes(y = 0.6, yend = 1, x = 2, xend = 2),
        linewidth = params$zero.line.size / 2,
        colour = params$zero.line.colour) +
      annotate("text", x = 1, y = num_y, vjust = 1, hjust = 0,
        size = params$coord.text.size, colour = params$coord.text.colour,
        family = params$coord.text.family,
        fontface = params$coord.text.fontface,
        label = format(start(ranges), scientific = FALSE, big.mark = ",")) +
      annotate("text", x = 2, y = num_y, vjust = 1, hjust = 1,
        size = params$coord.text.size, colour = params$coord.text.colour,
        family = params$coord.text.family,
        fontface = params$coord.text.fontface,
        label = format(end(ranges), scientific = FALSE, big.mark = ",")) +
      annotate("text", x = 1.5, y = num_y, vjust = 1, hjust = 0.5,
        size = params$coord.text.size, colour = params$coord.text.colour,
        family = params$coord.text.family,
        fontface = params$coord.text.fontface,
        label = as.character(seqnames(ranges)[1]))
  } else {
    p <- p +
      geom_segment(aes(y = 1, yend = 1, x = 1, xend = 2),
        linewidth = params$zero.line.size, colour = params$zero.line.colour) +
      geom_segment(aes(y = 0.5, yend = 1, x = 1, xend = 1),
        linewidth = params$zero.line.size / 2,
        colour = params$zero.line.colour) +
      geom_segment(aes(y = 0.5, yend = 1, x = 2, xend = 2),
        linewidth = params$zero.line.size / 2,
        colour = params$zero.line.colour) +
      geom_segment(aes(y = 0.5, yend = 1, x = 1.5, xend = 1.5),
        linewidth = params$zero.line.size / 2,
        colour = params$zero.line.colour) +
      annotate("text", x = 1, y = num_y, vjust = 1, hjust = 0,
        size = params$coord.text.size, colour = params$coord.text.colour,
        family = params$coord.text.family,
        fontface = params$coord.text.fontface,
        label = format(start(ranges), scientific = FALSE, big.mark = ",")) +
      annotate("text", x = 1.5, y = num_y, vjust = 1, hjust = 0.5,
        size = params$coord.text.size, colour = params$coord.text.colour,
        family = params$coord.text.family,
        fontface = params$coord.text.fontface,
        label = format(round(mean(c(end(ranges), start(ranges)))),
          scientific = FALSE, big.mark = ",")) +
      annotate("text", x = 2, y = num_y, vjust = 1, hjust = 1,
        size = params$coord.text.size, colour = params$coord.text.colour,
        family = params$coord.text.family,
        fontface = params$coord.text.fontface,
        label = format(end(ranges), scientific = FALSE, big.mark = ","))
  }
  p <- p +
    scale_y_continuous(expand = c(0, 0), breaks = c(-1, 1),
      limits = c(-1, 1), labels = c(NA, NA)) +
    ylab(NULL) +
    scale_x_continuous(expand = expansion(params$x.scale.expansion),
      limits = c(1, 2)) +
    theme_bw() +
    build_theme(params)
  if (!is.null(params$aspect.ratio))
    p <- p + theme(aspect.ratio = params$aspect.ratio)
  p
}
