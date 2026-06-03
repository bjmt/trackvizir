#' Scale-bar track
#'
#' A small track showing a labelled bar of fixed genomic width (e.g. `"5 kb"`)
#' that lines up with the other tracks horizontally.
#'
#' @param data Ignored.
#' @param track.name Optional label.
#' @param rel.size Numeric height of the track relative to others.
#' @param scalebar.width Numeric. Bar width in bp. If `NULL` (default), a
#'   "nice" power-of-ten value covering ~10% of the plot range is chosen
#'   automatically.
#' @param scalebar.label Character. Override the label (e.g. `"5 kb"`). If
#'   `NULL`, the label is generated from the chosen width using `bp`, `kb`,
#'   or `Mb` units.
#' @param scalebar.position One of `"bottomleft"`, `"bottomright"`,
#'   `"topleft"`, `"topright"`.
#' @param scalebar.line.size Numeric. Line width of the bar.
#' @param ... Any global parameter from [trackvizir()] to override for this
#'   track only.
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' trackvizir(tv_example$window) +
#'   track_area(tv_example$gr) +
#'   track_scalebar()
#' @export
track_scalebar <- function(data = NULL, track.name = NULL, rel.size = 0.25,
  scalebar.width = NULL, scalebar.label = NULL,
  scalebar.position = c("bottomright", "bottomleft", "topleft", "topright"),
  scalebar.line.size = 1.2, ...) {
  scalebar.position <- match.arg(scalebar.position)
  prep_track(c(as.list(environment()), list(...)), data, "scalebar")
}

.nice_scalebar_width <- function(rng_width) {
  target <- rng_width * 0.1
  exp10 <- floor(log10(target))
  base <- 10 ^ exp10
  for (mult in c(5, 2, 1)) {
    if (mult * base <= target) return(mult * base)
  }
  base
}

.format_bp_label <- function(bp) {
  if (bp >= 1e6 && bp %% 1e6 == 0) return(paste0(bp / 1e6, " Mb"))
  if (bp >= 1e3 && bp %% 1e3 == 0) return(paste0(bp / 1e3, " kb"))
  paste0(bp, " bp")
}

build_scalebar <- function(data, ranges, params) {
  params$y.axis.line.hide <- TRUE
  params$y.ticks.lines.hide <- TRUE
  params$y.ticks.labels.outside.hide <- TRUE
  x1 <- start(ranges)[1]; x2 <- end(ranges)[1]
  rng <- x2 - x1
  width <- params$scalebar.width %||% .nice_scalebar_width(rng)
  label <- params$scalebar.label %||% .format_bp_label(width)
  pos <- params$scalebar.position %||% "bottomright"
  pad <- rng * 0.02
  if (grepl("right", pos)) {
    bar_xe <- x2 - pad; bar_xs <- bar_xe - width
  } else {
    bar_xs <- x1 + pad; bar_xe <- bar_xs + width
  }
  # Panel y range is [0, 1]. The bar is drawn with thick linewidth, so its
  # rendered half-thickness extends *above and below* the y coordinate.
  # Place the bar inset from the panel edge with enough room for the label
  # to fit fully inside (no clipping by adjacent rows).
  bar_y <- if (grepl("top", pos)) 0.80 else 0.55
  label_y <- if (grepl("top", pos)) 0.40 else 0.20
  label_vjust <- 0.5
  p <- ggplot() +
    annotate("segment", x = bar_xs, xend = bar_xe, y = bar_y, yend = bar_y,
      linewidth = params$scalebar.line.size %||% 1.2,
      colour = params$coord.text.colour %||% "black",
      lineend = "butt") +
    annotate("text", x = (bar_xs + bar_xe) / 2, y = label_y,
      vjust = label_vjust, hjust = 0.5,
      size = params$coord.text.size,
      colour = params$coord.text.colour,
      family = params$coord.text.family,
      fontface = params$coord.text.fontface,
      label = label) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, 1), labels = c(NA, NA),
      breaks = c(0, 1)) +
    ylab(NULL) +
    scale_x_continuous(limits = c(x1, x2), oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion)) +
    theme_bw() +
    build_theme(params)
  if (!is.null(params$aspect.ratio))
    p <- p + theme(aspect.ratio = params$aspect.ratio)
  p
}
