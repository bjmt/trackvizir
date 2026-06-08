#' Heatmap-strip track
#'
#' Plot scored ranges as a single row of coloured tiles, each bin shaded by its
#' value. With `colour.lut = NULL`, a diverging red/grey/blue gradient centred
#' on zero is used; with a vector `colour.lut`, a continuous
#' `scale_fill_gradientn` mapping is used. (For the count of features per bin,
#' see [track_density()].)
#'
#' @inheritParams track_bar
#' @param heatmap.colour.low,heatmap.colour.mid,heatmap.colour.high
#'   Three colours for the diverging gradient when `colour.lut` is `NULL`.
#' @param heatmap.limits Numeric length-2 vector or `NULL`. Limits for the
#'   colour scale; defaults to the data range.
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' trackvizir(tv_example$window) +
#'   track_heatmap(tv_example$gr, "heatmap")
#' @export
track_heatmap <- function(data, track.name = NULL,
  heatmap.colour.low = "#3B4CC0", heatmap.colour.mid = "white",
  heatmap.colour.high = "#B40426", heatmap.limits = NULL, ...) {
  args <- c(as.list(environment()), list(...))
  if (is.null(args$y.axis.hide)) args$y.axis.hide <- TRUE
  prep_track(args, data, "heatmap")
}

build_heatmap <- function(data, ranges, params) {
  final <- prep_track_data(data, ranges, params, "track_heatmap")
  final <- final[!is.na(final$y), ]
  if (!nrow(final))
    return(.empty_panel(ranges, params, c(0.5, 1.5)))
  if (!"width" %in% names(final))
    final$width <- (end(ranges)[1] - start(ranges)[1]) / max(nrow(final), 1)
  lims <- params$heatmap.limits %||% range(final$y, finite = TRUE)
  use_lut <- !is.null(params$colour.lut)
  p <- ggplot(final, aes(.data$x, y = 1, fill = .data$y)) +
    geom_tile(aes(width = .data$width), height = 1, na.rm = TRUE,
      alpha = params$alpha)
  if (use_lut) {
    p <- p + ggplot2::scale_fill_gradientn(colours = params$colour.lut,
      limits = lims, oob = scales::oob_squish_any, guide = "none")
  } else {
    p <- p + scale_fill_gradient2(
      low  = params$heatmap.colour.low  %||% "#3B4CC0",
      mid  = params$heatmap.colour.mid  %||% "white",
      high = params$heatmap.colour.high %||% "#B40426",
      midpoint = mean(lims), limits = lims,
      oob = scales::oob_squish_any, guide = "none")
  }
  p <- p +
    scale_x_continuous(
      limits = c(start(ranges)[1], end(ranges)[1]), oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion)) +
    scale_y_continuous(expand = c(0, 0), limits = c(0.5, 1.5),
      breaks = c(0.5, 1.5), labels = c(NA, NA)) +
    ylab(NULL) +
    theme_bw() +
    build_theme(params)
  if (!is.null(params$aspect.ratio))
    p <- p + theme(aspect.ratio = params$aspect.ratio)
  p
}
