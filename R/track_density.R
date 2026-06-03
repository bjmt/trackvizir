#' Density (heatmap-strip) track
#'
#' Plot scored ranges as a single row of coloured tiles. Each bin's score is
#' mapped to a fill colour. With `colour.lut = NULL`, a diverging
#' red/grey/blue gradient centred on zero is used; with a vector
#' `colour.lut`, a discrete `scale_fill_viridis_c`-style mapping is used.
#'
#' @inheritParams track_bar
#' @param density.colour.low,density.colour.mid,density.colour.high
#'   Three colours for the diverging gradient when `colour.lut` is `NULL`.
#' @param density.limits Numeric length-2 vector or `NULL`. Limits for the
#'   colour scale; defaults to the data range.
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' trackvizir(tv_example$window) +
#'   track_density(tv_example$gr, "density")
#' @export
track_density <- function(data, track.name = NULL,
  density.colour.low = "#3B4CC0", density.colour.mid = "white",
  density.colour.high = "#B40426", density.limits = NULL, ...) {
  args <- c(as.list(environment()), list(...))
  if (is.null(args$y.axis.hide)) args$y.axis.hide <- TRUE
  prep_track(args, data, "density")
}

build_density <- function(data, ranges, params) {
  final <- prep_track_data(data, ranges, params, "track_density")
  final <- final[!is.na(final$y), ]
  if (!nrow(final))
    return(.empty_panel(ranges, params, c(0.5, 1.5)))
  if (!"width" %in% names(final))
    final$width <- (end(ranges)[1] - start(ranges)[1]) / max(nrow(final), 1)
  lims <- params$density.limits %||% range(final$y, finite = TRUE)
  use_lut <- !is.null(params$colour.lut)
  p <- ggplot(final, aes(.data$x, y = 1, fill = .data$y)) +
    geom_tile(aes(width = .data$width), height = 1, na.rm = TRUE,
      alpha = params$alpha)
  if (use_lut) {
    p <- p + ggplot2::scale_fill_gradientn(colours = params$colour.lut,
      limits = lims, oob = scales::oob_squish_any, guide = "none")
  } else {
    p <- p + scale_fill_gradient2(
      low  = params$density.colour.low  %||% "#3B4CC0",
      mid  = params$density.colour.mid  %||% "white",
      high = params$density.colour.high %||% "#B40426",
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
