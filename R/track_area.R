#' Area track
#'
#' Plot scored ranges as a filled area. Values below zero are coloured with
#' `colour.neg` and clipped at the zero line.
#'
#' @inheritParams track_bar
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' trackvizir(tv_example$window) +
#'   track_area(tv_example$gr, "coverage")
#' @export
track_area <- function(data, track.name = NULL, ...) {
  prep_track(c(as.list(environment()), list(...)), data, "area")
}

build_area <- function(data, ranges, params) {
  x1 <- start(ranges)[1]; x2 <- end(ranges)[1]
  if (is.null(params$nbins) && is.null(params$bin.size)) {
    # Share score-column selection and validation with the other signal
    # tracks, then expand each raw interval to its inclusive endpoints.
    raw <- bin_track_data(data, ranges, params, "track_area")
    final <- data.frame(
      x      = c(rbind(raw$x - (raw$width - 1) / 2,
                      raw$x + (raw$width - 1) / 2)),
      y      = rep(raw$y, each = 2),
      strand = rep(raw$strand, each = 2)
    )
    # Clamp x to the window so a feature straddling an edge fills only up to
    # the boundary instead of bleeding into the x-scale expansion margin.
    final$x <- pmax(pmin(final$x, x2), x1)
    final <- final[!duplicated(final[c("x", "strand")]), ]
  } else {
    final <- bin_track_data(data, ranges, params, "track_area")
    final$width <- NULL
  }
  if (!params$ignore.strand) final <- fix_data_by_strand(final, final$strand)
  final <- apply_smoothing(final, params)
  final <- apply_transformation(final, params)
  p <- ggplot(final, aes(.data$x, .data$y))
  if (params$zero.line) {
    p <- p + zero_line_layer(ranges, params)
  }
  barcols <- strand_fill_colours(params)
  p <- p +
    geom_area(data = function(d) d[d$y > 0, ], aes(fill = .data$y < 0),
      alpha = params$alpha, na.rm = TRUE) +
    geom_area(data = function(d) d[d$y < 0, ], aes(fill = .data$y < 0),
      alpha = params$alpha, na.rm = TRUE) +
    scale_fill_manual(values = barcols, guide = "none") +
    scale_x_continuous(
      limits = c(start(ranges)[1], end(ranges)[1]), oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion))
  build_plot_shell(p, final, params, ranges)
}
