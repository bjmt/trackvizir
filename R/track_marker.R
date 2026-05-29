#' Vertical-marker track
#'
#' Render a vertical line at each `start()` position of `data`. By
#' default these run from the bottom to the top of the panel; combine
#' with [overlay()] to draw markers across another track:
#'
#' ```r
#' markers <- GRanges("chr1", IRanges(c(2000, 5000), width = 1))
#' overlay(track_bar(gr), track_marker(markers, linetype = "dashed"))
#' ```
#'
#' The track is a thin decorator with no y axis. Background is
#' transparent so overlays show the host track through it.
#'
#' @param data A [GenomicRanges::GRanges] of positions. Only `start()`
#'   is used; widths are ignored.
#' @param track.name Optional label.
#' @param linetype Line type (`"solid"`, `"dashed"`, `"dotted"`, etc.).
#' @param colour Line colour.
#' @param line.size Line width.
#' @param rel.size Numeric. Height of this track relative to others.
#' @param ... Any global parameter from [trackvizir()] to override for
#'   this track only.
#' @return A `trackvizir.trackData` object.
#' @export
track_marker <- function(data, track.name = NULL,
  linetype = "dashed", colour = "grey40", line.size = 0.5,
  rel.size = 0.2, ...) {
  prep_track(c(as.list(environment()), list(...)), data, "marker")
}

build_marker <- function(data, ranges, params) {
  if (!is(data, "GRanges"))
    stop("[track_marker] `data` must be a GRanges", call. = FALSE)
  sub <- subsetByOverlaps(data, ranges)
  x1 <- start(ranges)[1]; x2 <- end(ranges)[1]
  p <- ggplot()
  if (length(sub)) {
    df <- data.frame(x = start(sub))
    p <- p + geom_segment(data = df,
      aes(x = .data$x, xend = .data$x, y = -Inf, yend = Inf),
      linetype = params$linetype %||% "dashed",
      colour = params$colour %||% "grey40",
      linewidth = params$line.size %||% 0.5,
      alpha = params$alpha, na.rm = TRUE)
  }
  params$y.axis.line.hide <- TRUE
  params$y.ticks.lines.hide <- TRUE
  params$y.ticks.labels.outside.hide <- TRUE
  p +
    scale_x_continuous(limits = c(x1, x2), oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion)) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, 1),
      breaks = c(0, 1), labels = c(NA, NA)) +
    ylab(NULL) +
    theme_bw() +
    build_theme(params) +
    theme(panel.background = element_rect(fill = NA, colour = NA),
      panel.border = element_blank(),
      plot.background = element_rect(fill = NA, colour = NA))
}
