#' Inline box-annotation track
#'
#' Render a filled rectangle spanning each range in `data` for the full
#' panel height. Similar to [trackvizir()]'s global `highlight.ranges`,
#' but as a standalone track type that can be combined with
#' [overlay()] to draw boxes only on selected tracks:
#'
#' ```r
#' boxes <- GRanges("chr1", IRanges(c(2000, 5000), c(2500, 5500)))
#' overlay(track_bar(gr), track_box(boxes, fill = "lightblue"))
#' ```
#'
#' The track is a thin decorator with no y axis. Background is
#' transparent so overlays show the host track through it.
#'
#' @param data A [GenomicRanges::GRanges] of region bounds. Both
#'   `start()` and `end()` are used.
#' @param track.name Optional label.
#' @param fill Box fill colour. Defaults to `"khaki"`.
#' @param colour Border colour. Defaults to `NA` (no border).
#' @param alpha Fill opacity. Defaults to `0.3`.
#' @param rel.size Numeric. Height of this track relative to others.
#' @param ... Any global parameter from [trackvizir()] to override for
#'   this track only.
#' @return A `trackvizir.trackData` object.
#' @export
track_box <- function(data, track.name = NULL,
  fill = "khaki", colour = NA, alpha = 0.3,
  rel.size = 0.2, ...) {
  prep_track(c(as.list(environment()), list(...)), data, "box")
}

build_box <- function(data, ranges, params) {
  if (!is(data, "GRanges"))
    stop("[track_box] `data` must be a GRanges", call. = FALSE)
  sub <- subsetByOverlaps(data, ranges)
  x1 <- start(ranges)[1]; x2 <- end(ranges)[1]
  p <- ggplot()
  if (length(sub)) {
    p <- p + annotate("rect",
      xmin = start(sub), xmax = end(sub),
      ymin = -Inf, ymax = Inf,
      fill = params$fill %||% "khaki",
      colour = params$colour %||% NA,
      alpha = params$alpha %||% 0.3)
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
