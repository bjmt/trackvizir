#' Inline box-annotation track
#'
#' Render a filled rectangle spanning each range in `data` for the full
#' panel height. Similar to [trackvizir()]'s global `highlight.ranges`,
#' but as a standalone track type that can be combined with
#' [overlay()] to draw boxes only on selected tracks:
#'
#' ```r
#' boxes <- GRanges("chr1", IRanges(c(2000, 5000), c(2500, 5500)))
#' overlay(track_bar(gr), track_box(boxes, box.fill = "lightblue"))
#' ```
#'
#' The track is a thin decorator with no y axis. Background is
#' transparent so overlays show the host track through it.
#'
#' @param data A [GenomicRanges::GRanges] of region bounds. Both
#'   `start()` and `end()` are used.
#' @param track.name Optional label.
#' @param box.fill Box fill colour. Defaults to `"khaki"`.
#' @param box.colour Border colour. Defaults to `NA` (no border).
#' @param box.alpha Fill opacity. Defaults to `0.3`.
#' @param box.ymin,box.ymax Vertical bounds of the box. Defaults `-Inf` / `Inf`
#'   (full panel height). When this track is used inside [overlay()],
#'   the host panel's y axis spans the overlay's `[0, 1]` range, so
#'   passing e.g. `ymin = 0.5, ymax = 1` clips the box to the top half
#'   of the host panel. As a standalone track row, the same scale
#'   applies (the panel y range is `[0, 1]`).
#' @param rel.size Numeric. Height of this track relative to others.
#' @param ... Any global parameter from [trackvizir()] to override for
#'   this track only.
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' trackvizir(tv_example$window) +
#'   track_area(tv_example$gr) +
#'   track_box(tv_example$highlight)
#' @export
track_box <- function(data, track.name = NULL,
  box.fill = "khaki", box.colour = NA, box.alpha = 0.3,
  box.ymin = -Inf, box.ymax = Inf,
  rel.size = 0.2, ...) {
  prep_track(c(as.list(environment()), list(...)), data, "box")
}

build_box <- function(data, ranges, params) {
  if (!is(data, "GRanges"))
    stop("[track_box] `data` must be a GRanges", call. = FALSE)
  sub <- subsetByOverlaps(data, ranges)
  x1 <- start(ranges)[1]; x2 <- end(ranges)[1]
  y_lo <- params$box.ymin %||% -Inf
  y_hi <- params$box.ymax %||% Inf
  p <- ggplot()
  if (length(sub)) {
    # Clamp each box to the window so a box that straddles an edge stops at
    # the boundary instead of bleeding into the x-scale expansion margin.
    xmin <- pmax(start(sub), x1)
    xmax <- pmin(end(sub), x2)
    keep <- xmin < xmax
    if (any(keep))
      p <- p + annotate("rect",
        xmin = xmin[keep], xmax = xmax[keep],
        ymin = y_lo, ymax = y_hi,
        fill = params$box.fill %||% "khaki",
        colour = params$box.colour %||% NA,
        alpha = params$box.alpha %||% 0.3)
  }
  params$y.axis.line.hide <- TRUE
  params$y.ticks.lines.hide <- TRUE
  params$y.ticks.labels.outside.hide <- TRUE
  p +
    scale_x_continuous(limits = c(x1, x2), oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion)) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, 1),
      oob = scales::oob_keep,
      breaks = c(0, 1), labels = c(NA, NA)) +
    ylab(NULL) +
    theme_bw() +
    build_theme(params) +
    theme(panel.background = element_rect(fill = NA, colour = NA),
      panel.border = element_blank(),
      plot.background = element_rect(fill = NA, colour = NA))
}
