#' Vertical / horizontal marker track
#'
#' Render reference lines through the panel. Vertical lines come from
#' `data` (one line per range, anchored at `start()`); horizontal lines
#' come from `y` (a numeric vector of y positions). Either or both may
#' be supplied. Typically used inside [overlay()] to mark positions or
#' thresholds on top of another track:
#'
#' ```r
#' markers <- GRanges("chr1", IRanges(c(2000, 5000), width = 1))
#' # vertical markers at two positions:
#' overlay(track_bar(gr), track_marker(markers, linetype = "dashed"))
#' # horizontal threshold lines at +/- 1:
#' overlay(track_bar(gr), track_marker(y = c(-1, 1), colour = "red"))
#' # both at once:
#' overlay(track_bar(gr), track_marker(markers, y = 0))
#' ```
#'
#' The track is a thin decorator with no y axis. Background is
#' transparent so overlays show the host track through it.
#'
#' @param data Optional [GenomicRanges::GRanges] of positions for
#'   vertical lines. Only `start()` is used; widths are ignored.
#' @param track.name Optional label.
#' @param y Optional numeric vector. When set, draws a horizontal line
#'   at each y value. When this track is overlaid, y values are in the
#'   host panel's y coordinate space (when standalone, the panel y
#'   range is `[0, 1]`).
#' @param linetype Line type (`"solid"`, `"dashed"`, `"dotted"`, etc.).
#' @param colour Line colour.
#' @param line.size Line width.
#' @param rel.size Numeric. Height of this track relative to others.
#' @param ... Any global parameter from [trackvizir()] to override for
#'   this track only.
#' @return A `trackvizir.trackData` object.
#' @export
track_marker <- function(data = NULL, track.name = NULL,
  y = NULL,
  linetype = "dashed", colour = "grey40", line.size = 0.5,
  rel.size = 0.2, ...) {
  if (is.null(data) && (is.null(y) || !length(y)))
    stop("[track_marker] supply at least one of `data` (vertical lines) ",
      "or `y` (horizontal lines)", call. = FALSE)
  prep_track(c(as.list(environment()), list(...)), data, "marker")
}

build_marker <- function(data, ranges, params) {
  if (!is.null(data) && !is(data, "GRanges"))
    stop("[track_marker] `data` must be a GRanges or NULL", call. = FALSE)
  x1 <- start(ranges)[1]; x2 <- end(ranges)[1]
  lt <- params$linetype  %||% "dashed"
  cl <- params$colour    %||% "grey40"
  lw <- params$line.size %||% 0.5
  p <- ggplot()
  if (!is.null(data)) {
    sub <- subsetByOverlaps(data, ranges)
    if (length(sub)) {
      dfv <- data.frame(x = start(sub))
      p <- p + geom_segment(data = dfv,
        aes(x = .data$x, xend = .data$x, y = -Inf, yend = Inf),
        linetype = lt, colour = cl, linewidth = lw,
        alpha = params$alpha, na.rm = TRUE)
    }
  }
  y_vec <- params$y
  if (!is.null(y_vec) && length(y_vec)) {
    dfh <- data.frame(y = as.numeric(y_vec))
    p <- p + geom_segment(data = dfh,
      aes(x = -Inf, xend = Inf, y = .data$y, yend = .data$y),
      linetype = lt, colour = cl, linewidth = lw,
      alpha = params$alpha, na.rm = TRUE)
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
