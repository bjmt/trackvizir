#' Horizontal-line track
#'
#' Render a horizontal line at each y position in `y`. Typically used
#' inside [overlay()] to add reference / threshold lines to another
#' track:
#'
#' ```r
#' overlay(track_bar(gr), track_hline(c(-1, 1), colour = "red"))
#' ```
#'
#' The track is a thin decorator with no y axis and a transparent
#' background so overlays show the host track through it. When
#' overlaid, `y` values are in the host panel's y coordinate space
#' (when standalone, the panel y range is `[0, 1]`). For vertical
#' position markers driven by a GRanges, use [track_vline()].
#'
#' @param y Numeric vector. One horizontal line is drawn at each value.
#' @param track.name Optional label.
#' @param linetype Line type (`"solid"`, `"dashed"`, `"dotted"`, etc.).
#' @param colour Line colour.
#' @param line.size Line width.
#' @param rel.size Numeric. Height of this track relative to others.
#' @param ... Any global parameter from [trackvizir()] to override for
#'   this track only.
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' trackvizir(tv_example$window) +
#'   track_line(tv_example$gr) +
#'   track_hline(0)
#' @export
track_hline <- function(y, track.name = NULL,
  linetype = "dashed", colour = "grey40", line.size = 0.5,
  rel.size = 0.2, ...) {
  if (missing(y) || is.null(y) || !length(y) || !is.numeric(y))
    stop("[track_hline] `y` must be a non-empty numeric vector",
      call. = FALSE)
  prep_track(c(as.list(environment()), list(...)), NULL, "hline")
}

build_hline <- function(data, ranges, params) {
  p <- ggplot()
  y_vec <- params$y
  if (!is.null(y_vec) && length(y_vec)) {
    df <- data.frame(y = as.numeric(y_vec))
    p <- p + geom_segment(data = df,
      aes(x = -Inf, xend = Inf, y = .data$y, yend = .data$y),
      linetype = params$linetype %||% "dashed",
      colour = params$colour %||% "grey40",
      linewidth = params$line.size %||% 0.5,
      alpha = params$alpha, na.rm = TRUE)
  }
  .decorate_line_panel(p, ranges, params)
}
