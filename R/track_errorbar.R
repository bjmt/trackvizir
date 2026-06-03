#' Error-bar track
#'
#' Render scored ranges as error bars: vertical segments with caps at the
#' lower and upper bound. The input `data` is a [GenomicRanges::GRanges]
#' with two numeric metadata columns naming the lower and upper bounds for
#' each range. No binning is performed here; whatever ranges overlap the
#' plot window are drawn as-is.
#'
#' @inheritParams track_bar
#' @param low.col Character. Metadata column name for the lower bound.
#'   Defaults to `"low"`.
#' @param high.col Character. Metadata column name for the upper bound.
#'   Defaults to `"high"`.
#' @param errorbar.width Numeric, cap width in bp. `NULL` (the default)
#'   auto-sizes the cap to 0.5% of the panel width so a fresh
#'   `track_errorbar()` is visually distinct from a [track_linerange()]
#'   without any tuning. Pass `0` to suppress the caps entirely, or any
#'   positive number to set an explicit bp width.
#' @param line.size Numeric. Line width of the segment.
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' gr <- tv_example$gr
#' gr$low <- gr$score - 0.5
#' gr$high <- gr$score + 0.5
#' trackvizir(tv_example$window) +
#'   track_errorbar(gr)
#' @export
track_errorbar <- function(data, track.name = NULL,
  low.col = "low", high.col = "high",
  errorbar.width = NULL, line.size = 0.5, ...) {
  prep_track(c(as.list(environment()), list(...)), data, "errorbar")
}

build_errorbar <- function(data, ranges, params) {
  df <- .extract_range_columns(data, ranges, params, "track_errorbar",
    low_col = params$low.col %||% "low",
    high_col = params$high.col %||% "high")
  p <- ggplot(df, aes(x = .data$x, ymin = .data$low, ymax = .data$high))
  if (params$zero.line) p <- p + zero_line_layer(ranges, params)
  # NULL -> auto-size to 0.5% of the panel; 0 stays 0 so users can
  # opt out explicitly.
  cap <- if (is.null(params$errorbar.width))
    (end(ranges)[1] - start(ranges)[1]) * 0.005
  else
    params$errorbar.width
  p <- p +
    ggplot2::geom_errorbar(width = cap,
      linewidth = params$line.size %||% 0.5,
      colour = params$colour.pos,
      alpha = params$alpha, na.rm = TRUE) +
    scale_x_continuous(limits = c(start(ranges)[1], end(ranges)[1]),
      oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion))
  # Use low/high as the y-range source for build_plot_shell.
  final <- data.frame(y = c(df$low, df$high))
  build_plot_shell(p, final, params, ranges)
}

# Shared helper for the range track family. Slices `data` to ranges,
# pulls the named columns into a tidy data frame with (x, low, high,
# and optionally mid). Errors clearly when a requested column is missing.
.extract_range_columns <- function(data, ranges, params, where,
  low_col, high_col, mid_col = NULL) {
  if (!is(data, "GRanges"))
    stop("[", where, "] `data` must be a GRanges", call. = FALSE)
  sub <- subsetByOverlaps(data, ranges)
  mc <- colnames(mcols(sub))
  for (col in c(low_col, high_col, mid_col)) {
    if (!is.null(col) && !col %in% mc)
      stop("[", where, "] metadata column '", col, "' not found in data",
        call. = FALSE)
  }
  out <- data.frame(
    x    = (start(sub) + end(sub)) / 2,
    low  = as.numeric(mcols(sub)[[low_col]]),
    high = as.numeric(mcols(sub)[[high_col]]))
  if (!is.null(mid_col))
    out$mid <- as.numeric(mcols(sub)[[mid_col]])
  out
}
