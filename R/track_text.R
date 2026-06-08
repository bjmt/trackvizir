#' Text-label track
#'
#' Render character labels at positions along the plot window. Each row
#' of `data` contributes one label anchored at `start(data[i])` (or the
#' midpoint, via `text.anchor`). Useful for marking up named features (TSSs,
#' SNPs, primer sites, motif hits) directly on a track row.
#'
#' By default the track is a thin one-row strip with the labels
#' centered vertically. Combine with [overlay()] to place labels on top
#' of another track.
#'
#' @param data A [GenomicRanges::GRanges] with one row per label. The
#'   label text must live in a character metadata column named by
#'   `label.col`.
#' @param track.name Optional label printed beside this row.
#' @param label.col Character. Name of the metadata column holding the
#'   text labels. Defaults to `"label"`.
#' @param text.anchor One of `"start"` (default) or `"midpoint"`. Where each
#'   label is anchored along its range.
#' @param text.size Numeric. Font size for the labels. Defaults to `3`.
#' @param text.colour Optional colour for the labels. Defaults to
#'   `"black"`.
#' @param text.family,text.fontface Font family + face for the labels.
#' @param text.vjust,text.hjust Text alignment passed to [ggplot2::geom_text()].
#' @param rel.size Numeric. Height of this track relative to others.
#' @param ... Any global parameter from [trackvizir()] to override for
#'   this track only.
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' labels <- tv_example$gr[seq(1, 1000, by = 250)]
#' labels$label <- paste0("p", seq_along(labels))
#' trackvizir(tv_example$window) +
#'   track_text(labels)
#' @export
track_text <- function(data, track.name = NULL, label.col = "label",
  text.anchor = c("start", "midpoint"),
  text.size = 3, text.colour = "black",
  text.family = "sans", text.fontface = "plain",
  text.vjust = 0.5, text.hjust = 0.5, rel.size = 0.3, ...) {
  text.anchor <- match.arg(text.anchor)
  prep_track(c(as.list(environment()), list(...)), data, "text")
}

build_text <- function(data, ranges, params) {
  if (!is(data, "GRanges"))
    stop("[track_text] `data` must be a GRanges", call. = FALSE)
  label.col <- params$label.col %||% "label"
  if (!label.col %in% colnames(mcols(data)))
    stop("[track_text] label column '", label.col,
      "' not found in data", call. = FALSE)
  sub <- subsetByOverlaps(data, ranges)
  x1 <- start(ranges)[1]; x2 <- end(ranges)[1]
  if (length(sub)) {
    anchor <- params$text.anchor %||% "start"
    xs <- if (identical(anchor, "midpoint"))
      (start(sub) + end(sub)) / 2 else start(sub)
    lbls <- as.character(mcols(sub)[[label.col]])
    df <- data.frame(x = xs, y = 0.5, label = lbls,
      stringsAsFactors = FALSE)
  } else {
    df <- data.frame(x = double(), y = double(), label = character())
  }
  p <- ggplot()
  if (nrow(df)) {
    p <- p + geom_text(data = df,
      aes(x = .data$x, y = .data$y, label = .data$label),
      size = params$text.size %||% 3,
      colour = params$text.colour %||% "black",
      family = params$text.family %||% "sans",
      fontface = params$text.fontface %||% "plain",
      vjust = params$text.vjust %||% 0.5,
      hjust = params$text.hjust %||% 0.5,
      alpha = params$alpha,
      na.rm = TRUE)
  }
  # Decorator track: no y axis, panel range [0, 1].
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
    build_theme(params)
}
