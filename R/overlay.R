#' Overlay multiple tracks in a single row
#'
#' Combine two or more tracks into one row of the figure, all sharing the
#' same panel (the same x and y limits). Useful when you want to compare
#' independent signals directly, say a forward-strand against a
#' reverse-strand coverage overlay, or a smoothed signal against the raw one.
#'
#' The first track passed in is the *base*: its y axis, theme, and labels
#' are kept. Every subsequent track is rendered with a transparent
#' background and stripped axes so it visually layers on top of the base.
#' Set `alpha` on each sub-track (e.g. `alpha = 0.5`) so both signals
#' remain visible.
#'
#' @param ... Two or more `trackvizir.trackData` objects (the output of
#'   `track_*()` constructors). `vspace()` objects are not allowed.
#' @param track.name Optional label for the row. If `NULL`, the first
#'   sub-track's `track.name` is used.
#' @param rel.size Numeric height of the combined row. Defaults to `1`.
#'
#' @return A `trackvizir.trackData` object that fits into a `+` chain like
#'   any other track constructor.
#'
#' @examples
#' if (requireNamespace("GenomicRanges", quietly = TRUE)) {
#'   r <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 1000))
#'   GenomeInfoDb::seqlengths(r) <- c(chr1 = 1000)
#'   gr1 <- GenomicRanges::GRanges("chr1",
#'     IRanges::IRanges(seq(1, 991, 10), seq(10, 1000, 10)),
#'     score = sin(seq_len(100) / 5))
#'   gr2 <- GenomicRanges::GRanges("chr1",
#'     IRanges::IRanges(seq(1, 991, 10), seq(10, 1000, 10)),
#'     score = cos(seq_len(100) / 5))
#'   trackvizir(r) +
#'     overlay(
#'       track_area(gr1, "sin", colour.pos = "blue", alpha = 0.5),
#'       track_area(gr2, "cos", colour.pos = "red",  alpha = 0.5),
#'       track.name = "sin/cos") +
#'     track_coords()
#' }
#'
#' @export
overlay <- function(..., track.name = NULL, rel.size = 1) {
  sub <- list(...)
  if (length(sub) < 2L)
    stop("[overlay] need at least 2 tracks", call. = FALSE)
  for (i in seq_along(sub)) {
    if (!inherits(sub[[i]], "trackvizir.trackData"))
      stop("[overlay] arg ", i, " is not a trackvizir.trackData object",
        call. = FALSE)
    if (inherits(sub[[i]], "trackvizir.vspace"))
      stop("[overlay] vspace() cannot be overlaid", call. = FALSE)
  }
  if (is.null(track.name)) track.name <- sub[[1]]$Params$track.name
  args <- list(track.name = track.name, rel.size = rel.size)
  prep_track(args, sub, "overlay")
}

# Build sub-track ggplots, layer them via patchwork::inset_element. Base
# (sub[[1]]) keeps its theme; sub[[2..]] are rendered transparent.
build_overlay <- function(data, ranges, params) {
  sub <- data
  # Suppress highlight rects inside sub-tracks: they're drawn once at the
  # outer build_track level for this overlay row, so re-adding them inside
  # each sub-track would compound visually.
  sub_params <- params
  sub_params$highlight.ranges <- NULL
  built <- vector("list", length(sub))
  for (i in seq_along(sub)) {
    # Sub-tracks always render at the outer panel's range, so strip any
    # per-sub-track Ranges so they can't override the slice the outer
    # build_plot already picked.
    sub_i <- sub[[i]]
    sub_i$Ranges <- NULL
    built[[i]] <- build_track(sub_i, global.params = sub_params,
      global.ranges = ranges, track_num = params$track_num,
      column_index = params$column_index %||% 1L)
  }
  base <- built[[1]]$trackPlot
  if (is.null(base))
    stop("[overlay] base track produced no plot", call. = FALSE)

  for (i in seq.int(2L, length(built))) {
    over <- built[[i]]$trackPlot
    if (is.null(over)) next
    over <- over + theme(
      axis.line       = element_blank(),
      axis.text       = element_blank(),
      axis.ticks      = element_blank(),
      axis.title      = element_blank(),
      panel.background = element_rect(fill = NA, colour = NA),
      panel.border     = element_blank(),
      panel.grid       = element_blank(),
      plot.background  = element_rect(fill = NA, colour = NA),
      plot.margin      = margin())
    base <- base + patchwork::inset_element(over,
      left = 0, bottom = 0, right = 1, top = 1,
      align_to = "panel", on_top = TRUE, clip = FALSE,
      ignore_tag = TRUE)
  }
  base
}
