#' Insert a vertical spacer between tracks
#'
#' A `vspace()` adds blank vertical space (no plot, no axis) to a track group.
#' Highlights drawn behind tracks (via `highlight.ranges`) continue through
#' the gap.
#'
#' @param rel.size Numeric in `[-1, 1]`. Height of the spacer relative to a
#'   default track. Negative values are accepted but currently behave the
#'   same as `0` (patchwork's row layout doesn't shrink rows past their
#'   contents). To render multiple tracks in a single panel, use [overlay()].
#' @param ... Additional parameters; currently unused.
#'
#' @return A `trackvizir.vspace` / `trackvizir.trackData` object.
#'
#' @examples
#' if (requireNamespace("GenomicRanges", quietly = TRUE)) {
#'   r <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 100))
#'   trackvizir(r) + vspace(0.5)
#' }
#'
#' @export
vspace <- function(rel.size = 0.2, ...) {
  if (abs(rel.size) > 1)
    stop("[vspace] rel.size must be in [-1, 1]", call. = FALSE)
  prep_track(c(as.list(environment()), list(...)), NULL, "vspace")
}

# A vspace's "plot" is a fully transparent panel sized to the global ranges.
# add_highlight_layer() (called in build_track) draws highlight rects across
# its panel so a vertical band is continuous through the gap.
build_vspace <- function(data, ranges, params) {
  if (is.null(ranges) || is.null(params$highlight.ranges)) return(NULL)
  x1 <- start(ranges)[1]; x2 <- end(ranges)[1]
  ggplot() +
    scale_x_continuous(limits = c(x1, x2), oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion)) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, 1)) +
    ylab(NULL) +
    theme_void() +
    theme(plot.margin = margin())
}
