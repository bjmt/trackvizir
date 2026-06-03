#' Draw zoom lines between an overview track and a zoomed-in track
#'
#' Insert connector lines between two stacked tracks where one shows a
#' sub-region (a "zoom") of the other. Placed like [vspace()], a `zoom_lines()`
#' element sits directly between the two tracks whose `ranges` differ: it reads
#' its immediate neighbours, works out which one is the wider parent and which
#' is the zoomed child from their ranges, and fans two lines from the zoom
#' window in the overview out to the full width of the zoomed panel. It works
#' whether the wider track is above (zoom in) or below (zoom out).
#'
#' To also shade the zoomed region inside the overview panel, give that track a
#' `highlight.ranges` matching the child window.
#'
#' Multi-range (faceted) rows are supported column by column when both
#' neighbours have the same number of panels and their widths line up (set
#' `equal.panel.widths = TRUE`). A single overview panel fanning out to several
#' separate detail panels is not supported; that column renders blank.
#'
#' @param rel.size Numeric. Height of the connector relative to a default
#'   track. The connector is usually short; the default `0.2` is a thin band.
#' @param ... Any global parameter from [trackvizir()] to override for this
#'   element only (e.g. `zoom.line.colour`, `zoom.line.type`, `zoom.fill`).
#'
#' @return A `trackvizir.trackData` object.
#'
#' @examples
#' if (requireNamespace("GenomicRanges", quietly = TRUE)) {
#'   wide <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 10000))
#'   gr <- GenomicRanges::GRanges("chr1",
#'     IRanges::IRanges(seq(1, 9901, 100), width = 100))
#'   gr$score <- runif(length(gr))
#'   trackvizir(wide) +
#'     track_line(gr) +
#'     zoom_lines() +
#'     track_line(gr, ranges = "chr1:4000-6000")
#' }
#'
#' @export
zoom_lines <- function(rel.size = 0.2, ...) {
  prep_track(c(as.list(environment()), list(...)), NULL, "zoom")
}

build_zoom <- function(data, ranges, params) {
  above <- params$.zoom.above
  below <- params$.zoom.below
  j <- params$column_index %||% 1L
  # Only message once (column 1) so faceted rows don't repeat it.
  msg_once <- function(m) if (isTRUE(j == 1L)) message(m)

  if (is.null(above) || is.null(below)) {
    msg_once("[zoom] a zoom connector needs a track on both sides; skipping.")
    return(.zoom_blank(ranges, params))
  }
  # Column-wise zoom needs the two neighbours to share a panel structure. A
  # single overview fanning out to several detail panels is not supported.
  if (length(above) != length(below) || j > length(above)) {
    msg_once(paste0("[zoom] neighbours have mismatched panel counts; zoom ",
      "lines need single-panel or matching column-wise neighbours."))
    return(.zoom_blank(ranges, params))
  }

  rel <- .zoom_relationship(above[j], below[j])
  if (is.null(rel)) return(.zoom_blank(ranges, params))  # disjoint / identical

  ps <- start(rel$parent); pe <- end(rel$parent)
  cs <- start(rel$child);  ce <- end(rel$child)
  py <- rel$parent_y; cy <- 1 - py

  # Left line: child's left edge (in the overview) out to the panel's left
  # edge; right line mirrors it. Drawn in the parent's x-scale so the
  # endpoints align with both panels' data edges (shared x expansion).
  seg <- data.frame(x = c(cs, ce), xend = c(ps, pe),
    y = c(py, py), yend = c(cy, cy))

  p <- ggplot()
  fill <- params$zoom.fill
  if (!is.null(fill) && !is.na(fill)) {
    poly <- data.frame(x = c(cs, ce, pe, ps), y = c(py, py, cy, cy))
    p <- p + geom_polygon(aes(x = .data$x, y = .data$y), data = poly,
      fill = fill, alpha = params$zoom.fill.alpha %||% 0.15, colour = NA)
  }
  p +
    geom_segment(aes(x = .data$x, y = .data$y,
        xend = .data$xend, yend = .data$yend),
      data = seg,
      colour = params$zoom.line.colour %||% "grey30",
      linewidth = params$zoom.line.size %||% 0.3,
      linetype = params$zoom.line.type %||% "dashed") +
    scale_x_continuous(limits = c(ps, pe), oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    ylab(NULL) +
    theme_void() +
    theme(plot.margin = margin()) +
    coord_cartesian(clip = "off")
}

# Classify two single-range windows on the same chromosome. Returns the wider
# (parent) and narrower (child) range plus `parent_y` (1 if the parent is the
# track above, 0 if below), or NULL when there is no zoom relationship
# (different seqnames, identical windows, or neither contains the other).
.zoom_relationship <- function(a, b) {
  if (as.character(seqnames(a)) != as.character(seqnames(b))) return(NULL)
  a_in_b <- start(b) <= start(a) && end(b) >= end(a)
  b_in_a <- start(a) <= start(b) && end(a) >= end(b)
  if (a_in_b && b_in_a) return(NULL)                 # identical windows
  if (b_in_a) return(list(parent = a, child = b, parent_y = 1))  # parent above
  if (a_in_b) return(list(parent = b, child = a, parent_y = 0))  # parent below
  NULL
}

# Transparent placeholder panel matching the track x scale (used when there is
# nothing to connect). Mirrors the vspace blank panel.
.zoom_blank <- function(ranges, params) {
  x1 <- start(ranges)[1]; x2 <- end(ranges)[1]
  ggplot() +
    scale_x_continuous(limits = c(x1, x2), oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    ylab(NULL) +
    theme_void() +
    theme(plot.margin = margin())
}
