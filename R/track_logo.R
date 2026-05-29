#' Sequence-logo track
#'
#' Render a sequence logo (in the style of `universalmotif::view_logo()`) at
#' a fixed position on the plot window. Each column of `motif` is drawn at
#' exactly 1 bp width starting from `start(position)`, so the logo letters
#' line up with actual base positions on the genome.
#'
#' The matrix is rendered verbatim, so you can pass an ICM, PPM, CWM, or any
#' other numeric matrix; trackvizir does not transform the values for you.
#' Use `flip.neg = TRUE` to invert negative-height letters (the
#' `view_motifs()` "flipped" convention) when plotting signed matrices.
#'
#' @param motif A numeric matrix with row names (the alphabet, e.g. `A`,
#'   `C`, `G`, `T` for DNA). Row names may include multi-character entries
#'   (e.g. `"AA"`).
#' @param track.name Optional label.
#' @param position Optional [GenomicRanges::GRanges] of length 1, or a
#'   `"chr:start-end"` string. The logo's first column is placed at
#'   `start(position)`; subsequent columns advance by 1 bp. The end
#'   coordinate of `position` is ignored. If `NULL` (default), the logo
#'   starts at the beginning of the plot window.
#' @param colour.scheme Named character vector mapping each individual letter
#'   to a fill colour. If `NULL`, defaults to the universalmotif DNA / RNA
#'   palette when the alphabet matches; otherwise a flat fill is used.
#' @param fill A single colour used when `colour.scheme` is `NULL` and the
#'   alphabet has no built-in palette. Defaults to `"black"`.
#' @param min.height Letters below this fraction of column height are skipped.
#' @param x.spacer,y.spacer Horizontal / vertical padding between adjacent
#'   letters; fractions of column width / total height.
#' @param sort.positions Sort letters within each column by height. Defaults
#'   to `TRUE` (the standard logo presentation, with the tallest letter
#'   stacked on top).
#' @param sort.positions.decreasing Direction of `sort.positions`.
#' @param fit.to.height Optional uniform per-column height. If `NULL`, each
#'   column's height is its own `sum()`.
#' @param flip.neg If `TRUE`, negative-height letters are rendered rotated
#'   180 degrees (the `view_motifs()` "flipped" convention). If `FALSE`,
#'   they simply extend downward.
#' @param ... Any global parameter from [trackvizir()] to override for this
#'   track only.
#'
#' @return A `trackvizir.trackData` object.
#'
#' @examples
#' if (requireNamespace("GenomicRanges", quietly = TRUE)) {
#'   m <- matrix(c(0.7, 0.1, 0.1, 0.1,
#'                 0.1, 0.7, 0.1, 0.1,
#'                 0.1, 0.1, 0.7, 0.1,
#'                 0.1, 0.1, 0.1, 0.7),
#'               nrow = 4, dimnames = list(c("A","C","G","T"), NULL))
#'   trackvizir(GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 100))) +
#'     track_logo(m, "PWM")
#' }
#' @export
track_logo <- function(motif, track.name = NULL, position = NULL,
  colour.scheme = NULL, fill = "black",
  min.height = 0.01, x.spacer = 0.04, y.spacer = 0.01,
  sort.positions = TRUE, sort.positions.decreasing = TRUE,
  fit.to.height = NULL, flip.neg = FALSE, ...) {
  if (!is.matrix(motif) && !is.data.frame(motif))
    stop("[track_logo] `motif` must be a numeric matrix with row names",
      call. = FALSE)
  motif <- as.matrix(motif)
  if (is.null(rownames(motif)))
    stop("[track_logo] `motif` must have row names (the alphabet)",
      call. = FALSE)
  args <- c(as.list(environment()), list(...))
  # prep_track expects the `data` slot; we stash the motif there.
  prep_track(args, motif, "logo")
}

build_logo <- function(data, ranges, params) {
  motif <- data
  pos <- params$position %||% ranges
  if (is.character(pos) && length(pos) == 1L)
    pos <- .parse_ranges_string(pos, "track_logo")
  if (!is(pos, "GRanges") || length(pos) != 1)
    stop("[track_logo] `position` must be a length-1 GRanges or 'chr:start-end' ",
      "string", call. = FALSE)
  x_start <- start(pos)[1]

  pdat <- make_matrix_polygon_data(motif,
    min.height = params$min.height %||% 0.01,
    x.spacer   = params$x.spacer   %||% 0.04,
    y.spacer   = params$y.spacer   %||% 0.01,
    sort.positions = params$sort.positions %||% TRUE,
    sort.positions.decreasing = params$sort.positions.decreasing %||% TRUE,
    fit.to.height = params$fit.to.height,
    flip.neg = params$flip.neg %||% FALSE)
  pdat <- pdat[!is.na(pdat$x), , drop = FALSE]

  if (!nrow(pdat))
    return(.empty_logo_panel(ranges, params))

  # Polygon x is in roughly [0.5, ncol+0.5] with column i centered at i.
  # Shift so column i occupies the half-open interval [x_start + i - 1,
  # x_start + i): the first column sits fully inside the panel even when
  # x_start equals the panel's left edge, so no half-letter clipping.
  pdat$x <- pdat$x + x_start - 0.5

  alph <- sort(unique(unlist(strsplit(rownames(motif), "", fixed = TRUE))))
  cs <- params$colour.scheme %||% params$motif.colour.scheme
  if (is.null(cs)) cs <- default_letter_colours(alph)

  yrange <- range(c(0, pdat$y), na.rm = TRUE)
  if (yrange[1] == yrange[2]) yrange <- yrange + c(-0.5, 0.5)

  p <- ggplot(pdat, aes(x = .data$x, y = .data$y, group = .data$letter.id,
      fill = .data$group)) +
    geom_polygon(na.rm = TRUE) +
    scale_x_continuous(limits = c(start(ranges)[1], end(ranges)[1]), oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion)) +
    scale_y_continuous(expand = c(0.02, 0), limits = yrange) +
    ylab(NULL) +
    theme_bw() +
    build_theme(params)
  if (!is.null(cs)) {
    p <- p + scale_fill_manual(values = cs, guide = "none")
  } else {
    p <- p + scale_fill_manual(
      values = setNames(rep(params$fill %||% "black", length(alph)), alph),
      guide = "none")
  }
  if (!is.null(params$aspect.ratio))
    p <- p + theme(aspect.ratio = params$aspect.ratio)
  p
}

.empty_logo_panel <- function(ranges, params) {
  ggplot() +
    scale_x_continuous(limits = c(start(ranges)[1], end(ranges)[1]), oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion)) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, 1)) +
    ylab(NULL) +
    theme_bw() +
    build_theme(params)
}
