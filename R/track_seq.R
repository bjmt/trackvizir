#' Plain sequence track
#'
#' A single-row band of coloured nucleotide letters covering the plot
#' window. Like [track_dynseq()], but with every letter rendered at the same
#' fixed height (no scoring). Useful as a reference strip at small genomic
#' zooms, where the underlying DNA is what matters.
#'
#' @param genome The reference sequence. One of:
#'   - a `BSgenome` object (from the BSgenome package),
#'   - a named `DNAStringSet` (or other `XStringSet`) keyed by chromosome,
#'   - a named character vector keyed by chromosome.
#' @param track.name Optional label.
#' @param rel.size Numeric height of the track relative to others.
#' @param colour.scheme Named character vector mapping each letter to a
#'   colour. Defaults to the universalmotif DNA palette.
#' @param ... Any global parameter from [trackvizir()] to override for this
#'   track only.
#'
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' trackvizir(GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 60))) +
#'   track_seq(genome = tv_example$genome)
#' @export
track_seq <- function(genome = NULL, track.name = NULL, rel.size = 0.3,
  colour.scheme = NULL, ...) {
  if (is.null(genome))
    stop("[track_seq] `genome` must be supplied (BSgenome, DNAStringSet, ",
      "or named character vector)", call. = FALSE)
  args <- c(as.list(environment()), list(...))
  prep_track(args, NULL, "seq")
}

build_seq <- function(data, ranges, params) {
  if (is.null(params$genome))
    stop("[track_seq] `genome` is required", call. = FALSE)
  seq_str <- fetch_genome_seq(params$genome, ranges)
  letters_vec <- toupper(strsplit(seq_str, "", fixed = TRUE)[[1]])
  if (!length(letters_vec)) return(.empty_panel(ranges, params, c(0, 1)))

  bp_x <- start(ranges)[1]:(start(ranges)[1] + length(letters_vec) - 1)

  # One column per bp, height 1 for the present base, 0 elsewhere.
  alph <- sort(unique(letters_vec))
  mat <- matrix(0, nrow = length(alph), ncol = length(letters_vec),
    dimnames = list(alph, NULL))
  mat[cbind(match(letters_vec, alph), seq_along(letters_vec))] <- 1

  pdat <- make_matrix_polygon_data(mat,
    min.height = 0, x.spacer = 0.04, y.spacer = 0, flip.neg = FALSE)
  pdat <- pdat[!is.na(pdat$x), , drop = FALSE]

  if (!nrow(pdat)) return(.empty_panel(ranges, params, c(0, 1)))

  # Shift polygons so column i occupies [bp_x[i], bp_x[i] + 1): keeps the
  # first and last letters inside the panel x scale (no edge clipping).
  pdat$x <- pdat$x + bp_x[1] - 0.5

  cs <- params$colour.scheme %||% params$motif.colour.scheme %||%
    default_letter_colours(alph) %||%
    setNames(rep("black", length(alph)), alph)

  p <- ggplot(pdat, aes(x = .data$x, y = .data$y, group = .data$letter.id,
      fill = .data$group)) +
    geom_polygon(na.rm = TRUE) +
    scale_fill_manual(values = cs, guide = "none") +
    scale_x_continuous(
      limits = c(start(ranges)[1], end(ranges)[1]), oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion)) +
    scale_y_continuous(expand = c(0.02, 0), limits = c(0, 1),
      breaks = c(0, 1), labels = c(NA, NA)) +
    ylab(NULL) +
    theme_bw() +
    build_theme(params)
  if (!is.null(params$aspect.ratio))
    p <- p + theme(aspect.ratio = params$aspect.ratio)
  p
}
