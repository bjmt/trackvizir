#' Dynamic-sequence track
#'
#' Render per-base sequence letters scaled by score: positive scores stretch
#' the letter upward, negative scores render it flipped downward
#' (`view_motifs()`
#' `flip.neg = TRUE` convention). Switches automatically to up/down bars when
#' the plot window is too wide for letters to be legible.
#'
#' @param data A [GenomicRanges::GRanges] with a numeric `score` (or set
#'   `score.col`).
#' @param track.name Optional label.
#' @param genome The reference sequence. One of:
#'   - a `BSgenome` object (from the BSgenome package),
#'   - a named `DNAStringSet` (or other `XStringSet`) keyed by chromosome,
#'   - a named character vector keyed by chromosome.
#' @param dynseq.bar `"auto"`, `TRUE`, or `FALSE`. With `"auto"` (the default,
#'   inherited from [trackvizir()]), letters render when the window has fewer
#'   than `dynseq.bar.threshold.bp` bp per inch / 72 (roughly a legible letter
#'   size); otherwise bars are used. `TRUE` / `FALSE` force the corresponding
#'   mode.
#' @param dynseq.bar.threshold.bp Auto-switch threshold; see `dynseq.bar`.
#' @param colour.scheme Named character vector mapping each letter to a
#'   colour. Defaults to the universalmotif DNA palette.
#' @param ... Any global parameter from [trackvizir()] to override for this
#'   track only.
#'
#' @return A `trackvizir.trackData` object.
#'
#' @examples
#' if (requireNamespace("GenomicRanges", quietly = TRUE)) {
#'   g <- c(chr1 = paste(sample(c("A","C","G","T"), 1000, TRUE), collapse=""))
#'   gr <- GenomicRanges::GRanges("chr1",
#'           IRanges::IRanges(seq_len(1000), seq_len(1000)),
#'           score = sin(seq_len(1000) / 100))
#'   trackvizir(GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 60))) +
#'     track_dynseq(gr, "dynseq", genome = g, dynseq.bar = FALSE)
#' }
#' @export
track_dynseq <- function(data, track.name = NULL, genome = NULL,
  dynseq.bar = NULL, dynseq.bar.threshold.bp = NULL, colour.scheme = NULL,
  ...) {
  if (is.null(genome))
    stop("[track_dynseq] `genome` must be supplied (BSgenome, DNAStringSet, ",
      "or named character vector)", call. = FALSE)
  args <- c(as.list(environment()), list(...))
  prep_track(args, data, "dynseq")
}

# Get a character sequence for `ranges` from a flexible genome arg.
fetch_genome_seq <- function(genome, ranges) {
  chr <- as.character(seqnames(ranges)[1])
  s <- start(ranges)[1]
  e <- end(ranges)[1]
  if (is.character(genome)) {
    if (is.null(names(genome)) || !chr %in% names(genome))
      stop("[track_dynseq] character `genome` must be named and include '",
        chr, "'", call. = FALSE)
    return(substr(genome[[chr]], s, e))
  }
  # Anything else (BSgenome / XStringSet / etc.): route through Biostrings.
  if (!requireNamespace("Biostrings", quietly = TRUE))
    stop("[track_dynseq] non-character `genome` requires the Biostrings ",
      "package; install it or pass a named character vector", call. = FALSE)
  as.character(Biostrings::getSeq(genome, ranges))
}

# Decide whether to render bars or letters.
.resolve_bar_mode <- function(bar, bar.threshold.bp, width_bp) {
  if (isTRUE(bar))  return(TRUE)
  if (isFALSE(bar)) return(FALSE)
  # "auto": base on bp per device inch.
  dev_in <- if (is.null(dev.list())) 7 else dev.size("in")[1]
  bp_per_inch <- width_bp / dev_in
  bp_per_inch > (bar.threshold.bp * 72)
}

build_dynseq <- function(data, ranges, params) {
  if (!is(data, "GRanges"))
    stop("[track_dynseq] `data` must be a GRanges", call. = FALSE)
  if (is.null(params$genome))
    stop("[track_dynseq] `genome` is required", call. = FALSE)

  # Per-bp scores within the plot range.
  bp_ranges <- GRanges(seqnames(ranges)[1],
    IRanges(start(ranges)[1]:end(ranges)[1], width = 1))
  GenomeInfoDb::seqlevels(bp_ranges) <- GenomeInfoDb::seqlevels(ranges)
  GenomeInfoDb::seqlengths(bp_ranges) <-
    GenomeInfoDb::seqlengths(ranges)[GenomeInfoDb::seqlevels(bp_ranges)]
  score_col <- params$score.col %||% (colnames(mcols(data))[1] %||% "score")
  if (!score_col %in% colnames(mcols(data)))
    stop("[track_dynseq] score column '", score_col, "' not in data",
      call. = FALSE)
  cov <- coverage(data, weight = score_col)
  chr <- as.character(seqnames(ranges)[1])
  if (!chr %in% names(cov))
    stop("[track_dynseq] no coverage for seqname '", chr, "'", call. = FALSE)
  scores <- as.numeric(cov[[chr]][start(ranges)[1]:end(ranges)[1]])

  seq_str <- fetch_genome_seq(params$genome, ranges)
  letters_vec <- toupper(strsplit(seq_str, "", fixed = TRUE)[[1]])

  n <- min(length(letters_vec), length(scores))
  letters_vec <- letters_vec[seq_len(n)]
  scores <- scores[seq_len(n)]
  bp_x   <- (start(ranges)[1]:end(ranges)[1])[seq_len(n)]

  cs <- params$colour.scheme %||%
    default_letter_colours(letters_vec) %||% DNA_COLOURS
  use_bars <- .resolve_bar_mode(params$dynseq.bar %||% "auto",
    params$dynseq.bar.threshold.bp %||% 4,
    end(ranges)[1] - start(ranges)[1] + 1)

  final <- data.frame(x = bp_x, y = scores,
    letter = letters_vec, strand = "+", stringsAsFactors = FALSE)
  final <- final[!is.na(final$y) & final$y != 0, , drop = FALSE]
  final$col <- cs[final$letter]
  final$col[is.na(final$col)] <- "grey50"

  p <- ggplot(final, aes(.data$x, .data$y))
  if (params$zero.line) p <- p + zero_line_layer(ranges, params)

  if (use_bars || !nrow(final)) {
    p <- p +
      geom_segment(aes(x = .data$x, xend = .data$x, y = 0, yend = .data$y,
          colour = .data$letter),
        linewidth = 0.4, na.rm = TRUE, alpha = params$alpha) +
      scale_colour_manual(values = cs, guide = "none")
  } else {
    # Build per-position letter polygons via the universalmotif port.
    alph <- sort(unique(final$letter))
    polys <- vector("list", nrow(final))
    for (i in seq_len(nrow(final))) {
      mat <- matrix(0, nrow = length(alph), ncol = 1,
        dimnames = list(alph, NULL))
      mat[final$letter[i], 1] <- final$y[i]
      pd <- make_matrix_polygon_data(mat, min.height = 0, x.spacer = 0.04,
        y.spacer = 0, flip.neg = TRUE)
      pd <- pd[!is.na(pd$x), , drop = FALSE]
      if (!nrow(pd)) next
      # pd$x is in [0, 1] for a single-column matrix; place at integer bp.
      pd$x <- pd$x - 0.5 + final$x[i]
      pd$letter.id <- paste0(final$x[i], ".", pd$letter.id)
      polys[[i]] <- pd
    }
    pdat <- do.call(rbind, polys[!vapply(polys, is.null, logical(1))])
    if (is.null(pdat) || !nrow(pdat)) {
      p <- p +
        geom_segment(aes(x = .data$x, xend = .data$x, y = 0, yend = .data$y,
            colour = .data$letter),
          linewidth = 0.4, na.rm = TRUE, alpha = params$alpha) +
        scale_colour_manual(values = cs, guide = "none")
    } else {
      p <- p +
        geom_polygon(data = pdat, mapping = aes(x = .data$x, y = .data$y,
            group = .data$letter.id, fill = .data$group),
          inherit.aes = FALSE, na.rm = TRUE, alpha = params$alpha) +
        scale_fill_manual(values = cs, guide = "none")
    }
  }
  p <- p + scale_x_continuous(
    limits = c(start(ranges)[1], end(ranges)[1]), oob = scales::oob_keep,
    expand = expansion(params$x.scale.expansion))
  build_plot_shell(p, final, params, ranges)
}
