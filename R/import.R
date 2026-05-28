#' Read a bigWig file into a stranded GRanges
#'
#' Wrapper around [rtracklayer::import.bw()] that reads a `+`-strand bigWig,
#' optionally combines it with a `-`-strand bigWig, and (optionally) negates
#' the minus-strand scores so they sit below zero on a stacked plot.
#'
#' @param plus Path to the `+`-strand bigWig.
#' @param minus Optional path to the `-`-strand bigWig.
#' @param ranges Optional [GenomicRanges::GRanges] restricting the import.
#' @param minusIsNegative If `TRUE`, multiply minus-strand scores by `-1`.
#'
#' @return A sorted [GenomicRanges::GRanges].
#' @export
read_bw <- function(plus, minus = NULL, ranges = NULL, minusIsNegative = FALSE) {
  imp <- function(f) {
    if (is.null(ranges)) rtracklayer::import.bw(f)
    else rtracklayer::import.bw(f, which = ranges)
  }
  track <- imp(plus)
  strand(track) <- "+"
  if (!is.null(minus)) {
    minus <- imp(minus)
    strand(minus) <- "-"
    if (minusIsNegative) minus$score <- minus$score * -1
    track <- c(track, minus)
  }
  sort(track)
}

#' Read a bedGraph file into a stranded GRanges
#'
#' @inheritParams read_bw
#' @return A sorted [GenomicRanges::GRanges].
#' @export
read_bg <- function(plus, minus = NULL, ranges = NULL, minusIsNegative = FALSE) {
  imp <- function(f) {
    if (is.null(ranges)) rtracklayer::import.bedGraph(f)
    else rtracklayer::import.bedGraph(f, which = ranges)
  }
  track <- imp(plus)
  strand(track) <- "+"
  if (!is.null(minus)) {
    minus <- imp(minus)
    if (minusIsNegative) minus$score <- minus$score * -1
    strand(minus) <- "-"
    track <- c(track, minus)
  }
  sort(track)
}
