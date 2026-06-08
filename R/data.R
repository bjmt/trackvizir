#' Synthetic example data for trackvizir
#'
#' A small bundle of synthetic objects on a single 10 kb window of `chr1`, used
#' throughout the package's documentation examples. Nothing here is real data;
#' the pieces are shaped to exercise the various `track_*()` constructors. The
#' same constructions are walked through in the package vignette, and the script
#' that builds them lives in `data-raw/make_example_data.R`.
#'
#' @format A named `list` with the following elements:
#' \describe{
#'   \item{window}{A [GenomicRanges::GRanges] of `chr1:1-10000`, the plot
#'     window.}
#'   \item{gr}{A stranded, scored `GRanges` of coarse bins; the workhorse input
#'     for the signal tracks (area, line, bar, point, lollipop, histogram, and
#'     so on).}
#'   \item{gr2}{A second scored `GRanges` (a different signal) for overlays.}
#'   \item{bp_scores}{A per-bp scored `GRanges` for [track_dynseq()].}
#'   \item{genome}{A named character vector holding the `chr1` sequence, for
#'     [track_seq()] and [track_dynseq()].}
#'   \item{motif}{A 4-by-8 information-content matrix for [track_logo()].}
#'   \item{highlight}{A `GRanges` of two regions to highlight behind the data.}
#'   \item{feat}{A feature `GRanges` (genes, exons, CDS) that
#'     `txdbmaker::makeTxDbFromGRanges()` turns into a `TxDb` for
#'     [track_anno()].}
#'   \item{reads}{A `GRanges` of read alignments for [track_pileup()].}
#'   \item{loops}{A `GRanges` of loops, with per-loop styling columns, for
#'     [track_loop()].}
#'   \item{contacts}{A `data.frame` of Hi-C contacts (cooler-dump style) that
#'     [read_hic()] turns into the input [track_hic()] expects.}
#' }
#'
#' @usage data(tv_example)
#'
#' @source Generated synthetically; see `data-raw/make_example_data.R`.
#'
#' @examples
#' data(tv_example)
#' names(tv_example)
#' tv_example$window
"tv_example"
