# Tiny synthetic fixtures used across tests. No external data needed.

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(IRanges)
})

make_ranges <- function() GRanges("chr1", IRanges(1, 1000))

# A dense per-bp scored GRanges with both strands.
make_scored_gr <- function(seed = 1L) {
  set.seed(seed)
  starts <- seq(1, 991, by = 10)
  gr <- GRanges("chr1",
    IRanges(starts, starts + 9),
    strand = rep(c("+", "-"), length.out = length(starts)),
    score  = rnorm(length(starts)))
  GenomeInfoDb::seqlengths(gr) <- c(chr1 = 1000)
  gr
}

# Sparse coverage with a metadata column not called 'score'.
make_alt_score_gr <- function() {
  gr <- GRanges("chr1", IRanges(c(100, 300, 700), c(150, 350, 750)),
    coverage = c(5, 10, 2))
  GenomeInfoDb::seqlengths(gr) <- c(chr1 = 1000)
  gr
}

# Shared: build a single-track group and return the first panel's ggplot.
# Used by smoke tests for the various track_* constructors.
build_one <- function(track, r) {
  tg <- trackvizir(r) + track
  tp <- build_tracks(tg)
  expect_s3_class(tp, "trackvizir.trackGroupPlot")
  expect_length(tp$Plots, 1)
  tp$Plots[[1]][[1]]
}

# Single-cell ATAC fragments: three cells with a few fragments each, all within
# the make_ranges() window.
make_frags_gr <- function() {
  gr <- GRanges("chr1",
    IRanges(start = c(50, 120, 650, 300, 320, 600, 800),
            end   = c(110, 180, 710, 360, 380, 660, 860)),
    barcode = c("c1", "c1", "c1", "c2", "c2", "c3", "c3"))
  GenomeInfoDb::seqlengths(gr) <- c(chr1 = 1000)
  gr
}
