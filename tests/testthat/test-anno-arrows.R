# Direction-arrow chevrons on track_anno.

# Minimal synthetic TxDb: two genes on chr1, one per strand.
make_anno_txdb <- function() {
  skip_if_not_installed("txdbmaker")
  feat <- GRanges("chr1",
    IRanges(start = c(1000, 1000, 1000, 6000, 6000, 6000),
            end   = c(4000, 4000, 4000, 9000, 9000, 9000)),
    strand = c("+", "+", "+", "-", "-", "-"),
    type = c("gene", "mRNA", "exon", "gene", "mRNA", "exon"),
    ID   = c("g1", "tx1", "e1", "g2", "tx2", "e2"))
  feat$Parent <- IRanges::CharacterList(
    character(0), "g1", "tx1", character(0), "g2", "tx2")
  GenomeInfoDb::seqlengths(feat) <- c(chr1 = 10000)
  # txdbmaker warns about missing genome version on synthetic inputs;
  # not relevant to what we're testing here.
  suppressWarnings(txdbmaker::makeTxDbFromGRanges(feat))
}

count_segment_rows <- function(p) {
  total <- 0L
  for (i in seq_along(p$layers)) {
    if (inherits(p$layers[[i]]$geom, "GeomSegment")) {
      d <- tryCatch(ggplot2::layer_data(p, i), error = function(e) NULL)
      if (is.data.frame(d)) total <- total + nrow(d)
    }
  }
  total
}

test_that("anno.arrow.spacing adds chevron segments", {
  txdb <- make_anno_txdb()
  win <- GRanges("chr1", IRanges(1, 10000))
  GenomeInfoDb::seqlengths(win) <- c(chr1 = 10000)
  p_plain  <- build_one(track_anno(txdb), win)
  p_arrows <- build_one(track_anno(txdb, anno.arrow.spacing = 500), win)
  expect_s3_class(p_arrows, "ggplot")
  expect_gt(count_segment_rows(p_arrows), count_segment_rows(p_plain))
})

test_that("anno.arrow.spacing = NULL keeps the default look", {
  txdb <- make_anno_txdb()
  win <- GRanges("chr1", IRanges(1, 10000))
  GenomeInfoDb::seqlengths(win) <- c(chr1 = 10000)
  p1 <- build_one(track_anno(txdb), win)
  p2 <- build_one(track_anno(txdb, anno.arrow.spacing = NULL), win)
  expect_equal(count_segment_rows(p1), count_segment_rows(p2))
})

test_that("anno.arrow.spacing validates as positive scalar", {
  expect_error(trackvizir(make_ranges(), anno.arrow.spacing = -5),
    "positive")
})

test_that(".anno_chevrons returns empty for genes shorter than spacing", {
  g_pm <- data.frame(start = 100, end = 200, strand = "+", ypos = 0.5)
  chev <- trackvizir:::.anno_chevrons(g_pm, spacing = 1000)
  expect_equal(nrow(chev), 0L)
})
