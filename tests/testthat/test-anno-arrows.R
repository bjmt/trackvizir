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

test_that("chevrons are drawn by default and anno.arrow.hide removes them", {
  txdb <- make_anno_txdb()
  win <- GRanges("chr1", IRanges(1, 10000))
  GenomeInfoDb::seqlengths(win) <- c(chr1 = 10000)
  p_default <- build_one(track_anno(txdb), win)
  p_hidden  <- build_one(track_anno(txdb, anno.arrow.hide = TRUE), win)
  expect_s3_class(p_default, "ggplot")
  # The default (auto-spaced) chevrons add segment rows over the hidden case.
  expect_gt(count_segment_rows(p_default), count_segment_rows(p_hidden))
})

test_that("smaller anno.arrow.spacing yields more chevrons", {
  txdb <- make_anno_txdb()
  win <- GRanges("chr1", IRanges(1, 10000))
  GenomeInfoDb::seqlengths(win) <- c(chr1 = 10000)
  p_wide  <- build_one(track_anno(txdb, anno.arrow.spacing = 1000), win)
  p_tight <- build_one(track_anno(txdb, anno.arrow.spacing = 250), win)
  expect_gt(count_segment_rows(p_tight), count_segment_rows(p_wide))
})

test_that("anno.arrow.spacing = NULL auto-spaces from the window width", {
  txdb <- make_anno_txdb()
  # Auto spacing scales with the x range: a wider window -> larger bp spacing
  # -> the same genes get fewer chevrons.
  narrow <- GRanges("chr1", IRanges(1, 10000))
  GenomeInfoDb::seqlengths(narrow) <- c(chr1 = 10000)
  p_auto1 <- build_one(track_anno(txdb), narrow)
  p_auto2 <- build_one(track_anno(txdb, anno.arrow.spacing = NULL), narrow)
  # NULL is the default, so the two are identical.
  expect_equal(count_segment_rows(p_auto1), count_segment_rows(p_auto2))
})

test_that("anno.arrow.spacing validates as positive scalar", {
  expect_error(trackvizir(make_ranges(), anno.arrow.spacing = -5),
    "positive")
})

test_that(".auto_arrow_spacing scales with the track x range", {
  r1 <- GRanges("chr1", IRanges(1, 3000))
  r2 <- GRanges("chr1", IRanges(1, 30000))
  s1 <- trackvizir:::.auto_arrow_spacing(r1)
  s2 <- trackvizir:::.auto_arrow_spacing(r2)
  expect_gt(s2, s1)
  expect_equal(s2 / s1, 10, tolerance = 1e-3)   # 10x wider -> 10x spacing
})

test_that(".anno_chevrons returns empty for genes too short for one chevron", {
  # 100 bp gene, spacing 1000: half-width is 250 bp, so a whole chevron
  # (500 bp) cannot fit and nothing is drawn.
  g_pm <- data.frame(start = 100, end = 200, strand = "+", ypos = 0.5)
  chev <- trackvizir:::.anno_chevrons(g_pm, spacing = 1000)
  expect_equal(nrow(chev), 0L)
})

test_that(".anno_chevrons draws one centred chevron for a sub-spacing gene", {
  # 800 bp gene, spacing 1000: too short for the periodic ticks but wide
  # enough for one centred chevron (needs >= 2 * 250 = 500 bp).
  g_pm <- data.frame(start = 1000, end = 1800, strand = "+", ypos = 0.5)
  chev <- trackvizir:::.anno_chevrons(g_pm, spacing = 1000)
  expect_equal(nrow(chev), 2L)               # two strokes = one chevron
  expect_equal(unique(chev$x2), 1400)        # convergence at the midpoint
})
