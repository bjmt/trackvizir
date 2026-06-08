# Smoke tests for the four decorator tracks:
#   track_text, track_vline, track_hline, track_box.

make_labels_gr <- function() {
  gr <- GRanges("chr1", IRanges(c(100, 400, 800), width = 1),
    label = c("TSS", "ATG", "STOP"))
  GenomeInfoDb::seqlengths(gr) <- c(chr1 = 1000)
  gr
}

# ---- track_text ------------------------------------------------------------

test_that("track_text builds with a label column", {
  p <- build_one(track_text(make_labels_gr()), make_ranges())
  expect_s3_class(p, "ggplot")
  expect_true(any(vapply(p$layers,
    function(L) inherits(L$geom, "GeomText"), logical(1))))
})

test_that("track_text errors on missing label column", {
  gr <- GRanges("chr1", IRanges(c(100, 200), width = 1))
  expect_error(build_one(track_text(gr), make_ranges()),
    "label column 'label' not found")
})

test_that("track_text text.anchor=midpoint shifts label x", {
  gr <- GRanges("chr1", IRanges(c(100), c(200)), label = "wide")
  GenomeInfoDb::seqlengths(gr) <- c(chr1 = 1000)
  p_start <- build_one(track_text(gr, text.anchor = "start"),  make_ranges())
  p_mid   <- build_one(track_text(gr, text.anchor = "midpoint"), make_ranges())
  ds <- ggplot2::layer_data(p_start, 1)
  dm <- ggplot2::layer_data(p_mid,   1)
  expect_equal(ds$x, 100)
  expect_equal(dm$x, 150)
})

# ---- track_vline -----------------------------------------------------------

test_that("track_vline draws one vertical segment per position", {
  sites <- GRanges("chr1", IRanges(c(200, 500, 800), width = 1))
  GenomeInfoDb::seqlengths(sites) <- c(chr1 = 1000)
  p <- build_one(track_vline(sites), make_ranges())
  expect_s3_class(p, "ggplot")
  seg_idx <- which(vapply(p$layers,
    function(L) inherits(L$geom, "GeomSegment"), logical(1)))
  expect_length(seg_idx, 1L)
  d <- ggplot2::layer_data(p, seg_idx[1])
  expect_equal(sort(d$x), c(200, 500, 800))
})

test_that("track_vline requires a GRanges", {
  expect_error(track_vline(),     "argument \"data\" is missing")
  # prep_track's check_data fires before build_vline.
  expect_error(track_vline(1:3),  "Expected a GRanges")
})

# ---- track_hline -----------------------------------------------------------

test_that("track_hline draws one horizontal segment per y", {
  p <- build_one(track_hline(c(-1, 1), colour = "red"), make_ranges())
  expect_s3_class(p, "ggplot")
  seg_idx <- which(vapply(p$layers,
    function(L) inherits(L$geom, "GeomSegment"), logical(1)))
  expect_length(seg_idx, 1L)
  d <- ggplot2::layer_data(p, seg_idx[1])
  expect_equal(sort(d$y), c(-1, 1))
  expect_true(all(d$y == d$yend))
})

test_that("track_hline errors on missing / empty / non-numeric y", {
  expect_error(track_hline(),                "non-empty numeric vector")
  expect_error(track_hline(numeric(0)),      "non-empty numeric vector")
  expect_error(track_hline("nope"),          "non-empty numeric vector")
})

# ---- track_vline + track_hline together in overlay -------------------------

test_that("vline + hline compose with overlay()", {
  sites <- GRanges("chr1", IRanges(500, 500))
  GenomeInfoDb::seqlengths(sites) <- c(chr1 = 1000)
  tg <- trackvizir(make_ranges()) +
    overlay(
      track_bar(make_scored_gr()),
      track_vline(sites),
      track_hline(c(-0.5, 0.5)))
  tp <- build_tracks(tg)
  expect_s3_class(tp, "trackvizir.trackGroupPlot")
  expect_length(tp$Plots, 1L)
})

# ---- track_box -------------------------------------------------------------

test_that("track_box draws a rect per range", {
  boxes <- GRanges("chr1", IRanges(c(200, 600), c(300, 700)))
  GenomeInfoDb::seqlengths(boxes) <- c(chr1 = 1000)
  p <- build_one(track_box(boxes), make_ranges())
  expect_s3_class(p, "ggplot")
  expect_true(any(vapply(p$layers,
    function(L) inherits(L$geom, "GeomRect"), logical(1))))
})

test_that("track_box ymin/ymax control vertical extent", {
  boxes <- GRanges("chr1", IRanges(200, 300))
  GenomeInfoDb::seqlengths(boxes) <- c(chr1 = 1000)
  p <- build_one(track_box(boxes, box.ymin = 0.25, box.ymax = 0.75), make_ranges())
  rect_idx <- which(vapply(p$layers,
    function(L) inherits(L$geom, "GeomRect"), logical(1)))
  d <- ggplot2::layer_data(p, rect_idx[1])
  expect_equal(d$ymin, 0.25)
  expect_equal(d$ymax, 0.75)
})
