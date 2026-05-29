# Smoke tests for the three new decorator tracks.

make_labels_gr <- function() {
  gr <- GRanges("chr1", IRanges(c(100, 400, 800), width = 1),
    label = c("TSS", "ATG", "STOP"))
  GenomeInfoDb::seqlengths(gr) <- c(chr1 = 1000)
  gr
}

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

test_that("track_text anchor=midpoint shifts label x", {
  gr <- GRanges("chr1", IRanges(c(100), c(200)), label = "wide")
  GenomeInfoDb::seqlengths(gr) <- c(chr1 = 1000)
  p_start <- build_one(track_text(gr, anchor = "start"),  make_ranges())
  p_mid   <- build_one(track_text(gr, anchor = "midpoint"), make_ranges())
  ds <- ggplot2::layer_data(p_start, 1)
  dm <- ggplot2::layer_data(p_mid,   1)
  expect_equal(ds$x, 100)
  expect_equal(dm$x, 150)
})

test_that("track_marker draws a vertical segment per position", {
  markers <- GRanges("chr1", IRanges(c(200, 500, 800), width = 1))
  GenomeInfoDb::seqlengths(markers) <- c(chr1 = 1000)
  p <- build_one(track_marker(markers), make_ranges())
  expect_s3_class(p, "ggplot")
  # geom_segment layer
  seg_idx <- which(vapply(p$layers,
    function(L) inherits(L$geom, "GeomSegment"), logical(1)))
  expect_length(seg_idx, 1L)
  d <- ggplot2::layer_data(p, seg_idx[1])
  expect_equal(sort(d$x), c(200, 500, 800))
})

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
  p <- build_one(track_box(boxes, ymin = 0.25, ymax = 0.75), make_ranges())
  rect_idx <- which(vapply(p$layers,
    function(L) inherits(L$geom, "GeomRect"), logical(1)))
  d <- ggplot2::layer_data(p, rect_idx[1])
  expect_equal(d$ymin, 0.25)
  expect_equal(d$ymax, 0.75)
})

test_that("track_marker draws horizontal lines from y", {
  p <- build_one(track_marker(y = c(-1, 1), colour = "red"),
    make_ranges())
  expect_s3_class(p, "ggplot")
  seg_idx <- which(vapply(p$layers,
    function(L) inherits(L$geom, "GeomSegment"), logical(1)))
  expect_length(seg_idx, 1L)
  d <- ggplot2::layer_data(p, seg_idx[1])
  expect_equal(sort(d$y), c(-1, 1))
  # x spans the panel (x and xend are at the scale limits, not the
  # explicit -Inf values).
  expect_true(all(d$y == d$yend))
})

test_that("track_marker accepts both data (vertical) and y (horizontal)", {
  markers <- GRanges("chr1", IRanges(c(200, 800), width = 1))
  GenomeInfoDb::seqlengths(markers) <- c(chr1 = 1000)
  p <- build_one(track_marker(markers, y = 0), make_ranges())
  seg_idx <- which(vapply(p$layers,
    function(L) inherits(L$geom, "GeomSegment"), logical(1)))
  expect_length(seg_idx, 2L)               # one layer each
})

test_that("track_marker errors when neither data nor y is supplied", {
  expect_error(track_marker(), "supply at least one of")
})

test_that("marker + box compose with overlay() and another track", {
  markers <- GRanges("chr1", IRanges(500, 500))
  GenomeInfoDb::seqlengths(markers) <- c(chr1 = 1000)
  tg <- trackvizir(make_ranges()) +
    overlay(track_bar(make_scored_gr()),
            track_marker(markers))
  tp <- build_tracks(tg)
  expect_s3_class(tp, "trackvizir.trackGroupPlot")
  expect_length(tp$Plots, 1L)
})
