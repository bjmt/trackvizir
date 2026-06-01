# Zoom connector lines between an overview track and a zoomed track.

zoom_gr <- function() {
  gr <- GRanges("chr1", IRanges(seq(1, 9901, 100), width = 100))
  gr$score <- seq_along(gr) / length(gr)
  GenomeInfoDb::seqlengths(gr) <- c(chr1 = 10000)
  gr
}

# All GeomSegment rows of a built connector panel.
zoom_seg <- function(p) {
  segl <- which(vapply(p$layers,
    function(l) inherits(l$geom, "GeomSegment"), logical(1)))
  if (!length(segl)) return(data.frame())
  d <- do.call(rbind, lapply(segl,
    function(i) ggplot2::layer_data(p, i)[, c("x", "y", "xend", "yend")]))
  d[order(d$x), , drop = FALSE]
}

test_that("zoom-in: wide track above, sub-range below", {
  gr <- zoom_gr()
  g <- trackvizir("chr1:1-10000") +
    track_line(gr) + zoom_lines() +
    track_line(gr, ranges = "chr1:4000-6000")
  p <- build_tracks(g)$Plots[[2]][[1]]
  d <- zoom_seg(p)
  expect_equal(nrow(d), 2L)
  expect_setequal(d$y, 1)          # child boundaries sit on the parent (top)
  expect_setequal(d$yend, 0)
  expect_equal(d$x,    c(4000, 6000))   # zoom window in the overview
  expect_equal(d$xend, c(1, 10000))     # out to the zoomed panel's full width
})

test_that("zoom-out: wide track below, sub-range above", {
  gr <- zoom_gr()
  g <- trackvizir("chr1:1-10000") +
    track_line(gr, ranges = "chr1:4000-6000") + zoom_lines() +
    track_line(gr)
  p <- build_tracks(g)$Plots[[2]][[1]]
  d <- zoom_seg(p)
  expect_equal(nrow(d), 2L)
  expect_setequal(d$y, 0)          # parent is below now
  expect_setequal(d$yend, 1)
  expect_equal(d$x,    c(4000, 6000))
  expect_equal(d$xend, c(1, 10000))
})

test_that("no zoom relationship (disjoint windows) draws nothing", {
  gr <- zoom_gr()
  g <- trackvizir("chr1:1-10000") +
    track_line(gr, ranges = "chr1:1-3000") + zoom_lines() +
    track_line(gr, ranges = "chr1:5000-8000")
  p <- build_tracks(g)$Plots[[2]][[1]]
  expect_equal(nrow(zoom_seg(p)), 0L)
})

test_that("column-wise N -> N connects each column independently", {
  gr <- zoom_gr()
  g <- trackvizir(c("chr1:1-5000", "chr1:5001-10000"),
      equal.panel.widths = TRUE) +
    track_line(gr) + zoom_lines() +
    track_line(gr, ranges = c("chr1:2000-3000", "chr1:6000-7000"))
  panels <- build_tracks(g)$Plots[[2]]
  expect_length(panels, 2L)
  d1 <- zoom_seg(panels[[1]])
  d2 <- zoom_seg(panels[[2]])
  expect_equal(d1$x,    c(2000, 3000))
  expect_equal(d1$xend, c(1, 5000))
  expect_equal(d2$x,    c(6000, 7000))
  expect_equal(d2$xend, c(5001, 10000))
})

test_that("mismatched panel counts draw nothing and warn once", {
  gr <- zoom_gr()
  g <- trackvizir("chr1:1-10000") +
    track_line(gr) + zoom_lines() +
    track_line(gr, ranges = c("chr1:2000-3000", "chr1:6000-7000"))
  expect_message(tp <- build_tracks(g), "mismatched panel counts")
  expect_equal(nrow(zoom_seg(tp$Plots[[2]][[1]])), 0L)
})

test_that("zoom_lines() is a trackData element and validates its params", {
  expect_s3_class(zoom_lines(), "trackvizir.trackData")
  expect_error(trackvizir("chr1:1-10000", zoom.line.size = -1),
    "zoom.line.size")
  expect_error(trackvizir("chr1:1-10000", zoom.fill.alpha = 2),
    "zoom.fill.alpha")
})

test_that("the connector panel carries no axes", {
  gr <- zoom_gr()
  g <- trackvizir("chr1:1-10000") +
    track_line(gr) + zoom_lines() +
    track_line(gr, ranges = "chr1:4000-6000")
  p <- build_tracks(g)$Plots[[2]][[1]]
  expect_s3_class(p$theme$axis.text, "element_blank")
})
