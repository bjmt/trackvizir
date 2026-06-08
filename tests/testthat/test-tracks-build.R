# Smoke tests: each track type's constructor and builder works against
# synthetic data without erroring.

test_that("track_bar builds", {
  p <- build_one(track_bar(make_scored_gr(), "bar", ylims = c(-3, 3)),
    make_ranges())
  expect_s3_class(p, "ggplot")
})

test_that("track_area builds (raw and binned)", {
  expect_s3_class(build_one(track_area(make_scored_gr(), "area"), make_ranges()),
    "ggplot")
  expect_s3_class(build_one(
    track_area(make_scored_gr(), "area-binned", nbins = 50, bin.strat = "max"),
    make_ranges()), "ggplot")
})

test_that("track_point builds", {
  expect_s3_class(build_one(track_point(make_scored_gr()), make_ranges()),
    "ggplot")
})

test_that("track_line builds", {
  expect_s3_class(build_one(track_line(make_scored_gr()), make_ranges()),
    "ggplot")
})

test_that("track_lollipop builds", {
  expect_s3_class(build_one(track_lollipop(make_scored_gr()), make_ranges()),
    "ggplot")
})

test_that("track_histo builds", {
  expect_s3_class(build_one(track_histo(make_scored_gr()), make_ranges()),
    "ggplot")
})

test_that("track_heatmap builds with default gradient and with colour.lut", {
  expect_s3_class(build_one(track_heatmap(make_scored_gr()), make_ranges()),
    "ggplot")
  expect_s3_class(build_one(
    track_heatmap(make_scored_gr(), colour.lut = c("blue", "white", "red")),
    make_ranges()), "ggplot")
})

test_that("track_heatmap draws one row per group from a GRangesList", {
  grl <- GenomicRanges::GRangesList(s1 = make_scored_gr(1), s2 = make_scored_gr(2))
  p <- build_one(track_heatmap(grl, nbins = 10), make_ranges())
  expect_s3_class(p, "ggplot")
  expect_equal(length(unique(p$data$yc)), 2L)
  expect_setequal(p$scales$get_scales("y")$labels, c("s1", "s2"))
})

test_that("track_heatmap makes rows from a grouping column on one shared scale", {
  gr <- make_scored_gr()
  gr$grp <- rep(c("A", "B", "C"), length.out = length(gr))
  p <- build_one(track_heatmap(gr, heatmap.group = "grp", nbins = 10),
    make_ranges())
  expect_equal(length(unique(p$data$yc)), 3L)
  expect_equal(p$scales$get_scales("fill")$limits,
    range(p$data$y, finite = TRUE))   # one scale across all rows
  expect_error(build_tracks(trackvizir(make_ranges()) +
    track_heatmap(gr, heatmap.group = "nope")), "not found")
})

test_that("track_heatmap multi-row applies transformation, default bins, robustness", {
  s1 <- make_scored_gr(1); s2 <- make_scored_gr(2)
  grl <- GenomicRanges::GRangesList(s1 = s1, s2 = s2)
  # transformation.fun now reaches the multi path
  praw <- build_one(track_heatmap(grl, nbins = 10), make_ranges())
  ptr <- build_one(track_heatmap(grl, nbins = 10,
    transformation.fun = function(x) x + 1000), make_ranges())
  expect_gt(max(ptr$data$y), max(praw$data$y) + 900)
  # no nbins -> default binning -> columns align even with different raw ranges
  a <- GRanges("chr1", IRanges(c(100, 300), width = 50), score = c(1, 2))
  b <- GRanges("chr1", IRanges(c(150, 400), width = 50), score = c(3, 4))
  GenomeInfoDb::seqlengths(a) <- c(chr1 = 1000)
  GenomeInfoDb::seqlengths(b) <- c(chr1 = 1000)
  p <- build_one(track_heatmap(GenomicRanges::GRangesList(a = a, b = b)),
    make_ranges())
  xs <- tapply(p$data$x, p$data$sample, function(z) sort(unique(z)))
  expect_identical(xs[["a"]], xs[["b"]])
  # a group with no features on the window's chromosome is dropped, not fatal
  off <- GRanges("chr2", IRanges(1, 100), score = 1)
  GenomeInfoDb::seqlengths(off) <- c(chr2 = 1000)
  expect_warning(
    p2 <- build_one(track_heatmap(GenomicRanges::GRangesList(s1 = s1, off = off),
      nbins = 10), make_ranges()),
    "no features on the window")
  expect_equal(length(unique(p2$data$yc)), 1L)
})

test_that("track_density plots feature counts as area and as a line", {
  # A scoreless GRanges: density counts features per bin (bin.strat = "count").
  feats <- GRanges("chr1",
    IRanges(start = c(50, 60, 70, 300, 800, 820), width = 20))
  GenomeInfoDb::seqlengths(feats) <- c(chr1 = 1000)
  expect_s3_class(build_one(track_density(feats, nbins = 10), make_ranges()),
    "ggplot")
  expect_s3_class(build_one(
    track_density(feats, nbins = 10, density.style = "line"), make_ranges()),
    "ggplot")
})

test_that("track_density counts unstranded features as one profile, keeping zeros", {
  feats <- GRanges("chr1", IRanges(c(150, 160, 170, 750, 760), width = 20))  # "*"
  GenomeInfoDb::seqlengths(feats) <- c(chr1 = 1000)
  p <- build_one(track_density(feats, nbins = 10), make_ranges())
  ys <- unlist(lapply(seq_along(p$layers),
    function(i) ggplot2::layer_data(p, i)$y))
  expect_gte(min(ys, na.rm = TRUE), 0)               # default: not mirrored
  area <- ggplot2::layer_data(p, 2L)                 # positive area
  expect_equal(length(unique(round(area$x))), 10L)   # all bins kept, no bridging
})

test_that("track_density splits strands below zero when ignore.strand = FALSE", {
  p <- build_one(
    track_density(make_scored_gr(), nbins = 10, ignore.strand = FALSE),
    make_ranges())
  ys <- unlist(lapply(seq_along(p$layers),
    function(i) ggplot2::layer_data(p, i)$y))
  expect_lt(min(ys, na.rm = TRUE), 0)
})

test_that("track_scalebar builds with auto width", {
  expect_s3_class(build_one(track_scalebar(), make_ranges()), "ggplot")
})

test_that("track_scalebar nice width helper picks sensible values", {
  expect_equal(trackvizir:::.nice_scalebar_width(1000), 100)
  expect_equal(trackvizir:::.nice_scalebar_width(10000), 1000)
  expect_equal(trackvizir:::.nice_scalebar_width(40000), 2000)
})

test_that("track_coords builds", {
  expect_s3_class(build_one(track_coords(), make_ranges()), "ggplot")
})

test_that("track_coords coords.style='ticks' builds", {
  expect_s3_class(build_one(track_coords(coords.style = "ticks"), make_ranges()),
    "ggplot")
})

test_that("track_coords rejects unknown style", {
  expect_error(track_coords(coords.style = "wat"))
})

test_that("vspace contributes no plot but is counted", {
  tg <- trackvizir(make_ranges()) +
    track_bar(make_scored_gr()) +
    vspace(0.3) +
    track_bar(make_scored_gr())
  tp <- build_tracks(tg)
  expect_length(tp$Plots, 3)
  # vspace row holds a single NULL panel.
  expect_null(tp$Plots[[2]][[1]])
  expect_equal(tp$Heights[[2]], 0.3)
})

test_that("score.col selects a non-default metadata column", {
  gr <- make_alt_score_gr()
  p <- build_one(
    track_bar(gr, "cov", score.col = "coverage", ignore.strand = TRUE),
    make_ranges())
  expect_s3_class(p, "ggplot")
})

test_that("extra.ggplot accepts a single layer and a list of layers", {
  gr <- make_scored_gr()
  p1 <- build_one(track_bar(gr, extra.ggplot = ggplot2::ggtitle("x")),
    make_ranges())
  expect_s3_class(p1, "ggplot")
  p2 <- build_one(track_bar(gr, extra.ggplot = list(
      ggplot2::ggtitle("x"),
      ggplot2::labs(subtitle = "y"))),
    make_ranges())
  expect_s3_class(p2, "ggplot")
})
