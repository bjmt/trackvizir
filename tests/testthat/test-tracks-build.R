# Smoke tests: each track type's constructor and builder works against
# synthetic data without erroring.

build_one <- function(track, r) {
  tg <- trackvizir(r) + track
  tp <- build_tracks(tg)
  expect_s3_class(tp, "trackvizir.trackGroupPlot")
  expect_length(tp$Plots, 1)
  # Each track row is a list of panels; for single-range trackvizir()
  # there's one panel per track.
  tp$Plots[[1]][[1]]
}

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

test_that("track_density builds with default gradient and with colour.lut", {
  expect_s3_class(build_one(track_density(make_scored_gr()), make_ranges()),
    "ggplot")
  expect_s3_class(build_one(
    track_density(make_scored_gr(), colour.lut = c("blue", "white", "red")),
    make_ranges()), "ggplot")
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

test_that("placeholder constructors stop with informative messages", {
  expect_error(track_hiC(make_scored_gr()),     "not yet implemented")
  expect_error(track_pileup(make_scored_gr()),  "not yet implemented")
  expect_error(track_sashimi(make_scored_gr()), "not yet implemented")
})
