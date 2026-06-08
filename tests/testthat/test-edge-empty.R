# Regression tests for empty-window handling, track-level typo warnings, the
# unstranded-strand mirroring convention, and the y.ticks.labels validator.

win_far <- function() {
  win <- GRanges("chr1", IRanges(1, 1000))
  GenomeInfoDb::seqlengths(win) <- c(chr1 = 10000)
  # Data that sits entirely outside the window, so every track sees an empty
  # slice after subsetting.
  far <- GRanges("chr1", IRanges(seq(5000, 5090, 10), width = 5),
    score = rnorm(10))
  GenomeInfoDb::seqlengths(far) <- c(chr1 = 10000)
  list(win = win, far = far)
}

panel_yrange <- function(tp) {
  ggplot2::ggplot_build(tp$Plots[[1]][[1]])$layout$panel_params[[1]]$y.range
}

test_that("signal tracks with no data in the window build without Inf warnings", {
  d <- win_far()
  tracks <- list(
    track_bar(d$far), track_area(d$far), track_line(d$far),
    track_point(d$far), track_lollipop(d$far), track_histo(d$far),
    track_smooth(d$far))
  for (trk in tracks) {
    expect_no_warning(tp <- build_tracks(trackvizir(d$win) + trk))
    yr <- panel_yrange(tp)
    expect_true(all(is.finite(yr)))
  }
})

test_that("an all-zero bar track does not warn or produce Inf limits", {
  win <- GRanges("chr1", IRanges(1, 1000))
  GenomeInfoDb::seqlengths(win) <- c(chr1 = 1000)
  gr0 <- GRanges("chr1", IRanges(seq(1, 991, 10), width = 10), score = 0)
  GenomeInfoDb::seqlengths(gr0) <- c(chr1 = 1000)
  expect_no_warning(tp <- build_tracks(trackvizir(win) + track_bar(gr0)))
  expect_true(all(is.finite(panel_yrange(tp))))
})

test_that("explicit ylims are still honoured when the window is empty", {
  d <- win_far()
  tp <- build_tracks(trackvizir(d$win) + track_bar(d$far, ylims = c(-3, 3)))
  expect_equal(panel_yrange(tp), c(-3, 3))
})

test_that("track_heatmap with no data renders an empty panel instead of erroring", {
  d <- win_far()
  expect_no_error(tp <- build_tracks(trackvizir(d$win) + track_heatmap(d$far)))
  expect_s3_class(tp$Plots[[1]][[1]], "ggplot")
})

test_that("distribution tracks with no data render an empty panel", {
  d <- win_far()
  grl <- GenomicRanges::GRangesList(a = d$far, b = d$far)
  for (trk in list(track_boxplot(grl, nbins = 5), track_violin(grl, nbins = 5),
      track_quantile(grl, nbins = 5))) {
    expect_no_error(tp <- build_tracks(trackvizir(d$win) + trk))
    expect_s3_class(tp$Plots[[1]][[1]], "ggplot")
  }
})

test_that("unknown track-level parameters warn so typos are caught", {
  win <- make_ranges()
  gr <- make_scored_gr()
  expect_warning(trackvizir(win) + track_bar(gr, colour.po = "red"),
    "unknown parameter")
  expect_warning(trackvizir(win) + track_point(gr, point.sze = 2),
    "unknown parameter")
  expect_warning(trackvizir(win) + track_bar(gr, bin.zize = 5),
    "unknown parameter")
})

test_that("legitimate track-specific parameters do not warn", {
  win <- make_ranges()
  gr <- make_scored_gr()
  expect_no_warning(trackvizir(win) + track_point(gr, point.size = 2,
    point.shape = 1))
  expect_no_warning(trackvizir(win) + track_scalebar(scalebar.width = 100))
  expect_no_warning(trackvizir(win) +
    track_box(GRanges("chr1", IRanges(10, 20)), box.fill = "red", box.ymin = 0.5))
  expect_no_warning(trackvizir(win) + track_hline(c(1, 2), linetype = "dotted"))
})

test_that("unstranded (*) data is mirrored above and below zero", {
  df <- data.frame(y = c(5, 5), strand = c("+", "*"))
  out <- fix_data_by_strand(df, df$strand)
  star <- out[out$strand == "*", ]
  expect_setequal(star$y, c(5, -5))
  # The plus-strand value is left untouched (drawn above zero).
  expect_equal(out$y[out$strand == "+"], 5)
})

test_that("y.ticks.labels validator accepts strings / NA and rejects numeric", {
  win <- make_ranges()
  expect_no_error(trackvizir(win, y.ticks.labels = c("0", "100")))
  expect_no_error(trackvizir(win, y.ticks.labels = c(NA, "100")))
  expect_error(trackvizir(win, y.ticks.labels = c(1, 2)), "Invalid")
  expect_error(trackvizir(win, y.ticks.labels = "only-one"), "Invalid")
})
