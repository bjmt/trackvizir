test_that("plot_tracks renders a multi-track group end to end", {
  tg <- trackvizir(make_ranges(), highlight.ranges = GRanges("chr1",
      IRanges(100, 300))) +
    track_bar(make_scored_gr(), "bar", ylims = c(-3, 3)) +
    vspace(0.2) +
    track_area(make_scored_gr(), "area", nbins = 50) +
    track_coords(rel.size = 0.5)
  pdf(file = tempfile(fileext = ".pdf"))
  on.exit(dev.off(), add = TRUE)
  out <- plot_tracks(tg, track.name.rel.width = 0.2)
  expect_true(inherits(out, "gg") || inherits(out, "ggplot") ||
    inherits(out, "gtable"))
})

test_that("save_tracks writes a file", {
  tg <- trackvizir(make_ranges()) +
    track_bar(make_scored_gr(), "bar") +
    track_coords()
  f <- tempfile(fileext = ".pdf")
  save_tracks(tg, f, base_height = 2, base_width = 4,
    track.name.rel.width = 0.2)
  expect_true(file.exists(f))
  expect_gt(file.info(f)$size, 100)
})
