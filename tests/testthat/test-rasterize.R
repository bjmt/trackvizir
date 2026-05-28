# Internal rasterize_geom() round-trip + the rasterize=TRUE option.

test_that("rasterize_geom() wraps a layer into a ggproto", {
  skip_if_not_installed("png")
  layer <- trackvizir:::rasterize_geom(ggplot2::geom_point(
    ggplot2::aes(x = .data$wt, y = .data$mpg), data = mtcars))
  expect_s3_class(layer, "ggproto")
  expect_true(is.function(layer$geom$draw_panel))
})

test_that("rasterize_geom() rejects non-geom input", {
  expect_error(trackvizir:::rasterize_geom(NULL), "geom layer")
  expect_error(trackvizir:::rasterize_geom("not-a-layer"), "geom layer")
})

test_that("rasterize=TRUE swaps each builder layer for a raster proxy", {
  skip_if_not_installed("png")
  gr <- make_scored_gr()
  tg_raw <- trackvizir(make_ranges()) + track_bar(gr, "bar")
  tg_ras <- trackvizir(make_ranges(), rasterize = TRUE) + track_bar(gr, "bar")
  raw <- build_tracks(tg_raw)$Plots[[1]][[1]]
  ras <- build_tracks(tg_ras)$Plots[[1]][[1]]
  # Same number of layers, but rasterized layers carry a NULL Stat field
  # on the wrapped ggproto, so we can't easily diff structurally — just
  # check that the rasterized geom's draw_panel signature changed.
  expect_equal(length(raw$layers), length(ras$layers))
  raw_fn <- raw$layers[[1]]$geom$draw_panel
  ras_fn <- ras$layers[[1]]$geom$draw_panel
  expect_false(identical(body(raw_fn), body(ras_fn)))
})

test_that("rasterize=TRUE leaves added highlight + extra layers vector", {
  skip_if_not_installed("png")
  hl <- GRanges("chr1", IRanges(200, 400))
  GenomeInfoDb::seqlengths(hl) <- c(chr1 = 1000)
  gr <- make_scored_gr()
  tg <- trackvizir(make_ranges(), rasterize = TRUE, highlight.ranges = hl) +
    track_bar(gr, "bar", extra.ggplot = ggplot2::labs(subtitle = "x"))
  expect_s3_class(build_tracks(tg), "trackvizir.trackGroupPlot")
})

test_that("rasterize accepts a per-track override + validates", {
  gr <- make_scored_gr()
  tg <- trackvizir(make_ranges()) +
    track_bar(gr, "no-raster") +
    track_bar(gr, "raster", rasterize = TRUE)
  expect_s3_class(build_tracks(tg), "trackvizir.trackGroupPlot")
  expect_error(trackvizir(make_ranges(), rasterize = "yes"),
    "must be a single TRUE or FALSE")
  expect_error(trackvizir(make_ranges(), rasterize.dpi = -1),
    "must be a single positive numeric")
})
