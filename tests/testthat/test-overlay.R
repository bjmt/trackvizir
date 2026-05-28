test_that("overlay() requires >= 2 tracks", {
  expect_error(overlay(),                       "at least 2")
  expect_error(overlay(track_bar(make_scored_gr())), "at least 2")
})

test_that("overlay() rejects non-track and vspace args", {
  expect_error(overlay(track_bar(make_scored_gr()), 5), "trackvizir.trackData")
  expect_error(overlay(track_bar(make_scored_gr()), vspace(0.2)),
    "vspace\\(\\) cannot be overlaid")
})

test_that("overlay() builds a single row with combined sub-tracks", {
  g1 <- make_scored_gr(1L)
  g2 <- make_scored_gr(2L)
  tg <- trackvizir(make_ranges()) +
    overlay(
      track_area(g1, "blue", colour.pos = "blue", alpha = 0.5),
      track_area(g2, "red",  colour.pos = "red",  alpha = 0.5),
      track.name = "blue/red") +
    track_coords()
  tp <- build_tracks(tg)
  expect_length(tp$Plots, 2)              # overlay row + coords row
  expect_true(inherits(tp$Plots[[1]][[1]], c("patchwork", "ggplot")))
})

test_that("overlay() row gets a single row-height in the layout", {
  g1 <- make_scored_gr(1L)
  g2 <- make_scored_gr(2L)
  tg <- trackvizir(make_ranges()) +
    overlay(track_bar(g1), track_bar(g2), rel.size = 1.5) +
    track_coords(rel.size = 0.5)
  tp <- build_tracks(tg)
  expect_equal(tp$Heights, c(1.5, 0.5))
})

test_that("overlay() renders end-to-end without erroring", {
  g1 <- make_scored_gr(1L)
  g2 <- make_scored_gr(2L)
  tg <- trackvizir(make_ranges()) +
    overlay(
      track_area(g1, colour.pos = "blue", alpha = 0.5),
      track_area(g2, colour.pos = "red",  alpha = 0.5))
  pdf(file = tempfile(fileext = ".pdf"))
  on.exit(dev.off(), add = TRUE)
  out <- plot_tracks(tg, track.name.rel.width = 0.1)
  expect_true(inherits(out, c("patchwork", "gg", "ggplot")))
})
