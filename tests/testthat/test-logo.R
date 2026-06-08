.make_pwm <- function() {
  set.seed(2)
  m <- matrix(runif(4 * 8), nrow = 4, dimnames = list(c("A","C","G","T"), NULL))
  m <- t(t(m) / colSums(m))   # column-normalised PPM
  m
}

test_that("track_logo builds across the full window when position is NULL", {
  m <- .make_pwm()
  tg <- trackvizir(make_ranges()) + track_logo(m, "PWM")
  tp <- build_tracks(tg)
  expect_s3_class(tp, "trackvizir.trackGroupPlot")
  expect_s3_class(tp$Plots[[1]][[1]], "ggplot")
  expect_true(any(vapply(tp$Plots[[1]][[1]]$layers,
    function(l) inherits(l$geom, "GeomPolygon"), logical(1))))
})

test_that("track_logo places each column at exactly 1 bp from position$start", {
  m <- .make_pwm()
  pos <- GRanges("chr1", IRanges(200, 1000))
  tg <- trackvizir(make_ranges()) + track_logo(m, logo.position = pos)
  tp <- build_tracks(tg)
  pdat <- ggplot2::layer_data(tp$Plots[[1]][[1]], 1)
  xs <- pdat$x[!is.na(pdat$x)]
  # 8 columns starting at bp 200 -> x roughly [199.5, 207.5] (+/- spacer).
  # The end of `position` (1000) is ignored.
  expect_gte(min(xs), 199); expect_lte(max(xs), 208)
})

test_that("track_logo defaults to logo.sort.positions = TRUE", {
  expect_true(formals(track_logo)$logo.sort.positions)
})

test_that("track_logo picks up DNA defaults", {
  expect_equal(default_letter_colours(c("A","C","G","T")), DNA_COLOURS)
  expect_equal(default_letter_colours(c("A","C","G","U")), RNA_COLOURS)
  expect_null(default_letter_colours(c("X","Y","Z")))
})

test_that("track_logo with logo.flip.neg = TRUE produces y < 0 polygons", {
  m <- .make_pwm()
  m[1, 1] <- -0.4
  tg <- trackvizir(make_ranges()) +
    track_logo(m, "neg", logo.flip.neg = TRUE, logo.min.height = 0)
  tp <- build_tracks(tg)
  pdat <- ggplot2::layer_data(tp$Plots[[1]][[1]], 1)
  expect_true(any(pdat$y < 0, na.rm = TRUE))
})

test_that("track_logo rejects non-matrix / no-rownames inputs", {
  expect_error(track_logo(1:4),                  "must be a numeric matrix")
  expect_error(track_logo(matrix(1:4, nrow = 4)),"must have row names")
})
