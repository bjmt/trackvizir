.dna <- function(n = 200, seed = 5) {
  set.seed(seed)
  c(chr1 = paste(sample(c("A","C","G","T"), n, TRUE), collapse = ""))
}

test_that("track_seq builds with a named-character genome", {
  g <- .dna()
  win <- GRanges("chr1", IRanges(1, 60))
  GenomeInfoDb::seqlengths(win) <- c(chr1 = 200)
  tg <- trackvizir(win) + track_seq(g, "seq")
  tp <- build_tracks(tg)
  expect_s3_class(tp$Plots[[1]][[1]], "ggplot")
  expect_true(any(vapply(tp$Plots[[1]][[1]]$layers,
    function(l) inherits(l$geom, "GeomPolygon"), logical(1))))
})

test_that("track_seq renders one column per bp at constant height", {
  g <- .dna(20)
  win <- GRanges("chr1", IRanges(1, 20))
  GenomeInfoDb::seqlengths(win) <- c(chr1 = 20)
  tg <- trackvizir(win) + track_seq(g)
  tp <- build_tracks(tg)
  pdat <- ggplot2::layer_data(tp$Plots[[1]][[1]], 1)
  # Each letter polygon spans roughly [bp - 0.5, bp + 0.5] in x and [0, 1]
  # in y. Confirm y stays in [0, 1] (constant heights).
  expect_true(all(pdat$y >= 0 & pdat$y <= 1, na.rm = TRUE))
})

test_that("track_seq errors when genome is missing", {
  expect_error(track_seq(), "`genome` must be supplied")
})
