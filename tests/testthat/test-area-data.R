test_that("raw area tracks honour explicit and inferred score columns", {
  gr <- GRanges("chr1", IRanges(c(10, 40), width = 10), strand = "+",
    score = c(1, 2), custom = c(10, 20))
  p <- build_one(track_area(gr, score.col = "custom"), make_ranges())
  expect_equal(p$data$y, c(10, 10, 20, 20))
  expect_equal(p$data$x, c(10, 19, 40, 49))
  gr$score <- NULL
  inferred <- build_one(track_area(gr), make_ranges())
  expect_equal(inferred$data$y, p$data$y)
  expect_error(build_one(track_area(gr, score.col = "absent"), make_ranges()),
    "score.col 'absent' not found")
})

test_that("raw area tracks retain opposite strands with matching endpoints", {
  gr <- GRanges("chr1", IRanges(c(10, 10), width = 10),
    strand = c("+", "-"), score = c(2, 5))
  p <- build_one(track_area(gr), make_ranges())
  expect_equal(p$data$y[p$data$strand == "+"], c(2, 2))
  expect_equal(p$data$y[p$data$strand == "-"], c(-5, -5))
  # Check the data that actually reaches both area layers as well.
  rendered <- ggplot2::ggplot_build(p)$data
  expect_equal(max(rendered[[2]]$ymax), 2)
  expect_equal(min(rendered[[3]]$y), -5)
})
