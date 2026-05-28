# Smoke tests for the stats track family:
#   range tracks: errorbar / pointrange / linerange
#   smooth
#   distribution tracks: boxplot / violin / quantile

# Range-style synthetic data: per-bin lower/upper/score columns.
make_range_gr <- function() {
  starts <- seq(1, 991, by = 50)
  m <- length(starts)
  gr <- GRanges("chr1", IRanges(starts, starts + 49),
    score = sin(starts / 200),
    low   = sin(starts / 200) - 0.3,
    high  = sin(starts / 200) + 0.3)
  GenomeInfoDb::seqlengths(gr) <- c(chr1 = 1000)
  gr
}

# Distribution-style synthetic data: a 2-sample GRangesList.
make_sample_grlist <- function() {
  GRangesList(
    s1 = make_scored_gr(1L),
    s2 = make_scored_gr(2L))
}

# ---- Range tracks ----------------------------------------------------------

test_that("track_errorbar builds", {
  p <- build_one(track_errorbar(make_range_gr()), make_ranges())
  expect_s3_class(p, "ggplot")
  expect_true(any(vapply(p$layers,
    function(L) inherits(L$geom, "GeomErrorbar"), logical(1))))
})

test_that("track_linerange builds", {
  p <- build_one(track_linerange(make_range_gr()), make_ranges())
  expect_s3_class(p, "ggplot")
  expect_true(any(vapply(p$layers,
    function(L) inherits(L$geom, "GeomLinerange"), logical(1))))
})

test_that("track_pointrange builds with default mid.col='score'", {
  p <- build_one(track_pointrange(make_range_gr()), make_ranges())
  expect_s3_class(p, "ggplot")
  expect_true(any(vapply(p$layers,
    function(L) inherits(L$geom, "GeomPointrange"), logical(1))))
})

test_that("range tracks error on missing columns", {
  gr <- make_range_gr()
  expect_error(build_one(track_errorbar(gr, low.col = "missing"), make_ranges()),
    "metadata column 'missing' not found")
})

# ---- Smooth -----------------------------------------------------------------

test_that("track_smooth builds", {
  p <- build_one(track_smooth(make_scored_gr()), make_ranges())
  expect_s3_class(p, "ggplot")
  expect_true(any(vapply(p$layers,
    function(L) inherits(L$geom, "GeomSmooth"), logical(1))))
})

# ---- Distribution tracks ----------------------------------------------------

test_that("track_boxplot builds from a GRangesList", {
  p <- build_one(track_boxplot(make_sample_grlist()), make_ranges())
  expect_s3_class(p, "ggplot")
  expect_true(any(vapply(p$layers,
    function(L) inherits(L$geom, "GeomBoxplot"), logical(1))))
})

test_that("track_violin builds from a GRangesList", {
  p <- build_one(track_violin(make_sample_grlist()), make_ranges())
  expect_s3_class(p, "ggplot")
  expect_true(any(vapply(p$layers,
    function(L) inherits(L$geom, "GeomViolin"), logical(1))))
})

test_that("track_quantile builds with default IQR + median", {
  p <- build_one(track_quantile(make_sample_grlist()), make_ranges())
  expect_s3_class(p, "ggplot")
  expect_true(any(vapply(p$layers,
    function(L) inherits(L$geom, "GeomRibbon"), logical(1))))
  expect_true(any(vapply(p$layers,
    function(L) inherits(L$geom, "GeomLine"), logical(1))))
})

test_that("distribution tracks reject non-list input", {
  expect_error(track_boxplot(make_scored_gr()),
    "GRangesList or list of GRanges")
  expect_error(track_violin(make_scored_gr()),
    "GRangesList or list of GRanges")
  expect_error(track_quantile(make_scored_gr()),
    "GRangesList or list of GRanges")
})

test_that("track_quantile rejects malformed quantiles arg", {
  d <- make_sample_grlist()
  expect_error(track_quantile(d, quantiles = c(0.5, 0.25, 0.75)),
    "sorted length-3")
  expect_error(track_quantile(d, quantiles = c(-0.1, 0.5, 0.9)),
    "sorted length-3")
  expect_error(track_quantile(d, quantiles = c(0.25, 0.5)),
    "sorted length-3")
})
