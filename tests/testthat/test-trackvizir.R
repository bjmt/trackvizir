test_that("trackvizir() builds an empty trackGroup", {
  r <- make_ranges()
  tg <- trackvizir(r)
  expect_s3_class(tg, "trackvizir.trackGroup")
  expect_length(tg$Tracks, 0)
  expect_equal(as.character(seqnames(tg$Ranges)), "chr1")
})

test_that("trackvizir() rejects non-GRanges ranges", {
  expect_error(trackvizir(ranges = data.frame(x = 1)),
    "Expected NULL")
})

test_that("trackvizir() accepts a 'chr:start-end' string for ranges", {
  tg <- trackvizir("chr1:100-200")
  expect_s3_class(tg, "trackvizir.trackGroup")
  expect_equal(as.character(seqnames(tg$Ranges)), "chr1")
  expect_equal(start(tg$Ranges), 100L)
  expect_equal(end(tg$Ranges), 200L)
})

test_that("range string parser tolerates commas and parses strand", {
  tg1 <- trackvizir("chr1:1,000-2,500")
  expect_equal(start(tg1$Ranges), 1000L)
  expect_equal(end(tg1$Ranges), 2500L)
  tg2 <- trackvizir("chrX:50-60:+")
  expect_equal(as.character(strand(tg2$Ranges)), "+")
  tg3 <- trackvizir("chr3:1-10:-")
  expect_equal(as.character(strand(tg3$Ranges)), "-")
})

test_that("range string parser errors on malformed input", {
  expect_error(trackvizir("not a range"), "could not parse")
  expect_error(trackvizir("chr1:200-100"),
    "invalid coordinates")
  expect_error(trackvizir("chr1:0-10"), "invalid coordinates")
})

test_that("trackvizir() rejects multi-range input", {
  r <- GRanges("chr1", IRanges(c(1, 100), c(50, 200)))
  expect_error(trackvizir(r), "single range")
})

test_that("check_params warns on unknown params at the global level", {
  expect_warning(trackvizir(make_ranges(), totally_made_up_arg = 1),
    "Ignoring the following unknown parameter")
})

test_that("check_params validates types", {
  expect_error(trackvizir(make_ranges(), alpha = 5), "Invalid `alpha`")
  expect_error(trackvizir(make_ranges(), bin.strat = "median"),
    "Invalid `bin.strat`")
  expect_error(trackvizir(make_ranges(), ylims = "0,1"), "Invalid `ylims`")
})

test_that("+ rejects non-track objects", {
  tg <- trackvizir(make_ranges())
  expect_error(tg + 5,             "trackvizir.trackData")
  expect_error(tg + "not a track", "trackvizir.trackData")
  expect_error(tg + list(),        "trackvizir.trackData")
})

test_that("vspace classes and bounds", {
  v <- vspace(0.3)
  expect_s3_class(v, "trackvizir.vspace")
  expect_s3_class(v, "trackvizir.trackData")
  expect_error(vspace(1.5), "must be in")
  expect_error(vspace(-2),  "must be in")
})

test_that("+ appends and - removes tracks", {
  tg <- trackvizir(make_ranges())
  tg2 <- tg + track_bar(make_scored_gr())
  expect_length(tg2$Tracks, 1)
  tg3 <- tg2 + vspace(0.2) + track_bar(make_scored_gr())
  expect_length(tg3$Tracks, 3)
  tg4 <- tg3 - 2L
  expect_length(tg4$Tracks, 2)
})

test_that("trackvizir_defaults() prints and returns the defaults", {
  out <- capture.output(d <- trackvizir_defaults())
  expect_true(any(grepl("^alpha", out)))
  expect_true("alpha" %in% names(d))
  expect_equal(d$alpha, 1)
})
