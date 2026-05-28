test_that("bin_ranges errors when both nbins and bin.size are set", {
  r <- make_ranges()
  expect_error(trackvizir:::bin_ranges(r, nbins = 10, bin.size = 100),
    "Please only provide one")
})

test_that("bin_ranges defaults to bin.size = 1 with a message", {
  r <- make_ranges()
  expect_message(
    out <- trackvizir:::bin_ranges(r),
    "bin.size = 1")
  expect_equal(length(out), 1000)
})

test_that("bin_ranges with nbins splits correctly", {
  r <- make_ranges()
  b <- trackvizir:::bin_ranges(r, nbins = 10)
  expect_equal(length(b), 10)
  expect_equal(sum(width(b)), 1000)
})

test_that("bin_ranges with bin.size splits correctly", {
  r <- make_ranges()
  b <- trackvizir:::bin_ranges(r, bin.size = 100)
  expect_equal(length(b), 10)
})

test_that("binnedSum/Min/Max produce the right aggregate", {
  r <- GRanges("chr1", IRanges(c(1, 11), c(10, 20)))
  GenomeInfoDb::seqlengths(r) <- c(chr1 = 20)
  cov <- GenomicRanges::coverage(
    GRanges("chr1", IRanges(seq_len(20), seq_len(20)), score = seq_len(20)),
    weight = "score")
  s <- trackvizir:::binnedSum(r, cov, "score")
  expect_equal(s$score, c(sum(1:10), sum(11:20)))
  mx <- trackvizir:::binnedMax(r, cov, "score")
  expect_equal(mx$score, c(10, 20))
  mn <- trackvizir:::binnedMin(r, cov, "score")
  expect_equal(mn$score, c(1, 11))
})

test_that("fix_seqlevels harmonises seqlevels and errors on no overlap", {
  a <- GRanges("chrA", IRanges(1, 10))
  b <- GRanges("chrA", IRanges(5, 15))
  out <- trackvizir:::fix_seqlevels(a, b)
  expect_equal(GenomeInfoDb::seqlevels(out$ranges),
    GenomeInfoDb::seqlevels(out$data))
  expect_error(
    trackvizir:::fix_seqlevels(GRanges("chrX", IRanges(1, 10)), b),
    "no overlapping seqnames")
})

test_that("norm_fun rescales to the requested window", {
  expect_equal(trackvizir:::norm_fun(c(0, 10), 0, 1), c(0, 1))
  expect_equal(trackvizir:::norm_fun(c(0, 5, 10), 0, 1), c(0, 0.5, 1))
})
