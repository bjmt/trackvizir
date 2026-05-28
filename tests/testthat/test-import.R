test_that("read_bw / read_bg round-trip when rtracklayer is available", {
  skip_if_not_installed("rtracklayer")
  gr <- GRanges("chr1", IRanges(seq(1, 91, by = 10), seq(10, 100, by = 10)),
    score = as.numeric(seq_len(10)))
  GenomeInfoDb::seqlengths(gr) <- c(chr1 = 100)
  f_plus  <- tempfile(fileext = ".bw")
  f_minus <- tempfile(fileext = ".bw")
  rtracklayer::export.bw(gr, f_plus)
  rtracklayer::export.bw(gr, f_minus)

  out_pos <- read_bw(f_plus)
  expect_s4_class(out_pos, "GRanges")
  expect_true(all(as.character(GenomicRanges::strand(out_pos)) == "+"))

  out_both <- read_bw(f_plus, f_minus, minusIsNegative = TRUE)
  neg_scores <- out_both$score[as.character(GenomicRanges::strand(out_both)) == "-"]
  expect_true(all(neg_scores <= 0))
})
