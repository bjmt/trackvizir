test_that("read_bw / read_bg round-trip when rtracklayer is available", {
  skip_if_not_installed("rtracklayer")
  # rtracklayer's BigWig support is backed by the UCSC C library, which is not
  # available on Windows (import.bw / export.bw fail there), so skip this
  # round-trip on that platform.
  skip_on_os("windows")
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

  out_both <- read_bw(f_plus, f_minus, minus.is.negative = TRUE)
  neg_scores <- out_both$score[as.character(GenomicRanges::strand(out_both)) == "-"]
  expect_true(all(neg_scores <= 0))
})

# A small cooler-dump-style contact table: four contacts along chr1, 0-based.
hic_table <- function() {
  data.frame(
    chrom1 = "chr1", start1 = c(0, 0, 250, 500),
    end1   = c(250, 250, 500, 750),
    chrom2 = "chr1", start2 = c(0, 250, 500, 750),
    end2   = c(250, 500, 750, 1000),
    count  = c(40, 22, 31, 18), stringsAsFactors = FALSE)
}

test_that("read_hic reads a contact file into a GInteractions", {
  skip_if_not_installed("InteractionSet")
  f <- tempfile(fileext = ".tsv")
  write.table(hic_table(), f, sep = "\t", quote = FALSE, row.names = FALSE)

  gi <- read_hic(f)
  expect_s4_class(gi, "GInteractions")
  expect_length(gi, 4L)
  # the value lands in the column track_hic() reads by default
  expect_true("count" %in% colnames(GenomicRanges::mcols(gi)))
  expect_equal(GenomicRanges::mcols(gi)$count, c(40, 22, 31, 18))
  # 0-based half-open starts are shifted to 1-based inclusive
  a1 <- InteractionSet::anchors(gi, type = "first")
  expect_equal(GenomicRanges::start(a1)[1], 1L)
})

test_that("read_hic accepts a data.frame, custom columns and 1-based input", {
  skip_if_not_installed("InteractionSet")
  df <- hic_table()
  colnames(df) <- c("c1", "s1", "e1", "c2", "s2", "e2", "n")
  gi <- read_hic(df, score.col = "n", zero.based = FALSE,
    anchor.cols = c("c1", "s1", "e1", "c2", "s2", "e2"))
  expect_length(gi, 4L)
  expect_true("n" %in% colnames(GenomicRanges::mcols(gi)))
  # 1-based input is taken verbatim (no shift)
  a1 <- InteractionSet::anchors(gi, type = "first")
  expect_equal(GenomicRanges::start(a1)[1], 0L)
})

test_that("read_hic keeps only contacts whose both anchors overlap ranges", {
  skip_if_not_installed("InteractionSet")
  win <- GRanges("chr1", IRanges(1, 300))
  GenomeInfoDb::seqlengths(win) <- c(chr1 = 300)
  gi <- read_hic(hic_table(), ranges = win)
  # contacts 1 (0-250 / 0-250) and 2 (0-250 / 250-500) qualify; 3 and 4 do not
  expect_length(gi, 2L)
})

test_that("read_hic errors when a named column is missing", {
  skip_if_not_installed("InteractionSet")
  df <- hic_table()[, setdiff(colnames(hic_table()), "count")]
  expect_error(read_hic(df), "count")
})

# Same four contacts written as a headerless BEDPE: 6 anchor columns, then
# name, score (the count), and the two strand columns.
write_bedpe <- function() {
  bedpe <- data.frame(
    hic_table()[, c("chrom1", "start1", "end1", "chrom2", "start2", "end2")],
    name = paste0("c", 1:4), score = c(40, 22, 31, 18),
    strand1 = "+", strand2 = "-", stringsAsFactors = FALSE)
  f <- tempfile(fileext = ".bedpe")
  write.table(bedpe, f, sep = "\t", quote = FALSE, row.names = FALSE,
    col.names = FALSE)
  f
}

test_that("read_hic parses a headerless BEDPE file", {
  skip_if_not_installed("InteractionSet")
  gi <- read_hic(write_bedpe(), format = "bedpe")
  expect_s4_class(gi, "GInteractions")
  expect_length(gi, 4L)
  # BEDPE column 8 (the score) is the default value column for this format
  expect_true("score" %in% colnames(GenomicRanges::mcols(gi)))
  expect_equal(GenomicRanges::mcols(gi)$score, c(40, 22, 31, 18))
  # positional anchors, 0-based starts shifted to 1-based
  a1 <- InteractionSet::anchors(gi, type = "first")
  expect_equal(GenomicRanges::start(a1)[1], 1L)
})

test_that("read_hic BEDPE takes score.col by position and honours ranges", {
  skip_if_not_installed("InteractionSet")
  f <- write_bedpe()
  gi <- read_hic(f, format = "bedpe", score.col = 8)
  expect_equal(GenomicRanges::mcols(gi)$score, c(40, 22, 31, 18))

  win <- GRanges("chr1", IRanges(1, 300))
  GenomeInfoDb::seqlengths(win) <- c(chr1 = 300)
  expect_length(read_hic(f, format = "bedpe", ranges = win), 2L)
})

test_that("read_hic errors on a BEDPE with no value column", {
  skip_if_not_installed("InteractionSet")
  bed6 <- hic_table()[, c("chrom1", "start1", "end1",
    "chrom2", "start2", "end2")]
  f <- tempfile(fileext = ".bedpe")
  write.table(bed6, f, sep = "\t", quote = FALSE, row.names = FALSE,
    col.names = FALSE)
  expect_error(read_hic(f, format = "bedpe"), "score")
})

# Two intra-chromosomal loops as a named table: anchors [1000,1100]-[3000,3100]
# and [4000,4100]-[9000,9100], 0-based.
loop_table <- function() {
  data.frame(
    chrom1 = "chr1", start1 = c(1000, 4000), end1 = c(1100, 4100),
    chrom2 = "chr1", start2 = c(3000, 9000), end2 = c(3100, 9100),
    count  = c(12, 30), stringsAsFactors = FALSE)
}

test_that("read_loops collapses anchors per the anchor argument", {
  gr <- read_loops(loop_table())                 # default centre
  expect_s4_class(gr, "GRanges")
  expect_length(gr, 2L)
  expect_equal(GenomicRanges::start(gr), c(1050L, 4050L))
  expect_equal(GenomicRanges::end(gr),   c(3050L, 9050L))
  # the value column rides along
  expect_equal(GenomicRanges::mcols(gr)$count, c(12, 30))

  gs <- read_loops(loop_table(), anchor = "start")  # 0-based start + 1
  expect_equal(GenomicRanges::start(gs), c(1001L, 4001L))
  expect_equal(GenomicRanges::end(gs),   c(3001L, 9001L))

  ge <- read_loops(loop_table(), anchor = "end")
  expect_equal(GenomicRanges::start(ge), c(1100L, 4100L))
  expect_equal(GenomicRanges::end(ge),   c(3100L, 9100L))
})

test_that("read_loops reads a headerless BEDPE", {
  bp <- data.frame(loop_table()[, 1:6], name = c("l1", "l2"),
    score = c(12, 30), strand1 = "+", strand2 = "-", stringsAsFactors = FALSE)
  f <- tempfile(fileext = ".bedpe")
  write.table(bp, f, sep = "\t", quote = FALSE, row.names = FALSE,
    col.names = FALSE)
  gr <- read_loops(f, format = "bedpe")
  expect_length(gr, 2L)
  expect_equal(GenomicRanges::start(gr), c(1050L, 4050L))
  expect_equal(GenomicRanges::mcols(gr)$score, c(12, 30))
})

test_that("read_loops treats a plain BED feature as one loop span", {
  bed <- data.frame("chr1", c(2000, 6000), c(2500, 6800),
    "n", c(5, 9), "+", stringsAsFactors = FALSE)
  f <- tempfile(fileext = ".bed")
  write.table(bed, f, sep = "\t", quote = FALSE, row.names = FALSE,
    col.names = FALSE)
  # anchor is irrelevant for bed: the feature's own start/end are the anchors
  gr <- read_loops(f, format = "bed", anchor = "end")
  expect_equal(GenomicRanges::start(gr), c(2001L, 6001L))
  expect_equal(GenomicRanges::end(gr),   c(2500L, 6800L))
  expect_equal(GenomicRanges::mcols(gr)$score, c(5, 9))
})

test_that("read_loops drops inter-chromosomal pairs and honours ranges", {
  tab <- loop_table()
  tab$chrom2 <- c("chr1", "chr2")
  expect_message(gr <- read_loops(tab), "inter-chromosomal")
  expect_length(gr, 1L)

  win <- GRanges("chr1", IRanges(1, 3500))
  GenomeInfoDb::seqlengths(win) <- c(chr1 = 10000)
  expect_length(read_loops(loop_table(), ranges = win), 1L)
})

test_that("read_loops errors only when an explicitly named value is absent", {
  # a 6-column bed-less table without count: default value is optional, so the
  # GRanges still builds (just without an mcols value)
  tab <- loop_table()[, 1:6]
  gr <- read_loops(tab)
  expect_length(gr, 2L)
  expect_null(GenomicRanges::mcols(gr)$count)
  # but a value the user names explicitly must exist
  expect_error(read_loops(tab, score.col = "count"), "count")
})

# read_scfrag: 10x fragments -> barcoded GRanges.

scfrag_table <- function() {
  data.frame(
    chrom   = "chr1",
    start   = c(0, 200, 500, 800),     # 0-based half-open
    end     = c(100, 280, 560, 880),
    barcode = c("cellA", "cellB", "cellA", "cellC"),
    count   = c(2, 1, 3, 1),
    stringsAsFactors = FALSE)
}

test_that("read_scfrag reads fragments into a barcoded GRanges", {
  gr <- read_scfrag(scfrag_table())
  expect_s4_class(gr, "GRanges")
  expect_length(gr, 4L)
  expect_true(all(c("barcode", "count") %in%
    colnames(GenomicRanges::mcols(gr))))
  # 0-based half-open start -> 1-based inclusive
  expect_equal(GenomicRanges::start(gr)[1], 1L)
  expect_equal(GenomicRanges::mcols(gr)$count, c(2L, 1L, 3L, 1L))
})

test_that("read_scfrag filters by barcode and by range", {
  gr <- read_scfrag(scfrag_table(), barcodes = c("cellA", "cellB"))
  expect_equal(sort(unique(GenomicRanges::mcols(gr)$barcode)),
    c("cellA", "cellB"))
  win <- GRanges("chr1", IRanges(1, 300))
  grr <- read_scfrag(scfrag_table(), ranges = win)
  expect_length(grr, 2L)
  expect_true(all(GenomicRanges::start(grr) <= 300))
})

test_that("read_scfrag accepts a 4-column (no count) file", {
  gr <- read_scfrag(scfrag_table()[, 1:4])
  expect_true(all(is.na(GenomicRanges::mcols(gr)$count)))
})

test_that("read_scfrag reads a tab-delimited fragments file", {
  f <- tempfile(fileext = ".tsv")
  write.table(scfrag_table(), f, sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = FALSE)
  gr <- read_scfrag(f)
  expect_length(gr, 4L)
  expect_equal(GenomicRanges::start(gr)[1], 1L)
})

test_that("read_scfrag region-queries a tabix-indexed file", {
  skip_if_not_installed("Rsamtools")
  f <- tempfile(fileext = ".tsv")
  d <- scfrag_table()
  d <- d[order(d$start), ]
  write.table(d, f, sep = "\t", quote = FALSE, row.names = FALSE,
    col.names = FALSE)
  bg <- Rsamtools::bgzip(f, overwrite = TRUE)
  Rsamtools::indexTabix(bg, seq = 1L, start = 2L, end = 3L, zeroBased = TRUE)
  gr <- read_scfrag(bg, ranges = GRanges("chr1", IRanges(1, 300)))
  # The region query restricts to the early fragments only.
  expect_lt(length(gr), 4L)
  expect_gte(length(gr), 1L)
  expect_true(all(GenomicRanges::start(gr) <= 300))
})
