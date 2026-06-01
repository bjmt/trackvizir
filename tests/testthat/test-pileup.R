# track_pileup: lane packing, strand split, downsampling, gapped reads.

make_reads_gr <- function() {
  # Reads on both strands, several overlapping so packing needs >1 lane.
  gr <- GRanges("chr1",
    IRanges(start = c(50, 80, 120, 300, 330, 360, 700),
            end   = c(150, 180, 220, 400, 430, 460, 800)),
    strand = c("+", "+", "+", "-", "-", "-", "+"))
  GenomeInfoDb::seqlengths(gr) <- c(chr1 = 1000)
  gr
}

pileup_rect_data <- function(p) {
  # The read-body rects are the geom_rect layers; pull both strands' data.
  layers <- p$layers
  is_rect <- vapply(layers, function(l) inherits(l$geom, "GeomRect"),
    logical(1))
  do.call(rbind, lapply(which(is_rect), function(i) ggplot2::layer_data(p, i)))
}

test_that("track_pileup builds and packs overlapping reads into lanes", {
  reads <- make_reads_gr()
  p <- build_one(track_pileup(reads), make_ranges())
  expect_s3_class(p, "ggplot")
  d <- pileup_rect_data(p)
  # The three overlapping plus reads (50-150, 80-180, 120-220) must occupy
  # distinct rows, so at least three distinct y centres appear among + reads.
  ycentres <- unique(round((d$ymin + d$ymax) / 2, 6))
  expect_gte(length(ycentres), 3L)
})

test_that("plus reads sit above the centre line and minus below", {
  reads <- make_reads_gr()
  p <- build_one(track_pileup(reads), make_ranges())
  # Plus-strand rects are the first geom_rect layer, minus the second.
  layers <- p$layers
  rect_idx <- which(vapply(layers,
    function(l) inherits(l$geom, "GeomRect"), logical(1)))
  dp <- ggplot2::layer_data(p, rect_idx[1])
  dm <- ggplot2::layer_data(p, rect_idx[2])
  expect_gt(min((dp$ymin + dp$ymax) / 2), 0)
  expect_lt(max((dm$ymin + dm$ymax) / 2), 0)
})

test_that("reads outside the window are dropped", {
  reads <- make_reads_gr()
  win <- GRanges("chr1", IRanges(1, 250))
  GenomeInfoDb::seqlengths(win) <- c(chr1 = 1000)
  p <- build_one(track_pileup(reads), win)
  d <- pileup_rect_data(p)
  # Only the three plus reads in 50-220 overlap the 1-250 window.
  expect_equal(nrow(d), 3L)
})

test_that("default row gap makes adjacent rows touch", {
  reads <- make_reads_gr()
  p <- build_one(track_pileup(reads), make_ranges())
  layers <- p$layers
  rect_idx <- which(vapply(layers,
    function(l) inherits(l$geom, "GeomRect"), logical(1)))
  dp <- ggplot2::layer_data(p, rect_idx[1])
  # Among plus rows, the gap between one row's top and the next row's bottom
  # should be ~0 (rows fill their lane). Compare sorted unique row bounds.
  centres <- sort(unique(round((dp$ymin + dp$ymax) / 2, 6)))
  rowh <- unique(round(dp$ymax - dp$ymin, 6))
  expect_length(rowh, 1L)
  if (length(centres) > 1)
    expect_equal(diff(centres)[1], rowh, tolerance = 1e-6)
})

test_that("pileup.outline.colour propagates a non-NA rect outline", {
  reads <- make_reads_gr()
  d_def <- pileup_rect_data(build_one(track_pileup(reads), make_ranges()))
  d_out <- pileup_rect_data(build_one(
    track_pileup(reads, pileup.outline.colour = "black"), make_ranges()))
  expect_true(all(is.na(d_def$colour)))
  expect_true(all(d_out$colour == "black"))
})

test_that("deep pileups are downsampled reproducibly", {
  set.seed(11)
  s <- sample(1:200, 200, replace = TRUE)
  deep <- GRanges("chr1", IRanges(s, width = 100), strand = "+")
  GenomeInfoDb::seqlengths(deep) <- c(chr1 = 1000)
  win <- GRanges("chr1", IRanges(1, 1000))
  GenomeInfoDb::seqlengths(win) <- c(chr1 = 1000)
  d1 <- pileup_rect_data(build_one(
    track_pileup(deep, pileup.max.rows = 10, pileup.downsample.seed = 1), win))
  d2 <- pileup_rect_data(build_one(
    track_pileup(deep, pileup.max.rows = 10, pileup.downsample.seed = 1), win))
  # Far fewer than 200 reads drawn, and identical across two seeded builds.
  expect_lt(nrow(d1), 200L)
  expect_equal(nrow(d1), nrow(d2))
})

test_that("non-GRanges/GAlignments input errors informatively", {
  tg <- trackvizir(make_ranges()) + track_pileup(matrix(1:4, 2))
  expect_error(build_tracks(tg), "track_pileup")
})

test_that("empty overlap returns an empty placeholder panel", {
  reads <- make_reads_gr()
  win <- GRanges("chr2", IRanges(1, 100))
  GenomeInfoDb::seqlengths(win) <- c(chr2 = 1000)
  p <- suppressWarnings(build_one(track_pileup(reads), win))
  expect_s3_class(p, "ggplot")
  expect_length(p$layers, 0L)
})

test_that("GAlignments gapped reads draw blocks joined by an intron line", {
  skip_if_not_installed("GenomicAlignments")
  # One spliced read: 100-149 and 250-299 aligned, 150-249 skipped (CIGAR N).
  ga <- GenomicAlignments::GAlignments(
    seqnames = S4Vectors::Rle("chr1"),
    pos = 100L, cigar = "50M100N50M", strand = S4Vectors::Rle(strand("+")))
  GenomeInfoDb::seqlengths(ga) <- c(chr1 = 1000)
  p <- build_one(track_pileup(ga), make_ranges())
  expect_s3_class(p, "ggplot")
  d <- pileup_rect_data(p)
  # The single spliced read yields two block rects sharing one y centre.
  expect_equal(nrow(d), 2L)
  expect_equal(length(unique(round((d$ymin + d$ymax) / 2, 6))), 1L)
})
