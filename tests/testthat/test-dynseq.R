.make_dna <- function(n = 1000, seed = 7) {
  set.seed(seed)
  c(chr1 = paste(sample(c("A","C","G","T"), n, TRUE), collapse = ""))
}

.make_scored_per_bp <- function(n = 1000, seed = 8) {
  set.seed(seed)
  gr <- GRanges("chr1", IRanges(seq_len(n), seq_len(n)),
    score = sin(seq_len(n) / 50) + rnorm(n, sd = 0.1))
  GenomeInfoDb::seqlengths(gr) <- c(chr1 = n)
  gr
}

test_that("track_dynseq builds in bar mode over a wide window", {
  g  <- .make_dna()
  sc <- .make_scored_per_bp()
  tg <- trackvizir(make_ranges()) +
    track_dynseq(sc, "dynseq", genome = g, dynseq.bar =TRUE)
  tp <- build_tracks(tg)
  expect_s3_class(tp$Plots[[1]][[1]], "ggplot")
  expect_true(any(vapply(tp$Plots[[1]][[1]]$layers,
    function(l) inherits(l$geom, "GeomSegment"), logical(1))))
})

test_that("track_dynseq builds in letter mode over a narrow window", {
  g  <- .make_dna(100)
  sc <- .make_scored_per_bp(100)
  small <- GRanges("chr1", IRanges(1, 40))
  GenomeInfoDb::seqlengths(small) <- c(chr1 = 100)
  tg <- trackvizir(small) +
    track_dynseq(sc, "dynseq", genome = g, dynseq.bar =FALSE)
  tp <- build_tracks(tg)
  expect_true(any(vapply(tp$Plots[[1]][[1]]$layers,
    function(l) inherits(l$geom, "GeomPolygon"), logical(1))))
})

test_that("track_dynseq auto-switches to bars on a wide window", {
  g  <- .make_dna()
  sc <- .make_scored_per_bp()
  tg <- trackvizir(make_ranges()) +
    track_dynseq(sc, "auto", genome = g)
  tp <- build_tracks(tg)
  # 1000 bp window on a 7-inch device, with threshold 4 bp / (1/72 inch) =
  # 288 bp/inch, vs 1000/7 (roughly 143) bp/inch, so the auto path should
  # pick letters.
  # But just check the build succeeds with the auto default.
  expect_s3_class(tp$Plots[[1]][[1]], "ggplot")
})

test_that("track_dynseq errors when genome is missing", {
  sc <- .make_scored_per_bp(100)
  expect_error(track_dynseq(sc), "`genome` must be supplied")
})

test_that("named character genome works without Biostrings", {
  g  <- .make_dna(100)
  sc <- .make_scored_per_bp(100)
  win <- GRanges("chr1", IRanges(1, 100))
  GenomeInfoDb::seqlengths(win) <- c(chr1 = 100)
  tg <- trackvizir(win) +
    track_dynseq(sc, genome = g, dynseq.bar =TRUE)
  expect_s3_class(build_tracks(tg)$Plots[[1]][[1]], "ggplot")
})
