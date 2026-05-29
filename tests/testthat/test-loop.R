# track_loop: arc rendering, anchor flip, per-loop styling.

make_loops_gr <- function() {
  gr <- GRanges("chr1",
    IRanges(start = c(100, 300, 700), end = c(400, 800, 950)),
    colour = c("red", "blue", "darkgreen"),
    size   = c(0.4, 0.8, 1.2),
    alpha  = c(0.5, 0.7, 1.0))
  GenomeInfoDb::seqlengths(gr) <- c(chr1 = 1000)
  gr
}

loop_path_data <- function(p) {
  ggplot2::layer_data(p, 1L)
}

test_that("track_loop builds and renders a path per loop", {
  loops <- make_loops_gr()
  p <- build_one(track_loop(loops), make_ranges())
  expect_s3_class(p, "ggplot")
  d <- loop_path_data(p)
  expect_setequal(unique(d$group), seq_len(length(loops)))
})

test_that("loop.anchor = 'bottom' keeps arcs in [0, loop.height]", {
  loops <- make_loops_gr()
  p <- build_one(track_loop(loops, loop.height = 0.6), make_ranges())
  d <- loop_path_data(p)
  expect_gte(min(d$y), 0)
  expect_lte(max(d$y), 0.6 + 1e-9)
})

test_that("loop.anchor = 'top' inverts y into [1 - loop.height, 1]", {
  loops <- make_loops_gr()
  p <- build_one(track_loop(loops, loop.anchor = "top", loop.height = 0.6),
    make_ranges())
  d <- loop_path_data(p)
  expect_gte(min(d$y), 0.4 - 1e-9)
  expect_lte(max(d$y), 1)
})

test_that("per-loop colour via mcols column propagates to layer data", {
  loops <- make_loops_gr()
  p <- build_one(track_loop(loops, loop.colour.col = "colour"),
    make_ranges())
  d <- loop_path_data(p)
  expect_setequal(unique(d$colour), c("red", "blue", "darkgreen"))
})

test_that("loops outside the panel are dropped", {
  loops <- make_loops_gr()
  win <- GRanges("chr1", IRanges(1, 250))
  GenomeInfoDb::seqlengths(win) <- c(chr1 = 1000)
  p <- build_one(track_loop(loops), win)
  d <- loop_path_data(p)
  # Only the first loop (100-400) overlaps the window 1-250.
  expect_equal(length(unique(d$group)), 1L)
})

test_that("loop.anchor validates against the choices", {
  expect_error(trackvizir(make_ranges(), loop.anchor = "side"),
    "loop.anchor")
})

test_that("missing mcols column raises an informative error at build", {
  loops <- make_loops_gr()
  tg <- trackvizir(make_ranges()) +
    track_loop(loops, loop.colour.col = "nope")
  expect_error(build_tracks(tg), "loop.colour.col")
})

test_that("empty overlap returns an empty placeholder panel", {
  loops <- make_loops_gr()
  win <- GRanges("chr2", IRanges(1, 100))
  GenomeInfoDb::seqlengths(win) <- c(chr2 = 1000)
  # Disjoint seqlevels would warn from subsetByOverlaps internals; the
  # warning is irrelevant to what we're checking.
  p <- suppressWarnings(build_one(track_loop(loops), win))
  expect_s3_class(p, "ggplot")
  expect_length(p$layers, 0L)
})
