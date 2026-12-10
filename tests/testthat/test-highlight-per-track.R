# Per-track highlight.ranges override: a track that passes its own
# highlight.ranges should shade a different region than the global.

test_that("highlights match chromosomes and retain their assigned colours", {
  hl <- GRanges(c("chr2", "chr1"), IRanges(c(100, 200), c(300, 400)))
  gr <- GRanges(c("chr1", "chr2"), IRanges(1, 1000), strand = "+", score = 1)
  tg <- trackvizir(c("chr1:1-1000", "chr2:1-1000"),
    highlight.ranges = hl, highlight.colour = c("red", "blue")) +
    track_line(gr)
  panels <- build_tracks(tg)$Plots[[1]]
  for (i in seq_along(panels)) {
    layers <- ggplot2::ggplot_build(panels[[i]])$data
    rects <- Filter(function(d) all(c("xmin", "xmax", "fill") %in% names(d)),
      layers)
    expect_length(rects, 1L)
    expect_equal(rects[[1]]$xmin, c(200, 100)[i])
    expect_equal(rects[[1]]$fill, c("blue", "red")[i])
  }
  p <- build_one(track_coords(highlight.ranges = hl),
    GRanges("chr3", IRanges(1, 1000)))
  expect_false(any(vapply(p$layers, function(l) inherits(l$geom, "GeomRect"),
    logical(1))))
})

# Reuse the rect-counting helper from test-highlight-hide.R via a local
# copy (test files don't share top-level defs across files).
hl_rect_xmins <- function(p) {
  out <- numeric(0)
  if (is.null(p) || is.null(p$layers)) return(out)
  for (lay in p$layers) {
    if (inherits(lay$geom, "GeomRect")) {
      d <- tryCatch(lay$data, error = function(e) NULL)
      if (is.data.frame(d) && all(c("xmin", "xmax") %in% names(d)))
        out <- c(out, d$xmin)
    }
  }
  sort(out)
}

test_that("a track can override the global highlight.ranges", {
  global_hl <- GRanges("chr1", IRanges(200, 400))
  local_hl  <- GRanges("chr1", IRanges(700, 900))
  GenomeInfoDb::seqlengths(global_hl) <- c(chr1 = 1000)
  GenomeInfoDb::seqlengths(local_hl)  <- c(chr1 = 1000)
  tg <- trackvizir(make_ranges(), highlight.ranges = global_hl) +
    track_bar(make_scored_gr(), "global") +
    track_bar(make_scored_gr(), "local", highlight.ranges = local_hl)
  tp <- build_tracks(tg)
  expect_equal(hl_rect_xmins(tp$Plots[[1]][[1]]), 200)
  expect_equal(hl_rect_xmins(tp$Plots[[2]][[1]]), 700)
})

test_that("a track can carry highlights when there is no global", {
  local_hl <- GRanges("chr1", IRanges(700, 900))
  GenomeInfoDb::seqlengths(local_hl) <- c(chr1 = 1000)
  tg <- trackvizir(make_ranges()) +
    track_bar(make_scored_gr(), "plain") +
    track_bar(make_scored_gr(), "marked", highlight.ranges = local_hl)
  tp <- build_tracks(tg)
  expect_length(hl_rect_xmins(tp$Plots[[1]][[1]]), 0L)
  expect_equal(hl_rect_xmins(tp$Plots[[2]][[1]]), 700)
})
