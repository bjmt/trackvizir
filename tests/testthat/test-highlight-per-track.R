# Per-track highlight.ranges override: a track that passes its own
# highlight.ranges should shade a different region than the global.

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
