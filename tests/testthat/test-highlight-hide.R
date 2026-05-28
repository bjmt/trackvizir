# Confirm that highlight.hide=TRUE suppresses the global highlight layer
# on a single track without affecting others.

count_highlight_rects <- function(p) {
  # Highlight is added via annotate("rect", ...), which produces a
  # GeomRect layer with stat="identity". Find layers whose geom inherits
  # from GeomRect and whose data has the highlight x range columns.
  if (is.null(p) || is.null(p$layers)) return(0L)
  n <- 0L
  for (lay in p$layers) {
    if (inherits(lay$geom, "GeomRect")) {
      d <- tryCatch(lay$data, error = function(e) NULL)
      if (is.data.frame(d) && all(c("xmin", "xmax") %in% names(d)))
        n <- n + nrow(d)
    }
  }
  n
}

test_that("global highlight.ranges layers a rect on each track", {
  hl <- GRanges("chr1", IRanges(200, 400))
  GenomeInfoDb::seqlengths(hl) <- c(chr1 = 1000)
  tg <- trackvizir(make_ranges(), highlight.ranges = hl) +
    track_bar(make_scored_gr(), "a") +
    track_bar(make_scored_gr(), "b")
  tp <- build_tracks(tg)
  expect_gt(count_highlight_rects(tp$Plots[[1]][[1]]), 0L)
  expect_gt(count_highlight_rects(tp$Plots[[2]][[1]]), 0L)
})

test_that("highlight.hide=TRUE on one track suppresses just that track's highlight", {
  hl <- GRanges("chr1", IRanges(200, 400))
  GenomeInfoDb::seqlengths(hl) <- c(chr1 = 1000)
  tg <- trackvizir(make_ranges(), highlight.ranges = hl) +
    track_bar(make_scored_gr(), "shown") +
    track_bar(make_scored_gr(), "hidden", highlight.hide = TRUE)
  tp <- build_tracks(tg)
  expect_gt(count_highlight_rects(tp$Plots[[1]][[1]]), 0L)
  expect_equal(count_highlight_rects(tp$Plots[[2]][[1]]), 0L)
})

test_that("global highlight.hide=TRUE drops every track's highlight", {
  hl <- GRanges("chr1", IRanges(200, 400))
  GenomeInfoDb::seqlengths(hl) <- c(chr1 = 1000)
  tg <- trackvizir(make_ranges(),
      highlight.ranges = hl, highlight.hide = TRUE) +
    track_bar(make_scored_gr())
  tp <- build_tracks(tg)
  expect_equal(count_highlight_rects(tp$Plots[[1]][[1]]), 0L)
})

test_that("highlight.hide validates as logical scalar", {
  expect_error(trackvizir(make_ranges(), highlight.hide = "yes"),
    "must be a single TRUE or FALSE")
})
