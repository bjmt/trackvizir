# Contained (inward) outside y tick labels.

y_label_grobs <- function(p) {
  if (is.null(p) || is.null(p$layers)) return(character(0))
  nm <- vapply(p$layers, function(L) {
    if (inherits(L$geom, "GeomCustomAnn")) L$geom_params$grob$name %||% ""
    else ""
  }, character(1))
  nm[grepl("^trackvizir\\.ylabel\\.", nm)]
}

bar_panel <- function(...) {
  r <- GRanges("chr1", IRanges(1, 1000))
  GenomeInfoDb::seqlengths(r) <- c(chr1 = 1000)
  st <- seq(1, 991, by = 10)
  gr <- GRanges("chr1", IRanges(st, st + 9), score = sin(st / 120))
  GenomeInfoDb::seqlengths(gr) <- c(chr1 = 1000)
  tp <- build_tracks(trackvizir(r, ...) + track_bar(gr, "bar", ylims = c(-2, 2)))
  tp$Plots[[1]][[1]]
}

test_that("inward is the default and draws the two contained label grobs", {
  p <- bar_panel()
  expect_setequal(y_label_grobs(p),
    c("trackvizir.ylabel.top", "trackvizir.ylabel.bottom"))
  # the real axis text is kept (for width) but rendered invisible
  expect_true(is.na(p$theme$axis.text.y.left$colour))
})

test_that("inward = FALSE restores the standard centred axis labels", {
  p <- bar_panel(y.ticks.labels.outside.inward = FALSE)
  expect_length(y_label_grobs(p), 0L)
})

test_that("hiding the outside labels skips the contained grobs too", {
  p <- bar_panel(y.ticks.labels.outside.hide = TRUE)
  expect_length(y_label_grobs(p), 0L)
})

test_that("y.ticks.labels.outside.inward validates as a logical scalar", {
  r <- GRanges("chr1", IRanges(1, 1000))
  expect_error(trackvizir(r, y.ticks.labels.outside.inward = "yes"),
    "must be a single TRUE or FALSE")
})

tick_len <- function(p) as.numeric(p$theme$axis.ticks.length.y.left)

test_that("y.ticks.lines.inside draws the ticks into the panel", {
  # ggplot draws ticks inward for a negative length, outward (the default) for
  # a positive one.
  expect_gt(tick_len(bar_panel()), 0)                          # default: outward
  expect_lt(tick_len(bar_panel(y.ticks.lines.inside = TRUE)), 0)  # inward
})

test_that("y.ticks.lines.inside validates as a logical scalar", {
  r <- GRanges("chr1", IRanges(1, 1000))
  expect_error(trackvizir(r, y.ticks.lines.inside = "yes"),
    "must be a single TRUE or FALSE")
})

test_that("constant signal tracks draw with matching y breaks and labels", {
  gr <- GRanges("chr1", IRanges(c(100, 300), width = 50),
    strand = "+", score = 2)
  for (hide in c(TRUE, FALSE)) {
    p <- build_one(track_line(gr, y.ticks.labels.outside.hide = hide),
      make_ranges())
    expect_no_error(ggplot2::ggplotGrob(p))
    expect_equal(p$scales$get_scales("y")$breaks, 2)
    expect_length(p$scales$get_scales("y")$labels, 1L)
  }
})
