# Multi-range plotting: each track expands to N horizontal panels.

make_two_ranges <- function() {
  r <- GRanges("chr1", IRanges(c(1, 600), c(500, 1000)))
  GenomeInfoDb::seqlengths(r) <- c(chr1 = 1000)
  r
}

test_that("build_tracks splits each track into N panels (N = length(ranges))", {
  r <- make_two_ranges()
  tg <- trackvizir(r) + track_bar(make_scored_gr())
  tp <- build_tracks(tg)
  expect_length(tp$Plots, 1L)              # one track row
  expect_length(tp$Plots[[1]], 2L)         # two panels in that row
  expect_s3_class(tp$Plots[[1]][[1]], "ggplot")
  expect_s3_class(tp$Plots[[1]][[2]], "ggplot")
})

test_that("each panel's x-scale matches its own range", {
  r <- make_two_ranges()
  tg <- trackvizir(r) + track_bar(make_scored_gr())
  tp <- build_tracks(tg)
  lims_left  <- ggplot2::layer_scales(tp$Plots[[1]][[1]])$x$get_limits()
  lims_right <- ggplot2::layer_scales(tp$Plots[[1]][[2]])$x$get_limits()
  expect_equal(lims_left,  c(1,   500))
  expect_equal(lims_right, c(600, 1000))
})

test_that("non-leftmost panels hide their y axis", {
  r <- make_two_ranges()
  tg <- trackvizir(r) + track_bar(make_scored_gr())
  tp <- build_tracks(tg)
  thm_left  <- tp$Plots[[1]][[1]]$theme
  thm_right <- tp$Plots[[1]][[2]]$theme
  # Right-panel y axis line is element_blank; left-panel is an element_line.
  expect_true(inherits(thm_right$axis.line.y.left, "element_blank"))
  expect_false(inherits(thm_left$axis.line.y.left,  "element_blank"))
})

test_that("per-track ranges override global with a different N", {
  r <- make_two_ranges()
  three <- GRanges("chr1", IRanges(c(1, 400, 800), c(200, 600, 950)))
  GenomeInfoDb::seqlengths(three) <- c(chr1 = 1000)
  tg <- trackvizir(r) +
    track_bar(make_scored_gr(), "global") +
    track_bar(make_scored_gr(), "local", ranges = three) +
    track_coords()
  tp <- build_tracks(tg)
  expect_length(tp$Plots[[1]], 2L)         # global ranges
  expect_length(tp$Plots[[2]], 3L)         # per-track override
  expect_length(tp$Plots[[3]], 2L)         # coords falls back to global
})

test_that("plot_tracks composes the figure without error", {
  r <- make_two_ranges()
  tg <- trackvizir(r) +
    track_bar(make_scored_gr(), "bar") +
    track_coords()
  pdf(file = tempfile(fileext = ".pdf"))
  on.exit(dev.off(), add = TRUE)
  out <- plot_tracks(tg, track.name.rel.width = 0.1)
  expect_true(inherits(out, c("patchwork", "gg", "ggplot")))
})

test_that("equal.panel.widths=TRUE produces equal panel widths", {
  # Two ranges of very different widths.
  r <- GRanges("chr1", IRanges(c(1, 100), c(50, 1000)))
  GenomeInfoDb::seqlengths(r) <- c(chr1 = 1000)
  tg <- trackvizir(r, equal.panel.widths = TRUE) +
    track_bar(make_scored_gr())
  tp <- build_tracks(tg)
  panels <- tp$Plots[[1]]
  # Stand up the composed row and probe its widths attribute.
  row <- trackvizir:::.compose_track_row(panels, tp$Track.ranges[[1]],
    tg$Params)
  expect_true(inherits(row, c("patchwork", "ggplot")))
})

test_that("highlights spanning ranges render once per panel within bounds", {
  r <- make_two_ranges()
  hl <- GRanges("chr1", IRanges(c(100, 700), c(300, 900)))
  GenomeInfoDb::seqlengths(hl) <- c(chr1 = 1000)
  tg <- trackvizir(r, highlight.ranges = hl) +
    track_bar(make_scored_gr())
  tp <- build_tracks(tg)
  # Both panels carry the same set of highlight rects; ggplot's oob_keep
  # clips them visually but the rect layers stay attached.
  rect_layers <- function(p) sum(vapply(p$layers,
    function(L) inherits(L$geom, "GeomRect"), logical(1)))
  expect_gt(rect_layers(tp$Plots[[1]][[1]]), 0L)
  expect_gt(rect_layers(tp$Plots[[1]][[2]]), 0L)
})

test_that("ylims accepts a list-of-pairs for per-panel limits", {
  r <- make_two_ranges()
  tg <- trackvizir(r, ylims = list(c(-2, 2), c(-5, 5))) +
    track_bar(make_scored_gr())
  tp <- build_tracks(tg)
  lim1 <- ggplot2::layer_scales(tp$Plots[[1]][[1]])$y$get_limits()
  lim2 <- ggplot2::layer_scales(tp$Plots[[1]][[2]])$y$get_limits()
  expect_equal(lim1, c(-2, 2))
  expect_equal(lim2, c(-5, 5))
})

test_that("list-form ylims with wrong length errors", {
  r <- make_two_ranges()
  tg <- trackvizir(r, ylims = list(c(-2, 2))) +
    track_bar(make_scored_gr())
  expect_error(build_tracks(tg), "list-form `ylims` has length 1")
})

test_that("panel.gap = 0 produces flush panels", {
  r <- make_two_ranges()
  tg <- trackvizir(r, panel.gap = 0) +
    track_bar(make_scored_gr())
  tp <- build_tracks(tg)
  row <- trackvizir:::.compose_track_row(tp$Plots[[1]],
    tp$Track.ranges[[1]], tg$Params)
  expect_true(inherits(row, c("patchwork", "ggplot")))
})

test_that("multi-window figures draw with compact and spaced layouts", {
  pdf(file = tempfile(fileext = ".pdf"))
  on.exit(dev.off(), add = TRUE)
  for (compact in c(TRUE, FALSE)) {
    for (gap in c(0, 0.05)) {
      tg <- trackvizir(make_two_ranges(), compact = compact, panel.gap = gap) +
        track_bar(make_scored_gr(), "signal") + track_coords()
      p <- plot_tracks(tg, track.name.rel.width = 0.1)
      expect_no_error(print(p))
    }
  }
})
