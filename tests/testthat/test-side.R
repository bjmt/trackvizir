# Per-track summary column (side.plot / side.data).

side_gr <- function(mean = 0) {
  gr <- GRanges("chr1", IRanges(seq(1, 9901, 100), width = 100))
  gr$score <- stats::rnorm(length(gr), mean)
  GenomeInfoDb::seqlengths(gr) <- c(chr1 = 10000)
  gr
}

# Minimal single-gene TxDb for a non-signal anno track.
side_txdb <- function() {
  skip_if_not_installed("txdbmaker")
  feat <- GRanges("chr1",
    IRanges(c(1000, 1000, 1000), c(4000, 4000, 4000)),
    strand = "+", type = c("gene", "mRNA", "exon"), ID = c("g1", "t1", "e1"))
  feat$Parent <- IRanges::CharacterList(character(0), "g1", "t1")
  GenomeInfoDb::seqlengths(feat) <- c(chr1 = 10000)
  suppressWarnings(txdbmaker::makeTxDbFromGRanges(feat))
}

side_of <- function(g) build_tracks(g)$Side

geom_of <- function(cell) {
  if (is.null(cell)) return(NA_character_)
  gs <- vapply(cell$layers, function(l) class(l$geom)[1], character(1))
  hit <- gs[gs %in% c("GeomViolin", "GeomBoxplot", "GeomBar")]
  if (length(hit)) unname(hit[1]) else NA_character_
}

xrange_of <- function(cell)
  ggplot2::ggplot_build(cell)$layout$panel_params[[1]]$x.range

test_that("signal tracks get a side cell, the anno track stays blank", {
  s <- side_of(trackvizir("chr1:1-10000", side.plot = "violin") +
    track_line(side_gr(0)) + track_area(side_gr(5)) +
    track_anno(side_txdb()))
  expect_length(s, 3L)
  expect_equal(geom_of(s[[1]]), "GeomViolin")
  expect_equal(geom_of(s[[2]]), "GeomViolin")
  expect_null(s[[3]])                       # anno track: no signal, blank
})

test_that("side cells share one value axis", {
  s <- side_of(trackvizir("chr1:1-10000", side.plot = "violin") +
    track_line(side_gr(0)) + track_area(side_gr(5)))
  expect_equal(xrange_of(s[[1]]), xrange_of(s[[2]]))
})

test_that("side.plot is overridable per track", {
  s <- side_of(trackvizir("chr1:1-10000", side.plot = "violin") +
    track_line(side_gr(0), side.plot = "none") +
    track_area(side_gr(0), side.plot = "boxplot") +
    track_line(side_gr(0)))
  expect_null(s[[1]])                        # opted out
  expect_equal(geom_of(s[[2]]), "GeomBoxplot")
  expect_equal(geom_of(s[[3]]), "GeomViolin")
})

test_that("histogram side type renders a bar geom", {
  s <- side_of(trackvizir("chr1:1-10000", side.plot = "histogram") +
    track_line(side_gr(0)))
  expect_equal(geom_of(s[[1]]), "GeomBar")
})

test_that("user-supplied side.data drives the values and works on any track", {
  # Custom values on a signal track set the shared axis to their range.
  s <- side_of(trackvizir("chr1:1-10000", side.plot = "violin") +
    track_line(side_gr(0), side.data = seq(0, 100, length.out = 50)))
  xr <- xrange_of(s[[1]])
  expect_lte(xr[1], 0)
  expect_gte(xr[2], 99)

  # side.data gives even a coord track (no signal) a cell.
  s2 <- side_of(trackvizir("chr1:1-10000", side.plot = "violin") +
    track_coords(side.data = stats::rnorm(200)) +
    track_line(side_gr(0)))
  expect_equal(geom_of(s2[[1]]), "GeomViolin")
})

test_that("no side column unless side.plot is set", {
  s <- side_of(trackvizir("chr1:1-10000") + track_line(side_gr(0)))
  expect_null(s)
})

test_that("non-signal tracks without side.data stay blank", {
  s <- side_of(trackvizir("chr1:1-10000", side.plot = "violin") +
    track_coords() + vspace() + track_line(side_gr(0)))
  expect_null(s[[1]])     # coords
  expect_null(s[[2]])     # vspace
  expect_equal(geom_of(s[[3]]), "GeomViolin")
})

# TRUE when a cell still renders its x-axis text (i.e. did not hide it).
.cell_shows_x_axis <- function(cell) {
  if (is.null(cell)) return(FALSE)
  !inherits(cell$theme$axis.text.x, "element_blank")
}

xr_of <- function(cell) ggplot2::ggplot_build(cell)$layout$panel_params[[1]]$x.range
yr_of <- function(cell) ggplot2::ggplot_build(cell)$layout$panel_params[[1]]$y.range

test_that("side.flip puts the value on the vertical axis", {
  s <- side_of(trackvizir("chr1:1-10000", side.plot = "violin",
    side.flip = TRUE) + track_line(side_gr(0)))
  # vertical: the value spread is on y, the narrow category band on x.
  expect_gt(diff(yr_of(s[[1]])), diff(xr_of(s[[1]])))
})

test_that("side.scale = 'track' matches each cell to its track's y-axis", {
  tp <- build_tracks(trackvizir("chr1:1-10000", side.plot = "violin",
    side.flip = TRUE, side.scale = "track") +
    track_line(side_gr(0)) + track_area(side_gr(6)))
  track_yr <- function(i)
    ggplot2::ggplot_build(tp$Plots[[i]][[1]])$layout$panel_params[[1]]$y.range
  expect_equal(yr_of(tp$Side[[1]]), track_yr(1))
  expect_equal(yr_of(tp$Side[[2]]), track_yr(2))
  expect_false(isTRUE(all.equal(yr_of(tp$Side[[1]]), yr_of(tp$Side[[2]]))))
})

test_that("side.scale = 'own' lets each cell scale to its own values", {
  s <- side_of(trackvizir("chr1:1-10000", side.plot = "violin",
    side.flip = TRUE, side.scale = "own") +
    track_line(side_gr(0)) + track_area(side_gr(6)))
  expect_false(isTRUE(all.equal(yr_of(s[[1]]), yr_of(s[[2]]))))
})

test_that("horizontal cells keep full panels and side_axis() carries the axis", {
  tp <- build_tracks(trackvizir("chr1:1-10000", side.plot = "violin") +
    track_line(side_gr(0)) + track_area(side_gr(5)) + side_axis())
  expect_length(tp$Side, 3L)
  # The two distribution cells hide their x axis (so they stay centred); the
  # side_axis row shows it and shares the pooled scale.
  expect_false(.cell_shows_x_axis(tp$Side[[1]]))
  expect_false(.cell_shows_x_axis(tp$Side[[2]]))
  expect_true(.cell_shows_x_axis(tp$Side[[3]]))
  expect_equal(xr_of(tp$Side[[3]]), xr_of(tp$Side[[1]]))
  expect_null(tp$Plots[[3]][[1]])                # side_axis has no main panel
})

test_that("side_axis() is a placeable element and shows nothing without side plots", {
  expect_s3_class(side_axis(), "trackvizir.trackData")
  tp <- build_tracks(trackvizir("chr1:1-10000") +
    track_line(side_gr(0)) + side_axis())
  expect_null(tp$Side)                            # no side plots -> no column
})

test_that("an invalid side.plot or side.scale is rejected", {
  expect_error(trackvizir("chr1:1-10000", side.plot = "swarm"), "side.plot")
  expect_error(trackvizir("chr1:1-10000", side.scale = "nope"), "side.scale")
})

test_that("plot_tracks composes a figure with a side column", {
  tp <- build_tracks(trackvizir("chr1:1-10000", side.plot = "violin") +
    track_line(side_gr(0)))
  expect_s3_class(plot_tracks(tp, track.name.rel.width = 0.2), "patchwork")
})
