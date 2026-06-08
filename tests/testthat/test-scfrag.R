# track_scfrag: one row per barcode, with group ordering / colouring.

scfrag_rect_data <- function(p) ggplot2::layer_data(p, 1L)

ycentres <- function(d) unique(round((d$ymin + d$ymax) / 2, 6))

test_that("track_scfrag draws one row per barcode", {
  p <- build_one(track_scfrag(make_frags_gr()), make_ranges())
  expect_s3_class(p, "ggplot")
  expect_equal(length(ycentres(scfrag_rect_data(p))), 3L)  # c1, c2, c3
})

test_that("track_scfrag colours and labels rows by group", {
  p <- build_one(
    track_scfrag(make_frags_gr(),
      scfrag.groups = list(GrpA = "c1", GrpB = c("c2", "c3"))),
    make_ranges())
  d <- scfrag_rect_data(p)
  expect_equal(length(unique(d$fill)), 2L)        # two group colours
  # fragment rects + two group labels + one separator line
  expect_gte(length(p$layers), 3L)
})

test_that("track_scfrag drops barcodes not named in any group", {
  expect_message(
    build_one(track_scfrag(make_frags_gr(),
      scfrag.groups = list(only = "c1")), make_ranges()),
    "not listed in")
})

test_that("scfrag.max.barcodes caps the rows", {
  expect_message(
    p <- build_one(track_scfrag(make_frags_gr(), scfrag.max.barcodes = 2),
      make_ranges()),
    "barcode\\(s\\) hidden")
  expect_equal(length(ycentres(scfrag_rect_data(p))), 2L)
})

test_that("scfrag.group.colours overrides the palette", {
  p <- build_one(
    track_scfrag(make_frags_gr(),
      scfrag.groups = list(A = "c1", B = c("c2", "c3")),
      scfrag.group.colours = c(A = "#112233", B = "#445566")),
    make_ranges())
  expect_setequal(unique(scfrag_rect_data(p)$fill), c("#112233", "#445566"))
})

test_that("track_scfrag requires a barcode metadata column", {
  gr <- GRanges("chr1", IRanges(c(100, 200), c(150, 250)))
  GenomeInfoDb::seqlengths(gr) <- c(chr1 = 1000)
  tg <- trackvizir(make_ranges()) + track_scfrag(gr)
  expect_error(build_tracks(tg), "barcode")
})

test_that("track_scfrag returns an empty panel when nothing overlaps", {
  win <- GRanges("chr2", IRanges(1, 100))
  GenomeInfoDb::seqlengths(win) <- c(chr2 = 1000)
  p <- suppressWarnings(build_one(track_scfrag(make_frags_gr()), win))
  expect_s3_class(p, "ggplot")
  expect_length(p$layers, 0L)
})

test_that("track_scfrag warns when a barcode is listed in multiple groups", {
  expect_warning(
    build_one(track_scfrag(make_frags_gr(),
      scfrag.groups = list(A = c("c1", "c2"), B = c("c2", "c3"))),
      make_ranges()),
    "more than one group")
})
