# track_hic: contact-triangle rendering, distance cap, log transform.

skip_if_not_installed("InteractionSet")

make_contacts_gi <- function() {
  # Equal-width 100-bp bins along chr1; a handful of contacts between them.
  bins <- GRanges("chr1", IRanges(start = seq(1, 901, by = 100), width = 100))
  GenomeInfoDb::seqlengths(bins) <- c(chr1 = 1000)
  i <- c(1L, 2L, 3L, 5L, 1L)
  j <- c(1L, 3L, 4L, 6L, 9L)
  gi <- InteractionSet::GInteractions(bins[i], bins[j])
  gi$count <- c(50, 30, 10, 8, 2)
  gi
}

hic_poly_data <- function(p) {
  ggplot2::layer_data(p, 1L)
}

# Raw vertex frame (pre colour-scale), where `fill` is the numeric contact
# value rather than the mapped hex colour layer_data() would return.
hic_raw_data <- function(p) p$data

test_that("track_hic builds a polygon per contact with 4 vertices each", {
  gi <- make_contacts_gi()
  p <- build_one(track_hic(gi), make_ranges())
  expect_s3_class(p, "ggplot")
  d <- hic_poly_data(p)
  # Five contacts, four vertices each.
  expect_equal(length(unique(d$group)), 5L)
  per <- table(d$group)
  expect_true(all(per == 4L))
})

test_that("hic.max.dist drops distant contacts", {
  gi <- make_contacts_gi()
  # Contact 1-9 spans ~800 bp between midpoints; cap below that.
  p <- build_one(track_hic(gi, hic.max.dist = 300), make_ranges())
  d <- hic_poly_data(p)
  expect_equal(length(unique(d$group)), 4L)
})

test_that("contacts outside the window are dropped", {
  gi <- make_contacts_gi()
  win <- GRanges("chr1", IRanges(1, 250))
  GenomeInfoDb::seqlengths(win) <- c(chr1 = 1000)
  p <- build_one(track_hic(gi), win)
  d <- hic_poly_data(p)
  # Two contacts have both anchors overlapping 1-250: the self-contact in
  # bin 1 (1-100) and the bin 2 (101-200) to bin 3 (201-300) contact.
  expect_equal(length(unique(d$group)), 2L)
})

test_that("hic.trans = 'log10' transforms the fill values", {
  gi <- make_contacts_gi()
  lin <- hic_raw_data(build_one(track_hic(gi), make_ranges()))
  log <- hic_raw_data(build_one(
    track_hic(gi, hic.trans = "log10", hic.trans.pseudo = 1), make_ranges()))
  # The raw count 50 -> log10(51); compare the largest fill in each.
  expect_equal(max(log$fill), log10(50 + 1), tolerance = 1e-6)
  expect_equal(max(lin$fill), 50)
  expect_false(isTRUE(all.equal(max(lin$fill), max(log$fill))))
})

test_that("non-GInteractions data raises an informative error", {
  tg <- trackvizir(make_ranges()) + track_hic(make_scored_gr())
  expect_error(build_tracks(tg), "track_hic")
})

test_that("empty overlap returns an empty placeholder panel", {
  gi <- make_contacts_gi()
  win <- GRanges("chr2", IRanges(1, 100))
  GenomeInfoDb::seqlengths(win) <- c(chr2 = 1000)
  p <- suppressWarnings(build_one(track_hic(gi), win))
  expect_s3_class(p, "ggplot")
  expect_length(p$layers, 0L)
})

test_that("missing score.col column raises at build", {
  gi <- make_contacts_gi()
  tg <- trackvizir(make_ranges()) + track_hic(gi, score.col = "nope")
  expect_error(build_tracks(tg), "score.col")
})

test_that("hic.colour.na fills empty matrix cells beneath the contacts", {
  gi <- make_contacts_gi()
  p <- build_one(track_hic(gi, hic.colour.na = "grey85"), make_ranges())
  # Two layers now: the empty-cell fill first (underneath), contacts on top.
  expect_length(p$layers, 2L)
  na <- hic_poly_data(p)                  # layer 1 = empty cells
  contacts <- ggplot2::layer_data(p, 2L)  # layer 2 = recorded contacts
  # 10 equal bins over the window give the full 55-cell triangle (up to the
  # apex); 5 carry a contact, leaving 50 empty cells. Contacts stay at 5.
  expect_equal(length(unique(na$group)), 50L)
  expect_equal(length(unique(contacts$group)), 5L)
  # The fill layer uses the literal colour, off the contact colour scale.
  expect_identical(p$layers[[1]]$aes_params$fill, "grey85")
  # The base data is still the contact frame (5 contacts x 4 vertices).
  expect_equal(nrow(p$data), 20L)
})

test_that("hic.colour.na is opt-in: NULL leaves a single contact layer", {
  gi <- make_contacts_gi()
  p <- build_one(track_hic(gi), make_ranges())
  expect_length(p$layers, 1L)
})

test_that("auto triangle height spans the max possible contact, not observed", {
  gi <- make_contacts_gi()  # 10 bins (mids 50.5..950.5); farthest contact v=400
  p <- build_one(track_hic(gi), make_ranges())
  # The y top is the largest distance two window-overlapping bins can span,
  # (950.5 - 50.5) / 2 = 450 (a first-to-last-bin contact), which is beyond the
  # tallest observed contact (400) so the triangle's tip is always shown.
  expect_equal(ggplot2::layer_scales(p)$y$get_limits()[2], 450)
})

test_that(".hic_grid_mids spans the window-overlapping bins, edge bins included", {
  # Width-100 bins at mids 50.5, 150.5, ...; window [80, 800] cuts bins
  # mid-body. The bin at 50.5 (spanning 0.5-100.5) overlaps despite its midpoint
  # being left of the window start; a bin fully past the window is excluded.
  mids <- .hic_grid_mids(50.5, 100, 80, 800)
  expect_true(50.5 %in% mids)
  expect_true(750.5 %in% mids)
  expect_false(850.5 %in% mids)
})

test_that("the empty-cell fill covers bins that only partly overlap the window", {
  # Regression: a long contact using a partial edge bin (midpoint outside the
  # window) used to sit outside the filled triangle. The lattice must now reach
  # that bin, so grey cells extend left of the window start.
  bins <- GRanges("chr1", IRanges(seq(1, 901, by = 100), width = 100))
  GenomeInfoDb::seqlengths(bins) <- c(chr1 = 1000)
  gi <- InteractionSet::GInteractions(bins[c(1L, 4L)], bins[c(8L, 8L)])
  gi$count <- c(9, 3)
  win <- GRanges("chr1", IRanges(80, 800))
  GenomeInfoDb::seqlengths(win) <- c(chr1 = 1000)
  na <- hic_poly_data(build_one(track_hic(gi, hic.colour.na = "grey85"), win))
  expect_lt(min(na$x), 80)
})

test_that("hic.colour.na renders edge half-diamonds centred outside the window", {
  # A cell straddling the window edge (centre just outside, diamond overlapping)
  # is kept and clipped to a half-square, so the triangle's corners are complete.
  bins <- GRanges("chr1", IRanges(seq(1, 901, by = 100), width = 100))
  GenomeInfoDb::seqlengths(bins) <- c(chr1 = 1000)
  gi <- InteractionSet::GInteractions(bins[c(2L, 4L)], bins[c(5L, 7L)])
  gi$count <- c(3, 2)
  win <- GRanges("chr1", IRanges(80, 800))   # cuts the end bins mid-body
  GenomeInfoDb::seqlengths(win) <- c(chr1 = 1000)
  na <- hic_poly_data(build_one(track_hic(gi, hic.colour.na = "grey85"), win))
  # A cell's centre is the mean of its four x vertices; at least one now sits
  # left of win1 (the bin centred at 50.5, whose midpoint is outside the window).
  expect_lt(min(tapply(na$x, na$group, mean)), 80)
})

test_that("hic.colour.na honours hic.max.dist (shorter triangle, fewer cells)", {
  gi <- make_contacts_gi()
  n_full <- length(unique(hic_poly_data(
    build_one(track_hic(gi, hic.colour.na = "grey85"), make_ranges()))$group))
  n_capped <- length(unique(hic_poly_data(
    build_one(track_hic(gi, hic.colour.na = "grey85", hic.max.dist = 300),
      make_ranges()))$group))
  expect_lt(n_capped, n_full)
})

test_that("hic.colour.na skips non-uniform bins with a message", {
  bins <- GRanges("chr1", IRanges(c(1, 101, 401), width = c(100, 300, 100)))
  GenomeInfoDb::seqlengths(bins) <- c(chr1 = 1000)
  gi <- InteractionSet::GInteractions(bins[c(1L, 1L, 2L)], bins[c(1L, 2L, 3L)])
  gi$count <- c(5, 3, 2)
  expect_message(
    build_one(track_hic(gi, hic.colour.na = "grey85"), make_ranges()),
    "uniform bin widths")
})

test_that("hic.colour.na fills a large lattice (no cap) and auto-rasterises", {
  skip_if_not_installed("png")
  bins <- GRanges("chr1", IRanges(seq(1, 24901, by = 100), width = 100))
  GenomeInfoDb::seqlengths(bins) <- c(chr1 = 25000)
  gi <- InteractionSet::GInteractions(bins[c(1L, 50L, 120L)],
    bins[c(40L, 90L, 200L)])
  gi$count <- c(5, 3, 2)
  win <- GRanges("chr1", IRanges(1, 25000))
  GenomeInfoDb::seqlengths(win) <- c(chr1 = 25000)
  # ~250 bins -> tens of thousands of cells; the old hard cap skipped this.
  praw <- build_one(track_hic(gi, hic.colour.na = "grey90", rasterize = FALSE),
    win)
  expect_gt(length(unique(hic_poly_data(praw)$group)), 6000L)
  # The default (rasterize = NULL) auto-rasterises a fill this large, swapping
  # each layer's draw_panel for the raster proxy.
  pdef <- build_one(track_hic(gi, hic.colour.na = "grey90"), win)
  expect_false(identical(body(praw$layers[[1]]$geom$draw_panel),
                         body(pdef$layers[[1]]$geom$draw_panel)))
})
