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

test_that("auto triangle height spans the full window, not just observed data", {
  gi <- make_contacts_gi()  # tallest contact reaches v ~ 400 in a 1-1000 window
  p <- build_one(track_hic(gi), make_ranges())
  # The y upper limit is half the window width (the pyramid apex), independent
  # of the tallest observed contact, so the triangle's tip is always shown.
  expect_equal(ggplot2::layer_scales(p)$y$get_limits()[2], (1000 - 1) / 2)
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
