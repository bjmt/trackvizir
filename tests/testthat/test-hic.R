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
