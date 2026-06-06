# The dedicated option families of track_hic / track_anno / track_loop /
# track_pileup are exposed as named formals (so they show in args() and on each
# help page). Their NULL defaults must not shadow the trackvizir() globals: an
# unset formal drops through to the global, an explicit one overrides.

.formals_contacts_gi <- function() {
  skip_if_not_installed("InteractionSet")
  bins <- GRanges("chr1", IRanges(seq(1, 901, by = 100), width = 100))
  GenomeInfoDb::seqlengths(bins) <- c(chr1 = 1000)
  gi <- InteractionSet::GInteractions(bins[c(1L, 2L, 3L)], bins[c(1L, 3L, 4L)])
  gi$count <- c(50, 30, 10)
  gi
}

.formals_loops <- function() {
  loops <- GRanges("chr1", IRanges(c(100, 400), c(300, 800)))
  GenomeInfoDb::seqlengths(loops) <- c(chr1 = 1000)
  loops
}

test_that("dedicated families are exposed as named formals on their tracks", {
  expect_true(all(c("hic.colour.low", "hic.trans", "hic.max.dist",
    "hic.colour.na") %in% names(formals(track_hic))))
  expect_true(all(c("loop.anchor", "loop.colour", "loop.height", "loop.n") %in%
    names(formals(track_loop))))
  expect_true(all(c("anno.by", "anno.text.size", "anno.arrow.spacing") %in%
    names(formals(track_anno))))
  expect_true(all(c("pileup.row.gap", "pileup.max.rows",
    "pileup.downsample.seed") %in% names(formals(track_pileup))))
})

test_that("an unset family formal is dropped; an explicit one is kept", {
  gi <- .formals_contacts_gi()
  expect_false("hic.trans.pseudo" %in% names(track_hic(gi)$Params))
  expect_equal(track_hic(gi, hic.trans.pseudo = 7)$Params$hic.trans.pseudo, 7)

  reads <- make_scored_gr()
  expect_false("pileup.max.rows" %in% names(track_pileup(reads)$Params))
  expect_equal(
    track_pileup(reads, pileup.max.rows = 12)$Params$pileup.max.rows, 12)

  loops <- .formals_loops()
  expect_false("loop.height" %in% names(track_loop(loops)$Params))
  expect_equal(track_loop(loops, loop.height = 0.5)$Params$loop.height, 0.5)
})

test_that("an unset track formal resolves to the global trackvizir() value", {
  gi <- .formals_contacts_gi()
  global <- trackvizir(make_ranges(), hic.trans.pseudo = 3)$Params
  # Unset on the track -> inherits the global.
  expect_equal(get_params(track_hic(gi)$Params, global)$hic.trans.pseudo, 3)
  # Explicit on the track -> overrides the global.
  expect_equal(
    get_params(track_hic(gi, hic.trans.pseudo = 9)$Params, global)$hic.trans.pseudo,
    9)
})
