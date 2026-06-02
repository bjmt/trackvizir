# track.name.inside: render the track name inside the panel instead of
# in a side column.

# Count the inside-name annotation specifically (an annotation_custom whose
# grob is named "trackvizir.trackname"). Other annotation_custom layers exist
# now (e.g. the contained y-axis tick labels), so match on the grob name
# rather than the geom class alone.
count_custom_anns <- function(p) {
  if (is.null(p) || is.null(p$layers)) return(0L)
  sum(vapply(p$layers, function(L) {
    inherits(L$geom, "GeomCustomAnn") &&
      identical(L$geom_params$grob$name, "trackvizir.trackname")
  }, logical(1)))
}

test_that("track.name.inside injects an annotation and drops the side grob", {
  tg <- trackvizir(make_ranges(), track.name.inside = TRUE) +
    track_bar(make_scored_gr(), "inside")
  tp <- build_tracks(tg)
  expect_null(tp$Track.names[[1]])               # no side grob
  expect_equal(count_custom_anns(tp$Plots[[1]][[1]]), 1L)
})

test_that("default (outside) keeps the side grob and no inside annotation", {
  tg <- trackvizir(make_ranges()) +
    track_bar(make_scored_gr(), "outside")
  tp <- build_tracks(tg)
  expect_false(is.null(tp$Track.names[[1]]))
  expect_equal(count_custom_anns(tp$Plots[[1]][[1]]), 0L)
})

test_that("inside-name only renders on the leftmost panel of a multi-range row", {
  r <- GRanges("chr1", IRanges(c(1, 600), c(500, 1000)))
  GenomeInfoDb::seqlengths(r) <- c(chr1 = 1000)
  tg <- trackvizir(r, track.name.inside = TRUE) +
    track_bar(make_scored_gr(), "inside")
  tp <- build_tracks(tg)
  expect_equal(count_custom_anns(tp$Plots[[1]][[1]]), 1L)  # left panel
  expect_equal(count_custom_anns(tp$Plots[[1]][[2]]), 0L)  # right panel
})

test_that("all-inside figure collapses the names column to zero width", {
  w <- trackvizir:::.resolve_name_width("auto",
    names_list = list(NULL, NULL), dev_width = 7, position = "left")
  expect_equal(w, c(0, 1))
})

test_that("track.name.inside validates as logical scalar", {
  expect_error(trackvizir(make_ranges(), track.name.inside = "yes"),
    "must be a single TRUE or FALSE")
})
