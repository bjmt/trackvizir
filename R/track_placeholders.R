# Track types declared in the dispatch registry but not yet implemented.
# Calling the constructor produces a friendly error instead of an empty
# ggplot. Implementations welcome.

#' Placeholder for an unimplemented track type
#'
#' These constructors are reserved for future track types and currently stop
#' with a "not yet implemented" message. They exist so the API surface is
#' visible and the registry stays in sync with what's planned.
#'
#' @param data,track.name,... Ignored.
#' @return Never returns; stops with an informative message.
#' @name track-unimplemented
#' @rdname track-unimplemented
NULL

.stub <- function(name) {
  stop("[", name, "] not yet implemented", call. = FALSE)
}

#' @rdname track-unimplemented
#' @export
track_hic <- function(data, track.name = NULL, ...) .stub("track_hic")

#' @rdname track-unimplemented
#' @export
track_pileup <- function(data, track.name = NULL, ...) .stub("track_pileup")

#' @rdname track-unimplemented
#' @export
track_sashimi <- function(data, track.name = NULL, ...) .stub("track_sashimi")

# Internal build_ stubs so the registry resolves cleanly. These should never
# be hit because the constructors stop() first.
build_hic      <- function(data, ranges, params) .stub("build_hic")
build_pileup   <- function(data, ranges, params) .stub("build_pileup")
build_sashimi  <- function(data, ranges, params) .stub("build_sashimi")
