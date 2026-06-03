#' Add a track to a track group
#'
#' @param x A `trackvizir.trackGroup`.
#' @param y A `trackvizir.trackData` produced by `track_*()` or [vspace()].
#' @return A `trackvizir.trackGroup` with `y` appended.
#' @method + trackvizir.trackGroup
#' @examples
#' data(tv_example)
#' tg <- trackvizir(tv_example$window)
#' tg + track_area(tv_example$gr)
#' @export
"+.trackvizir.trackGroup" <- function(x, y) {
  if (!is(y, "trackvizir.trackData"))
    stop("Expected a trackvizir.trackData or trackvizir.vspace object",
      call. = FALSE)
  x$Tracks <- structure(c(x$Tracks, list(y)),
    class = "trackvizir.trackDataList")
  structure(x, class = "trackvizir.trackGroup")
}

#' Remove tracks from a track group by index
#'
#' @param x A `trackvizir.trackGroup`.
#' @param y Integer index or vector of indices to drop.
#' @return A `trackvizir.trackGroup` with the indicated tracks removed.
#' @method - trackvizir.trackGroup
#' @examples
#' data(tv_example)
#' tg <- trackvizir(tv_example$window) +
#'   track_area(tv_example$gr) +
#'   track_line(tv_example$gr2)
#' tg - 1
#' @export
"-.trackvizir.trackGroup" <- function(x, y) {
  y <- as.integer(y)
  if (anyNA(y)) stop("NA values cannot be used", call. = FALSE)
  x$Tracks <- structure(x$Tracks[-y], class = "trackvizir.trackDataList")
  x
}

#' @method + trackvizir.trackGroupPlot
#' @export
"+.trackvizir.trackGroupPlot" <- function(x, y) {
  stop("Tracks cannot be added to trackvizir.trackGroupPlot objects",
    call. = FALSE)
}

#' @method - trackvizir.trackGroupPlot
#' @export
"-.trackvizir.trackGroupPlot" <- function(x, y) {
  stop("Tracks cannot be removed from trackvizir.trackGroupPlot objects",
    call. = FALSE)
}

#' @method $ trackvizir.argList
#' @export
"$.trackvizir.argList" <- function(x, y) {
  # Track-specific params (e.g. point.size, scalebar.unit) are allowed: they
  # flow through prep_track without being checked against DEFAULT_ARGS.
  x[[y]]
}

#' @export
print.trackvizir.trackGroup <- function(x, ...) {
  cat("[A trackvizir.trackGroup object]\n")
  cat("$Ranges\n")
  if (is.null(x$Ranges)) {
    cat("NULL\n")
  } else {
    rngs <- as.data.frame(x$Ranges)[, c("seqnames", "start", "end")]
    if (!nrow(rngs)) {
      cat("NULL\n")
    } else {
      for (i in seq_len(nrow(rngs))) {
        cat(as.character(rngs$seqnames[i]), ":",
          rngs$start[i], "..", rngs$end[i], "\n",  sep = "")
        if (i > 10) {
          cat("<...>\n")
          break
        }
      }
    }
  }
  cat("$Params\n")
  if (!length(x$Params)) {
    cat("NULL\n")
  } else {
    cat("<...>\n")
  }
  cat("$Tracks\n")
  print(x$Tracks, printHeader = FALSE)
  cat("\nTo build a trackvizir.trackGroupPlot object, ",
    "run build_tracks(thisobject).\n", sep = "")
  cat("To plot the tracks, run plot_tracks(thisobject).\n")
  cat("To save the tracks as an image, run save_tracks(thisobject).\n")
  invisible(x)
}

#' @export
print.trackvizir.trackData <- function(x, ...) {
  cat("[A trackvizir.trackData object]\n")
  cat("$Track.type\n")
  cat(x$Track.type, "\n", sep = "")
  cat("$Ranges\n")
  if (is.null(x$Ranges)) {
    cat("NULL\n")
  } else {
    rngs <- as.data.frame(x$Ranges)[, c("seqnames", "start", "end")]
    if (!nrow(rngs)) {
      cat("NULL\n")
    } else {
      if (nrow(rngs) > 10) {
        print(rngs[seq_len(10), ])
        cat("<...>\n")
      } else {
        print(rngs)
      }
    }
  }
  cat("$Params\n")
  if (!length(x$Params)) {
    cat("  NULL\n")
  } else {
    cat("<...>\n")
  }
  cat("$Data\n")
  if (is.null(x$Data)) {
    cat("NULL\n")
  } else {
    cat("<", class(x$Data)[1], ">\n", sep = "")
  }
  invisible(x)
}

#' @export
print.trackvizir.trackDataList <- function(x, printHeader = TRUE, ...) {
  if (printHeader) cat("[A trackvizir.trackDataList object]\n")
  if (!length(x) || is.null(x)) {
    cat("<none>")
  } else {
    cats <- vapply(seq_along(x), function(i) {
      el <- x[[i]]
      if (is(el, "trackvizir.vspace")) {
        paste0("[[", i, "]] <trackvizir.vspace: ", el$Params$rel.size, ">")
      } else {
        paste0("[[", i, "]] <trackvizir.trackData: ", el$Track.type, ">")
      }
    }, character(1))
    cat(cats, sep = "\n")
  }
  invisible(x)
}

#' @export
print.trackvizir.trackGroupPlot <- function(x, ...) {
  cat("[A trackvizir.trackGroupPlot object]\n")
  cat("$Plots\n")
  if (is.null(x$Plots)) {
    cat("NULL\n")
  } else {
    for (i in seq_along(x$Plots)) {
      panels <- x$Plots[[i]]
      if (is.null(panels)) {
        cat("[[", i, "]] NULL\n", sep = "")
      } else if (is.list(panels) && !inherits(panels, "ggplot")) {
        # Multi-panel track row: panels is a list of ggplots.
        npanels <- length(panels)
        cat("[[", i, "]] <", npanels, " panel(s)>\n", sep = "")
      } else {
        cat("[[", i, "]] <ggplot>\n", sep = "")
      }
      if (i > 10) {
        cat("<...>\n")
        break
      }
    }
  }
  cat("$Heights\n")
  if (is.null(x$Heights)) {
    cat("NULL\n")
  } else if (length(x$Heights)) {
    h <- x$Heights
    if (length(h) > 10) {
      h <- c(as.character(h[seq_len(10)]), "...")
    }
    cat(paste0(h, collapse = ", "), "\n", sep = "")
  }
  cat("$Track.names\n")
  if (is.null(x$Track.names)) {
    cat("NULL\n")
  } else {
    for (i in seq_along(x$Track.names)) {
      if (is.null(x$Track.names[[i]])) {
        cat("[[", i, "]] NULL\n", sep = "")
      } else {
        cat("[[", i, "]] <", as.character(x$Track.names[[i]]), ">\n", sep = "")
      }
      if (i > 10) {
        cat("<...>\n")
        break
      }
    }
  }
  cat("$Highlights\n")
  if (is.null(x$Highlights)) {
    cat("NULL\n")
  } else if (length(x$Highlights)) {
    cat("<ggplot>\n")
  }
  cat("$Side\n")
  if (is.null(x$Side)) {
    cat("NULL\n")
  } else {
    nside <- sum(!vapply(x$Side, is.null, logical(1)))
    cat("<", nside, " cell(s)>\n", sep = "")
  }
  cat("\nTo plot the tracks, run plot_tracks(thisobject).\n")
  cat("To save the tracks as an image, run save_tracks(thisobject).\n")
  invisible(x)
}
