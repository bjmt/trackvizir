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

#' Draw a track group (or built plot) when it is printed
#'
#' Printing a `trackvizir.trackGroup` builds it and draws the figure, and
#' printing a `trackvizir.trackGroupPlot` draws the already-built figure. Because
#' R auto-prints any value returned at the top level, returning a track group
#' without assigning it to a variable renders it, the same way a
#' [ggplot2::ggplot()] object displays itself. Assigning the object to a variable
#' builds nothing until you print it, render it with [plot_tracks()], or
#' pre-build it with [build_tracks()]. This mirrors how `ComplexHeatmap` draws a
#' heatmap on print but stays inert once it is captured in a variable. For a
#' textual overview of the object's structure without drawing anything, use
#' [summary()].
#'
#' @param x A `trackvizir.trackGroup` or `trackvizir.trackGroupPlot`.
#' @param ... Further arguments passed on to [plot_tracks()] (for example
#'   `track.name.position` or `track.name.rel.width`).
#' @return `x`, invisibly.
#' @examples
#' data(tv_example)
#' tg <- trackvizir(tv_example$window) +
#'   track_area(tv_example$gr) +
#'   track_coords()
#' tg          # returned, not assigned: builds and draws the figure
#' summary(tg) # textual overview, draws nothing
#' @export
print.trackvizir.trackGroup <- function(x, ...) {
  # A group with no tracks yet has nothing to draw, so fall back to the
  # textual overview rather than erroring out of plot_tracks().
  if (!length(x$Tracks)) return(summary(x))
  print(plot_tracks(x, ...))
  invisible(x)
}

#' Summarise the structure of a track group or built plot
#'
#' Print a textual overview of a `trackvizir.trackGroup` or
#' `trackvizir.trackGroupPlot` without building or drawing the figure. This is
#' what [print()] used to do; printing now renders the plot instead (see
#' [print.trackvizir.trackGroup()]).
#'
#' @param object A `trackvizir.trackGroup` or `trackvizir.trackGroupPlot`.
#' @param ... Ignored.
#' @return `object`, invisibly.
#' @examples
#' data(tv_example)
#' tg <- trackvizir(tv_example$window) + track_area(tv_example$gr)
#' summary(tg)
#' @export
summary.trackvizir.trackGroup <- function(object, ...) {
  x <- object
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
  cat("\nReturn this object without assigning it (or print it) to draw the ",
    "figure.\n", sep = "")
  cat("To build a trackvizir.trackGroupPlot object, ",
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

#' @rdname print.trackvizir.trackGroup
#' @export
print.trackvizir.trackGroupPlot <- function(x, ...) {
  if (!length(x$Plots)) return(summary(x))
  print(plot_tracks(x, ...))
  invisible(x)
}

#' @rdname summary.trackvizir.trackGroup
#' @export
summary.trackvizir.trackGroupPlot <- function(object, ...) {
  x <- object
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
  cat("\nReturn this object without assigning it (or print it) to draw the ",
    "figure.\n", sep = "")
  cat("To plot the tracks, run plot_tracks(thisobject).\n")
  cat("To save the tracks as an image, run save_tracks(thisobject).\n")
  invisible(x)
}
