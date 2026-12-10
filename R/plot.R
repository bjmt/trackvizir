# Measure a grob's width *under its own graphical parameters*. A track-name
# textGrob carries its fontsize / family in `grob$gp`, but widthDetails() reads
# the current viewport's gpar, not the grob's, so measuring it bare sizes the
# string at the device default rather than at track.name.size. Push a viewport
# carrying the grob's gp first, so the "auto" name-column width reflects the
# label's actual rendered size.
widthDetailsWithGP <- function(grob) {
  if (!is.null(grob$gp)) {
    pushViewport(viewport(gp = grob$gp))
    on.exit(popViewport())
  }
  widthDetails(grob)
}

get_textGrob_width <- function(x) {
  as.numeric(widthDetailsWithGP(x))
}

# Wrap a grob (track-name textGrob) as a patchwork-compatible plot pane.
# NULL grobs become blank spacers so vspace rows occupy height without text.
.wrap_name <- function(g) {
  if (is.null(g)) patchwork::plot_spacer()
  else patchwork::wrap_elements(full = g)
}

# Wrap a track plot; NULL (vspace) -> blank spacer.
.wrap_plot <- function(p) {
  if (is.null(p)) patchwork::plot_spacer()
  else p
}

#' Plot a trackvizir object
#'
#' Render a `trackvizir.trackGroup` (or already-built
#' `trackvizir.trackGroupPlot`) as a stacked, aligned ggplot.
#'
#' When the underlying [trackvizir()] was built with a length-N `ranges`,
#' each track row is composed as N panels side by side. Panel widths
#' default to proportional to genomic width; the global `panel.rel.widths`
#' / `equal.panel.widths` / `panel.gap` parameters override that default.
#' A track that supplies its own per-track `ranges` is rendered
#' independently (note that column boundaries only align across rows whose
#' ranges match).
#'
#' @param x A `trackvizir.trackGroup` or `trackvizir.trackGroupPlot`.
#' @param track.name.rel.width Numeric, or `"auto"` to size by the widest
#'   track-name label. Width of the track-name column relative to the plots.
#' @param track.name.position `"left"` or `"right"`: which side to put the
#'   track names on.
#' @param highlight.on.top Currently always `TRUE`. Highlights are rendered as
#'   per-track rectangle layers spanning each panel's full height; with the
#'   default `highlight.alpha < 1` the data is visible through them.
#' @param side.rel.width Width of the per-track summary column (when
#'   `side.plot` is set) relative to the plots. Only used when a side column is
#'   present.
#'
#' @return A patchwork / ggplot object suitable for printing or saving.
#'
#' @examples
#' data(tv_example)
#' tg <- trackvizir(tv_example$window) +
#'   track_area(tv_example$gr) +
#'   track_coords()
#' plot_tracks(tg)
#'
#' @export
plot_tracks <- function(x, track.name.rel.width = "auto",
  track.name.position = c("left", "right"), highlight.on.top = TRUE,
  side.rel.width = 0.15
) {
  track.name.position <- match.arg(track.name.position)
  if (is(x, "trackvizir.trackGroup")) {
    params <- x$Params
    trackPlots <- build_plot(x)
  } else if (is(x, "trackvizir.trackGroupPlot")) {
    trackPlots <- x
    params <- trackPlots$Params %||% list()
  } else {
    stop("Expected a trackvizir.trackGroup or trackvizir.trackGroupPlot object",
      call. = FALSE)
  }
  if (!length(trackPlots$Plots))
    stop("This trackvizir.trackGroupPlot object does not contain any tracks",
      call. = FALSE)

  rel_widths <- .resolve_name_width(
    track.name.rel.width, trackPlots$Track.names, dev_width = dev_size_in1(),
    position = track.name.position)

  names_col <- patchwork::wrap_plots(
    lapply(trackPlots$Track.names, .wrap_name),
    ncol = 1, heights = trackPlots$Heights)

  rows <- lapply(seq_along(trackPlots$Plots), function(i) {
    .compose_track_row(trackPlots$Plots[[i]], trackPlots$Track.ranges[[i]],
      params)
  })
  plots_col <- patchwork::wrap_plots(rows, ncol = 1,
    heights = trackPlots$Heights)

  cols <- if (track.name.position == "left")
    list(names_col, plots_col)
  else
    list(plots_col, names_col)
  widths <- rel_widths

  # Optional per-track summary column, always the rightmost column. Its shared
  # value axis is drawn wherever the user places a side_axis() row.
  has_side <- !is.null(trackPlots$Side) &&
    any(!vapply(trackPlots$Side, is.null, logical(1)))
  if (has_side) {
    side_col <- patchwork::wrap_plots(lapply(trackPlots$Side, .wrap_plot),
      ncol = 1, heights = trackPlots$Heights)
    cols <- c(cols, list(side_col))
    widths <- c(widths, side.rel.width)
  }

  combined <- Reduce(function(a, b) a | b, cols)
  combined + patchwork::plot_layout(widths = widths)
}

# Compose one track's panels into a horizontal row, interleaved with
# plot_spacer() gaps. Single-panel tracks fall through unchanged (no
# wrap_plots wrapping, no spacer overhead).
.compose_track_row <- function(panels, ranges, params) {
  panels <- lapply(panels, .wrap_plot)
  n <- length(panels)
  if (n <= 1L) return(if (n == 1L) panels[[1]] else patchwork::plot_spacer())
  # Set margins on the individual panels before composing them. This avoids
  # patchwork's `&` dispatch, which is incompatible with S7 themes in some
  # otherwise usable ggplot2 / patchwork combinations.
  if (isTRUE(params$compact))
    panels <- lapply(panels, function(p) p + theme(plot.margin = margin()))
  widths <- .compute_panel_widths(ranges, params, n)
  gap <- if (is.null(params$panel.gap)) 0.05 else params$panel.gap
  row <- if (gap > 0) {
    # interleave panels with spacers: p1, gap, p2, gap, ..., pN
    parts <- vector("list", 2L * n - 1L)
    w_parts <- numeric(2L * n - 1L)
    gap_w <- gap * mean(widths)
    for (i in seq_len(n)) {
      parts[[2L * i - 1L]] <- panels[[i]]
      w_parts[2L * i - 1L] <- widths[i]
      if (i < n) {
        parts[[2L * i]] <- patchwork::plot_spacer()
        if (isTRUE(params$compact))
          parts[[2L * i]] <- parts[[2L * i]] + theme(plot.margin = margin())
        w_parts[2L * i] <- gap_w
      }
    }
    patchwork::wrap_plots(parts, nrow = 1, widths = w_parts)
  } else {
    patchwork::wrap_plots(panels, nrow = 1, widths = widths)
  }
  row
}

# Compute per-panel widths for an N-panel row. Priority:
#   1. panel.rel.widths (global) when length matches the panel count
#   2. equal.panel.widths = TRUE
#   3. proportional to range width (default)
.compute_panel_widths <- function(ranges, params, n) {
  prw <- params$panel.rel.widths
  if (!is.null(prw)) {
    if (length(prw) != n)
      stop("[plot_tracks] `panel.rel.widths` length ", length(prw),
        " does not match this row's panel count ", n, call. = FALSE)
    return(as.numeric(prw))
  }
  if (isTRUE(params$equal.panel.widths) || is.null(ranges) ||
      !length(ranges))
    return(rep(1, n))
  w <- as.numeric(width(ranges))
  if (any(!is.finite(w)) || any(w <= 0)) rep(1, n) else w
}

# Compute the (left, right) widths vector for patchwork::plot_layout.
# When `names_list` is entirely NULL (i.e. every track suppressed its
# side-grob, typically via `track.name.inside = TRUE`), the names
# column collapses to zero width regardless of `arg`.
.resolve_name_width <- function(arg, names_list, dev_width, position) {
  if (all(vapply(names_list, is.null, logical(1)))) {
    return(if (position == "left") c(0, 1) else c(1, 0))
  }
  is_auto <- is.character(arg) && length(arg) == 1L && arg == "auto"
  if (is_auto) {
    if (all(vapply(names_list, is.null, logical(1)))) {
      rel <- 0
    } else if (is.na(dev_width)) {
      message("track.name.rel.width=\"auto\" only works when a plot ",
        "device is already open!")
      message("Try running the function a second time after the plot opens.")
      rel <- 0.2
    } else {
      nWidths <- vapply(names_list, function(g) {
        if (is.null(g)) 0 else get_textGrob_width(g)
      }, numeric(1))
      rel <- max(nWidths, na.rm = TRUE) / dev_width
    }
    message("Using track.name.rel.width = ", rel * 1 / (1 - rel))
    if (position == "left") c(rel, 1 - rel) else c(1 - rel, rel)
  } else if (position == "left") {
    c(arg, 1)
  } else {
    c(1, arg)
  }
}

# Returns the width of the currently-open graphics device in inches, or NA
# if no device is open.
dev_size_in1 <- function() {
  if (is.null(dev.list())) NA_real_ else dev.size("in")[1]
}

#' Save a trackvizir plot to a file
#'
#' Wrapper around [ggplot2::ggsave()] that accepts a `trackvizir.trackGroup`,
#' `trackvizir.trackGroupPlot`, or `ggplot` / patchwork object.
#'
#' @param x Object to save.
#' @param filename Output path (extension determines format).
#' @param track.name.rel.width,track.name.position,highlight.on.top,side.rel.width
#'   See [plot_tracks()].
#' @param base_height,base_width,base_asp,units Output sizing. Specify two of
#'   `base_height`, `base_width`, `base_asp` (aspect = width/height).
#' @param ... Additional arguments to [ggplot2::ggsave()].
#'
#' @return Called for side effects; returns the file path invisibly.
#'
#' @examples
#' data(tv_example)
#' tg <- trackvizir(tv_example$window) +
#'   track_area(tv_example$gr) +
#'   track_coords()
#' out <- tempfile(fileext = ".png")
#' save_tracks(tg, out, base_height = 2, base_width = 6)
#'
#' @export
save_tracks <- function(x, filename, track.name.rel.width = "auto",
  track.name.position = c("left", "right"), highlight.on.top = TRUE,
  side.rel.width = 0.15,
  base_height = 3, base_width = 9, base_asp = NULL, units = "in", ...
) {
  if (is.null(base_height) && is.null(base_width))
    stop("Both base_height and base_width cannot be NULL", call. = FALSE)
  if (is.null(base_height) && !is.null(base_width)) {
    if (is.null(base_asp))
      stop("base_asp cannot be NULL if one of base_height, base_width are NULL",
        call. = FALSE)
    base_height <- base_width / base_asp
  } else if (!is.null(base_height) && is.null(base_width)) {
    if (is.null(base_asp))
      stop("base_asp cannot be NULL if one of base_height, base_width are NULL",
        call. = FALSE)
    base_width <- base_height * base_asp
  }
  if (is(x, "trackvizir.trackGroup") || is(x, "trackvizir.trackGroupPlot")) {
    if (is(x, "trackvizir.trackGroup")) x <- build_tracks(x)
    is_auto <- is.character(track.name.rel.width) &&
      track.name.rel.width == "auto"
    if (is_auto) {
      if (all(vapply(x$Track.names, is.null, logical(1)))) {
        track.name.rel.width <- 0
      } else {
        nWidths <- max(vapply(x$Track.names, function(g) {
          if (is.null(g)) 0 else get_textGrob_width(g)
        }, numeric(1)), na.rm = TRUE)
        nWidths <- as.numeric(convertUnit(unit(nWidths, "in"), units[1]))
        track.name.rel.width <-  nWidths / base_width
        track.name.rel.width <-
          track.name.rel.width * 1 / (1 - track.name.rel.width)
      }
      message("Using track.name.rel.width = ", track.name.rel.width)
    }
    x <- plot_tracks(x, track.name.rel.width, track.name.position,
      highlight.on.top, side.rel.width)
  } else if (!is(x, "ggplot") && !inherits(x, "patchwork")) {
    stop("Expected a trackvizir.trackGroup, trackvizir.trackGroupPlot, ",
      "ggplot, or patchwork object",
      call. = FALSE)
  }
  ggplot2::ggsave(filename = filename, plot = x, units = units,
    height = base_height, width = base_width, ...)
}
