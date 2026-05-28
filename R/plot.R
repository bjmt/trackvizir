widthDetailsWithGP <- function(grob) {
  if (!is.null(grob$gp)) {
    pushViewport(viewport(gp = grob$gp))
    on.exit(popViewport())
  }
  widthDetails(grob)
}

get_textGrob_width <- function(x) {
  as.numeric(widthDetails(x))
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
#' Render a `trackvizir.trackGroup` (or already-built `trackvizir.trackGroupPlot`)
#' as a stacked, aligned ggplot.
#'
#' @param x A `trackvizir.trackGroup` or `trackvizir.trackGroupPlot`.
#' @param track.name.rel.width Numeric, or `"auto"` to size by the widest
#'   track-name label. Width of the track-name column relative to the plots.
#' @param track.name.position `"left"` or `"right"` — which side to put the
#'   track names on.
#' @param highlight.ontop Currently always `TRUE`. Highlights are rendered as
#'   per-track rectangle layers spanning each panel's full height; with the
#'   default `highlight.alpha < 1` the data is visible through them.
#'
#' @return A patchwork / ggplot object suitable for printing or saving.
#'
#' @examples
#' \dontrun{
#'   plot_tracks(my_track_group)
#' }
#'
#' @export
plot_tracks <- function(x, track.name.rel.width = "auto",
  track.name.position = c("left", "right"), highlight.ontop = TRUE
) {
  track.name.position <- match.arg(track.name.position)
  if (is(x, "trackvizir.trackGroup"))
    trackPlots <- build_plot(x)
  else if (is(x, "trackvizir.trackGroupPlot"))
    trackPlots <- x
  else
    stop("Expected a trackvizir.trackGroup or trackvizir.trackGroupPlot object",
      call. = FALSE)
  if (!length(trackPlots$Plots))
    stop("This trackvizir.trackGroupPlot object does not contain any tracks",
      call. = FALSE)

  rel_widths <- .resolve_name_width(
    track.name.rel.width, trackPlots$Track.names, dev_width = dev_size_in1(),
    position = track.name.position)

  names_col <- patchwork::wrap_plots(
    lapply(trackPlots$Track.names, .wrap_name),
    ncol = 1, heights = trackPlots$Heights)

  plots_col <- patchwork::wrap_plots(
    lapply(trackPlots$Plots, .wrap_plot),
    ncol = 1, heights = trackPlots$Heights)

  combined <- if (track.name.position == "left")
    names_col | plots_col
  else
    plots_col | names_col

  combined + patchwork::plot_layout(widths = rel_widths)
}

# Compute the (left, right) widths vector for patchwork::plot_layout.
.resolve_name_width <- function(arg, names_list, dev_width, position) {
  is_auto <- is.character(arg) && length(arg) == 1L && arg == "auto"
  if (is_auto) {
    if (all(vapply(names_list, is.null, logical(1)))) {
      rel <- 0
    } else if (is.na(dev_width)) {
      message("track.name.rel.width=\"auto\" only works when a plot device is already open!")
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
#' @param track.name.rel.width,track.name.position,highlight.ontop See
#'   [plot_tracks()].
#' @param base_height,base_width,base_asp,units Output sizing. Specify two of
#'   `base_height`, `base_width`, `base_asp` (aspect = width/height).
#' @param ... Additional arguments to [ggplot2::ggsave()].
#'
#' @return Called for side effects; returns the file path invisibly.
#'
#' @export
save_tracks <- function(x, filename, track.name.rel.width = "auto",
  track.name.position = c("left", "right"), highlight.ontop = TRUE,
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
    is_auto <- is.character(track.name.rel.width) && track.name.rel.width == "auto"
    if (is_auto) {
      if (all(vapply(x$Track.names, is.null, logical(1)))) {
        track.name.rel.width <- 0
      } else {
        nWidths <- max(vapply(x$Track.names, function(g) {
          if (is.null(g)) 0 else get_textGrob_width(g)
        }, numeric(1)), na.rm = TRUE)
        nWidths <- as.numeric(convertUnit(unit(nWidths, "in"), units[1]))
        track.name.rel.width <-  nWidths / base_width
        track.name.rel.width <- track.name.rel.width * 1 / (1 - track.name.rel.width)
      }
      message("Using track.name.rel.width = ", track.name.rel.width)
    }
    x <- plot_tracks(x, track.name.rel.width, track.name.position, highlight.ontop)
  } else if (!is(x, "ggplot") && !inherits(x, "patchwork")) {
    stop("Expected a trackvizir.trackGroup, trackvizir.trackGroupPlot, ggplot, or patchwork object",
      call. = FALSE)
  }
  ggplot2::ggsave(filename = filename, plot = x, units = units,
    height = base_height, width = base_width, ...)
}
