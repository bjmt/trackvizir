# Build the optional per-track summary column drawn to the right of the
# tracks. Each eligible track gets a distribution (violin, boxplot, or
# histogram) of its binned signal (or of user-supplied `side.data`), aligned to
# its row. `side.flip` orients it horizontally (value on x, the default) or
# vertically (value on y); `side.scale` sets the value axis: "shared" (one
# pooled range across all cells), "track" (each cell matches its own track's
# y-axis, so it reads as a marginal distribution), or "own" (each cell
# auto-scales). Tracks with no signal and no `side.data` get a NULL cell.
# Returns a per-track list of ggplots / NULLs, or NULL when no track has a cell.
.build_side_column <- function(tracks, built, global.params) {
  n <- length(tracks)
  types  <- character(n)
  values <- vector("list", n)
  for (i in seq_len(n)) {
    params <- built[[i]]$params
    type <- params$side.plot %||% "none"
    if (!type %in% c("violin", "boxplot", "histogram")) next
    has_data <- !is.null(params$side.data) || is(tracks[[i]]$Data, "GRanges")
    if (!has_data) next
    v <- tryCatch(
      .side_values(tracks[[i]]$Data, params$side.data, built[[i]]$ranges, params),
      error = function(e) NULL)
    v <- v[is.finite(v)]
    if (!length(v)) next
    types[i] <- type
    values[[i]] <- v
  }
  eligible <- which(nzchar(types))
  if (!length(eligible)) return(NULL)

  shared <- range(unlist(values[eligible]), finite = TRUE)
  cells <- vector("list", n)
  for (i in eligible) {
    params <- built[[i]]$params
    flip  <- isTRUE(params$side.flip)
    scale <- params$side.scale %||% "shared"
    if (!flip) {
      # Every horizontal cell keeps a full-height panel (no axis) so it stays
      # vertically centred with its track; the shared axis goes in a footer
      # row below the column (see .side_footer / plot_tracks).
      limits <- shared; exact <- FALSE; show_axis <- FALSE
    } else {
      limits <- switch(scale, own = NULL, track = .track_yrange(built[[i]]),
        shared)
      exact <- identical(scale, "track")
      # "track" mirrors the track's own axis, so hide it; else show per cell.
      show_axis <- !identical(scale, "track")
    }
    cells[[i]] <- build_side_cell(values[[i]], types[i], limits, params,
      flip = flip, exact = exact, show_axis = show_axis)
  }
  # Horizontal layout: one shared value axis as a footer strip at the bottom.
  footer <- if (!isTRUE(global.params$side.flip))
    .side_footer(shared, global.params) else NULL
  list(cells = cells, footer = footer)
}

# A thin axis-only strip carrying the shared horizontal value axis, drawn below
# the side column so the cells above keep full-height (centred) panels.
.side_footer <- function(xlim, params) {
  ggplot(data.frame(x = xlim, y = 0)) +
    scale_x_continuous(name = NULL, limits = xlim, oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    ylab(NULL) +
    theme_bw() +
    theme(panel.grid = element_blank(), panel.border = element_blank(),
      panel.background = element_blank(),
      axis.title = element_blank(),
      axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
    if (isTRUE(params$compact)) theme(plot.margin = margin()) else theme()
}

# Resolve the values for one track's side cell. `side.data` (a numeric vector
# or a GRanges) overrides the track's own signal; otherwise the track's data is
# binned over its effective windows the same way the track itself is.
.side_values <- function(data, side.data, ranges, params) {
  if (!is.null(side.data)) {
    if (is.numeric(side.data)) return(as.numeric(side.data))
    if (is(side.data, "GRanges")) return(.collect_binned(side.data, ranges, params))
    return(NULL)
  }
  if (!is(data, "GRanges")) return(NULL)
  .collect_binned(data, ranges, params)
}

# Bin `data` over each window in `ranges` and pool the resulting values.
.collect_binned <- function(data, ranges, params) {
  if (is.null(ranges) || !length(ranges)) return(NULL)
  ys <- lapply(seq_along(ranges), function(k) {
    df <- bin_track_data(data, ranges[k], params, "side")
    if (nrow(df)) df$y else NULL
  })
  unlist(ys)
}

# The rendered y-range of a built track panel, used by the "track" scale so a
# vertical side cell lines up with its track's signal axis.
.track_yrange <- function(built_i) {
  panel <- if (length(built_i$plots)) built_i$plots[[1]] else NULL
  if (is.null(panel) || !inherits(panel, "ggplot")) return(NULL)
  tryCatch(ggplot2::ggplot_build(panel)$layout$panel_params[[1]]$y.range,
    error = function(e) NULL)
}

# Build one side cell. The value runs along x (`flip = FALSE`) or y
# (`flip = TRUE`); `limits` fixes the value range (NULL = auto); `exact` drops
# axis expansion so a "track"-scaled cell aligns precisely; `show_axis` keeps
# the value axis (otherwise hidden).
build_side_cell <- function(values, type, limits, params, flip, exact, show_axis) {
  fill   <- params$side.fill %||% params$colour.pos
  alpha  <- params$side.alpha %||% params$alpha
  colour <- params$side.colour %||% "grey30"

  if (identical(type, "histogram")) {
    hist_aes <- if (flip) aes(y = .data$val) else aes(x = .data$val)
    p <- ggplot(data.frame(val = values)) +
      ggplot2::geom_histogram(hist_aes, bins = params$side.bins %||% 30,
        fill = fill, colour = colour, alpha = alpha, na.rm = TRUE)
  } else {
    df <- data.frame(val = values, grp = "")
    gargs <- list(
      if (flip) aes(x = .data$grp, y = .data$val)
        else aes(y = .data$grp, x = .data$val),
      orientation = if (flip) "x" else "y",
      fill = fill, colour = colour, alpha = alpha, na.rm = TRUE)
    if (!is.null(params$side.width)) gargs$width <- params$side.width
    geom <- do.call(if (identical(type, "boxplot")) geom_boxplot else geom_violin,
      gargs)
    p <- ggplot(df) + geom
    if (isTRUE(params$side.mean)) {
      m <- mean(values, na.rm = TRUE)
      p <- p + if (flip) annotate("point", x = "", y = m, colour = colour, size = 1)
        else annotate("point", x = m, y = "", colour = colour, size = 1)
    }
  }

  expand <- if (isTRUE(exact)) c(0, 0) else expansion(params$x.scale.expansion)
  vargs <- list(name = NULL, oob = scales::oob_keep, expand = expand)
  if (!is.null(limits)) vargs$limits <- limits
  if (flip) {
    vargs$position <- "right"                  # value axis on the right edge
    p <- p + do.call(scale_y_continuous, vargs)
  } else {
    p <- p + do.call(scale_x_continuous, vargs)
  }

  # Hide the category (non-value) axis always; hide the value axis unless asked.
  blank_cat <- if (flip)
    theme(axis.title.x = element_blank(), axis.text.x = element_blank(),
      axis.ticks.x = element_blank())
  else
    theme(axis.title.y = element_blank(), axis.text.y = element_blank(),
      axis.ticks.y = element_blank())
  p <- p + theme_bw() +
    theme(panel.grid = element_blank(), panel.border = element_blank()) +
    blank_cat
  if (!isTRUE(show_axis)) {
    p <- p + if (flip)
      theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
    else
      theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  }
  if (isTRUE(params$compact)) p <- p + theme(plot.margin = margin())
  if (!is.null(params$aspect.ratio)) p <- p + theme(aspect.ratio = params$aspect.ratio)
  p
}
