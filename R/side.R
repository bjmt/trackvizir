# Build the optional per-track summary column drawn to the right of the
# tracks. Each eligible track gets a horizontal distribution (violin, boxplot,
# or histogram) of its binned signal (or of user-supplied `side.data`), aligned
# to its row and sharing one value axis. Tracks with no signal and no
# `side.data` get a NULL cell. Returns a per-track list of ggplots / NULLs, or
# NULL when no track has a side cell.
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

  xlim <- range(unlist(values[eligible]), finite = TRUE)
  bottom <- max(eligible)
  cells <- vector("list", n)
  for (i in eligible)
    cells[[i]] <- build_side_cell(values[[i]], types[i], xlim,
      built[[i]]$params, show_axis = identical(i, bottom))
  cells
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

# Build one side cell: a horizontal distribution of `values` on a shared value
# (x) axis. The value axis is hidden unless `show_axis` (the bottom-most cell).
build_side_cell <- function(values, type, xlim, params, show_axis) {
  fill   <- params$side.fill %||% params$colour.pos
  alpha  <- params$side.alpha %||% params$alpha
  colour <- params$side.colour %||% "grey30"

  if (identical(type, "histogram")) {
    p <- ggplot(data.frame(val = values)) +
      ggplot2::geom_histogram(aes(x = .data$val), bins = params$side.bins %||% 30,
        fill = fill, colour = colour, alpha = alpha, na.rm = TRUE)
  } else {
    df <- data.frame(val = values, grp = "")
    gargs <- list(aes(y = .data$grp, x = .data$val), orientation = "y",
      fill = fill, colour = colour, alpha = alpha, na.rm = TRUE)
    if (!is.null(params$side.width)) gargs$width <- params$side.width
    geom <- do.call(if (identical(type, "boxplot")) geom_boxplot else geom_violin,
      gargs)
    p <- ggplot(df) + geom
    if (isTRUE(params$side.mean))
      p <- p + annotate("point", x = mean(values, na.rm = TRUE), y = "",
        colour = colour, size = 1)
  }

  p <- p +
    scale_x_continuous(name = NULL, limits = xlim, oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion)) +
    ylab(NULL) +
    theme_bw() +
    theme(axis.title.y = element_blank(), axis.text.y = element_blank(),
      axis.ticks.y = element_blank(), panel.grid = element_blank())
  if (!isTRUE(show_axis))
    p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  if (isTRUE(params$compact)) p <- p + theme(plot.margin = margin())
  if (!is.null(params$aspect.ratio)) p <- p + theme(aspect.ratio = params$aspect.ratio)
  p
}
