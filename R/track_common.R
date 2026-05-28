prep_track <- function(args, data, trackType) {
  where <- paste0("track_", trackType)
  params <- check_params(collect_args(args), where)
  ranges <- check_ranges(args$ranges, where)
  if (!trackType %in% TRACK_TYPES_SKIP_DATA_CHECK) {
    data <- check_data(data, where, FALSE)
  }
  cls <- c(if (trackType == "vspace") "trackvizir.vspace", "trackvizir.trackData")
  structure(list(Track.type = trackType, Ranges = ranges, Params = params, Data = data),
    class = cls)
}

check_ranges <- function(r, where = "trackvizir") {
  if (is.character(r) && length(r) == 1L && !is.na(r))
    r <- .parse_ranges_string(r, where)
  if (!is(r, "GRanges") && !is.null(r))
    stop("[", where, "] Expected NULL, a GRanges object, or a 'chr:start-end' ",
      "string for ranges", call. = FALSE)
  if (!is.null(r) && !length(r))
    warning("[", where, "] Found empty ranges, using NULL", immediate. = TRUE, call. = FALSE)
  if (!is.null(r) && length(r) > 1)
    stop("[", where, "] trackvizir currently only supports plotting a single range",
      call. = FALSE)
  r
}

# Parse a UCSC-style "chr:start-end" string into a length-1 GRanges.
# Accepts thousands separators and whitespace (e.g. "chr1:1,000 - 2,500")
# and an optional strand suffix (":+"/":-"/":*"). Errors on any other shape.
.parse_ranges_string <- function(s, where = "trackvizir") {
  raw <- s
  s <- gsub("[,[:space:]]", "", s)
  m <- regmatches(s, regexec(
    "^([^:]+):([0-9]+)-([0-9]+)(?::([+\\-*]))?$", s, perl = TRUE
  ))[[1]]
  if (!length(m) || length(m) < 4L || any(!nzchar(m[2:4])))
    stop("[", where, "] could not parse ranges string '", raw,
      "' - expected 'chr:start-end' (optionally 'chr:start-end:+')",
      call. = FALSE)
  start_i <- as.integer(m[3])
  end_i   <- as.integer(m[4])
  if (is.na(start_i) || is.na(end_i) || start_i < 1L || end_i < start_i)
    stop("[", where, "] invalid coordinates in ranges string '", raw, "'",
      call. = FALSE)
  strand_chr <- if (length(m) >= 5L && nzchar(m[5])) m[5] else "*"
  GRanges(m[2], IRanges(start_i, end_i), strand = strand_chr)
}

check_data <- function(d, where = "trackvizir", is.vspace = FALSE) {
  if (!is.vspace) {
    if (!is(d, "GRanges"))
      stop("[", where, "] Expected a GRanges object for data", call. = FALSE)
    if (!length(d))
      stop("[", where, "] Found empty GRanges object for data", call. = FALSE)
  }
  d
}

#' Pre-build a track group into a renderable plot object
#'
#' Eagerly construct each track's ggplot and aggregate them into a
#' `trackvizir.trackGroupPlot`. Useful when the same group will be rendered or
#' saved multiple times — building once and reusing avoids rebinning the data.
#'
#' @param x A `trackvizir.trackGroup`.
#' @return A `trackvizir.trackGroupPlot`.
#' @export
build_tracks <- function(x) {
  if (!is(x, "trackvizir.trackGroup"))
    stop("Expected a trackvizir.trackGroup object", call. = FALSE)
  structure(build_plot(x), class = "trackvizir.trackGroupPlot")
}

build_plot <- function(x) {
  p <- lapply(seq_along(x$Tracks), function(i) {
    build_track(x$Tracks[[i]], x$Params, x$Ranges, track_num = i)
  })
  trackNames <- lapply(p, function(y) y$trackName)
  trackPlots <- lapply(p, function(y) y$trackPlot)
  h <- vapply(p, function(y) y$params$rel.size, numeric(1))
  list(Plots = trackPlots, Heights = h, Track.names = trackNames,
    Highlights = NULL)
}

build_trackname_grob <- function(track.name, angle = 0, size = 10,
  hjust = 1, vjust = 0.5, rel.x = 1, colour = "black", fontface = "plain",
  fontfamily = "sans") {
  if (is.null(track.name)) {
    NULL
  } else {
    textGrob(track.name, hjust = hjust, vjust = vjust, x = unit(rel.x, "npc"),
      rot = angle, gp = gpar(col = colour, fontsize = size, fontface = fontface,
        fontfamily = fontfamily))
  }
}

build_track <- function(track, global.params, global.ranges, track_num = NA_integer_) {
  params <- get_params(track$Params, global.params)
  params$track_num <- track_num
  if (params$y.axis.hide) {
    params$y.axis.line.hide <- TRUE
    params$y.ticks.labels.outside.hide <- TRUE
    params$y.ticks.lines.hide <- TRUE
  }
  if (is(track, "trackvizir.vspace")) {
    trackName <- NULL
    ranges <- global.ranges
  } else if (identical(track$Track.type, "overlay")) {
    ranges <- global.ranges
    trackName <- build_trackname_grob(
        params$track.name,
        params$track.name.angle,
        params$track.name.size,
        params$track.name.hjust,
        params$track.name.vjust,
        params$track.name.rel.x,
        params$track.name.colour,
        params$track.name.fontface,
        params$track.name.family
      )
  } else {
    ranges <- get_ranges(track$Data, track$Ranges, global.ranges, params$prune.seqlevels)
    trackName <- build_trackname_grob(
        params$track.name,
        params$track.name.angle,
        params$track.name.size,
        params$track.name.hjust,
        params$track.name.vjust,
        params$track.name.rel.x,
        params$track.name.colour,
        params$track.name.fontface,
        params$track.name.family
      )
  }
  builder <- TRACK_BUILDERS[[track$Track.type]]
  if (is.null(builder))
    stop("[track #", track_num, "] Unknown Track.type: ", track$Track.type, call. = FALSE)
  p <- builder(track$Data, ranges, params)
  # Rasterize data layers before highlights / extras are appended so those
  # stay vector. Skip for "overlay" — its sub-tracks already had this
  # applied inside their own build_track() calls.
  if (isTRUE(params$rasterize) && !identical(track$Track.type, "overlay")) {
    p <- apply_rasterize(p, params$rasterize.dpi %||% 150)
  }
  if (!is.null(p)) {
    p <- add_highlight_layer(p, ranges, params)
    if (!is.null(params$extra.ggplot)) {
      extras <- params$extra.ggplot
      # In ggplot2 4.x layers/labels/themes are S7 objects that are
      # is.list()==TRUE — so detect "list of layers" by the absence of a
      # ggplot class on the container itself.
      is_single_layer <- inherits(extras,
        c("gg", "ggproto", "Layer", "labels", "theme")) ||
        inherits(extras, "ggplot2::labels")
      if (is_single_layer || !is.list(extras)) extras <- list(extras)
      for (i in seq_along(extras)) p <- p + extras[[i]]
    }
  }
  list(trackPlot = p, trackName = trackName, params = params)
}

# Append a per-track highlight layer that spans the full panel height via
# +/-Inf. Each rectangle in highlight.ranges becomes a vertical band; the
# fill cycles through highlight.colour (recycled to match).
add_highlight_layer <- function(p, ranges, params) {
  if (isTRUE(params$highlight.hide)) return(p)
  hl <- params$highlight.ranges
  if (is.null(hl) || !length(hl)) return(p)
  cols <- rep_len(params$highlight.colour, length(hl))
  p + annotate("rect",
    xmin = start(hl), xmax = end(hl),
    ymin = -Inf, ymax = Inf,
    fill = cols, alpha = params$highlight.alpha)
}

build_plot_shell <- function(p, final, params, ranges) {
  y.ticks.labels <- c(
    format(if (is.na(params$ylims[1])) min(final$y) else params$ylims[1]),
    format(if (is.na(params$ylims[2])) max(final$y) else params$ylims[2])
  )
  if (!is.na(params$y.ticks.labels[1])) y.ticks.labels[1] <- params$y.ticks.labels[1]
  if (!is.na(params$y.ticks.labels[2])) y.ticks.labels[2] <- params$y.ticks.labels[2]
  ybreaks <- c(min(final$y), max(final$y))
  if (!is.na(params$ylims[1])) ybreaks[1] <- params$ylims[1]
  if (!is.na(params$ylims[2])) ybreaks[2] <- params$ylims[2]
  p <- p +
    scale_y_continuous(expand = c(0, 0), breaks = ybreaks, oob = scales::oob_squish_any,
      limits = ybreaks, labels = if (params$y.ticks.labels.outside.hide) c(NA, NA)
        else y.ticks.labels) +
    ylab(NULL) +
    theme_bw() +
    build_theme(params)
  if (!params$y.ticks.labels.inside.hide) {
    ytotal2 <- if (is.na(params$ylims[2])) max(final$y) else params$ylims[2]
    ytotal1 <- if (is.na(params$ylims[1])) min(final$y) else params$ylims[1]
    ytotal <- ytotal2 - ytotal1
    xrng <- c(start(ranges)[1], end(ranges)[1])
    p <- p +
      annotate("text",
        x = (xrng[2] - xrng[1]) * params$y.ticks.labels.inside.rel.x + xrng[1],
        y = (ytotal * params$y.ticks.labels.inside.rel.y) + ytotal1,
        vjust = params$y.ticks.labels.inside.vjust,
        hjust = params$y.ticks.labels.inside.hjust,
        size = params$y.ticks.labels.inside.size,
        label = paste0("[",
          if (is.na(params$y.ticks.labels[1]))
            (if (is.na(params$ylims[1])) format(min(final$y)) else params$ylims[1])
          else
            params$y.ticks.labels[1],
          ", ",
          if (is.na(params$y.ticks.labels[2]))
            (if (is.na(params$ylims[2])) format(max(final$y)) else params$ylims[2])
          else
            params$y.ticks.labels[2],
          "]"))
  }
  if (!is.null(params$aspect.ratio))
    p <- p + theme(aspect.ratio = params$aspect.ratio)
  p
}

build_theme <- function(params) {
  with(params, {
    theme <- theme(
      axis.line.y.left = if (y.axis.line.hide) element_blank()
        else element_line(colour = "black", linewidth = y.axis.line.size),
      axis.title.x = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.length.y.left = if (y.ticks.lines.hide) unit(0, "npc")
        else y.ticks.lines.length,
      axis.ticks.x = element_blank(),
      axis.ticks.y.left = if (y.ticks.lines.hide) element_blank()
        else element_line(colour = "black", linewidth = y.ticks.lines.size),
      axis.text.y.left = if (y.ticks.labels.outside.hide) element_blank()
        else element_text(colour = "black", size = y.ticks.labels.outside.size),
      axis.text.y.right = element_blank(),
      axis.ticks.y.right = element_blank(),
      panel.background = element_blank(),
      panel.border = element_blank(),
      plot.background = element_blank(),
      panel.grid = element_blank()
    )
    if (compact) theme <- theme + theme(plot.margin = margin())
    theme
  })
}

# ---- Shared track-data helpers ----------------------------------------------

# Bin scores from `data` over `ranges`, returning a tidy data frame with
# x (bin midpoint), y (score), strand, width. If neither nbins nor bin.size
# is set, returns raw scored ranges (no rebinning).
bin_track_data <- function(data, ranges, params, where) {
  if (is.null(params$nbins) && is.null(params$bin.size)) {
    binScores <- subsetByOverlaps(data, ranges, type = "within")
    binScoresDF <- as.data.frame(binScores)
    score_col <- params$score.col
    if (is.null(score_col)) {
      mc <- colnames(mcols(binScores))
      if (!length(mc))
        stop("[", where, "] No metadata column to use as score", call. = FALSE)
      score_col <- mc[1]
    }
    if (!score_col %in% colnames(binScoresDF))
      stop("[", where, "] score.col '", score_col, "' not found in data",
        call. = FALSE)
    return(data.frame(
      x      = (binScoresDF$start + binScoresDF$end) / 2,
      y      = binScoresDF[[score_col]],
      strand = as.character(binScoresDF$strand),
      width  = binScoresDF$end - binScoresDF$start + 1
    ))
  }
  bins <- bin_ranges(ranges, params$nbins, params$bin.size, where)
  binScores <- subsetByOverlaps(data, ranges, type = "within")
  binScores <- bins_fun(bins, binScores, params$score.col, params$bin.strat, where,
    params$ignore.strand)
  binScoresDF <- as.data.frame(binScores)
  data.frame(
    x      = (binScoresDF$start + binScoresDF$end) / 2,
    y      = binScoresDF[[6]],
    strand = as.character(binScoresDF$strand),
    width  = width(bins)
  )
}

# Apply per-strand mean smoothing if params$bin.smooth.k is set.
apply_smoothing <- function(df, params) {
  if (is.null(params$bin.smooth.k)) return(df)
  for (s in unique(df$strand)) {
    sel <- df$strand == s
    df$y[sel] <- RcppRoll::roll_mean(df$y[sel], n = params$bin.smooth.k, fill = NA)
  }
  df
}

# Apply transformation.fun across all y values (or per-strand if grouped).
apply_transformation <- function(df, params) {
  if (is.null(params$transformation.fun)) return(df)
  if (!is.function(params$transformation.fun))
    stop("transformation.fun must be a function", call. = FALSE)
  df$y <- params$transformation.fun(df$y)
  df
}

# Standard prep pipeline used by bar/area/point/line/lollipop/histo/density.
prep_track_data <- function(data, ranges, params, where) {
  df <- bin_track_data(data, ranges, params, where)
  if (!params$ignore.strand) df <- fix_data_by_strand(df, df$strand)
  df <- apply_smoothing(df, params)
  df <- apply_transformation(df, params)
  df
}

# Resolve fill colours for positive/negative score regions.
strand_fill_colours <- function(params) {
  pos <- params$colour.pos
  if (is.null(params$colour.neg)) c(pos, pos) else c(pos, params$colour.neg)
}

# Null-coalesce helper.
`%||%` <- function(a, b) if (is.null(a)) b else a

# Reusable zero-line layer that uses annotate() (no aes warning under
# ggplot2 4.x when mapping scalars).
zero_line_layer <- function(ranges, params) {
  annotate("segment", x = start(ranges)[1], xend = end(ranges)[1],
    y = 0, yend = 0, linewidth = params$zero.line.size,
    colour = params$zero.line.colour)
}
