prep_track <- function(args, data, trackType) {
  where <- paste0("track_", trackType)
  params <- check_params(collect_args(args), where)
  ranges <- check_ranges(args$ranges, where)
  if (!trackType %in% TRACK_TYPES_SKIP_DATA_CHECK) {
    data <- check_data(data, where, FALSE)
  }
  cls <- c(if (trackType == "vspace") "trackvizir.vspace",
    "trackvizir.trackData")
  structure(
    list(Track.type = trackType, Ranges = ranges, Params = params, Data = data),
    class = cls)
}

check_ranges <- function(r, where = "trackvizir") {
  if (is.character(r) && length(r) >= 1L && !any(is.na(r))) {
    # Parse each element; concatenate results into a single GRanges of
    # length == length(r). One-element vectors stay length-1. Combining
    # ranges on different seqlevels is expected here (multi-chr plots),
    # so suppress the standard `combine_seqinfo_*` warning.
    parts <- lapply(r, .parse_ranges_string, where = where)
    r <- suppressWarnings(do.call(c, parts))
  }
  if (!is(r, "GRanges") && !is.null(r))
    stop("[", where, "] Expected NULL, a GRanges object, or one or more ",
      "'chr:start-end' strings for ranges", call. = FALSE)
  if (!is.null(r) && !length(r))
    warning("[", where, "] Found empty ranges, using NULL",
      immediate. = TRUE, call. = FALSE)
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
#' `trackvizir.trackGroupPlot`. This is useful when the same group will be
#' rendered or saved several times, since building once and reusing the result
#' avoids rebinning the data each time.
#'
#' @param x A `trackvizir.trackGroup`.
#' @return A `trackvizir.trackGroupPlot`.
#' @examples
#' data(tv_example)
#' tg <- trackvizir(tv_example$window) +
#'   track_area(tv_example$gr)
#' build_tracks(tg)
#' @export
build_tracks <- function(x) {
  if (!is(x, "trackvizir.trackGroup"))
    stop("Expected a trackvizir.trackGroup object", call. = FALSE)
  structure(build_plot(x), class = "trackvizir.trackGroupPlot")
}

build_plot <- function(x) {
  # Result: per-track list of ggplots (one per panel). When the global
  # ranges (or a track-specific override) has length N, the track gets
  # N panels stacked horizontally at composition time.
  built <- lapply(seq_along(x$Tracks), function(i) {
    track <- x$Tracks[[i]]
    # A zoom connector draws from its neighbours' ranges, so stash the nearest
    # data-track range on each side into its params before building.
    if (identical(track$Track.type, "zoom")) {
      nb <- .zoom_neighbours(x$Tracks, i, x$Ranges)
      track$Params$.zoom.above <- nb$above
      track$Params$.zoom.below <- nb$below
    }
    # Resolve per-track ranges: vspace and overlay use the global ranges
    # exactly; data tracks consult their own ranges first via get_ranges.
    track_ranges <- resolve_track_ranges(track, x$Ranges)
    n <- max(1L, length(track_ranges))
    panels <- vector("list", n)
    panel_params <- vector("list", n)
    # Strip the track's own ranges before passing in; the loop has
    # already picked the per-panel slice and we pass it as global.ranges
    # so get_ranges() inside build_track resolves to that single window.
    track_for_panel <- track
    track_for_panel$Ranges <- NULL
    # Per-panel ylims: when the effective ylims (global or per-track) is
    # a list, slice element j for panel j. Length must match n.
    # Resolve inheritance (including explicit resets) before interpreting a
    # list as per-panel limits. A local override can replace a global list.
    per_panel_ylims <- .per_panel_ylims(get_params(track$Params, x$Params), n)
    for (j in seq_len(n)) {
      one <- if (length(track_ranges))
        track_ranges[j] else track_ranges  # NULL passthrough
      # Construct per-panel params override for ylims when applicable.
      panel_global_params <- x$Params
      panel_track <- track_for_panel
      if (!is.null(per_panel_ylims))
        panel_track$Params$ylims <- per_panel_ylims[[j]]
      res <- build_track(panel_track, panel_global_params, one,
        track_num = i, column_index = j)
      # `panels[[j]] <- NULL` would *delete* the slot (R list semantics).
      # Use single-bracket assignment with list(NULL) to preserve it.
      panels[j] <- list(res$trackPlot)
      panel_params[j] <- list(res$params)
    }
    # Track name + per-track rel.size come from the first panel's params
    # (they're invariant across panels of the same track).
    res1 <- build_track(track_for_panel, x$Params, .first_or_null(track_ranges),
      track_num = i, column_index = 1L, name_only = TRUE)
    list(trackName = res1$trackName, plots = panels,
      ranges = track_ranges, params = panel_params[[1]])
  })
  trackNames <- lapply(built, function(y) y$trackName)
  trackPlots <- lapply(built, function(y) y$plots)
  trackRanges <- lapply(built, function(y) y$ranges)
  h <- vapply(built, function(y) y$params$rel.size, numeric(1))
  side <- .build_side_column(x$Tracks, built, x$Params)
  list(Plots = trackPlots, Heights = h, Track.names = trackNames,
    Track.ranges = trackRanges, Ranges = x$Ranges, Params = x$Params,
    Highlights = NULL, Side = side)
}

# Pull the per-track effective ranges before we loop. Mirrors the same
# precedence build_track() applies internally for overlay / vspace /
# regular tracks.
resolve_track_ranges <- function(track, global.ranges) {
  if (is(track, "trackvizir.vspace") ||
      track$Track.type %in% c("overlay", "zoom", "sideaxis"))
    return(global.ranges)
  # get_ranges() also handles the "no global, no local, derive from data"
  # path. With NULL data (anno, coords, scalebar, seq, logo) it falls
  # through to the local/global precedence.
  get_ranges(track$Data, track$Ranges, global.ranges, FALSE)
}

# For a zoom connector at index `i`, find the nearest non-spacer track on each
# side and return its resolved ranges. Spacers (vspace and other zoom
# connectors) are skipped. Either side is NULL when there is no such neighbour.
.zoom_neighbours <- function(tracks, i, global.ranges) {
  is_spacer <- function(tk)
    is(tk, "trackvizir.vspace") || identical(tk$Track.type, "zoom")
  find <- function(idx_seq) {
    for (k in idx_seq)
      if (!is_spacer(tracks[[k]]))
        return(resolve_track_ranges(tracks[[k]], global.ranges))
    NULL
  }
  list(
    above = if (i > 1L) find(rev(seq_len(i - 1L))) else NULL,
    below = if (i < length(tracks))
      find(seq.int(i + 1L, length(tracks))) else NULL)
}

.first_or_null <- function(r) {
  if (is.null(r) || !length(r)) r else r[1]
}

# Resolve list-form ylims for a given panel count. Returns NULL when the
# stored ylims is not a list (uniform across panels); otherwise validates
# the list length matches n and returns it.
.per_panel_ylims <- function(params, n) {
  y <- params$ylims
  if (is.null(y) || !is.list(y)) return(NULL)
  if (length(y) != n)
    stop("[trackvizir] list-form `ylims` has length ", length(y),
      " but this track has ", n, " panel", if (n != 1) "s" else "",
      call. = FALSE)
  y
}

build_trackname_grob <- function(track.name, angle = 0, size = 10,
  hjust = 1, vjust = 0.5, rel.x = 1, rel.y = 0.5,
  colour = "black", fontface = "plain", fontfamily = "sans") {
  if (is.null(track.name)) {
    NULL
  } else {
    textGrob(track.name, hjust = hjust, vjust = vjust,
      x = unit(rel.x, "npc"), y = unit(rel.y, "npc"),
      rot = angle, gp = gpar(col = colour, fontsize = size, fontface = fontface,
        fontfamily = fontfamily))
  }
}

build_track <- function(track, global.params, global.ranges,
  track_num = NA_integer_, column_index = 1L, name_only = FALSE) {
  params <- get_params(track$Params, global.params)
  params$track_num <- track_num
  params$column_index <- column_index
  if (params$y.axis.hide) {
    params$y.axis.line.hide <- TRUE
    params$y.ticks.labels.outside.hide <- TRUE
    params$y.ticks.lines.hide <- TRUE
  }
  # In multi-panel layouts, only the leftmost panel keeps the y axis
  # (line / ticks / outside labels). Non-leftmost panels still get the
  # inside-label "[min, max]" if it's enabled; it's anchored to the
  # panel's own x range so each window can show its own range.
  if (isTRUE(column_index > 1L)) {
    params$y.axis.line.hide <- TRUE
    params$y.ticks.labels.outside.hide <- TRUE
    params$y.ticks.lines.hide <- TRUE
  }
  if (is(track, "trackvizir.vspace") ||
      track$Track.type %in% c("overlay", "zoom", "sideaxis")) {
    ranges <- global.ranges
  } else {
    ranges <- get_ranges(track$Data, track$Ranges, global.ranges,
      params$prune.seqlevels)
  }
  # When track.name.inside = TRUE, the name renders as an annotation
  # inside the panel (handled below in the post-build section). The
  # side-grob is suppressed so the names column gets a plot_spacer().
  trackName <- if (is(track, "trackvizir.vspace") ||
      isTRUE(params$track.name.inside)) NULL
    else build_trackname_grob(
      params$track.name,
      params$track.name.angle,
      params$track.name.size,
      params$track.name.hjust,
      params$track.name.vjust,
      params$track.name.rel.x,
      params$track.name.rel.y %||% 0.5,
      params$track.name.colour,
      params$track.name.fontface,
      params$track.name.family)
  if (isTRUE(name_only))
    return(list(trackPlot = NULL, trackName = trackName, params = params))
  builder <- TRACK_BUILDERS[[track$Track.type]]
  if (is.null(builder))
    stop("[track #", track_num, "] Unknown Track.type: ", track$Track.type,
      call. = FALSE)
  p <- builder(track$Data, ranges, params)
  # Rasterize data layers before highlights / extras are appended so those
  # stay vector. Skip for "overlay": its sub-tracks already had this
  # applied inside their own build_track() calls.
  if (isTRUE(params$rasterize) && !identical(track$Track.type, "overlay")) {
    p <- apply_rasterize(p, params$rasterize.dpi %||% 150)
  }
  if (!is.null(p)) {
    p <- add_highlight_layer(p, ranges, params)
    # Inside-panel track name: only honoured on the leftmost panel so
    # the same label isn't repeated across multi-range columns.
    if (isTRUE(params$track.name.inside) &&
        !is.null(params$track.name) && isTRUE(column_index <= 1L) &&
        !is(track, "trackvizir.vspace")) {
      p <- p + add_inside_trackname(ranges, params)
    }
    if (!is.null(params$extra.ggplot)) {
      extras <- params$extra.ggplot
      # In ggplot2 4.x layers/labels/themes are S7 objects that are
      # is.list()==TRUE, so detect "list of layers" by the absence of a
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

# Annotate the track name *inside* the panel at the npc position
# specified by `track.name.rel.x` / `track.name.rel.y`. We use a grid
# textGrob in panel-viewport NPC space (independent of the y axis
# scale, so it works for [0, 1], [-2, 2], anno's [-1, 1], etc.) and
# wrap it in `annotation_custom` with infinite bounds, which patchwork +
# ggplot2 interpret as "fill the panel viewport".
add_inside_trackname <- function(ranges, params) {
  rx <- params$track.name.rel.x %||% 0.02
  ry <- params$track.name.rel.y %||% 0.95
  g <- textGrob(params$track.name,
    x = unit(rx, "npc"), y = unit(ry, "npc"),
    hjust = params$track.name.hjust %||% 0,
    vjust = params$track.name.vjust %||% 1,
    rot = params$track.name.angle %||% 0,
    name = "trackvizir.trackname",
    gp = gpar(col = params$track.name.colour %||% "black",
      fontsize = params$track.name.size %||% 10,
      fontface = params$track.name.fontface %||% "plain",
      fontfamily = params$track.name.family %||% "sans"))
  ggplot2::annotation_custom(g,
    xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf)
}

# Append a per-track highlight layer that spans the full panel height via
# +/-Inf. Each rectangle in highlight.ranges becomes a vertical band; the
# fill cycles through highlight.colour (recycled to match). Bands are clamped
# to the panel window so a highlight that straddles an edge stops at the
# window boundary instead of bleeding into the x-scale expansion margin.
add_highlight_layer <- function(p, ranges, params) {
  if (isTRUE(params$highlight.hide)) return(p)
  hl <- params$highlight.ranges
  if (is.null(hl) || !length(hl)) return(p)
  cols <- rep_len(params$highlight.colour, length(hl))
  xmin <- pmax(start(hl), start(ranges)[1])
  xmax <- pmin(end(hl), end(ranges)[1])
  keep <- as.character(seqnames(hl)) == as.character(seqnames(ranges)[1]) &
    xmin <= xmax
  if (!any(keep)) return(p)
  p + annotate("rect",
    xmin = xmin[keep], xmax = xmax[keep],
    ymin = -Inf, ymax = Inf,
    fill = cols[keep], alpha = params$highlight.alpha)
}

build_plot_shell <- function(p, final, params, ranges) {
  # Observed data range, with the empty window guarded: a track whose window
  # holds no data (or whose values all dropped out, e.g. an all-zero bar track
  # after the y != 0 filter) leaves `final` with zero rows, where min()/max()
  # would return Inf/-Inf and produce a degenerate y scale plus a warning.
  # Fall back to [0, 1]; any explicit `ylims` below still overrides it.
  ymin_obs <- if (length(final$y)) min(final$y) else 0
  ymax_obs <- if (length(final$y)) max(final$y) else 1
  y.ticks.labels <- c(
    format(if (is.na(params$ylims[1])) ymin_obs else params$ylims[1]),
    format(if (is.na(params$ylims[2])) ymax_obs else params$ylims[2])
  )
  if (!is.na(params$y.ticks.labels[1]))
    y.ticks.labels[1] <- params$y.ticks.labels[1]
  if (!is.na(params$y.ticks.labels[2]))
    y.ticks.labels[2] <- params$y.ticks.labels[2]
  ybreaks <- c(ymin_obs, ymax_obs)
  if (!is.na(params$ylims[1])) ybreaks[1] <- params$ylims[1]
  if (!is.na(params$ylims[2])) ybreaks[2] <- params$ylims[2]
  # Constant-valued tracks have identical endpoints. ggplot collapses their
  # duplicate breaks, so supply one matching label rather than two.
  distinct_breaks <- !duplicated(ybreaks)
  p <- p +
    scale_y_continuous(
      expand = c(0, 0), breaks = ybreaks[distinct_breaks],
      oob = scales::oob_squish_any,
      limits = ybreaks,
      labels = if (params$y.ticks.labels.outside.hide)
        rep(NA_character_, sum(distinct_breaks))
        else y.ticks.labels[distinct_breaks]) +
    ylab(NULL) +
    theme_bw() +
    build_theme(params)
  # Keep the two outside labels within the axis span: the max label hangs down
  # from the top tick, the min label sits up from the bottom tick, so neither
  # pokes past the axis line (the way track_coords keeps its end labels inside
  # the bar). ggplot's axis.text.y centres a single vjust on both ticks, which
  # can't do this, so draw the pair as margin grobs and keep the real axis text
  # for its width reservation but render it invisible.
  if (!params$y.ticks.labels.outside.hide &&
      isTRUE(params$y.ticks.labels.outside.inward)) {
    sz <- params$y.ticks.labels.outside.size
    # Only ticks pointing outward push the label further into the margin;
    # hidden or inward ticks leave the label snug against the axis line.
    ticklen <- if (isTRUE(params$y.ticks.lines.hide) ||
        isTRUE(params$y.ticks.lines.inside)) unit(0, "cm")
      else params$y.ticks.lines.length
    gx <- unit(0, "npc") - ticklen - unit(2.2, "pt")
    top_lab <- grid::textGrob(y.ticks.labels[2], x = gx, y = unit(1, "npc"),
      hjust = 1, vjust = 1, name = "trackvizir.ylabel.top",
      gp = grid::gpar(fontsize = sz))
    bot_lab <- grid::textGrob(y.ticks.labels[1], x = gx, y = unit(0, "npc"),
      hjust = 1, vjust = 0, name = "trackvizir.ylabel.bottom",
      gp = grid::gpar(fontsize = sz))
    p <- p +
      theme(axis.text.y.left = element_text(colour = NA, size = sz)) +
      ggplot2::annotation_custom(top_lab) +
      ggplot2::annotation_custom(bot_lab) +
      coord_cartesian(clip = "off")
  }
  if (!params$y.ticks.labels.inside.hide) {
    ytotal2 <- if (is.na(params$ylims[2])) ymax_obs else params$ylims[2]
    ytotal1 <- if (is.na(params$ylims[1])) ymin_obs else params$ylims[1]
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
            (if (is.na(params$ylims[1])) format(ymin_obs) else params$ylims[1])
          else
            params$y.ticks.labels[1],
          ", ",
          if (is.na(params$y.ticks.labels[2]))
            (if (is.na(params$ylims[2])) format(ymax_obs) else params$ylims[2])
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
      # A negative tick length draws the marks inside the panel; positive
      # (the default) draws them outward into the margin.
      axis.ticks.length.y.left = if (y.ticks.lines.hide) unit(0, "npc")
        else if (isTRUE(y.ticks.lines.inside)) -y.ticks.lines.length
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

# A blank panel matching the track x scale, used by any builder when nothing
# overlaps the window. `ylim` sets the (invisible) y range so the empty panel
# keeps the same vertical extent as the populated track would: [0, 1] for most
# decorator / structural tracks, [-1, 1] for the strand-split tracks (anno,
# pileup), [0.5, 1.5] for the single-row density strip. Replaces a family of
# near-identical .empty_*_panel() helpers.
.empty_panel <- function(ranges, params, ylim = c(0, 1)) {
  ggplot() +
    scale_x_continuous(limits = c(start(ranges)[1], end(ranges)[1]),
      oob = scales::oob_keep, expand = expansion(params$x.scale.expansion)) +
    scale_y_continuous(expand = c(0, 0), limits = ylim, breaks = ylim,
      labels = c(NA, NA), oob = scales::oob_keep) +
    ylab(NULL) +
    theme_bw() +
    build_theme(params)
}

# Map per-strand lanes to y positions, shared by track_anno and track_pileup.
# Both stack into a band [-h, h] of the [-1, 1] panel, with the leftover margin
# as headroom. To keep every row the same height and evenly spaced regardless
# of how features split between strands, all N = Lp + Lm rows are treated as one
# evenly-spaced sequence across [-h, h]: minus lanes fill the lower positions,
# plus lanes the upper ones, with no extra gap straddling the centre. The
# outermost lane of each strand lands on +/- h (so a lone feature stays at
# +/- h), and the strand separator floats wherever the two groups meet. Returns
# the two frames with a `ypos` column added, plus the row height `step` and the
# per-strand lane counts `Lp` / `Lm`.
.stack_ypos <- function(g_p, g_m, h) {
  Lp <- if (nrow(g_p)) max(g_p$lane) else 0L
  Lm <- if (nrow(g_m)) max(g_m$lane) else 0L
  N  <- Lp + Lm
  if (N > 1L) {
    step <- (2 * h) / (N - 1)
    g_p$ypos <- -h + (Lm + g_p$lane - 1) * step
    g_m$ypos <- -h + (Lm - g_m$lane) * step
  } else {
    # Single row: a lone plus feature sits at +h, a lone minus feature at -h.
    step <- 2 * h
    g_p$ypos <- rep( h, nrow(g_p))
    g_m$ypos <- rep(-h, nrow(g_m))
  }
  list(g_p = g_p, g_m = g_m, step = step, Lp = Lp, Lm = Lm)
}

# ---- Shared track-data helpers ----------------------------------------------

# Bin scores from `data` over `ranges`, returning a tidy data frame with
# x (bin midpoint), y (score), strand, width. If neither nbins nor bin.size
# is set, returns raw scored ranges (no rebinning).
bin_track_data <- function(data, ranges, params, where) {
  if (is.null(params$nbins) && is.null(params$bin.size)) {
    binScores <- subsetByOverlaps(data, ranges)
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
  binScores <- subsetByOverlaps(data, ranges)
  binScores <- bins_fun(bins, binScores, params$score.col, params$bin.strat,
    where,
    params$ignore.strand)
  binScoresDF <- as.data.frame(binScores)
  data.frame(
    x      = (binScoresDF$start + binScoresDF$end) / 2,
    # The binned value is the single metadata column bins_fun added (named by
    # score.col, or "count" for bin.strat = "count"); read it directly.
    y      = mcols(binScores)[[1]],
    strand = as.character(binScoresDF$strand),
    width  = width(bins)
  )
}

# Per-bin distribution helper used by track_boxplot / track_violin /
# track_quantile. Loops over a GRangesList (or list of GRanges), one
# element per sample, binning each independently via bin_track_data(),
# and stitches the rows together with a `sample` column. The result is
# long-format: each row is (bin centre x, sample's score y, strand,
# bin width, sample id).
bin_track_data_grlist <- function(data_list, ranges, params, where) {
  if (is(data_list, "GRangesList")) {
    data_list <- as.list(data_list)
  } else if (!is.list(data_list) || !length(data_list) ||
      !all(vapply(data_list, function(x) is(x, "GRanges"), logical(1)))) {
    stop("[", where, "] `data` must be a GRangesList or list of GRanges ",
      "(one element per sample)", call. = FALSE)
  }
  if (is.null(names(data_list)) || any(!nzchar(names(data_list)))) {
    names(data_list) <- paste0("sample_", seq_along(data_list))
  }
  per <- lapply(seq_along(data_list), function(i) {
    df <- bin_track_data(data_list[[i]], ranges, params, where)
    if (!nrow(df)) return(df)
    df$sample <- names(data_list)[i]
    df
  })
  per <- per[vapply(per, nrow, integer(1)) > 0L]
  if (!length(per))
    return(data.frame(x = double(), y = double(),
      strand = character(), width = double(), sample = character()))
  do.call(rbind, per)
}

# Apply per-strand mean smoothing if params$bin.smooth.k is set.
apply_smoothing <- function(df, params) {
  if (is.null(params$bin.smooth.k)) return(df)
  for (s in unique(df$strand)) {
    sel <- df$strand == s
    df$y[sel] <-
      RcppRoll::roll_mean(df$y[sel], n = params$bin.smooth.k, fill = NA)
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
