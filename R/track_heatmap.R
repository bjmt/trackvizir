#' Heatmap track
#'
#' Plot binned values as coloured tiles, each bin shaded by its value. Pass
#' several groups to draw one row per group (a samples-by-bins heatmap): either a
#' named [GenomicRanges::GRangesList] (one scored GRanges per group, as for
#' [track_boxplot()]), or a single GRanges together with `heatmap.group` naming a
#' metadata column to split rows by. A single GRanges with no `heatmap.group`
#' draws one row (the original behaviour). The fill scale is shared across rows,
#' so a colour means the same value in every group.
#'
#' Values are binned: set `nbins` / `bin.size` to control the resolution.
#' Multi-row heatmaps default to `nbins = 100` so the columns line up across
#' rows, and they collapse strands to one value per cell (a row cannot also be
#' split by strand). A single-row heatmap also collapses strands by default; set
#' `ignore.strand = FALSE` (with binning) to keep them apart. `bin.smooth.k` and
#' `transformation.fun` are applied per group.
#'
#' With `colour.lut = NULL` a diverging red/grey/blue gradient centred on the
#' midpoint of the data range is used; for one-sided (sequential) signal pass a
#' sequential `colour.lut` instead (e.g. `grDevices::hcl.colors(64, "YlOrRd")`).
#' With many groups the y labels can crowd, so set
#' `y.ticks.labels.outside.hide = TRUE` to drop them. (For the count of features
#' per bin, see [track_density()].)
#'
#' @inheritParams track_bar
#' @param data A [GenomicRanges::GRanges] (one row), a named
#'   [GenomicRanges::GRangesList] or list of GRanges (one row per element), or a
#'   GRanges used together with `heatmap.group`.
#' @param heatmap.colour.low,heatmap.colour.mid,heatmap.colour.high
#'   Three colours for the diverging gradient when `colour.lut` is `NULL`.
#' @param heatmap.limits Numeric length-2 vector or `NULL`. Limits for the
#'   (shared) colour scale; defaults to the data range across all rows.
#' @param heatmap.group Optional name of a metadata column on a single `GRanges`
#'   `data`, used to split it into one heatmap row per level. Ignored when
#'   `data` is a `GRangesList` or list.
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' # one row
#' trackvizir(tv_example$window) +
#'   track_heatmap(tv_example$gr, "heatmap")
#' # one row per sample
#' samples <- GenomicRanges::GRangesList(s1 = tv_example$gr, s2 = tv_example$gr2)
#' trackvizir(tv_example$window) +
#'   track_heatmap(samples, nbins = 200)
#' @export
track_heatmap <- function(data, track.name = NULL,
  heatmap.colour.low = "#3B4CC0", heatmap.colour.mid = "white",
  heatmap.colour.high = "#B40426", heatmap.limits = NULL,
  heatmap.group = NULL, ...) {
  args <- c(as.list(environment()), list(...))
  multi <- is(data, "GRangesList") ||
    (is.list(data) && !is.data.frame(data)) || !is.null(heatmap.group)
  # A heatmap shows one value per bin, so collapse strands by default.
  if (is.null(args$ignore.strand)) args$ignore.strand <- TRUE
  if (multi) {
    # Many rows over one window: bin by default so the columns line up, and
    # label the rows on the y (dropping only the axis line / ticks).
    if (is.null(args$bin.size) && is.null(args$nbins)) args$nbins <- 100L
    if (is.null(args$y.axis.line.hide)) args$y.axis.line.hide <- TRUE
    if (is.null(args$y.ticks.lines.hide)) args$y.ticks.lines.hide <- TRUE
  } else if (is.null(args$y.axis.hide)) {
    args$y.axis.hide <- TRUE
  }
  prep_track(args, data, "heatmap")
}

build_heatmap <- function(data, ranges, params) {
  is_list <- is(data, "GRangesList") ||
    (is.list(data) && !is.data.frame(data) && !is(data, "GRanges"))
  grp <- params$heatmap.group
  if (is_list || !is.null(grp)) {
    if (is_list) {
      lst <- data
    } else {
      if (!is(data, "GRanges"))
        stop("[track_heatmap] `data` must be a GRanges, GRangesList, or list ",
          "of GRanges", call. = FALSE)
      if (!grp %in% colnames(mcols(data)))
        stop("[track_heatmap] heatmap.group column '", grp,
          "' not found in data", call. = FALSE)
      groupvals <- as.character(mcols(data)[[grp]])
      mcols(data)[[grp]] <- NULL   # not a value column, so the score is found
      lst <- split(data, groupvals)
    }
    # Drop groups with no features on the window's chromosome(s) so one stray
    # group doesn't error the whole track inside the binner.
    win_sn <- unique(as.character(seqnames(ranges)))
    keep <- vapply(as.list(lst), function(g)
      any(as.character(seqnames(g)) %in% win_sn), logical(1))
    if (!all(keep)) {
      warning("[track_heatmap] dropping ", sum(!keep), " group(s) with no ",
        "features on the window's chromosome(s)", call. = FALSE)
      lst <- lst[keep]
    }
    if (!length(lst)) return(.empty_panel(ranges, params, c(0.5, 1.5)))
    # One value per cell, so collapse strands regardless of the global setting.
    params$ignore.strand <- TRUE
    final <- bin_track_data_grlist(lst, ranges, params, "track_heatmap")
    # bin_track_data_grlist only bins, so apply the smoothing / transformation
    # hooks the single-row path gets from prep_track_data, per group.
    if (!is.null(params$bin.smooth.k) && nrow(final))
      final <- do.call(rbind, lapply(
        split(final, factor(final$sample, levels = unique(final$sample))),
        function(d) apply_smoothing(d, params)))
    final <- apply_transformation(final, params)
  } else {
    if (!is(data, "GRanges"))
      stop("[track_heatmap] `data` must be a GRanges, GRangesList, or list ",
        "of GRanges", call. = FALSE)
    final <- prep_track_data(data, ranges, params, "track_heatmap")
    final$sample <- rep("1", nrow(final))   # rep() so an empty slice stays empty
  }
  final <- final[!is.na(final$y), ]
  if (!nrow(final))
    return(.empty_panel(ranges, params, c(0.5, 1.5)))
  if (!"width" %in% names(final))
    final$width <- (end(ranges)[1] - start(ranges)[1]) / max(nrow(final), 1)

  # Map each group to a fixed row, first group on top. `samples` keeps the input
  # order (list / split order; a single GRanges is one row).
  samples <- unique(final$sample)
  N <- length(samples)
  final$yc <- N - match(final$sample, samples) + 1

  lims <- params$heatmap.limits %||% range(final$y, finite = TRUE)
  use_lut <- !is.null(params$colour.lut)
  p <- ggplot(final, aes(.data$x, .data$yc, fill = .data$y)) +
    geom_tile(aes(width = .data$width), height = 1, na.rm = TRUE,
      alpha = params$alpha)
  if (use_lut) {
    p <- p + ggplot2::scale_fill_gradientn(colours = params$colour.lut,
      limits = lims, oob = scales::oob_squish_any, guide = "none")
  } else {
    p <- p + scale_fill_gradient2(
      low  = params$heatmap.colour.low  %||% "#3B4CC0",
      mid  = params$heatmap.colour.mid  %||% "white",
      high = params$heatmap.colour.high %||% "#B40426",
      midpoint = mean(lims), limits = lims,
      oob = scales::oob_squish_any, guide = "none")
  }
  p <- p +
    scale_x_continuous(
      limits = c(start(ranges)[1], end(ranges)[1]), oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion)) +
    scale_y_continuous(expand = c(0, 0), limits = c(0.5, N + 0.5),
      breaks = seq_len(N), labels = rev(samples)) +
    ylab(NULL) +
    theme_bw() +
    build_theme(params)
  if (!is.null(params$aspect.ratio))
    p <- p + theme(aspect.ratio = params$aspect.ratio)
  p
}
