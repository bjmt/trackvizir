#' Feature-density track
#'
#' Plot how many features fall along the genome: the window is split into bins
#' and each bin's feature count is drawn as a profile. Unlike the other scored
#' tracks, `data` needs no score column; the counts come from
#' `bin.strat = "count"`, the default here (override it, e.g. with
#' `bin.strat = "sum"` and a score column, for a score-weighted density). With
#' no `bin.size` / `nbins`, the window is split into 100 bins.
#'
#' By default every feature is counted together (`ignore.strand = TRUE`, a
#' single profile above the baseline); set `ignore.strand = FALSE` to count the
#' strands separately and draw the minus strand below the baseline. The area is
#' filled down to zero at empty bins (it does not bridge across gaps).
#'
#' (For a per-bin value drawn as a single coloured strip rather than a counted
#' profile, see [track_heatmap()].)
#'
#' @inheritParams track_bar
#' @param density.style One of `"area"` (the default, a filled profile) or
#'   `"line"`. How the per-bin feature counts are drawn.
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' trackvizir(tv_example$window) +
#'   track_density(tv_example$feat, "feature density")
#' @export
track_density <- function(data, track.name = NULL,
  density.style = c("area", "line"), ...) {
  density.style <- match.arg(density.style)
  args <- c(as.list(environment()), list(...))
  # Feature density counts features per bin and needs no score column, and by
  # default counts all features together (one profile). Each default is
  # overridable: bin.strat = "sum" with a score column for a weighted density,
  # ignore.strand = FALSE for a stranded split, or an explicit bin.size/nbins.
  if (is.null(args$bin.strat)) args$bin.strat <- "count"
  if (is.null(args$bin.size) && is.null(args$nbins)) args$nbins <- 100L
  if (is.null(args$ignore.strand)) args$ignore.strand <- TRUE
  prep_track(args, data, "density")
}

build_density <- function(data, ranges, params) {
  if (identical(params$density.style %||% "area", "line"))
    return(build_line(data, ranges, params))
  # Filled count profile. Unlike build_area, keep every bin (including zeros)
  # and split by strand rather than by sign, so the area drops to the baseline
  # at empty bins instead of bridging straight across them.
  final <- prep_track_data(data, ranges, params, "track_density")
  p <- ggplot(final, aes(.data$x, .data$y))
  if (params$zero.line) p <- p + zero_line_layer(ranges, params)
  add_area <- function(p, d, fill) if (!nrow(d)) p else
    p + geom_area(data = d, fill = fill, alpha = params$alpha, na.rm = TRUE)
  p <- add_area(p, final[final$strand != "-", , drop = FALSE], params$colour.pos)
  p <- add_area(p, final[final$strand == "-", , drop = FALSE],
    params$colour.neg %||% params$colour.pos)
  p <- p + scale_x_continuous(
    limits = c(start(ranges)[1], end(ranges)[1]), oob = scales::oob_keep,
    expand = expansion(params$x.scale.expansion))
  build_plot_shell(p, final, params, ranges)
}
