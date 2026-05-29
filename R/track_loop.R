#' Loop / arc-connection track
#'
#' Draw arc connections between paired genomic positions. Each element
#' of `data` is one loop: its `start()` and `end()` are the two anchor
#' x-positions, and an arc is drawn between them. Arcs spring from
#' either the bottom or top edge of the panel via `loop.anchor`. Use
#' for Hi-C / ChIA-PET loops, enhancer-promoter links, or any pairwise
#' interaction laid out along a genomic axis.
#'
#' Per-loop colour, line width, and alpha can be driven from `mcols()`
#' columns named by `loop.colour.col`, `loop.size.col`, and
#' `loop.alpha.col`. When those are `NULL` (the default), every loop
#' uses the global `loop.colour` / `loop.size` / `loop.alpha`.
#'
#' @param data A [GenomicRanges::GRanges] where each element is one
#'   loop. `start()` / `end()` mark the two anchor positions. Optional
#'   metadata columns can drive per-loop styling (see
#'   `loop.colour.col`, `loop.size.col`, `loop.alpha.col` in
#'   [trackvizir()]).
#' @param track.name Optional label.
#' @param ... Any global parameter from [trackvizir()] to override for
#'   this track only.
#' @return A `trackvizir.trackData` object.
#' @export
track_loop <- function(data, track.name = NULL, ...) {
  prep_track(c(as.list(environment()), list(...)), data, "loop")
}

build_loop <- function(data, ranges, params) {
  if (!is(data, "GRanges"))
    stop("[track_loop] `data` must be a GRanges", call. = FALSE)

  sub <- subsetByOverlaps(data, ranges)
  if (!length(sub)) return(.empty_loop_panel(ranges, params))

  # Resolve per-loop aesthetics from mcols when the corresponding
  # *.col is set; otherwise fall back to the global scalar.
  resolve <- function(col_name, default, n, where) {
    if (is.null(col_name)) return(rep(default, n))
    if (!col_name %in% colnames(mcols(sub)))
      stop("[track_loop] `", where, "` = '", col_name,
        "' but no such column in mcols(data)", call. = FALSE)
    vals <- mcols(sub)[[col_name]]
    if (length(vals) != n)
      stop("[track_loop] mcols column '", col_name,
        "' length does not match number of loops", call. = FALSE)
    vals
  }
  n_loops <- length(sub)
  cols <- resolve(params$loop.colour.col, params$loop.colour, n_loops,
    "loop.colour.col")
  szs  <- resolve(params$loop.size.col,   params$loop.size,   n_loops,
    "loop.size.col")
  als  <- resolve(params$loop.alpha.col,  params$loop.alpha,  n_loops,
    "loop.alpha.col")

  x1 <- start(sub)
  x2 <- end(sub)
  h  <- params$loop.height
  n_samples <- as.integer(params$loop.n)
  t <- seq(0, 1, length.out = n_samples)
  parab <- 4 * h * t * (1 - t)
  y_curve <- if (identical(params$loop.anchor, "top")) 1 - parab else parab

  # Long-format frame: rows ordered loop-major (loop 1's n_samples
  # points first, then loop 2's, ...). Keeping every column on the
  # same ordering is what `geom_path(group = group)` needs.
  xs <- unlist(lapply(seq_len(n_loops),
    function(j) x1[j] + (x2[j] - x1[j]) * t))
  df <- data.frame(
    x = xs,
    y = rep(y_curve, times = n_loops),
    group = rep(seq_len(n_loops), each = n_samples),
    colour = rep(cols, each = n_samples),
    size   = rep(szs,  each = n_samples),
    alpha  = rep(als,  each = n_samples),
    stringsAsFactors = FALSE
  )

  p <- ggplot(df, aes(x = .data$x, y = .data$y, group = .data$group,
      colour = .data$colour, linewidth = .data$size,
      alpha = .data$alpha)) +
    geom_path(linetype = params$loop.linetype, na.rm = TRUE) +
    scale_colour_identity() +
    ggplot2::scale_linewidth_identity() +
    scale_alpha_identity() +
    scale_x_continuous(limits = c(start(ranges)[1], end(ranges)[1]),
      oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion)) +
    scale_y_continuous(expand = c(0, 0), breaks = c(0, 1),
      limits = c(0, 1), labels = c(NA, NA),
      oob = scales::oob_keep) +
    ylab(NULL) +
    theme_bw() +
    build_theme(params)
  if (!is.null(params$aspect.ratio))
    p <- p + theme(aspect.ratio = params$aspect.ratio)
  p
}

.empty_loop_panel <- function(ranges, params) {
  ggplot() +
    scale_y_continuous(expand = c(0, 0), breaks = c(0, 1),
      limits = c(0, 1), labels = c(NA, NA)) +
    ylab(NULL) +
    scale_x_continuous(expand = expansion(params$x.scale.expansion),
      limits = c(start(ranges)[1], end(ranges)[1])) +
    theme_bw() +
    build_theme(params)
}
