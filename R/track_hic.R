#' Hi-C contact track (45-degree triangle)
#'
#' Draw a Hi-C contact matrix as the standard genome-browser "pyramid":
#' each interaction is a diamond beneath the linear genome, placed at the
#' midpoint of its two anchors with a height proportional to the genomic
#' distance between them, and filled by interaction strength.
#'
#' `data` is a [InteractionSet::GInteractions] where each element is one
#' contact between two anchor bins. The contact value is taken from the
#' `mcols()` column named by `score.col` (the first metadata column when
#' `score.col` is `NULL`). Counts are heavy-tailed, so `hic.trans` can apply
#' a log transform before the values are mapped to colour.
#'
#' This track needs the \pkg{InteractionSet} package, which is a soft
#' (Suggested) dependency; install it to use `track_hic()`.
#'
#' @inheritParams track_bar
#' @param data A [InteractionSet::GInteractions] of contacts. Each element's
#'   two anchors are the interacting bins; a metadata column (see `score.col`)
#'   holds the contact value.
#' @return A `trackvizir.trackData` object.
#' @export
track_hic <- function(data, track.name = NULL, ...) {
  args <- c(as.list(environment()), list(...))
  if (is.null(args$y.axis.hide)) args$y.axis.hide <- TRUE
  prep_track(args, data, "hic")
}

build_hic <- function(data, ranges, params) {
  if (!requireNamespace("InteractionSet", quietly = TRUE))
    stop("[track_hic] requires the 'InteractionSet' package; install it to ",
      "use this track", call. = FALSE)
  if (!is(data, "GInteractions"))
    stop("[track_hic] `data` must be a GInteractions", call. = FALSE)

  a1 <- InteractionSet::anchors(data, type = "first")
  a2 <- InteractionSet::anchors(data, type = "second")

  # Keep contacts whose anchors both overlap the window, so the diamond
  # actually belongs in the panel.
  keep <- countOverlaps(a1, ranges) > 0L & countOverlaps(a2, ranges) > 0L
  if (!any(keep)) return(.empty_hic_panel(ranges, params))
  a1 <- a1[keep]
  a2 <- a2[keep]
  sub <- data[keep]

  # Per-contact anchor midpoints and bin width. a <= b orders the anchors so
  # the triangle springs upward regardless of how the contact was stored.
  m1 <- (start(a1) + end(a1)) / 2
  m2 <- (start(a2) + end(a2)) / 2
  a <- pmin(m1, m2)
  b <- pmax(m1, m2)
  w <- (width(a1) + width(a2)) / 2
  half <- w / 2
  u <- (a + b) / 2          # genomic centre along the track
  v <- (b - a) / 2          # height ~ genomic distance

  vals <- .hic_values(sub, params)

  win1 <- start(ranges)[1]
  win2 <- end(ranges)[1]
  inwin <- u >= win1 & u <= win2
  if (!is.null(params$hic.max.dist)) inwin <- inwin & v <= params$hic.max.dist
  if (!any(inwin)) return(.empty_hic_panel(ranges, params))
  u <- u[inwin]; v <- v[inwin]; half <- half[inwin]; vals <- vals[inwin]

  n <- length(u)
  # Four vertices per diamond, contact-major: left, top, right, bottom.
  vx <- as.numeric(rbind(u - half, u,        u + half, u))
  vy <- as.numeric(rbind(v,        v + half,  v,       v - half))
  df <- data.frame(
    x = vx,
    y = vy,
    group = rep(seq_len(n), each = 4L),
    fill = rep(vals, each = 4L),
    stringsAsFactors = FALSE
  )

  lims <- params$hic.limits %||% range(df$fill, finite = TRUE)
  ymax <- params$hic.max.dist %||% max(v + half)

  p <- ggplot(df, aes(.data$x, .data$y, group = .data$group,
      fill = .data$fill)) +
    geom_polygon(na.rm = TRUE, colour = NA, alpha = params$alpha)
  if (!is.null(params$colour.lut)) {
    # Arbitrary user palette (e.g. magma, a custom ramp).
    p <- p + ggplot2::scale_fill_gradientn(colours = params$colour.lut,
      limits = lims, oob = scales::oob_squish_any, guide = "none")
  } else if (!is.null(params$hic.colour.low) ||
             !is.null(params$hic.colour.high)) {
    # Opt-in two-colour gradient when either endpoint is set.
    p <- p + ggplot2::scale_fill_gradient(
      low  = params$hic.colour.low  %||% "white",
      high = params$hic.colour.high %||% "#B40426",
      limits = lims, oob = scales::oob_squish_any, guide = "none")
  } else {
    # Default: viridis, a perceptually uniform sequential scale.
    p <- p + ggplot2::scale_fill_viridis_c(
      limits = lims, oob = scales::oob_squish_any, guide = "none")
  }
  p <- p +
    scale_x_continuous(limits = c(win1, win2), oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion)) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, ymax),
      breaks = c(0, ymax), labels = c(NA, NA), oob = scales::oob_keep) +
    ylab(NULL) +
    theme_bw() +
    build_theme(params)
  if (!is.null(params$aspect.ratio))
    p <- p + theme(aspect.ratio = params$aspect.ratio)
  p
}

# Pull contact values from the score.col column (first mcols column when
# NULL), then apply the optional log transform with a pseudocount.
.hic_values <- function(gi, params) {
  md <- mcols(gi)
  if (is.null(md) || !ncol(md))
    stop("[track_hic] `data` has no metadata column to use as the contact ",
      "value", call. = FALSE)
  col <- params$score.col
  if (is.null(col)) {
    col <- colnames(md)[1]
  } else if (!col %in% colnames(md)) {
    stop("[track_hic] `score.col` = '", col,
      "' but no such column in mcols(data)", call. = FALSE)
  }
  vals <- as.numeric(md[[col]])
  tr <- params$hic.trans
  if (!is.null(tr)) {
    pseudo <- params$hic.trans.pseudo %||% 1
    f <- switch(tr, log10 = log10, log2 = log2, log = log)
    vals <- f(vals + pseudo)
  }
  vals
}

.empty_hic_panel <- function(ranges, params) {
  ggplot() +
    scale_y_continuous(expand = c(0, 0), breaks = c(0, 1),
      limits = c(0, 1), labels = c(NA, NA)) +
    ylab(NULL) +
    scale_x_continuous(expand = expansion(params$x.scale.expansion),
      limits = c(start(ranges)[1], end(ranges)[1])) +
    theme_bw() +
    build_theme(params)
}
