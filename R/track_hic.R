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
#' @inheritParams trackvizir
#' @param data A [InteractionSet::GInteractions] of contacts. Each element's
#'   two anchors are the interacting bins; a metadata column (see `score.col`)
#'   holds the contact value.
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' if (requireNamespace("InteractionSet", quietly = TRUE)) {
#'   gi <- read_hic(tv_example$contacts)
#'   trackvizir(tv_example$window) +
#'     track_hic(gi)
#' }
#' @export
track_hic <- function(data, track.name = NULL,
  hic.colour.low = NULL, hic.colour.high = NULL, hic.limits = NULL,
  hic.trans = NULL, hic.trans.pseudo = NULL, hic.max.dist = NULL,
  hic.colour.na = NULL, ...) {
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
  if (!any(keep)) return(.empty_panel(ranges, params, c(0, 1)))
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
  # Keep contacts whose diamond overlaps the window (centre within half a bin of
  # an edge), so the edge half-diamonds render (clipped by the panel) instead of
  # being dropped and leaving the triangle's corners bare.
  inwin <- u >= win1 - half & u <= win2 + half
  if (!is.null(params$hic.max.dist)) inwin <- inwin & v <= params$hic.max.dist
  if (!any(inwin)) return(.empty_panel(ranges, params, c(0, 1)))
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

  # The bin lattice over the window, including bins absent from the data and the
  # partial bins overlapping each edge (whose midpoints can sit just outside the
  # window). The pyramid apex is the largest distance two such bins can span,
  # i.e. the maximum possible contact for this range: sizing to it (rather than
  # the tallest observed contact) keeps the tip in view, and covering every
  # overlapping bin ensures no drawn contact falls outside the triangle.
  # hic.max.dist still caps the height and drops longer-range contacts.
  res <- .hic_resolution(half)
  mids <- if (!is.null(res))
    .hic_grid_mids(min(c(u - v, u + v)), res, win1, win2) else numeric(0)
  win_apex <- if (length(mids) > 1L) (max(mids) - min(mids)) / 2
    else (win2 - win1) / 2

  # Optional fill for empty matrix cells, drawn underneath the contacts so the
  # real diamonds stay on top. NULL hic.colour.na keeps the current look
  # (nothing between contacts); a non-uniform-bin lattice can't be built.
  na_df <- NULL
  if (!is.null(params$hic.colour.na)) {
    if (is.null(res))
      message("[track_hic] hic.colour.na needs roughly uniform bin widths; ",
        "skipping the no-coverage fill")
    else
      na_df <- .hic_empty_cells(mids, res, u, v, win1, win2,
        params$hic.max.dist %||% win_apex)
  }

  ymax <- params$hic.max.dist %||%
    max(win_apex, v + half, if (!is.null(na_df)) na_df$y)

  p <- ggplot(df, aes(.data$x, .data$y, group = .data$group,
      fill = .data$fill))
  if (!is.null(na_df) && nrow(na_df)) {
    p <- p + geom_polygon(data = na_df,
      mapping = aes(.data$x, .data$y, group = .data$group),
      inherit.aes = FALSE, fill = params$hic.colour.na, colour = NA,
      alpha = params$alpha, na.rm = TRUE)
  }
  p <- p + geom_polygon(na.rm = TRUE, colour = NA, alpha = params$alpha)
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
  # Auto-rasterise a large fill so rendering stays fast and the file small.
  # rasterize = NULL (the default) means "auto"; TRUE / FALSE force it on / off
  # (build_track applies the forced-on case). Needs the png package.
  n_poly <- n + if (!is.null(na_df)) nrow(na_df) / 4L else 0
  if (is.null(params$rasterize) && n_poly > 6000L &&
      requireNamespace("png", quietly = TRUE))
    p <- apply_rasterize(p, params$rasterize.dpi %||% 150)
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

# Infer the bin resolution (width) from the per-contact half-widths, requiring
# roughly uniform bins. Returns the width, or NULL when bins vary (so the matrix
# lattice can't be built).
.hic_resolution <- function(half) {
  w <- 2 * half
  res <- stats::median(w)
  if (!is.finite(res) || res <= 0 || any(abs(w - res) > 1e-6 * res))
    return(NULL)
  res
}

# Midpoints of every grid bin that overlaps the window [win1, win2], i.e. whose
# body [m - res/2, m + res/2] intersects it. This includes the partial bins at
# each edge, whose midpoints can sit just outside the window, so the lattice
# covers every bin a drawn contact can use. `m0` is any observed midpoint,
# fixing the grid phase.
.hic_grid_mids <- function(m0, res, win1, win2) {
  first <- m0 + res * ceiling((win1 - res / 2 - m0) / res - 1e-9)
  last  <- m0 + res * floor((win2 + res / 2 - m0) / res + 1e-9)
  if (!is.finite(first) || !is.finite(last) || last < first) return(numeric(0))
  seq(first, last, by = res)
}

# Build the polygon frame for empty Hi-C matrix cells: every bin-pair whose
# contact would fall in the window but carries no recorded contact (including
# pairs that involve bins never seen in the data). `mids` is the window bin
# lattice (see .hic_grid_mids); `u` / `v` are the drawn contacts' genomic centre
# and half-distance; `vmax` caps the cell height. Returns a 4-vertices-per-cell
# data frame, or NULL when there is nothing to draw.
.hic_empty_cells <- function(mids, res, u, v, win1, win2, vmax) {
  nb <- length(mids)
  if (nb < 2L) return(NULL)
  # Largest index gap within the height cap: v = gap * res / 2 <= vmax.
  step_max <- max(0L, as.integer(floor(vmax / res * 2 + 1e-9)))
  # All bin-pairs (a, a + d) for each gap d in 0:step_max, built vectorised (no
  # growing loop) so even a large lattice assembles cheaply. There is no size
  # cap: build_hic rasterises a large fill rather than skipping it.
  ds <- 0:min(step_max, nb - 1L)
  lens <- nb - ds
  a_idx <- sequence(lens)
  b_idx <- a_idx + rep(ds, lens)
  uc <- (mids[a_idx] + mids[b_idx]) / 2
  vc <- (mids[b_idx] - mids[a_idx]) / 2
  # Keep cells within the height cap whose diamond overlaps the window (centre
  # within half a bin of an edge), matching the contacts. This keeps the edge
  # half-diamonds, which the panel then clips to the window.
  keep <- vc <= vmax & uc >= win1 - res / 2 & uc <= win2 + res / 2
  a_idx <- a_idx[keep]; b_idx <- b_idx[keep]; uc <- uc[keep]; vc <- vc[keep]
  # Drop pairs that already carry a contact (so there is no overdraw).
  ref <- mids[1]
  gi <- as.integer(round((mids - ref) / res))
  ci <- as.integer(round((u - v - ref) / res))
  cj <- as.integer(round((u + v - ref) / res))
  present <- paste(pmin(ci, cj), pmax(ci, cj))
  empty <- !(paste(gi[a_idx], gi[b_idx]) %in% present)
  uc <- uc[empty]; vc <- vc[empty]
  n <- length(uc)
  if (!n) return(NULL)
  hf <- res / 2
  data.frame(
    x = as.numeric(rbind(uc - hf, uc,       uc + hf, uc)),
    y = as.numeric(rbind(vc,      vc + hf,  vc,      vc - hf)),
    group = rep(seq_len(n), each = 4L),
    stringsAsFactors = FALSE)
}
