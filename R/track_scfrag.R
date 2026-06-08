#' Single-cell ATAC fragment track (one row per barcode)
#'
#' Plot single-cell ATAC-seq fragments as a per-cell pileup: each row is one
#' cell barcode, and that cell's fragments overlapping the window are drawn as
#' short bars along the x axis. Use [read_scfrag()] to load a 10x fragments file
#' into the `GRanges` (carrying a `barcode` metadata column) this track expects.
#'
#' Pass `scfrag.groups` as a named list mapping a group label to its barcodes to
#' control the row order and grouping: rows are stacked in list order (then by
#' descending fragment count within a group), coloured per group, and each group
#' is labelled down the left. Barcodes not named in any group are dropped.
#' Without `scfrag.groups`, every barcode is its own row, ordered by descending
#' fragment count, in a single colour. Dense windows are capped at
#' `scfrag.max.barcodes` rows (the lowest-count cells drop out, with a message).
#'
#' @inheritParams trackvizir
#' @param data A [GenomicRanges::GRanges] of fragments carrying a `barcode`
#'   metadata column, e.g. from [read_scfrag()].
#' @param track.name Optional label to print beside this track.
#' @param scfrag.groups Optional named list mapping each group label to a
#'   character vector of barcodes. Sets the row order, colours rows by group,
#'   and labels each group; barcodes absent from every group are dropped. `NULL`
#'   (the default) puts each barcode on its own row, ordered by descending
#'   fragment count.
#' @param scfrag.group.colours Optional named character vector mapping group
#'   names to fill colours. `NULL` (the default) uses an evenly spaced hue
#'   palette, or `colour.pos` when there are no groups.
#' @return A `trackvizir.trackData` object.
#' @examples
#' frags <- read_scfrag(data.frame(
#'   chrom = "chr1", start = c(100, 500, 900, 1500, 1700),
#'   end   = c(180, 640, 980, 1620, 1780),
#'   barcode = c("c1", "c2", "c1", "c3", "c2"), count = 1))
#' trackvizir("chr1:1-2000") +
#'   track_scfrag(frags,
#'     scfrag.groups = list(GroupA = c("c1", "c2"), GroupB = "c3"))
#' @export
track_scfrag <- function(data, track.name = NULL,
  scfrag.groups = NULL, scfrag.group.colours = NULL,
  scfrag.row.gap = NULL, scfrag.max.barcodes = NULL,
  scfrag.fragment.min.width = NULL, scfrag.label.hide = NULL,
  scfrag.label.size = NULL, ...) {
  prep_track(c(as.list(environment()), list(...)), data, "scfrag")
}

build_scfrag <- function(data, ranges, params) {
  if (!is(data, "GRanges"))
    stop("[track_scfrag] `data` must be a GRanges", call. = FALSE)
  if (!"barcode" %in% colnames(mcols(data)))
    stop("[track_scfrag] `data` needs a 'barcode' metadata column ",
      "(see read_scfrag())", call. = FALSE)

  # Rows are categorical barcodes, so there is no meaningful y scale.
  params$y.axis.line.hide <- TRUE
  params$y.ticks.lines.hide <- TRUE
  params$y.ticks.labels.outside.hide <- TRUE

  x1 <- start(ranges)[1]
  x2 <- end(ranges)[1]
  sub <- subsetByOverlaps(data, ranges)
  if (!length(sub)) return(.empty_panel(ranges, params, c(0, 1)))

  df <- data.frame(
    start   = pmax(start(sub), x1),
    end     = pmin(end(sub), x2),
    barcode = as.character(mcols(sub)$barcode),
    stringsAsFactors = FALSE)

  # Resolve each barcode's group and the group order.
  groups <- params$scfrag.groups
  bc2grp <- NULL
  if (!is.null(groups)) {
    if (!is.list(groups) || is.null(names(groups)) ||
        any(!nzchar(names(groups))))
      stop("[track_scfrag] `scfrag.groups` must be a named list of barcode ",
        "vectors", call. = FALSE)
    bc2grp <- unlist(lapply(names(groups), function(g)
      stats::setNames(rep(g, length(groups[[g]])), as.character(groups[[g]]))))
    dup <- unique(names(bc2grp)[duplicated(names(bc2grp))])
    if (length(dup))
      warning("[track_scfrag] ", length(dup), " barcode(s) appear in more ",
        "than one group; using the first listed", call. = FALSE)
    in_grp <- df$barcode %in% names(bc2grp)
    if (any(!in_grp))
      message("[track_scfrag] dropped ", sum(!in_grp), " fragment(s) from ",
        "barcodes not listed in `scfrag.groups`")
    df <- df[in_grp, , drop = FALSE]
    if (!nrow(df)) return(.empty_panel(ranges, params, c(0, 1)))
    grp_levels <- names(groups)
  } else {
    grp_levels <- "all"
  }

  # One row per barcode, ordered by group (list order) then descending count.
  cnt <- table(df$barcode)
  bc_info <- data.frame(barcode = names(cnt), n = as.integer(cnt),
    stringsAsFactors = FALSE)
  bc_info$group <- if (is.null(groups)) "all" else bc2grp[bc_info$barcode]
  bc_info$group <- factor(bc_info$group, levels = grp_levels)
  bc_info <- bc_info[order(bc_info$group, -bc_info$n), , drop = FALSE]

  # Cap the number of rows; drop the lowest-count cells overall.
  cap <- params$scfrag.max.barcodes
  if (!is.null(cap) && nrow(bc_info) > cap) {
    keep_bc <- bc_info$barcode[order(-bc_info$n)][seq_len(cap)]
    message("[track_scfrag] ", nrow(bc_info) - cap, " barcode(s) hidden by ",
      "scfrag.max.barcodes = ", cap)
    bc_info <- bc_info[bc_info$barcode %in% keep_bc, , drop = FALSE]
    bc_info <- bc_info[order(bc_info$group, -bc_info$n), , drop = FALSE]
    df <- df[df$barcode %in% keep_bc, , drop = FALSE]
  }
  N <- nrow(bc_info)
  if (!N) return(.empty_panel(ranges, params, c(0, 1)))

  # Map each barcode to a fixed row in [0, 1]; row 1 (first group) sits at top.
  bc_info$row <- seq_len(N)
  ycenter <- stats::setNames(1 - (bc_info$row - 0.5) / N, bc_info$barcode)
  gap  <- params$scfrag.row.gap %||% 0.1
  half <- (1 / N) / 2 * (1 - gap)
  df$yc   <- ycenter[df$barcode]
  df$ymin <- df$yc - half
  df$ymax <- df$yc + half
  df$group <- factor(if (is.null(groups)) "all" else bc2grp[df$barcode],
    levels = grp_levels)

  # Widen fragments narrower than the minimum so they stay visible.
  minw <- params$scfrag.fragment.min.width
  if (!is.null(minw)) {
    grow <- (df$end - df$start) < minw
    if (any(grow)) {
      mid <- (df$start[grow] + df$end[grow]) / 2
      df$start[grow] <- pmax(mid - minw / 2, x1)
      df$end[grow]   <- pmin(mid + minw / 2, x2)
    }
  }

  cols <- .scfrag_colours(grp_levels, params)
  p <- ggplot(df) +
    geom_rect(aes(xmin = .data$start, xmax = .data$end,
        ymin = .data$ymin, ymax = .data$ymax, fill = .data$group),
      colour = NA, alpha = params$alpha) +
    scale_fill_manual(values = cols, guide = "none") +
    scale_x_continuous(limits = c(x1, x2), oob = scales::oob_keep,
      expand = expansion(params$x.scale.expansion)) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, 1),
      breaks = c(0, 1), labels = c(NA, NA), oob = scales::oob_keep) +
    ylab(NULL) +
    theme_bw() +
    build_theme(params)

  if (!is.null(groups) && !isTRUE(params$scfrag.label.hide))
    p <- p + .scfrag_group_labels(bc_info, N, x1, x2, grp_levels, cols, params)
  if (!is.null(params$aspect.ratio))
    p <- p + theme(aspect.ratio = params$aspect.ratio)
  p
}

# Fill colour per group: an explicit named vector wins; otherwise a hue palette
# for grouped data, or colour.pos for the single ungrouped row set.
.scfrag_colours <- function(grp_levels, params) {
  user <- params$scfrag.group.colours
  if (!is.null(user)) {
    miss <- setdiff(grp_levels, names(user))
    if (length(miss))
      stop("[track_scfrag] `scfrag.group.colours` has no colour for: ",
        paste(miss, collapse = ", "), call. = FALSE)
    return(user[grp_levels])
  }
  if (identical(grp_levels, "all"))
    return(stats::setNames(params$colour.pos, "all"))
  stats::setNames(scales::hue_pal()(length(grp_levels)), grp_levels)
}

# Per-group left-edge labels plus thin separators between groups. Rows are
# 1..N top-to-bottom; the boundary below row r sits at y = 1 - r / N.
.scfrag_group_labels <- function(bc_info, N, x1, x2, grp_levels, cols, params) {
  sizes  <- vapply(grp_levels, function(g) sum(bc_info$group == g), integer(1))
  starts <- cumsum(c(0, sizes[-length(sizes)]))
  layers <- list()
  for (i in seq_along(grp_levels)) {
    if (!sizes[i]) next
    mid_row <- starts[i] + (sizes[i] + 1) / 2
    layers <- c(layers, list(annotate("text",
      x = x1 + (x2 - x1) * 0.01, y = 1 - (mid_row - 0.5) / N,
      label = grp_levels[i], hjust = 0, vjust = 0.5,
      size = params$scfrag.label.size %||% 3, colour = cols[[grp_levels[i]]])))
  }
  # Boundaries between groups (deduped and trimmed of the edges; a group
  # emptied by the row cap would otherwise repeat a boundary).
  bnd <- unique(cumsum(sizes))
  bnd <- bnd[bnd > 0 & bnd < N]
  if (length(bnd))
    layers <- c(layers, list(annotate("segment", x = x1, xend = x2,
      y = 1 - bnd / N, yend = 1 - bnd / N, colour = "grey70",
      linewidth = 0.2)))
  layers
}
