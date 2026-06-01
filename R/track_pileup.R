#' Read-pileup track
#'
#' Draw individual sequencing-read alignments stacked into non-overlapping
#' rows, in the style of a genome-browser pileup. Reads are sorted by genomic
#' start and packed into the lowest free row, so overlapping reads never share a
#' row; plus-strand reads stack above the centre line and minus-strand reads
#' below (the same layout as [track_anno()]). Reads on the `*` strand stack with
#' the plus strand.
#'
#' `data` is either a [GenomicRanges::GRanges], where each element is one read
#' drawn as a solid bar, or a [GenomicAlignments::GAlignments], where spliced /
#' gapped reads (CIGAR `N`) draw their aligned blocks as bars joined by a thin
#' intron line. The `GAlignments` path needs the \pkg{GenomicAlignments}
#' package, a soft (Suggested) dependency.
#'
#' By default the read bars fill their row, so the pileup has no vertical gaps;
#' set `pileup.row.gap` to inset the rows, or `pileup.outline.colour` to outline
#' each read. Deep pileups are randomly thinned per strand to the
#' `pileup.max.rows` target depth so the drawn reads stay representative.
#'
#' @inheritParams track_bar
#' @param data A [GenomicRanges::GRanges] of reads, or a
#'   [GenomicAlignments::GAlignments].
#' @return A `trackvizir.trackData` object.
#' @export
track_pileup <- function(data, track.name = NULL, ...) {
  prep_track(c(as.list(environment()), list(...)), data, "pileup")
}

build_pileup <- function(data, ranges, params) {
  # Pileup panels carry no meaningful y scale, so never show a y axis.
  params$y.axis.line.hide <- TRUE
  params$y.ticks.lines.hide <- TRUE
  params$y.ticks.labels.outside.hide <- TRUE

  norm <- .pileup_normalise(data, ranges)
  if (is.null(norm)) return(.empty_pileup_panel(ranges, params))
  span <- norm$span
  blocks <- norm$blocks

  x1 <- start(ranges)[1]
  x2 <- end(ranges)[1]

  # Per-read span frame (one row per read), clipped to the window. The `*`
  # strand stacks with the plus strand.
  sdf <- data.frame(
    rid    = seq_along(span),
    start  = pmax(start(span), x1),
    end    = pmin(end(span), x2),
    strand = as.character(strand(span)),
    stringsAsFactors = FALSE)
  sdf$strand[sdf$strand == "*"] <- "+"

  # Randomly thin deep pileups per strand to the target depth.
  keep_rid <- .pileup_downsample(sdf, params$pileup.max.rows,
    params$pileup.downsample.seed)
  sdf <- sdf[sdf$rid %in% keep_rid, , drop = FALSE]
  if (!nrow(sdf)) return(.empty_pileup_panel(ranges, params))

  # Stack each strand into lanes (lowest free row), reusing the anno packer.
  buff <- (x2 - x1) * (params$pileup.buffer %||% 0)
  g_p <- sdf[sdf$strand == "+", , drop = FALSE]
  g_m <- sdf[sdf$strand == "-", , drop = FALSE]
  g_p$lane <- .assign_lanes(g_p, buff)
  g_m$lane <- .assign_lanes(g_m, buff)

  # Hard-bound the height: trim any lane past the cap left by downsample
  # overshoot, so the panel never exceeds pileup.max.rows per strand.
  cap <- params$pileup.max.rows
  if (!is.null(cap)) {
    g_p <- g_p[g_p$lane <= cap, , drop = FALSE]
    g_m <- g_m[g_m$lane <= cap, , drop = FALSE]
  }

  # Map lanes to y positions across the band [-h, h] (anno's even spacing):
  # minus lanes fill the lower positions, plus lanes the upper ones, every row
  # the same height `step`. Rects of height `step` then touch with no gap.
  h <- params$pileup.stack.rel.height %||% 0.9
  Lp <- if (nrow(g_p)) max(g_p$lane) else 0L
  Lm <- if (nrow(g_m)) max(g_m$lane) else 0L
  N  <- Lp + Lm
  if (N > 1L) {
    step <- (2 * h) / (N - 1)
    g_p$ypos <- -h + (Lm + g_p$lane - 1) * step
    g_m$ypos <- -h + (Lm - g_m$lane) * step
  } else {
    step <- 2 * h
    g_p$ypos <- rep( h, nrow(g_p))
    g_m$ypos <- rep(-h, nrow(g_m))
  }
  g_p$rowh <- rep(step, nrow(g_p))
  g_m$rowh <- rep(step, nrow(g_m))
  g_all <- rbind(g_p, g_m)

  # Carry each read's y onto its blocks, then drop blocks of reads thinned or
  # trimmed above (no matching span).
  blocks <- blocks[blocks$rid %in% g_all$rid, , drop = FALSE]
  blocks$start <- pmax(blocks$start, x1)
  blocks$end   <- pmin(blocks$end, x2)
  blocks <- blocks[blocks$end >= x1 & blocks$start <= x2, , drop = FALSE]
  m <- match(blocks$rid, g_all$rid)
  blocks$ypos   <- g_all$ypos[m]
  blocks$strand <- g_all$strand[m]
  gap  <- params$pileup.row.gap %||% 0
  half <- (g_all$rowh[m] / 2) * (1 - gap)
  blocks$ymin <- blocks$ypos - half
  blocks$ymax <- blocks$ypos + half

  outline <- params$pileup.outline.colour
  rect_colour <- if (is.null(outline)) NA else outline

  p <- ggplot()
  # Thin intron connector across each read's span (visible only on gapped
  # reads; under the bar otherwise).
  if (nrow(g_all)) {
    p <- p +
      geom_segment(aes(x = .data$start, xend = .data$end,
          y = .data$ypos, yend = .data$ypos),
        data = g_all[g_all$strand == "+", , drop = FALSE], lineend = "butt",
        colour = params$colour.pos, linewidth = params$pileup.gap.size) +
      geom_segment(aes(x = .data$start, xend = .data$end,
          y = .data$ypos, yend = .data$ypos),
        data = g_all[g_all$strand == "-", , drop = FALSE], lineend = "butt",
        colour = params$colour.neg, linewidth = params$pileup.gap.size)
  }
  # Read bodies as lane-height rects (fill the row, no vertical gap by default).
  if (nrow(blocks)) {
    p <- p +
      geom_rect(aes(xmin = .data$start, xmax = .data$end,
          ymin = .data$ymin, ymax = .data$ymax),
        data = blocks[blocks$strand == "+", , drop = FALSE],
        fill = params$colour.pos, colour = rect_colour,
        linewidth = params$pileup.outline.size, alpha = params$alpha) +
      geom_rect(aes(xmin = .data$start, xmax = .data$end,
          ymin = .data$ymin, ymax = .data$ymax),
        data = blocks[blocks$strand == "-", , drop = FALSE],
        fill = params$colour.neg, colour = rect_colour,
        linewidth = params$pileup.outline.size, alpha = params$alpha)
  }
  p <- p +
    scale_y_continuous(expand = c(0, 0), breaks = c(-1, 1),
      limits = c(-1, 1), labels = c(NA, NA), oob = scales::oob_keep) +
    ylab(NULL) +
    scale_x_continuous(expand = expansion(params$x.scale.expansion),
      limits = c(x1, x2), oob = scales::oob_keep) +
    theme_bw() +
    build_theme(params)
  if (!is.null(params$aspect.ratio))
    p <- p + theme(aspect.ratio = params$aspect.ratio)
  p
}

# Normalise either input type to a per-read span GRanges plus a block frame
# (rid, start, end, strand). `rid` indexes into `span`. Returns NULL when
# nothing overlaps the window.
.pileup_normalise <- function(data, ranges) {
  if (is(data, "GAlignments")) {
    if (!requireNamespace("GenomicAlignments", quietly = TRUE))
      stop("[track_pileup] requires the 'GenomicAlignments' package to use a ",
        "GAlignments; install it or pass a GRanges", call. = FALSE)
    sub <- subsetByOverlaps(data, ranges)
    if (!length(sub)) return(NULL)
    span <- GenomicAlignments::granges(sub)
    grl  <- GenomicAlignments::grglist(sub)
    ul   <- unlist(grl, use.names = FALSE)
    rid  <- rep(seq_along(grl), times = S4Vectors::elementNROWS(grl))
    blocks <- data.frame(rid = rid, start = start(ul), end = end(ul),
      strand = as.character(strand(ul)), stringsAsFactors = FALSE)
  } else if (is(data, "GRanges")) {
    sub <- subsetByOverlaps(data, ranges)
    if (!length(sub)) return(NULL)
    span <- sub
    blocks <- data.frame(rid = seq_along(sub), start = start(sub),
      end = end(sub), strand = as.character(strand(sub)),
      stringsAsFactors = FALSE)
  } else {
    stop("[track_pileup] `data` must be a GRanges or GAlignments", call. = FALSE)
  }
  list(span = span, blocks = blocks)
}

# Randomly thin reads per strand so the visible depth stays near `cap`. Keeps
# each read with probability cap/depth where depth is the strand's maximum
# per-base coverage, a representative thin rather than a positional drop.
# Returns the kept read ids. `cap = NULL` keeps every read.
.pileup_downsample <- function(sdf, cap, seed) {
  if (is.null(cap)) return(sdf$rid)
  if (!is.null(seed)) {
    if (exists(".Random.seed", envir = .GlobalEnv)) {
      old <- get(".Random.seed", envir = .GlobalEnv)
      on.exit(assign(".Random.seed", old, envir = .GlobalEnv))
    }
    set.seed(seed)
  }
  keep <- logical(nrow(sdf))
  n_thinned <- 0L
  for (s in c("+", "-")) {
    idx <- which(sdf$strand == s)
    if (!length(idx)) next
    depth <- max(coverage(IRanges(sdf$start[idx], sdf$end[idx])))
    if (depth <= cap) {
      keep[idx] <- TRUE
      next
    }
    sel <- stats::runif(length(idx)) < (cap / depth)
    keep[idx] <- sel
    n_thinned <- n_thinned + sum(!sel)
  }
  if (n_thinned > 0)
    message("[pileup] downsampled ", n_thinned, " read",
      if (n_thinned != 1) "s" else "",
      " to fit pileup.max.rows = ", cap, ".")
  sdf$rid[keep]
}

.empty_pileup_panel <- function(ranges, params) {
  ggplot() +
    scale_y_continuous(expand = c(0, 0), breaks = c(-1, 1),
      limits = c(-1, 1), labels = c(NA, NA), oob = scales::oob_keep) +
    ylab(NULL) +
    scale_x_continuous(expand = expansion(params$x.scale.expansion),
      limits = c(start(ranges)[1], end(ranges)[1]), oob = scales::oob_keep) +
    theme_bw() +
    build_theme(params)
}
