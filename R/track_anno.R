#' Gene annotation track
#'
#' Draw a gene / exon model track from a [GenomicFeatures::TxDb] object.
#' Plus- and minus-strand genes are stacked above and below the centre line
#' respectively. CDS regions are drawn at `anno.exon.size`, UTRs and the
#' connecting introns at the thinner `anno.gene.size`.
#'
#' Each gene is labelled with its `gene_id` by default. Where the label sits
#' is controlled by `anno.text.position` (strand-aware by default, so
#' plus-strand names sit above their line and minus-strand names below), with
#' `anno.text.vjust` / `anno.text.hjust` for fine alignment and
#' `anno.text.hide = TRUE` to turn the labels off. See [trackvizir()] for the
#' full set of `anno.text.*` styling options.
#'
#' @param data A [GenomicFeatures::TxDb] object.
#' @param track.name Optional label.
#' @param ... Any global parameter from [trackvizir()] to override for this
#'   track only.
#' @return A `trackvizir.trackData` object.
#' @export
track_anno <- function(data, track.name = NULL, ...) {
  prep_track(c(as.list(environment()), list(...)), data, "anno")
}

build_anno <- function(data, ranges, params) {
  if (!is(data, "TxDb"))
    stop("[anno] Expected a TxDb object", call. = FALSE)

  data_g <- subsetByOverlaps(GenomicFeatures::genes(data), ranges)
  if (!length(data_g)) {
    # No genes in range: render an empty placeholder panel matching the
    # other tracks' x scale.
    return(.empty_anno_panel(ranges, params))
  }
  data_e <- GenomicFeatures::exonsBy(data, "gene")[data_g$gene_id]
  data_cds <- GenomicFeatures::cdsBy(data, "tx", use.names = FALSE)
  # CDS is keyed by tx_id; collapse per gene via a gene<-tx map.
  tx_by_gene <- GenomicFeatures::transcriptsBy(data, "gene")[data_g$gene_id]
  cds_per_gene <- lapply(tx_by_gene, function(tx) {
    ids <- as.character(tx$tx_id)
    have <- ids[ids %in% names(data_cds)]
    if (!length(have)) GRanges()
    else unlist(GRangesList(data_cds[have]), use.names = FALSE)
  })

  clip <- function(df) {
    df$start[df$start < start(ranges)] <- start(ranges)
    df$end[df$end > end(ranges)] <- end(ranges)
    df
  }

  g_df <- clip(as.data.frame(data_g))
  g_df$strand <- as.character(g_df$strand)
  e_df <- clip(as.data.frame(data_e))
  e_df$strand <- as.character(e_df$strand)
  e_df <- e_df[e_df$end >= start(ranges) & e_df$start <= end(ranges), ]

  # Stacked y positions per strand (genes get vertical slots so overlapping
  # genes don't collide).
  g_p <- g_df[g_df$strand == "+", ]
  g_m <- g_df[g_df$strand == "-", ]
  g_p$ypos <- rep(1, nrow(g_p))
  g_m$ypos <- rep(1, nrow(g_m))
  buff <- (end(ranges) - start(ranges)) * params$anno.buffer
  for (g in list("p", "m")) {
    gdat <- if (g == "p") g_p else g_m
    if (nrow(gdat) > 1) {
      for (i in seq(2, nrow(gdat))) {
        for (j in seq_len(i - 1)) {
          if ((gdat$start[i] - buff) < gdat$end[j])
            gdat$ypos[i] <- gdat$ypos[j] + 1
        }
      }
    }
    if (g == "p") g_p <- gdat else g_m <- gdat
  }
  if (nrow(g_p)) g_p$ypos <- g_p$ypos - 0.5
  if (nrow(g_m)) g_m$ypos <- -(g_m$ypos - 0.5)
  g_pm <- rbind(g_p, g_m)
  # The gene stack occupies a band [-h, h] of the [-1, 1] panel; the
  # leftover [-1, -h] / [h, 1] margin is headroom for above / below labels.
  h <- params$anno.stack.rel.height %||% 0.6
  if (nrow(g_pm)) g_pm$ypos <- norm_fun(g_pm$ypos, -h, h)
  e_df$ypos <- structure(g_pm$ypos, names = g_pm$gene_id)[e_df$group_name]

  # Build CDS data frame: for each gene's exons, intersect with that gene's
  # CDS to get the thick portions.
  cds_df_list <- lapply(seq_len(nrow(g_df)), function(i) {
    gid <- g_df$gene_id[i]
    g_exons <- e_df[e_df$group_name == gid, , drop = FALSE]
    if (!nrow(g_exons)) return(NULL)
    cds <- cds_per_gene[[gid]]
    if (!length(cds)) return(NULL)
    e_gr <- GRanges(g_exons$seqnames, IRanges(g_exons$start, g_exons$end),
      strand = g_exons$strand)
    inter <- GenomicRanges::intersect(e_gr, cds, ignore.strand = TRUE)
    if (!length(inter)) return(NULL)
    inter_df <- as.data.frame(inter)
    inter_df <- clip(inter_df)
    inter_df$ypos <- g_df$ypos_lookup[gid]
    inter_df$strand <- as.character(g_df$strand[i])
    inter_df$ypos <- g_pm$ypos[match(gid, g_pm$gene_id)]
    inter_df
  })
  cds_df <- do.call(rbind, cds_df_list[!vapply(cds_df_list, is.null, logical(1))])

  # Three line widths, drawn back-to-front so the CDS overdraws the UTR
  # which overdraws the gene line:
  #   thin   = anno.gene.size  : whole-gene spanning line (introns show)
  #   medium = anno.utr.size   : exon boxes (visible portion = UTR)
  #   thick  = anno.exon.size  : CDS overlay
  # `anno.utr.size = NULL` defaults to the midpoint between thin + thick
  # so UTRs render thicker than introns but thinner than CDS.
  thin   <- params$anno.gene.size
  thick  <- params$anno.exon.size
  medium <- params$anno.utr.size %||% ((thin + thick) / 2)

  p <- ggplot()
  # Whole-gene thin line (always present).
  if (nrow(g_pm)) {
    p <- p +
      geom_segment(aes(x = .data$start, xend = .data$end,
          y = .data$ypos, yend = .data$ypos),
        data = g_pm[g_pm$strand == "+", , drop = FALSE], lineend = "butt",
        colour = params$colour.pos, linewidth = thin) +
      geom_segment(aes(x = .data$start, xend = .data$end,
          y = .data$ypos, yend = .data$ypos),
        data = g_pm[g_pm$strand == "-", , drop = FALSE], lineend = "butt",
        colour = params$colour.neg, linewidth = thin)
  }
  # Exon boxes at the medium width (UTRs end up at this thickness).
  if (nrow(e_df)) {
    p <- p +
      geom_segment(aes(x = .data$start, xend = .data$end,
          y = .data$ypos, yend = .data$ypos),
        data = e_df[e_df$strand == "+", , drop = FALSE], lineend = "butt",
        colour = params$colour.pos, linewidth = medium) +
      geom_segment(aes(x = .data$start, xend = .data$end,
          y = .data$ypos, yend = .data$ypos),
        data = e_df[e_df$strand == "-", , drop = FALSE], lineend = "butt",
        colour = params$colour.neg, linewidth = medium)
  }
  # Direction chevrons along the whole-gene line. Each chevron is two
  # short geom_segment strokes forming a ">" (+ strand) or "<" (-).
  # `anno.arrow.spacing` is in bp; NULL keeps the default look.
  # Chevrons that fall inside an exon are classified as `exonic` so the
  # exonic batch can render in white *after* the CDS overlay (otherwise
  # the same-strand-color exon / CDS body hides them).
  if (!is.null(params$anno.arrow.spacing) && nrow(g_pm)) {
    chev <- .anno_chevrons(g_pm, params$anno.arrow.spacing, e_df)
  } else {
    chev <- NULL
  }
  asize <- params$anno.arrow.size %||% 0.4
  # Intronic chevrons: drawn now (over the thin gene line, under the
  # CDS overlay) in strand colour.
  if (!is.null(chev) && nrow(chev)) {
    intronic <- chev[!chev$exonic, , drop = FALSE]
    if (nrow(intronic)) {
      p <- p +
        geom_segment(aes(x = .data$x1, y = .data$y1,
            xend = .data$x2, yend = .data$y2),
          data = intronic[intronic$strand == "+", , drop = FALSE],
          colour = params$colour.pos, linewidth = asize,
          lineend = "round") +
        geom_segment(aes(x = .data$x1, y = .data$y1,
            xend = .data$x2, yend = .data$y2),
          data = intronic[intronic$strand == "-", , drop = FALSE],
          colour = params$colour.neg, linewidth = asize,
          lineend = "round")
    }
  }
  # CDS overlay at the thick width. When no CDS exist in the TxDb (e.g.
  # synthetic models without explicit CDS), fall back to drawing exons at
  # the thick width so the track still distinguishes exons visually.
  if (!is.null(cds_df) && nrow(cds_df)) {
    p <- p +
      geom_segment(aes(x = .data$start, xend = .data$end,
          y = .data$ypos, yend = .data$ypos),
        data = cds_df[cds_df$strand == "+", , drop = FALSE], lineend = "butt",
        colour = params$colour.pos, linewidth = thick) +
      geom_segment(aes(x = .data$start, xend = .data$end,
          y = .data$ypos, yend = .data$ypos),
        data = cds_df[cds_df$strand == "-", , drop = FALSE], lineend = "butt",
        colour = params$colour.neg, linewidth = thick)
  } else if (nrow(e_df)) {
    # No CDS in TxDb: thick-render all exons (back-compat).
    p <- p +
      geom_segment(aes(x = .data$start, xend = .data$end,
          y = .data$ypos, yend = .data$ypos),
        data = e_df[e_df$strand == "+", , drop = FALSE], lineend = "butt",
        colour = params$colour.pos, linewidth = thick) +
      geom_segment(aes(x = .data$start, xend = .data$end,
          y = .data$ypos, yend = .data$ypos),
        data = e_df[e_df$strand == "-", , drop = FALSE], lineend = "butt",
        colour = params$colour.neg, linewidth = thick)
  }
  # Exonic chevrons: drawn last so they sit on top of the UTR / CDS
  # rectangles. Render in white so they pop against the strand-coloured
  # body. Half the panel-y extent of the intronic chevrons since the
  # exon / CDS body covers a narrower vertical band.
  if (!is.null(chev) && nrow(chev)) {
    exonic <- chev[chev$exonic, , drop = FALSE]
    if (nrow(exonic)) {
      # Shrink the open end (`y1`) toward the convergence point
      # (`y2 = y0` for every stroke by construction in
      # `.anno_chevrons`) so the chevron stays inside the exon / CDS
      # thickness while still meeting at a point on the gene line.
      # Scaling both endpoints toward each stroke's midpoint would
      # tear the chevron into two disconnected halves at y0.
      exonic$y1 <- exonic$y2 + (exonic$y1 - exonic$y2) * 0.5
      p <- p +
        geom_segment(aes(x = .data$x1, y = .data$y1,
            xend = .data$x2, yend = .data$y2),
          data = exonic, colour = "white", linewidth = asize,
          lineend = "round")
    }
  }
  # Gene-name labels. Drawn on by default; `anno.text.hide = TRUE` skips
  # them. Placement is justification-driven, so labels never clip awkwardly
  # near the panel edges. `anno.text.position` chooses the x anchor and a
  # natural vjust/hjust; `anno.text.vjust` / `anno.text.hjust` override that
  # alignment, and `anno.text.offset` adds a gap between the label and the
  # gene (fraction of panel height for above/below, of window width for
  # left/right).
  if (!isTRUE(params$anno.text.hide) && nrow(g_pm)) {
    g_pm$anno_label <- .anno_labels(data, g_pm$gene_id,
      params$anno.text.column %||% "gene_id")
    y_ext <- 1                              # centre line to panel edge
    x_ext <- end(ranges) - start(ranges)
    off   <- params$anno.text.offset %||% 0
    add_labels <- function(p, df, place) {
      if (!nrow(df)) return(p)
      mid <- (df$start + df$end) / 2
      df$lx <- switch(place,
        above = mid, below = mid,
        left  = df$start - off * x_ext,
        right = df$end   + off * x_ext)
      df$ly <- switch(place,
        above = df$ypos + off * y_ext,
        below = df$ypos - off * y_ext,
        left  = df$ypos, right = df$ypos)
      def_vjust <- switch(place, above = 0, below = 1, left = 0.5, right = 0.5)
      def_hjust <- switch(place, above = 0.5, below = 0.5, left = 1, right = 0)
      p + geom_text(aes(x = .data$lx, y = .data$ly, label = .data$anno_label),
        data = df,
        size = params$anno.text.size %||% 2,
        colour = params$anno.text.colour %||% "black",
        family = params$anno.text.family %||% "sans",
        fontface = params$anno.text.fontface %||% "plain",
        vjust = params$anno.text.vjust %||% def_vjust,
        hjust = params$anno.text.hjust %||% def_hjust,
        alpha = params$alpha, na.rm = TRUE)
    }
    pos <- params$anno.text.position %||% "strand"
    if (identical(pos, "strand")) {
      p <- add_labels(p, g_pm[g_pm$strand == "+", , drop = FALSE], "above")
      p <- add_labels(p, g_pm[g_pm$strand == "-", , drop = FALSE], "below")
    } else {
      p <- add_labels(p, g_pm, pos)
    }
  }
  p <- p +
    scale_y_continuous(expand = c(0, 0), breaks = c(-1, 1),
      limits = c(-1, 1), labels = c(NA, NA), oob = scales::oob_keep) +
    ylab(NULL) +
    scale_x_continuous(expand = expansion(params$x.scale.expansion),
      limits = c(start(ranges), end(ranges)), oob = scales::oob_keep) +
    theme_bw() +
    build_theme(params) +
    # Let labels nudged past the gene band draw into the margin instead of
    # being clipped at the panel edge (paired with oob_keep above so the
    # scale does not censor them first).
    coord_cartesian(clip = "off")
  if (!is.null(params$aspect.ratio))
    p <- p + theme(aspect.ratio = params$aspect.ratio)
  p
}

# Resolve the per-gene label text. `column = "gene_id"` (the default) uses
# the gene id verbatim; any other value is looked up against the TxDb via
# AnnotationDbi::mapIds() (keyed on GENEID, first value per gene). Genes
# with no value for the column fall back to their gene_id.
.anno_labels <- function(txdb, gene_ids, column) {
  gene_ids <- as.character(gene_ids)
  if (identical(column, "gene_id")) return(gene_ids)
  mapped <- tryCatch(
    suppressMessages(AnnotationDbi::mapIds(txdb, keys = gene_ids,
      column = column, keytype = "GENEID", multiVals = "first")),
    error = function(e)
      stop("[anno] could not use anno.text.column '", column, "': ",
        conditionMessage(e), call. = FALSE))
  mapped <- unname(mapped[gene_ids])
  fallback <- is.na(mapped) | !nzchar(mapped)
  mapped[fallback] <- gene_ids[fallback]
  mapped
}

# For each gene in `g_pm`, generate chevron tick positions every
# `spacing` bp and emit two short segments per chevron. The result is a
# long-format data.frame with one row per stroke:
# (x1, y1, x2, y2, strand, exonic). When `e_df` is supplied, each
# chevron's chevron-centre x is classified as `exonic = TRUE` if it
# falls inside any exon on the same strand. Half-width is 25% of
# spacing in bp; half-height is fixed at 0.08 panel y units (the anno
# panel spans y = -1 .. 1).
.anno_chevrons <- function(g_pm, spacing, e_df = NULL) {
  out <- list()
  hh <- 0.08  # vertical half-height in panel y units
  for (i in seq_len(nrow(g_pm))) {
    s   <- g_pm$start[i]
    e   <- g_pm$end[i]
    str <- g_pm$strand[i]
    y0  <- g_pm$ypos[i]
    if (e - s < spacing) next
    centres <- seq(s + spacing / 2, e - spacing / 2, by = spacing)
    if (!length(centres)) next
    hw <- spacing * 0.25  # horizontal half-width in bp
    is_exonic <- .points_in_exons(centres, str, e_df)
    # ">" for + strand: two strokes meeting at the right point.
    # "<" for - strand: two strokes meeting at the left point.
    if (identical(str, "+")) {
      out[[length(out) + 1]] <- data.frame(
        x1 = c(centres - hw, centres - hw),
        y1 = c(rep(y0 + hh, length(centres)),
               rep(y0 - hh, length(centres))),
        x2 = c(centres,      centres),
        y2 = c(rep(y0,        length(centres)),
               rep(y0,        length(centres))),
        strand = "+",
        exonic = rep(is_exonic, 2L))
    } else {
      out[[length(out) + 1]] <- data.frame(
        x1 = c(centres + hw, centres + hw),
        y1 = c(rep(y0 + hh, length(centres)),
               rep(y0 - hh, length(centres))),
        x2 = c(centres,      centres),
        y2 = c(rep(y0,        length(centres)),
               rep(y0,        length(centres))),
        strand = "-",
        exonic = rep(is_exonic, 2L))
    }
  }
  if (!length(out)) return(data.frame(x1 = double(), y1 = double(),
    x2 = double(), y2 = double(), strand = character(),
    exonic = logical()))
  do.call(rbind, out)
}

# Vector predicate: is each point x in any exon on the same strand?
# Returns a logical vector of length(centres). e_df may be NULL or
# empty - in which case nothing is exonic.
.points_in_exons <- function(centres, strand, e_df) {
  if (is.null(e_df) || !nrow(e_df))
    return(rep(FALSE, length(centres)))
  sel <- e_df$strand == strand
  if (!any(sel)) return(rep(FALSE, length(centres)))
  starts <- e_df$start[sel]
  ends   <- e_df$end[sel]
  vapply(centres, function(p) any(p >= starts & p <= ends),
    logical(1))
}

.empty_anno_panel <- function(ranges, params) {
  ggplot() +
    scale_y_continuous(expand = c(0, 0), breaks = c(-1, 1),
      limits = c(-1, 1), labels = c(NA, NA), oob = scales::oob_keep) +
    ylab(NULL) +
    scale_x_continuous(expand = expansion(params$x.scale.expansion),
      limits = c(start(ranges), end(ranges)), oob = scales::oob_keep) +
    theme_bw() +
    build_theme(params)
}
