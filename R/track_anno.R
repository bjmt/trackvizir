#' Gene annotation track
#'
#' Draw a gene / exon model track from a [GenomicFeatures::TxDb] object.
#' Plus- and minus-strand features are stacked above and below the centre line
#' respectively. By default one row is drawn per gene, showing a single
#' representative transcript (the longest; see `anno.representative`) rather
#' than a collapsed union of all its isoforms; set `anno.by = "tx"` to draw one
#' row per transcript instead, each with its own exon / intron structure.
#' Features are sorted by genomic start and packed into the lowest
#' free row, so overlapping ones never collide; `anno.max.rows` caps the stack
#' in dense windows. CDS regions are drawn at `anno.exon.size`, UTRs and the
#' connecting introns at the thinner `anno.gene.size`.
#'
#' Direction chevrons (`>` / `<`) are drawn along each feature line by default,
#' spaced automatically from the track's x range; tune them with the
#' `anno.arrow.*` options or turn them off with `anno.arrow.hide = TRUE`.
#'
#' Each feature is labelled by default (the gene id, or the transcript name in
#' `"tx"` mode). Where the label sits
#' is controlled by `anno.text.position` (strand-aware by default, so
#' plus-strand names sit above their line and minus-strand names below), with
#' `anno.text.vjust` / `anno.text.hjust` for fine alignment and
#' `anno.text.hide = TRUE` to turn the labels off. See [trackvizir()] for the
#' full set of `anno.text.*` styling options.
#'
#' @inheritParams trackvizir
#' @param data A [GenomicFeatures::TxDb] object.
#' @param track.name Optional label.
#' @param ... Any global parameter from [trackvizir()] to override for this
#'   track only.
#' @return A `trackvizir.trackData` object.
#' @examples
#' data(tv_example)
#' if (requireNamespace("txdbmaker", quietly = TRUE)) {
#'   txdb <- txdbmaker::makeTxDbFromGRanges(tv_example$feat)
#'   trackvizir(tv_example$window) +
#'     track_anno(txdb)
#' }
#' @export
track_anno <- function(data, track.name = NULL,
  anno.by = NULL, anno.representative = NULL, anno.buffer = NULL,
  anno.exon.size = NULL,
  anno.gene.size = NULL, anno.utr.size = NULL, anno.stack.rel.height = NULL,
  anno.max.rows = NULL, anno.text.hide = NULL, anno.text.size = NULL,
  anno.text.colour = NULL, anno.text.fontface = NULL, anno.text.family = NULL,
  anno.text.position = NULL, anno.text.vjust = NULL, anno.text.hjust = NULL,
  anno.text.offset = NULL, anno.text.column = NULL, anno.arrow.hide = NULL,
  anno.arrow.spacing = NULL, anno.arrow.size = NULL, ...) {
  prep_track(c(as.list(environment()), list(...)), data, "anno")
}

# Horizontal label gap (left / right positions) is this fraction of the
# vertical above / below gap implied by the same anno.text.offset, so one
# default reads well on both the short y axis and the wide x axis.
.SIDE_LABEL_OFFSET_SCALE <- 0.07

build_anno <- function(data, ranges, params) {
  if (!is(data, "TxDb"))
    stop("[anno] Expected a TxDb object", call. = FALSE)

  # Annotation panels carry no meaningful y scale, so never show a y axis (its
  # placeholder breaks would otherwise render as stray "NA" ticks).
  params$y.axis.line.hide <- TRUE
  params$y.ticks.lines.hide <- TRUE
  params$y.ticks.labels.outside.hide <- TRUE

  clip <- function(df) {
    df$start[df$start < start(ranges)] <- start(ranges)
    df$end[df$end > end(ranges)] <- end(ranges)
    df
  }

  # Load the features to draw, one row each: whole genes (default) or
  # individual transcripts when anno.by = "tx". Either way we get a feature
  # data frame keyed by `feat_id`, its exons (grouped by `feat_id`) and a CDS
  # GRanges per feature, so the stacking / drawing below is level-agnostic.
  loaded <- .anno_load(data, ranges, params)
  if (is.null(loaded)) {
    # Nothing in range: render an empty placeholder panel matching the
    # other tracks' x scale.
    return(.empty_panel(ranges, params, c(-1, 1)))
  }
  cds_per_feat <- loaded$cds_per_feat
  noun <- loaded$noun

  g_df <- clip(loaded$fdf)
  e_df <- clip(loaded$edf)
  e_df <- e_df[e_df$end >= start(ranges) & e_df$start <= end(ranges), ]

  # Stacked y positions per strand. Features are sorted by genomic start and
  # packed into the lowest free lane, so overlapping ones never share a row
  # (see .assign_lanes).
  buff <- (end(ranges) - start(ranges)) * params$anno.buffer
  g_p <- g_df[g_df$strand == "+", , drop = FALSE]
  g_m <- g_df[g_df$strand == "-", , drop = FALSE]
  g_p$lane <- .assign_lanes(g_p, buff)
  g_m$lane <- .assign_lanes(g_m, buff)

  # Optional per-strand row cap: drop features whose lane exceeds anno.max.rows
  # so the visible rows stay readable in dense windows. NULL keeps every row.
  cap <- params$anno.max.rows
  if (!is.null(cap)) {
    n_before <- nrow(g_p) + nrow(g_m)
    g_p <- g_p[g_p$lane <= cap, , drop = FALSE]
    g_m <- g_m[g_m$lane <= cap, , drop = FALSE]
    n_hidden <- n_before - (nrow(g_p) + nrow(g_m))
    if (n_hidden > 0)
      message("[anno] ", n_hidden, " ", noun, if (n_hidden != 1) "s" else "",
        " hidden (exceeded anno.max.rows = ", cap, "); raise anno.max.rows ",
        "or narrow the window to show them.")
  }

  # Stack each strand's lanes into the band [-h, h] (see .stack_ypos); the
  # leftover [-1, -h] / [h, 1] margin is headroom for above / below labels.
  h <- params$anno.stack.rel.height %||% 0.6
  st <- .stack_ypos(g_p, g_m, h)
  g_p <- st$g_p; g_m <- st$g_m
  g_p$nlane <- rep(st$Lp, nrow(g_p)); g_p$rowh <- rep(st$step, nrow(g_p))
  g_m$nlane <- rep(st$Lm, nrow(g_m)); g_m$rowh <- rep(st$step, nrow(g_m))
  g_pm <- rbind(g_p, g_m)
  e_df$ypos <- structure(g_pm$ypos, names = g_pm$feat_id)[e_df$group_name]
  # Drop exons whose feature was hidden by the row cap (ypos lookup is NA).
  e_df <- e_df[!is.na(e_df$ypos), , drop = FALSE]

  # Build CDS data frame: for each feature's exons, intersect with that
  # feature's CDS to get the thick portions.
  cds_df_list <- lapply(seq_len(nrow(g_df)), function(i) {
    fid <- g_df$feat_id[i]
    # Skip features dropped by the row cap (absent from g_pm).
    if (is.na(match(fid, g_pm$feat_id))) return(NULL)
    g_exons <- e_df[e_df$group_name == fid, , drop = FALSE]
    if (!nrow(g_exons)) return(NULL)
    cds <- cds_per_feat[[fid]]
    if (!length(cds)) return(NULL)
    e_gr <- GRanges(g_exons$seqnames, IRanges(g_exons$start, g_exons$end),
      strand = g_exons$strand)
    inter <- GenomicRanges::intersect(e_gr, cds, ignore.strand = TRUE)
    if (!length(inter)) return(NULL)
    inter_df <- as.data.frame(inter)
    inter_df <- clip(inter_df)
    inter_df$strand <- as.character(g_df$strand[i])
    inter_df$ypos <- g_pm$ypos[match(fid, g_pm$feat_id)]
    inter_df
  })
  cds_df <- do.call(rbind,
    cds_df_list[!vapply(cds_df_list, is.null, logical(1))])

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
  # Drawn by default; `anno.arrow.hide = TRUE` turns them off. Spacing is in
  # bp: `anno.arrow.spacing = NULL` (the default) derives it from the track's
  # x range via .auto_arrow_spacing(); a numeric value sets it explicitly.
  # Chevrons that fall inside an exon are classified as `exonic` so the
  # exonic batch can render in white *after* the CDS overlay (otherwise
  # the same-strand-color exon / CDS body hides them).
  if (!isTRUE(params$anno.arrow.hide) && nrow(g_pm)) {
    spacing <- params$anno.arrow.spacing %||% .auto_arrow_spacing(ranges)
    chev <- .anno_chevrons(g_pm, spacing, e_df)
  } else {
    chev <- NULL
  }
  asize <- params$anno.arrow.size %||% 0.4
  # Intronic chevrons: drawn now (over the thin gene line, under the
  # CDS overlay) in strand colour. Shrunk to the same vertical extent as the
  # exonic chevrons below so the arrows match the gene-body height instead of
  # towering over it (shrink the open end `y1` toward the convergence point
  # `y2 = y0`; see the exonic block for why both ends are not scaled).
  if (!is.null(chev) && nrow(chev)) {
    intronic <- chev[!chev$exonic, , drop = FALSE]
    if (nrow(intronic)) {
      intronic$y1 <- intronic$y2 + (intronic$y1 - intronic$y2) * 0.5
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
    # Label text was resolved per feature in .anno_load (gene id / transcript
    # name by default, or the requested anno.text.column).
    g_pm$anno_label <- g_pm$feat_label
    y_ext <- 1                              # centre line to panel edge
    x_ext <- end(ranges) - start(ranges)
    off   <- params$anno.text.offset %||% 0
    # Side (left / right) labels sit on the wide x axis, where the same offset
    # fraction reads far larger than the vertical above / below gap. Scale the
    # horizontal gap down so a single anno.text.offset default looks right for
    # both axes.
    off_x <- off * .SIDE_LABEL_OFFSET_SCALE
    gap_frac <- 0.45  # share of a lane's gap an inner label may use
    # Default vertical clearance for above / below labels is carried by vjust,
    # not by a data-unit y nudge. vjust shifts text in units of its own height
    # (a physical distance), so the gap above / below the gene renders the same
    # whether the anno panel ends up tall or short. A data-unit offset, by
    # contrast, would shrink or grow with the panel height (hence the old need
    # to retune anno.text.offset per figure). The gap scales with the gene-body
    # thickness so it still clears a thick CDS, and `anno.text.offset` (default
    # 0) adds an optional data-unit nudge on top; `anno.text.vjust` overrides
    # the whole thing.
    txt_size  <- params$anno.text.size %||% 2
    body_lw   <- params$anno.exon.size %||% 5
    gap_lines <- 0.5 + 0.5 * (body_lw / txt_size)
    add_labels <- function(p, df, place) {
      if (!nrow(df)) return(p)
      mid <- (df$start + df$end) / 2
      # Above/below labels on an inner lane are clamped to a fraction of the
      # gap up to the next line out, so they never overdraw the row above /
      # below. The outermost lane (lane == nlane) keeps the full offset and
      # draws into the [-1, -h] / [h, 1] headroom.
      gap     <- df$rowh
      is_outer <- df$lane == df$nlane
      eff     <- ifelse(is_outer, off * y_ext,
        pmin(off * y_ext, gap_frac * gap))
      df$lx <- switch(place,
        above = mid, below = mid,
        left  = df$start - off_x * x_ext,
        right = df$end   + off_x * x_ext)
      df$ly <- switch(place,
        above = df$ypos + eff,
        below = df$ypos - eff,
        left  = df$ypos, right = df$ypos)
      def_vjust <- switch(place,
        above = -gap_lines, below = 1 + gap_lines, left = 0.5, right = 0.5)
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

# Pack intervals (rows of `df`, each with `$start` / `$end`) into the lowest
# free lane. Genes are processed in genomic-start order; a lane is free for a
# gene when the gene starts at least `buff` bp past that lane's current right
# edge. Returns an integer lane per row (1 = innermost), in `df`'s original
# row order. This is the standard interval-graph lane assignment, so
# overlapping genes are guaranteed distinct lanes.
.assign_lanes <- function(df, buff) {
  n <- nrow(df)
  if (!n) return(integer(0))
  lane <- integer(n)
  lane_end <- numeric(0)   # current right edge per open lane
  for (i in order(df$start, df$end)) {
    free <- which((df$start[i] - buff) >= lane_end)
    k <- if (length(free)) free[1] else length(lane_end) + 1L
    lane[i] <- k
    lane_end[k] <- df$end[i]
  }
  lane
}

# Load the features to draw at the level set by `anno.by`: whole genes (the
# default) or individual transcripts ("tx" / "transcript"). Returns a list
# with a feature data frame `fdf` (one row per feature, carrying `feat_id` and
# the resolved `feat_label`), an exon data frame `edf` (grouped by `feat_id`
# via `group_name`), a `cds_per_feat` list of CDS GRanges keyed by `feat_id`,
# and the `noun` ("gene" / "transcript") used in messages. Returns NULL when
# nothing overlaps the window.
.anno_load <- function(data, ranges, params) {
  by <- params$anno.by %||% "gene"
  if (identical(by, "transcript")) by <- "tx"
  if (identical(by, "tx")) {
    feats <- subsetByOverlaps(
      GenomicFeatures::transcripts(data, columns = c("tx_id", "tx_name")),
      ranges)
    if (!length(feats)) return(NULL)
    fid <- as.character(feats$tx_id)
    natural <- as.character(feats$tx_name)
    blank <- is.na(natural) | !nzchar(natural)
    natural[blank] <- fid[blank]                  # nameless tx -> its id
    label <- .anno_labels(data, fid, params$anno.text.column,
      keytype = "TXID", id_column = "tx_name", natural = natural)
    exons <- GenomicFeatures::exonsBy(data, "tx")[fid]
    cds_all <- GenomicFeatures::cdsBy(data, "tx", use.names = FALSE)
    cds_per_feat <- setNames(lapply(fid, function(id)
      if (id %in% names(cds_all)) cds_all[[id]] else GRanges()), fid)
    noun <- "transcript"
  } else {
    genes_gr <- subsetByOverlaps(GenomicFeatures::genes(data), ranges)
    if (!length(genes_gr)) return(NULL)
    gene_ids <- as.character(genes_gr$gene_id)
    # Show each gene as one representative transcript rather than collapsing
    # every isoform into a union meta-model (which invents an exon / intron
    # structure no real transcript has). "longest" picks the widest-spanning
    # transcript per gene; "first" takes the first in TxDb order.
    how <- params$anno.representative %||% "longest"
    tx_by_gene <- GenomicFeatures::transcriptsBy(data, "gene")
    gene_ids <- gene_ids[gene_ids %in% names(tx_by_gene)]
    if (!length(gene_ids)) return(NULL)
    rep_id <- vapply(gene_ids, function(g) {
      tx <- tx_by_gene[[g]]
      i <- if (identical(how, "first")) 1L else which.max(width(tx))
      as.character(tx$tx_id)[i]
    }, character(1))
    # Representative transcript spans, relabelled to their gene.
    tx_all <- GenomicFeatures::transcripts(data, columns = "tx_id")
    feats <- tx_all[match(rep_id, as.character(tx_all$tx_id))]
    fid <- gene_ids
    label <- .anno_labels(data, fid, params$anno.text.column,
      keytype = "GENEID", id_column = "gene_id", natural = fid)
    # Exons / CDS of the chosen transcript, regrouped under the gene id.
    exons <- GenomicFeatures::exonsBy(data, "tx")[rep_id]
    names(exons) <- fid
    cds_tx <- GenomicFeatures::cdsBy(data, "tx", use.names = FALSE)
    cds_per_feat <- setNames(lapply(rep_id, function(id)
      if (id %in% names(cds_tx)) cds_tx[[id]] else GRanges()), fid)
    noun <- "gene"
  }
  fdf <- as.data.frame(feats)
  fdf$strand <- as.character(fdf$strand)
  fdf$feat_id <- fid
  fdf$feat_label <- label
  edf <- as.data.frame(exons)
  edf$strand <- as.character(edf$strand)
  list(fdf = fdf, edf = edf, cds_per_feat = cds_per_feat, noun = noun)
}

# Resolve the per-feature label text. `column = NULL` (or the level's natural
# id column) uses the `natural` label verbatim (gene id, or transcript name);
# any other value is looked up against the TxDb via AnnotationDbi::mapIds()
# under `keytype`. Features with no value for the column fall back to natural.
.anno_labels <- function(txdb, ids, column, keytype, id_column, natural) {
  ids <- as.character(ids)
  if (is.null(column) || identical(column, id_column)) return(natural)
  mapped <- tryCatch(
    suppressMessages(AnnotationDbi::mapIds(txdb, keys = ids,
      column = column, keytype = keytype, multiVals = "first")),
    error = function(e)
      stop("[anno] could not use anno.text.column '", column, "': ",
        conditionMessage(e), call. = FALSE))
  mapped <- unname(mapped[ids])
  fallback <- is.na(mapped) | !nzchar(mapped)
  mapped[fallback] <- natural[fallback]
  mapped
}

# Default chevron spacing (bp) when `anno.arrow.spacing` is NULL: derived from
# the visible window so the arrow cadence is roughly constant on screen
# regardless of zoom. Targets about ARROWS_PER_WINDOW chevrons across the full
# x range; a manual `anno.arrow.spacing` overrides this.
.auto_arrow_spacing <- function(ranges) {
  ARROWS_PER_WINDOW <- 50
  (end(ranges) - start(ranges) + 1) / ARROWS_PER_WINDOW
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
    hw <- spacing * 0.25  # horizontal half-width in bp
    if (e - s < spacing) {
      # Gene narrower than the spacing: still show its direction with one
      # centred chevron, as long as a whole chevron fits (width = 2 * hw).
      if (e - s < 2 * hw) next
      centres <- (s + e) / 2
    } else {
      centres <- seq(s + spacing / 2, e - spacing / 2, by = spacing)
    }
    if (!length(centres)) next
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
