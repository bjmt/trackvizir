# Overlap-aware row stacking in track_anno.

# Synthetic TxDb: three single-exon genes on the + strand. The gene_ids are
# named so their lexical order (g1, g2, g3, the order genes() returns) is *not*
# their genomic-start order, which exercises the start-sort in .assign_lanes.
#   g3 (A): 1000-4000   lane 1
#   g1 (B): 3000-6000   overlaps A  -> lane 2
#   g2 (C): 8000-9000   overlaps nothing -> reuses lane 1
make_stack_txdb <- function() {
  skip_if_not_installed("txdbmaker")
  feat <- GRanges("chr1",
    IRanges(start = c(1000, 1000, 1000, 3000, 3000, 3000, 8000, 8000, 8000),
            end   = c(4000, 4000, 4000, 6000, 6000, 6000, 9000, 9000, 9000)),
    strand = "+",
    type = rep(c("gene", "mRNA", "exon"), 3),
    ID   = c("g3", "tx3", "e3", "g1", "tx1", "e1", "g2", "tx2", "e2"))
  feat$Parent <- IRanges::CharacterList(
    character(0), "g3", "tx3",
    character(0), "g1", "tx1",
    character(0), "g2", "tx2")
  GenomeInfoDb::seqlengths(feat) <- c(chr1 = 10000)
  suppressWarnings(txdbmaker::makeTxDbFromGRanges(feat))
}

stack_panel <- function(txdb, ...) {
  r <- GRanges("chr1", IRanges(1, 10000))
  GenomeInfoDb::seqlengths(r) <- c(chr1 = 10000)
  tp <- build_tracks(trackvizir(r, ...) + track_anno(txdb))
  tp$Plots[[1]][[1]]
}

# Imbalanced strands: three overlapping + genes (3 lanes) and two overlapping
# - genes (2 lanes), with distinct starts so each is addressable by seg_y_at.
make_imbalanced_txdb <- function() {
  skip_if_not_installed("txdbmaker")
  g <- data.frame(
    id = c("pA", "pB", "pC", "mA", "mB"),
    s  = c(1000, 2000, 3000, 4000, 5000),
    e  = c(8000, 8000, 8000, 9000, 9000),
    strand = c("+", "+", "+", "-", "-"),
    stringsAsFactors = FALSE)
  feat <- GRanges("chr1",
    IRanges(rep(g$s, each = 3), rep(g$e, each = 3)),
    strand = rep(g$strand, each = 3),
    type = rep(c("gene", "mRNA", "exon"), nrow(g)),
    ID = as.vector(rbind(g$id, paste0("tx_", g$id), paste0("e_", g$id))))
  par <- vector("list", 3 * nrow(g))
  for (i in seq_len(nrow(g))) {
    par[[3 * i - 2]] <- character(0)
    par[[3 * i - 1]] <- g$id[i]
    par[[3 * i]]     <- paste0("tx_", g$id[i])
  }
  feat$Parent <- IRanges::CharacterList(par)
  GenomeInfoDb::seqlengths(feat) <- c(chr1 = 10000)
  suppressWarnings(txdbmaker::makeTxDbFromGRanges(feat))
}

# y values of every gene-body segment that starts exactly at `s`. The thin
# gene line, the exon box and the thick exon overlay all share that y, so the
# rounded set collapses to a single value per gene.
seg_y_at <- function(p, s) {
  segs <- which(vapply(p$layers,
    function(l) inherits(l$geom, "GeomSegment"), logical(1)))
  ys <- unlist(lapply(segs, function(i) {
    d <- ggplot2::layer_data(p, i)
    if (!nrow(d) || is.null(d$x)) return(numeric(0))
    x <- suppressWarnings(as.numeric(d$x))
    d$y[!is.na(x) & round(x) == s]
  }))
  unique(round(ys, 6))
}

# y values of every gene-name label.
label_ys <- function(p) {
  tl <- which(vapply(p$layers,
    function(l) inherits(l$geom, "GeomText"), logical(1)))
  sort(unname(round(unlist(lapply(tl,
    function(i) ggplot2::layer_data(p, i)$y)), 6)))
}

test_that("overlapping genes get distinct rows, non-overlapping share a row", {
  p <- stack_panel(make_stack_txdb())
  yA <- seg_y_at(p, 1000)   # lane 1
  yB <- seg_y_at(p, 3000)   # lane 2 (overlaps A)
  yC <- seg_y_at(p, 8000)   # lane 1 (reuses A's lane)
  expect_length(yA, 1L)
  expect_length(yB, 1L)
  expect_length(yC, 1L)
  expect_equal(yA, yC)        # same lane -> same y
  expect_false(isTRUE(all.equal(yA, yB)))   # overlap -> different y
  # Only + genes here, so the two rows spread evenly across the whole band:
  # outermost lane at +h (0.6 default), the other at -h.
  expect_setequal(c(yA, yB), c(-0.6, 0.6))
})

test_that("a lone gene per strand still sits at +/- the stack height", {
  # A window holding only gene C: lane 1 of 1 -> outermost -> +h.
  r <- GRanges("chr1", IRanges(7000, 9500))
  GenomeInfoDb::seqlengths(r) <- c(chr1 = 10000)
  tp <- build_tracks(trackvizir(r) + track_anno(make_stack_txdb()))
  p <- tp$Plots[[1]][[1]]
  expect_equal(seg_y_at(p, 8000), 0.6)
})

test_that("rows are the same height when strands have unequal lane counts", {
  # 3 + lanes vs 2 - lanes: the separator shifts off centre so every row is
  # the same height instead of each strand cramming into a fixed half.
  p <- stack_panel(make_imbalanced_txdb(), anno.arrow.hide = TRUE)
  py <- sort(c(seg_y_at(p, 1000), seg_y_at(p, 2000), seg_y_at(p, 3000)))
  my <- sort(c(seg_y_at(p, 4000), seg_y_at(p, 5000)))
  # h = 0.6 default, 5 rows evenly spaced across [-h, h] -> step 2*0.6/4 = 0.3,
  # the same on both strands and across the strand boundary (no double gap).
  expect_equal(diff(py), c(0.3, 0.3))     # uniform + spacing
  expect_equal(diff(my), 0.3)             # same - spacing
  expect_equal(my[1], -0.6)               # bottom - lane on -h
  expect_equal(py[3], 0.6)                # top + lane on +h
  expect_equal(py[1] - my[2], 0.3)        # boundary gap == row step too
})

test_that("anno.max.rows caps the stack and drops overflow genes", {
  expect_message(
    p <- stack_panel(make_stack_txdb(), anno.max.rows = 1),
    "hidden")
  # B (lane 2) is dropped; A and C remain on the single kept lane at +h.
  expect_length(seg_y_at(p, 3000), 0L)
  expect_equal(seg_y_at(p, 1000), 0.6)
  expect_equal(seg_y_at(p, 8000), 0.6)
})

test_that("no anno.max.rows message when nothing is hidden", {
  expect_no_message(stack_panel(make_stack_txdb(), anno.max.rows = 5))
})

test_that("inner-lane labels anchor on their gene line and float clear", {
  p <- stack_panel(make_stack_txdb())
  lines <- sort(c(seg_y_at(p, 1000), seg_y_at(p, 3000)))   # inner, outer
  labs  <- label_ys(p)
  # The clearance above each gene is carried by a font-relative vjust (in
  # text-height units), not a data-unit y nudge, so a label's anchor sits on
  # the very line it labels (and the gap renders the same at any panel height).
  expect_true(all(labs %in% round(lines, 6)))
  expect_true(lines[1] %in% labs)            # the inner lane is labelled too
  # These are all + genes, so every label is an "above" label, lifted off its
  # line by a negative vjust rather than by moving its anchor.
  tl <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomText"),
    logical(1)))
  vj <- vapply(tl, function(i) p$layers[[i]]$aes_params$vjust, numeric(1))
  expect_true(all(vj < 0))
})
