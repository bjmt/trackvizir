# Gene-name labels on track_anno.

# Minimal synthetic TxDb: two genes on chr1, one per strand.
# g1 spans 1000-4000 on +, g2 spans 6000-9000 on -.
make_anno_txdb <- function() {
  skip_if_not_installed("txdbmaker")
  feat <- GRanges("chr1",
    IRanges(start = c(1000, 1000, 1000, 6000, 6000, 6000),
            end   = c(4000, 4000, 4000, 9000, 9000, 9000)),
    strand = c("+", "+", "+", "-", "-", "-"),
    type = c("gene", "mRNA", "exon", "gene", "mRNA", "exon"),
    ID   = c("g1", "tx1", "e1", "g2", "tx2", "e2"))
  feat$Parent <- IRanges::CharacterList(
    character(0), "g1", "tx1", character(0), "g2", "tx2")
  GenomeInfoDb::seqlengths(feat) <- c(chr1 = 10000)
  suppressWarnings(txdbmaker::makeTxDbFromGRanges(feat))
}

# Indices of the GeomText layers in a built panel.
text_layers <- function(p) {
  which(vapply(p$layers, function(l) inherits(l$geom, "GeomText"), logical(1)))
}

count_text_rows <- function(p) {
  total <- 0L
  for (i in text_layers(p)) {
    d <- tryCatch(ggplot2::layer_data(p, i), error = function(e) NULL)
    if (is.data.frame(d)) total <- total + nrow(d)
  }
  total
}

# Build the anno panel for a window covering both genes.
anno_panel <- function(txdb, ...) {
  r <- GRanges("chr1", IRanges(1, 10000))
  GenomeInfoDb::seqlengths(r) <- c(chr1 = 10000)
  tp <- build_tracks(trackvizir(r, ...) + track_anno(txdb))
  tp$Plots[[1]][[1]]
}

test_that("gene labels are drawn by default, strand-aware", {
  p <- anno_panel(make_anno_txdb())
  tl <- text_layers(p)
  # strand-aware default draws + and - genes as two separate text layers
  expect_length(tl, 2L)
  expect_equal(count_text_rows(p), 2L)
  # the labels are the gene_ids
  labs <- unlist(lapply(tl, function(i) ggplot2::layer_data(p, i)$label))
  expect_setequal(as.character(labs), c("g1", "g2"))
  # The vertical clearance is carried by vjust (in text-height units) so the
  # gap is panel-height independent: the + layer floats above its line
  # (vjust < 0) and the - layer below (vjust > 1).
  vjusts <- sort(vapply(tl, function(i) p$layers[[i]]$aes_params$vjust,
    numeric(1)))
  expect_lt(vjusts[1], 0)
  expect_gt(vjusts[2], 1)
})

test_that("anno.text.hide = TRUE suppresses labels", {
  p <- anno_panel(make_anno_txdb(), anno.text.hide = TRUE)
  expect_length(text_layers(p), 0L)
})

test_that("position 'left' anchors at gene starts, right-aligned", {
  p <- anno_panel(make_anno_txdb(),
    anno.text.position = "left", anno.text.offset = 0)
  tl <- text_layers(p)
  expect_length(tl, 1L)
  d <- ggplot2::layer_data(p, tl[[1]])
  expect_setequal(sort(d$x), c(1000, 6000))           # gene starts
  expect_equal(p$layers[[tl[[1]]]]$aes_params$hjust, 1)
})

test_that("position 'right' anchors at gene ends, left-aligned", {
  p <- anno_panel(make_anno_txdb(),
    anno.text.position = "right", anno.text.offset = 0)
  tl <- text_layers(p)
  d <- ggplot2::layer_data(p, tl[[1]])
  expect_setequal(sort(d$x), c(4000, 9000))           # gene ends
  expect_equal(p$layers[[tl[[1]]]]$aes_params$hjust, 0)
})

test_that("position 'above' centres over the gene, floating above it", {
  p <- anno_panel(make_anno_txdb(), anno.text.position = "above")
  tl <- text_layers(p)
  expect_length(tl, 1L)
  d <- ggplot2::layer_data(p, tl[[1]])
  expect_setequal(sort(d$x), c(2500, 7500))           # gene midpoints
  # default clearance lifts the label off the gene via a negative vjust
  expect_lt(p$layers[[tl[[1]]]]$aes_params$vjust, 0)
})

test_that("anno.text.vjust / hjust override the position defaults", {
  p <- anno_panel(make_anno_txdb(),
    anno.text.position = "above", anno.text.vjust = 0.9, anno.text.hjust = 0.1)
  tl <- text_layers(p)
  expect_equal(p$layers[[tl[[1]]]]$aes_params$vjust, 0.9)
  expect_equal(p$layers[[tl[[1]]]]$aes_params$hjust, 0.1)
})

test_that("an invalid anno.text.position is rejected", {
  r <- GRanges("chr1", IRanges(1, 10000))
  expect_error(trackvizir(r, anno.text.position = "sideways"),
    "anno.text.position")
})

test_that("anno.text.offset pushes above/below labels off the gene line", {
  p0 <- anno_panel(make_anno_txdb(), anno.text.offset = 0)    # flush
  p1 <- anno_panel(make_anno_txdb(), anno.text.offset = 0.1)
  ys <- function(p) unname(sort(unlist(lapply(text_layers(p),
    function(i) ggplot2::layer_data(p, i)$y))))
  # two genes, one per strand; the stack normalises to +/- 0.6 (the
  # anno.stack.rel.height default), and the offset (a fraction of the
  # half-panel) pushes the plus label up and the minus label down by 0.1.
  expect_equal(ys(p0), c(-0.6, 0.6))
  expect_equal(ys(p1), c(-0.7, 0.7))
})

test_that("anno.stack.rel.height sets the gene band, off-panel labels draw", {
  gene_seg_ys <- function(p) {
    segs <- which(vapply(p$layers,
      function(l) inherits(l$geom, "GeomSegment"), logical(1)))
    sort(unique(round(unlist(lapply(segs,
      function(i) ggplot2::layer_data(p, i)$y)), 3)))
  }
  # Hide the direction chevrons so only the gene-line segments are measured.
  p_def <- anno_panel(make_anno_txdb(), anno.arrow.hide = TRUE)
  p_05  <- anno_panel(make_anno_txdb(), anno.arrow.hide = TRUE,
    anno.stack.rel.height = 0.5)
  expect_equal(gene_seg_ys(p_def), c(-0.6, 0.6))
  expect_equal(gene_seg_ys(p_05),  c(-0.5, 0.5))
  # off-panel drawing is enabled so nudged labels are not clipped
  expect_equal(p_def$coordinates$clip, "off")
})

test_that("an out-of-range anno.stack.rel.height is rejected", {
  r <- GRanges("chr1", IRanges(1, 10000))
  expect_error(trackvizir(r, anno.stack.rel.height = 1.5),
    "anno.stack.rel.height")
})

test_that("anno.text.offset shifts left/right labels in x", {
  p <- anno_panel(make_anno_txdb(),
    anno.text.position = "right", anno.text.offset = 0.05)
  d <- ggplot2::layer_data(p, text_layers(p)[[1]])
  # gene ends 4000 / 9000, pushed right by offset * window width, scaled by
  # the side-label factor so left/right gaps read like the above/below ones.
  scl <- trackvizir:::.SIDE_LABEL_OFFSET_SCALE
  expect_equal(unname(sort(d$x)), c(4000, 9000) + 0.05 * scl * 9999)
})

test_that("anno.text.column selects the label source", {
  p <- anno_panel(make_anno_txdb(), anno.text.column = "TXNAME")
  labs <- unlist(lapply(text_layers(p),
    function(i) ggplot2::layer_data(p, i)$label))
  expect_setequal(as.character(labs), c("tx1", "tx2"))
})

test_that("an invalid anno.text.column errors with context", {
  expect_error(anno_panel(make_anno_txdb(), anno.text.column = "NOPE"),
    "anno.text.column")
})
