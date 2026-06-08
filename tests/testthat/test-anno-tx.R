# Transcript-level rendering in track_anno (anno.by = "tx").

# One gene with two overlapping transcripts:
#   G1 (1000-9000, +)
#     txA: exons 1000-3000, 5000-9000
#     txB: exons 1000-2000, 4000-5000
# In gene mode this is one row; in tx mode it is two (the transcripts overlap).
make_tx_txdb <- function() {
  skip_if_not_installed("txdbmaker")
  feat <- GRanges("chr1",
    IRanges(start = c(1000, 1000, 1000, 5000, 1000, 1000, 4000),
            end   = c(9000, 9000, 3000, 9000, 5000, 2000, 5000)),
    strand = "+",
    type = c("gene", "mRNA", "exon", "exon", "mRNA", "exon", "exon"),
    ID   = c("G1", "txA", "eA1", "eA2", "txB", "eB1", "eB2"))
  feat$Parent <- IRanges::CharacterList(
    character(0), "G1", "txA", "txA", "G1", "txB", "txB")
  GenomeInfoDb::seqlengths(feat) <- c(chr1 = 10000)
  suppressWarnings(txdbmaker::makeTxDbFromGRanges(feat))
}

tx_panel <- function(txdb, ...) {
  r <- GRanges("chr1", IRanges(1, 10000))
  GenomeInfoDb::seqlengths(r) <- c(chr1 = 10000)
  tp <- build_tracks(trackvizir(r, ...) + track_anno(txdb))
  tp$Plots[[1]][[1]]
}

labels_of <- function(p) {
  tl <- which(vapply(p$layers,
    function(l) inherits(l$geom, "GeomText"), logical(1)))
  as.character(unlist(lapply(tl,
    function(i) ggplot2::layer_data(p, i)$label)))
}

# Distinct feature-row y positions (hide arrows so only the gene-body
# segments contribute).
row_ys <- function(p) {
  segs <- which(vapply(p$layers,
    function(l) inherits(l$geom, "GeomSegment"), logical(1)))
  ys <- unlist(lapply(segs, function(i) ggplot2::layer_data(p, i)$y))
  sort(unique(round(ys[is.finite(ys)], 6)))
}

test_that("anno.by = 'gene' draws one row, anno.by = 'tx' one per transcript", {
  txdb <- make_tx_txdb()
  p_gene <- tx_panel(txdb, anno.arrow.hide = TRUE)
  p_tx   <- tx_panel(txdb, anno.by = "tx", anno.arrow.hide = TRUE)
  expect_length(row_ys(p_gene), 1L)
  expect_length(row_ys(p_tx), 2L)
})

test_that("default labels are the gene id in gene mode, tx name in tx mode", {
  txdb <- make_tx_txdb()
  expect_setequal(labels_of(tx_panel(txdb)), "G1")
  expect_setequal(labels_of(tx_panel(txdb, anno.by = "tx")), c("txA", "txB"))
})

test_that("'transcript' is accepted as an alias for 'tx'", {
  expect_setequal(
    labels_of(tx_panel(make_tx_txdb(), anno.by = "transcript")),
    c("txA", "txB"))
})

test_that("anno.text.column maps per transcript (e.g. GENEID on each row)", {
  p <- tx_panel(make_tx_txdb(), anno.by = "tx", anno.text.column = "GENEID")
  labs <- labels_of(p)
  expect_length(labs, 2L)
  expect_true(all(labs == "G1"))   # both transcripts show their gene
})

test_that("an invalid anno.by is rejected", {
  r <- GRanges("chr1", IRanges(1, 10000))
  expect_error(trackvizir(r, anno.by = "exon"), "anno.by")
})

test_that("anno.by = 'gene' shows one representative transcript, not the union", {
  txdb <- make_tx_txdb()           # txA longest: exons 1000-3000, 5000-9000
  r <- GRanges("chr1", IRanges(1, 10000))
  GenomeInfoDb::seqlengths(r) <- c(chr1 = 10000)
  L <- trackvizir:::.anno_load(txdb, r,
    list(anno.by = "gene", anno.representative = "longest",
      anno.text.column = NULL))
  expect_equal(nrow(L$fdf), 1L)                       # one gene row
  covers <- function(edf, pt) any(edf$start <= pt & edf$end >= pt)
  expect_true(covers(L$edf, 2000))                    # txA exon 1000-3000
  expect_true(covers(L$edf, 7000))                    # txA exon 5000-9000
  expect_false(covers(L$edf, 4500))                   # txB-only union exon: gone
})

test_that("anno.representative is validated and 'first' is accepted", {
  r <- GRanges("chr1", IRanges(1, 10000))
  expect_no_error(trackvizir(r, anno.representative = "first"))
  expect_error(trackvizir(r, anno.representative = "bogus"),
    "anno.representative")
  txdb <- make_tx_txdb()
  GenomeInfoDb::seqlengths(r) <- c(chr1 = 10000)
  Fr <- trackvizir:::.anno_load(txdb, r,
    list(anno.by = "gene", anno.representative = "first",
      anno.text.column = NULL))
  expect_equal(nrow(Fr$fdf), 1L)                      # still one row per gene
})
