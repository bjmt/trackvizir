# Builds data/tv_example.rda: a small synthetic bundle used by the package's
# documentation examples. The pieces mirror the constructions walked through in
# the vignette, kept in one place so every man-page example can reuse them.
# Re-run with: Rscript data-raw/make_example_data.R

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(IRanges)
})

set.seed(1)

# Plot window: 10 kb on chr1.
window <- GRanges("chr1", IRanges(1, 10000))
GenomeInfoDb::seqlengths(window) <- c(chr1 = 10000)

# Coarse stranded scores for area / line / bar / point / lollipop / etc.
starts <- seq(1, 9991, by = 10)
gr <- GRanges("chr1", IRanges(starts, starts + 9),
  strand = rep(c("+", "-"), length.out = length(starts)),
  score  = sin(starts / 500) + rnorm(length(starts), sd = 0.2))
GenomeInfoDb::seqlengths(gr) <- c(chr1 = 10000)

# A second "sample" so an overlay row has two distinct signals to layer.
gr2 <- GRanges("chr1", IRanges(starts, starts + 9),
  strand = rep(c("+", "-"), length.out = length(starts)),
  score  = cos(starts / 500) + rnorm(length(starts), sd = 0.2))
GenomeInfoDb::seqlengths(gr2) <- c(chr1 = 10000)

# Per-bp signal (both positive and negative) plus a random chr1 sequence,
# used by track_dynseq() and track_seq().
bp <- seq_len(10000)
bp_scores <- GRanges("chr1", IRanges(bp, bp),
  score = 1.4 * sin(bp / 14) + 0.5 * cos(bp / 5) + rnorm(10000, sd = 0.1))
GenomeInfoDb::seqlengths(bp_scores) <- c(chr1 = 10000)
genome <- c(chr1 = paste(sample(c("A", "C", "G", "T"), 10000, TRUE),
  collapse = ""))

# A small ICM (information-content) matrix for track_logo(). Each column sums
# to its IC in bits (DNA max = 2); trackvizir renders these heights verbatim.
ppm <- rbind(
  A = c(0.85, 0.05, 0.05, 0.40, 0.05, 0.05, 0.85, 0.10),
  C = c(0.05, 0.85, 0.05, 0.10, 0.05, 0.85, 0.05, 0.10),
  G = c(0.05, 0.05, 0.85, 0.40, 0.05, 0.05, 0.05, 0.10),
  T = c(0.05, 0.05, 0.05, 0.10, 0.85, 0.05, 0.05, 0.70))
H  <- apply(ppm, 2, function(p) { p <- p[p > 0]; -sum(p * log2(p)) })
IC <- pmax(log2(nrow(ppm)) - H, 0)
motif <- sweep(ppm, 2, IC, `*`)

# Two highlight regions for coloured stripes behind the data.
highlight <- GRanges("chr1", IRanges(c(2500, 7000), c(3500, 8000)))
GenomeInfoDb::seqlengths(highlight) <- c(chr1 = 10000)

# Feature table: four genes on chr1, two per strand, each with 5' UTR + CDS +
# 3' UTR so track_anno()'s UTR/CDS thickness distinction is visible. Build a
# TxDb in the example with txdbmaker::makeTxDbFromGRanges(tv_example$feat).
feat <- GRanges(
  seqnames = "chr1",
  ranges = IRanges(
    start = c( 500, 500, 500,1500, 700,1500,
              3500,3500,3500,4500,3700,4500,
              5000,5000,5000,6000,7000,5200,6000,7000,
              8000,8000,8000,9000,8200,9000),
    end   = c(2500,2500,1000,2500,1000,2300,
              5000,5000,4000,5000,4000,4900,
              7500,7500,5500,6500,7500,5500,6500,7400,
              9500,9500,8500,9500,8500,9400)),
  strand = c("+","+","+","+","+","+",
             "+","+","+","+","+","+",
             "-","-","-","-","-","-","-","-",
             "-","-","-","-","-","-"),
  type = c("gene","mRNA","exon","exon","CDS","CDS",
           "gene","mRNA","exon","exon","CDS","CDS",
           "gene","mRNA","exon","exon","exon","CDS","CDS","CDS",
           "gene","mRNA","exon","exon","CDS","CDS"),
  ID   = c("g1","tx1","e1.1","e1.2","c1.1","c1.2",
           "g2","tx2","e2.1","e2.2","c2.1","c2.2",
           "g3","tx3","e3.1","e3.2","e3.3","c3.1","c3.2","c3.3",
           "g4","tx4","e4.1","e4.2","c4.1","c4.2"))
feat$Parent <- IRanges::CharacterList(
  character(0),"g1","tx1","tx1","tx1","tx1",
  character(0),"g2","tx2","tx2","tx2","tx2",
  character(0),"g3","tx3","tx3","tx3","tx3","tx3","tx3",
  character(0),"g4","tx4","tx4","tx4","tx4")
GenomeInfoDb::seqlengths(feat) <- c(chr1 = 10000)

# Read alignments for track_pileup(): overlapping reads on both strands.
reads <- GRanges("chr1",
  IRanges(start = c(1500, 1600, 1700, 3600, 3700, 3800, 7100),
          end   = c(2400, 2500, 2600, 4400, 4500, 4600, 7900)),
  strand = c("+", "+", "+", "-", "-", "-", "+"))
GenomeInfoDb::seqlengths(reads) <- c(chr1 = 10000)

# Loops for track_loop(): one GRanges range per loop, with per-loop styling
# columns track_loop() can read through loop.colour.col / loop.size.col.
loops <- GRanges("chr1",
  IRanges(start = c(1000, 3000, 5500), end = c(4000, 8000, 9500)),
  colour = c("red", "blue", "darkgreen"),
  size   = c(0.4, 0.8, 1.2))
GenomeInfoDb::seqlengths(loops) <- c(chr1 = 10000)

# Hi-C contacts as a tidy data.frame (cooler dump --join style). read_hic()
# turns this into the GInteractions track_hic() expects, so the example also
# exercises the import path without shipping a GInteractions object.
.bins <- seq(1, 9001, by = 1000)
contacts <- data.frame(
  chrom1 = "chr1",
  start1 = .bins,
  end1   = .bins + 999,
  chrom2 = "chr1",
  start2 = .bins + rep(c(0, 1000, 2000), length.out = length(.bins)),
  end2   = .bins + rep(c(0, 1000, 2000), length.out = length(.bins)) + 999,
  count  = round(50 / (1 + rep(c(0, 1, 2), length.out = length(.bins)))))

# Single-cell ATAC fragments (10x fragments.tsv style): a handful of cells with
# fragments scattered across the window. read_scfrag() turns this into the
# barcoded GRanges track_scfrag() expects, exercising the import path too.
set.seed(42)
.sc_cells <- paste0("cell", seq_len(6))
.sc_start <- sample(seq_len(9700), 120)
scfrag <- data.frame(
  chrom   = "chr1",
  start   = .sc_start,
  end     = .sc_start + sample(40:500, length(.sc_start), replace = TRUE),
  barcode = sample(.sc_cells, length(.sc_start), replace = TRUE),
  count   = 1L)

tv_example <- list(
  window    = window,
  gr        = gr,
  gr2       = gr2,
  bp_scores = bp_scores,
  genome    = genome,
  motif     = motif,
  highlight = highlight,
  feat      = feat,
  reads     = reads,
  loops     = loops,
  contacts  = contacts,
  scfrag    = scfrag)

save(tv_example, file = "data/tv_example.rda", compress = "xz")
