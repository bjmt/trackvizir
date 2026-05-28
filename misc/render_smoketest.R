## Smoke test: produce three PDFs and matching PNGs that mirror the figures
## in vignettes/trackvizir.Rmd.
##   smoketest_wide.pdf   - 10 kb window, all "wide" tracks
##   smoketest_dynseq.pdf - 200 bp zoom, dynseq + bar + anno + coords
##   smoketest_logo.pdf   - 40 bp zoom,  logo   + bar + anno + coords
##
## Run with: Rscript misc/render_smoketest.R

suppressPackageStartupMessages({
  library(trackvizir)
  library(GenomicRanges)
  library(IRanges)
  library(txdbmaker)
})

set.seed(1)
window <- GRanges("chr1", IRanges(1, 10000))
GenomeInfoDb::seqlengths(window) <- c(chr1 = 10000)

# 10-bp-binned stranded scores for area / line / bar / etc.
starts <- seq(1, 9991, by = 10)
gr <- GRanges("chr1", IRanges(starts, starts + 9),
  strand = rep(c("+", "-"), length.out = length(starts)),
  score  = sin(starts / 500) + rnorm(length(starts), sd = 0.2))
GenomeInfoDb::seqlengths(gr) <- c(chr1 = 10000)

# A second "sample" for the overlay row.
gr2 <- GRanges("chr1", IRanges(starts, starts + 9),
  strand = rep(c("+", "-"), length.out = length(starts)),
  score  = cos(starts / 500) + rnorm(length(starts), sd = 0.2))
GenomeInfoDb::seqlengths(gr2) <- c(chr1 = 10000)

# Per-bp signal with clear positive and negative regions for dynseq.
bp <- seq_len(10000)
bp_scores <- GRanges("chr1", IRanges(bp, bp),
  score = 1.4 * sin(bp / 14) + 0.5 * cos(bp / 5) + rnorm(10000, sd = 0.1))
GenomeInfoDb::seqlengths(bp_scores) <- c(chr1 = 10000)

genome <- c(chr1 = paste(sample(c("A","C","G","T"), 10000, TRUE), collapse=""))

hl <- GRanges("chr1", IRanges(c(2500, 7000), c(3500, 8000)))

# ICM (information-content) motif matrix; passed verbatim to track_logo.
ppm <- rbind(
  A = c(0.85, 0.05, 0.05, 0.40, 0.05, 0.05, 0.85, 0.10),
  C = c(0.05, 0.85, 0.05, 0.10, 0.05, 0.85, 0.05, 0.10),
  G = c(0.05, 0.05, 0.85, 0.40, 0.05, 0.05, 0.05, 0.10),
  T = c(0.05, 0.05, 0.05, 0.10, 0.85, 0.05, 0.05, 0.70))
H  <- apply(ppm, 2, function(p) { p <- p[p > 0]; -sum(p * log2(p)) })
IC <- pmax(log2(nrow(ppm)) - H, 0)
motif <- sweep(ppm, 2, IC, `*`)

feat <- GRanges(
  seqnames = "chr1",
  ranges = IRanges(
    start = c( 500, 500, 500,1500, 700,1700,
              3500,3500,3500,4500,3700,4600,
              5000,5000,5000,6000,7000,5200,6100,7200,
              8000,8000,8000,9000,8200,9100),
    end   = c(2500,2500,1000,2500, 900,2300,
              5000,5000,4000,5000,3900,4900,
              7500,7500,5500,6500,7500,5400,6400,7400,
              9500,9500,8500,9500,8400,9400)),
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
txdb <- txdbmaker::makeTxDbFromGRanges(feat)

# --- Figure 1: wide 10 kb -----------------------------------------------------
tg_wide <- trackvizir(window,
    highlight.ranges = hl,
    highlight.colour = c("khaki", "lightgreen"),
    compact = TRUE,
    y.axis.hide = TRUE,
    y.ticks.labels.inside.hide = FALSE) +
  track_area    (gr, "area",     ylims = c(-2, 2), nbins = 400,
                                 bin.smooth.k = 5) +
  track_line    (gr, "line",     ylims = c(-2, 2), nbins = 400) +
  track_point   (gr, "points",   ylims = c(-2, 2), nbins = 200,
                                 point.size = 0.6) +
  track_lollipop(gr, "lollipop", ylims = c(-2, 2), nbins = 60) +
  track_bar     (gr, "bar",      ylims = c(-2, 2), nbins = 200) +
  track_histo   (gr, "histo",    ylims = c(0, 2),  nbins = 100,
                                 transformation.fun = abs) +
  track_density (gr, "density",                    nbins = 400) +
  overlay(
    track_area(gr,  ylims = c(-2, 2), nbins = 400, bin.smooth.k = 5,
               colour.pos = "blue", colour.neg = "blue", alpha = 0.4,
               ignore.strand = TRUE),
    track_area(gr2, ylims = c(-2, 2), nbins = 400, bin.smooth.k = 5,
               colour.pos = "red",  colour.neg = "red",  alpha = 0.4,
               ignore.strand = TRUE),
    track.name = "overlay") +
  vspace(0.2) +
  track_anno    (txdb, "anno", anno.exon.size = 3) +
  track_scalebar(track.name = NULL) +
  track_coords  (track.name = "chr1:", rel.size = 0.5)

out_wide <- "/Users/bjmt/trackvizir/misc/smoketest_wide.pdf"
save_tracks(tg_wide, out_wide, base_height = 7.5, base_width = 7,
  track.name.rel.width = 0.18)
message("Wrote ", out_wide)

# --- Figure 2: 200 bp dynseq zoom --------------------------------------------
zoom2 <- GRanges("chr1", IRanges(1700, 1900))
GenomeInfoDb::seqlengths(zoom2) <- c(chr1 = 10000)

tg_dynseq <- trackvizir(zoom2,
    compact = TRUE,
    y.axis.hide = TRUE,
    y.ticks.labels.inside.hide = FALSE) +
  track_bar    (gr, "bar",       ylims = c(-2, 2)) +
  track_dynseq (bp_scores, "dynseq", genome = genome,
                                 ylims = c(-2, 2)) +
  track_coords (track.name = "chr1:", rel.size = 0.5)

out_dynseq <- "/Users/bjmt/trackvizir/misc/smoketest_dynseq.pdf"
save_tracks(tg_dynseq, out_dynseq, base_height = 3.2, base_width = 7,
  track.name.rel.width = 0.16)
message("Wrote ", out_dynseq)

# --- Figure 3: 40 bp logo zoom ----------------------------------------------
zoom3 <- GRanges("chr1", IRanges(1800, 1840))
GenomeInfoDb::seqlengths(zoom3) <- c(chr1 = 10000)

tg_logo <- trackvizir(zoom3,
    compact = TRUE,
    y.axis.hide = TRUE,
    y.ticks.labels.inside.hide = FALSE) +
  track_bar   (gr, "bar",        ylims = c(-2, 2)) +
  track_logo  (motif, "logo",
                              position = GRanges("chr1",
                                IRanges(1810, 1817))) +
  track_seq   (genome, "seq") +
  track_coords(track.name = "chr1:", rel.size = 0.5)

out_logo <- "/Users/bjmt/trackvizir/misc/smoketest_logo.pdf"
save_tracks(tg_logo, out_logo, base_height = 3.5, base_width = 7,
  track.name.rel.width = 0.16)
message("Wrote ", out_logo)

# --- PNG conversions ---------------------------------------------------------
for (f in c(out_wide, out_dynseq, out_logo)) {
  png <- sub("\\.pdf$", ".png", f)
  pdftools::pdf_convert(f, format = "png", dpi = 150, filenames = png,
    verbose = FALSE)
  message("Wrote ", png)
}
