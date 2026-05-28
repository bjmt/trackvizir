library(TxDb.Athaliana.BioMart.plantsmart28)

xr <- prune_seqlevels(seqlengths2GRanges(TxDb.Athaliana.BioMart.plantsmart28)[1:5])
seqlevels(xr) <- paste0("Chr", seqlevels(xr))
cg <- rtracklayer::import("misc/GSM2290017_Col-Embryo_CG.sorted.bw")
v1chip <- rtracklayer::import("misc/VAL1-GFP_val1_merged.bw")
v2chip <- rtracklayer::import("misc/VAL2-GFP_val2_merged.bw")
col0k27 <- rtracklayer::import("misc/Col0_H3K27me3_merged.bw")
v1v2k27 <- rtracklayer::import("misc/val1val2_H3K27me3_merged.bw")
csrna_p <- rtracklayer::import("~/csRNAseq/bw2/26H.csRNA.plus.bw")
csrna_m <- rtracklayer::import("~/csRNAseq/bw2/26H.csRNA.minus.bw")
strand(csrna_p) <- "+"
strand(csrna_m) <- "-"
csrna_m$score <- csrna_m$score * -1
csrna <- sort(c(csrna_p, csrna_m))
seqlevels(csrna) <- paste0("Chr", c(1:5, "M", "C"))

mr <- GRanges("Chr2", IRanges(12960000, 13000000))
hl <- GRanges("Chr2", IRanges(12960000, 12970000))
hl2 <- GRanges("Chr2", IRanges(12980000, 12990000))
hl3 <- GRanges("Chr2", IRanges(c(12960000, 12990000), c(12965000, 13000000)))

tt <- trackvizir(mr, ignore.strand = FALSE, highlight.ranges = hl2,
    highlight.colour = "forestgreen") +
  track_bar(cg, "mCG", ylims = c(0, 1)) + 
  track_bar(col0k27, "Col-0 H3K27me3", colour.pos = "orange", alpha=.2,
    ylims = c(0, 120), highlight.ranges = hl3, hide.all.anno=T) +
  track_bar(v1v2k27, bquote(italic("val1val2")~" H3K27me3"), alpha = .2,
    colour.pos = "green", ylims = c(0, 120), highlight.ranges = c(hl, hl2)) +
  track_bar(v1chip, "VAL1", ylims = c(-300, 300), highlight.ranges = c(hl, hl2),
    highlight.colour = c("khaki", "forestgreen")) +
  vspace(0.4) +
  track_bar(v2chip, "VAL2", ylims = c(-300, 300), highlight.ranges = c(hl, hl2),
    highlight.colour = c("khaki", "forestgreen"))
tp <- build_tracks(tt)

plot_tracks(tp)

tt2 <- trackvizir(mr, ignore.strand = TRUE,
    track.name.rel.x = .9,
    # Make these the defaults?
    compact = TRUE, y.axis.hide = TRUE, y.ticks.labels.inside.hide = FALSE,
    y.ticks.labels.inside.hjust = 1, y.ticks.labels.inside.rel.x = 1
  ) +
  track_bar(cg, "mCG", ylims = c(0, 1))+
  track_bar(col0k27, "Col-0 H3K27me3", colour.pos = "orange",
    ylims = c(0, 120)) +
  track_bar(v1v2k27, bquote(italic("val1val2")~" H3K27me3"),
    colour.pos = "green", ylims = c(0, 120)) +
  track_bar(v1chip, "VAL1", ylims = c(0, 300)) +
  track_bar(v2chip, "VAL2", ylims = c(0, 300))
tp2 <- build_tracks(tt2)

plot_tracks(tp2)
# Remind people to use dev.size() to save a plot to exact size of current device.
# save_tracks(tp2, "misc/test12.pdf", base_width = 6.149, base_height = 1.420)

# save_tracks(tp, "misc/test3.pdf", base_width = 10, base_height = 2)
# save_tracks(tp, "misc/test5.pdf", base_height=7,base_width=7)
# save_tracks(tp, "misc/test10.pdf")

ta <- track_area(v1chip, "VAL1", ylims = c(-300, 300), highlight.ranges = c(hl, hl2),
  highlight.colour = c("khaki", "forestgreen"), nbins = 1000, bin.strat = "avg",
  bin.smooth.k = 25, ignore.strand = TRUE)
data = ta$Data ; ranges = mr ; params = ta$Params

# bin.strat="sum" would be appropriate here, or maybe "max"
# Not actually properly splitting the data by strand here?
tb <- track_bar(csrna, "csRNA", ylims = c(-50, 50), nbins = 500)
data = tb$Data ; ranges = mr ; params = tb$Params
params$bin.strat = "avg" ; params$ignore.strand = FALSE

mr2 <- GRanges("Chr2", IRanges(12800000, 13000000))
tv <- trackvizir(mr2, highlight.colour = "forestgreen",
  y.axis.hide=TRUE, y.ticks.labels.inside.hide=FALSE) 
tb <- track_bar(csrna, "csRNA", ylims = c(-100, 100), ignore.strand = FALSE, nbins = 400,bin.strat="max", highlight.ranges = hl2,compact=T)
ta <- track_area(v1chip, "VAL1", ylims = c(0, 300), nbins = 750, ignore.strand=TRUE,bin.smooth.k=5,compact=T, highlight.ranges = hl2)
ta2 <- track_area(v1chip, "VAL1", ylims = c(0, 300), nbins = 750, ignore.strand=TRUE,bin.smooth.k=5,compact=T,extra.ggplot=list(geom_segment(aes(x=12904000,xend=12900000,y=150,yend=50),size=0.5,arrow=arrow(length=unit(0.2,"cm"))),annotate("text",x=12911000,y=150,label="hello",size=2.5)))
aaa <- tv+ta+ta+ta2+tb+track_anno(txdb,highlight.ranges=hl2)+track_coords(rel.size=.8,track.name="Chr2:")
bbb <- build_tracks(aaa)
plot_tracks(bbb)
# save_tracks(bbb, "misc/test15.pdf", base_height=1.7, base_width = 5)



gg1 <- GRanges("2", IRanges(17503100, 17536100))
txdb <- GenomicFeatures::makeTxDbFromGFF("~/csRNAseq/annotations/Araport11_novel.fix.gff3")
csrna <- read_bw("~/csRNAseq/bw2/57H.csRNA.plus.bw", "~/csRNAseq/bw2/57H.csRNA.minus.bw",
  ranges = gg1, minusIsNegative = TRUE)
rna <- read_bw("~/csRNAseq/bw2/57H.total.plus.bw", "~/csRNAseq/bw2/57H.total.minus.bw",
  ranges = gg1, minusIsNegative = TRUE)
atac <- read_bw("~/ATACseq/bw/57H.bw", ranges = gg1)

tg <- trackvizir(gg1, y.axis.hide = TRUE, y.ticks.labels.inside.hide = FALSE, compact = TRUE) +
  track_area(atac, "ATAC", ylims = c(0, 25), ignore.strand = TRUE, colour.pos = "forestgreen",
    nbins = 1000, bin.smooth.k = 6) +
  track_area(rna, "RNAseq", ylims = c(-2, 2), bin.size = 10, bin.smooth.k = 2) +
  track_bar(csrna, "csRNAseq", nbins = 500, bin.strat = "max", ylims = c(-10, 10)) +
  track_anno(txdb, anno.exon.size = 3) +
  track_coords(rel.size = 0.8)
plot_tracks(tg)
save_tracks(build_tracks(tg), "misc/test16.pdf", base_height = 2, base_width = 6)

