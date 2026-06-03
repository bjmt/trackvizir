# trackvizir 0.99.0

* First Bioconductor submission.
* Compose genomic tracks with the `+` operator and render them as one stacked,
  aligned figure built on ggplot2.
* Track constructors cover signal (`track_area`, `track_line`, `track_bar`,
  `track_point`, `track_histo`, `track_density`, and others), statistical
  summaries (`track_boxplot`, `track_violin`, `track_quantile`), sequence and
  motif views (`track_seq`, `track_dynseq`, `track_logo`), annotations
  (`track_anno`), interactions (`track_hic`, `track_loop`), read pileups
  (`track_pileup`), and decorations (`track_scalebar`, `track_coords`).
* Import helpers `read_bg`, `read_bw`, `read_hic`, and `read_loops` read common
  track file formats into `GRanges`.
* A shared `tv_example` dataset backs the documentation examples.
