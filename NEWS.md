# trackvizir 0.99.0

* First Bioconductor submission.
* Compose genomic tracks with the `+` operator and render them as one stacked,
  aligned figure built on ggplot2.
* Track constructors cover signal (`track_area`, `track_line`, `track_bar`,
  `track_point`, `track_histo`, `track_heatmap`, and others), statistical
  summaries (`track_boxplot`, `track_violin`, `track_quantile`), sequence and
  motif views (`track_seq`, `track_dynseq`, `track_logo`), annotations
  (`track_anno`), interactions (`track_hic`, `track_loop`), read pileups
  (`track_pileup`), and decorations (`track_scalebar`, `track_coords`).
* Import helpers `read_bg`, `read_bw`, `read_hic`, and `read_loops` read common
  track file formats into `GRanges`.
* A shared `tv_example` dataset backs the documentation examples.
* `track_hic()` can fill empty contact-matrix cells (bin-pairs with no recorded
  contact, and bins absent from the data) with `hic.colour.na`, so the pyramid
  reads as a complete matrix with explicit "no data" cells.
* `track_hic`, `track_anno`, `track_loop`, and `track_pileup` now expose their
  dedicated options (`hic.*`, `anno.*`, `loop.*`, `pileup.*`) as named
  arguments, so they show up in `args()` and on each track's own help page.
  Per-track values still fall back to the `trackvizir()` global when left unset.
* The `trackvizir()` help page groups its options into families, with an
  overview map at the top.
* `read_scfrag()` reads a 10x single-cell ATAC fragments file into a `GRanges`
  (with `barcode` / `count` metadata), restricting by genomic range (through
  the tabix index when available, via the optional Rsamtools package) and by
  barcode.
* `track_scfrag()` plots single-cell ATAC fragments as a per-cell pileup: one
  row per barcode, with customizable barcode order, grouping, and colour.
* Renamed the heatmap-strip track `track_density()` to `track_heatmap()` (its
  `density.colour.*` / `density.limits` options become `heatmap.*`).
* `track_heatmap()` can now draw one row per group (a samples-by-bins heatmap)
  from a named `GRangesList` or a `heatmap.group` metadata column, on a colour
  scale shared across rows; a single `GRanges` still draws one row.
* Added `bin.strat = "count"`, which tallies the number of features in each bin
  and needs no score column.
* `track_density()` is now a feature-density track: it counts features per bin
  (no score column needed) and draws the profile as a filled area (or a line,
  via `density.style`). It counts all features together by default, and the
  area drops to the baseline at empty bins rather than bridging them.
* `rasterize` now defaults to `NULL` (automatic): a dense track such as a large
  `track_hic()` no-coverage fill rasterises itself, `TRUE` always rasterises,
  and `FALSE` forces vector output.
