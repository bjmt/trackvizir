# Registry mapping Track.type -> build_*() function.
# Add a new track type by appending here; build_track() dispatches via lookup.
# Builders accept (data, ranges, params) and return a ggplot.
TRACK_BUILDERS <- list(
  anno       = function(...) build_anno(...),
  area       = function(...) build_area(...),
  bar        = function(...) build_bar(...),
  box        = function(...) build_box(...),
  boxplot    = function(...) build_boxplot(...),
  coords     = function(...) build_coords(...),
  density    = function(...) build_density(...),
  dynseq     = function(...) build_dynseq(...),
  errorbar   = function(...) build_errorbar(...),
  heatmap    = function(...) build_heatmap(...),
  histo      = function(...) build_histo(...),
  hic        = function(...) build_hic(...),
  hline      = function(...) build_hline(...),
  line       = function(...) build_line(...),
  linerange  = function(...) build_linerange(...),
  logo       = function(...) build_logo(...),
  lollipop   = function(...) build_lollipop(...),
  loop       = function(...) build_loop(...),
  overlay    = function(...) build_overlay(...),
  pileup     = function(...) build_pileup(...),
  point      = function(...) build_point(...),
  pointrange = function(...) build_pointrange(...),
  quantile   = function(...) build_quantile(...),
  scalebar   = function(...) build_scalebar(...),
  scfrag     = function(...) build_scfrag(...),
  seq        = function(...) build_seq(...),
  smooth     = function(...) build_smooth(...),
  text       = function(...) build_text(...),
  violin     = function(...) build_violin(...),
  vline      = function(...) build_vline(...),
  vspace     = function(...) build_vspace(...),
  zoom       = function(...) build_zoom(...),
  sideaxis   = function(...) build_sideaxis(...)
)

# Parameters that are specific to individual track_*() constructors rather
# than global trackvizir() options. Unlike the ~150 global defaults, these are
# not validated, but they are still "known", so passing one to a track does not
# trigger the unknown-parameter warning. The list is the union of every
# constructor's track-specific formals plus every params$ name read by a
# builder that is not a global default. Anything outside this set (and the
# global defaults) is treated as a typo and dropped with a warning. Keep it in
# sync when adding a track-specific argument to a constructor.
TRACK_SPECIFIC_PARAMS <- c(
  "box.alpha", "box.colour", "box.fill", "box.ymax", "box.ymin",
  "boxplot.width", "colour", "coords.style", "density.style",
  "errorbar.width", "genome", "heatmap.colour.high", "heatmap.colour.low",
  "heatmap.colour.mid", "heatmap.group", "heatmap.limits", "high.col",
  "label.col", "line.size", "linetype", "logo.fill", "logo.fit.to.height",
  "logo.flip.neg", "logo.min.height", "logo.position", "logo.sort.positions",
  "logo.sort.positions.decreasing", "logo.x.spacer", "logo.y.spacer",
  "lollipop.point.size", "lollipop.stick.size", "low.col", "mid.col",
  "motif", "point.shape", "point.size", "quantiles", "scalebar.label",
  "scalebar.line.size", "scalebar.position", "scalebar.width",
  "scfrag.group.colour", "scfrag.groups", "smooth.method", "smooth.se",
  "smooth.span", "text.anchor", "text.colour", "text.family",
  "text.fontface", "text.hjust", "text.size", "text.vjust", "violin.width",
  "y")

# Track types that skip the standard GRanges data check in prep_track().
# - coords, scalebar: take no data
# - anno: takes a TxDb, not a GRanges
# - hic: takes a GInteractions, not a GRanges (validated in build_hic)
# - pileup: takes a GRanges or GAlignments (validated in build_pileup)
# - vspace: handled separately
TRACK_TYPES_SKIP_DATA_CHECK <- c("coords", "anno", "scalebar", "vspace",
  "logo", "seq", "overlay", "zoom", "sideaxis", "hic", "pileup",
  # Distribution tracks take a GRangesList, not a GRanges - validated
  # inside their constructors. heatmap also accepts a GRangesList or a grouping
  # column (validated in build_heatmap).
  "boxplot", "violin", "quantile", "heatmap",
  # hline takes no data: it's driven entirely by a numeric `y` arg.
  "hline")
