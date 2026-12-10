# Computed lazily on first access (R can't eval defaults that call functions
# like `unit()` at package-load time without those being already imported).
.DEFAULT_ARGS_CACHE <- new.env(parent = emptyenv())
DEFAULT_ARGS <- function() {
  if (is.null(.DEFAULT_ARGS_CACHE$value)) {
    fs <- formals(trackvizir)
    fs[["..."]] <- NULL
    .DEFAULT_ARGS_CACHE$value <- lapply(fs, function(x) {
      tryCatch(eval(x), error = function(e) NULL)
    })
  }
  .DEFAULT_ARGS_CACHE$value
}

# Per-param type validators. Returns a list of (param -> predicate) where
# predicate(value) returns NULL if OK, or an error message string.
PARAM_VALIDATORS <- function() list(
  alpha           = .v_numeric_range(0, 1),
  anno.by         = .v_choices(c("gene", "tx", "transcript")),
  anno.representative = .v_choices(c("longest", "first")),
  anno.buffer     = .v_numeric_scalar(),
  bin.size        = .v_positive_int_or_null(),
  nbins           = .v_positive_int_or_null(),
  bin.smooth.k    = .v_positive_int_or_null(),
  bin.strat       = .v_choices(c("avg", "sum", "max", "min", "count")),
  highlight.alpha = .v_numeric_range(0, 1),
  highlight.hide  = .v_logical_scalar(),
  ignore.strand   = .v_logical_scalar(),
  panel.gap       = .v_nonneg_numeric(),
  equal.panel.widths = .v_logical_scalar(),
  panel.rel.widths   = .v_positive_numeric_or_null(),
  prune.seqlevels = .v_logical_scalar(),
  rel.size        = .v_finite_numeric(),  # vspace allows negative for overlap
  ylims           = .v_ylims(),
  y.ticks.labels  = .v_length2_charNA(),
  zero.line       = .v_logical_scalar(),
  zoom.line.size  = .v_positive_numeric(),
  zoom.line.type  = .v_string_or_null(),
  zoom.fill.alpha = .v_numeric_range(0, 1),
  side.plot       = .v_choices(c("none", "violin", "boxplot", "histogram")),
  side.flip       = .v_logical_scalar(),
  side.scale      = .v_choices(c("shared", "track", "own")),
  side.data       = .v_side_data(),
  side.bins       = .v_positive_int_or_null(),
  side.mean       = .v_logical_scalar(),
  side.alpha      = .v_numeric_range_or_null(0, 1),
  compact         = .v_logical_scalar(),
  y.axis.hide     = .v_logical_scalar(),
  y.ticks.labels.outside.inward = .v_logical_scalar(),
  y.ticks.lines.inside = .v_logical_scalar(),
  rasterize       = .v_logical_scalar(),
  rasterize.dpi   = .v_positive_numeric(),
  track.name.inside  = .v_logical_scalar(),
  track.name.rel.y   = .v_numeric_scalar(),
  anno.stack.rel.height = .v_numeric_range(0, 1),
  anno.max.rows      = .v_positive_int_or_null(),
  anno.text.hide     = .v_logical_scalar(),
  anno.text.position =
    .v_choices(c("strand", "above", "below", "left", "right")),
  anno.text.vjust    = .v_numeric_scalar_or_null(),
  anno.text.hjust    = .v_numeric_scalar_or_null(),
  anno.text.offset   = .v_numeric_scalar(),
  anno.text.column   = .v_string_or_null(),
  anno.arrow.hide    = .v_logical_scalar(),
  anno.arrow.spacing = .v_positive_scalar_or_null(),
  anno.arrow.size    = .v_positive_numeric(),
  pileup.row.gap          = .v_numeric_range(0, 1),
  pileup.gap.size         = .v_positive_numeric(),
  pileup.outline.size     = .v_positive_numeric(),
  pileup.stack.rel.height = .v_numeric_range(0, 1),
  pileup.max.rows         = .v_positive_int_or_null(),
  pileup.downsample.seed  = .v_positive_int_or_null(),
  scfrag.row.gap          = .v_numeric_range(0, 1),
  scfrag.max.barcodes     = .v_positive_int_or_null(),
  scfrag.fragment.min.width = .v_positive_scalar_or_null(),
  scfrag.label.hide       = .v_logical_scalar(),
  scfrag.label.size       = .v_positive_numeric(),
  hic.limits         = .v_length2_numeric_or_null(),
  hic.trans          = .v_choices(c("log10", "log2", "log")),
  hic.trans.pseudo   = .v_nonneg_numeric(),
  hic.max.dist       = .v_positive_scalar_or_null(),
  hic.colour.na      = .v_string_or_null(),
  loop.anchor        = .v_choices(c("bottom", "top")),
  loop.size          = .v_positive_numeric(),
  loop.alpha         = .v_numeric_range(0, 1),
  loop.height        = .v_numeric_range(0, 1),
  loop.n             = .v_positive_int_min(2L),
  loop.colour.col    = .v_string_or_null(),
  loop.size.col      = .v_string_or_null(),
  loop.alpha.col     = .v_string_or_null(),
  transformation.fun = .v_function_or_null()
)

.v_numeric_range <- function(lo, hi) function(x) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x < lo || x > hi)
    paste0("must be a single numeric in [", lo, ", ", hi, "]")
}
.v_numeric_scalar <- function() function(x) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x))
    "must be a single non-NA numeric"
}
.v_positive_numeric <- function() function(x) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x <= 0)
    "must be a single positive numeric"
}
.v_nonneg_numeric <- function() function(x) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x < 0)
    "must be a single non-negative numeric"
}
.v_positive_numeric_or_null <- function() function(x) {
  if (is.null(x)) return(NULL)
  if (!is.numeric(x) || !length(x) || anyNA(x) || any(x <= 0))
    "must be NULL or a positive numeric vector"
}
.v_positive_scalar_or_null <- function() function(x) {
  if (is.null(x)) return(NULL)
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x <= 0)
    "must be NULL or a single positive numeric"
}
.v_numeric_scalar_or_null <- function() function(x) {
  if (is.null(x)) return(NULL)
  if (!is.numeric(x) || length(x) != 1 || is.na(x))
    "must be NULL or a single non-NA numeric"
}
.v_numeric_range_or_null <- function(lo, hi) function(x) {
  if (is.null(x)) return(NULL)
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x < lo || x > hi)
    paste0("must be NULL or a single numeric in [", lo, ", ", hi, "]")
}
.v_side_data <- function() function(x) {
  if (is.null(x) || is(x, "GRanges")) return(NULL)
  if (is.numeric(x) && length(x) >= 1) return(NULL)
  "must be NULL, a numeric vector, or a GRanges"
}
.v_finite_numeric <- function() function(x) {
  if (!is.numeric(x) || length(x) != 1 || !is.finite(x))
    "must be a single finite numeric"
}
.v_positive_int_or_null <- function() function(x) {
  if (is.null(x)) return(NULL)
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x <= 0 ||
      x != as.integer(x))
    "must be a single positive integer or NULL"
}
.v_positive_int_min <- function(min_val) function(x) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x != as.integer(x) ||
      x < min_val)
    paste0("must be a single integer >= ", min_val)
}
.v_string_or_null <- function() function(x) {
  if (is.null(x)) return(NULL)
  if (!is.character(x) || length(x) != 1 || is.na(x) || !nzchar(x))
    "must be NULL or a single non-empty string"
}
.v_choices <- function(opts) function(x) {
  if (!is.character(x) || length(x) != 1 || !x %in% opts)
    paste0("must be one of: ", paste(opts, collapse = ", "))
}
.v_logical_scalar <- function() function(x) {
  if (!is.logical(x) || length(x) != 1 || is.na(x))
    "must be a single TRUE or FALSE"
}
# ylims: either a length-2 numeric/NA vector (uniform across panels) OR a
# list of such pairs (one per panel). Multi-range plots can use the list
# form to set distinct y limits per panel.
.v_ylims <- function() function(x) {
  if (is.list(x)) {
    bad <- vapply(x, function(p)
      length(p) != 2 || !(is.numeric(p) || all(is.na(p))),
      logical(1))
    if (any(bad))
      return("list ylims must contain length-2 numeric vectors (NA allowed)")
    return(NULL)
  }
  if (length(x) != 2 || !(is.numeric(x) || all(is.na(x))))
    "must be a length-2 numeric vector (NA allowed) or list of such pairs"
}
.v_length2_charNA <- function() function(x) {
  if (length(x) != 2)
    return("must be a length-2 vector of strings (NA allowed)")
  if (!all(vapply(x, function(e) is.na(e) || is.character(e), logical(1))))
    "must be a length-2 vector of strings (NA allowed)"
}
.v_length2_numeric_or_null <- function() function(x) {
  if (is.null(x)) return(NULL)
  if (!is.numeric(x) || length(x) != 2 || anyNA(x))
    "must be NULL or a length-2 numeric vector"
}
.v_function_or_null <- function() function(x) {
  if (!is.null(x) && !is.function(x))
    "must be a function or NULL"
}

# Constructor-specific options, keyed by the tracks that consume them.
# Global defaults stay in the explicit trackvizir() formals so args() remains
# useful. OPTION_SCHEMA joins defaults, validators and scope for all consumers.
.TRACK_LOCAL_OPTIONS <- list(
  box = c("box.alpha", "box.colour", "box.fill", "box.ymax", "box.ymin"),
  boxplot = "boxplot.width", coords = "coords.style",
  density = c("density.style", "line.size", "linetype"),
  dynseq = "genome", seq = "genome",
  errorbar = c("errorbar.width", "low.col", "high.col", "line.size"),
  linerange = c("low.col", "high.col", "line.size"),
  pointrange = c("low.col", "mid.col", "high.col", "line.size", "point.size"),
  heatmap = c("heatmap.colour.high", "heatmap.colour.low", "heatmap.colour.mid",
    "heatmap.group", "heatmap.limits"),
  hline = c("y", "colour", "linetype", "line.size"),
  vline = c("colour", "linetype", "line.size"),
  line = c("linetype", "line.size"),
  logo = c("motif", "logo.fill", "logo.fit.to.height", "logo.flip.neg",
    "logo.min.height", "logo.position", "logo.sort.positions",
    "logo.sort.positions.decreasing", "logo.x.spacer", "logo.y.spacer"),
  lollipop = c("lollipop.point.size", "lollipop.stick.size"),
  point = c("point.size", "point.shape"), quantile = "quantiles",
  scalebar = c("scalebar.label", "scalebar.line.size", "scalebar.position",
    "scalebar.width"),
  scfrag = c("scfrag.group.colour", "scfrag.groups"),
  smooth = c("smooth.method", "smooth.se", "smooth.span"),
  text = c("label.col", "text.anchor", "text.colour", "text.family",
    "text.fontface", "text.hjust", "text.size", "text.vjust"),
  violin = "violin.width")

.option_family <- function(name) {
  prefix <- sub("\\..*$", "", name)
  if (prefix %in% c("anno", "hic", "loop", "pileup", "scfrag", "dynseq",
      "side", "heatmap", "logo", "text", "scalebar")) return(prefix)
  if (grepl("^y[.]|^zero[.]|^ylims$", name)) return("axis")
  if (grepl("^track[.]name", name)) return("labels")
  if (grepl("^bin[.]|^nbins$|^score[.]col$", name)) return("binning")
  if (grepl("^colour[.]|^ignore[.]strand$", name)) return("colour")
  if (grepl("^coord[.]", name)) return("coords")
  "layout"
}

.OPTION_SCHEMA_CACHE <- new.env(parent = emptyenv())
OPTION_SCHEMA <- function() {
  if (!is.null(.OPTION_SCHEMA_CACHE$value)) return(.OPTION_SCHEMA_CACHE$value)
  defaults <- DEFAULT_ARGS()
  validators <- PARAM_VALIDATORS()
  all_tracks <- names(TRACK_BUILDERS)
  opts <- unique(c(names(defaults), unlist(.TRACK_LOCAL_OPTIONS)))
  schema <- lapply(opts, function(name) {
    global <- name %in% names(defaults)
    family <- .option_family(name)
    tracks <- if (global) all_tracks else
      names(.TRACK_LOCAL_OPTIONS)[vapply(.TRACK_LOCAL_OPTIONS,
        function(x) name %in% x, logical(1))]
    # Dedicated global families only have meaning on their matching track.
    if (global && family %in% c("anno", "hic", "loop", "pileup", "scfrag",
        "dynseq", "coords")) tracks <- family
    if (name == "colour.scheme") tracks <- c("seq", "dynseq", "logo")
    if (family == "coords") tracks <- c("coords", "scalebar")
    if (grepl("^zoom[.]", name)) tracks <- "zoom"
    list(default = defaults[[name]], global = global, family = family,
      tracks = tracks, validate = validators[[name]])
  })
  names(schema) <- opts
  .OPTION_SCHEMA_CACHE$value <- schema
  schema
}

check_params <- function(x, where = "trackvizir") {
  schema <- OPTION_SCHEMA()
  global <- identical(where, "trackvizir")
  track <- sub("^track_", "", where)
  reset <- x$reset.params
  x$reset.params <- NULL
  if (!is.null(reset)) {
    if (global)
      stop("[", where, "] `reset.params` is only available on tracks",
        call. = FALSE)
    if (!is.character(reset) || anyNA(reset) || any(!nzchar(reset)))
      stop("[", where, "] `reset.params` must be a character vector of ",
        "global option names", call. = FALSE)
    valid_reset <- names(schema)[vapply(schema, function(s)
      s$global && track %in% s$tracks, logical(1))]
    valid_reset <- setdiff(valid_reset, "ranges")
    bad <- setdiff(reset, valid_reset)
    if (length(bad))
      stop("[", where, "] Cannot reset options without applicable global ",
        "defaults: ", paste(bad, collapse = ", "), call. = FALSE)
  }
  known <- names(schema)
  if (global) known <- known[vapply(schema, function(s) s$global, logical(1))]
  badParams <- names(x)[!names(x) %in% known]
  for (p in badParams) {
    warning("[", where, "] Ignoring the following unknown parameter: ", p,
      immediate. = TRUE, call. = FALSE)
  }
  x <- x[!names(x) %in% badParams]
  if (!global) {
    unused <- names(x)[!vapply(names(x), function(p)
      track %in% schema[[p]]$tracks, logical(1))]
    for (p in unused)
      warning("[", where, "] Ignoring option not applicable to this track: ", p,
        immediate. = TRUE, call. = FALSE)
    x <- x[!names(x) %in% unused]
  }
  for (p in names(x)) {
    validator <- schema[[p]]$validate
    if (is.null(validator)) next
    msg <- validator(x[[p]])
    if (!is.null(msg))
      stop("[", where, "] Invalid `", p, "`: ", msg, call. = FALSE)
  }
  # Reset deliberately wins over constructor defaults or supplied local
  # values; resolve the marker only after global settings are available.
  for (p in unique(reset)) x[[p]] <- structure(list(), class = "trackvizir.reset")
  x
}

collect_args <- function(x) {
  x <- x[!vapply(x, is.null, logical(1))]
  x[!names(x) %in% c("data", "ranges")]
}

get_params <- function(local.params, global.params) {
  defaults <- DEFAULT_ARGS()
  params <- defaults
  allNames <- unique(c(names(defaults), names(local.params),
    names(global.params)))
  for (i in allNames) {
    params[[i]] <- get_arg(i, defaults[[i]], local.params, global.params)
  }
  structure(params, class = "trackvizir.argList")
}

get_arg <- function(arg, default.param, local.params, global.params) {
  if (inherits(local.params[[arg]], "trackvizir.reset")) return(default.param)
  if (!is.null(local.params[[arg]]))
    local.params[[arg]]
  else if (!is.null(global.params[[arg]]))
    global.params[[arg]]
  else
    default.param
}

#' Print global defaults, optionally filtered by family or track
#'
#' @param family Optional family name, such as `"axis"`, `"binning"`,
#'   `"labels"`, `"anno"`, or `"hic"`. Unknown families are rejected.
#' @param track Optional track type, such as `"area"` or `"track_area"`.
#'   Filters dedicated options by their applicable tracks. Shared options
#'   remain available; this is not a guarantee that every shared option affects
#'   every builder. Only global defaults are returned, not constructor defaults.
#' @return Invisibly returns the named list of defaults.
#' @examples
#' defaults <- trackvizir_defaults()
#' head(names(defaults))
#' trackvizir_defaults(family = "binning", track = "area")
#' @export
trackvizir_defaults <- function(family = NULL, track = NULL) {
  defaults <- DEFAULT_ARGS()
  schema <- OPTION_SCHEMA()
  if (!is.null(family)) {
    families <- unique(vapply(schema, function(s) s$family, character(1)))
    if (!is.character(family) || anyNA(family) || any(!family %in% families))
      stop("Unknown option family; choose from: ", paste(families, collapse = ", "),
        call. = FALSE)
    defaults <- defaults[vapply(schema[names(defaults)], function(s)
      s$family %in% family, logical(1))]
  }
  if (!is.null(track)) {
    if (!is.character(track) || length(track) != 1L || is.na(track))
      stop("`track` must name one track type", call. = FALSE)
    track <- sub("^track_", "", track)
    if (!track %in% names(TRACK_BUILDERS))
      stop("Unknown track type: ", track, call. = FALSE)
    defaults <- defaults[vapply(schema[names(defaults)], function(s)
      track %in% s$tracks, logical(1))]
  }
  lines <- vapply(seq_along(defaults), function(i) {
    val <- if (is.null(defaults[[i]])) "NULL"
      else paste0(format(defaults[[i]]), collapse = ", ")
    paste0(names(defaults)[i], ": ", val)
  }, character(1))
  writeLines(lines)
  invisible(defaults)
}
