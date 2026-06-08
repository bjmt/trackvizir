#' Read a bigWig file into a stranded GRanges
#'
#' Wrapper around [rtracklayer::import.bw()] that reads a `+`-strand bigWig,
#' optionally combines it with a `-`-strand bigWig, and (optionally) negates
#' the minus-strand scores so they sit below zero on a stacked plot.
#'
#' @param plus Path to the `+`-strand bigWig.
#' @param minus Optional path to the `-`-strand bigWig.
#' @param ranges Optional [GenomicRanges::GRanges] restricting the import.
#' @param minus.is.negative If `TRUE`, multiply minus-strand scores by `-1`.
#'
#' @return A sorted [GenomicRanges::GRanges].
#' @examples
#' if (.Platform$OS.type != "windows") {
#'   gr <- GenomicRanges::GRanges("chr1",
#'     IRanges::IRanges(seq(1, 901, by = 100), width = 100),
#'     score = seq_len(10))
#'   GenomeInfoDb::seqlengths(gr) <- c(chr1 = 1000)
#'   bw <- tempfile(fileext = ".bw")
#'   rtracklayer::export.bw(gr, bw)
#'   read_bw(bw)
#' }
#' @export
read_bw <- function(plus, minus = NULL, ranges = NULL,
  minus.is.negative = FALSE) {
  imp <- function(f) {
    if (is.null(ranges)) rtracklayer::import.bw(f)
    else rtracklayer::import.bw(f, which = ranges)
  }
  track <- imp(plus)
  strand(track) <- "+"
  if (!is.null(minus)) {
    minus <- imp(minus)
    strand(minus) <- "-"
    if (minus.is.negative) minus$score <- minus$score * -1
    track <- c(track, minus)
  }
  sort(track)
}

#' Read a bedGraph file into a stranded GRanges
#'
#' @inheritParams read_bw
#' @return A sorted [GenomicRanges::GRanges].
#' @examples
#' gr <- GenomicRanges::GRanges("chr1",
#'   IRanges::IRanges(seq(1, 901, by = 100), width = 100), score = seq_len(10))
#' GenomeInfoDb::seqlengths(gr) <- c(chr1 = 1000)
#' bg <- tempfile(fileext = ".bedGraph")
#' rtracklayer::export.bedGraph(gr, bg)
#' read_bg(bg)
#' @export
read_bg <- function(plus, minus = NULL, ranges = NULL,
  minus.is.negative = FALSE) {
  imp <- function(f) {
    if (is.null(ranges)) rtracklayer::import.bedGraph(f)
    else rtracklayer::import.bedGraph(f, which = ranges)
  }
  track <- imp(plus)
  strand(track) <- "+"
  if (!is.null(minus)) {
    minus <- imp(minus)
    if (minus.is.negative) minus$score <- minus$score * -1
    strand(minus) <- "-"
    track <- c(track, minus)
  }
  sort(track)
}

# Standard positional column names for the headerless BEDPE and BED layouts,
# so callers can address fields by name after reading a header-less file.
.BEDPE_COLS <- c("chrom1", "start1", "end1", "chrom2", "start2", "end2",
  "name", "score", "strand1", "strand2")
.BED_COLS <- c("chrom", "start", "end", "name", "score", "strand")

# Read `file` into a data.frame. A data.frame passes through unchanged. The
# "table" layout is read with its own header; the headerless "bedpe" / "bed"
# layouts get their standard fields named positionally so the rest of the code
# can address them by name.
.read_interval_df <- function(file, format, where, ...) {
  if (is.data.frame(file)) return(file)
  if (format == "table") return(utils::read.delim(file, ...))
  std <- if (format == "bedpe") .BEDPE_COLS else .BED_COLS
  min_cols <- if (format == "bedpe") 6L else 3L
  df <- utils::read.delim(file, header = FALSE, ...)
  if (ncol(df) < min_cols)
    stop("[", where, "] a ", format, " file needs at least ", min_cols,
      " columns; found ", ncol(df), call. = FALSE)
  k <- min(ncol(df), length(std))
  colnames(df)[seq_len(k)] <- std[seq_len(k)]
  df
}

# Resolve a by-position score.col (an integer) to the matching column name.
.resolve_score_col <- function(score.col, df, where) {
  if (is.numeric(score.col)) {
    if (score.col < 1L || score.col > ncol(df))
      stop("[", where, "] `score.col` position ", score.col, " is out of ",
        "range (", ncol(df), " columns)", call. = FALSE)
    score.col <- colnames(df)[score.col]
  }
  score.col
}

#' Read a Hi-C contact list into a GInteractions
#'
#' Read a tab-delimited list of pairwise contacts into the
#' [InteractionSet::GInteractions] that [track_hic()] expects. Each row is one
#' contact: two anchors (chrom / start / end each) and a numeric value. Two
#' layouts are understood, chosen with `format`:
#'
#' * `"table"` (the default): a file with a header naming the anchor columns,
#'   such as the output of `cooler dump --join`. The anchor and value columns
#'   are addressed by name (`anchor.cols`, `score.col`).
#' * `"bedpe"`: the headerless BEDPE layout `chrom1 start1 end1 chrom2 start2
#'   end2 [name score strand1 strand2 ...]`. The six anchor columns are taken
#'   positionally; `score.col` then picks the value column, by name (the
#'   standard column 8 is named `"score"`) or by position (e.g. `score.col =
#'   8`).
#'
#' `file` may also be a `data.frame` you have already assembled, in which case
#' it is used as-is and `format` is ignored.
#'
#' Contact coordinates are assumed half-open and 0-based (the BED / BEDPE /
#' cooler convention); set `zero.based = FALSE` if your file is already
#' 1-based. When `ranges` is supplied, only contacts whose *both* anchors
#' overlap it are kept, matching what `track_hic()` draws.
#'
#' This needs the \pkg{InteractionSet} package, a soft (Suggested) dependency.
#'
#' @param file Path to a tab-delimited contact file, or a `data.frame` of
#'   contacts.
#' @param ranges Optional [GenomicRanges::GRanges] restricting the import to
#'   contacts overlapping the window.
#' @param score.col Column holding the contact value, by name or by position;
#'   it becomes the metadata column `track_hic()` reads. `NULL` (the default)
#'   uses `"count"` for `format = "table"` and column 8 (`"score"`) for
#'   `format = "bedpe"`.
#' @param format One of `"table"` (named-column, e.g. `cooler dump --join`) or
#'   `"bedpe"` (headerless, positional). Ignored when `file` is a `data.frame`.
#' @param anchor.cols Length-6 character vector naming the anchor columns, in
#'   the order chrom / start / end for the first anchor then the second. Used
#'   for `format = "table"` (and data frames); for `"bedpe"` the first six
#'   columns are taken positionally. Defaults to the `cooler dump --join`
#'   names.
#' @param zero.based If `TRUE` (the default), treat the start columns as
#'   0-based half-open and shift them to 1-based inclusive.
#' @param ... Passed to [utils::read.delim()] when `file` is a path (e.g.
#'   `comment.char`, `nrows`).
#'
#' @return A [InteractionSet::GInteractions] with the contact value in its
#'   `mcols()`.
#' @examples
#' data(tv_example)
#' if (requireNamespace("InteractionSet", quietly = TRUE)) {
#'   read_hic(tv_example$contacts)
#' }
#' @export
read_hic <- function(file, ranges = NULL, score.col = NULL,
  format = c("table", "bedpe"),
  anchor.cols = c("chrom1", "start1", "end1", "chrom2", "start2", "end2"),
  zero.based = TRUE, ...) {
  format <- match.arg(format)
  if (!requireNamespace("InteractionSet", quietly = TRUE))
    stop("[read_hic] requires the 'InteractionSet' package; install it to ",
      "read Hi-C contacts", call. = FALSE)
  if (length(anchor.cols) != 6L)
    stop("[read_hic] `anchor.cols` must name 6 columns (chrom/start/end for ",
      "each anchor)", call. = FALSE)

  # Headerless BEDPE files address their anchors positionally; a data.frame is
  # taken as-is, so `format` only matters when reading from a path.
  bedpe_file <- !is.data.frame(file) && format == "bedpe"
  df <- .read_interval_df(file, format, "read_hic", ...)
  if (bedpe_file) anchor.cols <- .BEDPE_COLS[seq_len(6)]
  if (is.null(score.col)) score.col <- if (bedpe_file) "score" else "count"
  score.col <- .resolve_score_col(score.col, df, "read_hic")

  need <- c(anchor.cols, score.col)
  missing <- setdiff(need, colnames(df))
  if (length(missing))
    stop("[read_hic] column(s) not found: ", paste(missing, collapse = ", "),
      call. = FALSE)

  off <- if (isTRUE(zero.based)) 1L else 0L
  a1 <- GRanges(df[[anchor.cols[1]]],
    IRanges(df[[anchor.cols[2]]] + off, df[[anchor.cols[3]]]))
  a2 <- GRanges(df[[anchor.cols[4]]],
    IRanges(df[[anchor.cols[5]]] + off, df[[anchor.cols[6]]]))
  gi <- InteractionSet::GInteractions(a1, a2)
  mcols(gi)[[score.col]] <- df[[score.col]]

  if (!is.null(ranges)) {
    keep <- countOverlaps(a1, ranges) > 0L & countOverlaps(a2, ranges) > 0L
    gi <- gi[keep]
  }
  gi
}

#' Read loops into a GRanges of anchor-to-anchor spans
#'
#' Read paired-anchor contacts (the same `"table"` and `"bedpe"` inputs as
#' [read_hic()]), or a plain `"bed"` file, into the simple `GRanges` that
#' [track_loop()] expects: one range per loop, spanning from the first anchor
#' to the second. Unlike [read_hic()] this returns a `GRanges` (not a
#' `GInteractions`), and needs no extra packages.
#'
#' Each anchor in a paired record is an interval; `anchor` chooses the single
#' coordinate taken from it, the same way on both anchors:
#'
#' * `"centre"` (the default): the midpoint of the anchor.
#' * `"start"` / `"end"`: the left / right edge of the anchor.
#'
#' For `format = "bed"` each feature is already one interval whose own two ends
#' are the loop's anchors, so the loop spans the feature start to end and
#' `anchor` has no effect.
#'
#' Anchors on different chromosomes cannot be drawn on one linear axis, so
#' inter-chromosomal pairs are dropped (with a message). Coordinates are taken
#' as 0-based half-open unless `zero.based = FALSE`. When `ranges` is supplied,
#' only loops overlapping it are kept.
#'
#' @param file Path to a contact / loop file, or a `data.frame` of one.
#' @param ranges Optional [GenomicRanges::GRanges] restricting the import to
#'   loops overlapping the window.
#' @param format One of `"table"` (named-column, e.g. `cooler dump --join`),
#'   `"bedpe"` (headerless, paired anchors) or `"bed"` (headerless, single
#'   interval per loop). Ignored when `file` is a `data.frame`, except that
#'   `"bed"` still selects single-interval handling.
#' @param anchor One of `"centre"`, `"start"` or `"end"`: which single
#'   coordinate to take from each anchor interval. No effect for `"bed"`.
#' @param score.col Optional column to carry across as a per-loop value (for
#'   `track_loop()`'s `loop.size.col` / `loop.colour.col`), by name or
#'   position. `NULL` (the default) carries `"count"` (`"table"`) or `"score"`
#'   (`"bedpe"` / `"bed"`) when such a column is present, and otherwise none.
#' @param anchor.cols Length-6 character vector naming the anchor columns
#'   (chrom / start / end for each anchor) for `format = "table"` and data
#'   frames; for `"bedpe"` the first six columns are taken positionally.
#' @param bed.cols Length-3 character vector naming the chrom / start / end
#'   columns for `format = "bed"`.
#' @param zero.based If `TRUE` (the default), treat the start columns as
#'   0-based half-open and shift them to 1-based inclusive.
#' @param ... Passed to [utils::read.delim()] when `file` is a path.
#'
#' @return A [GenomicRanges::GRanges], one range per loop, with any carried
#'   value in its `mcols()`.
#' @examples
#' data(tv_example)
#' read_loops(tv_example$contacts)
#' @export
read_loops <- function(file, ranges = NULL,
  format = c("table", "bedpe", "bed"),
  anchor = c("centre", "start", "end"), score.col = NULL,
  anchor.cols = c("chrom1", "start1", "end1", "chrom2", "start2", "end2"),
  bed.cols = c("chrom", "start", "end"), zero.based = TRUE, ...) {
  format <- match.arg(format)
  anchor <- match.arg(anchor)
  if (length(anchor.cols) != 6L)
    stop("[read_loops] `anchor.cols` must name 6 columns (chrom/start/end ",
      "for each anchor)", call. = FALSE)
  if (length(bed.cols) != 3L)
    stop("[read_loops] `bed.cols` must name 3 columns (chrom/start/end)",
      call. = FALSE)

  is_df <- is.data.frame(file)
  df <- .read_interval_df(file, format, "read_loops", ...)
  off <- if (isTRUE(zero.based)) 1L else 0L
  # Collapse an anchor interval [s, e] to one coordinate per `anchor`.
  anchor_pt <- function(s, e) switch(anchor,
    start = s, end = e, centre = round((s + e) / 2))

  if (format == "bed") {
    miss <- setdiff(bed.cols, colnames(df))
    if (length(miss))
      stop("[read_loops] column(s) not found: ", paste(miss, collapse = ", "),
        call. = FALSE)
    seqn <- as.character(df[[bed.cols[1]]])
    p1 <- df[[bed.cols[2]]] + off            # the feature's own ends are the
    p2 <- df[[bed.cols[3]]]                   # loop's two anchors
    keep <- rep(TRUE, nrow(df))
  } else {
    if (!is_df && format == "bedpe") anchor.cols <- .BEDPE_COLS[seq_len(6)]
    miss <- setdiff(anchor.cols, colnames(df))
    if (length(miss))
      stop("[read_loops] column(s) not found: ", paste(miss, collapse = ", "),
        call. = FALSE)
    c1 <- as.character(df[[anchor.cols[1]]])
    c2 <- as.character(df[[anchor.cols[4]]])
    p1 <- anchor_pt(df[[anchor.cols[2]]] + off, df[[anchor.cols[3]]])
    p2 <- anchor_pt(df[[anchor.cols[5]]] + off, df[[anchor.cols[6]]])
    keep <- c1 == c2
    if (any(!keep))
      message("[read_loops] dropped ", sum(!keep),
        " inter-chromosomal loop(s)")
    seqn <- c1
  }

  seqn <- seqn[keep]; p1 <- p1[keep]; p2 <- p2[keep]
  df <- df[keep, , drop = FALSE]
  gr <- GRanges(seqn,
    IRanges(as.integer(pmin(p1, p2)), as.integer(pmax(p1, p2))))

  # Carry a per-loop value when present. Loops need none, so a missing default
  # column is silently skipped; an explicitly named missing column errors.
  score_explicit <- !is.null(score.col)
  if (is.null(score.col))
    score.col <- if (format == "table") "count" else "score"
  score.col <- .resolve_score_col(score.col, df, "read_loops")
  if (score.col %in% colnames(df))
    mcols(gr)[[score.col]] <- df[[score.col]]
  else if (score_explicit)
    stop("[read_loops] column not found: ", score.col, call. = FALSE)

  if (!is.null(ranges)) gr <- subsetByOverlaps(gr, ranges)
  gr
}

# Query a bgzipped, tabix-indexed fragments file for the lines overlapping
# `ranges`, returning them as a character-column data.frame (the caller coerces
# types). Requires Rsamtools, checked by the caller before this is reached.
.read_scfrag_tabix <- function(file, ranges, ncols) {
  lines <- unlist(Rsamtools::scanTabix(Rsamtools::TabixFile(file),
    param = ranges), use.names = FALSE)
  if (!length(lines))
    return(as.data.frame(matrix(character(0), ncol = ncols),
      stringsAsFactors = FALSE))
  # Parse via read.delim so ragged or extra columns are handled gracefully and
  # numeric columns are typed.
  utils::read.delim(text = lines, header = FALSE, sep = "\t",
    stringsAsFactors = FALSE)
}

#' Read a 10x single-cell ATAC fragments file into a GRanges
#'
#' Read a 10x Genomics fragments file (the `fragments.tsv.gz` produced by Cell
#' Ranger ATAC, and used by ArchR / Signac) into the `GRanges` that
#' [track_scfrag()] expects: one range per fragment, with the cell barcode and
#' the duplicate count carried in `mcols()`. The file is a tab-delimited
#' BED-like table whose first five columns are chrom, start, end, barcode and
#' count, with coordinates 0-based half-open and optional `#` comment header
#' lines.
#'
#' When `ranges` is supplied and the file is bgzipped and tabix-indexed (a
#' `<file>.tbi` sits beside it), only the overlapping region is read, via the
#' \pkg{Rsamtools} package (a soft, Suggested dependency). Without an index, or
#' without \pkg{Rsamtools}, the whole file is read and then filtered (fine for a
#' small or pre-subset file, slow for a genome-wide one); a message notes when
#' this happens. `file` may also be a `data.frame` you have already assembled,
#' whose first five columns are taken positionally and used as-is.
#'
#' @param file Path to an (optionally bgzipped) fragments file, or a
#'   `data.frame` of fragments. The first five columns are read as chrom /
#'   start / end / barcode / count; a four-column file (no count) is allowed.
#' @param ranges Optional [GenomicRanges::GRanges] restricting the import to
#'   fragments overlapping the window. Read through the tabix index when one is
#'   available.
#' @param barcodes Optional character vector of cell barcodes; only fragments
#'   from these barcodes are kept (filtered after reading).
#' @param zero.based If `TRUE` (the default), treat the start column as 0-based
#'   half-open and shift it to 1-based inclusive (the 10x convention).
#' @param ... Passed to [utils::read.delim()] when the whole file is read (e.g.
#'   `nrows`).
#'
#' @return A [GenomicRanges::GRanges], one range per fragment, with `barcode`
#'   (character) and `count` (integer) in its `mcols()`.
#' @examples
#' frags <- data.frame(
#'   chrom   = "chr1",
#'   start   = c(100, 500, 900, 1500),
#'   end     = c(180, 640, 980, 1620),
#'   barcode = c("cell_A", "cell_B", "cell_A", "cell_C"),
#'   count   = c(2, 1, 3, 1))
#' read_scfrag(frags, barcodes = c("cell_A", "cell_B"))
#' @export
read_scfrag <- function(file, ranges = NULL, barcodes = NULL,
  zero.based = TRUE, ...) {
  cols <- c("chrom", "start", "end", "barcode", "count")
  indexed   <- !is.data.frame(file) &&
    (file.exists(paste0(file, ".tbi")) || file.exists(paste0(file, ".csi")))
  have_rsam <- requireNamespace("Rsamtools", quietly = TRUE)
  use_tabix <- !is.null(ranges) && indexed && have_rsam

  if (use_tabix) {
    if (!any(as.character(seqnames(ranges)) %in%
        Rsamtools::seqnamesTabix(Rsamtools::TabixFile(file))))
      warning("[read_scfrag] none of the requested seqnames are present in ",
        "the fragments index; check chromosome naming (e.g. 'chr1' vs '1')",
        call. = FALSE)
    df <- .read_scfrag_tabix(file, ranges, length(cols))
  } else {
    if (!is.null(ranges) && !is.data.frame(file)) {
      reason <- if (!indexed) "no tabix index was found beside the file"
        else "the 'Rsamtools' package is not installed"
      message("[read_scfrag] ", reason, "; reading the whole file then ",
        "filtering (install Rsamtools and index the file for fast region reads)")
    }
    df <- if (is.data.frame(file)) file
      else utils::read.delim(file, header = FALSE, comment.char = "#", ...)
  }

  if (ncol(df) < 4L)
    stop("[read_scfrag] a fragments file needs at least 4 columns ",
      "(chrom, start, end, barcode); found ", ncol(df), call. = FALSE)
  k <- min(ncol(df), length(cols))
  colnames(df)[seq_len(k)] <- cols[seq_len(k)]

  off <- if (isTRUE(zero.based)) 1L else 0L
  gr <- GRanges(as.character(df$chrom),
    IRanges(as.integer(df$start) + off, as.integer(df$end)))
  mcols(gr)$barcode <- as.character(df$barcode)
  mcols(gr)$count <- if ("count" %in% colnames(df)) as.integer(df$count)
    else NA_integer_

  if (!is.null(barcodes))
    gr <- gr[mcols(gr)$barcode %in% barcodes]
  # Tabix already restricted to the region; a whole-file read still needs it.
  if (!is.null(ranges) && !use_tabix) gr <- subsetByOverlaps(gr, ranges)
  gr
}
