#' trackvizir: Sequence track data plotter
#'
#' @description
#' Plots sequence-track data (ChIP-seq, methylation, RNA-seq, annotations,
#' and so on) using ggplot2. Tracks are composed with the `+` operator, the
#' same way you'd layer a ggplot; once the group is assembled, it is rendered
#' with [plot_tracks()] or saved with [save_tracks()].
#'
#' @keywords internal
#' @aliases trackvizir-package
"_PACKAGE"

#' @importFrom AnnotationDbi mapIds
#' @importFrom grDevices dev.list dev.size dev.cur dev.set dev.off png rgb
#' @importFrom GenomicRanges GRanges GRangesList strand "strand<-" mcols
#'   "mcols<-" countOverlaps coverage makeGRangesFromDataFrame binnedAverage
#' @importFrom GenomeInfoDb seqnames seqlevels "seqlevels<-" seqinfo "seqinfo<-"
#'   seqlengths "seqlengths<-"
#' @importFrom IRanges IRanges Views viewSums viewMins viewMaxs ranges
#'   "ranges<-" width start end "start<-" "end<-" subsetByOverlaps tile
#' @importFrom S4Vectors split
#' @importFrom methods is
#' @importFrom stats setNames
#' @importFrom withr with_seed
#' @importFrom grid unit textGrob viewport pushViewport popViewport gpar
#'   widthDetails convertUnit convertWidth convertHeight rasterGrob grid.draw
#' @importFrom ggplot2 ggplot ggsave ggproto aes geom_segment geom_bar
#'   geom_area geom_point geom_line geom_path geom_tile geom_rect geom_text
#'   geom_polygon geom_boxplot geom_violin geom_ribbon geom_errorbar
#'   geom_linerange geom_pointrange geom_smooth scale_y_continuous
#'   scale_x_continuous scale_fill_manual scale_colour_manual
#'   scale_colour_identity
#'   scale_fill_identity scale_alpha_identity scale_fill_gradient2
#'   scale_fill_gradientn scale_fill_viridis_c expansion annotate ylab labs
#'   theme theme_bw theme_void
#'   element_blank element_line element_text element_rect margin
#'   coord_cartesian
#' @importFrom patchwork wrap_plots wrap_elements inset_element plot_layout
#'   plot_spacer
NULL

# Silence R CMD check for ggplot2's NSE: using rlang::.data is preferred but
# referencing it through `.data$x` already does that; we just need to declare
# the helper itself as a global.
utils::globalVariables(c(".data"))
