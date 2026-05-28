# Internal: wrap a ggplot2 geom layer so that, at draw time, the geom is
# rendered into an in-memory PNG via `grDevices::png()` and the result is
# laid back onto the plot as a `grid::rasterGrob()`. Used by build_track()
# when `rasterize = TRUE` is set on a track or globally. Drops file size
# and draw time for tracks with many tiles / polygons (e.g. track_density,
# track_logo over wide windows) at the cost of resolution.
#
# Ported from msaviz::rasterGeom() (GPL-3, same author).
rasterize_geom <- function(geomObj, png.dpi = 150, png.bg = NA,
  png.type = getOption("bitmapType"), png.antialias = "none",
  raster.interpolate = FALSE) {

  if (!requireNamespace("png", quietly = TRUE))
    stop("[rasterize] requires the `png` package; install it with ",
      "install.packages(\"png\")", call. = FALSE)
  if (is.null(geomObj) || !inherits(geomObj, c("Layer", "ggproto")) ||
      is.null(geomObj$geom) || !is.function(geomObj$geom$draw_panel))
    stop("[rasterize] expected a ggplot2 geom layer", call. = FALSE)

  ggplot2::ggproto(NULL, geomObj, geom = ggplot2::ggproto(NULL, geomObj$geom,
    draw_panel = function(...) {
      g <- geomObj$geom$draw_panel(...)
      vp <- if (is.null(g$vp)) grid::viewport() else g$vp
      npc1 <- grid::unit(1, "npc")
      width <- grid::convertWidth(npc1, "in", valueOnly = TRUE)
      height <- grid::convertHeight(npc1, "in", valueOnly = TRUE)
      cdev <- grDevices::dev.cur()
      on.exit(grDevices::dev.set(cdev), add = TRUE)
      f <- tempfile(fileext = ".png")
      on.exit(unlink(f), add = TRUE)
      png_args <- list(filename = f, width = width, height = height,
        units = "in", res = png.dpi, bg = png.bg, antialias = png.antialias)
      if (!is.null(png.type) && nzchar(png.type)) {
        png_args$type <- png.type
      }
      do.call(grDevices::png, png_args)
      grid::pushViewport(vp)
      grid::grid.draw(g)
      grid::popViewport()
      grDevices::dev.off()
      img <- png::readPNG(f)
      img <- matrix(grDevices::rgb(red = as.vector(img[, , 1]),
        green = as.vector(img[, , 2]), blue = as.vector(img[, , 3]),
        alpha = as.vector(img[, , 4])), dim(img)[1], dim(img)[2])
      grid::rasterGrob(img, height = npc1, width = npc1,
        interpolate = raster.interpolate)
    }
  ))
}

# Apply rasterize_geom to every layer of a ggplot in place. Called from
# build_track() right after the track builder runs, before highlight
# rects and extra.ggplot layers are appended — so highlights and user
# extras remain vector.
apply_rasterize <- function(p, dpi) {
  if (is.null(p) || is.null(p$layers) || !length(p$layers)) return(p)
  for (i in seq_along(p$layers)) {
    p$layers[[i]] <- rasterize_geom(p$layers[[i]], png.dpi = dpi)
  }
  p
}
