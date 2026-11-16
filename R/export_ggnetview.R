#' Save a ggNetView with sensible defaults
#'
#' @param p Plot to save. Required.
#' @param filename  File name to create on disk.
#' @param height Required plot height in inches.
#' @param width Required plot width in inches.
#' @param limitsize Logical, default FALSE. When TRUE, images larger than
#'   50 by 50 inches are rejected to prevent accidental pixel dimensions.
#' @param dpi Plot resolution. Also accepts a string input: "retina" (320), "print" (300), or "screen" (72). Only applies when converting pixel units, as is typical for raster output types.
#'
#' @returns a graph output
#' @export
#'
#' @examples
#' \donttest{
#' data(ppi_example)
#' obj <- build_graph_from_df(
#'   df              = ppi_example$ppi,
#'   node_annotation = ppi_example$annotation
#' )
#' p <- ggNetView(obj, layout = "fr", layout_module = "adjacent")
#' tmp <- tempfile(fileext = ".png")
#' export_ggnetview(p, filename = tmp, height = 6, width = 6)
#' file.exists(tmp)
#' }
export_ggnetview <- function(p, filename, height, width, limitsize = FALSE, dpi = 300){
  ggplot2::ggsave(filename = filename,
                  plot = p,
                  height = height,
                  width = width,
                  limitsize = limitsize,
                  dpi = dpi
                  )
}
