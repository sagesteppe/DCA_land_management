#' Priority-rank map: overview + three focal-region insets
#'
#' Helpers that build the manuscript's survey-unit prioritisation figure: an
#' overview of the full prediction surface (A) with the focal regions boxed, and
#' three zoomed insets (B-D) of the units coloured by priority rank over an
#' OpenStreetMap basemap. \code{rank_map()} is the entry point; the other
#' functions are its parts and can be used on their own. All geometries are
#' handled in Web Mercator (EPSG:3857), the CRS of the basemap tiles.
#'
#' Needs ggplot2, patchwork, sf, terra, tidyterra, ggspatial, ggnewscale,
#' maptiles and scales (all attached or namespaced here, none loaded for you).

#' Cached, block-aggregated prediction surface in Web Mercator
#'
#' Aggregates the surface by \code{fact} with \code{max} (so small hot spots stay
#' visible) and projects it to EPSG:3857. The slow step is cached to \code{cache}
#' and redone only if \code{pr_tif} is newer.
#'
#' @param pr_tif Path to the prediction (Pr) raster.
#' @param cache Path of the cached GeoTIFF to read/write.
#' @param fact Aggregation factor.
#' @return A single-layer SpatRaster named \code{Pr}.
#' @export
rank_pr_basemap <- function(pr_tif, cache, fact = 4) {
  if (!file.exists(cache) || file.mtime(cache) < file.mtime(pr_tif)) {
    dir.create(dirname(cache), showWarnings = FALSE, recursive = TRUE)
    terra::rast(pr_tif) |>
      terra::aggregate(fact = fact, fun = "max", na.rm = TRUE) |>
      terra::project("EPSG:3857", method = "near") |>
      terra::writeRaster(cache, overwrite = TRUE)
  }
  r <- terra::rast(cache)
  names(r) <- "Pr"
  r
}

#' Boundary of the main AOA blobs
#'
#' Polygonises the binary AOA raster (1 = inside), then keeps the largest
#' polygons until together they hold at least \code{keep} of the AOA area, so
#' scattered specks do not clutter the overview.
#'
#' @param aoa_tif Path to the binary AOA raster.
#' @param keep Cumulative area fraction to retain.
#' @return An sf object of polygon boundaries in EPSG:3857.
#' @export
rank_aoa_outline <- function(aoa_tif, keep = 0.9) {
  aoa_r <- terra::rast(aoa_tif)
  poly <- terra::as.polygons(terra::classify(aoa_r, cbind(0, NA)), dissolve = TRUE) |>
    sf::st_as_sf()
  poly <- suppressWarnings(sf::st_cast(poly, "POLYGON")) |>
    sf::st_transform(3857)
  a <- as.numeric(sf::st_area(poly))
  poly <- poly[order(-a), ]
  cum <- cumsum(sort(a, decreasing = TRUE)) / sum(a)
  sf::st_boundary(poly[seq_len(which(cum >= keep)[1]), ])
}

#' OpenStreetMap basemap for a bounding box
#'
#' Individual tiles are cached in \code{tile_dir}. maptiles also caches stitched
#' composites, which go stale when a panel extent is edited, so those are dropped
#' first (the tile PNGs stay).
#'
#' @param bb An sf bbox.
#' @param zoom Tile zoom level.
#' @param tile_dir Cache directory.
#' @return A SpatRaster of the (cropped) tiles.
#' @export
rank_basemap <- function(bb, zoom, tile_dir) {
  dir.create(tile_dir, showWarnings = FALSE, recursive = TRUE)
  unlink(list.files(file.path(tile_dir, "OpenStreetMap"),
                    pattern = "\\.tif(\\.aux\\.xml)?$", full.names = TRUE))
  maptiles::get_tiles(sf::st_as_sfc(bb), provider = "OpenStreetMap", zoom = zoom,
                      crop = TRUE, project = FALSE, cachedir = tile_dir, verbose = FALSE)
}

#' Shared colour scale for the AOA boundary and presence legend
#'
#' One scale for the overview and the insets, so the levels line up. Insets pass
#' \code{guide_on = FALSE} to suppress their copy; the overview's is the only one
#' drawn.
#'
#' @param guide_on Draw the legend?
#' @return A ggplot2 scale.
#' @export
rank_legend_scale <- function(guide_on = TRUE) {
  cols <- c("AOA boundary" = "#1f4e9c", "Presence" = "#111111")
  ggplot2::scale_colour_manual(
    name = NULL, values = cols, limits = names(cols), drop = FALSE,
    guide = if (!guide_on) "none" else ggplot2::guide_legend(
      order = 2,
      override.aes = list(linetype = c(1, 0), shape = c(NA, 1),
                          linewidth = c(0.6, NA), size = c(NA, 1.5))
    )
  )
}

#' Layers for units already surveyed (occupied or confirmed absent)
#'
#' Surveyed units are not candidates, so they sit outside the rank gradient: a
#' flat green for units holding a known presence and a flat purple for units
#' with a field absence and no presence. A second fill scale (ggnewscale) gives
#' them their own legend keys.
#'
#' @param occupied_sf,absent_sf Units (EPSG:3857), or NULL for none.
#' @param guide_on Draw the legend entries? Insets suppress theirs.
#' @return A list of ggplot2 layers/scales (empty if both are NULL).
#' @export
rank_status_layers <- function(occupied_sf = NULL, absent_sf = NULL, guide_on = TRUE) {
  if (is.null(occupied_sf) && is.null(absent_sf)) return(NULL)
  cols <- c("Present" = "#1a9641", "Absent" = "#7b3294")
  edge <- c("Present" = "#0b5d1e", "Absent" = "#3f1a52")
  lay <- function(x, lab) if (!is.null(x)) ggplot2::geom_sf(
    data = x, ggplot2::aes(fill = lab), colour = edge[[lab]], linewidth = 0.1)
  list(
    ggnewscale::new_scale_fill(),
    lay(absent_sf, "Absent"),
    lay(occupied_sf, "Present"),
    ggplot2::scale_fill_manual(name = "Surveyed", values = cols, limits = names(cols), drop = FALSE,
      guide = if (guide_on) ggplot2::guide_legend(order = 4) else "none")
  )
}

#' One panel of the rank map
#'
#' @param bb Panel extent (sf bbox, EPSG:3857).
#' @param units_sf Units to draw (EPSG:3857), with a \code{rank} column.
#' @param rank_range \code{c(min, max)} of rank across the unvisited units, so
#'   every panel shares one colour scale.
#' @param occupied_sf,absent_sf Optional surveyed units (known presence / field
#'   absence only), drawn in flat colours outside the rank palette; see
#'   \code{rank_status_layers}.
#' @param tile_dir Basemap tile cache (used when \code{base} is NULL).
#' @param zoom Tile zoom level (used when \code{base} is NULL).
#' @param label Panel subtitle.
#' @param rank_cols Colours, rank 1 (highest priority) first.
#' @param boxes,tags Optional named lists of bboxes to outline and the tag
#'   letters to label them with.
#' @param north_arrow Add a north arrow?
#' @param hint Scale-bar width hint.
#' @param overlays Extra ggplot layers drawn above the units.
#' @param base Replacement basemap layer(s); default is the OSM tiles.
#' @return A ggplot.
#' @export
rank_panel <- function(bb, units_sf, rank_range, tile_dir, occupied_sf = NULL, absent_sf = NULL, zoom = 12, label = NULL,
                       rank_cols = c("#67000d", "#d7301f", "#fc8d59", "#fdbb84", "#969696"),
                       boxes = NULL, tags = NULL, north_arrow = FALSE, hint = 0.25,
                       overlays = NULL, base = NULL) {
  p <- ggplot2::ggplot() +
    (if (is.null(base)) {
      tidyterra::geom_spatraster_rgb(data = rank_basemap(bb, zoom, tile_dir), maxcell = 5e6)
    } else base) +
    ggplot2::geom_sf(data = units_sf, ggplot2::aes(fill = rank), colour = NA, alpha = 1) +
    ggplot2::scale_fill_gradientn(
      colours = rank_cols, transform = "log10", name = "Priority rank",
      limits = rank_range, breaks = c(1, 10, 100, 1000, 10000),
      labels = scales::label_comma(),
      guide = ggplot2::guide_colourbar(order = 3, barwidth = ggplot2::unit(4.5, "cm"),
                                       barheight = ggplot2::unit(0.4, "cm"))
    ) +
    rank_status_layers(occupied_sf, absent_sf, guide_on = !is.null(base)) +  # only the overview (custom base) carries the legend
    overlays +
    ggplot2::coord_sf(xlim = bb[c("xmin", "xmax")], ylim = bb[c("ymin", "ymax")],
                      expand = FALSE, crs = 3857) +
    ggspatial::annotation_scale(location = "bl", width_hint = hint, text_cex = 0.7) +
    ggplot2::labs(subtitle = label) +
    ggplot2::theme_void(base_size = 10) +
    ggplot2::theme(panel.border = ggplot2::element_rect(colour = "grey30", fill = NA),
                   plot.subtitle = ggplot2::element_text(face = "bold"))
  for (nm in names(boxes)) {
    b <- boxes[[nm]]
    p <- p +
      ggplot2::annotate("rect", xmin = b[["xmin"]], xmax = b[["xmax"]],
                        ymin = b[["ymin"]], ymax = b[["ymax"]],
                        fill = NA, colour = "black", linewidth = 0.5) +
      ggplot2::annotate("label", x = b[["xmin"]], y = b[["ymax"]], label = tags[[nm]],
                        size = 3, hjust = 1, vjust = 0, linewidth = 0,
                        label.padding = ggplot2::unit(1, "pt"),
                        fill = ggplot2::alpha("white", 0.8))
  }
  if (north_arrow) {
    p <- p + ggspatial::annotation_north_arrow(
      location = "tr", style = ggspatial::north_arrow_minimal(), height = ggplot2::unit(0.8, "cm"))
  }
  p
}

#' Patchwork design for the overview + three insets
#'
#' A (overview) over B on the left; C over D on the right. Each panel is a
#' fixed-aspect map, so sizes come from the extents' own aspect ratios (no dead
#' white bands): the left column has width 2 and the right column's width is
#' solved so that C + D fill the top two-thirds of the column, leaving the
#' bottom third for the legend.
#'
#' @param full_bb Overview extent (sf bbox).
#' @param insets Exactly three bboxes, in panel order B, C, D.
#' @param rows Vertical resolution of the design grid.
#' @return A list with \code{design} (for \code{plot_layout(design = )}) and
#'   \code{widths}.
#' @export
rank_map_layout <- function(full_bb, insets, rows = 300) {
  stopifnot(length(insets) == 3)
  asp <- function(b) unname((b["xmax"] - b["xmin"]) / (b["ymax"] - b["ymin"]))
  h_left  <- 2 / c(asp(full_bb), asp(insets[[1]]))
  inv_r   <- 1 / c(asp(insets[[2]]), asp(insets[[3]]))
  w_right <- (2 / 3) * sum(h_left) / sum(inv_r)
  scl   <- rows / sum(h_left)
  a_end <- round(h_left[1] * scl)
  c_end <- round(inv_r[1] * w_right * scl)
  d_end <- round(sum(inv_r) * w_right * scl)
  list(
    design = c(
      patchwork::area(1, 1, a_end, 1), patchwork::area(a_end + 1, 1, rows, 1),
      patchwork::area(1, 2, c_end, 2), patchwork::area(c_end + 1, 2, d_end, 2),
      patchwork::area(d_end + 1, 2, rows, 2)
    ),
    widths = c(2, w_right)
  )
}

#' Build the priority-rank map
#'
#' @param units sf of ranked units with a numeric \code{rank} (1 = highest), any
#'   CRS. Surveyed units are read from the \code{status} column that
#'   \code{lsed::rank_calculate(surveyed = )} adds (\code{"present"},
#'   \code{"absent"}, \code{"candidate"}); without it, from a logical/0-1
#'   \code{occupied} column plus \code{absences}.
#' @param presences sf of presence points, any CRS.
#' @param absences Optional sf of field-absence points, any CRS. Only used when
#'   \code{units} has no \code{status} column (see \code{units}): units that
#'   contain one and are not occupied are drawn purple.
#' @param pr_tif,aoa_tif Prediction surface and binary AOA rasters.
#' @param insets Named list of three focal-region bboxes in EPSG:3857, in panel
#'   order B, C, D. \code{labels} and \code{tags} are named likewise.
#' @param labels,tags Panel subtitles and the letters marking each box on the overview.
#' @param tile_dir OSM tile cache directory.
#' @param pr_cache Path for the cached aggregated surface (see \code{rank_pr_basemap}).
#' @param threshold Suitability threshold the Pr colour scale is diverging about
#'   (Platt scale).
#' @param rank_cols Rank colours, rank 1 first.
#' @param zoom_full,zoom_inset Tile zoom levels.
#' @return A patchwork object; save it with \code{ggplot2::ggsave()}.
#' @export
rank_map <- function(units, presences, pr_tif, aoa_tif, insets, labels, tags, absences = NULL,
                     tile_dir, pr_cache, threshold = 0.1125,
                     rank_cols = c("#67000d", "#d7301f", "#fc8d59", "#fdbb84", "#969696"),
                     zoom_full = 9, zoom_inset = 12) {
  # Visited (occupied) units are not candidates, so they sit outside the rank palette
  # (flat green) and do not set its range.
  if ("status" %in% names(units)) {         # set by lsed::rank_calculate(surveyed = )
    occ <- units$status %in% "present"
    abs <- units$status %in% "absent"
  } else {
    occ <- units$occupied %in% TRUE
    abs <- if (is.null(absences)) rep(FALSE, nrow(units)) else
      lengths(sf::st_intersects(units, sf::st_transform(absences, sf::st_crs(units)))) > 0
    abs <- abs & !occ                       # a unit with a presence counts as present
  }
  occ_web   <- sf::st_transform(units[occ, ], 3857)
  abs_web   <- sf::st_transform(units[abs, ], 3857)
  units     <- units[!occ & !abs, ]
  units     <- units[order(-units$rank), ]   # worst first, so the top ranks sit on top
  units_web <- sf::st_transform(units, 3857)
  pres_web  <- sf::st_transform(presences, 3857)
  rng <- range(units$rank)
  full_bb <- sf::st_bbox(sf::st_transform(sf::st_as_sfc(sf::st_bbox(terra::rast(pr_tif))), 3857))

  full_base <- list(
    tidyterra::geom_spatraster(data = rank_pr_basemap(pr_tif, pr_cache), ggplot2::aes(fill = Pr),
                               maxcell = 5e6, na.rm = TRUE),
    ggplot2::scale_fill_gradientn(
      colours = c("#a99bc4", "#d9d2e6", "#f6f6f2", "#a9ddd2", "#4fa39a", "#17676b"),
      values = c(0, threshold / 2, threshold, 0.4, 0.7, 1), limits = c(0, 1),
      breaks = c(0, threshold, 0.5, 1), labels = c("0", sprintf("%.2f", threshold), "0.5", "1"),
      na.value = "transparent", name = "Suitability (Pr)",
      guide = ggplot2::guide_colourbar(order = 1, barwidth = ggplot2::unit(4.5, "cm"),
                                       barheight = ggplot2::unit(0.4, "cm"))
    ),
    ggnewscale::new_scale_fill()
  )
  full_overlays <- list(
    ggplot2::geom_sf(data = rank_aoa_outline(aoa_tif), ggplot2::aes(colour = "AOA boundary"),
                     linewidth = 0.3, fill = NA, show.legend = c(colour = TRUE, fill = FALSE)),
    ggplot2::geom_sf(data = pres_web, ggplot2::aes(colour = "Presence"),
                     size = 0.6, shape = 1, stroke = 0.5, show.legend = c(colour = TRUE, fill = FALSE)),
    rank_legend_scale()
  )
  inset_overlays <- function(bb) list(
    ggplot2::geom_sf(data = sf::st_filter(pres_web, sf::st_as_sfc(bb)),
                     ggplot2::aes(colour = "Presence"), size = 0.8, shape = 1, stroke = 0.4, show.legend = c(colour = TRUE, fill = FALSE)),
    rank_legend_scale(guide_on = FALSE)
  )
  # crop units to each panel so geom_sf only draws what is visible
  panel <- function(nm, ...) rank_panel(
    insets[[nm]], sf::st_filter(units_web, sf::st_as_sfc(insets[[nm]])), rng, tile_dir,
    sf::st_filter(occ_web, sf::st_as_sfc(insets[[nm]])),
    sf::st_filter(abs_web, sf::st_as_sfc(insets[[nm]])), zoom_inset, labels[[nm]], rank_cols, overlays = inset_overlays(insets[[nm]]), ...)

  nms <- names(insets)
  p_full <- rank_panel(full_bb, units_web, rng, tile_dir, occ_web, abs_web, zoom_full, "Landscape", rank_cols,
                       boxes = insets, tags = tags, hint = 0.2,
                       overlays = full_overlays, base = full_base)
  lay <- rank_map_layout(full_bb, insets)
  (p_full + panel(nms[1], north_arrow = TRUE) + panel(nms[2]) + panel(nms[3]) + patchwork::guide_area()) +
    patchwork::plot_layout(design = lay$design, widths = lay$widths, guides = "collect") +
    patchwork::plot_annotation(tag_levels = list(c("A", "B", "C", "D", ""))) &
    ggplot2::theme(legend.position = "bottom", legend.title.position = "top", legend.box = "vertical")
}
