#' Blend per-ELF rasters into one national raster
#'
#' Each ELF's raster covers the ELF's core and buffer, so neighbours overlap. Each ELF is given a weight that grows
#' from 0 at the outer edge of its footprint (core plus buffer) to the distance inward in metres, and each cell takes
#' the weighted mean of the ELFs that have a value there, so values change smoothly across the borders. The
#' footprint is the ELF's own map (`rasWhole` above 0), not the cells of its raster that have a value: holes in the
#' raster (non-burnable cells) make no edge. A cell with a value from one ELF takes it, also
#' at the very edge of its footprint (the weight there is tiny, not 0). A cell with no value stays `NA`. Each raster is
#' projected to the national grid with `method`, so the ELFs may be in different projections.
#'
#' @param files A named list with one element per product (e.g. `simulated`, `observed`): a named character vector
#'   of raster files, one per ELF, named by the ELF. Every product is blended with the same weights.
#' @param ELFs A list with `rasWhole`, the ELF maps (one layer per ELF on one grid; 0 is outside the ELF, 1 buffer, 2
#'   core), as [makeELFs()] and [mergeELFs()] give them. ELFs of `files` that it lacks are an error.
#' @param filename A character vector named as `files`: where to write each product. The output is a Float32
#'   cloud-optimized GeoTIFF (`gdal`), `NA` as no-data.
#' @param res,crs Cell size (m) and CRS of the national grid. The default CRS is the Canada Atlas Lambert
#'   (EPSG:3978), whose grid starts at multiples of `res`.
#' @param method Projection method for continuous values; see [terra::project()].
#' @param gdal Options of the COG driver.
#'
#' @return `filename`, invisibly.
#' @export
#' @importFrom terra classify crop distance ext extend ifel mosaic project rast sprc trim writeRaster
mosaicELFs <- function(files, ELFs, filename, res = 250, crs = "EPSG:3978", method = "bilinear",
                       gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3", "OVERVIEW_RESAMPLING=AVERAGE")) {
  stopifnot(is.list(files), setequal(names(files), names(filename)))
  ids <- unique(unlist(lapply(files, names)))
  missingELFs <- setdiff(ids, names(ELFs$rasWhole))
  if (length(missingELFs)) stop("mosaicELFs(): no ELF map for ", paste(missingELFs, collapse = ", "))

  ## the footprint of each ELF, in the national CRS: trimmed to the ELF, with a ring of outside around it
  foot <- lapply(stats::setNames(ids, ids), .ELFfootprint, ELFs = ELFs)
  grid <- .nationalGrid(foot, crs, res)
  ## weight inward from the footprint's outer edge, on the national grid (a cell outside has 0)
  weight <- lapply(foot, .footprintWeight, grid = grid)

  for (product in names(files)) {
    parts <- lapply(stats::setNames(names(files[[product]]), names(files[[product]])), function(id) {
      w <- weight[[id]]
      v <- terra::project(terra::rast(files[[product]][[id]]), w, method = method)
      ## a cell with a value always has some weight, so one at the very edge, which no other ELF reaches, keeps it
      w <- terra::ifel(is.na(v), 0, terra::clamp(w, lower = 1e-6))
      list(num = terra::ifel(is.na(v), 0, v * w), den = w)
    })
    num <- terra::mosaic(terra::sprc(lapply(parts, `[[`, "num")), fun = "sum")
    den <- terra::mosaic(terra::sprc(lapply(parts, `[[`, "den")), fun = "sum")
    out <- terra::ifel(den > 0, num / den, NA)
    names(out) <- product
    terra::writeRaster(out, filename[[product]], filetype = "COG", datatype = "FLT4S", gdal = gdal, overwrite = TRUE)
  }
  invisible(filename)
}

#' Each ELF's share of the cells it overlaps with its neighbours
#'
#' [mosaicELFs()] gives each ELF a weight that grows from 0 at the outer edge of its footprint (core plus buffer) to the
#' distance inward in metres, and a cell takes the weighted mean of the ELFs that cover it. `ELFshareWeights()` returns, for
#' one ELF, the share of each cell that is its own: its weight over the weights of all the ELFs that cover the cell
#' (the same footprints and weights). The shares of the ELFs that cover a cell add to 1, so a sum over the cells of an
#' ELF's share of a quantity (an area, a count, a total) counts each cell once across all ELFs. A cell that only this ELF
#' covers has share 1, also at the very edge of its footprint; a cell that no ELF covers also gets 1.
#'
#' @param ELFs A list with `rasWhole`, the ELF maps (a multi-layer raster, or a list of single-layer rasters), as for
#'   [mosaicELFs()].
#' @param id The ELF (a layer name of `ELFs$rasWhole`).
#' @param template A `SpatRaster`: the grid (and CRS) the shares are given on, e.g. the ELF's own raster to match.
#' @param res Cell size (m) the weights are made at, before they are projected to `template` (bilinear). 250 as in
#'   [mosaicELFs()].
#'
#' @return A `SpatRaster` on `template` with the share of `id`, between 0 and 1, named `id`.
#' @export
#' @importFrom terra crop global ifel project
ELFshareWeights <- function(ELFs, id, template, res = 250) {
  if (!id %in% names(ELFs$rasWhole)) stop("ELFshareWeights(): no ELF map for ", id)
  ## the ELFs whose map reaches the footprint of `id`
  where <- .ELFfootprint(id, ELFs)
  reach <- vapply(names(ELFs$rasWhole), function(n) {
    terra::global(terra::crop(ELFs$rasWhole[[n]], where), "max", na.rm = TRUE)[[1]] > 0
  }, logical(1))
  ids <- union(id, names(ELFs$rasWhole)[reach])
  foot <- lapply(stats::setNames(ids, ids), .ELFfootprint, ELFs = ELFs)
  grid <- .nationalGrid(foot, terra::crs(template), res)
  weight <- lapply(foot, function(f) {
    w <- terra::project(.footprintWeight(f, grid), template, method = "bilinear")
    terra::ifel(is.na(w), 0, w)
  })
  den <- Reduce(`+`, weight)
  out <- terra::ifel(den > 0, weight[[id]] / den, 1)
  names(out) <- id
  out
}

## The footprint of ELF `id` of `ELFs$rasWhole`: 1 inside its (trimmed) map, 0 around it, with a ring of 2 cells outside
.ELFfootprint <- function(id, ELFs) {
  f <- terra::extend(terra::trim(terra::classify(ELFs$rasWhole[[id]], cbind(0, NA))), 2)
  terra::ifel(is.na(f), 0, 1)
}

## The weight of a footprint `f` (.ELFfootprint()) on the national grid `grid`: the distance inward from its outer edge
## (a cell outside has 0), on the part of `grid` that covers `f`.
.footprintWeight <- function(f, grid) {
  crs <- terra::crs(grid)
  g <- terra::crop(grid, terra::ext(terra::project(terra::as.polygons(terra::ext(f), crs = terra::crs(f)), crs)), snap = "out")
  inside <- terra::project(f, g, method = "near")
  terra::distance(terra::ifel(inside > 0, NA, 1))
}

## The national grid of `res` cells (cell edges at multiples of `res`) covering the footprints `foot` (rasters in any CRS)
.nationalGrid <- function(foot, crs, res) {
  exts <- vapply(foot, function(f)
    as.vector(terra::ext(terra::project(terra::as.polygons(terra::ext(f), crs = terra::crs(f)), crs))), numeric(4))
  e <- c(floor(min(exts[1, ]) / res) * res, ceiling(max(exts[2, ]) / res) * res,
         floor(min(exts[3, ]) / res) * res, ceiling(max(exts[4, ]) / res) * res)
  terra::rast(terra::ext(e), resolution = res, crs = crs)
}
