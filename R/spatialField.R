#' The two-stage spatial field of the ignitions
#'
#' `fireSense_ignitionFit` can add a time-constant spatial field to its ignition model. Stage 1 is the xgboost fit.
#' Stage 2, `fitSpatialField()`, is a Poisson `mgcv::bam()` of the observed ignitions of each pixel, summed over
#' the fit years, with the offset `log(expected)`, the stage-1 expected ignitions summed over the same years, and a
#' thin-plate smooth `s(x, y, k = k)` of the pixel centres. The field is constant in time, so the totals per pixel are
#' exactly equivalent to the pixel-year likelihood. The prediction is the stage-1 prediction times `exp(f)`.
#'
#' The field is stored as plain numbers, not a `gam` or a `SpatRaster` (a `SpatRaster` cannot be saved with
#' `saveRDS()`, and a `gam` is large and needs mgcv to predict): `list(k, kRequested, edf, grid, pixelID, f)`, `f` the
#' field at the centres of the fitted pixels and `grid` the geometry of the fit grid (`terra::ncol`, `nrow`, extent and
#' crs) those pixel numbers refer to. `spatialFieldFactor()` rebuilds the grid, and, if the grid to predict on differs,
#' projects the field to it once.
#'
#' @param pixelID Cell numbers of the fit grid `template`, one per element of `observed` and `expected` (repeats are
#'   not allowed: sum the years first).
#' @param observed Numeric: each pixel's observed ignitions, summed over the fit years.
#' @param expected Numeric: each pixel's stage-1 expected ignitions over the same years (including the pixel's core
#'   share and the year climate term, whatever the prediction multiplies). A pixel with `NA` or no (`<= 0`) `expected`,
#'   or an `NA` `observed`, is left out of the fit, and has a factor of 1.
#' @param template `SpatRaster`: the grid of the fit, whose cells `pixelID` numbers (`ignitionFitRTM`).
#' @param k Basis dimension of the smooth. Capped at one less than the number of pixels used, with a message.
#' @param nthreads Threads of `mgcv::bam()` (`discrete = TRUE`).
#'
#' @return `fitSpatialField()`: the list above. `k` is the basis dimension used and `kRequested` the argument (they differ when
#'   it was capped), `edf` the smooth's effective degrees of freedom.
#' @export
#' @rdname spatialField
#' @importFrom data.table data.table
#' @examples
#' r <- terra::rast(nrows = 12, ncols = 12, xmin = 0, xmax = 12000, ymin = 0, ymax = 12000, crs = "EPSG:3005")
#' cells <- seq_len(terra::ncell(r))
#' hot <- terra::colFromCell(r, cells) < 6
#' set.seed(1)
#' field <- fitSpatialField(cells, rpois(length(cells), ifelse(hot, 12, 3)), rep(3, length(cells)), r, k = 20)
#' range(spatialFieldFactor(field, r))
fitSpatialField <- function(pixelID, observed, expected, template, k = 400L, nthreads = 1L) {
  stopifnot(length(pixelID) == length(observed), length(pixelID) == length(expected), !anyDuplicated(pixelID))
  use <- !is.na(observed) & !is.na(expected) & expected > 0
  agg <- data.table::data.table(pixelID = pixelID[use], Y = observed[use], E = expected[use])
  xy <- terra::xyFromCell(template, agg$pixelID) / 1000      # km: the smooth is isotropic, the scale only conditions it
  agg[, `:=`(x = xy[, 1], y = xy[, 2])]
  kRequested <- k
  if (k > nrow(agg) - 1L) {
    message("fitSpatialField: k = ", k, " is more than the ", nrow(agg), " pixels allow; using k = ", nrow(agg) - 1L, ".")
    k <- nrow(agg) - 1L
  }
  m <- mgcv::bam(Y ~ s(x, y, bs = "tp", k = k), offset = log(agg$E), data = agg, family = stats::poisson(),
                 method = "fREML", discrete = TRUE, nthreads = nthreads)
  list(k = k, kRequested = kRequested, edf = sum(m$edf),
       grid = list(ncol = terra::ncol(template), nrow = terra::nrow(template),
                   extent = as.vector(terra::ext(template)), crs = terra::crs(template)),
       pixelID = agg$pixelID,
       f = as.numeric(stats::predict(m, newdata = agg[, c("x", "y")], type = "link", discrete = FALSE)))
}

#' @param field `fitSpatialField()`'s list, or `NULL` (no field).
#' @param template `SpatRaster`: the grid to predict on.
#' @return `spatialFieldFactor()`: numeric, `exp(f)` for every cell of `template` (index it with `pixelID`), 1 for a
#'   cell the field does not reach and for no field. The field's grid is rebuilt from `field$grid` and, unless it is
#'   `template`, projected to it by nearest neighbour, once.
#' @export
#' @rdname spatialField
spatialFieldFactor <- function(field, template) {
  out <- rep(1, terra::ncell(template))
  if (is.null(field)) return(out)
  g <- field$grid
  fitGrid <- terra::rast(nrows = g$nrow, ncols = g$ncol, extent = terra::ext(g$extent[1], g$extent[2], g$extent[3], g$extent[4]),
                         crs = g$crs, vals = NA_real_)
  fitGrid[field$pixelID] <- field$f
  if (!isTRUE(terra::compareGeom(fitGrid, template, stopOnError = FALSE)))
    fitGrid <- terra::project(fitGrid, template, method = "near")
  f <- terra::values(fitGrid, mat = FALSE)
  out[!is.na(f)] <- exp(f[!is.na(f)])
  out
}
