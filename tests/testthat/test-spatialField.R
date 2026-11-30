## The two-stage spatial field of the ignitions: stage 2 is a Poisson thin-plate smooth of x, y on the
## per-pixel totals of the observed ignitions, with the stage-1 expected totals as offset (fitSpatialField()),
## stored as plain numbers and turned into a factor exp(f) on any grid (spatialFieldFactor()).

## 20 x 20 grid of 1 km cells; a 5 x 5 hotspot (columns and rows 3-7) has 4 times the ignitions the model expects
spatialToy <- function(nr = 20, hot = 4, perYear = 0.3, nYears = 10) {
  template <- terra::rast(nrows = nr, ncols = nr, xmin = 0, xmax = nr * 1000, ymin = 0, ymax = nr * 1000, crs = "EPSG:3005", vals = 1)
  cell <- seq_len(terra::ncell(template))
  rc <- terra::rowColFromCell(template, cell)
  isHot <- rc[, 1] %in% 3:7 & rc[, 2] %in% 3:7
  withr::with_seed(1, observed <- stats::rpois(length(cell), nYears * perYear * ifelse(isHot, hot, 1)))
  list(template = template, pixelID = cell, observed = observed, expected = rep(nYears * perYear, length(cell)), isHot = isHot)
}

test_that("the field is higher at a known hotspot, and the factor is the field's exponential", {
  d <- spatialToy()
  field <- fitSpatialField(d$pixelID, d$observed, d$expected, d$template, k = 30)
  expect_gt(mean(field$f[d$isHot]), mean(field$f[!d$isHot]) + 0.8)
  fac <- spatialFieldFactor(field, d$template)
  expect_length(fac, terra::ncell(d$template))
  expect_equal(fac[d$pixelID], exp(field$f))
  expect_gt(median(fac[d$isHot]), 2)
  expect_lt(median(fac[!d$isHot]), 1.2)
})

test_that("no field, a pixel with nothing expected, and a pixel outside the fitted grid have a factor of 1", {
  d <- spatialToy()
  expect_identical(spatialFieldFactor(NULL, d$template), rep(1, terra::ncell(d$template)))
  d$expected[1:5] <- 0                                         # e.g. a pixel with no core
  field <- fitSpatialField(d$pixelID, d$observed, d$expected, d$template, k = 30)
  expect_false(any(d$pixelID[1:5] %in% field$pixelID))
  expect_identical(spatialFieldFactor(field, d$template)[1:5], rep(1, 5))
  ## a larger grid of the same cells (the fit grid sits at its lower left): the fitted cells keep their factor, the others are 1
  big <- terra::rast(nrows = 30, ncols = 30, xmin = 0, xmax = 30000, ymin = 0, ymax = 30000, crs = "EPSG:3005", vals = 1)
  facBig <- spatialFieldFactor(field, big)
  inFit <- terra::cellFromXY(big, terra::xyFromCell(d$template, field$pixelID))
  expect_equal(facBig[inFit], exp(field$f))
  expect_true(all(facBig[-inFit] == 1))
})

test_that("a pixel with an NA total or expectation is left out, and k is capped by the number of pixels", {
  d <- spatialToy(nr = 6)
  d$observed[2] <- NA
  expect_message(field <- fitSpatialField(d$pixelID, d$observed, d$expected, d$template, k = 400), "k = ")
  expect_false(2L %in% field$pixelID)
  expect_lt(field$k, 400)
  expect_identical(field$kRequested, 400)
  expect_true(all(is.finite(field$f)))
})

test_that("the stored field is plain numbers: it survives saveRDS and gives the same factor", {
  d <- spatialToy()
  field <- fitSpatialField(d$pixelID, d$observed, d$expected, d$template, k = 30)
  expect_false(any(vapply(field, function(x) inherits(x, c("SpatRaster", "gam")), logical(1))))
  f <- tempfile(fileext = ".rds"); on.exit(unlink(f))
  saveRDS(field, f)
  expect_identical(spatialFieldFactor(readRDS(f), d$template), spatialFieldFactor(field, d$template))
})
