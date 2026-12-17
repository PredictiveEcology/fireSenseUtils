## What the spread objective needs of a fire year that does not depend on the parameters being tried: the year's
## pixels, its design matrix, and its crop of the landscape. Each evaluation of a parameter set used to rebuild them
## for every fire year (tens of GB of allocation per evaluation). They are kept here, per process, built the first
## time that process needs the year: a fit worker holds only the years it is given, and nothing is shipped.

## one entry per fire year of this process; a new key replaces the entry, so it never grows past the years
.yearDesignCache <- new.env(parent = emptyenv())

#' The warning of a logistic ceiling above `maxFireSpread`
#' @param logisticPars,maxFireSpread The logistic's parameters, the ceiling it should stay under.
#'   `NULL` `logisticPars`: no warning.
#' @keywords internal
warnLogisticAboveMax <- function(logisticPars, maxFireSpread) {
  if (length(logisticPars) && logisticPars[1] > maxFireSpread) {
    warning(
      "The first parameter of the logistic is > ", maxFireSpread, ".",
      "The parameter should be lowered."
    )
  }
  invisible(NULL)
}

## What the year's design depends on, cheaply: the settings, and the identity of the data. The tables are
## recognised by where they live (`data.table::address()`, which is stable while the object is not replaced; clusters
## ships them to a worker once), their shape, and the sums of the year's own columns, which are small. Editing
## the vegetation tables in place, with the same shape, is not seen.
yearDesignKey <- function(yr, annDTx1000, nonAnnualDTx1000, indexNonAnnual, covMinMax, mutuallyExclusive,
                          colsToUse, doAssertions, covCentre) {
  isNum <- vapply(annDTx1000, is.numeric, logical(1))
  list(yr = yr, builder = spreadProbFromIntegerCovs, colsToUse = colsToUse, covMinMax = covMinMax, mutuallyExclusive = mutuallyExclusive,
       covCentre = covCentre, doAssertions = isTRUE(doAssertions), indexNonAnnual = indexNonAnnual,
       ann = list(data.table::address(annDTx1000), dim(annDTx1000), names(annDTx1000),
                  vapply(annDTx1000[, isNum, with = FALSE], sum, numeric(1), na.rm = TRUE)),
       nonAnn = list(names(nonAnnualDTx1000), vapply(nonAnnualDTx1000, data.table::address, character(1)),
                     lapply(nonAnnualDTx1000, dim)))
}

#' A fire year's pixels and design matrix, as the spread objective uses them
#'
#' What [spreadProbCovsOfYear()] gives for the year (`pixelID` and the `colsToUse` as a matrix), which does not depend on
#' the parameters. The objective asks for it at every evaluation, so it is built once per process and year and kept in
#' `.yearDesignCache`, under a key of the settings and the identity of the data, so a different fit never gets it.
#' Without data tables to recognise (a mocked call) it is built every time. The caller must not change `$mat` or
#' `$pixelID`.
#'
#' @param yr,annDTx1000,nonAnnualDTx1000,indexNonAnnual,covMinMax,mutuallyExclusive,colsToUse,doAssertions,covCentre
#'   As for [spreadProbFromIntegerCovs()]; `annDTx1000` is the year's table.
#' @return an environment: `pixelID`, `mat`, and the slots [yearCrop()] fills.
#' @keywords internal
yearDesign <- function(yr, annDTx1000, nonAnnualDTx1000, indexNonAnnual, covMinMax, mutuallyExclusive,
                       colsToUse, doAssertions, covCentre = NULL) {
  cacheable <- data.table::is.data.table(annDTx1000) && is.list(nonAnnualDTx1000)
  if (cacheable) {
    key <- yearDesignKey(yr, annDTx1000, nonAnnualDTx1000, indexNonAnnual, covMinMax, mutuallyExclusive,
                         colsToUse, doAssertions, covCentre)
    hit <- .yearDesignCache[[as.character(yr)]]
    if (!is.null(hit) && identical(hit$key, key)) return(hit)
  }
  ## the logistic's own warning is the objective's, at every evaluation: no parameters here
  covs <- spreadProbCovsOfYear(yr, annDTx1000, nonAnnualDTx1000, indexNonAnnual, covMinMax,
                               mutuallyExclusive, colsToUse, doAssertions, NULL, NULL, NULL, NULL,
                               covCentre = covCentre)
  design <- new.env(parent = emptyenv())
  design$pixelID <- covs$pixelID
  design$mat <- as.matrix(covs[, ..colsToUse])
  if (cacheable) {
    design$key <- key
    assign(as.character(yr), design, envir = .yearDesignCache)
  }
  design
}

#' The crop of the landscape for a fire year, kept with its [yearDesign()]
#'
#' [cropToCells()] of the year's pixels and the fires' start cells, built once per design and reused while
#' `r`'s geometry and `loci` are the same.
#'
#' @param design A [yearDesign()].
#' @param r,loci The landscape raster and the year's ignition cells, as for [cropToCells()].
#' @keywords internal
yearCrop <- function(design, r, loci) {
  cropKey <- list(loci, terra::ncol(r), terra::nrow(r), as.vector(terra::ext(r)), terra::res(r), terra::crs(r))
  if (!identical(design$cropKey, cropKey)) {
    design$crop <- cropToCells(r, c(design$pixelID, loci))
    design$cropKey <- cropKey
  }
  design$crop
}
