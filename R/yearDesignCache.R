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
#' What [spreadProbCovsOfYear()] gives for the year (`pixelID` and the `colsToUse`), which does not depend on
#' the parameters, kept small. The objective asks for it at every evaluation, so it is built once per process and
#' year and kept in `.yearDesignCache`, under a key of the settings and the identity of the data, so a different fit
#' never gets it. Without data tables to recognise (a mocked call) it is built every time. The caller must not change
#' `$mat` or `$pixelID`.
#'
#' The design matrix is not stored as the doubles of the model. Each covariate column is `a * x + b` of the integer
#' data `x` (the x1000 data as joined; rescaled by `covMinMax`, divided by 1000 and centred by `covCentre` make the
#' affine map), and the intercept is the constant 1. So `$mat` holds the integers (4 bytes per value, no intercept
#' column), `$a` and `$b` the maps, and [designLinear()] folds them into the coefficients: `sum_j beta_j (a_j x_j + b_j) =
#' sum_j (beta_j a_j) x_j + sum_j beta_j b_j`. A cell that the mutually exclusive step zeroed is stored as the integer
#' whose rescaled value is 0, so it is `-centre` after centring, as before. An interaction is not affine in the data
#' (the product of two centred covariates, 0 where a fuel was cleared): its columns stay doubles in `$extra`.
#' When a covariate is not integer data (a mocked builder; or the stored integers do not give the design back to
#' `1e-10`) the year keeps the doubles in `$mat` with `a = 1`, `b = 0`, and everything else is the same.
#'
#' @param yr,annDTx1000,nonAnnualDTx1000,indexNonAnnual,covMinMax,mutuallyExclusive,colsToUse,doAssertions,covCentre
#'   As for [spreadProbFromIntegerCovs()]; `annDTx1000` is the year's table.
#' @return an environment: `pixelID`; `mat`, the covariate columns (not interactions) and `a`, `b`, their maps (named
#'   by column); `extra`, the interaction columns (a matrix, or `NULL`); `colsToUse`; and the slots [yearCrop()] fills.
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
                               covCentre = covCentre, keepIntegers = TRUE)
  design <- new.env(parent = emptyenv())
  design$pixelID <- covs$pixelID
  design$colsToUse <- colsToUse
  mains <- setdiff(spreadCovCols(colsToUse), spreadInteractionCols(colsToUse))
  coded <- integerCovCols(covs, attr(covs, "integerCodes"), mains, covMinMax, covCentre)
  mat <- matrix(if (is.null(coded)) NA_real_ else NA_integer_, nrow(covs), length(mains), dimnames = list(NULL, mains))
  for (cn in mains) mat[, cn] <- if (is.null(coded)) covs[[cn]] else coded[[cn]]$x
  design$mat <- mat
  design$a <- stats::setNames(if (is.null(coded)) rep(1, length(mains)) else vapply(coded, `[[`, numeric(1), "a"), mains)
  design$b <- stats::setNames(if (is.null(coded)) rep(0, length(mains)) else vapply(coded, `[[`, numeric(1), "b"), mains)
  inter <- spreadInteractionCols(colsToUse)
  design$extra <- if (length(inter)) as.matrix(covs[, ..inter])
  if (cacheable) {
    design$key <- key
    assign(as.character(yr), design, envir = .yearDesignCache)
  }
  design
}

## Each of `mains` as integers `x` and the affine map `design = a * x + b` that gives the design column back, a list by
## column; `NULL` when any column cannot be (`codes`: `spreadProbFromIntegerCovs(keepIntegers = TRUE)`'s attribute, absent
## from a mocked builder). The map is the one `spreadProbFromIntegerCovs()` applies: `rescaleKnown2(x, 0, 1000, min*1000,
## max*1000) / 1000 - centre`, or `x / 1000 - centre` for a column `covMinMax` does not have. A cell the mutually exclusive step
## zeroed is the integer that rescales to 0. The columns are checked against the design they stand for.
integerCovCols <- function(covs, codes, mains, covMinMax, covCentre, tol = 1e-10) {
  if (is.null(codes) || !all(mains %in% names(codes$raw))) return(NULL)
  cols <- lapply(stats::setNames(nm = mains), function(cn) {
    lim <- covMinMax[[cn]] * 1000 # NULL: not rescaled
    x0 <- if (is.null(lim)) 0 else lim[1]
    a <- (if (is.null(lim)) 1 else 1000 / (lim[2] - lim[1])) / 1000
    b <- -x0 * a - (if (is.null(covCentre[[cn]])) 0 else covCentre[[cn]])
    x <- codes$raw[[cn]]
    x[codes$zeroed[[cn]]] <- x0
    if (!is.finite(a) || !is.finite(b) || !is.finite(x0) || abs(x0) > 2^30 || !is.numeric(x) ||
        any(abs(x) > 2^30, na.rm = TRUE) || any(x != round(x), na.rm = TRUE)) return(NULL)
    x <- as.integer(round(x)) # x0 off its integer by float noise at most: the check below sees it
    got <- a * x + b
    if (!identical(is.na(got), is.na(covs[[cn]])) || any(abs(got - covs[[cn]]) > tol, na.rm = TRUE)) return(NULL)
    list(x = x, a = a, b = b)
  })
  if (any(vapply(cols, is.null, logical(1)))) NULL else cols
}

#' The coefficients, offset and climate reference that give a year's linear predictor from its stored design
#'
#' With the design of [yearDesign()] (`mat` = integers `x`, design column `a * x + b`), the linear predictor of the
#' model is `sum_j (beta_j a_j) x_j + offset`, where `offset` is the intercept's coefficient, plus `sum_j beta_j b_j`,
#' plus the interactions' columns times their coefficients. `climateRef` columns are taken out of the
#' ceiling by [spreadProbFromCovs()], so their `b` is not in `offset`: `a x + b - ref` is `a (x - (ref - b) / a)`, and
#' the reference is moved to the scale of `x`.
#'
#' @param design A [yearDesign()].
#' @param covPars The covariate coefficients, in the order of `design$colsToUse`.
#' @param climateRef `NULL`, or the named reference of the climate columns, on the design scale ([spreadClimateRef()]).
#' @return A list to give [spreadProbFromCovs()] (or [spreadLinkInputs()]) as `mat`, `covPars`, `climateRef` and `offset`.
#' @keywords internal
designLinear <- function(design, covPars, climateRef = NULL) {
  pos <- function(cn) match(cn, design$colsToUse)
  mains <- colnames(design$mat)
  beta <- covPars[pos(mains)]
  clim <- mains %in% names(climateRef)
  offset <- sum(beta[!clim] * design$b[!clim])
  if (spreadInterceptTxt %in% design$colsToUse) offset <- offset + covPars[pos(spreadInterceptTxt)]
  if (!is.null(design$extra))
    offset <- offset + as.vector(design$extra %*% covPars[pos(colnames(design$extra))])
  ref <- unlist(climateRef)
  if (length(ref)) ref[mains[clim]] <- (ref[mains[clim]] - design$b[clim]) / design$a[clim]
  list(mat = design$mat, covPars = unname(beta * design$a), climateRef = if (length(climateRef)) ref else climateRef,
       offset = offset)
}

#' The design matrix of a year as the model has it
#'
#' [yearDesign()]'s columns put back on the design scale (`a * x + b`), with the intercept as 1s and the interactions: what
#' `as.matrix(spreadProbCovsOfYear()[, ..colsToUse])` gives. Only for what looks at the values (the objective's plots);
#' the objective's linear predictor comes from [designLinear()].
#'
#' @param design A [yearDesign()].
#' @return A numeric matrix, one row per pixel, one column per `design$colsToUse`.
#' @keywords internal
designMatrix <- function(design) {
  out <- matrix(1, nrow(design$mat), length(design$colsToUse), dimnames = list(NULL, design$colsToUse))
  for (cn in colnames(design$mat)) out[, cn] <- design$a[[cn]] * design$mat[, cn] + design$b[[cn]]
  for (cn in colnames(design$extra)) out[, cn] <- design$extra[, cn]
  out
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
