#' The year-level climate term of the expected ignitions and escapes
#'
#' `fireSense_ignitionFit` can scale each year's expected ignitions, and separately its expected escapes, by `exp(beta * z_y) / norm`, with `beta >= 0`
#' and `z_y` the standardised yearly mean of one climate covariate over the ELF (by default summer CMD,
#' `"CMDsm"`). The fit stores `list(variable, center, scale, beta, norm)` (`yearClimate`): `center` and `scale` are
#' the mean and the power-of-10 scale ([powerOf10Scale()]) of the yearly means over the fit years, and `norm` is the mean of `exp(beta * z_y)` over the fit
#' years, so the multiplier averages 1 over them. `fireSense_ignitionPredict` applies it. These functions are the
#' one place the definition lives: the yearly mean is the same unweighted mean over the same rows (core pixels, with
#' the variable) in the fit and in the prediction, provided both covariate tables carry `coreFraction` from [addCoreFraction()].
#'
#' @param variable Character: a covariate name, with or without underscores (`"CMD_sm"` is `"CMDsm"`).
#' @param columns Character: the column names to search.
#' @param covariates A `data.frame` of covariates, one row per pixel (and year): the raw (not standardised)
#'   covariates of the fit, or of the pixels to predict, both with a `coreFraction` column ([coreFractionTxt],
#'   made by [addCoreFraction()]). A row counts if `variable` and `coreFraction` are not `NA` and `coreFraction` is above 0;
#'   no other column decides. Without a `coreFraction` column every row with `variable` counts. A `year`
#'   column ([yearTxt]) gives the years; without one all rows are one year.
#' @param yearClimate `list(variable, center, scale, beta, norm)`, or `NULL` (no term). `norm` may be absent (1).
#'   With `shape = "logistic"` (absent: the log-linear term above, every fit made before) it is
#'   `list(variable, center, scale, shape, k, ratio, norm)`: the multiplier is
#'   `(1 + (ratio - 1) * plogis(k * z)) / norm`, an S-curve through its midpoint at `z = 0` (the ELF's average
#'   year) from a floor of 1 to an upper level of `ratio` (`ratio >= 1`, `k >= 0`), which saturates beyond the fit range.
#'   With `shape = "capped"` it is `list(variable, center, scale, shape, beta, zCap, norm)`: the multiplier is
#'   `cappedYearCurve(z, beta, zCap) / norm = exp(beta * min(z, zCap)) / norm`, log-linear up to `zCap` and flat above it.
#' @param yearMean The yearly mean(s) of `yearClimate$variable`, on the covariate's raw scale.
#'
#' @return `yearClimateColumn()`: the element of `columns` that is `variable`; an error if there is none.
#'   `yearClimateMeans()`: a `data.frame` with `year` and `mean`, one row per year that has rows left.
#'   `yearClimateMultiplier()`: `exp(beta * z) / norm` (log-linear) or `(1 + (ratio - 1) * plogis(k * z)) / norm`
#'   (logistic) or `exp(beta * min(z, zCap)) / norm` (capped) with `z = (yearMean - center) / scale`, 1 when `yearClimate` is `NULL`.
#' @export
#' @rdname yearClimate
#' @examples
#' yearClimateColumn("CMD_sm", c("CMDsm", "youngAge"))
#' yearClimateMeans(data.frame(year = c(1, 1, 2, 2), CMDsm = c(1, 3, 10, NA)), "CMDsm")
#' yc <- list(variable = "CMDsm", center = 5, scale = 2, beta = 0.5, norm = 1)
#' yearClimateMultiplier(yc, c(3, 5, 7))
#' yearClimateMultiplier(NULL, 7)
#' yearClimateMultiplier(list(variable = "CMDsm", center = 5, scale = 2, shape = "logistic", k = 2, ratio = 4,
#'                             norm = 1), c(3, 5, 7, 50))  # saturates
yearClimateColumn <- function(variable, columns) {
  out <- matchIgnoringUnderscores(variable, columns)
  if (is.na(out))
    stop("The year climate variable '", variable, "' is not among the covariates (", paste(columns, collapse = ", "), ").",
         call. = FALSE)
  out
}

#' @export
#' @rdname yearClimate
yearClimateMeans <- function(covariates, variable) {
  x <- as.data.frame(covariates)
  col <- yearClimateColumn(variable, names(x))
  keep <- !is.na(x[[col]])
  if (!is.null(x[[coreFractionTxt]])) keep <- keep & !is.na(x[[coreFractionTxt]]) & x[[coreFractionTxt]] > 0
  x <- x[keep, , drop = FALSE]
  year <- if (is.null(x[[yearTxt]])) rep(1, nrow(x)) else x[[yearTxt]]
  if (!nrow(x)) return(data.frame(year = numeric(0), mean = numeric(0)))
  tot <- rowsum(cbind(x = x[[col]], n = 1), group = year)
  data.frame(year = as.numeric(rownames(tot)), mean = unname(tot[, "x"] / tot[, "n"]), row.names = NULL)
}

#' @export
#' @rdname yearClimate
yearClimateMultiplier <- function(yearClimate, yearMean) {
  if (is.null(yearClimate)) return(rep(1, length(yearMean)))
  norm <- if (is.null(yearClimate$norm)) 1 else yearClimate$norm
  z <- standardiseYearClimate(yearMean, yearClimate$center, yearClimate$scale)
  if (identical(yearClimate$shape, "logistic"))
    return(logisticYearCurve(z, yearClimate$k, yearClimate$ratio) / norm)
  if (identical(yearClimate$shape, "capped"))
    return(cappedYearCurve(z, yearClimate$beta, yearClimate$zCap) / norm)
  exp(yearClimate$beta * z) / norm
}

#' The standardised climate of each fit year of a spread fit
#'
#' The yearly mean of one climate covariate over the fit years ([yearClimateMeans()]), standardised over the fit
#' years ([standardiseYearClimate()]): `(mean - mean(means)) / powerOf10Scale(means)`. The covariate is the one the ignition year-climate term and the
#' hindcast validation use (`"CMDsm"`), not whichever climate covariate the spread formula has. It is taken from
#' the spread data (`annualDTx1000`) when it is a column there, else from `covariates`, the table the ignition fit
#' reads (`year`, the climate columns and, if present, `coreFraction`; [yearClimateMeans()] averages its core rows).
#'
#' @param annualDTx1000 Named list of the annual covariate tables, one per year ([.objfunSpreadFit()]), the covariates as integers x 1000: the yearly means are divided by 1000, so they are in the covariate's own unit (as the ignition covariates are).
#' @param variable The climate covariate, matched ignoring underscores ([yearClimateColumn()]); default `"CMDsm"`.
#' @param years The fit years (character, names of `annualDTx1000`; a leading non-digit prefix such as `"year"`
#'   is dropped to match `covariates$year`); default all of `annualDTx1000`.
#' @param covariates `NULL`, or the ignition covariates table, used when `variable` is not in `annualDTx1000`.
#' @param standardise `FALSE` gives the yearly means, not standardised. The spread objective standardises over the years it fits,
#'   once, so a caller that gives it the climate (`yearClimateZ`) gives the means.
#' @return A named numeric (by year), with mean 0, in units of the power of 10 of the yearly means (all 0 if the years do not differ); `NULL` if `variable`
#'   is in neither source.
#' @export
spreadYearClimate <- function(annualDTx1000, variable = "CMDsm", years = names(annualDTx1000), covariates = NULL,
                              standardise = TRUE) {
  col <- matchIgnoringUnderscores(variable, names(annualDTx1000[[1]]))
  if (!is.na(col)) {
    ## years are labelled by position, so any year names work (yearClimateMeans() reads the year as a number)
    yrDT <- data.table::rbindlist(stats::setNames(annualDTx1000[years], seq_along(years)), idcol = yearTxt,
                                  use.names = TRUE, fill = TRUE)
    m <- yearClimateMeans(yrDT[, c(yearTxt, col), with = FALSE], col)
    ## `annualDTx1000` holds the covariates as integers x 1000: the means are in the covariate's own unit, as the ignition
    ## covariates' are, so the power of 10 scale is the same from either source
    mean <- stats::setNames(m$mean / 1000, years[m$year])[years]
  } else if (!is.null(covariates) && !is.na(matchIgnoringUnderscores(variable, names(covariates)))) {
    m <- yearClimateMeans(covariates, variable)
    mean <- stats::setNames(m$mean[match(as.numeric(sub("^\\D+", "", years)), m$year)], years)
  } else return(NULL)
  if (standardise) standardiseYearClimate(mean) else mean
}

#' Standardise the yearly climate of a fit
#'
#' `(x - center) / scale`, names kept; all 0 if `scale` is 0 or not finite. The one standardisation of the year
#' climate for the spread objective ([spreadYearClimate()]) and the ignition and escape year terms. The scale is
#' the automatic power of 10 of the yearly means ([powerOf10Scale()]), not their standard deviation: a slope is
#' then "per 100 mm of CMDsm", the same in every study area and unchanged by an added year. The centre is the
#' mean of the fit years, so `z` is the distance from the period's mean in those units. `z` is no longer in units
#' of one sd, so the floor of [annualYearWeights()] (0.25, tuned for sd units) means something else.
#'
#' @param x Numeric: the yearly means of a climate covariate over the fit years.
#' @param center,scale Default the mean of `x` and its [powerOf10Scale()].
#' @return A numeric vector like `x`.
#' @export
standardiseYearClimate <- function(x, center = mean(x), scale = powerOf10Scale(x)) {
  x[] <- if (is.finite(scale) && scale > 0) (x - center) / scale else 0
  x
}

#' The logistic year climate curve
#'
#' `1 + (ratio - 1) * plogis(k * z)`: an S-curve in the standardised climate `z`, through its midpoint at `z = 0` (the
#' ELF's average year), from a floor of 1 (wet) to an upper level of `ratio` (dry); `k >= 0` is its steepness, per
#' standard deviation, and `ratio >= 1`. It is always positive and saturates beyond the fit range.
#' [yearClimateMultiplier()] divides it by `norm`; `fireSense_ignitionFit` fits `k` and `ratio`. The one place the
#' formula lives.
#'
#' @param z Numeric: the standardised yearly climate.
#' @param k Steepness, `>= 0`.
#' @param ratio Upper level over the floor, `>= 1`.
#' @return Numeric, one value per `z`.
#' @export
#' @examples
#' logisticYearCurve(c(-50, -1, 0, 1, 50), k = 2, ratio = 4)
logisticYearCurve <- function(z, k, ratio) 1 + (ratio - 1) * stats::plogis(k * z)

#' The capped log-linear year climate curve
#'
#' `exp(beta * pmin(z, zCap))`: log-linear in the standardised climate `z` up to `zCap`, flat above it. With `zCap` at or
#' above the largest `z` of the fit years it is the log-linear term `exp(beta * z)` over those years, so the log-linear
#' term is the nested case. [yearClimateMultiplier()] divides it by `norm`; `fireSense_ignitionFit` fits `beta` and
#' `zCap`. The one place the formula lives.
#'
#' @param z Numeric: the standardised yearly climate.
#' @param beta Slope per standard deviation below the cap, `>= 0`.
#' @param zCap The `z` above which the curve is flat.
#' @return Numeric, one value per `z`.
#' @export
#' @examples
#' cappedYearCurve(c(-2, 0, 1, 3), beta = 0.5, zCap = 1)
cappedYearCurve <- function(z, beta, zCap) exp(beta * pmin(z, zCap))
