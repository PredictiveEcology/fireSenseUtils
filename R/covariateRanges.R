#' The automatic power-of-10 scale of a continuous variable
#'
#' The one rule that scales every continuous covariate and the year climate in fireSense:
#' `10^floor(log10(max(abs(x))))`, the largest power of 10 not above the largest absolute value. A variable
#' that reaches 350 is divided by 100 (its rescaled values go up to 3.5), one that reaches 4.2 by 1, one that
#' reaches 0.3 by 0.1. It is a power of 10, not the data's range or sd, so a coefficient means "per 100 mm of
#' CMDsm" in every study area and does not change when years are added; and it needs no table of variables.
#' The floor (not the ceiling) is the rule the ignition data have always used: rescaled values then lie in
#' `[0, 10)` for a non-negative variable, not in `[0, 1]`. The maximum is taken over the absolute values, so a
#' variable with large negative values is scaled by them too. `NA` and non-finite values are ignored; an `x`
#' that is empty, all zero or has no finite value has no magnitude and gets 1.
#'
#' @param x numeric: the values of one variable.
#' @return a single positive power of 10 (`1` when `x` has no finite non-zero value).
#' @export
#' @examples
#' powerOf10Scale(c(12, 350, 80))  # 100
#' powerOf10Scale(c(-2500, 10))    # 1000
#' powerOf10Scale(0.3)             # 0.1
#' powerOf10Scale(c(0, NA))        # 1
powerOf10Scale <- function(x) {
  m <- suppressWarnings(max(abs(x[is.finite(x)])))
  if (!is.finite(m) || m == 0) return(1)
  10^floor(log10(m))
}

#' Fixed ranges of the spread covariates
#'
#' `climateCovRanges` is the one table of fixed `c(min, max)` ranges, one per climate variable of the
#' spread model, that `fireSense_spreadFit` uses by default (its `covFixedRange`) instead of the range of
#' each ELF's data, so a coefficient means the same thing in every ELF. The variables and their units:
#' `CMD`, `CMDsm` and `CMDsp` are climate moisture deficit in mm (annual, summer-to-date and spring);
#' `cumMDC` is a cumulative Monthly Drought Code, an index with no unit (it is not mm). `Tmaxsm` is the
#' summer (June-August) mean of the daily maximum temperature in degrees C, 0-10; `PPTsm` is summer
#' precipitation in mm, 0-100. Spans are round decimal numbers, so a coefficient is easy to multiply out
#' afterwards; the rescaling is linear, so values outside a span are fine. The values are
#' provisional: the four moisture-deficit variables are 0-100 for now, to be replaced after the `cumMDC`
#' values have been checked, and `Tmaxsm` and `PPTsm` are first guesses.
#' **Deprecated.** `fireSense_spreadFit` no longer reads this table: a climate covariate is rescaled by the
#' automatic power of 10 of its data ([powerOf10Scale()]), so a new climate variable needs no entry here. The
#' table is kept for code that still names it, and as a `covFixedRange` a user can still pass.
#'
#' @format A named list of `c(min, max)`.
#' @export
climateCovRanges <- list(CMDsm = c(0, 100), CMD = c(0, 100), CMDsp = c(0, 100), cumMDC = c(0, 100),
                         Tmaxsm = c(0, 10), PPTsm = c(0, 100))

#' Indicator covariates of the spread model
#'
#' The covariates that are 0 or 1: `youngAge`, the non-forest land-cover groups (`nfLCC_*`) and the
#' species-mode `treedWetland` indicator (not the biomass `treedWetland_agb`). Their range is always
#' `c(0, 1)` ([spreadIndicatorRanges()]), not the range of the data: in an ELF where one is constant
#' the data's range is zero wide and rescaling divides by zero.
#'
#' @param covNames character vector of covariate column names.
#' @return `spreadIndicatorCols()`: the names among `covNames` that are indicators.
#'   `spreadIndicatorRanges()`: a named list, `c(0, 1)` for each of them.
#' @export
#' @rdname spreadIndicators
spreadIndicatorCols <- function(covNames) {
  c(grep("^nfLCC_", covNames, value = TRUE), intersect(c(treedWetlandTxt, youngAgeTxt), covNames))
}

#' @return `spreadFuelCols()`: the names among `covNames` that are not indicators, i.e. fuel biomass.
#' @export
#' @rdname spreadIndicators
spreadFuelCols <- function(covNames) setdiff(covNames, spreadIndicatorCols(covNames))

#' @export
#' @rdname spreadIndicators
spreadIndicatorRanges <- function(covNames) {
  ind <- spreadIndicatorCols(covNames)
  stats::setNames(rep(list(c(0, 1)), length(ind)), ind)
}

#' Spread covariates that carry no information
#'
#' A covariate is empty when it is zero everywhere, or, for fuel biomass, when it is on the
#' [logMinB()] floor everywhere: fuel is stored as log biomass, so a class with no biomass in the
#' buffers is 3.6 everywhere, not 0. The floor is recognised by its value, so the test does not
#' depend on how a column is named. An indicator with any 1, or a fuel class with any biomass, is not empty.
#' `NA`s are ignored, as `colSums(na.rm = TRUE)` did.
#'
#' @param dt `data.table` of covariates.
#' @param cols character vector: the columns of `dt` to test.
#' @return the names among `cols` that are empty.
#' @export
emptySpreadCovariates <- function(dt, cols) {
  isEmpty <- vapply(cols, function(cn) {
    x <- dt[[cn]]
    all(x == 0, na.rm = TRUE) || all(abs(x - .logMinBFloor) <= .logMinBTol, na.rm = TRUE)
  }, logical(1))
  cols[isEmpty]
}
