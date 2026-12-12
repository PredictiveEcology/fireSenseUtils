#' Hard-coded name/text constants
#'
#' Character (or character-vector) constants used across the package and
#' downstream modules to keep column names, identifiers, and other free-text
#' tokens consistent. All such constants end in `Txt`.
#'
#' @format
#'   - `polygonIDTxt`: `character(1)`. Name of the polygon-ID column
#'     (currently `"polygonID"`).
#'   - `nonNFColNamesTxt`: `character` vector of bookkeeping column names
#'     that are *not* non-forest landcover classes (currently `"pixelID"`
#'     and `polygonIDTxt`); used with [base::setdiff()] to select the
#'     non-forest landcover columns when summing/aggregating across rows
#'     (see [makeTSD()]).
#'   - `yearTxt`: `character(1)`. Token used as a year-column name or as a
#'     prefix on year-suffixed layer/column names (currently `"year"`).
#'   - `youngAgeTxt`: `character(1)`. Name of the "young-age" cohort class
#'     (currently `"youngAge"`).
#'   - `burnableHaTxt`: `character(1)`. Name of the column of `spreadFirePoints`
#'     holding each fire's burned area (ha) on the pixels the spread fit can burn,
#'     the fit's target size (currently `"BURNABLE_HA"`).
#'   - `ignitionsTxt`: `character(1)`. Name of the ignitions column
#'     (currently `"ignitions"`).
#'   - `escapesTxt`: `character(1)`. Name of the escapes column
#'     (currently `"escapes"`).
#'   - `coreFractionTxt`: `character(1)`. Name of the column of the ignition covariates with the share of a coarse
#'     pixel in the ELF's core (currently `"coreFraction"`). An exposure, not a covariate: `rescaleCovariates()` does not scale it.
#'   - `polyCauseColTxt`: `character(1)`. The cause column of NBAC fire polygons (currently `"FIRECAUS"`).
#'   - `polySizeColTxt`: `character(1)`. The column of NBAC fire polygons with the whole fire's size in ha (currently
#'     `"POLY_HA"`).
#'   - `spreadRandomEffectTxt`: `character(2)`. Names of the spread fit's random-effect sds, in the order they end
#'     `par` ([.objfunSpreadFit()]): `"fireSpreadSD"` (per fire), then `"yearSpreadSD"` (per year). They are not
#'     covariate coefficients, so a predictor drops them from the fitted parameters.
#'   - `fireSpreadSDTxt`, `yearSpreadSDTxt`: `character(1)`. The two names of `spreadRandomEffectTxt`, to test for one
#'     of them ([spreadRandomEffectArgs()]).
#'   - `ignitionObjectiveTxt`: `character(1)`. The xgboost objective the ignition and escape models
#'     are fitted with (currently `"count:poisson"`); read it back from a fitted model with
#'     [xgbObjective()].
#'   - `spreadFitAdditionalColNamesTxt`: `character` vector of extra
#'     simList-slot/column names attached to spread-fit outputs
#'     (`"numIterations"`, `"objFunVal"`, `"params"`, `"sppEquiv"`,
#'     `"nonForestedLCCGroups"`, `"missingLCCgroup"`, `"covMinMax_spread"`). `covMinMax_spread` is
#'     what prediction needs to rescale covariates exactly as the fit did.
#'   - `ignitionFitAdditionalColNamesTxt`: `character` vector of the list-column names attached
#'     to ignition-fit ledger rows (`"fireSense_IgnitionFitted"`, `"fireSense_EscapeFitted"`).
#'   - `spreadInterceptTxt`: `character(1)`. Name of the spread model's intercept, in a formula's
#'     design (`spreadDesignCols()`), in `lower`/`upper` and in a ledger row's `params`
#'     (currently `"(Intercept)"`, what `stats::lm()` calls it).
#'   - `spreadFitCovCentreTxt`: `character(1)`. Name of the ledger column that holds the covariate
#'     centres of a fit made with an intercept (currently `"covCentre_spread"`). It is not in
#'     `spreadFitAdditionalColNamesTxt`: a fit without an intercept writes no such column.
#'   - `spreadFitClimateCurveParsTxt`: `character(1)`. Name of the ledger column that holds the centre `k` and scale `s` of each climate
#'     curve term of a fit made with `spreadClimateCurve` (currently `"climateCurvePars_spread"`; [climateCurvePars()]).
#'     A fit without curve terms writes no such column.
#'   - `spreadLinkTxt`, `spreadFitClimateRefTxt`, `spreadFitPowerLawGammaTxt`, `spreadFitPowerLawShapeTxt`: `character(1)` each. Names of the
#'     ledger columns a fit made with a non-default `spreadLink` writes: `"spreadLink"` (holding
#'     `"climateOutside"` or `"powerLaw"`), `"climateRef_spread"` (the fit's climate reference from
#'     [spreadClimateRef()], with `"climateOutside"`) and `"powerLawGamma_spread"` (the fit's `gamma`, with
#'     `"powerLaw"`) and `"powerLawShape_spread"` (its `shape`, written when not 1; a row without it has shape 1), so prediction applies the same link ([spreadProbFromCovs()]). A fit with the default
#'     `"ceiling"` link writes none of them; a row without them, every row written before, predicts as it
#'     always did.
#'   - `spreadFitLowerAsymptoteTxt`, `spreadFitRichardsNuTxt`: `character(1)` each. Names of the ledger columns of a fit
#'     with `"powerLawSmooth"` or `"richards"`: `"lowerAsymptote_spread"` (the link's lower asymptote, both links) and
#'     `"richardsNu_spread"` (`nu` of `"richards"`). A `"powerLawSmooth"` row also has `gamma` and `shape`, as `"powerLaw"`.
#'   - `spreadRichardsNu`: `numeric(1)`. The default `nu` of the `"richards"` link, 0.5 (`fireSense_spreadFit`'s `richardsNu`).
#'   - `spreadLinearLinks`: `character`. The links that map the linear predictor `x` itself to `p` (the year effect is added
#'     to `x`): `"powerLaw"`, `"powerLawSmooth"` and `"richards"`.
#'   - `spreadPowerLawLinks`, `spreadAsymptoteLinks`: `character`. The links of `spreadLinearLinks` that use the power law's
#'     `gamma` and `shape` (and so its calibration, [calibratePowerLaw()]): `"powerLaw"` and `"powerLawSmooth"`; and those
#'     that have a lower asymptote `lowerAsymptote`: `"powerLawSmooth"` and `"richards"`.
#'   - `spreadLinkParNames`: named list, one element per link of `spreadLinearLinks`: the names of its parameters, in the
#'     order of `SpaDES.tools::spreadCpp(linkPars =)` ([linearLinkPars()]).
#'   - `spreadLinkOptions`: `character` vector of the values `fireSense_spreadFit`'s `spreadLink` can
#'     take: `"ceiling"` (the default: climate inside the logistic, under `maxAsymptote`),
#'     `"climateOutside"`, `"powerLaw"` ([powerLawLink()]), `"powerLawSmooth"` ([powerLawSmoothLink()]) and
#'     `"richards"` ([richardsLink()]).
#'   - `spreadPowerLawGamma`: `numeric(1)`. The default `gamma` of the `"powerLaw"` link, 1.9, from a percolation
#'     calibration on a uniform landscape. `fireSense_spreadFit` calibrates `gamma` on each ELF's own flammable map
#'     instead ([calibratePowerLaw()]), unless a number is given.
#'   - `spreadLowerAsymptoteMin`: `numeric(1)`. The smallest `lowerAsymptote` ([checkLinkParams()]), 0.001: with 0 the spread
#'     probability of a cell can be about 1e-9, and a fire under its `minSize` retries for about 1 / p generations.
#'   - `spreadRichardsB`: `numeric(1)`. The fixed slope `B` of the `"richards"` link, `1 / spreadPowerLawGamma`.
#'   - `spreadPowerLawShape`: `numeric(1)`. The default `shape` of the `"powerLaw"` link, 1 (the exponential approach to
#'     `pc`); `fireSense_spreadFit`'s `powerLawShape`. Fixed, not fitted.
#'   - `spreadFitPowerLawPc50Txt`, `spreadFitPowerLawR2Txt`: `character(1)` each. Names of the ledger columns that
#'     hold, with `"powerLaw"` and a calibrated `gamma`, the calibration's `p50` (the spread probability at which
#'     half the fires run away, to compare with the fitted `p_c`) and the `R2` of its `gamma` regression
#'     (`"powerLawPc50_spread"`, `"powerLawR2_spread"`).
#'   - `spreadFitPowerLawPcMarginTxt`: `character(1)`. Name of the ledger column that holds the margin added to `p50`
#'     for the upper bound of `p_c` ([powerLawPcBounds()]; `"powerLawPcMargin_spread"`), so the bounds a fit used can be
#'     recovered.
#'   - `spreadFitInSampleSizesTxt`: `character(1)`. Name of the ledger column that holds a fit's in-sample fire-size
#'     validation (`"inSampleSizes_spread"`): a list of `sizes`, the one-row [scoreFireSizes()], and `byYear`,
#'     [scoreFireSizesByYear()]; areas are in pixels. A fit without the diagnostics (a cross-validation fold, `simulateMembers = 0`)
#'     writes no such column, and a row written before it has none.
#'   - `spreadFitInteractionScreenTxt`: `character(1)`. Name of the ledger column that holds a fit's fuel x climate
#'     interaction screen of the observed fires (`"interactionScreen_spread"`): the list [fuelClimateInteractionScreen()] returns (it does not fit a spread model with interaction terms). A fit
#'     without the in-sample simulations (a cross-validation fold, `simulateMembers = 0`), or with no climate or
#'     fuel covariate, writes no such column, and a row written before it has none.
#'   - `spreadPowerLawPGrid`: `numeric`. The spread probabilities [calibratePowerLaw()] simulates by default.
#'   - `spreadClimateTxt`: `character(1)`. Name of the ledger column that holds where a fit put climate
#'     (`"spreadClimate"`): one of `spreadClimateOptions`. A row without it (written before it existed) is
#'     `"ceiling"` when it has `"climateRef_spread"` and a power-law `"spreadLink"`, else `"predictor"`.
#'   - `spreadClimateOptions`: `character`. The values of `fireSense_spreadFit`'s `spreadClimate`: `"predictor"`
#'     (climate in the linear predictor with the fuels), `"ceiling"` (climate moves the power-law ceiling,
#'     [spreadLinkInputs()]) and `"activation"` (fuel sets each pixel's ceiling, climate is the linear predictor).
#'   - `activationInterceptTxt`: `character(1)`. Name of the parameter of `spreadClimate = "activation"` that is
#'     the linear predictor at the reference climate (`"activationIntercept"`); in `lower`/`upper` and in a ledger
#'     row's `params` it comes right after the covariate coefficients, before the random-effect sds.
#'   - `spreadActivationInterceptBounds`: `numeric(2)`. Its default bounds, `c(-10, 10)`.
#'   - `spreadFitDudYearShareTxt`: `character(1)`. Name of the ledger column of an `"activation"` fit with the share of
#'     years whose draw of the year effect puts every pixel at the floor at the reference climate, one per parameter set
#'     ([activationDudYearShare()]; `"dudYearShare_spread"`).
#'   - `spreadFitPcAtP50Txt`: `character(1)`. Name of the ledger column that marks a fit whose `maxAsymptote` was fixed at
#'     p50, not fitted (`fireSense_spreadFit`'s `powerLawPcAtP50`; `"pcAtP50_spread"`), so its value is not read as a
#'     fitted one at its bound.
#'   - `spreadFitCovMedianNonZeroTxt`, `spreadFitCovSDTxt`: `character(1)` each. Names of the ledger columns that hold, for each
#'     fuel covariate of the fit, the median of its non-zero values and its standard deviation over the fit's pixel-years
#'     ([spreadCovStats()]; `"covMedianNonZero_spread"`, `"covSD_spread"`). Both are on the scale of `covCentre_spread`
#'     (rescaled, before centring). A row written before them has neither, and [spreadFuelEffect()] gives it `NA`.
#'
#'   - `treedWetlandAgbTxt`: `character(1)`. Name of the pooled treed-wetland biomass column
#'     built by `fireSenseCovariatesCreate(fuelCovariates = "domSecWetland")` (currently
#'     `"treedWetland_agb"`).
#'   - `domAgbTxt`, `secAgbTxt`: `character(1)`. Prefix of the dominant and secondary fuel-class biomass columns
#'     and spread terms, followed by the fuel class (currently `"dom_agb_"` and `"sec_agb_"`).
#'
#' @name fireSenseUtils-constants
#' @aliases polygonIDTxt nonNFColNamesTxt yearTxt polyCauseColTxt polySizeColTxt youngAgeTxt burnableHaTxt treedWetlandTxt treedWetlandAgbTxt domAgbTxt secAgbTxt ignitionsTxt escapesTxt coreFractionTxt ignitionObjectiveTxt spreadFitAdditionalColNamesTxt ignitionFitAdditionalColNamesTxt spreadInterceptTxt spreadFitCovCentreTxt spreadFitClimateCurveParsTxt spreadLinkTxt spreadFitClimateRefTxt spreadFitPowerLawGammaTxt spreadFitPowerLawShapeTxt spreadLinkOptions spreadFitLowerAsymptoteTxt spreadFitRichardsNuTxt spreadRichardsNu spreadRichardsB spreadLowerAsymptoteMin spreadLinearLinks spreadPowerLawLinks spreadAsymptoteLinks spreadLinkParNames spreadPowerLawGamma spreadPowerLawShape spreadFitPowerLawPc50Txt spreadFitPowerLawR2Txt spreadFitPowerLawPcMarginTxt spreadFitInSampleSizesTxt spreadPowerLawPGrid spreadClimateTxt spreadClimateOptions activationInterceptTxt spreadActivationInterceptBounds spreadFitDudYearShareTxt spreadFitPcAtP50Txt spreadFitCovMedianNonZeroTxt spreadFitCovSDTxt spreadFitInteractionScreenTxt
NULL

#' @export
polygonIDTxt <- "polygonID"

#' @export
nonNFColNamesTxt <- c("pixelID", polygonIDTxt)

#' @export
yearTxt <- "year"

#' @export
polyCauseColTxt <- "FIRECAUS"

#' @export
polySizeColTxt <- "POLY_HA"

#' @export
youngAgeTxt <- "youngAge"

#' @export
burnableHaTxt <- "BURNABLE_HA"

#' @export
treedWetlandTxt <- "treedWetland"

#' @export
treedWetlandAgbTxt <- "treedWetland_agb"

#' @export
domAgbTxt <- "dom_agb_"

#' @export
secAgbTxt <- "sec_agb_"

#' @export
ignitionsTxt <- "ignitions"

#' @export
escapesTxt <- "escapes"

#' @export
coreFractionTxt <- "coreFraction"

#' @export
ignitionObjectiveTxt <- "count:poisson"

#' @export
spreadFitAdditionalColNamesTxt <- c(
  "numIterations", "objFunVal", "params",
  "sppEquiv", "nonForestedLCCGroups", "missingLCCgroup",
  "covMinMax_spread"
)

#' @export
ignitionFitAdditionalColNamesTxt <- c("fireSense_IgnitionFitted", "fireSense_EscapeFitted")

#' @export
spreadInterceptTxt <- "(Intercept)"

#' @export
spreadFitCovCentreTxt <- "covCentre_spread"

#' @export
spreadFitClimateCurveParsTxt <- "climateCurvePars_spread"

#' @export
spreadFitCovMedianNonZeroTxt <- "covMedianNonZero_spread"

#' @export
spreadFitCovSDTxt <- "covSD_spread"

#' @export
spreadLinkTxt <- "spreadLink"

#' @export
spreadFitClimateRefTxt <- "climateRef_spread"

#' @export
spreadFitPowerLawGammaTxt <- "powerLawGamma_spread"

#' @export
spreadFitPowerLawShapeTxt <- "powerLawShape_spread"

#' @export
spreadLinkOptions <- c("ceiling", "climateOutside", "powerLaw", "powerLawSmooth", "richards")

#' @export
spreadClimateTxt <- "spreadClimate"

#' @export
spreadClimateOptions <- c("predictor", "ceiling", "activation")

#' @export
activationInterceptTxt <- "activationIntercept"

#' @export
spreadActivationInterceptBounds <- c(-10, 10)

#' @export
spreadFitDudYearShareTxt <- "dudYearShare_spread"

#' @export
spreadFitPcAtP50Txt <- "pcAtP50_spread"

#' @export
spreadFitLowerAsymptoteTxt <- "lowerAsymptote_spread"

#' @export
spreadFitRichardsNuTxt <- "richardsNu_spread"

#' @export
spreadRichardsNu <- 0.5

#' @export
spreadLinearLinks <- c("powerLaw", "powerLawSmooth", "richards")

#' @export
spreadPowerLawLinks <- c("powerLaw", "powerLawSmooth")

#' @export
spreadAsymptoteLinks <- c("powerLawSmooth", "richards")

#' @export
spreadLinkParNames <- list(powerLaw = c("pc", "gamma", "floor", "shape"),
                           powerLawSmooth = c("pc", "gamma", "floor", "shape", "lower"),
                           richards = c("pc", "lower", "nu", "B"))

#' @export
spreadPowerLawGamma <- 1.9

#' @export
spreadRichardsB <- 1 / spreadPowerLawGamma

#' @export
spreadLowerAsymptoteMin <- 1e-3

#' @export
spreadPowerLawShape <- 1

#' @export
spreadFitPowerLawPc50Txt <- "powerLawPc50_spread"

#' @export
spreadFitPowerLawR2Txt <- "powerLawR2_spread"

#' @export
spreadFitInSampleSizesTxt <- "inSampleSizes_spread"

#' @export
spreadFitInteractionScreenTxt <- "interactionScreen_spread"

#' @export
spreadFitPowerLawPcMarginTxt <- "powerLawPcMargin_spread"

#' @export
spreadPowerLawPGrid <- sort(unique(round(c(seq(0.15, 0.21, by = 0.02), seq(0.22, 0.32, by = 0.005), seq(0.34, 0.38, by = 0.02)), 4)))

#' Memory (GB) assumed per DEoptim worker before a fit has a memory record
#'
#' `runDEoptim()` sets `options(clusters.workerMemoryGB)` to this, unless the user has set it, so
#' `clusters` (>= 0.0.75) caps workers per host by free memory from a fit's first cluster build.
#' At 9 GB a GPSC node of 450 GB holds 40 workers (at 14 GB it held 32).
#' Measured peak resident memory per spread-fit worker: median 4.5 GB, 90th percentile about 6.5 GB.
#' Once a fit has run its first chunk, the fit's own record replaces this number. A regression of
#' worker memory on fire and ELF pixel counts was considered and put aside.
#' @export
spreadFitWorkerMemoryGB <- 9
