# fireSenseUtils (development version)

* **Breaking:** one scale rule for every continuous covariate and for the year climate: an automatic power of 10 of the variable's magnitude, `10^floor(log10(max(abs(x))))`, the rule the ignition data already used. New exported `powerOf10Scale(x)` holds it (floor, not ceiling; maximum over absolute values; `NA`/non-finite ignored; no magnitude gives 1); `rescaleCovariates()` calls it, with the same results. `standardiseYearClimate()` now divides by the power of 10 of the yearly means, not their sd (centre still the fit-years mean), so `spreadYearClimate()`, the ignition and escape year climate curve and the spread objective's CRPS climate slope and year weights are in units of that power of 10 ("per 100 mm of CMDsm"), not per sd. Fitted year-climate steepness and slopes change meaning, so refit; a stored ignition fit keeps the centre and scale it stored. The `annualYearWeights()` floor (0.25) was tuned for sd units and is now in those units (retuning left to the owner). `assertCovariateRange()` no longer requires non-negative values (a rescaled signed climate term is negative), only finite ones. `spreadYearClimate()` gives the yearly means of `annualDTx1000` in the covariate's own unit (they are stored x 1000) and has `standardise = FALSE` for the raw means: the spread objective's `yearClimateZ` is now the raw yearly means, and it standardises them once, over its fit years (before, a standardised z was standardised again, which the sd made harmless and a power of 10 does not). The smoothness `s` of the climate curve term (`climateCurvePars()`) is the power of 10 of the climate, not its sd. `climateCovRanges` is deprecated: `fireSense_spreadFit` no longer reads it (see that module), so a new climate variable needs no entry; it is kept, with `climateSplitRanges()` and `climateCurveRanges()`, for a `covFixedRange` override.
* The spread objective builds each fire year's pixels, design matrix and crop of the landscape once per process, the first time that process needs the year (`yearDesign()`, `yearCrop()`), not at every evaluation of a parameter set. Each evaluation of 40 years allocated about 52 GB for them. The objective's values are identical; it is faster and its per-evaluation memory peak is lower. A fit worker holds that design for its years (about 8 GB for 40 years of a large ELF). The cache is per process and keyed on the settings (`colsToUse`, `covMinMax`, `mutuallyExclusive`, `covCentre`, `doAssertions`) and the identity of the data tables, so another fit never reuses it. The logistic-ceiling warning (`doAssertions`) is now `warnLogisticAboveMax()`, given at every evaluation.
* One measure of a fire's burnable area, `burnableFireHa(firePixels, burnablePixels, pixSizeHa)`, for the spread fit's target size and the observed fire it is scored against. A fire's pixels are the spread fit's (`harmonizeFireData()`): cells whose centre is in the polygon, one fire per cell where polygons of a year overlap (the last polygon's), less the cells where `flammableRTM` is `NA`. Its burnable pixels are those the simulation can burn, the year's `landcoverDT` pixels. `polygonCells()`, so `fireStarts()` (and `escapeFireSet()`, `hindcastObserved(coreStart = TRUE)`) and `fireSense_burn`'s observed fires, now take a fire's pixels this way, and `fireStarts()` snaps starts on them. Before, they counted every cell a polygon touched, so a polygon covering no cell centre had an area and a start, and a cell under two fires was counted in both. `fireStarts()`, `escapeFireSet()` and `hindcastObserved()` take `burnablePixels` (default `NULL`: the cells of `flammableRTM` above 0); pass the `landcoverDT` pixels to match the fit. `bufferToArea()` uses the same pixel step (`firePixels()`, now in `harmonizeFireDataDeps()`, so caches keyed on it re-run once); its results are unchanged.
* `runJob(ledger = )` records each run with its buffered `studyArea` (the area it simulated) as its ledger polygon, not the unbuffered ELF (`studyAreaELF`). `SpaDES.project::setupProject(alreadyRun = list(studyArea = ))` joins neighbouring runs across their overlap and needs each run's full footprint.
* New `cappedYearCurve(z, beta, zCap) = exp(beta * pmin(z, zCap))`, and `yearClimateMultiplier()` reads a capped year climate term (`shape = "capped"`, with `beta`, `zCap`, `norm`): log-linear up to `zCap`, flat above. It replaces the logistic shape in `fireSense_ignitionFit`, whose steepness and upper level ran to their bounds on 3 of 4 test ELFs. Logistic terms already stored still predict as before.
* Finding the newest fit (`newestLedgerSuffix()`, `latestSpreadFits()`, `latestIgnitionFits()`) lists the ledger folder with `reproducible::CacheGeoLs()` (needs reproducible >= 3.2.1.9095), not `googledrive::drive_ls()`. A run with no Google login now lists a folder shared "Anyone with the link", as reading a ledger already did; before, it stopped with "Can't get Google credentials". The listing kept for offline runs now lives in the cache of `destinationPath` (it was a hidden `.ledgerListing_<id>.rds` file there).

* `runELFs(whatOut = "fireCounts")`: the natural ignitions over `fireSense_ELFs`' `fireYears` in each ELF as it is run (a merged ELF sums its members), most first, without the excluded ELFs. A queue can then start the ELFs with the most fires first.
* New `newestLedgerSuffix(model, fireYears, cloudFolderID, destinationPath)`: the suffix of the newest ledger file in the production folder (by `ledgerFileOrder()`), so a run that names no ledger can name the fit it uses in its file names and output folders. It shares the folder listing (saved for offline runs) with `latestSpreadFits()` and `latestIgnitionFits()`.
* New `readFitLedger(model, filename, cloudFolderID, domain, destinationPath, doFit, escapeDefinition, polygonIDs, productionFolder)`: the one way a module reads its existing spread or ignition fit. `"latest"` is as before; with `doFit` `TRUE` or `NA` only the named file is read; with `doFit = FALSE`, a named file that is missing or has no rows is replaced by the latest fits in the production folder (new exported constants `spreadFitLedgerProductionFolder` / `ignitionFitLedgerProductionFolder`, which no option changes: they are also the defaults of `spreadFitLedgerFolder()` / `ignitionFitLedgerFolder()`), with a message naming the source file of each row. The fallback is per file, never per ELF. A run that only reads a fit no longer needs a copy of the ledger under its own name. `domain = NULL` reads all rows. **Breaking:** `readSpreadFitLedger()` is removed; use `readFitLedger("spread", ...)` (the same with `doFit = NA`). New `moduleDoFit(params, module)`: the resolved `doFit` of one module's parameters (`FALSE` when the module is not in the simulation). `elfFeatures()` and `elfFitDates()` read the ledgers through `readFitLedger()`: same rows.
* `elfFuelEffects()` no longer errors on an ELF whose spread fit has no fuel terms (a climate-only or null fit): it gives that ELF no rows. Before, `fireSense_ELFs`' map features stopped with "replacement has 1 row, data has 0".
* `prepare_LightningData()` downloads the lightning data from a public copy on Arbutus object storage (`https://object-arbutus.alliancecan.ca/<project>:predictiveecology/lightning/`), hosted with the data author's permission, instead of Google Drive, so no Google sign-in is needed. The files are the same (md5 checked), so results do not change. The `readLightningData()` example uses the same URLs. The layer `positiveCGdensity` is renamed `lightningMaxDensity`: it was always the maximum flash density (`CGmaxflashden_1999-2024.txt`), not a positive-CG density. Code that asks for the layer by its old name must use the new one.
* `runJob()`: a failed `outSaveTarUpload()` now fails the job instead of only warning. On 2026-11-21 a full Google Drive made 52 NRV uploads fail silently: the jobs were marked done with no archive and no ledger row. The queue now marks such a job ERROR and a relaunch retries it. `uploadDir` may also be a public S3 folder URL (see `SpaDES.project::outUpload()`).
* New `fitSpatialField()` and `spatialFieldFactor()`, the two-stage spatial field of the ignitions of `fireSense_ignitionFit` and `fireSense_ignitionPredict`: a Poisson `mgcv::bam()` thin-plate smooth `s(x, y, k)` of each pixel's observed ignitions summed over the fit years, with the offset `log(expected)` of the stage-1 (xgboost) expected ignitions, so the prediction is the stage-1 one times `exp(f)`. The field is stored as plain numbers (`k`, `edf`, the fit grid's geometry, the fitted `pixelID` and `f`; no `gam`, no `SpatRaster`, which `saveRDS()` cannot keep), so a ledger row holds it; `spatialFieldFactor()` gives `exp(f)` on any grid (projected once, nearest neighbour), 1 where the field does not reach. New import `mgcv`.
* New `ELFshareWeights(ELFs, id, template)`: the share of each cell that belongs to ELF `id`, its weight over the weights of all the ELFs that cover the cell, on the grid `template`. The weights are those of `mosaicELFs()` (the distance inward from the outer edge of an ELF's footprint, with a ring of 2 cells), so the shares of the ELFs that cover a cell add to 1 and a sum over an ELF's cells of share times a quantity (an area, a count, a total) counts the overlap once across ELFs. `mosaicELFs()` now takes its footprints and weights from the same internal functions; its output is unchanged.
* `plotHistoricFires()`, `plotBurnSummary()` and `plotCumulativeBurns()` take each replicate's file from `simFiles` only from that replicate's own folder, matched by folder and file name with SpaDES.core's `dirnamesFromSet()` and `repFiles()` (needs SpaDES.core >= 3.2.1.9082: PredictiveEcology/SpaDES.core#543, and #547 for Windows paths). Before, any file of that name was taken: one in a subfolder of a replicate (`rep1/figures/`) counted that replicate twice, and one in a folder named by a number that is not a replicate (`2023/`) counted as a replicate. A replicate in `simFiles` without the file now stops, naming its folder, instead of being left out of that figure.
* New `spreadVariancePartition()`, `commonalityPartition()` and helpers, to say how much of the fire signal the spread model's parts carry (climate, fuel, young stands, non-forest), separately between years (which years burn more) and within years (where it burns). `spreadVariancePartition(row, design)` needs no new fit: it splits a ledger row's linear predictor over the fit's pixel-years (`spreadDesignByYear()`, the objective's own covariate pipeline on `fireSense_dataPrepFit`'s tables) into the contribution of each group of terms (`spreadTermGroups()`; the climate terms `<var>_yr`, `<var>_dev` and `<var>_curve` (`isClimateTermCol()`) and an interaction with climate are climate; a fit's curve terms are made with `addClimateCurve()` from its ledger row where the tables lack them) and shares its between-year and within-year variance among them: each group's own variance, its part of the covariances, and its Shapley (LMG) share (`lmgShares()`), which adds to 1. `commonalityPartition()` takes what four fits of one ELF explain (no covariate, climate only, fuel only, both) and gives the baseline, unique climate, unique fuel, shared and unexplained parts; `commonalityScores(rows, annualAreas)` scores the four fits: between years, `annualAreaExplained()` of the hindcast annual areas (`hindcastAnnualAreas()` of the hindcast tables) when all four fits have them, else of the rows' in-sample annual areas, recorded in `annualSource`; within years, the per-fire error of log size against the fit with no covariate. New `linearFuelCovs(dt, ranges)` puts the fuels a fit's ranges call linear on the linear scale (`isLinearFuelRange()`, `fuelLogToLinear()`). `plotSignalPartition()` draws either. `spreadFuelEffect()` and `spreadClimateCols()` now find the design columns and the climate covariates with the same internal helpers; same results.
* New `softplus()` and, for the spread climate, `climateCurvePars()`, `addClimateCurve()`, `climateCurveCols()`, `climateCurveRanges()` (and `isClimateCurveCol()`, `climateCurveBase()`, `climateCurveSuffix`) and `ledgerClimateCurvePars()`, with the ledger column `spreadFitClimateCurveParsTxt` (`climateCurvePars_spread`): an optional smooth term `<C>_curve = softplus(C - k, s) = s * log1p(exp((C - k) / s))` for a spread climate variable `C`, with `k` the ELF's median and `s` its sd of `C` over the fit's burnable pixels, so the climate response can change slope above the median (dry years) with no corner. A negative coefficient flattens the dry side. The fit (`fireSense_dataPrepFit`'s `spreadClimateCurve`) stores `k` and `s` in the ledger row; `fireSense_spreadPredict` builds the term from them. A row without them predicts as before.
* `yearClimateMultiplier()` also reads a logistic year climate term (`shape = "logistic"`, with `k`, `ratio`, `norm`): `logisticYearCurve(z, k, ratio) / norm`, an S-curve through its midpoint at `z = 0` that saturates beyond the fit range. New exported `logisticYearCurve()`. The multiplier is computed from `standardiseYearClimate()`, the one standardisation (a log-linear term can differ from before in the last digit). The term now serves escapes as well as ignitions (fireSense_ignitionFit `escapeYearClimate`, `yearClimateShape`).
* New argument `annualAreaYearWeights` of `.objfunSpreadFit()` and `runDEoptim()`: `"equal"` (default, as before, bit-identical, nothing added to a fit's cache key) or `"climate"`, which multiplies each fit year's score in the `"crps"` annual-area term by `max(abs(z), 0.25)` of the year's standardised climate (`spreadYearClimate()`: the yearly mean of `annualClimateCovariate`, default `"CMDsm"`, the covariate of the ignition year-climate term and the hindcast validation; from the spread data, or from the ignition fit's covariates through `yearClimateZ`/`covariates =`, with `yearClimateMeans()`), rescaled to average 1. Extreme-climate years then count more and the term keeps its scale on average; a forecast knows a year's climate, not its area. New `crpsWeights` element `climateSlope` (default 0, off, objective unchanged): `crpsClimateSlope()`, the CRPS of the slope of log annual area on the year's climate (each replicate's slope against the observed one), which penalises a simulated response that is flat in climate. `returnTerms` gives `crpsClimateSlope` and `w_crpsClimateSlope`. `crpsAnnualArea()` and the new term share `annualTotals()`. `annualYearWeights(z, type, floor)` (the year-weight rule) and `standardiseYearClimate(x, center, scale)` (the year-climate standardisation) are exported: the one source for the spread objective's year terms and the ignition and escape year terms.
* `plotHistoricFires()` takes `escapeSizeHa` (default one pixel, `pixelSize^2 / 1e4` ha, as before): the fire size above which a fire is an escape, on the observed and the simulated side, so a caller can use the escape size of its fit (50 ha) rather than a pixel.

* New `polygonCells()`: the pixels each fire polygon touches in a raster (`.poly`, `pixelID`, `flammable`), a polygon smaller than a pixel included (`terra::cells()`), from a `SpatVector`, `sf` or a list of them, projected to the raster. `fireStarts()` calls it for the pixels of its polygons (same results), so `fireSense_burn`'s `ignitionSource = "observedPolygons"` burns the same pixels as `burnableHa` counts.
* New `spreadFuelEffect()`, `spreadCovStats()`, `spreadFuelTerms()` and `elfFuelEffects()`, and the ledger columns `spreadFitCovMedianNonZeroTxt` (`covMedianNonZero_spread`) and `spreadFitCovSDTxt` (`covSD_spread`). Fuel coefficients (about 2 to 80) cannot be compared between fuels: the covariate is class biomass over 1e4, classes differ hugely in how much biomass they have, the link saturates and correlated classes trade off. `spreadFuelEffect(row)` gives, per fuel term of a ledger row, the change in spread probability from 0 to the term's median non-zero value in the fit's data, with every other covariate at its centre, through the row's link (`spreadProbFromCovs()`), averaged over the row's parameter sets; a fit at its ceiling shows about 0. `spreadCovStats()` finds the median non-zero value and sd of the fuel covariates, from the same covariate scale as `spreadCovCentre()` (the covariate loop of `spreadCovMeans()` is now `eachSpreadYearCovs()`). `elfFeatures()` has a group "Spread fuel effect" (feature `spreadEffect_<fuel coefficient>`, units "probability") beside the coefficients, per member species of a grouped class with the same note; a row written before the ledger had the summary gives `NA` ("no fit-data summary") and no feature. `fireSense_spreadFit` writes the new columns; rows without them still read. `spreadFuelEffect()` reads the row's link and centres with the ledger-row readers `ledgerLinkArgs()`, `ledgerSpreadClimate()`, `ledgerClimateRef()`, `ledgerPowerLawPc50()`, `ledgerCovCentre()` and their helpers (`ledgerCovMinMax()`, `ledgerPowerLawGamma()`, `ledgerPowerLawShape()`, `ledgerSpreadLink()`, `ledgerLinkNumber()`, `ledgerLowerAsymptote()`, `ledgerRichardsNu()`), moved here, unchanged, from `fireSense_spreadPredict`, which now calls them (an error names "spread ledger row", not the module).
* New `modelledFires()`: the one function that selects historic fire polygons (NBAC) or points (NFDB) by cause, and it drops every prescribed burn (NBAC `PRESCRIBED`; NFDB `PRESCRIBED`, `FIRE_TYPE`, and `CAUSE` `H-PB`), of any cause. NFDB 20260811 flags 38 natural- and unknown-cause fires only by `PRESCRIBED` or `FIRE_TYPE`, and NBAC 20260513 flags 6 natural and 8 undetermined-cause polygons as prescribed. `escapePolys()` (so `ignitionPolygonPairs()`, `escapedIgnitions()`, `escapeFireSet()`, `polygonIgnitions()`), `escapeIgnitionPoints()`, `hindcastObserved()` (every record it counts, including the all-cause area), `ELFfireCounts()`, `nfdbFirePointsOfCauses()` and the ELF fire records of `fewFireELFs()` and `ELFfireRates()` call it, so a prescribed burn is in no fit, hindcast, score or observed record. `pointsOfCauses()` is removed (`modelledFires(points, groups, "nfdb")` does it). Fits, hindcasts and scores made before this included the prescribed fires.
* `elfSpreadCoefs()` and `elfFeatures()` give a grouped fuel term (e.g. `dom_agb_Pp_tr.Bt_pa.Pp_ba`) as one coefficient per member species (`dom_agb_Popu_tre`, `dom_agb_Betu_pap`, ...), each with the term's value, so a species' coefficient is one feature across ELFs, not scattered over the groups its ELFs fitted. The members are the species of the ledger row's `sppEquiv` whose `FuelClass` is the term's class. A new `note` column (last; `elfFeatures()` and `elfSpreadCoefs()`) says which species share the coefficient (`"shared with Betu_pap, Popu_bal"`), else `""`. Group-level features are no longer given; pure-species terms and all other coefficients are unchanged.
* New `pixelAreaHa(x)` (area of one cell of a raster, ha) and `noELFPlan()` (a merge plan with no rows). Eight inline copies of `prod(terra::res(x)) / 1e4` (`ELFflammableArea()`, `fireStarts()`, `escapesOf()`, `calibratePowerLaw()`, `hindcastObserved()`, `hindcastSimulated()`, `rasterFireSpreadPoints()`, `escapeSizePixels()`) call `pixelAreaHa()`; same values. `elfCoefLabel()` finds species names with `LandR::equivalentName()`.
* New `mosaicELFs()`: blends per-ELF rasters (core plus buffer, each in its own projection) into one national Float32 cloud-optimized GeoTIFF in EPSG:3978. Each ELF is weighted by its distance inward from the outer edge of its footprint (its `rasWhole` above 0, not the cells of its raster that have a value, so non-burnable holes make no edge), and a cell takes the weighted mean of the ELFs that have a value there, so values change smoothly across the borders. Several products (e.g. simulated and observed) are blended with the same weights.
* New `elfSpreadCoefs()`, `elfFeatures()`, `elfOutlines()` and `elfCoefLabel()`, for an interactive map of the ELFs. `elfSpreadCoefs(rows)` takes the rows of `latestSpreadFits()` and gives each ELF's coefficients (the mean over the row's parameter sets), only for the ELFs whose fit has the most common model form (same `spreadLink`, `spreadClimate`, `fuelScale` and climate split; the others are `NA`, `excluded = "different model"`; the climate variable does not matter, each is its own coefficient); a non-forest term such as `nfLCC_100_40_60` also gets a row `nfLCC_<class>` for each of its land-cover classes. `elfFeatures()` is one long table (`ELF`, `group`, `feature`, `label`, `units`, `type`, `value`) of the fire rates of `ELFfireRates()` ("Observed"), the fit dates of `elfFitDates()` ("Fit") and those coefficients ("Spread coefficients"). `elfOutlines()` is each ELF's core, dissolved, simplified and in longitude and latitude, as a `SpatVector`. `plotELFs()` and `elfOutlines()` take an ELF list's polygons from one internal function.
* New `elfFitDates()`: per ELF, the date and ledger file of its latest fit in the spread and ignition ledgers (every ledger file of each folder; the production folders by default), from `latestSpreadFits()` and `latestIgnitionFits()`. `plotELFs()` draws a `Date` or `POSIXct` `metric` by its day, red (oldest) to green (newest), with a colour bar labelled in dates; new `whichLabel` names the `which` fill in the legend. Used by `fireSense_ELFs`'s `fitDatesMap`. A fit's date (`writtenAt`, else the date in its file's name) is now defined once, in `.ledgerRowDate()`, used by `latestSpreadFits()`, `latestIgnitionFits()`, `readELFmetrics()` and `elfFitDates()`; same results.
* `spreadFitValidationData()` now lifts all of the objective's spread-probability gates (`gateRefusal = "simulate"`), not only the first-quartile one. A fit whose spread probability is nearly the same everywhere (ELF 7.1: 12 small fires, every pixel near the ceiling) fails the "spread out enough" gate in every year, so the validation simulated nothing, returned no rows, and `plotSpreadFitValidation()` stopped with "object 'observed' not found". `plotSpreadFitValidation()` returns `NULL` for a table with no rows, as `plotSpreadFitResponse()` already did.
* The per-cell link parameters of a spread evaluation (climate in the ceiling or activation) are built once per year, directly as a double matrix with the columns in `spreadLinkParNames` order, a column at a time, so `SpaDES.tools::spreadCpp()` takes them without a copy (needs SpaDES.tools >= 2.2.0.9005). `spreadLinkInputs()` no longer builds a per-row `is.na()` table to find the rows that cannot burn, and the objective fills its landscape-length matrix by column. `unburnableLinkPars()` is filled by column too. Same values, bit for bit; only faster.
* New `yearClimateColumn()`, `yearClimateMeans()` and `yearClimateMultiplier()`: the one place the year-level climate term of the expected ignitions lives. `fireSense_ignitionFit` fits `exp(beta * z) / norm` (`beta >= 0`, `z` the standardised yearly mean of one climate covariate, `norm` the mean of `exp(beta * z)` over the fit years) and stores `list(variable, center, scale, beta, norm)`; `fireSense_ignitionPredict` applies it with `yearClimateMultiplier()`. `yearClimateMeans(covariates, variable)` is the unweighted yearly mean over the rows where the variable and `coreFraction` are not `NA` and `coreFraction` is above 0 (no other column decides); fit and prediction define `z` alike when both tables carry `coreFraction`. The name matching that ignores underscores is shared with `climateNAnames()` (`matchIgnoringUnderscores()`).
* `coreFractionByYear()` and `addCoreFraction()`, moved here from `fireSense_dataPrepFit` and exported, so `fireSense_dataPrepFit` (ignition fit covariates) and `fireSense_dataPrepPredict` (the covariates it predicts) give `coreFraction` the same way. Unchanged in what they compute. `addCoreFraction(onMissing = )`: `"stop"` (default) or `"zero"` (a row whose coarse pixel has no flammable cell gets 0, with one warning with the count); `addCoreFraction(fractions = )` takes a result of `coreFractionByYear()` the caller kept, and `coreFractionKey()` says when it must be remade. New `scaleToObservedLevel()` (`predicted * sum(observed) / sum(predicted)`), used by `yearEffectSD()` and the year climate fit.
* A third place for climate in the spread link, `spreadClimate = "activation"` in `fireSense_spreadFit`: fuel sets each pixel's own ceiling and climate decides how much of it is reached. `spreadLinkInputs()` (and `spreadProbFromCovs()`) take `activationIntercept`: then `pc_i = f + (p50 - f) * plogis(eta_i)`, with `eta_i` the linear predictor of the non-climate columns, and `x_i = activationIntercept + sum(beta_clim * (climate - climateRef))`, so `p <= p50` everywhere and the ratio of `p - f` between two pixels does not change with climate. It needs `climateRef`, `powerLawPc50` and `"powerLawSmooth"` with `lowerAsymptote = lowerSpreadProb` (below the floor the other forms fall faster for a higher `pc`, which would rank rich fuel below poor in a wet year). In the fit's parameters `activationIntercept` (`activationInterceptTxt`, default bounds `spreadActivationInterceptBounds`, `c(-10, 10)`) comes right before the random-effect sds and `maxAsymptote` is not fitted: the objective puts `powerLawPc50` in its place, so the gates and the saturation summary use p50 as the ceiling, and they look at `p`, not at `p` at the reference climate. `spreadRandomEffectArgs()` sets the objective's new `fitActivationIntercept` from the bounds, as for the random effects, so `runDEoptim()`, its re-score and an emulator pass it; `spreadProbGates()` and `spreadFitValidationData()` find it by name. New ledger constants `spreadClimateTxt` (`"spreadClimate"`, the mode of a fit) and `spreadClimateOptions`. The same mechanism fixes p_c at p50 in the "predictor" link: with the new `pcAtP50 = TRUE` (`.objfunSpreadFit()`, `runDEoptim()`, `spreadProbGates()`, `spreadFitValidationData()`; `fireSense_spreadFit`'s `powerLawPcAtP50`) `maxAsymptote` is left out of the fitted parameters and the objective puts `powerLawPc50` in its place, so the bounds never have a zero width (an emulator start divides by it). New `activationDudYearShare()`: the share of years whose year-effect draw puts every pixel at the floor at the reference climate, `pnorm(-activationIntercept / yearSpreadSD)`, which `fireSense_spreadFit` stores in an activation row (`spreadFitDudYearShareTxt`); `spreadFitPcAtP50Txt` marks a row whose p_c was fixed. With `powerLawPc50` given, the objective now stops on an unnamed `par` whose length does not match the formula and the link (a missing `pcAtP50` would otherwise read the first coefficient as p_c), and `runDEoptim()`'s start-up message lists `activationIntercept` apart from the logistic parameters. Fits without `activationIntercept` or `pcAtP50` give what they gave, and their calls and cache keys are unchanged.
* New `yearClimateColumn()`, `yearClimateMeans()` and `yearClimateMultiplier()`: the one place the year-level climate term of the expected ignitions lives. `fireSense_ignitionFit` fits `exp(beta * z)` (`beta >= 0`, `z` the standardised yearly mean of one climate covariate) and stores `list(variable, center, scale, beta)`; `fireSense_ignitionPredict` applies it with `yearClimateMultiplier()`.
* The spread and ignition ledgers now have separate Google Drive folders, in a new `FireSenseData` folder: `spreadFitLedgerFolder()` is `FireSenseData/SpreadFitParams` (the old `FireSense_SCANFI` folder, renamed; same id) and `ignitionFitLedgerFolder()` is `FireSenseData/IgnitionFitParams`, each with its own `"testing"` subfolder (`testing = TRUE`) and an `"archived"` subfolder for superseded ledgers. `options(fireSenseUtils.ignitionFitLedgerFolder = )` no longer follows `fireSenseUtils.spreadFitLedgerFolder`: set each option on its own. New `elfCacheFolder()` (option `fireSenseUtils.elfCacheFolder`), `FireSenseData/ELFs`, is where fireSense_ELFs shares the national ELF map, which was cached in the spread ledger folder.
* Climate can move the spread ceiling toward the landscape's runaway threshold. With a power-law link (`"powerLaw"`, `"powerLawSmooth"`), a `climateRef` and the landscape's `powerLawPc50` ([calibratePowerLaw()]`$p50`), each pixel's `pc` is `max(p50 - (p50 - pc0) * exp(-shift), lowerSpreadProb)`, `shift = sum(beta_clim * (climate - climateRef))`, and the linear predictor holds only the non-climate columns. `p` never passes `p50`, `pc = pc0` at the reference climate, and `log(p50 - pc)` is linear in climate, so log mean fire size is too. The one place the split and `pc` are computed is the new exported `spreadLinkInputs()` (linear predictor and link parameters, a matrix with one row per pixel in this mode); `spreadProbFromCovs()` and the objective call it, and the objective gives `spreadCpp()` a per-cell `linkPars` matrix on the whole landscape (cells, and rows with no climate, that cannot burn get `unburnableLinkPars()`). `logisticAll()`, `spreadProbFromCovs()` and the objective compute every linear link through `spreadLinkInputs()`; with `climateRef` it stops when `pc0` is above `powerLawPc50`, and `plotSpreadFitResponse()` draws `p50` as the ceiling. `spreadProbFromCovs()`, `.objfunSpreadFit()`, `runDEoptim()`, `spreadFitValidationData()`, `spreadProbGates()` and `plotSpreadFitResponse()` take `powerLawPc50`; `powerLawPcBounds(climateCeiling = TRUE)` bounds `pc0` above by `p50`. Before, `climateRef` with a power-law link stopped, and without `climateRef` nothing changes.
* `suffix` is removed from `latestSpreadFits()` and `latestIgnitionFits()`, and `fitFileSuffix` from `readSpreadFitLedger()` and `mustFit()`: `"latest"` reads every ledger file of the folder, and one experiment's file is read by naming it. `spreadFitFilenameFor()` and `ignitionFitFilenameFor()` keep `suffix`, to build an experiment's file name. The modules no longer have `fitFileSuffix`.
* `latestSpreadFits()` and `latestIgnitionFits()` read every ledger file of their prefix in the folder, not only those named with the model tag, and take each polygon's newest row this run can use: a SpreadFit row whose fuel scale (new column `spreadFitFuelScaleTxt`, `"fuelScale"`; current `spreadFuelScale`, `"linear"`) or escape definition differs, or an IgnitionFit row whose models were fitted with another objective (`foreignObjectives()`) or escape definition, is skipped, and a message names the newer rows skipped and why. New argument `escapeDefinition` (the run's `escapeDefinition()`; `NULL`: not checked). A SpreadFit row that records no fuel scale counts only in a file named with `spreadFitFileTag`, as before. A change of model is so recorded by the fit itself: `spreadFitFileTag` and `ignitionFitFileTag` are no longer changed by hand, and only name and date the files.
* `readELFmetrics()`: the current runs of an ELF are those whose fits were written last, by the metrics row's `spreadFitWrittenAt` and `ignitionFitWrittenAt` (fireSense_summary), else by the date in the ledger file names; a file need not carry the model tag. `files =` (the ledger files whose runs are current) replaces `fireYears` and `suffix`.
* `readELFmetrics(current = TRUE)` keeps, for each ELF, the runs made with its newest fits of the current model, by the date in the ledger file's suffix (`ledgerFileOrder()`), whatever the suffix. fireSense_summary now records the files `"latest"` read, not the file a new fit would be written to; matching that write name for `fireYears` and `suffix` would drop every `"latest"` run. A `suffix` still pins one experiment's files.
* New `storedFitProblem(fitted, covariates)`, `xgbFeatureNames()` and `foreignObjectives()` (moved from `fireSense_ignitionFit`; they use `foldModels()`, which gains `mustExist = FALSE` to return an empty list instead of stopping): whether a stored ignition or escape fit can predict with given covariates (its fold boosters' features all present, all fitted with `ignitionObjectiveTxt`), and if not, why. `fireSense_ignitionFit` checks a ledger fit with it before reusing it; `fireSense_ignitionPredict` can now check each ELF's fit against the covariates it predicts with, so a run that prepares no fit data still checks. `latestSpreadFits()` and `latestIgnitionFits()` stop with a clear message when `cloudFolderID` is NULL, so modules need not check it themselves.
* The spread model can have fuel x climate interaction terms: a formula term `a:b` (e.g. `CMD:dom_agb_Pice_mar`) is a design column with its own coefficient, after the main effects. `spreadProbFromIntegerCovs()` (the one place the fit, the validation and `fireSense_spreadPredict` build the design) makes it as the product of the two covariates after each is rescaled and centred with its own mean (`spreadCovCentre()` has a centre for every covariate an interaction multiplies, even one with no main effect); the product is not centred again. Each main-effect coefficient is therefore the slope at the mean of the other covariate, so the sign constraints (drought >= 0, fuel >= 0) apply at typical conditions, not at a corner. A centred fuel is not 0 where `youngAge` cleared it, so the interaction is set to 0 explicitly on those rows (new `mutuallyExclusiveRows()`, the rows `makeMutuallyExclusive()` zeroes). New exported `spreadInteractionCols()`, `spreadSourceCols()` (the data columns a design needs, including the covariates an interaction multiplies), `spreadAddInteractions()`, `mutuallyExclusiveRows()` and `spreadFuelCols()` (the non-indicator covariates; `clearYoungAge()` and `fuelCovsToCoarse()` use it). `plotSpreadFitResponse()` leaves an interaction out of its panels and puts it in the curves of its covariates. A formula without an interaction gives the same columns, parameters and cache keys as before. `fireSense_dataPrepFit` builds the terms (`spreadInteractions`), `fireSense_spreadFit` bounds them and `fireSense_spreadPredict` forms them.
* `climateRasterToDataTable()` with an empty list of rasters (a spread model `~ 1` has no climate variable) returned an error (`Reduce()` over nothing is `NULL`, which `setnames()` refuses), so every hindcast job of a null-arm ELF stopped in `fireSense_dataPrepFit`. It now returns a table with no climate column: `pixelID` and `year` of `Index` (none for a vector or `NULL` `Index`).
* The spread climate covariate can be split into a between-year and a within-year term (`fireSense_dataPrepFit`'s new `spreadClimateSplit`, default `FALSE`, no change). New exported `splitSpreadClimate()` (the two terms, `<var>_yr` = the year's ELF median over the burnable pixels and `<var>_dev` = the climate minus it, from one function for the fit and the prediction), `climateSplitCols()`, `climateSplitBase()`, `isClimateSplitCol()`, `climateSplitRanges()` (fixed ranges: `_yr` as the variable, `_dev` the same width centred on 0), `climateSplitRefPixels()` (the one choice of the pixels the median is over: the ELF's flammable pixels, in the fit and the prediction), `elfCellLabels()` (the ELF of each cell of `rasterToMatchLargeELF`, for `fireSense_spreadPredict` and `fireSense_dataPrepPredict`) and the suffixes `climateSplitYrSuffix`, `climateSplitDevSuffix`. `spreadFitLedgerInputs()` finds the climate variable of a split fit from its `_yr` and `_dev` parameters. Used with fireSense_dataPrepFit, fireSense_spreadFit and fireSense_spreadPredict (`Depends-on` there); the `reqdPkgs` floors are set after this merges.
* New `fuelClimateInteractionScreen()` (and `fuelClimateFires()`, its per-fire table) and the ledger column name `spreadFitInteractionScreenTxt` (`"interactionScreen_spread"`): a screen of a fit's own observed fires for fuel x climate interactions, which `fireSense_spreadFit` stores in the spread ledger row beside the in-sample sizes. It does not fit or test a spread model with interaction terms (the `spreadInteractions` option is separate). Per fuel covariate it compares `log(size) ~ climate + fuel` with `+ climate:fuel` on the observed size, the in-sample simulated size and their residual, giving the interaction coefficient (median and 2.5-97.5% of a bootstrap over years, share above 0), the leave-one-year-out error of both models, and the Spearman correlation of size with the fuel in the hottest third of years against the rest. The climate is the formula's first annual covariate by its base name (a `_yr`/`_dev` split counts as one climate, its `_yr` term the year's value); names with a `:` are neither climate nor fuel. It uses data already in memory, runs no simulation and is deterministic given `seed`. `scoreFireSizes()`, `scoreFireSizesByYear()` and the screen share one per-fire table.

* `firePixelsByYear(fireRaster =, template =)` stops when the two differ in geometry (it did not look). New exported `stopIfNonForestCannotBeYoung()` (moved from `fireSense_dataPrepFit`): `nonForestCanBeYoungAge = FALSE` is not supported, and `fireSense_dataPrepPredict` now follows the fit in a hindcast. New exported `tsdTable()` (the `pixelID`/`tsd` table `youngAgeAtYear()` reads, from a time-since-disturbance raster) and `clearYoungAge()` (clears fuel, non-forest land cover and treed wetland where `youngAge` is 1, as `prepare_FuelCovsCoarseByYear()` did inline); the fit and the hindcast modules call them.

* `latestSpreadFits()` and `latestIgnitionFits()` (the modules' `"latest"` ledger) give each polygon its newest row by `writtenAt`, the time `reproducible::CacheGeoWrite()` now stamps on each row. Before, a polygon came from the file with the latest date in its name, so a fit added later to an older campaign's file lost to an older fit. Rows written before the stamp keep the old rule (the date in the file's suffix, then its modified time), so today's ledgers give the same fits. Files are now read by modified time, newest first, and reading stops once each polygon asked for has a row newer than the next file; a polygon found only in unstamped files with no date in their name reads every file.
* New `readYearEffects(ledgerFiles)`: the fitted year effects (`modelList$yearEffects`, from `fireSense_ignitionFit`) of national ignition ledgers as one long table, one row per ledger, ELF, process and year. It was written for `fireSense_yearEffects`; `fireSense_report` reads the year-effect prior sd with it too.
* New `scoreFireSizesByYear()` (observed area burned per year, with the median and 2.5-97.5% range of simulated area over runs) and the ledger column name `spreadFitInSampleSizesTxt` (`"inSampleSizes_spread"`), where `fireSense_spreadFit` stores a fit's in-sample fire-size validation (`scoreFireSizes()` and `scoreFireSizesByYear()`).
* A spread model with no covariate (the formula `~ 1`, an intercept alone) can be fitted: its spreadProb is the same in every pixel, which the objective's "not spread out enough" gate refused in every year, so every parameter set scored the fail value. `spreadProbGateTest(spreadOut = FALSE)` skips that check; `.objfunSpreadFit()` and `spreadProbGates()` pass `spreadHasCovariates(colsToUse)` (new, exported). The other gates, and every model with a covariate, are unchanged. `plotSpreadFitValidation()` and `plotSpreadFitResponse()` return `NULL` for a model with no covariate (they failed on an empty table).
* `readSpreadFitLedger(spreadFitFilename = "latest")` writes its `fireSenseParams_latest_<md5>.rds` with `reproducible::copyFile()`, which renames a temporary file into place, not by rewriting the file in place. Jobs starting together on one ELF no longer read a half-written file ("error reading from connection"). Needs reproducible >= 3.2.1.9088.
* New `fitDataNeeded(doFit, heldOutFold, mode, hasLedgerFit)`: whether a job reads the data prepared for a spread fit. `fireSense_dataPrepFit` and `fireSense_spreadFit` use it for `skipUnusedFitPrep`.
* `foldModels()` and `foldMeanPrediction()` (moved from `fireSense_ignitionPredict`): the fold models of an ignition or escape fit and the mean of their predictions, so `fireSense_ignitionFit` can predict its in-sample year totals exactly as `fireSense_ignitionPredict` predicts. `escapeProbPerIgnition()` (from `fireSense_burn`'s `drawEscapes()`): the chance that one ignition escapes, from the expected escapes of an ignited pixel.
* New `scorePopulationTerms()`: every member of a population evaluated on the same random numbers (`rep` r of every member uses `seed + r`), returning the objective's terms separately (`.objfunSpreadFit(returnTerms = TRUE)`), so they can be re-weighted afterwards without simulating again. `rescorePopulation()`, `simulateFireSizes()`, `profileCoefficients()` and it share one internal `.runJobs()`; their results are unchanged.
* `.objfunSpreadFit(returnTerms = TRUE)` also returns `crpsAnnualArea` (it was added to `objective` but missing), each weighted term before its weight (`raw_adTest`, `raw_pitAD`, `raw_yearArea`, `raw_areaDist`) and the weight of every term (`w_<term>`); `objective` is the sum of weight x unweighted value; `crpsAnnualArea` and `crpsTopShare` are computed for `returnTerms` even at their default weight 0 (not added to `objective`, no extra cost without `returnTerms`). The existing elements are unchanged, and the objective's value without `returnTerms` is identical. **The function's body changed** (it keeps each weighted term's raw value and weight in variables), so code that puts the objective's body in a cache key (fireSense_spreadFit's `objectiveBodies()`) misses once: fits in progress restart from generation 0 and cached fits are recomputed.
* `phaseEvents(terms = TRUE)`, and `runJob()` when `fireSense_spreadFit`'s `mode` has `"terms"`: the `"fit"` phase stops after the module's `termsFromPool` event, since such a job never runs the fit.
* `profileCoefficients(at = )`: a named list of the values to profile coefficients at, instead of 0 and the population's quantiles. A profile can then go past the fit's bounds, e.g. below the fuel coefficients' lower bound of 0, and needs no population for those coefficients (`pop = NULL`). Without `at` the profile is unchanged.
* `phaseEvents(profiles = TRUE)`, and `runJob()` when `fireSense_spreadFit`'s `mode` has `"profile"`: the `"fit"` phase stops after the module's `profileFromLedger` event, since such a job never runs the fit.

* `makeELFs()` without `x` builds the ELFs from `ELFtemplateRaster(destinationPath)`, the template the fireSense modules pass, so `plotELFs()` draws the same ELFs they use. `fireSenseCloudParametersMap()` draws Canada from the same template. scfmutils is no longer used.

* Two new spread links with a lower asymptote `L` (`spreadLowerAsymptoteMin` (0.001) `<= L <= spreadProbFloor`: with 0, a fire under its `minSize` could retry for about 1 / p generations; `checkLinkParams()` checks it): `"powerLawSmooth"` (`powerLawSmoothLink()`) is the power law for `x >= 0` and, for `x < 0`, falls from `spreadProbFloor` to `L` and never below it; `"richards"` (`richardsLink()`) is a generalized logistic between `L` and `pc`, with a fixed `nu` (0 is Gompertz) and `B = 1 / spreadPowerLawGamma`, and does not use the power law's `gamma` or its calibration. The `"powerLaw"` link treats `spreadProbFloor` as `p` at `x = 0` with no lower asymptote: for `x < 0` it falls to 0, so cells with a low linear predictor cannot burn and escaped fires stop early in low-spread years. It is unchanged, and the docs now say so. `.objfunSpreadFit()`, `runDEoptim()`, `spreadProbFromCovs()`, `logisticAll()`, `spreadProbGates()` and `spreadFitValidationData()` take `link` of `spreadLinearLinks`, `lowerAsymptote` and `richardsNu`; the gates use `L` as their lower bound with the new links. New: `linearLinkPars()`, `linearLinkProb()`, `spreadLinearLinks`, `spreadLinkParNames`, `spreadRichardsNu`, `spreadFitLowerAsymptoteTxt` (`"lowerAsymptote_spread"`) and `spreadFitRichardsNuTxt` (`"richardsNu_spread"`). `powerLawOmitArgs()` also leaves out `lowerAsymptote` and `richardsNu` for the old links, so their cache keys do not change. `wholeLandscape = TRUE` works with every link of `spreadLinearLinks`. Needs a SpaDES.tools with `spreadCpp(link = "powerLawSmooth" / "richards")` for `wholeLandscape`.

* New constant `coreFractionTxt` (`"coreFraction"`), the column of the ignition covariates that holds the share of a coarse pixel in the ELF's core (made by fireSense_dataPrepFit, used as a weight by fireSense_ignitionFit). `rescaleCovariates()` leaves it unscaled, as it does `ignitions` and `escapes`: it is an exposure, not a covariate.
* `harmonizeBufferAndPoints()` no longer drops the fire id column when it ends in `y` or starts with `x` (such as `.poly`) while moving a centroid off a non-burnable pixel, which made `hindcastObserved(coreStart = TRUE)` fail with a missing `foo` column. It now drops only the coordinate and geometry columns. The function was defined twice (`cleanUpPolyCentroids.R` and `harmonizeBufferAndPoints.R`); the duplicate file is removed.

* `climateCovRanges` has fixed ranges for summer maximum temperature (`Tmaxsm`, 0-10 degrees C) and summer precipitation (`PPTsm`, 0-100 mm), so a spread fit can use either as its climate covariate (provisional values, like the others).

* One rule for which cells are an ELF's core, `inELFCore(x, coreRaster, coreIs = c("ELF", "mask"), grid)`, for points or cell numbers, used by `fireStarts()`, `escapeFireSet()`, `escapeIgnitionPoints()`, `hindcastObserved()` and `hindcastSimulated()`. `coreIs` says what a numeric raster is: a one-ELF raster (`"ELF"`: core 2, buffer 1) or a core mask (`"mask"`: core above 0), which its values cannot tell apart. A categorical raster, the multi-ELF `rasterToMatchLargeELF`, is core wherever it has a label. Before, `fireStarts()` made no start of such a raster a core start, `hindcastSimulated()` gave `NA` counts on it and `hindcastObserved()` left out the ELF coded 0. `hindcastObserved()` and `hindcastSimulated()` take `coreIs` (default `"mask"`, as before), so a one-ELF raster can be given without its buffer counting as core. `fireStarts()`, `escapeFireSet()` and `escapeIgnitionPoints()` take `coreIs` (default `"ELF"`, as before) instead of `coreValues`.
* `checkEscapeDefinition()` checks a table of ledger rows, one per ELF: rows without a definition are skipped and the error names the ELF (`polygonID`). `escapeDefinition(escapeSizeHa = NA)` is the definition of a fit made before one was recorded, which `checkEscapeDefinition()` does not check. `escapeDefinitionOf(sim)` is the escape definition of a SpaDES run: the module's `escapeSizeHa` and `fireCauses`, after `SpaDES.core::paramCheckOtherMods()` has checked that the other modules agree. `escapePolys()` is exported: the polygons of an escape definition's size and causes, so a module selects them with the rule `escapeFireSet()` uses instead of filtering again.
* `hindcastObserved(coreStart = TRUE)` snaps each fire's centroid once: an escape's start is its polygon's start among all the year's fires, as its area is counted, not snapped again with the escapes alone. The two differ only for an escape whose centroid lies on a pixel of another fire of that year (`harmonizeBufferAndPoints()` then leaves it there). `hindcastObserved()`'s two paths build their counts with one function. `escapeFireSetDeps()` lists the new functions, so caches keyed on it re-run once.
* `spreadRandomEffectArgs(lower, wholeLandscape)` gives the spread objective's random-effect arguments from the fit's bounds, as `runDEoptim()` does (`fitFireSpreadSD` only when fitted, so other fits keep their cache keys); `fireSpreadSDTxt` and `yearSpreadSDTxt` are exported.

* One definition of an escaped fire and one set of fire starts for every part of fireSense (new `R/escapeFireSet.R`). `escapeDefinition(escapeSizeHa, fireCauses)` is the definition (a polygon of those causes whose whole size is at least `escapeSizeHa`, default `fireSenseEscapeSizeHa`, 50), as the one-row table a fit stores in its ledger; `checkEscapeDefinition()` stops when a ledger row's differs from a run's (a row without one is not checked). `fireStarts()` gives every fire polygon its start, the centroid moved to the nearest burnable pixel of the fire by the functions `harmonizeFireData()` uses (or the spread fit's own starts), with its whole burnable area and whether the start is in the core (`rasterToMatchLargeELF == 2`); `escapeFireSet()` does so for the escapes. `escapeIgnitionPoints()` gives the ignition and escape models their data: NFDB points that start in the core, with the point matched to an escape polygon replaced by that fire's start, and an unmatched core-start escape added at its start, so a fire is never counted twice. `escapeFireSetDeps()` lists their functions for `Cache(.cacheExtra =)`.
* `hindcastObserved()` and `hindcastSimulated()` take `coreStart` (default `FALSE`, unchanged): with `TRUE` only fires that start in the core count, each at its whole extent (core and buffer), and escapes are core-start escape polygons, one each, with no cap by ignition points. Buffer-start fires are not counted at all.
* `ignitionPolygonPairs()` takes `sizeCol` and `causes` (defaults unchanged), so escape polygons can be judged on the whole fire's size and of the escape definition's causes. `escapedFires()`, `escapedIgnitions()`, `ignitionPolygonPairs()` and `polygonIgnitions()` share their code with the new functions; their results are unchanged, but `fireSense_dataPrepFit`'s `prepIgnitionFitData`, `prepEscapeFitData` and `prepSpreadFitData` events, which put them in `.cacheExtra`, re-run once.
* A per-fire random effect in the spread objective: `par` may end in `fireSpreadSD` then `yearSpreadSD` (`spreadRandomEffectTxt`), and `.objfunSpreadFit(fitFireSpreadSD =)`, `runDEoptim()` (from the names of `lower`) and the re-score pass it on. In each replicate every fire draws its own offset of the linear predictor, on top of the year's, so fires of one year can differ in how readily they spread. Only with `wholeLandscape = TRUE` (an error otherwise). With an sd of 0 no random number is drawn and the objective is identical; a fit without `fireSpreadSD` keeps its cache keys. Needs SpaDES.tools with a per-fire `spreadCpp(linkOffset =)` (PredictiveEcology/SpaDES.tools#156).
* `spreadFitValidationData()` splits `par` with the objective's own `splitSpreadPar()`, so it also drops a fitted `fireSpreadSD`.
* `spreadFitValidationData()` takes `fitFireSpreadSD` and `wholeLandscape` and gives them to the objective and to the split of `par`, so a whole-landscape fit with a fitted `fireSpreadSD` can be checked: an unnamed `par` was split without its `fireSpreadSD`, which was then read as a coefficient, and `wholeLandscape` was not a named argument.

* `.objfunSpreadFit()` and `runDEoptim()` take `wholeLandscape` (default `FALSE`): with `TRUE`, and the whole landscape's covariate tables as `annualDTx1000`/`nonAnnualDTx1000`, every fire spreads on the whole landscape with no buffer edge, so no fire is cut. Fits that match area inside the buffers burned 1.2-1.4x the observed area when run unbounded, because a cut fire was scored at its truncated size. The linear predictor is computed once per year and the spread probability only on the cells a fire reaches (`SpaDES.tools::spreadCpp(link = "powerLaw")`, same doubles as the full vector), so an evaluation takes 0.6-1.2x the time of a buffered one before the gc change below (0.9-2.0x after it). Needs `link = "powerLaw"`; not with `penaliseRunaways = TRUE`. With `FALSE` results and the fit's cache keys are unchanged. Needs SpaDES.tools >= 2.2.0.9002.
* With `gateRefusal = "simulate"` the spread-probability gates (`spreadProbGateTest()`) decide nothing, so `objFunInner()` no longer runs them, prints no gate lines at `verbose > 1`, and its plots leave out the gate panel. The probabilities they read are computed only when `returnSims` asks for `pSummary`; on the whole landscape the year's per-pixel spread probability is otherwise not computed at all. Results are identical.
* The buffered objective no longer calls `gc(full = FALSE)` before each replicate: evaluations are 1.4-1.7x faster and peak worker memory 6-20% higher (ELFs 14.3, 11.3, 6.6.2); results are identical.
* `runDEoptim()` warns when fitted ignitions lie outside every buffer of their year: the buffered objective has no spread probability there, so such a fire cannot spread except by a jump (9 of 622 ignitions on ELFs 6.6.2, 14.3 and 11.3).
* `runDEoptim()`'s final-population re-score, coefficient profile and simulated members are cached with the digest of the data shipped to the workers, as the fit already was (`R/DEoptim_fns.R`); before, a new fit on other data found the old data's re-score. Their cache keys change once.

* `plotELFs(which = , metrics = )` no longer fills the `which` ELFs with `fill` over their metric colours: `fill` now goes only on `which` ELFs without a value. fireSense_summary's NRV map passes both, and came out solid green beside a correct colour bar.
* `plotELFs(metrics = )` draws its colour bar in a strip added right of the map, not over the map's bottom-right corner, where its title ran over the 6.4 label and off the edge. A label moved off its ELF stays out of that strip.

* `runDEoptim()` passes all of `libPath` to `clusters::clusterSetup()` (it cut it to `libPath[1]`, `R/DEoptim_fns.R`), so workers, and remote hosts, get a stable library behind a dev library (clusters PR 69). The default is `.libPaths()`. `libPath` was and is not in the `Cache()` key.

* New optional `"crps"` term `crpsTopShare()`, weight `crpsWeights$topShare` (default 0: left out). It scores the logit of the share of the area burned by the 10 largest fires (pooled over fit years) against the observed share, so it is scale-free and separate from `totalArea`. `crpsWeightsDefault()` gains `topShare = 0`, and `returnTerms = TRUE` gains `crpsTopShare` (`NA` without `"crps"`).

* The `makeELFs()` real-ecostratification test checks the core size of each ELF (within one cell) instead of a digest of the maps, which changed with the installed terra (1.9-46 vs 1.9-50 differ by one cell in every map's size). terra (>= 1.9-50) is now required, so every machine makes the same ELF maps.

* `plotHistoricFires()` sums the observed annual area burned over all fires, as the simulated series does, not only over fires larger than `pixelSize`; escapes count fires larger than one pixel (`pixelSize` is in metres, so `pixelSize^2 / 1e4` ha, not `pixelSize` ha) on both sides.
* `plotHistoricFires()` draws every replicate (thin lines) and their median (bold) against the observed series, instead of the first replicate only, and no longer puts "rep 1" in the title. `plotBurnSummary()` plots the median, not the mean, fire size per year and titles its x axis "Simulation year".
* `plotELFs()` takes `metricCol`, `metricTitle` and `metricRange`: the colours, legend title and fixed value range (e.g. `c(0, 100)`) of the `metrics` it maps. `plotFires` still sets its own colours and title, where these are `NULL`.

* `runJob(ledger = , scenario = )` records each uploaded run in a `reproducible::CacheGeoLedger()`, with the unbuffered ELF (`studyAreaELF`) as its polygon, so the `simListArchive` module can find it by study area. The default `ledger = NULL` records nothing.

* `phaseEvents("inputs")` stops before `fireSense_spreadFit`'s `run` event, not before `estimateThreshold`, which the threshold-calibration removal took out of the module: an inputs-only job would have gone on to fit.

* **Breaking:** the `"SNLL_FS"` test and the `"SNLL"` test are removed, with the first-block early stop that went with them. `tests = "SNLL_FS"` (or `"snll_fs"`, or `"SNLL"`) in `.objfunSpreadFit()` and `runDEoptim()` stops with a message. `tests` defaults to `"crps"` in both (`runDEoptim()`'s was `c("SNLL", "adTest")`). Removed: the `thresh` and `pruneAbove` arguments (`runDEoptim()` no longer takes `thresh`; `.objfunSpreadFit()` warns once if it is given `thresh`, and ignores `pruneAbove`, which `clusters::DEoptimIterative()` still sends), the `SNLL_FS`, `firstBlockPerFire` and `bailed` fields of `returnTerms = TRUE`, `kernelLogScore()`, `sizeWeight()` and `sizeLik = "kernel"`; `termsInDEoptim()` loses its `thresh` argument. `weighted` now only picks the constant of `adWeight = "auto"`, and `sizeLik` the annual-area term's likelihood and that constant. A `"crps"` fit scores the same as before, but the objective's code changed, so every cached DEoptim generation and fit has a new key: refit. A `"crps"` fit's log line now reports the share of cut replicates.

* `plotELFs()` labels the ELFs given in `which` "selected" in its legend, not "ELFs" followed by their codes. The legend lists only what is drawn on the map: a category with no ELF in it, or filled with `NA` (e.g. `arcticFill = NA`), has no entry.

* `latestSpreadFits()` and `latestIgnitionFits()` with `suffix = ""` (the default, so the modules' `fitFileSuffix = ""` and `"latest"`) read every ledger file of the current model tag, whatever its suffix, newest first by the last 8-digit date (`yyyymmdd`) in the suffix; files without one are older, and ties go by modified time (new `ledgerFileOrder()`). They read only unsuffixed files, by modified time, so a new user got fits weeks old. A non-empty suffix still reads only its own files. New `spreadFitLedgerFolder(testing = TRUE)` / `ignitionFitLedgerFolder(testing = TRUE)`: the ledger folder's `"testing"` subfolder, for experiment fits, which `"latest"` over the main folder never reads (`drive_ls()` does not recurse).

* Moved from `fireSense_dataPrepFit`, so `fireSense_burn` can give non-escaped ignitions their sizes in a run without it: `nfdbFirePoints()`, `pointsOfCauses()`, `dropRepeatedFirePoints()` and `nonEscapedFireSizes()`. New `nfdbFirePointsOfCauses()`: the study area's NFDB fires of some years and causes, one row per fire (what `fireSense_dataPrepFit` makes `ignitionFirePoints` with).

* Moved from `fireSense_dataPrepFit`, so `fireSense_dataPrepPredict` can read stored fits in a run without it: `readSpreadFitLedger()` (the SpreadFit ledger rows whose polygons intersect a study area, chosen by `reproducible::CacheGeo()`), `defaultClimateVariablesForFire`, `climateNAnames()`, `fireClimateLayers()`, `addFitClimateVariables()` and `canClimateProjectedYears()`. New `spreadFitClimateVariables()`: every climate variable the ledger rows' fits use; new `addFitClimateVariablesForFire()`: the fire models' climate variables with those (what `fireSense_dataPrepFit`'s `Init()` did inline). `fireClimateLayers()` requests no historical climate when `historicalYears` is empty, as it already did for projected climate.

* `makeFireSenseLCC()` returns its `lcc` as an integer raster (written as `INT2S`). It came back as doubles, which `LandR::defineFlammable()` refuses ("LandCoverClassifiedMap must be an integer"): `fireSense_dataPrepPredict` stopped in `.inputObjects()` in a run without `fireSense_dataPrepFit`, which converts the map itself. The cached result of `makeFireSenseLCC()` is rebuilt once.

* `resolveDoFit()`: a `doFit` of `FALSE` now yields to a deprecated alias (`refitExisting`, `stopIfNoPreRunFit`), because `FALSE` becomes the default of `doFit` in `fireSense_spreadFit`, `fireSense_ignitionFit` and `fireSense_dataPrepFit` and so cannot be told apart from an unset `doFit`. `NA` and `TRUE` still win over an alias. `mustFit()`'s error says that `FALSE` is the default (predict only) and how to fit (`doFit = NA` or `TRUE`); its new argument `fitFileSuffix` puts the ledger searched in that error.

* `SIZE_HA` is the one fire-size column, as in `fireregimetools`. `plotHistoricFires()` takes `sizeCol = "SIZE_HA"` (as `escapedFires()` does) and uses that one column both to keep escaped fires and to sum the area burned, where it needed both `SIZE_HA` and `POLY_HA` and failed with "object 'POLY_HA' not found" on `fireregimetools` polygons. `getFirePolygons()` also writes `SIZE_HA` (equal to `POLY_HA`).

* `.repOutputFiles()`, used by `plotBurnSummary()`, `plotCumulativeBurns()` and `plotHistoricFires()`, finds the replicate folder with `SpaDES.core::dirnamesFromSet()` instead of its own `rep<N>` regex, so bare-number replicate folders (`out/6.4/NRV/370/16/`) work, and so does `fireSense_summary` multi mode on that layout. Needs SpaDES.core >= 3.2.1.9057 (PredictiveEcology/SpaDES.core#515).

* New `spreadFitLedgerInputs()` and `spreadFitLedgerInputLists()`: the per-ELF species, fuel and climate inputs (harmonized `sppEquiv`, colours, non-forest and missing land-cover groups, climate variables) of each SpreadFit ledger row, and the five per-ELF lists `fireSense_dataPrepPredict` reads. Moved from `fireSense_dataPrepFit`'s `Init()`, so `fireSense_spreadFit` can rebuild them after it writes its row; a fit followed by prediction in the same run stopped with "sppEquivs has no entry for ELF(s)" when the ELF had no earlier fit but its neighbours did.

* New `runJob(sim, elf, phase, fitQueue, afterQueue, diagFile, rprofPrefix, uploadDir, hindcast)`: the end of the FireSense project script `global.R`, moved into the package. It copies the `setupProject()` result, sets the phase's event barriers, skips an `"inputs"` job that the fit queue has claimed (`SpaDES.project::queueSkipForFits()`), makes a `"fit"` job wait while the inputs queue is building its ELF (`SpaDES.project::queueWaitWhile()`), sources `diagFile`, profiles with `Rprof()` when `rprofPrefix` is set, runs `SpaDES.core::simInitAndSpades2()`, and, for a `"all"` job that is not a hindcast, uploads the simList to `uploadDir` (`SpaDES.project::outSaveTarUpload()`; a failed upload only warns). `phase` defaults to the `phase` parameter of `fireSense_spreadFit`, else `"all"`. `SpaDES.project` and `googlesheets4` are in Suggests; the queue helpers need the `SpaDES.project` that has them.
* New `hindcastSetup(year, step = 0.001, allSets = FALSE, ignitions = NA)`: what a hindcast job changes in a `setupProject()` call, moved out of the FireSense project script `global.R`. It returns `times` (`year` to `year + 9.5 * step`, or `19.5` with `allSets`), `modules` (`canClimateData`, `climateYear`, `fireSense`: no vegetation or summary modules) and `params` for the six modules, which set their differently named interval parameters (`fireTimeStep`, `.runInterval`, `hindcastInterval`) to `step`. Merge `params` with `Require::modifyList2()`.
* New `fireSensePhases` (`c("all", "inputs", "fit")`) and `phaseEvents(phase, validates = FALSE)`, the `events` list of `SpaDES.core`'s `.stopBefore`/`.stopAfter` barriers for a phase: `"all"` has none (`NULL`); `"inputs"` builds every input and cache and stops before `fireSense_spreadFit`'s `run` and `fireSense_dataPrepPredict`'s `getClimateRasters`; `"fit"` stops after `run` (after `crossValidate` when `validates`) and before `getClimateRasters`.
* New `defaultDataYears()` and `scanfiV2Years`: the vegetation years a fit uses by default, every SCANFI V2 year (1985, 1990, ..., 2025) strictly before the last of `defaultFireYears()` (a data year needs a fire year after it), so 1985 to 2020 with historical climate to 2024. `scanfiV2Years` repeats LandR's unexported `.scanfi_v2_years`; keep them in step. `fireSense_dataPrepFit` will take its `dataYears` default from `defaultDataYears()`, as it does `fireYears`.
* `spreadFitWorkerMemoryGB` is 9 GB, not 14 GB, so a GPSC node of 450 GB holds 40 spread-fit workers (it held 32). Measured peak resident memory per worker: median 4.5 GB, 90th percentile about 6.5 GB; a fit's own record replaces it after its first chunk.
* `ELFfireOverlay()` decides which fire polygons lie wholly inside a zone with the zone as the prepared (first) geometry of `terra::relate()`, using `"contains"` instead of `"within"`. The result is the same, but a very fragmented zone (hundreds of thousands of vertices) took minutes per year instead of a second.

* New fixed curvature exponent `powerLawShape` (`shape` in `powerLawLink()` and `logisticAll()`; default `spreadPowerLawShape`, 1) for the `"powerLaw"` spread link: `p = pc - (pc - floor) * exp(-sign(x) * abs(x / gamma)^shape)`, then `pmax(., 0)`. With `shape > 1` a moderate `x` gives a lower `p` and a large `x` gets closer to `pc`, so extreme pixels and years can burn large without the medium ones burning too much. It is threaded wherever `powerLawGamma` is (`spreadProbFromCovs()`, `.objfunSpreadFit()`, `spreadProbGates()`, `spreadFitValidationData()`, `runDEoptim()`). At the default 1 the link is the old one, and `powerLawShape` is left out of `runDEoptim()`'s cache keys (and of the keys of other links, `powerLawOmitArgs()`), so existing cached fits are reused. New `spreadFitPowerLawShapeTxt` (ledger column `powerLawShape_spread`).

* `scoreFireSizes()` also scores single simulated runs (a `member` x `rep`): the median, 2.5-97.5% range and observed rank of total area burned and of the 10 largest fires, as simulated over observed (`areaRun_*`, `top10Run_*`, `nRuns`), so an in-sample check no longer rests on mean sizes. The existing columns are unchanged.

* The `tests = "crps"` spread objective has an annual-area term: new weight `crpsWeights$annualArea` (default 0, so existing fits and objective values are unchanged) times `crpsAnnualArea()`, the mean over fit years of the CRPS of each year's log area burned (one total per replicate) against the observed area of that year. `crpsTotalArea()` pools the years, so a fit that burned the mean every year scored well. `crpsSizes` from `objFunInner()` carries a `year` column; with `verbose > 1` the term prints as `crpsAnnualArea`.

* `ELFsNotFitted()` also leaves out ELF `8.1_2`, reason "Mostly farmland" (Eliot, 2026-10-30): 55% of its cells are SCANFI no-data farmland, and its spread calibration gave a runaway threshold (p50 0.366, R² 0.59) above `spreadPowerLawPcBounds`, where the 45 other ELFs have 0.254-0.298, so its phase 1 stopped in `powerLawPcBounds()`.

* New `fireSenseFireCauses` (`c("natural", "unknown")`) among the shared defaults: the one default of `fireCauses` for `fireSense_dataPrepFit`, `fireSense_summary` and `fireSimulator_validation`, so the ignition, escape and spread models and the observed record count the same fires. `hindcastObserved()` and `ELFfireCounts()` keep `fireCauses = NULL`.

* The spread objective collects garbage once per replicate (`gc(full = FALSE)` in `objFunInner()`), so a DEoptim worker's peak memory is lower: on ELF 12.1_2 the worker's peak (VmHWM) fell from 5.5-5.7 GB to 4.7 GB, with the same time per evaluation (median 78 s against 76 s, on a loaded host) and identical objective values.
* `fewFireELFs()` and `ELFfireRates()` (and so `plotELFs()` when it counts fires) run `reproducible::preProcess()` once per fire-record archive per call, not two or three times: the NFDB and NBAC shapefiles are resolved once in `.ELFfireData()` and passed down. The loaded records are now cached by `Cache()` on the release (the shapefile's name), the loader and the years and study area, instead of by `prepInputs()`, so the first call after this change reloads them once. Counts are unchanged.
* New spread objective `tests = "crps"` in `.objfunSpreadFit()` and `runDEoptim()`, off by default (the default objective's values are unchanged). Proper, smooth scores: the CRPS of each fitted fire's replicate sizes against its observed size on the log scale (summed over fires; a cut replicate counts as at least the observed size), the pooled `adTest`, `areaDist`, the CRPS of the log total area burned over all fit years, and the CRPS of the 10 largest fires (observed and replicates sorted, one CRPS per rank, all fires if fewer than 10). No annual-area term and no early stop. Weights are the new argument `crpsWeights` (default `crpsWeightsDefault()`: 1, 0.34, 2.6, 164, 16.5, from the 2026-10-28 profile on ELFs 6.6.2, 14.3 and 11.3, "W3"; 100 replicates were the best trade of smoothness against cost). `returnTerms` reports `crpsFire`, `crpsTotalArea` and `crpsTop10`. New argument `gateRefusal` (`"minLik"`, default, as before; `"simulate"` simulates and scores a year that fails `spreadProbGateTest()` instead of scoring it as refused), usable with any objective. Both are passed by `runDEoptim()` to the fit and the re-score and add nothing to the fit's cache key at their defaults.
* New `fireCauseCodes()`: the one table of which NFDB `CAUSE` and NBAC `FIRECAUS` values are natural, unknown, human or other (NBAC spells unknown "Undetermined"), shared by fitting and validation. `hindcastObserved()` and `ELFfireCounts()` take `fireCauses` (cause groups, default `NULL`): it sets their natural causes from the table, so a hindcast can score the causes `fireSense_dataPrepFit`'s `fireCauses` fitted. Defaults unchanged (NFDB L, N; NBAC Natural).

* `climateRasterToDataTable()` with `Index` now reads only the cells of `Index` from the rasters, not every cell of every layer, so it no longer builds a table the size of the whole ELF. `Index` is the list of `data.table`s of buffer `pixelID`s named by year layer that its documentation described (`fireSense_dataPrepFit`'s `fireBufferedListDT`), and only those year-and-pixel pairs are returned; a vector of `pixelID`s still keeps them in every year. The table layout and values are unchanged, and without `Index` every cell is returned as before. On a 13 million cell, 39 layer raster with 20,000 buffer pixels a year the peak memory fell from 20.7 GB to 3.3 GB (identical rows).

* Faster yearly prediction, same results. `fireSenseCovariatesCreate()` made a raster layer per non-forest class every call (twice a simulated year) and used only the `youngAge` one; it now builds that layer as a vector (0.36 to 0.08 s a call on the 11.3 NRV state, identical values), and `calcNonForestYoungAge()` no longer adds temporary columns to `landcoverDT`. `fuelCovsToCoarse()` and `prepare_FuelCovsCoarse()` take an optional `static`, made by the new `fuelCovsStatic()`, which holds the mask and non-flammable pixels that do not change from year to year (about 0.19 s a call saved); it is used only if its `pixelID`s, template cells and geometry, and `fact` match the call's, otherwise it is rebuilt. `prepare_FuelCovsCoarseByYear()` makes it once for all its years. Both return the `static` they used (rebuilt when it did not fit) as the attribute `"static"` of the result, so a caller keeps it without checking it again; the guard is exported as `fuelCovsStaticIsFor()`. Callers that do not pass `static` behave as before.

* `hindcastObserved()` counts observed area burned, fire sizes and fires of at least `escapeSizeHa` on the burnable pixels of the core (new argument `flammableRTM`), because the simulation burns only those. It counted whole polygons: on ELF 10.3.1_2 only 46% of the observed area is on burnable pixels. The polygon values are kept as `areaBurnedHaPolygon`, `areaBurnedHaAllCausePolygon`, `nFires50Polygon`, `nFires50AllCausePolygon` and `sizesPolygon`. `escapes` is unchanged (the escape model's polygon definition). Without `flammableRTM` every core pixel counts as burnable, with a warning. New constant `burnableHaTxt` (`"BURNABLE_HA"`), the column of `spreadFirePoints` that `fireSense_dataPrepFit` fills with each fire's burnable area and `fireSense_spreadFit` uses as its target size.
* `ELFsNotFitted()` also leaves out ELF `10.3.1_2`, reason "Mostly farmland": 82% of its core is SCANFI no-data farmland, which fireSense treats as non-flammable, and only 46% of its observed burned area is on burnable pixels (Eliot, 2026-10-27). Like the Arctic and the Prairie grassland, it is never fitted or predicted.

* An escape is now an ignition that became a burned-area polygon of at least the escape size, not an NFDB point whose reported size reached it (Eliot, 2026-10-25: "The escape model is about the transition from point to polygon"). New exported `ignitionPolygonPairs()` matches ignition points to same-year fire polygons of at least `escapeSizeHa` and larger than one pixel (the polygons `escapedFires()` keeps, the fires the spread model is fitted to), a point inside a polygon or within `maxDistM` (default 1000 m) of its edge, because NFDB locations are often rounded to 0.01 degree. New exported `escapedIgnitions()` marks one escape per polygon (points inside before points near, then the largest `SIZE_HA`). New exported `polygonIgnitions()` returns an ignition for each natural-cause polygon that no point matches, at the fire's start point as the spread fit has it (the polygon centroid that `harmonizeFireData()` moves to the nearest burnable pixel of the fire); bound to the ignition points, it is counted as that polygon's escape. `fireSense_dataPrepFit` builds the ignition and escape data with these, and `hindcastObserved()` counts its `escapes` (and the points' `escaped`) with `escapedIgnitions()`, so the hindcast's observed escapes match the fit. `ELFfireCounts()` keeps the reported-size rule as a proxy for the ELF gate, which has no polygons on a cache hit. On ELF 6.6.1's core, 1986-2024, there are 55 escapes (52 from NFDB points, 3 from added polygon ignitions) where NFDB points of 50 ha or more gave 61; 6.6.2: 90 (83 + 7) where they gave 98. Ignition and escape fits change: refit with a new `fitFileSuffix`.

* Fixed: `ELFtemplateRaster()` rewrote `rastTemplate_Canada.tif` in `inputPath` on every call. Runs of one ELF share that folder, so a run reading the template while another rewrote it read only `NA` cells, and `fireSense_ELFs` failed with `[trim] only cells with NA found` (6.6.1 hindcasts, 2026-10-25). The file is now written through `Cache()`: once per file, URL and remote version, under the cache lock, and later calls read it.

* New `tests = "pitAD"` in `.objfunSpreadFit()`: a rank-based Anderson-Darling term that does not depend on the fit buffers. Each fitted fire's observed size is ranked among its own `Nreps` replicates (internal `pitMidRank()`: the share of replicates smaller, ties and cut replicates that stopped below the observed size counted half, a cut replicate that passed it counted larger), and those ranks are scored against Uniform(0, 1) (internal `adUniform()`), weighted like `"adTest"` (`adWeight`, "auto" by default). It can replace or join the pooled `"adTest"`. `returnTerms` reports it as `pitAD`.

* The spread objective is the one from before #183 again (hindcasts: the per-fire kernel log score did not reduce over-burn, and size weighting made it worse), with #183's other changes kept. Restored, with their old defaults: the per-fire size likelihood (`sizeLik = "kde"`, `sizeLikDf`, `adWeight`, `sizeLikT()`), the pooled Anderson-Darling term (`tests = "adTest"`), the annual-area term (`yearAreaWeight`, `yearAreaNLL()`), the area-weighted size-distribution term (`areaDistWeight`, `areaWeightedCvM()`), internal `pooledFireSizes()`, and `runDEoptim()`'s default `tests = c("SNLL", "adTest")`; the arguments for them no longer warn. Kept: the m4 `multiplier()` defaults, `harmonizeFireDataDeps()` including `multiplier()`, the open-edge rule (`bufferOpen()`, the `open` column of `addBufferEdge()`; a replicate that burns an open pixel of any buffer of its year is cut: no density in the per-fire likelihood, scored at the size it reached by the other terms; `penaliseRunaways = TRUE` stops a fire at the first open pixel of its own buffer), and the per-fire early stop (`returnTerms` reports `firstBlockPerFire`; `thresh` is per fire). `runawayEdgeFrac`, `runawayEdgeMin`, `runawaySize` and `runawayBufferMultiple` stay ignored. `kernelLogScore()` stays as one choice of the per-fire term, `sizeLik = "kernel"`, not the default; the `"auto"` weights and the annual-area term then use the `"kde"` ones. Every spread fit's objective changes: refit.

* `nThreads()`, the thread budget for `xgboost` training, is now `min(8, max(2, floor(cores - load)))`, with `load` the 1-minute load average from `/proc/loadavg` (0 where unreadable): training gets 2-8 threads by default, based on free cores. It was cores divided by every `exec/R` process on the host, which is 1 on any busy host. Set `options(fireSense.nThreads = N)` to override. The package-load default of one global `xgboost` thread is unchanged.
* Fixed: every R worker started one OpenMP thread per core (80 on mega) when it read saved `xgboost` boosters: `readRDS()` of the ignition-fit ledger took 110 s of CPU in 2.3 s, and 26 hindcast workers did it at once (load 105). Loading fireSenseUtils now sets `xgboost`'s global `nthread` to 1 (`setXgbThreads()`), so restoring boosters and `predict()` run single-threaded (0.2 s). Override with `options(fireSense.nThreads = N)` set before loading. Other packages that use `xgboost` manage their own threads. New `nThreads()` is the thread budget for training: `getOption("fireSense.nThreads")` if set, else cores divided by the R processes on the host (at least 1); fitting code passes it as `nthread`.

* Fixed: `makeELFs()` failed with `[subset] no (valid) layer selected` when its ecoprovince raster came from the cache. A raster read back from a `.tif` names the first column of its categories `value`, not `ID`, and the ecoprovince names were looked up by `$ID`, so every layer was named `NA`. The first column is now used, whatever its name.

* Fixed: ELF cores overlapped and left gaps. `mergeAndSplitRas()` gave a multi-polygon ecoprovince (1.1, 1.2, 2.6, 2.7, 6.1, 7.2, 9.1, 10.2, 13.2, 13.3) the cells of its convex hull, its neighbours' included: 13.1 lay 96% inside 13.2.2, 2.4 wholly inside 2.7.1, and 58% of 10.2.1 inside 10.3.x; nationally 36,044 cells were in two or more cores. And `bufferOut()` drew each core on the ELF's own projection and projected it back, which shifted its edges by a cell, leaving 8,045 cells in no core (the stray pixels along a merged ELF's old border). Each core is now exactly its own province cells; the projected layer gives only the buffer ring. 1.2.1, 1.2.2 and 2.3.3 are gone: they were hull cells outside the SCANFI land template only (1.2 is now its Labrador part, `1.2`). The Arctic ELFs are not fitted, and the rebuilt merge plan has the same merged names and skips, so no fit changes name. `makeELFs()` now keys its `mergeAndSplitRas()` cache on that function's code. The national list changes only when `fireSense_ELFs`' `ELFversion` does.

* `plotELFs()` no longer fills merged ELFs; they are labelled with their merged name (e.g. `10.3.1_2`), as before. The `mergedFill` argument is removed. Each label now sits on a point inside its ELF (`terra::centroids(inside = TRUE)`). "Not fitted" is now light grey and "not enough fires" a darker grey. New `plotFires = "number"`, `"density"`, `"area"` or `"proportion"` fills the cores with the mean natural ignitions, natural ignitions per 100 km^2 of core, area burned (ha) or proportion of the core burned per year, green (less) to red (more), from new `ELFfireRates()`, which counts fires in each core only and sums a merged ELF's members. `fewFireELFs()` and `ELFfireRates()` read the fire records through one internal function, so the clipped NBAC polygons are cached once for both.

* Fixed: `makeFireSenseLCC()` with `lccSource = "SCANFI"` did not pass its `destinationPath` to `LandR::prepInputs_CWIM()`, so the 5.4 GB national wetland map was downloaded into the working directory instead of the run's input folder (the same defect as PredictiveEcology/Biomass_borealDataPrep#144). Needs LandR >= 1.2.0.9060 (`prepInputs_CWIM()` with `destinationPath`). The cached land-cover step recomputes once per study area and year, as the function's code is part of its cache key.

* The Prairie grassland ELFs (ecoprovince 10.2: `10.2`, `10.2.1`, `10.2.2`) are left out of fitting permanently, like the Arctic ones (ecozones 1 and 2); they failed in `calibratePowerLaw()` (Eliot, 2026-10-20). New `ELFsNotFitted()` returns the ids left out, named by the reason, from one table of patterns that `runELFs()`, `fewFireELFs()`, `ELFmergePlan()` (neither merged nor partners) and `plotELFs()` ("not fitted (Prairie grassland)") all use. `ELFsArctic()` still returns only the Arctic ids.

* `makeFireSenseLCC()` caches its base land-cover step (LandR's SCANFI or NTEMS crop, mask and forest-land update, ~10 min per study area and year) on its own, keyed on that step's arguments and the code of the functions it reaches (new internal `.baseLCC()` and `.baseLCCDeps()`, the first part of `makeFireSenseLCCDeps()`, which returns the same list as before). Before, it was cached only as part of the whole function, so any change to the later dominant-flammable step, or to `nonflammableLCC` or `flammabilityThreshold`, redid it. The first run after this computes it once more.

* `latestSpreadFits()` and `latestIgnitionFits()` work with no internet (a compute node). Each ledger file is read with `reproducible::CacheGeoRead()` (downloaded only if it changed; the local copy when Drive cannot be reached), replacing the package's own md5 check and download. The folder's file list is saved as `.ledgerListing_<folder id>.rds` in `destinationPath` and used when Drive cannot be reached (`reproducible::isConnectionError()`). Any other Drive error is raised as before. Needs reproducible >= 3.2.1.9075.

* Fixed: `mergePreparedCovs()` left the fuel and land-cover rasters out of the `stackAndExtract` cache key, so a change to them alone (e.g. `fuelCovsToCoarse()`, #172) reused the old ignition-fit table. The key now includes their values. Ignition and escape fits made since 0.2.3.9111 still have the cells #172 meant to restore dropped, and must be redone.

* New exported `yearEffectMultiplier()` and `yearEffectSD()`: the year effect on an expected count (ignitions, escapes). `fireSense_burn` gives each simulated year one `z ~ N(0, 1)`, shared by spread, ignitions and escapes, and multiplies the ignition and escape means by `yearEffectMultiplier(sd, z) = exp(sd * z - sd^2 / 2)`, which has mean 1 over `z`, so the long-run mean is kept. `yearEffectSD()` is the matching method-of-moments estimator from yearly observed and predicted totals, with the Poisson sampling variance removed (`exp(sd^2) - 1 = sum((O - mu)^2 - O) / sum(mu^2)`, floored at 0; `mu` is the prediction rescaled to the observed total, so a level bias is not a year effect); `fireSense_ignitionFit` stores it with each fit. Used with PredictiveEcology/fireSense_ignitionFit, fireSense_ignitionPredict and fireSense_burn (correlated year effect).

* Fixed: the ignition and escape fits, and the ignition prediction, dropped every coarse cell with one non-flammable pixel in it. `fireSenseCovariatesCreate()` has a row for each flammable pixel only, `SpaDES.tools::rastFromDF()` makes the other pixels `NA`, and `terra::aggregate(fun = mean)` made the whole coarse cell `NA`, so `stackAndExtract()`'s `na.omit()` removed it with its ignitions: on ELFs 6.6.1 and 6.6.2, 20% of the observed natural ignitions in the core were on such cells, and the ignition map was `NA` there, so no hindcast could place a fire on them. New `fuelCovsToCoarse()`, used by `prepare_FuelCovsCoarse()` (prediction) and `prepare_FuelCovsCoarseByYear()` (fit), counts a non-flammable pixel inside the study area as no cover (0 for the indicators, `logMinB(0)` for fuel biomass, as a pixel without that fuel already is) before aggregating, so a cell that is part lake keeps its row with less cover. Cells with no flammable pixel, and cells with a pixel outside the study area, stay `NA` as before. Fits must be redone.

* New `readELFmetrics()` and `ELFmetricsFilename()`: `fireSense_summary` writes one small file of metrics per run, and `readELFmetrics()` collects them, keeping only runs made with the current spread and ignition fits. `plotELFs()` gains `metrics` and `metric`, to colour the ELF cores by one of those values on the national map.

* New exported `calibratePowerLaw()`: sets the `"powerLaw"` link's `gamma` from the ELF's own flammable map instead of the fixed 1.9. It spreads fires with `SpaDES.tools::spreadCpp()` (as the fit and `fireSense_burn` do: 8 directions, escape size, jumps) at constant spread probabilities on the flammable pixels, from random starts in the largest connected flammable patch, and returns `p50` (where half the fires burn at least 25% of that patch, by isotonic regression of the runaway share), `gamma` (the slope of log mean fire size on `log(p50 - p)`, `p_c` fixed at `p50`), the regression's `R2` and the per-`p` table. On five ELFs `p50` was 0.258-0.283 and `gamma` 2.2-3.3. The result depends on the seed only (one L'Ecuyer-CMRG stream per fire), not on `cores`. New `powerLawPcBounds()` (`p_c` from `spreadPowerLawPcBounds[1]` to `p50 + margin`; `spreadPowerLawPcBounds` stays as the outer limits), `spreadPowerLawPGrid` and the ledger column names `spreadFitPowerLawPc50Txt` and `spreadFitPowerLawR2Txt`.

* New optional spread link `"powerLaw"`, off by default: `p = pc - (pc - floor) * exp(-x / gamma)` with `x` the linear predictor (`powerLawLink()`, exported), `pc` fitted in the `maxAsymptote` slot, `floor = lowerSpreadProb` and `gamma` fixed (`spreadPowerLawGamma`, 1.9, from a percolation calibration; it is not fitted because it is confounded with the coefficient scale). `p` below 0 is set to 0. The per-year random effect (`yearSpreadSD`) is added to `x`, not to the logit of `p`, so no year takes `p` past `pc`. Selected with `link = "powerLaw"` and `powerLawGamma` in `logisticAll()`, `spreadProbFromCovs()`, `.objfunSpreadFit()`, `spreadProbGates()`, `spreadFitValidationData()` and `runDEoptim()`; `powerLawGamma` is left out of `runDEoptim()`'s cache keys and re-score arguments unless `link = "powerLaw"` (`powerLawOmitArgs()`), so calls with the other links are what they were and `"ceiling"` output is bit-identical. `spreadLinkOptions` gains `"powerLaw"`; new `spreadFitPowerLawGammaTxt` (ledger column `powerLawGamma_spread`) and `spreadPowerLawPcBounds` (bounds of `pc`: `spreadProbFloor + 0.01` to `spreadProbCeiling`). Not combined with `climateRef`.

* The tangled `vignettes/*.R` and rendered `vignettes/*.html` files are no longer tracked (and are git-ignored): `R CMD build` regenerates them from the `.Rmd`. The tracked `Firesense_LCC_flammability.R` was the live-download version from before the vignette moved to fixtures (96b1014), so `R CMD check --no-build-vignettes` (which sources the existing `.R` instead of re-tangling) ran the old code and failed in `sf::st_crop()` ("Unexpected EOF parsing WKB"); CI builds vignettes (`R CMD check` then skips running the tangled code), so it never saw it. The same step showed that the non-running `fireSense-tutorial.Rmd` only set `eval = FALSE` globally in its setup chunk, which knitr 1.52 does not apply when tangling, so a fresh tangle ran its code; every chunk now says `eval = FALSE` itself.
* New optional spread link with climate outside the `maxAsymptote` ceiling, off by default. `spreadProbFromCovs()` (now exported) is the one place the spread probability is computed from the covariates, for the objective, its gates, the validation and `fireSense_spreadPredict`. With `climateRef = NULL` (default) it is `logisticAll()`, bit-identical to before: climate is a covariate inside the logistic, under the ceiling, so where fuel puts a pixel near `maxAsymptote` a dry year adds almost nothing (hindcasts 2026-10: 59-77% of pixels within 0.01 of the ceiling every year). With `climateRef` a named numeric (one reference value per climate covariate, from the new `spreadClimateRef()`: their means over the fit's pixel-years, on the design scale), `p0 = f + (maxAsymptote - f) * plogis(x_fuel)` is the logistic of every other covariate and `p = plogis(qlogis(p0) + beta_clim * (climate - climateRef))`, uncapped; the year effect `eps_Y` is added on the same logit afterwards. `.objfunSpreadFit()`, `runDEoptim()` (fit, re-score, profile and simulations), `spreadProbGates()` and `spreadFitValidationData()` gain `climateRef = NULL`; `NULL` leaves every call and cache key as it was. With `climateRef`, the objective's gates and its saturation summary (`linkSaturation()`) are applied to `p0`, the spread probability at the reference climate, since under this link a dry year legitimately takes the landscape past `maxFireSpread`. New `spreadClimateCols()` (the formula's annual, non-indicator covariates) and constants `spreadLinkTxt`, `spreadFitClimateRefTxt` (the ledger columns `fireSense_spreadFit` writes for such a fit) and `spreadLinkOptions`. `spreadCovCentre()` and `spreadClimateRef()` share one loop (`spreadCovMeans()`). `objFunInner()`'s body changes, so fits cached before this re-key once (the module keys on it).

* `hindcastObserved()` also returns `points`, the natural ignition points inside the core that `counts$ignitions` counts (CRS of the core, with `escaped`), so the hindcast can write the observed ignition locations. They come from `ELFfireCounts()`, which has a new argument `returnPoints` (default `FALSE`, result unchanged) that also returns the counted points. Used with PredictiveEcology/fireSense_summary (hindcast ignition outputs).
* `spreadFitFilenameFor()` and `ignitionFitFilenameFor()` gain `suffix` (default `""`), put after the model tag, and `latestSpreadFits()` and `latestIgnitionFits()` gain `suffix` too: they read only files with that suffix. A test run with `fitFileSuffix = "_boundfix_rep81"` (new parameter of `fireSense_spreadFit` and `fireSense_ignitionFit`) therefore writes and reads its own ledger files and never the production ones; `""` is today's behaviour. Before, the ignition ledger had no suffix, so test fits were written to the production file and served by `"latest"`.
* New exported `xgbObjective()`, the objective an xgboost model (or each booster of a list, e.g. the folds of a fit) was fitted with, read with `xgboost::xgb.config()` and then `attr(, "params")`; xgboost >= 3 boosters have no `$params`. `fireSense_ignitionFit` and `fireSense_ignitionPredict` each had their own copy. New constant `ignitionObjectiveTxt` (`"count:poisson"`), the objective the ignition and escape models are fitted with.
* `runDEoptim()` gains `convergence` (default `NULL`), the DEoptim early-stop settings (`window`, `minGenerations`, `se`, `sdChange`), passed to `clusters::DEoptimIterative()`. When not `NULL` it is part of the fit's cache key, and `clusters` (>= 0.0.80) keeps it out of the per-generation keys, so a fit that stopped early continues from its cached generations under a stricter rule. `NULL` leaves the key unchanged. Depends on PredictiveEcology/clusters#55.
* `latestSpreadFits()` and `latestIgnitionFits()` no longer fail with "ALTLIST classes must provide a Set_elt method" when the latest fits come from more than one ledger file. The rows were combined with `rbindlist()`, which assigns into the list columns; the xgboost models in the ignition ledger, once read back, are ALTREP lists that cannot be assigned into. The rows are now combined with `rbind()` of data.frames, which leaves the models untouched.
* `spreadProbFromIntegerCovs()` now reads, for a fire year, the vegetation table of the latest data year strictly before it, the rule `fireSense_dataPrepFit` builds the tables with; it took the last table not after the fire year, so a fire year equal to a data year (1990, 1995, ...) found most buffer pixels missing and the spread objective failed with a `quantile()` error in the first DEoptim generation. It now stops, naming the fire year and the table, if any pixel has no covariates. New exported `dataYearBefore()` (in `?dataYearFor`) is the strictly-before rule, and `dataYearElement(before = TRUE)` names the list element it picks; `dataYearFor()` keeps "not after" for prediction and forecast. `indexNonAnnual` is no longer used; `nonAnnualDTx1000` must be named by data year.
* `defaultFireYears()` starts in 1986, not 1985. SCANFI vegetation of year Y already shows year Y's burns, so `fireSense_dataPrepFit` now fits each fire year against the latest data year strictly before it, and 1985 (the first SCANFI year) has none. `fireSense_ELFs` counts fires to merge ELFs over the same years, so its counts no longer include 1985. Used with PredictiveEcology/fireSense_dataPrepFit#74.
* New exported `resolveDoFit()` and `mustFit()`: the one place that decides whether a FireSense fit module (`fireSense_spreadFit`, `fireSense_ignitionFit`) fits, from its three-valued parameter `doFit` (NA: fit only if the ledger has no usable fit; TRUE: always; FALSE: never, stop if none) and the deprecated aliases `refitExisting` and `stopIfNoPreRunFit`.
* `runDEoptim()`'s default population (`nCoresNeeded = NULL`, also when a caller passes `NULL`) is the new exported `deoptimPopulationSize(length(lower))`: `20 + 10 * floor((n + 2) / 5)`, i.e. 30 for 4-7 parameters, 40 for 8-12 and 50 for 13-15, instead of 10 per parameter. Tests of 10 per parameter against other sizes found 40 a good middle with little gain above; ledgers have 10-12 spread parameters, so every current ELF gets 40, as production already passes. `nCoresNeeded` is resolved to an integer before the cluster is built, so the fit's `Cache()` key (which sees the cluster `control`, not `nCoresNeeded`) is that of an explicit `40L`.
* `ELFtemplateRaster()` has a new `url` argument, by default the SCANFI v2 Douglas-fir 2020 file on Arbutus (same extent, 30 m resolution and CRS as the v1.2 file it replaced; 163 MB vs 226 MB), and returns a 1/`NA` mask of where the aggregated source has data instead of Douglas-fir cover. The `Cache()` key includes `url`. **Breaking:** at `fact = 8` v1.2 has 156,026,794 non-`NA` cells and v2 156,482,565 (460,121 cells `NA` only in v1.2, 4,350 only in v2), so ELF maps and `rasterToMatch` change by about 0.3% of cells; `fireSense_ELFs` rebuilds them once.
* New exported `spreadFitLedgerFolder()` and `ignitionFitLedgerFolder()`, the Google Drive folder of the shared fit ledgers. Set `options(fireSenseUtils.spreadFitLedgerFolder = )` (and `fireSenseUtils.ignitionFitLedgerFolder`, which follows the spread option when unset) to use another folder; the modules' `*GoogleDriveFolder` defaults and the `cloudFolderID` default of `latestSpreadFits()` and `latestIgnitionFits()` take it from these.
* `latestSpreadFits()`, `latestIgnitionFits()` and `fireSenseCloudParameters()` record each Google Drive file they read in reproducible's download ledger (`prepInputsLog()`, and `urlLog(sim)` in a SpaDES run) with `reproducible::logUrlAccess()`; before, a ledger file that was already on disk was read without any record, and `fireSenseCloudParameters()` was never recorded. Needs reproducible >= 3.2.1.9072. Depends-on: PredictiveEcology/reproducible#647.

* `makeFireSenseLCC()` no longer passes `writeTo` to the land-cover builder. The builder wrote its native-resolution raster to `file.path(destinationPath, writeTo)`, the path of the final result, and the function read it block by block; a second job sharing `destinationPath` (hindcast years of one ELF) that restored the cached final file meanwhile gave "[classify] too few values for writing: 0 < N". Only the final land cover and `_propFlam` files are written to `writeTo`; results are unchanged. Remaining risk: the final `writeRaster(overwrite = TRUE)` into a shared folder can still collide with a concurrent cache restore of the same file.
* `runELFs()` runs the ELFs module without a `Cache()` wrapper, and no longer reads the remote hash of `urlELFresults`, sets `hashSpreadFitRemoteFile`, or uploads `ELF_polygons.png` to Google Drive. `fireSense_ELFs` now caches the national ELF list itself, keyed on its `ELFversion` parameter alone and shared through the cloud cache, so the run is cheap. `.elfOutputFile()`, the `drive_update` and `SpaDES.project` imports are removed; `urlELFresults` is kept in the signature but unused. Depends-on: PredictiveEcology/fireSense_ELFs#29.
* New `dataYearFor()` and `dataYearElement()`: the one rule for matching a year to a vegetation or land-cover data year (the data year closest to, and not after, it), for `fireSense_dataPrepFit` (fire years, the fit's structure decisions) and `fireSense_dataPrepPredict` (the vegetation of `time(sim)`), so a fit and every prediction read the same data for the same year.
* `climateRasterToDataTable()` merges any number of climate variables. With three or more it stopped with "`by.x` and `by.y` must be of same length" (the third table was matched to `by.x`), which broke the ignition refit of ELFs whose spread variables, with their neighbours', number three or more.

* `cohortsToFuelClasses()` treats a fuel class of `NA` as "not a fuel". A species with no cohorts at fit time has `FuelClass = NA` in the spread ledger, and `fireSense_dataPrepPredict` passes that in `requiredFuelClasses`; the result had a layer named `NA`, and `fireSenseCovariatesCreate()` stopped with ".SDcols missing at the following indices" (ELFs 6.5 and 6.3.2 failed every prediction). Species with an `NA` class are dropped like species absent from `sppEquiv`; results without `NA` are unchanged.

* **Breaking:** `ignitionFitFileTag` is now `"_xgboostPoisson_20261013"` (xgboost Poisson ignition and escape fits, `count:poisson`). `ignitionFitFilenameFor()` writes, and `latestIgnitionFits()` reads, only `fireSenseIgnitionParams_<years>_xgboostPoisson_20261013.rds`; the Tweedie ledgers tagged `"_xgboost"` are no longer read, so `"latest"` cannot reuse their rows. Likewise `spreadFitFileTag` is now `"_linearFuel_esc50_20260925"` (same model, dated 2026-09-25 when it started), so the undated `"_linearFuel_esc50"` files are no longer read; the production ledger was copied to the new name. Suffixed experiment files (`..._20260925_repStab_rep3.rds`) stay excluded from `"latest"`.

* New `hindcastObserved()`, `hindcastSimulated()` and `plotHindcastDistributions()`, `plotHindcastSizes()`, `plotHindcastMap()` for the hindcast validation. `hindcastObserved()` gives the natural-cause ignitions, escapes (`escapedFires()`), core-clipped area burned (natural-cause and all-cause polygons, from `ELFfireCounts()` and `ELFfireOverlay()`) and fire sizes of one year in an ELF core; `hindcastSimulated()` gives the core-clipped sizes of a simulated year's fires; the plots set the simulated rep-years beside the observed year.

* Per-year prediction is faster with identical results. `.fuelClassVectors()` (used by `cohortsToFuelClasses()`) no longer joins `sppEquiv` onto every cohort row, and takes one grouped max and one grouped sum on an integer key instead of a join, `split()` and a `match()` per class (4.4 to 1.6 s on 10M cohort rows). `prepare_ignitionClimate()` and `fireSenseCovariatesCreate()` compute the `.robustDigest()` for the cache key only when `useCache` is not `FALSE`.

* `fireSenseCloudParametersMap()` no longer calls `makeELFs()` a second time for an object it never used. `plotELFs(labels = "name")` is tested on merged ELFs (`11.1_2`, `3.1.1_2`, `10.3.1_2`): they already take their ecozone name.

* `runELFs()` uploads only `ELF_polygons.png` to Google Drive. `.elfOutputFile()` matched every file with "ELF" in its path, so once `fireSense_ELFs` also saved `ELFs_postMerge.png` the upload failed with two files; it now returns exactly `ELF_polygons.png` and stops on none or several.

* `makeELFs()` no longer depends on things outside its arguments. It reads the ecostratification as a `SpatVector` whatever `reproducible.shapefileRead` is (an `sf` gave a 4999.933 x 5001.110 m grid instead of 5000 m), and `mergeAndSplitRas()` sets its own RNG for the random split of oversized ecoprovinces, so the ELF maps no longer change with the caller's seed, RNG kind or cache hits. The seed reproduces the ELFs used since 2026-10-05. New suggested package `digest` (tests).

* New `ELFfireOverlay()` clips the fire polygons to every ELF once (fitting area and core); `ELFfireCounts()` and `ELFregionStats()` read it instead of each intersecting all polygons (the NBAC polygons have about 98 million vertices, and each pass took 20 minutes or more). Only polygons crossing a zone's edge are intersected; the others keep their own area. Counts and burn rates are unchanged (burn rate to 4e-16).

* `fewFireELFs()`, `combinePlans()`, `fireRecordShapefile()` and `sizeRuleLandCover()` move here from `fireSense_ELFs`, exported, so the plan code has one copy. `fewFireELFs()` reads the NFDB and NBAC archives with `reproducible::prepInputs()` (cached on the release, `fireYears` and the study area) and caches the clipped-polygon table on the ELF maps, the NBAC release and `fireYears`, so a change to the plan rules re-runs in seconds. It takes `nfdbUrl`, `nbacUrl` and `destinationPath` instead of shapefile paths. New import `fireregimetools`.

* `plotELFs()` draws the ELFs after the merges: new `plan` (e.g. `sim$ELFmerges`; computed with `fewFireELFs()` if `NULL`), merged ELFs under their merged names, `fewFires` (default: the plan's skipped ELFs) filled with `fewFiresFill`, a legend, and `ELFs` to pass in the ELF maps.

* `cohortsToFuelClasses()` gives a required fuel class with no cohorts 0 on every flammable pixel, as it does a class that has cohorts. It was NA on flammable pixels with no pixelGroup, so `fireSenseCovariatesCreate()` stopped with "NA in vegData columns" when such a pixel was in no non-forest land-cover group (ELF 14.3, `Betu_pap` with no 2020 cohorts, 33 pixels).

* New `ELFregionStats()` (core area, land-cover shares and burn rate of each region) and `ELFsizePlan()`: regions whose core is smaller than `minAreaKm2` merge with a neighbour of the same group (default: the ELF base) whose land-cover distance is at most `maxLandCoverDist` and burn-rate ratio at most `maxBurnRatio`. Each step takes the merge that leaves the fewest small regions without a partner, so the most similar pair is passed over when it would strand a third region; it repeats until no candidate is left. The plan is in `ELFmergePlan()`'s format and is applied by `mergeELFs()`.
* ELFs with many small fires but almost no large ones are now merged like other thin ELFs. The escape and spread fits use only escaped fires (natural ignitions of at least `escapeSizeHa` and larger than a pixel), but the gate counted all ignitions, so ELF 7.3 passed it and then failed the escape fit ("Too few escapes to fit 5 cross-validation folds: 1 positive observation(s)"). `ELFfireCounts()` has `escapeSizeHa = 50` and a new `escapes` column, `ELFfitStatus()` and `ELFmergePlan()` have `minEscapes = 5` (an ELF with fewer escapes is `"few"`, and a merged ELF must reach it), and `ELFmergePlan()` returns `escapes`. `ELFfitStatus()` and `ELFmergePlan()` need the `escapes` column. `escapedFires()` moves here from `fireSense_dataPrepFit` and is exported.

* `runDEoptim()` passes `runName` to `clusters::clusterSetup()`, which uses it to place workers by the memory per worker this fit used last time, and sets `options(clusters.workerMemoryGB)` to the new `spreadFitWorkerMemoryGB` (14 GB, measured 2026-10-09) for the fit unless the user set it, so a fit's first cluster is capped by free memory before it has a record. Needs clusters >= 0.0.75 (PredictiveEcology/clusters#47).

* New `defaultFireYears()`: 1985 to the latest year with historical climate (`1985L:climateData::latestHistoricalYear()`). `fireSense_dataPrepFit` and `fireSense_ELFs` take their `fireYears` default from it, so the ELF merging and the fit count the same years. `climateData` is now an import.

* `runDEoptim()` has a `progressFile` argument, passed to `clusters::DEoptimIterative()`, which writes a CSV of each generation's progress and a `FINISHED` row. `NULL` (default) is `DEoptimProgress_<runName>.csv` in `visualizeDEoptim`; `FALSE` writes none. It is left out of the cache key. Needs clusters >= 0.0.73 (PredictiveEcology/clusters, branch `feat/deoptim-progress-file`).


* `plotELFs()` gets `labels` (`"code"` default, `"name"` for the ecozone name, `"none"`), `labelWhich` (`"all"` default, or `"highlighted"` to label only the `which` ELFs), `buffers` (`FALSE` draws the ELF cores without the buffer rings) and `axes` (`"m"` default, `"longlat"` for a graticule in degrees on the same projection, `"none"`). Overlapping labels are moved apart, with a leader line. New exported `elfLabels()` gives the label text. The ELF codes are ecoprovince codes, which carry no names in the source shapefile, so `"name"` is the ecozone name (the part before the first `.`); two ELFs in one zone get their code added. The defaults reproduce the previous plot.

* `mergePreparedCovs()` no longer fails when a fuel class is present in some data years and absent in others (ELF 11.2: `Popu_tre` only in 2020, "Item 5 has 14 columns, inconsistent with item 1 which has 13 columns"). The year tables are bound with `fill = TRUE` and the classes missing from a year get 0 cover; other NAs (climate) are untouched.

* `bufferToArea()` is much faster for large fires. Each buffer grew one ring per iteration by re-spreading every cell of every fire over the whole grid (`SpaDES.tools::spread2()`); it now expands only from the newest ring, so the work per iteration no longer grows with the buffer. Every fire keeps its size, and a fire whose target ends on a complete ring (or that fills the landscape) keeps its exact cells. The cells of a last, partial ring, and a cell that two fires reach in the same iteration, are still drawn at random, with a different random stream, so those cells can differ between runs of the old and new code for the same seed.

* `bufferToArea()` keeps a fire whose buffer cannot reach its target size. Such a fire (every large fire when `areaMultiplier` is `10 * multiplier(size)`) never outgrew its target within the old limit of 100 iterations, or ran out of landscape first, and was dropped without a message, so spread fits ignored the largest fires (ELF 5.4 lost its 7 largest, 4.5-75 kha). It now gets the largest buffer the raster allows, up to the raster's size in iterations. `harmonizeFireData()` counts removed fires from the fire polygons, so a fire lost in the buffer step shows in its message. Buffers of fires that reached their target are unchanged.

* New `runawayBufferMultiple` in `.objfunSpreadFit()` and `runDEoptim()` (fit, re-score, profile and simulation diagnostics): with `penaliseRunaways = TRUE`, a runaway replicate counts in the size-based terms (`"adTest"`, `yearAreaWeight`, `areaDistWeight`, `"mad"`) as this multiple of its own fire's buffer size, not the size it burned up to the early stop. A full-landscape hindcast of ELF 5.4 showed fits that matched observed area inside the buffers ran away on the whole landscape. `NULL` (default) keeps the previous behaviour; giving both it and `runawaySize` is an error.

* Covariate-consistency changes for the spread model. Fits change, and cached fits re-key.
  - `climateCovRanges`: one table of fixed climate ranges (units documented; `cumMDC` is a unitless index). The values stay 0-100 and are provisional. `fireSense_spreadFit` uses it as its default `covFixedRange` and stops on a climate covariate that has no entry.
  - `climateRasterToDataTable()` no longer rounds to whole numbers; the x1000 integer storage is the only rounding, as in `fireSense_spreadPredict`, so a climate value is the same stored integer in the fit and the prediction.
  - `assessFuelClasses()`: `missingForest` is matched to its group by exact code (10 no longer matches a group holding 100). The k-means of the non-forest classes is seeded from a digest of the coefficients it clusters (`withr::with_seed()`, global RNG untouched), so identical data give identical groups. No other step of the fuel-class estimation is random.
  - `spreadIndicatorCols()` and `spreadIndicatorRanges()`: `youngAge`, `nfLCC_*` and the species-mode `treedWetland` are 0/1 and always get the range `c(0, 1)`, so a constant one no longer rescales by 0 / 0. `youngAgeExclusiveCols()` uses the same definition.
  - `emptySpreadCovariates()`: all-zero covariates, and fuel columns that sit on the `logMinB()` floor everywhere, are empty (a fuel class with no biomass was never dropped).
  - `spreadProbCeiling` (0.276) and `spreadProbFloor` (0.13) are the one ceiling and floor of `maxAsymptote`/`maxFireSpread` and `lowerSpreadProb`; the default `maxFireSpread` was 0.28.
  - Docs: `maxAsymptote` is the ceiling in a typical year; the year random effect acts on the logit after the link, so a year's p can pass it.

* Optional free intercept with centred covariates in the spread model, off by default. A spread formula with an intercept (`~ 1 + ...`) adds a coefficient named `spreadInterceptTxt` (`"(Intercept)"`), first among the covariate coefficients, multiplying a column of 1s that is never rescaled or centred (`spreadDesignCols()`, `spreadCovCols()`); `.objfunSpreadFit()`, `spreadProbGates()`, `spreadFitValidationData()` and `plotSpreadFitResponse()` all build the linear predictor from it. `spreadCovCentre()` gives the covariate means to pass as `covCentre`, and `runDEoptim(covCentre =)` now passes it to the fit, the final re-score and the profile and simulation diagnostics. `spreadFitCovCentreTxt` (`"covCentre_spread"`) names the ledger column that holds it. With a `~ 0 + ...` formula and `covCentre = NULL` nothing changes, and `omitNullArgs()` keeps the cache key of `runDEoptim()`'s calls as it was. A formula such as `~ a` now has an intercept, as `stats::terms()` says, where it used to be dropped silently.

* `inflectionPoint1` (the spread link's Richards exponent) is fixed at 1, not fitted, as `hillSlope1` already is, so the link is the plain logistic `par1 + (maxAsymptote - par1) * plogis(x)`. In the 2026-10-04 fits its best values were bimodal (11 of 29 at the lower bound 0.1, 11 at 2-4), it spanned 0.1-3.9 inside a final population while the objective hardly changed, and the coefficients explained a median 50% of its variance (up to 90%). The internal `fixHillSlope1()` is now `fixLogisticPars()`: `.objfunSpreadFit()`, `spreadFitValidationData()` and `spreadProbGates()` insert `hillSlope1 = 1` and `inflectionPoint1 = 1` right after `maxAsymptote`, so `par`, `lower` and `upper` have `maxAsymptote`, then `upperTail1` if used, then the covariates. A named `par` that already has either (a stored full parameter set) is not given a second one, `fixedLogisticPars` (new, exported) holds the two fixed values; `logisticAll()` and `logisticParamNames` are unchanged. Callers must drop `inflectionPoint1` from `lower`/`upper`; fits made with it need redoing.

# fireSenseUtils 0.2.3.9081

* Rare land-cover classes are no longer separate spread covariates. New `lccFlammableShare()` gives each class's share of an ELF's flammable pixels. `assessFuelClasses(lccShare =, minCovariateProp = 0.05)` leaves a non-forest class below that share out of the k-means and puts it in the group of the class with the nearest burn coefficient, as `missingForest` already was; if every non-forest class is that rare they form one group. `fireSenseCovariatesCreate(treedWetland = FALSE)` makes no treed-wetland covariate and leaves that tree AGB in the fuel columns. The defaults keep the previous behaviour. Treed wetland is under 5% of the flammable pixels in 7 of the 10 fitted ELFs (13.1, 14.3, 14.4, 4.1, 5.2.1, 5.3.1, 5.3.2).

# fireSenseUtils 0.2.3.9080

* `runDEoptim()`: the final-population rescore, profile and simulations use `clusters::currentCluster()`. Rebalancing during the fit stops the workers it moves, so they ran on closed connections and failed with "invalid connection" after the fit converged.

# fireSenseUtils 0.2.3.9079

* `.objfunSpreadFit()`: a runaway replicate (`penaliseRunaways = TRUE`) is censored in the per-fire size likelihood only. The AD, year-area, area-distribution and MAD terms now score the size it burned; `runawaySize` no longer defaults to the landscape's non-`NA` pixel count and applies only when given. With that default, one runaway replicate (typically 1-3 times its observed fire's size) counted as burning the whole landscape, so fits chose parameters that rarely reach a buffer edge and under-burned: held-out simulated/observed area 1.33 -> 0.54 over 10 ELFs (2026-10-01). Fits made under the old default should be redone.

# fireSenseUtils 0.2.3.9078

* New `ignitionFitFilenameFor()` and `latestIgnitionFits()`, parallel to `spreadFitFilenameFor()`/
  `latestSpreadFits()`: name and read the shared, geo-keyed ledger of `fireSense_IgnitionFit`
  fits (ignition and escape together), so `fireSense_ELFs` can assemble per-ELF fit lists for a
  multi-ELF study area the same way it does for spread fits.
* New constant `ignitionFitAdditionalColNamesTxt` (`"fireSense_IgnitionFitted"`,
  `"fireSense_EscapeFitted"`): the list-column names of an ignition-fit ledger row.
  
# fireSenseUtils 0.2.3.9077

* A spread replicate is now a runaway only when it burns at least `k` distinct pixels of its fire's buffer edge ring, `k = max(runawayEdgeMin, ceiling(runawayEdgeFrac * ring size))` (defaults `0.01` and `3`; `k` is at most the ring size), not when it touches one. New arguments `runawayEdgeFrac` and `runawayEdgeMin` of `.objfunSpreadFit()` and `runDEoptim()`; censoring and `runawaySize` are unchanged. With `penaliseRunaways = TRUE` (and not `returnSims`), a fire now also stops burning once it is a runaway: the objective passes each fire's edge-ring cells and the same `k` to `SpaDES.tools::spreadCpp(stopCells, stopEvent, stopAt)`, since nothing it burns afterwards is scored. Needs SpaDES.tools >= 2.1.3.9013.

# fireSenseUtils 0.2.3.9076

* New exported `spreadProbGates()` tells, without running any spread, whether a parameter set (or a list of them) passes the objective's spreadProb gates ("Too burny a landscape", "Not spread out enough", median out of range) in the first block of years. The gate test itself is now `spreadProbGateTest()`, which `.objfunSpreadFit()` calls, so the objective and the screen cannot disagree; the objective's results are unchanged. fireSense_spreadFit uses it to draw its threshold-calibration trials from the logistic's active range.

# fireSenseUtils 0.2.3.9075

* `.objfunSpreadFit()` no longer caps a simulated fire at `multiplier()` of its observed size; spread is bounded only by the year's buffers. A fire is a runaway, and censored as the cap-hit rule did, when it burns any pixel of the edge ring of its own buffer: a buffer pixel with a queen neighbour outside that fire's buffer (another fire's buffer, a removed non-flammable pixel, `NA`, the raster edge). `penaliseRunaways = TRUE` (default) replaces `penaliseCapHits`; `capSizes` and `penaliseCapHits` are deprecated and ignored with a warning, and `runDEoptim()` takes `penaliseRunaways`. The SNLL log line reports the runaway share. Without the cap the first-block SNLL has a different scale, so `thresh` values calibrated before this change will differ, and a calibration must use this objective. `spreadFitValidationData(capSizes =)` is removed (validation never capped).
* New `bufferEdge()` and `addBufferEdge()` compute the edge ring. `runDEoptim()` adds an `edge` column to `fireBufferedListDT` once, before the tables go to the workers (about 0.09 s per 90,000 buffer pixels; the check per evaluation is about 8 ms for 200,000 burned pixels); a table without the column gets it computed on every call.
* `.objfunSpreadFit(returnTerms = TRUE)` also returns `firstBlockSNLL`, the first block's SNLL per year as `thresh` is compared with it, and `bailed` (1/0), whether a year of that block was refused as "too burny" or "not spread out enough" or the block was above the threshold. Both are available with `thresh = Inf`.

# fireSenseUtils 0.2.3.9074

* `cohortsToFuelClasses()` builds the fuel classes on cell vectors instead of one `SpatRaster` per class, and has `asTable = TRUE` to return the `pixelID` table that `fireSenseCovariatesCreate()` makes from the stack, so that function no longer builds the rasters and converts them back (about 6 s of its 10 s on 6.7M cells). The raster and the table are identical to before.
* `fireSenseCovariatesCreate()` takes `fuelClassTable`, the result of `cohortsToFuelClasses(..., asTable = TRUE)`, so a caller making the `"species"` and `"domSecWetland"` covariates from the same cohorts builds the fuel classes once. The table is copied, not modified.

# fireSenseUtils 0.2.3.9073

* New exported `isYoungAge(age, cutoffForYoungAge)` is the one place the `youngAge` rule lives (`age <= cutoffForYoungAge`, `NA` not young); `makeTSD()`, `castCohortData()`, `cohortsToFuelClasses()`, `youngAgeAtYear()`, `calcYoungAge()`, `calcNonForestYoungAge()` and `fireSenseCovariatesCreate()` all call it. `calcNonForestYoungAge()` used `<`, so prediction differed from fitting for non-forest pixels whose age equals the cutoff. `castCohortData()` now gives `youngAge = 0` (was `NA`) for an `NA` stand age, and the deprecated `calcYoungAge()` no longer counts an `NA` age as young.
* `cohortsToFuelClasses()` no longer fails when terra is not attached: `as.int` is now imported from terra.

# fireSenseUtils 0.2.3.9072

* `.objfunSpreadFit()` treats a simulated fire that reaches its cap (`multiplier()` of the observed size) as censored, a runaway, instead of a fire of the capped size. Its size becomes `runawaySize` (default: the landscape's non-`NA` pixels) in the `adTest`, annual-area and `mad` terms, and in the per-fire size likelihood it has no density at the observed size (the likelihood is that of the other replicates times their share). `penaliseCapHits = FALSE` restores the old scoring; `capSizes = FALSE` and `returnSims` are unchanged. The per-fire likelihood is still floored at `minLik`, and `thresh` values calibrated before this change will differ. The SNLL log line now reports the capHit share. `runDEoptim()` takes `penaliseCapHits` (default `TRUE`) and passes it to the fit and the re-score; it changes the DEoptim cache key.

# fireSenseUtils 0.2.3.9071

* `youngAge` can be resolved per fire year again. New `youngAgeAtYear()` gives it for any set of pixels: time since disturbance at the data year, aged to the fire year and reset by every fire since (all fires, not only the fitted buffers); young is `<= cutoffForYoungAge` and `NA` time since disturbance is never young (the old `calcYoungAge()` called it young). `firePixelsByYear()` makes its per-year fire pixel lists from polygons or a fire-year raster. `calcYoungAge()` is deprecated.
* `fireSenseCovariatesCreate()` has `youngAge = TRUE`. With `FALSE` it builds no `youngAge` column and zeroes no fuel, non-forest land cover or treed wetland; the default keeps the previous behaviour.
* New `prepare_FuelCovsCoarseByYear()` builds the coarse ignition fuel rasters with `youngAge` (and the clearing it implies) per fire year; `stackAndExtract()` and `mergePreparedCovs()` accept these per-year lists. Fits made with `youngAge` fixed at the data year need refitting.

# fireSenseUtils 0.2.3.9070

* The pooled `other_agb` spread covariate is removed, and `fuelCovariates = "domSecOther"` is renamed `"domSecWetland"`: `fireSenseCovariatesCreate()` now builds only `dom_agb_<class>`, `sec_agb_<class>` and (with `rstLCC`) `treedWetland_agb`. `treedWetland_agb` still holds all tree AGB on treed-wetland pixels, including classes that are neither dom nor sec. Spread fits made with `other_agb` need refitting. `collapseFuelClassesToDomSecOther()` is now `collapseFuelClassesToDomSec()`.

# fireSenseUtils 0.2.3.9069

* `latestSpreadFits()` downloads a ledger file with `reproducible::preProcess()` (into a temporary folder, then placed in `destinationPath`) instead of `googledrive::drive_download()`, which wrote the file in place: a second job on the same ELF, sharing `destinationPath`, could find it missing or half-written. A local file whose MD5 differs from Drive's is fetched again with `purge = 7`.


# fireSenseUtils 0.2.3.9068

* `runELFs()` finds `fireSense_ELFs` among the project's modules or the children of any listed parent module
  (e.g. `PredictiveEcology/fireSense@development`), through the new internal `.findModuleInProject()`. It used
  `grep("ELFs", modules)`, which matched nothing once a parent was listed, so no module ran and the Drive upload
  failed with "missing value where TRUE/FALSE needed". `runELFs()` now stops naming the modules searched when there
  is no ELFs module, and stops with "No ELF output file" before `drive_update()` when the run saved none. Needs
  SpaDES.core (>= 3.2.1.9027) for `moduleMetadata(defineModuleListItems = "childModules")`.

# fireSenseUtils 0.2.3.9067

* `runDEoptim()`'s default `logPath` is named `runDEoptim_<time>_*.log` (was `fireSense_SpreadFit_<time>_*.log`),
  so no package code names a module; the module passes its own `logPath`. Documentation and the tutorial use the
  new module names (`fireSense_spreadFit`, `fireSense_ignitionFit`, `fireSense_spreadPredict`,
  `fireSense_ignitionPredict`).

# fireSenseUtils 0.2.3.9066

* `runDEoptim()` names the fitted parameters from `names(lower)`, grouped as logistic parameters,
  formula covariates and the year effect, e.g. "Fitting 11 parameters: logistic: maxAsymptote,
  inflectionPoint1; covariates: CMD, youngAge, ...; year effect: yearSpreadSD". It called
  `termsInDEoptim()`, which counted every non-formula parameter as a "logit" term and so reported
  yearSpreadSD as a third logistic parameter. Requires clusters >= 0.0.54, whose progress figures are
  labelled from `names(lower)` too.
* `termsInDEoptim()` is deprecated and will be removed in the next release.

# fireSenseUtils 0.2.3.9065

* `runDEoptim()`'s cache of the whole fit now includes the data the objective runs on (the digest
  `clusterSetup()` makes of the objects it ships to the workers). Before, two fits that differed only in
  that data, such as the two held-out folds of an ELF, shared one fit; clusters 0.0.53 fixes the same gap in
  the per-generation cache. Calls `clusters::DEoptimIterative()`, the new name of `DEoptimIterative2()`.

# fireSenseUtils 0.2.3.9064

* `runDEoptim()` gains `plotEvery` (default 25), passed to `clusters::DEoptimIterative2()` (exported
  since clusters 0.0.51; it was called with `:::`). The DEoptim progress figures are drawn every
  `plotEvery` generations and at the end, not after every generation, which took 16% of a fit's wall
  time. `plotEvery` is left out of the fit's cache key, so changing it does not refit. Needs clusters
  >= 0.0.52.

# fireSenseUtils 0.2.3.9063

* Added: `spreadFitValidationData()`, `plotSpreadFitValidation()` and `plotSpreadFitResponse()`
  (`?spreadFitValidation`). A response curve of `logit(p)` against a covariate looks right by
  construction, because its points are the model's own predictions. These compare the fit with the
  data instead: the share of pixel-years that burned against the share that burned in the fit's own
  simulations, binned by each covariate. The response curves are kept as a second figure, titled as
  the model's response. Both plot functions take the data first and return a `ggplot`, for
  `SpaDES.core::Plots()`.
* Added: `.objfunSpreadFit(returnBurned = TRUE)` records the pixels burned in each simulated
  replicate (`attr(, "burned")`). Off by default; the objective's value is unchanged.

# fireSenseUtils 0.2.3.9062

* Added: exported defaults shared by `fireSense_dataPrepFit` and `fireSense_dataPrepPredict`
  (`fireSenseForestedLCC`, `fireSenseYoungAgeCutoff`, `fireSenseNonForestCanBeYoungAge`,
  `fireSenseFlammabilityThreshold`, `fireSenseFuelClassCol`, `fireSenseIgAggFactor`,
  `fireSenseSCANFIVersion`; see `?fireSenseSharedDefaults`). The modules take their parameter
  defaults from them, so a fit and its predictions cannot silently use different values. The
  functions here with the same arguments (`makeTSD()`, `calcYoungAge()`, `castCohortData()`,
  `cohortsToFuelClasses()`, `makeFireSenseLCC()`) default to them too. Values are unchanged.

# fireSenseUtils 0.2.3.9061

* Added: `makeFireSenseLCC()` gains `scanfiVersion` (default `"V3"`, SCANFI's annual 1985-2025
  land cover), forwarded to `LandR::prepInputs_SCANFI_LCC_FAO(dataVersion = )`. LandR's own
  `dataVersion` check silently treats anything other than `"V1"` as `"V2"`, so `makeFireSenseLCC()`
  now checks the installed LandR for `"V3"` support itself and stops with a clear message instead
  of building V2 land cover under a `"V3"` request.
* Verified: SCANFI v3's new "burn scar" land-cover code (value not yet settled upstream) needs no
  change to non-forest grouping -- `assessFuelClasses()`/`makeLandcoverDT()` already group whatever
  non-forest codes are handed to them, so an unrecognized flammable non-forest code is kept and
  clustered like any other, not dropped. Added a test confirming this for a synthetic code.

# fireSenseUtils 0.2.3.9060

* Fixed: SCANFI's rock/exposed land-cover code (`30`, from `LandR::convert_SCANFI_LCC_codes()`)
  was missing from `makeFireSenseLCC()`'s and `ELFflammableArea()`'s `nonflammableLCC` default,
  so rock entered fits as flammable non-forest. New exported constant `fireSenseNonflammableLCC`
  is the single source of truth for the non-flammable codes of the FireSense land cover;
  `makeFireSenseLCC()` and `ELFflammableArea()` now default to it.

# fireSenseUtils 0.2.3.9059

## Removed

* Unused functions, with no callers found in PredictiveEcology code: `compareClimate()`, `compareMDC()`, `burnClassGenerator()`, `burnClassSummary()`, `burnClassPredict()`, `burnProbFromClass()`, `bufferIgnitionPoints()`, and the old ignition-fit objective functions `pw()`, `oom()`, `extractSpecial()`, `.objFunIgnition()`, `.objFunIgnitionPW()`, `objNlminb()`. `mclust` and `pROC` are no longer imported. To use one, install fireSenseUtils 0.2.3.9058.

# fireSenseUtils 0.2.3.9058

* Fixed: `getFirePolygons()` gave `POLY_HA` in m2, not ha, for `sf` polygons (`sf::st_area()` has no `unit` argument).
* Fixed: `rescaleCovariates()` failed for non-xgboost models (`inRange()` was not imported).
* Fixed: `stackAndExtract()` gave `NA` ignitions, not 0, when `fires` is `NULL`.

# fireSenseUtils 0.2.3.9057

* New spread-fuel representation: `fireSenseCovariatesCreate(fuelCovariates = "domSecOther")`
  collapses the per-species fuel-class columns to exactly four AGB terms, `dom_agb_<class>` and
  `sec_agb_<class>` (the ELF's two fuel classes with the most total treed AGB), `other_agb` (the
  rest, pooled) and `treedWetland_agb` (all tree AGB on treed-wetland pixels, removed from the
  other three there). New `chooseDomSecFuelClasses()` picks `domClass`/`secClass` once per ELF, so
  a prediction can be told the same classes the fit used instead of re-choosing them from its own
  area. The default remains `fuelCovariates = "species"` (the previous per-species columns),
  unchanged.
* New constant `treedWetlandAgbTxt` (`"treedWetland_agb"`).

# fireSenseUtils 0.2.3.9056

## Removed

* `DEoptimIterative()`: unused since `runDEoptim()` switched to `clusters:::DEoptimIterative2()`. Its plotting helpers go with it; `DEoptim` moves to Suggests.

# fireSenseUtils 0.2.3.9054

* Fixed: `ELFsInStudyArea()` failed when the study area overlapped a single ELF.
* Changed: `ELFsInStudyArea()` labels a buffer cell shared by several ELFs with the ELF whose core is nearest, rather than the one listed last.

# fireSenseUtils 0.2.3.9053

* Fixed: `harmonizeFireData()` lost the fire polygons of later years when a whole year was dropped for lying outside the study area.
* New `harmonizeFireDataDeps()`: the functions `harmonizeFireData()` calls, for a cached call's `.cacheExtra`.

# fireSenseUtils 0.2.3.9052

* Fixed: `cleanUpSpreadFirePoints()` matched points by row number instead of fire ID, so ignition points on non-flammable pixels were never moved and fires with no flammable pixel were never dropped.

# fireSenseUtils 0.2.3.9049

* `hillSlope1` (the spread link's slope) is fixed at 1, not fitted. With the linear predictor
  `x = covariates %*% beta`, `hillSlope1` enters `logistic3p()`/`logistic3pUpper()` only as
  `hillSlope1 * x`, so scaling every covariate coefficient by `k` and dividing `hillSlope1` by `k`
  leaves every prediction unchanged: it was never identifiable, and letting DEoptim fit it let every
  coefficient drift along that ridge. `.objfunSpreadFit()` now calls the new internal
  `fixHillSlope1()` on every `par` it receives, reinserting `hillSlope1 = 1` as the 2nd logistic
  parameter, so callers (`fireSense_SpreadFit`) no longer include it in `lower`/`upper`.

# fireSenseUtils 0.2.3.9048

* Fixed: `makeMutuallyExclusive()` recomputed the rows to zero from the key column after each
  pattern, so once the key column itself matched one of its own patterns (as `youngAge` could) it
  was zeroed and every later pattern zeroed nothing. Rows are now fixed once, before any zeroing,
  and a pattern can no longer match the key column itself.
* Fixed: `fireSenseCovariatesCreate()` applied `makeMutuallyExclusive()` before `youngAge` was
  finalized for non-forest pixels, so those pixels kept their `nfLCC_*` land-cover value. The
  exclusivity step now runs after `youngAge` is final, and also zeroes `treedWetland`: a burned bog
  is no longer treated as "still wet" once it is young.
* New: `youngAgeExclusiveCols()`, exported, builds the `youngAge` mutually-exclusive column list
  from a covariate name vector and a caller-supplied fuel-column list (`fireSense_SpreadPredict`
  uses this; `fireSense_SpreadFit` derives its own list from its non-annual covariate table).

# fireSenseUtils 0.2.3.9047

* `plotELFs()` gains `which` and `fill`, to fill the named ELFs, e.g. `plotELFs("inputs", which = c("13.1", "4.1"), fill = "green")`.

# fireSenseUtils 0.2.3.9046

* `spreadFitFileTag` is now `"_linearFuel_esc50"`: fits made with the 50-ha escape and the new objective terms go
  to a new ledger file (`fireSenseParams_<years>_linearFuel_esc50.rds`), and `"latest"` no longer reads the
  `_linearFuel` files of the previous model. An ELF with only an old fit counts as unfitted and is fitted again.

# fireSenseUtils 0.2.3.9045

* `.objfunSpreadFit()` and `runDEoptim()` gain options, off by default:
  - `jumpTries`, `jumpMeanDist`: with `escapeSizeHa`, passed to `SpaDES.tools::spreadCpp()` so a fire stuck
    below the escape size can jump to nearby burnable land.
  - `yearAreaWeight`: scores each fit year's observed area burned against its simulated totals with the per-fire
    size likelihood (`yearAreaNLL()`); a year the objective refused to simulate gets `minLik`. `"auto"` weights
    it equally with the per-fire term.
  - `areaDistWeight`: compares simulated and observed sizes by the share of area burned they make up
    (`areaWeightedCvM()`), which weights the large fires. `"auto"` uses the AD term's weight.
  - `returnTerms = TRUE` returns each term separately.
* With `escapeSizeHa`, a fire's size cap is raised to the escape size where it was smaller, as `spreadCpp()`
  needs `minSize <= maxSize`.
* Changed: the Anderson-Darling term now uses only simulated fires larger than 1 pixel, as the per-fire
  likelihood already did; fires that never spread were counted as a size mismatch. Objective values of fits
  that use `adTest` change.

# fireSenseUtils 0.2.3.9044

* New argument `escapeSizeHa` in `.objfunSpreadFit()` and `runDEoptim()` (default `NULL`, the old behaviour). When
  set, the spread model is fitted as "given the fire escaped": only observed fires of at least
  `escapeSizePixels(escapeSizeHa, landscape)` pixels are fitted, and every simulated fire burns its first that
  many cells regardless of spread probability (`SpaDES.tools::spreadCpp(minSize =)`) before spreading normally.
  Before, an escaped fire was any fire over 1 pixel, and 11-16% of simulated fires never left their first pixel.
  New exported helper `escapeSizePixels()`, so fireSense uses the same threshold.
  Needs SpaDES.tools >= 2.1.3.9009 (`spreadCpp(minSize =)`).

# fireSenseUtils 0.2.3.9043

* `latestSpreadFits()` reads the shared SpreadFit ledger when a module's `spreadFitFilename` is `"latest"`: for
  each polygon, its rows from the most recently modified `fireSenseParams_*_linearFuel.rds` file in the Drive folder
  that has it, reading newest first and stopping once the polygons asked for are found. Files without the
  `spreadFitFileTag` (`"_linearFuel"`) hold log-fuel fits and are never read. `spreadFitFilenameFor(fireYears)`
  names the file a fit is written to.

# fireSenseUtils 0.2.3.9042

* Needs `LandR >= 1.2.0.9022` (was `>= 1.1.0.9066`). The default land cover, SCANFI with wetland classes,
  calls `LandR::prepInputs_CWIM()` and `LandR::wetlandToLCC()`, which arrived in 1.2.0.9022
  (PredictiveEcology/LandR#228). With an older LandR the package installed and the run stopped at the land
  cover instead.

# fireSenseUtils 0.2.3.9041

* The spread objective's random effect is now per YEAR, not per fire, and is named `yearSpreadSD`
  (was `fireSpreadSD`; `fitYearSpreadSD` was `fitFireSpreadSD`). It is a seasonal departure: each replicate draws
  one `eps ~ N(0, yearSpreadSD^2)` for the year, and every pixel of that year spreads with
  `plogis(qlogis(p) + eps)`, so all of a year's fires are bigger or smaller together. fireSense does the same in a
  forecast. `yearSpreadSD = 0` is the model without it, exactly.

# fireSenseUtils 0.2.3.9040

* Per-fire random effect in the spread objective. Weather during a fire is not in the model, so every fire of a year
  saw identical spread probabilities and the simulated sizes were too alike: medians too large and the largest fires
  too small at once; weighting big fires (`weighted = "sqrt"`) only shifted the whole distribution. With
  `fireSpreadSD` as the last parameter, each fire draws `eps ~ N(0, fireSpreadSD^2)` per replicate and every pixel
  of its buffer spreads with `plogis(qlogis(p) + eps)`; `spreadCpp()` is unchanged. `.objfunSpreadFit()` uses it
  when `par` names it (`fitFireSpreadSD = NULL`); `runDEoptim()` when `lower` names it. `fireSpreadSD = 0` is the
  previous model exactly.

# fireSenseUtils 0.2.3.9039

* Fit diagnostics (`?fitDiagnostics`), the checks made by hand on the phase-2 fits, as functions:
  `simulateFireSizes()` (the observed fires simulated without the size cap or the "too burny" gate),
  `scoreFireSizes()` (per-fire and per-year error, quantiles, AD), `linkSaturation()` (share of pixel-years at the
  spread-probability ceiling), `coefIdentifiability()`, `profileCoefficients()` and `identifiedInIsolation()` (is
  each covariate's coefficient pinned by the population, and does dropping it worsen the fit), `fitConvergence()`.
* `.objfunSpreadFit(returnSims = TRUE)` returns the simulated fires instead of the objective; `capSizes = FALSE`
  lifts the size cap. These replace the `trace()` used for held-out validation.
* `runDEoptim()` gains `profileReps` and `simulateMembers` (both off by default), which run the profile and the
  uncapped simulations on the fit's workers after the re-score, as `attr(DE, "profile")` and `attr(DE, "fitSims")`.

# fireSenseUtils 0.2.3.9038

* New spread link `logistic3pUpper()`: `logistic3p()` with Stukel's (1988) generalized-logistic upper tail, one
  extra parameter `upperTail1`. In `logistic3p()` the curve approaches its ceiling at a rate set by the slope alone,
  so no parameter could change the upper end without moving everything else; in fitted models most spreadable
  pixels sat pressed against the ceiling (72% of pixel-years in ELF 5.2.1). `upperTail1 < 0` slows that approach,
  `> 0` speeds it, and `0` is `logistic3p()` exactly. `logisticAll()` chooses it when the logistic parameters
  include `upperTail1` or when `link = "logistic3pUpper"`; `.objfunSpreadFit()` and `runDEoptim()` pass `link`
  through to the fit and its re-score. Checked against `sirt::pgenlogis()`.

# fireSenseUtils 0.2.3.9037

* `runDEoptim()` gains `sizeLik`, `sizeLikDf`, `weighted` and `adWeight`, passed to `.objfunSpreadFit()` both in
  the fit and in the re-score of the final population. Before this, every fit and every re-score used the
  objective's defaults whatever the caller wanted -- `weighted = TRUE` (a log(size) weight) with `sizeLik = "kde"`.
  The defaults here are the objective's, so a caller who sets nothing sees no change.

# fireSenseUtils 0.2.3.9036

* The spread objective uses `SpaDES.tools::spreadCpp()` instead of `spread()`. It follows the same rules
  but makes its own random draws, so **results change** and fits made before this are not comparable
  with fits made after. A full objective evaluation is 2.3-2.5x faster; end to end through DEoptim it saves
  a median ~9.5 s per evaluation on both ELFs tested. Requires `SpaDES.tools (>= 2.1.3.9008)`.

# fireSenseUtils 0.2.3.9035

## New features

* `.objfunSpreadFit()` gains `adWeight`: what the `"adTest"` statistic is multiplied by before it is
  added to the fire-size SNLL. It defaults to `"auto"`, the new `adWeightAuto()` = `c * sqrt(nFires)`,
  which holds the AD term's share of the influence on the objective to 0.36-0.68 across six ELFs and
  the four `sizeLik` x `weighted` combinations. **This changes the default objective**: it was a fixed
  50, which gave 0.16-0.94 over the same range, balancing the two terms only for `sizeLik = "kde"`
  with `weighted = FALSE`. Pass `adWeight = 50` for the old behaviour.

# fireSenseUtils 0.2.3.9034

## Bug fixes

* `adStatistic()` (0.2.3.9031) multiplied integer counts, which overflow past about 46,000 simulated
  fires (e.g. 1,800 fires at `Nreps = 50`): the adTest term became `NA` with a warning, and DEoptim
  stops on a non-finite objective. It now computes in doubles. (9032 and 9033 are #73 and #74.)

# fireSenseUtils 0.2.3.9033

## Bug fixes

* `weighted = TRUE` did not weight. It computed `log(lik * log(size))`, which is
  `log(lik) + log(log(size))`: an offset, under which every fire's likelihood moved the SNLL by the
  same amount whatever its size. The weight now multiplies the log-likelihood. `weighted` takes
  `FALSE`, `TRUE` or `"log"` (`log(size)`), or `"sqrt"` (`sqrt(size)`); weights are divided by their
  mean over the fitted fires, so the SNLL keeps its scale. Objective values change when
  `weighted` is not `FALSE`.

# fireSenseUtils 0.2.3.9032

## New features

* `.objfunSpreadFit()` and `objFunInner()` gain `sizeLik` and `sizeLikDf`. `sizeLik = "t"` takes a
  fire's size likelihood from a Student-t on the square-root scale (mean and standard deviation of
  its simulated sizes, `sizeLikDf` degrees of freedom, default 5) instead of their kernel density.
  The kernel density is zero away from the simulated sizes, so a fire they never reach scores the
  `minLik` floor however far off it is; the t has no floor and penalises a miss by its distance.
  The default, `"kde"`, is unchanged. (0.2.3.9031 is the adTest fix, #72.)

# fireSenseUtils 0.2.3.9031

## Bug fixes

* The `"adTest"` term of `.objfunSpreadFit()` compared observed fires with each simulated fire's
  *mean* size over `Nreps`, which has a much shorter tail than single fires: on ELF 4.3 a model
  compared with one of its own replicates scored `50 * AD` = 3260. It now gets every replicate's
  fire (42 on the same comparison). Objective values change.
* New internal `adStatistic()` computes the Anderson-Darling statistic directly. `kSamples::ad.test()`
  also standardises it, in time quadratic in the sample: 4 s per evaluation with the larger sample,
  against 0.003 s. `kSamples` moves to Suggests.
  
# fireSenseUtils 0.2.3.9030

## Bug fixes

* `objFunInner()`: the fire-size likelihood compared the observed size with the square root of the
  simulated sizes (`demp(x = size, obs = sqrt(N))`, since 2021-02-10). Simulated fires are capped at
  `multiplier(size)`, so any fire above ~12 pixels scored the `minLik` floor whatever the parameters;
  only the smallest fires informed a fit. Both are now square-rooted. Objective values change, so
  the early-bail `thresh` of an existing fit no longer applies.

# fireSenseUtils 0.2.3.9029

## New features

* `fuelLogToLinear()`, `fuelLinearRange` and `isLinearFuelRange()`: the spread model now takes fuel
  biomass on the linear scale, divided by a fixed 1e4. `fireSenseCovariatesCreate()` still returns it
  as `logMinB()`, because it also builds the ignition covariates and its output is cached for every
  fitted polygon; `fireSense_SpreadFit` and `fireSense_SpreadPredict` both undo the log with
  `fuelLogToLinear()`. `fuelLinearRange` (`c(0, 1e4)`) is the `covMinMax` that performs the division,
  and `isLinearFuelRange()` recognises a linear fit from its stored `covMinMax_spread`, so parameters
  fitted on the log scale keep predicting as before. (0.2.3.9028 is `covCentre`, #67.)
# fireSenseUtils 0.2.3.9028

## Enhancements

* `.objfunSpreadFit()`, `objFunInner()` and `spreadProbFromIntegerCovs()` gain `covCentre`: values
  subtracted from the rescaled covariates. `NULL` (default) changes nothing. Centring is applied after
  the mutual-exclusivity step and the covariate range assertion.

# fireSenseUtils 0.2.3.9027

## Performance

* `objFunInner()` runs `SpaDES.tools::spread()` on the bounding box of each fire year's pixels
  instead of the whole landscape (new internal `cropToCells()`). `spread()` allocates
  landscape-length state on every call, and it is called `Nreps` times per fire year. With a
  one-cell margin the crop draws the same random numbers, so results do not change: identical
  objective values with identical seeds on ELFs 5.3.1, 5.3.2 and 13.1, and an evaluation 1.6-2.7x,
  2.6-3.8x and 1.4-1.7x faster.

# fireSenseUtils 0.2.3.9026

## Performance

* `objFunInner()` no longer scans the whole landscape once per fire year. The spreadProb values its
  bail tests summarise were recovered with `cells[cells > a | cells > b]`, four passes over a
  landscape-length vector that is zero except at that year's pixels (6.0M cells for ~41k pixels on
  ELF 5.3.1); they are now read from the spreadProb column. The vector is filled only when
  `spread()` will run, and is allocated numeric so filling it does not coerce it. Identical
  objective values with identical seeds; an evaluation is 1.1-1.4x faster on ELF 5.3.1.

# fireSenseUtils 0.2.3.9024

## Bug fixes

* new `makeFireSenseLCCDeps()`: the functions whose code affects what `makeFireSenseLCC()` returns,
  to pass as a cached call's `.cacheExtra`. `reproducible::Cache()` digests only the called
  function's own code, so callers have to name the functions it calls -- and which those are depends
  on `lccSource`, a run-time option. A caller that writes the list out is therefore wrong for the
  other source and goes stale when the default moves. That already happened: `fireSense_dataPrepFit`
  pinned `LandR::prepInputs_NTEMS_LCC_FAO()` and kept it after the default became SCANFI, so every
  SCANFI and CWIM change was invisible to the cache while NTEMS changes invalidated it for nothing.

# fireSenseUtils 0.2.3.9023

## Enhancements

* `makeFireSenseLCC()` gains `lccSource`, `"SCANFI"` by default (`options(fireSense.lccSource = )`), with
  `"NTEMS"` still available and unchanged. Biomass_borealDataPrep's default land cover is moving from NTEMS
  to SCANFI, and the fire models must be fitted on the land cover the simulation predicts with. SCANFI has
  no wetland classes, so they are added exactly as that module does: `LandR::prepInputs_CWIM()` for the
  wetland site layer and `LandR::wetlandToLCC()` to recode it, wet treed pixels to 81 and other wet
  flammable pixels to 80. Non-flammable (0) and water are never recoded. Checked on ELF 5.3.2's fit grid
  (8.1 M cells): the NTEMS path gives byte-identical output to 0.2.3.9022.

  The two LandR wetland functions are looked up at run time (PredictiveEcology/LandR#228), so this package
  installs and checks against a LandR without them; `lccSource = "SCANFI"` then stops with a message naming
  what is missing.

* `fireSenseCovariatesCreate()` gains `rstLCC` (and `treedWetlandLCC`, default 81). Given it, the covariates
  carry `treedWetland` (new constant `treedWetlandTxt`), 1 on treed wetland. Class 81 is a forested class, so
  those pixels otherwise reach the fire models only through their fuel biomass and look like upland forest.
  It is a site attribute, not a fuel state, so it is added after the `youngAge` exclusivity -- a burned bog is
  still wet -- and `mergePreparedCovs()` leaves it out of the ignition data's all-cover-is-zero filter.
  Without `rstLCC` nothing changes, so existing callers and their caches are untouched.
# fireSenseUtils 0.2.3.9022

## Enhancements

* `runDEoptim()` re-scores the final population after the fit: each member is evaluated `rescoreReps`
  (default 10) more times, on the same workers, with the early stop off, and the result is attached as
  `attr(DE, "finalRescore")`. New `rescorePopulation()` and `bestByReplicatedMean()` do the work, the
  second picking the `n` distinct members with the lowest replicated means. DEoptim evaluates a
  surviving member only once, so the values it holds are partly luck: in eight FireSense fits its best
  member ranked 1st to 6th of 60 by replicated mean, and the fitted-parameter ledger's "5 best" were five
  copies of that one member. The re-score costs about ten generations' worth of evaluations.

* `spreadFitAdditionalColNamesTxt` gains `covMinMax_spread`: prediction cannot rescale covariates as the
  fit did without it, and the ledger never stored it. Ledger readers must tolerate rows that predate it
  (see `fireSense_dataPrepFit`).

# fireSenseUtils 0.2.3.9020

## Bug fixes

* `rasterFireBufferDT()` drew its per-year seeds from the session's random stream, so two calls with
  identical inputs built different buffers unless the caller happened to have set the same seed --
  and nothing upstream did. `fireSense_dataPrepFit` caches this call, so its spread-fit buffers,
  spread points and covariates changed between runs of the same study area, and cached entries holding
  different data were kept apart only by an accident of their cache keys. #57 made the buffers the same
  across forked workers; this makes them the same across sessions. The new `seed` argument defaults to
  a digest of the inputs, the draws run under `withr::with_seed()`, and the session's random stream is
  no longer advanced. Buffers differ from those built by earlier versions, so cached buffers are rebuilt.

# fireSenseUtils 0.2.3.9019

## Enhancements

* `.objfunSpreadFit()` gains `pruneAbove` (default `Inf`), which makes its existing early-bail
  test adaptive. After the first of its two batches of fire years it compares the accumulated
  SNLL against `thresh * numYrsDone` -- a bound fixed for the whole fit, which therefore cannot
  tighten as the population improves. The test is now `min(thresh * numYrsDone, pruneAbove)`, so a
  caller running one DEoptim generation per call can pass the worst value the current population
  would accept. This is exact rather than heuristic: the second batch contributes a non-negative
  SNLL, so the first batch's value is a lower bound on the total, and any trial above `pruneAbove`
  would have been rejected by selection anyway -- the search trajectory is unchanged. It is worth
  doing because a DEoptim generation is synchronous: its wall time is the slowest of its `NP`
  evaluations, so the tail sets the clock.

# fireSenseUtils 0.2.3.9018

## Bug fixes

* `runDEoptim()` asks for about 10 workers per estimated parameter (`nCoresNeeded`, default
  `10 * length(lower)`) instead of a fixed 100, and DEoptim's `NP` is the number of workers the
  cluster was built with (clusters >= 0.0.33). It passes only the settings it chooses to
  `clusters:::DEoptimIterative2()`, whose defaults fill the rest; a complete `DEoptim.control()`
  list would have overridden them.
* `runDEoptim()` passes DEoptim settings to DEoptim. `.c` was sent to the objective function, which
  ignores it, so DEoptim always used its default `c`; it is now DEoptim's `c`. The new
  `DEoptimControl` list carries any other `DEoptim.control()` setting (`CR`, `F`, `p`, `reltol`, ...)
  through `clusters::clusterSetup(controlArgs = )`.
* `runDEoptim()` no longer fails with "missing value where TRUE/FALSE needed" where R has no
  OpenMP, as in the CRAN macOS builds: `RhpcBLASctl::omp_get_max_threads()` returns `NA` there.

# fireSenseUtils 0.2.3.9017

## Bug fixes

* `ELFmergePlan()` no longer fails with "non-character argument" when an ELF with too few fires has no
  neighbour at all, such as an ELF whose core touches no other ELF. That ELF is not fitted, as when its
  neighbours share no base with it.

# fireSenseUtils 0.2.3.9016

## New features

* ELFs with too few fires can be merged with a neighbour. `ELFneighbours()` measures the core border each
  pair of ELFs shares. `ELFmergePlan()` takes every ELF that `ELFfitStatus()` calls `"zero"` or `"few"`
  and pairs it with the neighbouring ELF of the same base and depth (another piece of the same split
  ecoprovince, or another whole ecoprovince of the same ecozone) that shares the longest border. If the two
  together reach both thresholds they merge; otherwise neither is fitted. `mergeELFs()` applies the plan to
  the ELF maps, `ELFmergedName()` names a merged ELF by its shared base and members' last parts (3.2.1 with
  3.2.4 is `"3.2.1_4"`), `ELFsSkipped()` lists the ELFs not fitted and `ELFrunName()` maps a merged member
  to its merged ELF.

## Bug fixes

* `ELFfireCounts()`, `ELFfitStatus()`, `ELFsExcluded()` and `ELFflammableArea()` are exported. They were
  documented as exported in 0.2.3.9014, but `NAMESPACE` was not regenerated, so no other package or module
  could call them.

# fireSenseUtils 0.2.3.9015

## Bug fixes

* `bufferToArea()` and `rasterFireBufferDT()` give the same buffers for the same seed. They pick buffer
  pixels at random, in forked workers when `cores > 1`, and each forked child seeded itself
  independently: the same call gave different buffers on every run, and different ones again with one
  core (61 of 5,000 buffer pixels differed between two runs of one year of ELF 11.2). Each polygon set,
  or year, now runs under a seed drawn from the session's stream, forked or not. Spread-fit data built
  with these functions change once as a result.

# fireSenseUtils 0.2.3.9007

## Bug fixes

* `getFirePoints_NFDB()` and `getFirePoints_NFDB_V2()` download the National Fire Database
  points from `.../current_version/NFDB_point_shp.zip`. CFS renamed the archive from
  `NFDB_point.zip`, which now returns HTTP 404, so no release after the copy already on disk
  (fires to 2024) could be fetched. The URL is in the internal `nfdbPointUrl()`, with a test.

# fireSenseUtils 0.2.3.9006

## Maintenance

* `parallel` is now declared in `Imports` (it was imported in `NAMESPACE` only). `covr` records
  coverage in forked children only for packages that declare `parallel`, so the forked code in
  `bufferToArea()` and `rasterFireBufferDT()` was reported as never run.

# fireSenseUtils 0.2.3.9005

## Bug fixes

* `bufferToArea()` and `rasterFireBufferDT()` with `cores > 1` no longer hang. GDAL keeps one
  worker-thread pool per process, created at the first multi-threaded raster write. A forked
  worker inherited that pool but none of its threads, and waited for them forever with 0 CPU.
  Forked workers now write rasters single-threaded (`terraOptions(threads = 1)`).

# fireSenseUtils 0.2.3.9004

## Bug fixes

* `fireSenseCloudParameters()` now downloads the shared parameter file from Google
  Drive on every call. It used `prepInputs(purge = 7, overwrite = TRUE)`, which never
  downloads again once a copy on disk matches CHECKSUMS.txt (`purge` only rebuilds
  those entries; `overwrite` only affects the written output), so a changed file on
  Drive was not seen. `url` may now also be the folder containing `targetFile`;
  `useCache` is ignored.

# fireSenseUtils 0.2.3.9003

## Performance

* `objFunInner()` no longer wraps its `spread()` replicate loop in
  `system.time()`. `system.time()` defaults to `gcFirst = TRUE`, so every fire year
  forced a full garbage collection, and the result was assigned to a variable that
  was never read. Measured on ELF 12.4 (1,737,132 cells, 18 fire years, `Nreps = 25`,
  in a 20-40 GB process), three consecutive objective-function evaluations went from
  82.7 / 84.0 / 83.9 s to 9.8 / 8.7 / 8.8 s -- about 9.5x -- with warm caches and no
  other change. In the profile the forced collections were 109.96 s of a 134 s
  evaluation, 82% of self time, against 6.44 s for all the `spread()` calls they were
  timing. It also explains why replicate count used to make no difference: the
  collection is once per fire year, outside the replicate loop. With it gone,
  `Nreps = 5` takes 3.2 s against 8.8 s at 25, so roughly 80% of an evaluation now
  scales with replicates as it always should have.

# fireSenseUtils 0.2.3.9002

## Bug fixes

* `objFunInner()` returned `ret` unconditionally but built it only inside
  `if (isTRUE(doFitting))`. With no test selected -- which is how
  `fireSense_SpreadFit`'s `mode = "debug"` calls the chain, passing `tests = ""`
  -- the branch is skipped and the call failed with `object 'ret' not found`,
  making debug mode unusable. `ret` is now initialised before the branch, so the
  function returns an empty list when nothing was asked of it.

# fireSenseUtils 0.2.3.9001

* `objFunInner()` now asks `SpaDES.tools::spread()` to skip its input checks by
  the name that function actually uses. It passed `skipChecks = TRUE`, which
  belongs to `spread3()`; `spread()` has no such argument, so it landed in `...`
  and did nothing. Every call therefore re-validated the whole per-cell
  `spreadProb` vector -- `na.omit()` copies it, `inRange()` scans it -- which is
  work proportional to the number of cells in the landscape, independent of how
  much actually burns, and this function calls `spread()` `Nreps` times per fire
  year. Measured on synthetic landscapes, with identical output:

  | landscape | before | after | speedup |
  | --- | --- | --- | --- |
  | 1M cells | 0.030 s | 0.016 s | 1.9x |
  | 4M cells | 0.074 s | 0.022 s | 3.4x |
  | 9M cells | 0.183 s | 0.036 s | 5.1x |

# fireSenseUtils 0.2.3

* `objFunSpread()`: the Anderson-Darling test now compares fire size distributions
  drawn from the *same* years on both sides. Years are simulated in two batches --
  the 2 with the largest total area burned, then the rest -- and the `adTest` block
  was gated on `ii == 2`, reading `results$fireSizes` after `results` had been
  overwritten by the second batch. So the simulated sample held only the
  small-fire years, while the observed sample used `historicalFiresAboveMin`
  unsubset, i.e. *every* year. Since the omitted years are selected as
  largest-area-burned, the observed sample retained an upper tail the simulated
  sample structurally could not have; `ad.test` is tail-sensitive and its result is
  multiplied by 50, so the only way `DEoptim` could shrink it was to inflate
  simulated fire sizes in ordinary years, biasing the fit toward over-prediction.
  Simulated sizes are now pooled across both batches (they were already being
  computed and discarded) and the test runs once after the loop, via the new
  internal `pooledFireSizes()`. Behaviour on the early-bail path is unchanged: a
  parameter set that fails the first batch still skips `adTest` entirely.
* `makeELFs()`: only run the NA-hole-filling `focal()` step when `x` is a
  `SpatRaster`. When `x` is (or defaults to) an `sf` of fire regime polygons there
  are no NA slivers to fill and `focal()` has no method for it, failing with
  `no method found for signature sf, data.frame`.

* `mergeAndSplitRas()`: write each call's per-ecoprovince `.tif` files into their own
  `ELFs_<digest>` subdirectory of `destinationPath`, keyed on `ecopRseg`, `ecopLCC`,
  `maxArea` and `field`. They previously went straight into `destinationPath` named
  only by the province code (`4.1.tif`), scattering ~36 anonymous files through a
  shared inputs directory and letting successive calls overwrite one another. Note
  this protects `destinationPath` only: `reproducible`'s cache-restore path collapses
  these to `cachePath/<basename>.tif`, dropping the cacheId, so distinct calls still
  collide there -- that is a `reproducible` issue this cannot fix.

* `fireSenseCloudParametersMap()` and `plotELFs()`: use `ELFs$poly` rather than
  treating the `makeELFs()` return value as a `SpatVector`. `makeELFs()` returns a
  list of rasters plus a `poly` element (`ELFsInStudyArea()` already unwraps it this
  way), so `terra::plot(ELFs)`, `ELFs$buffer`, `ELFs$ID` and `ELFs[keep, ]` were all
  operating on the list. Both call sites are fixed.

* Documentation regenerated with roxygen2 8.1.0 (was 8.0.0). Mostly formatting:
  8.1.0 emits one multi-symbol `importFrom()` per package instead of one line per
  symbol, so NAMESPACE shrinks considerably with no change to what is imported.
  One **API change** falls out of the upgrade: `spreadFitAdditionalColNames`
  (`R/objDefaults.R`) carries `@export` in its source but was not being exported --
  roxygen2 8.0.0 silently dropped it, and 8.1.0 honours it. It is now exported and
  documented, alongside the existing `spreadFitAdditionalColNamesTxt`.

* `getFirePoints_NFDB()` no longer drops columns. It previously subset to
  `c("YEAR", fireSizeColName)` and renamed those to `date`/`size_ha`, discarding
  `CAUSE` among everything else -- the reason the scfm modules explicitly avoid
  fireSenseUtils (`## NOTE: do not use fireSenseUtils - it removes the cause
  column`). All source columns are now retained, matching
  `getFirePoints_NFDB_V2()` and `scfmutils::getFirePoints_NFDB_scfm()`. The
  derived `size` column (fire size in pixels) is still added when `rasterToMatch`
  is supplied. **Breaking:** the `date` and `size_ha` output names are gone; use
  `YEAR` and `SIZE_HA` (#32).

* `getFirePoints_NFDB_V2()` now uses `fun` to load already-downloaded data, not
  just downloaded data. The cached branch hardcoded `st_read()`, so a caller
  passing `fun = "terra::vect"` (as `fireSense_dataPrepFit` does) got a
  `SpatVector` on the first run and an `sf` on every run after. The return class
  is now the same in both branches (#32).

* `getFirePoints_NFDB()` and `getFirePoints_NFDB_V2()`: fix inverted
  `redownloadIn`. The staleness threshold was `365 / redownloadIn`, so
  `redownloadIn = 0.5` gave a 730-day tolerance rather than the documented
  "redownload data older than 6 months". Now `365 * redownloadIn`. Only the
  default of `1` was unaffected (#32).

* `getFirePoints_NFDB()` and `getFirePoints_NFDB_V2()`: the staleness check
  errored with "the condition has length > 1" when `NFDB_pointPath` held more
  than one `NFDB_point*.shp`; now wrapped in `any()` (#32).

* `getFirePoints_NFDB_V2()`: restore the `NFDB_pointPath` non-NULL check, so the
  `NULL` default fails with a clear message instead of inside `Checksums()` (#32).

* `getFirePoints_NFDB()`: pass `useSAcrs = TRUE` to `postProcess()` in the
  already-downloaded branch, so the CRS no longer depends on whether a download
  happened; restore `reproducible.cacheSaveFormat` to its previous value on exit
  instead of overwriting it; drop the dead `SpaDES.core` requirement check (the
  package is only in Suggests and nothing in the function uses it) (#32).
* Replace the single `ggpubr::ggarrange()` call in `visualizeDE()` with
  `cowplot::plot_grid()`, and move `cowplot` from Suggests to Imports (it was
  already used, behind a `requireNamespace()` guard, in `plot_summaries.R`).
  `ggpubr` is dropped from Imports. This removes 14 packages from the
  dependency tree -- ggpubr, car, carData, pbkrtest, doBy, Deriv, lme4,
  quantreg, SparseM, MatrixModels, nloptr, minqa, abind and Formula.

  It also fixes R-CMD-check on the `oldrel-2` leg. `Deriv 4.3.0` (published
  2026-07-23) uses `R_ClosureFormals`, an R >= 4.5 C-API entry point, but
  declares no minimum R version, so it fails to compile on R 4.4.x with
  `'R_ClosureFormals' was not declared in this scope`. The dependency install
  then aborted and `rcmdcheck` died at `loadVignetteBuilder()`, which made the
  failure look like a vignette problem.

* `makeTSD()` is now general purpose: the pixels to age from fire history and the
  flammable mask can be supplied directly via the new `pixToUpdate` and
  `flammablePixels` arguments, instead of only through `lcc` (the `landcoverDT`
  from `fireSense_dataPrepFit`). `lcc` is now optional and, when supplied, still
  derives both vectors (the `fireSense_dataPrepFit`-specific behaviour is
  preserved behind an `if`); explicit arguments take precedence. Fully backwards
  compatible (#18).

* `Firesense_LCC_flammability` vignette: probe the LCC (`ftp.maps.canada.ca`) and
  fire-polygon (`cwfis.cfs.nrcan.gc.ca`) data servers up front and skip the live
  download/analysis chunks when either is unreachable, degrading to
  documentation-only (same as the existing macOS/`archive` path). This stops
  R-CMD-check from failing when the servers are unreachable from CI runners.
  Adds `curl` to Suggests.

* `makeFireSenseLCC()`: remove commented-out dead code (an unused majority-NA
  block aggregation path) from the aggregation step.

# fireSenseUtils 0.1.5

* Fix namespace conflict warning: remove blanket `import(data.table)` in favour of
  explicit `importFrom` declarations; remove `importFrom(purrr, transpose)` which
  was silently overriding `data.table::transpose` (all call sites already use
  `purrr::transpose()` with explicit namespace).
* Add missing `importFrom(data.table, setorder)` used in `DEoptimIterative`.

# fireSenseUtils 0.0.5

* TODO
