utils::globalVariables(c(
  ".BY", ".SD", "bestValue", "value", "iter", "lower95", "upper95", "var",
  "dif", "variable", "pred"
))

#' Default DEoptim population size for a fit
#'
#' The number of workers, and so the DEoptim population `NP`, [runDEoptim()] asks for when
#' `nCoresNeeded` is `NULL`: `20 + 10 * floor((nParams + 2) / 5)`, i.e. 30 for 4 to 7 parameters,
#' 40 for 8 to 12 and 50 for 13 to 15. Ten times the number of parameters was tested against other
#' sizes; 40 was a good middle with very little improvement above it, and the current spread ledgers
#' have 10 to 12 parameters, so every current ELF gets 40.
#'
#' @param nParams Integer. The number of parameters estimated (`length(lower)`).
#'
#' @return An integer.
#' @export
deoptimPopulationSize <- function(nParams) {
  as.integer(20L + 10L * floor((nParams + 2L) / 5L))
}

#' Run `DEoptim`
#'
#' Provides a wrapper around [DEoptim::DEoptim], setting up the multiple cluster connections.
#' This will only work if ssh keys are preconfigured on all machines (if using multiple machines).
#'
#' @param landscape A `SpatRaster` which has the correct metadata associated with
#'   the `pixelID` and cells of other objects in this function call.
#'
#' @param annualDTx1000 A list of data.table objects. Each list element will be from 1
#'   year, and it must be the same length as `fireBufferedListDT` and `historicalFires`.
#'   All covariates must be integers, and must be `1000x` their actual values.
#'
#' @param nonAnnualDTx1000 A list of data.table objects. Each list element must be named
#'   with a concatenated sequence of names from `names(annualDTx1000)`,
#'   e.g., `1991_1992_1993`.
#'   It should contain all the years in `names(annualDTx1000)`.
#'   All covariates must be integers, and must be `1000x` their actual values.
#'
#' @param fireBufferedListDT A list of data.table objects. It must be same length as
#'   `annualDTx1000`, with same names. Each element is a `data.table` with columns:
#'   `buff`...TODO: INCOMPLETE
#'
#' @param historicalFires A named list of `data.frame`s (one per year, names
#'   matching those of `annualDTx1000`), each with columns `cells` (pixel
#'   indices of fire ignitions) and `size` (fire size in pixels). Used as the
#'   observed reference against which simulated fires are scored.
#'
#' @param itermax Maximum number of iterations for the [DEoptim::DEoptim] algorithm.
#'   Passed to [DEoptim::DEoptim.control].
#'
#' @param initialpop Optional. A matrix or vector specifying the initial population
#'   for [DEoptim::DEoptim]. If `NULL`, [DEoptim::DEoptim] generates one.
#'   Passed to [DEoptim::DEoptim.control].
#'
#' @param NP Optional. The number of population members (individuals) in [DEoptim::DEoptim].
#'   If `NULL`, [DEoptim::DEoptim] sets a default. [DEoptim::DEoptim.control].
#'
#' @param trace Integer or Logical. Controls the level of tracing information
#'   printed by [DEoptim::DEoptim] during optimization. Passed to [DEoptim::DEoptim.control].
#'
#' @param strategy Integer `[1,10]`. Defines the [DEoptim::DEoptim] strategy variant to use.
#'   Passed to [DEoptim::DEoptim.control].
#'
#' @param cores A numeric (for running on localhost only) or a character vector of
#'   machine names (including possibly "localhost"), where
#'   the length of the vector indicates how many cores should be used on that machine.
#'
#' @param libPath Character vector of R package library directories, in order (e.g. a dev
#'   library, then a stable one); all are passed to [clusters::clusterSetup()], which ships
#'   them to the workers, leaving out R's own. They must exist on each machine, though the
#'   function will make sure they do internally. Not part of the `Cache()` key.
#'
#' @param logPath A character string indicating what file to write logs to. This
#'   `dirname(logPath)` must exist on each machine, though the function will make sure it
#'   does internally.
#'
#' @param doObjFunAssertions logical indicating whether to do assertions.
#'
#' @param paths list of paths containing the `cachePath` to store cache.
#'    Should likely be `cachePath(sim)`. See [SpaDES.core::paths].
#'
#' @param iterStep Integer. Must be less than `itermax`. This will cause [DEoptim::DEoptim] to run
#'   the `itermax` iterations in `ceiling(itermax / iterStep)` steps. At the end of
#'   each step, this function will plot, optionally, the parameter histograms (if
#'   `visualizeDEoptim` is `TRUE`)
#'
#' @param lower Numeric vector. Lower bounds for the parameters being optimized.
#'   Passed to [DEoptim::DEoptim].
#'
#'   If named and including `yearSpreadSD` (which must be last), the per-year random effect (a seasonal departure) of
#'   [.objfunSpreadFit()] (`fitYearSpreadSD`) is fitted, in the fit and in the re-score. Likewise `fireSpreadSD`, the
#'   per-fire random effect (`fitFireSpreadSD`; needs `wholeLandscape = TRUE`), which comes just before
#'   `yearSpreadSD`, or last without it. A fit without `fireSpreadSD` keeps its cache keys. With `activationIntercept`
#'   ([activationInterceptTxt]), right before them and without `maxAsymptote`, the fit is `spreadClimate = "activation"`
#'   (`fitActivationIntercept` of [.objfunSpreadFit()]); it needs `climateRef` and `powerLawPc50`.
#'
#' @param upper Numeric vector. Upper bounds for the parameters being optimized.
#'   Passed to [DEoptim::DEoptim].
#'
#' @template mutuallyExclusive
#'
#' @param formulaToFit Passed to [DEoptim::DEoptim]
#'
#' @param objFunCoresInternal Integer. The number of cores to use for potential
#'   parallelization *within* a single call to the objective function ([.objfunSpreadFit()]).
#'   This is distinct from the parallelization managed by [DEoptim::DEoptim] across population members.
#'
#' @param covMinMax,tests,maxFireSpread,Nreps,.verbose Passed to [.objfunSpreadFit()].
#'
#' @param covCentre Passed to [.objfunSpreadFit()] in the fit, the re-score and the profile and
#'   simulation diagnostics: values subtracted from the rescaled covariates, from [spreadCovCentre()]
#'   when the formula has an intercept. `NULL` (default) centres nothing, and then the call, and so its
#'   cache key, is what it was before this argument existed.
#' @param climateRef Passed to [.objfunSpreadFit()] in the fit, the re-score and the profile and simulation
#'   diagnostics: `NULL` (default) keeps climate under the `maxAsymptote` ceiling, and the call and its cache
#'   key are what they were; a named numeric ([spreadClimateRef()]) takes climate outside the ceiling
#'   ([spreadProbFromCovs()]).
#' @param powerLawPc50 Passed to [.objfunSpreadFit()] with `climateRef`: `NULL` (default), or the landscape's runaway
#'   threshold ([calibratePowerLaw()]), which with a power-law `link` puts climate in the ceiling ([spreadLinkInputs()]).
#'   `NULL` leaves the call and its cache key as they were.
#' @param pcAtP50 Passed to [.objfunSpreadFit()] like `powerLawPc50`: `TRUE` when `lower` has no `maxAsymptote` because
#'   p_c is fixed at `powerLawPc50`. `NULL` (default) leaves the call and its cache key as they were.
#' @param powerLawGamma The `"powerLaw"` and `"powerLawSmooth"` links' `gamma` ([powerLawLink()]), passed to [.objfunSpreadFit()] in the
#'   fit and the re-score. Used only with those links; with any other link it is left out of the cache
#'   keys ([powerLawOmitArgs()]) and the re-score's arguments, so they are what they were.
#' @param powerLawShape The `"powerLaw"` link's curvature exponent `shape` ([powerLawLink()]), fixed, passed like
#'   `powerLawGamma`. At its default, 1, it is left out of the cache keys and the re-score's arguments, so fits made
#'   before it existed are found.
#' @param lowerAsymptote,richardsNu The lower asymptote of the `"powerLawSmooth"` and `"richards"` links and the `nu` of
#'   `"richards"` ([powerLawSmoothLink()], [richardsLink()]), fixed, passed like `powerLawGamma`. Used only with those links;
#'   with any other link they are left out of the cache keys and the re-score's arguments ([powerLawOmitArgs()]).
#'
#' @param convergence `NULL` (default: `clusters`' options and defaults decide) or a list with any of
#'   `window`, `minGenerations`, `se`, `sdChange`: when [clusters::DEoptimIterative()] stops a fit
#'   whose population has stopped improving (see [clusters::deoptimConvergence()]). Unlike `plotEvery`, it is
#'   part of the fit's cache key when not `NULL`; `clusters` does not put it in any generation's key, so a
#'   fit that stopped early resumes from its cached generations and continues under a stricter rule.
#'
#' @param visualizeDEoptim Logical. If `TRUE`, then histograms will be made of [DEoptim::DEoptim] outputs.
#'
#' @param plotEvery Integer. Generations between DEoptim progress figures; the final figures are
#'   always drawn. Passed to `clusters::DEoptimIterative()`. It is not part of the fit's cache key,
#'   so changing it does not refit. Default 25.
#'
#' @param .plotSize List specifying plot `height` and `width`, in pixels.
#'
#' @param rep Integer. An identifier for the replication number of this optimization run.
#'   Used in cache tags and plot filenames. Default 1L.
#'
#' @param .plots Character string. Specifies the plot destination device (e.g., "screen", "png", "pdf").
#'   Passed to internal plotting functions (likely via [SpaDES.core::Plots()]).
#'   Default "screen".
#'
#' @param runName Character string used to label this run. Forwarded to
#'   `clusters::DEoptimIterative()` and used as a suffix for the cache `.functionName`
#'   so that runs with different `runName` values get distinct cache entries.
#'   Default `""` (no suffix).
#'
#' @param progressFile Passed to `clusters::DEoptimIterative()`: `NULL` (default) lets it choose
#'   `DEoptimProgress_<runName>.csv` in `visualizeDEoptim`; `FALSE` writes none; or a path. The file has
#'   one row per generation and a `FINISHED` row at the end. It is not part of the cache key.
#'
#' @param nCoresNeeded Integer. How many workers to request for the DEoptim cluster. `NULL` (the
#'   default) takes [deoptimPopulationSize()] of `length(lower)`: 30 for 4 to 7 parameters, 40 for
#'   8 to 12, 50 for 13 to 15. DEoptim's `NP` is set to the number of workers the cluster actually
#'   gets, so a smaller allocation means a smaller population.
#'
#' @param rescoreReps Integer. After the fit, each member of the final population is evaluated this
#'   many more times and the result is attached to the returned
#'   object as `attr(DE, "finalRescore")`, for [bestByReplicatedMean()]. `0` skips it.
#' @param profileReps Integer. If above 0, [profileCoefficients()] is run around the best member
#'   of the re-score, each point evaluated this many times, and attached as `attr(DE, "profile")`.
#'   Needs `rescoreReps > 0`. Costs about `6 * nCoefficients * profileReps` evaluations.
#' @param simulateMembers Integer. If above 0, that many best members of the re-score simulate the
#'   observed fires without the size cap ([simulateFireSizes()]), attached as `attr(DE, "fitSims")`
#'   for [scoreFireSizes()] and [linkSaturation()]. Needs `rescoreReps > 0`.
#' @param link Passed to [.objfunSpreadFit()] in the fit and the re-score: `NULL`,
#'   `"logistic3pUpper"` or one of [spreadLinearLinks]. Needed because DEoptim may hand the objective an unnamed `par`.
#' @param jumpTries,jumpMeanDist,yearAreaWeight,areaDistWeight Passed to [.objfunSpreadFit()], in the fit
#'   and the final-population re-score. Off by default (`0`).
#' @param annualAreaYearWeights Passed to [.objfunSpreadFit()], in the fit and the re-score: `"equal"` (default) or
#'   `"climate"`, which weights each year of the `crpsWeights$annualArea` term by `abs(z)` of the year's standardised climate,
#'   rescaled to average 1 (extreme-climate years count more; the term's scale is unchanged on average).
#'   `"equal"` adds nothing to the fit's cache key.
#' @param annualClimateCovariate,yearClimateZ Passed to [.objfunSpreadFit()], in the fit and the re-score: the climate covariate
#'   (default `"CMDsm"`, the ignition year-climate covariate) whose yearly mean gives the year climate `z` of the `"climate"` weights
#'   and of `crpsWeights$climateSlope`, and `z` itself when the covariate is not in `annualDTx1000` (`NULL`: not given, not in the cache key).
#' @param crpsWeights,gateRefusal Passed to [.objfunSpreadFit()], in the fit and the final-population re-score:
#'   the weights of its `tests = "crps"` objective (`NULL`, the default, is [crpsWeightsDefault()]; its `annualArea` weight, 0 by default, adds each year's area burned), and whether
#'   a year that fails the spread probability gates is scored as refused (`"minLik"`, default) or simulated
#'   (`"simulate"`). With the defaults they add nothing to the fit's cache key.
#' @param penaliseRunaways Passed to [.objfunSpreadFit()] in the fit and the re-score: `TRUE` (default)
#'   stops a simulated fire at the first open edge pixel of its buffer; it is cut either way. The edge
#'   and open pixels of every buffer are found here, once ([addBufferEdge()]).
#' @param runawayEdgeFrac,runawayEdgeMin,runawayBufferMultiple Passed to [.objfunSpreadFit()], which
#'   ignores them (see there); a non-`NULL` `runawayBufferMultiple` warns once.
#' @param penaliseCapHits Deprecated and ignored; use `penaliseRunaways`.
#' @param wholeLandscape Passed to [.objfunSpreadFit()] in the fit and the re-score: `TRUE` spreads every fire on
#'   all pixels of `annualDTx1000` (the whole landscape's tables), see there. `FALSE` (default) adds nothing to
#'   the fit's cache key; then a fitted ignition outside every buffer of its year (where spreadProb is 0) is
#'   warned about once.
#' @param escapeSizeHa Passed to [.objfunSpreadFit()] in the fit and the re-score: the size (ha) a
#'   fire must reach to count as escaped. `NULL` keeps the historical rules.
#' @param sizeLik,sizeLikDf,weighted,adWeight Passed to [.objfunSpreadFit()], in the fit AND in the
#'   final-population re-score, so both evaluate the same objective. The defaults are that function's.
#'   Before these existed, every fit used those defaults whatever the caller wanted.
#' @param .c Numeric in `(0, 1]`. DEoptim's `c`, the speed of crossover adaptation (used by
#'   `strategy = 6`). Passed to [DEoptim::DEoptim.control()]; a `c` in `DEoptimControl` wins.
#' @param DEoptimControl Named list of further [DEoptim::DEoptim.control()] settings (for example
#'   `CR`, `F`, `p`, `reltol`), passed through [clusters::clusterSetup()] to DEoptim. `NP` is the
#'   number of workers the cluster gets.
#'
#' @return The result of the `clusters::DEoptimIterative()` call. This is typically a list where
#' each element contains the [DEoptim::DEoptim] object state after a block of `iterStep` iterations.
#' The final element represents the state after `itermax` iterations or upon early stopping.
#'
#' @export
#' @importFrom clusters clusterSetup
#' @importFrom crayon blurred
#' @importFrom data.table rbindlist as.data.table set
#' @importFrom parallel clusterExport clusterEvalQ stopCluster
#' @importFrom parallelly makeClusterPSOCK
#' @importFrom reproducible Cache checkPath
#' @importFrom SpaDES.core P
#' @importFrom RhpcBLASctl blas_get_num_procs blas_set_num_threads omp_get_max_threads omp_set_num_threads
#' @importFrom utils install.packages installed.packages packageVersion
runDEoptim <- function(landscape,
                       annualDTx1000,
                       nonAnnualDTx1000,
                       fireBufferedListDT,
                       historicalFires,
                       itermax,
                       initialpop = NULL,
                       NP = NULL,
                       trace,
                       strategy,
                       cores = NULL,
                       paths,
                       libPath = .libPaths(),
                       logPath = tempfile(sprintf(
                         "runDEoptim_%s_",
                         format(Sys.time(), "%Y-%m-%d_%H%M%S")
                       ), fileext = ".log"),
                       doObjFunAssertions = getOption("fireSenseUtils.assertions", TRUE),
                       iterStep = 25,
                       lower,
                       upper,
                       mutuallyExclusive,
                       formulaToFit,
                       objFunCoresInternal,
                       covMinMax = covMinMax,
                       tests = "crps",
                       maxFireSpread,
                       Nreps,
                       .c = 0.5,
                       DEoptimControl = list(),
                       .verbose,
                       visualizeDEoptim = logPath,
                       .plots = "screen",
                       plotEvery = 25L,
                       .plotSize = list(height = 1600, width = 2000),
                       rep = 1L,
                       runName = "",
                       progressFile = NULL,
                       nCoresNeeded = NULL,
                       rescoreReps = 10L,
                       sizeLik = "kde",
                       sizeLikDf = 5,
                       weighted = TRUE,
                       adWeight = "auto",
                       link = NULL,
                       escapeSizeHa = NULL,
                       jumpTries = 0,
                       jumpMeanDist = 0,
                       yearAreaWeight = 0,
                       areaDistWeight = 0,
                       crpsWeights = NULL,
                       annualAreaYearWeights = "equal",
                       annualClimateCovariate = "CMDsm",
                       yearClimateZ = NULL,
                       gateRefusal = "minLik",
                       penaliseRunaways = TRUE,
                       runawayEdgeFrac = fireSenseRunawayEdgeFrac,
                       runawayEdgeMin = fireSenseRunawayEdgeMin,
                       runawayBufferMultiple = NULL,
                       profileReps = 0L,
                       simulateMembers = 0L,
                       penaliseCapHits = NULL,
                       covCentre = NULL,
                       convergence = NULL,
                       climateRef = NULL,
                       powerLawPc50 = NULL,
                       pcAtP50 = NULL,
                       powerLawGamma = spreadPowerLawGamma,
                       powerLawShape = spreadPowerLawShape,
                       lowerAsymptote = spreadProbFloor,
                       richardsNu = spreadRichardsNu,
                       wholeLandscape = FALSE) {
  checkObjectiveTests(tests)
  wholeLandscape <- checkWholeLandscape(wholeLandscape, penaliseRunaways, link)
  if (!wholeLandscape) warnIgnitionsOutsideBuffers(historicalFires, fireBufferedListDT)
  ## only a whole-landscape fit has the argument, so every other fit keeps its cache keys
  wholeLandscapeArg <- if (wholeLandscape) TRUE
  ## a fit's first cluster has no memory record yet; without a per-worker figure clusters places
  ## workers by free cores alone and can fill a host's memory (2026-10-09: core hung, landr killed workers)
  withr::local_options(clusters.workerMemoryGB =
                         getOption("clusters.workerMemoryGB", spreadFitWorkerMemoryGB))
  if (!is.null(penaliseCapHits)) deprecatedArgs("penaliseCapHits")
  ## the edge ring of each fire's buffer, once, before the tables go to the workers
  fireBufferedListDT <- addBufferEdge(fireBufferedListDT, landscape)
  if (isTRUE(is.na(cores))) cores <- NULL
  ## resolved to an integer before the cluster is built, so NULL and an explicit 40L are the same call
  if (is.null(nCoresNeeded)) nCoresNeeded <- deoptimPopulationSize(length(lower))
  origBlas <- blas_get_num_procs()
  if (origBlas > 1) {
    blas_set_num_threads(1)
    on.exit(blas_set_num_threads(origBlas), add = TRUE)
  }
  origOmp <- omp_get_max_threads()
  ## NA where R has no OpenMP (macOS CRAN builds)
  if (isTRUE(origOmp > 1)) {
    omp_set_num_threads(1)
    on.exit(omp_set_num_threads(origOmp), add = TRUE)
  }

  ####################################################################
  #  Cluster
  ####################################################################
  objsNeeded <- list(
    "landscape",
    "annualDTx1000",
    "nonAnnualDTx1000",
    "fireBufferedListDT",
    "historicalFires",
    "mutuallyExclusive"
  )

  neededPkgs <- c("magrittr", "raster", "data.table", "SpaDES.core",
                  "SpaDES.tools", "fireSenseUtils", "sf", "plyr",# "mirai",
                  "munsell")

  control <- clusters::clusterSetup(
    messagePrefix = as.character(rep), # .runName,
    strategy = strategy, itermax = itermax,
    cores = cores, # logPath = file.path(dataPath(sim)),
    ## deoptimPopulationSize() workers; clusterSetup() sets NP to the workers it gets
    nCoresNeeded = nCoresNeeded,
    libPath = libPath, NP = NP, runName = runName,
    logPath = logPath,
    objsNeeded = objsNeeded,
    pkgsNeeded = neededPkgs, envir = environment(),
    ## every DEoptim setting the caller gave reaches DEoptim; .c is DEoptim's c
    controlArgs = utils::modifyList(list(c = .c), as.list(DEoptimControl))
  )
  cl <- control$cluster # This is to test whether it is actually closed
  
  #####################################################################
  # DEOptim call
  #####################################################################
  ## name the parameters from `lower`. termsInDEoptim() called every non-formula parameter a "logit"
  ## term, so yearSpreadSD was reported as a third logistic parameter.
  covTerms <- spreadDesignCols(formulaToFit) # includes the intercept, if the formula has one
  logisticTerms <- setdiff(names(lower), c(covTerms, spreadRandomEffectTxt, activationInterceptTxt))
  message("Fitting ", length(lower), " parameters: logistic: ",
          if (length(logisticTerms)) paste(logisticTerms, collapse = ", ") else "none (maxAsymptote fixed at powerLawPc50)",
          "; covariates: ", paste(covTerms, collapse = ", "),
          if (activationInterceptTxt %in% names(lower)) paste0("; activation: ", activationInterceptTxt),
          if (fireSpreadSDTxt %in% names(lower)) paste0("; fire effect: ", fireSpreadSDTxt),
          if (yearSpreadSDTxt %in% names(lower)) paste0("; year effect: ", yearSpreadSDTxt))
  ## the random effects are fitted when the bounds include them; DEoptim passes `par` unnamed, so the objective is
  ## told explicitly
  reArgs <- spreadRandomEffectArgs(lower, wholeLandscape)
  fitYearSpreadSD <- reArgs$fitYearSpreadSD
  fitFireSpreadSDArg <- reArgs$fitFireSpreadSD
  fitActivationInterceptArg <- reArgs$fitActivationIntercept # NULL without it: the call and its key are what they were

  ## clusterSetup() digested the objects it shipped once; the fit, its re-score, profile and simulated members
  ## all run the objective on them
  shippedDigest <- clusters::shippedObjectsDigest(control)

  ## the yearly means do not change between evaluations: compute them once here, not in every one. They are not
  ## standardised: the objective standardises them over its own fit years (a non-fit year does not count). They are not
  ## in the cache key: they are a function of `annualDTx1000`, which is, and `yearClimateZ` as given is what the key keeps.
  yearClimateZFit <- fitYearClimateMeans(yearClimateZ, crpsWeights, annualDTx1000, annualClimateCovariate)

  # aaaa <<- 1; on.exit(rm(aaaa, envir = .GlobalEnv))
  DE <- Cache(
    clusters::DEoptimIterative(
      fn = fireSenseUtils::.objfunSpreadFit,
      # DE <- Cache(
      #   DEoptimIterative(
      itermax = itermax,
      lower = lower,
      upper = upper,
      ## only what was set here (NP from the built cluster, strategy, ...); DEoptimIterative()
      ## fills the rest, so passing a complete DEoptim.control() would override its defaults
      control = control,
      formulaToFit = formulaToFit,
      covMinMax = covMinMax,
      covCentre = covCentre,
      climateRef = climateRef,
      powerLawPc50 = powerLawPc50,
      pcAtP50 = pcAtP50,
      powerLawGamma = powerLawGamma,
      powerLawShape = powerLawShape,
      lowerAsymptote = lowerAsymptote,
      richardsNu = richardsNu,
      tests = tests,
      figurePath = visualizeDEoptim,
      maxFireSpread = maxFireSpread,
      objFunCoresInternal = objFunCoresInternal,
      Nreps = Nreps,
      .verbose = .verbose,
      mutuallyExclusive = mutuallyExclusive,
      doAssertions = doObjFunAssertions,
      # visualizeDEoptim = visualizeDEoptim,
      .plots = .plots,
      plotEvery = plotEvery,
      .plotSize = .plotSize,
      iterStep = iterStep,
      sizeLik = sizeLik,
      sizeLikDf = sizeLikDf,
      weighted = weighted,
      adWeight = adWeight,
      link = link,
      fitYearSpreadSD = fitYearSpreadSD,
      fitFireSpreadSD = fitFireSpreadSDArg,
      fitActivationIntercept = fitActivationInterceptArg,
      escapeSizeHa = escapeSizeHa,
      jumpTries = jumpTries,
      jumpMeanDist = jumpMeanDist,
      yearAreaWeight = yearAreaWeight,
      areaDistWeight = areaDistWeight,
      crpsWeights = crpsWeights,
      annualAreaYearWeights = annualAreaYearWeights,
      annualClimateCovariate = annualClimateCovariate,
      yearClimateZ = yearClimateZFit,
      gateRefusal = gateRefusal,
      penaliseRunaways = penaliseRunaways,
      runawayEdgeFrac = runawayEdgeFrac,
      runawayEdgeMin = runawayEdgeMin,
      runawayBufferMultiple = runawayBufferMultiple,
      wholeLandscape = wholeLandscapeArg,
      rep = rep,
      runName = runName,
      progressFile = progressFile,
      convergence = convergence),
    cachePath = paths$cachePath,
    ## how often progress figures are drawn, and where the progress file goes, do not change the fit
    omitArgs = c(".verbose", "plotEvery", "progressFile", powerLawOmitArgs(link, powerLawShape),
                 if (identical(gateRefusal, "minLik")) "gateRefusal",
                 if (identical(annualAreaYearWeights, "equal")) c("annualAreaYearWeights", "annualClimateCovariate"),
                 omitNullArgs(crpsWeights = crpsWeights, yearClimateZ = yearClimateZ, covCentre = covCentre, runawayBufferMultiple = runawayBufferMultiple,
                              convergence = convergence, climateRef = climateRef, powerLawPc50 = powerLawPc50, wholeLandscape = wholeLandscapeArg,
                              fitFireSpreadSD = fitFireSpreadSDArg, fitActivationIntercept = fitActivationInterceptArg,
                              pcAtP50 = pcAtP50)),
    ## The data the objective runs on reaches the workers through clusterSetup(objsNeeded), not as an
    ## argument above, so it is not in this key by itself: two held-out folds of one ELF shared their
    ## whole fit (2026-09-29). clusterSetup() digested those objects once; use that digest.
    .cacheExtra = shippedDigest
    , .functionName = paste0("DEoptimIterative_", runName)
    # , cacheId = "8448b6a37b54361b"
  ) # iteration 201 to 300

  ## The fit moves workers (rebalancing, dead-worker rebuilds) in its own copy of the cluster and
  ## stops the old ones, so `cl` may hold closed connections now: "invalid connection" in the
  ## rescore (ELF 5.2.1 fold 2, 2026-10-03). Use the cluster the workers are on now.
  cl <- clusters::currentCluster(cl)

  ## Re-score the final population `rescoreReps` times each, on the same workers. DEoptim's own values are partly luck;
  ## the caller picks its best members from these means (bestByReplicatedMean()).
  finalPop <- if (length(DE)) DE[[length(DE)]]$member$pop
  rescoreArgs <- list(formulaToFit = formulaToFit, covMinMax = covMinMax, tests = tests,
                      maxFireSpread = maxFireSpread, objFunCoresInternal = objFunCoresInternal,
                      Nreps = Nreps, mutuallyExclusive = mutuallyExclusive, doAssertions = FALSE,
                      verbose = 0, sizeLik = sizeLik, sizeLikDf = sizeLikDf,
                      weighted = weighted, adWeight = adWeight, link = link,
                      fitYearSpreadSD = fitYearSpreadSD, escapeSizeHa = escapeSizeHa,
                      jumpTries = jumpTries, jumpMeanDist = jumpMeanDist,
                      yearAreaWeight = yearAreaWeight, areaDistWeight = areaDistWeight,
                      penaliseRunaways = penaliseRunaways,
                      runawayEdgeFrac = runawayEdgeFrac, runawayEdgeMin = runawayEdgeMin)
  ## NULL adds nothing, so the cached re-score keeps its key
  rescoreArgs$covCentre <- covCentre
  rescoreArgs$climateRef <- climateRef
  rescoreArgs$powerLawPc50 <- powerLawPc50
  rescoreArgs$pcAtP50 <- pcAtP50
  omitted <- powerLawOmitArgs(link, powerLawShape)
  for (nm in setdiff(c("powerLawGamma", "powerLawShape", "lowerAsymptote", "richardsNu"), omitted))
    rescoreArgs[[nm]] <- get(nm)
  rescoreArgs$runawayBufferMultiple <- runawayBufferMultiple
  rescoreArgs$crpsWeights <- crpsWeights
  rescoreArgs$wholeLandscape <- wholeLandscapeArg
  rescoreArgs$fitFireSpreadSD <- fitFireSpreadSDArg
  rescoreArgs$fitActivationIntercept <- fitActivationInterceptArg
  if (!identical(gateRefusal, "minLik")) rescoreArgs$gateRefusal <- gateRefusal
  if (!identical(annualAreaYearWeights, "equal")) rescoreArgs$annualAreaYearWeights <- annualAreaYearWeights
  rescoreArgs$annualClimateCovariate <- annualClimateCovariate
  rescoreArgs$yearClimateZ <- yearClimateZ
  if (isTRUE(rescoreReps > 0) && !is.null(finalPop)) {
    colnames(finalPop) <- names(lower)
    attr(DE, "finalRescore") <- Cache(
      rescorePopulation,
      pop = finalPop, fn = fireSenseUtils::.objfunSpreadFit, reps = as.integer(rescoreReps), cl = cl,
      fnArgs = rescoreArgs,
      omitArgs = "cl",
      cachePath = paths$cachePath,
      .cacheExtra = shippedDigest,
      .functionName = paste0("rescoreFinalPopulation_", runName))
  }

  ## Diagnostics that need the workers, while they still hold the data (see ?fitDiagnostics)
  if (!is.null(attr(DE, "finalRescore")) && isTRUE(profileReps > 0 || simulateMembers > 0)) {
    top <- bestByReplicatedMean(finalPop, attr(DE, "finalRescore"), n = max(1L, simulateMembers))
    if (isTRUE(profileReps > 0))
      attr(DE, "profile") <- Cache(
        profileCoefficients,
        best = unlist(top$params[1]), pop = finalPop, fn = fireSenseUtils::.objfunSpreadFit,
        reps = as.integer(profileReps), cl = cl, fnArgs = rescoreArgs,
        omitArgs = "cl", cachePath = paths$cachePath, .cacheExtra = shippedDigest,
        .functionName = paste0("profileBestMember_", runName))
    if (isTRUE(simulateMembers > 0))
      attr(DE, "fitSims") <- Cache(
        simulateFireSizes,
        pop = top$params, fn = fireSenseUtils::.objfunSpreadFit, cl = cl, fnArgs = rescoreArgs,
        omitArgs = "cl", cachePath = paths$cachePath, .cacheExtra = shippedDigest,
        .functionName = paste0("simulateBestMembers_", runName))
  }
  DE
}

#' Make histograms of `DEoptim` object `pars`
#'
#' @param DE An object from a [DEoptim::DEoptim] call
#' @param cachePath A `cacheRepo` to pass to `showCache` and `loadFromCache` if `DE` is missing.
#' @param titles titles of plots
#' @param lower lower limit on x axis
#' @param upper upper limit on x axis
#'
#' @export
#' @importFrom data.table as.data.table
#' @importFrom graphics hist par
#' @importFrom reproducible loadFromCache showCache
#' @importFrom utils tail
#' @importFrom ggplot2 coord_cartesian ggtitle xlab theme_minimal
visualizeDE <- function(DE, cachePath, titles, lower, upper) {
  if (missing(DE)) {
    if (missing(cachePath)) {
      stop("Must provide either DE or cachePath")
    }
    message("DE not supplied; visualizing the most recent added to Cache")
    sc <- showCache(userTags = "DEoptim")
    cacheID <- tail(sc$cacheId, 1)
    DE <- reproducible::loadFromCache(cachePath, cacheId = cacheID)
  }
  if (is(DE, "list")) {
    DE <- tail(DE, 1)[[1]]
  }

  cc <- as.data.table(DE$member$pop)
  setnames(cc, titles)
  suppressWarnings(bb <- melt(cc))
  ff <- lapply(titles, function(p) {
    ggplot(bb[variable == p], aes(value)) +
      geom_histogram(bins = 15) + coord_cartesian(xlim = c(lower[p],upper[p])) +
      ggtitle(p) + xlab(NULL) +
      theme_minimal()
  })
  invisible(cowplot::plot_grid(plotlist = ff))
}

#' `termsInDEoptim`
#'
#' `termsInDEoptim()` is deprecated: it counted every parameter not in the formula as a "logit" term, so the per-year
#' random effect `yearSpreadSD` was reported as a third logistic parameter. `runDEoptim()` now
#' names the parameters with `names(lower)`.
#'
#' @param fireSense_spreadFormula The formula to be submitted to [DEoptim::DEoptim()],
#'                                from e.g., `sim$fireSense_spreadFormula`.
#'
#' @param numParams The number of parameters (TODO: improve description)
#'
#' @export
#' @rdname runDEoptim
termsInDEoptim <- function(fireSense_spreadFormula, numParams) {
  .Deprecated(msg = paste0("fireSenseUtils::termsInDEoptim() is deprecated; runDEoptim() names ",
                           "the parameters with names(lower)"))
  termsInForm <- attr(terms(as.formula(fireSense_spreadFormula, env = .GlobalEnv)), "term.labels")
  logitNumParams <- numParams - length(termsInForm)
  message("Using a ", logitNumParams, " parameter logistic equation")
  message("  There will be ", logitNumParams, " logit terms & ", numParams, " terms in all:")
  message("  ", paste(c(paste0("logit", seq(logitNumParams)), termsInForm), collapse = ", "))
  c(paste0("logit", seq(logitNumParams)), termsInForm)
}

#' The yearly climate means a spread fit's objective uses, computed once per fit
#'
#' `yearClimateZ` as given; else, when a CRPS term that reads the year climate (`annualArea` or `climateSlope`) has a
#' non-zero weight, the raw (not standardised) yearly means of `annualClimateCovariate` ([spreadYearClimate()]); else
#' `NULL`. The objective standardises them over its own fit years.
#'
#' @inheritParams runDEoptim
#' @return Named numeric, or `NULL`.
#' @keywords internal
fitYearClimateMeans <- function(yearClimateZ, crpsWeights, annualDTx1000, annualClimateCovariate) {
  if (!is.null(yearClimateZ)) return(yearClimateZ)
  cw <- utils::modifyList(crpsWeightsDefault(), as.list(crpsWeights))
  if (identical(as.numeric(cw$annualArea), 0) && identical(as.numeric(cw$climateSlope), 0)) return(NULL)
  spreadYearClimate(annualDTx1000, annualClimateCovariate, standardise = FALSE)
}
