## The year's pixels and design matrix do not depend on the parameters being tried, so the objective builds
## them once per process and year (yearDesign()). The value of the objective must not change by it, and
## a different setting or different data must never get another fit's entry.

ydFixture <- function(nBuf = 41L, seed = 7) {
  fx <- wlFixture(nBuf)
  pix <- fx$buf$pixelID
  set.seed(seed)
  list(fx = fx,
       ann = data.table::data.table(pixelID = pix, cov2 = sample(0:1000, length(pix), replace = TRUE)),
       nonAnn = stats::setNames(list(data.table::data.table(
         pixelID = pix, cov = sample(0:1000, length(pix), replace = TRUE))), "2003"))
}

## objFunInner() on the real covariate pipeline (nothing mocked but the split of the parameters)
ydObjective <- function(d, seed = 1, env = parent.frame(), ...) {
  ## an older SpaDES.tools has no `checkLinkPars`; the draws are the same without it
  realSpread <- SpaDES.tools::spreadCpp
  if (!"checkLinkPars" %in% names(formals(realSpread)))
    local_mocked_bindings(spreadCpp = function(..., checkLinkPars) realSpread(...),
                          .package = "SpaDES.tools", .env = env)
  local_mocked_bindings(
    paramsSeparate = function(...) list(logisticPars = c(0.4, 1, 1), covPars = c(1, 0.8)),
    .package = "fireSenseUtils", .env = env)
  args <- list(
    yr = "2004", annDTx1000 = d$ann, par = 1, parsModel = NULL,
    annualFires = d$fx$fires, nonAnnualDTx1000 = d$nonAnn,
    annualFireBufferedDT = data.table::copy(d$fx$buf), indexNonAnnual = nonAnnualIndex(d$nonAnn),
    colsToUse = c("cov", "cov2"), covMinMax = NULL, mutuallyExclusive = NULL, doAssertions = TRUE,
    maxFireSpread = 1, lowerSpreadProb = 0.05, cells = numeric(3600), lanscape1stQuantileThresh = 1,
    r = wlLandscape, Nreps = 20L, doMADTest = TRUE, doADTest = TRUE, doYearArea = TRUE, doCrps = TRUE,
    plot.it = FALSE, verbose = 0, gateRefusal = "simulate")
  set.seed(seed)
  ## the fixture's buffers are small
  withCallingHandlers(
    do.call(fireSenseUtils:::objFunInner, utils::modifyList(args, list(...))),
    warning = function(w) if (grepl("too many fires", conditionMessage(w))) invokeRestart("muffleWarning"))
}

ydClear <- function() rm(list = ls(fireSenseUtils:::.yearDesignCache), envir = fireSenseUtils:::.yearDesignCache)

## the objective as it was: the cache never hits (each key is new), so the year is rebuilt every time
ydUncached <- function(d, ...) {
  n <- 0L
  local_mocked_bindings(yearDesignKey = function(...) list(n <<- n + 1L), .package = "fireSenseUtils")
  ydObjective(d, ...)
}

test_that("the objective is identical with the year's design cold, warm and not cached at all", {
  d <- ydFixture()
  ydClear()
  reference <- ydUncached(d)
  ydClear()
  cold <- ydObjective(d)
  expect_length(ls(fireSenseUtils:::.yearDesignCache), 1L)
  warm <- ydObjective(d)
  expect_identical(cold, reference)
  expect_identical(warm, reference)
  ## another seed, so the value is not one number that every path happens to give
  expect_identical(ydObjective(d, seed = 2), ydUncached(d, seed = 2))
})

test_that("the cached design is not changed by an evaluation", {
  d <- ydFixture()
  ydClear()
  ydObjective(d)
  des <- fireSenseUtils:::.yearDesignCache[["2004"]]
  before <- list(mat = data.table::copy(des$mat), pixelID = data.table::copy(des$pixelID))
  ydObjective(d, seed = 3)
  expect_identical(des$mat, before$mat)
  expect_identical(des$pixelID, before$pixelID)
})

test_that("a changed setting or changed data does not reuse the entry", {
  d <- ydFixture()
  ydClear()
  ydObjective(d)
  ## covCentre
  centred <- list(cov = 0.5, cov2 = 0.5)
  expect_identical(ydObjective(d, covCentre = centred), {ydClear(); ydUncached(d, covCentre = centred)})
  expect_false(identical(ydObjective(d, covCentre = centred), ydObjective(d)))
  ## colsToUse: the design matrix has other columns
  m1 <- fireSenseUtils:::.yearDesignCache[["2004"]]$mat
  des <- fireSenseUtils:::yearDesign("2004", d$ann, d$nonAnn, nonAnnualIndex(d$nonAnn), NULL, NULL, "cov", FALSE)
  expect_identical(colnames(des$mat), "cov")
  des2 <- fireSenseUtils:::yearDesign("2004", d$ann, d$nonAnn, nonAnnualIndex(d$nonAnn), NULL, NULL,
                                      c("cov", "cov2"), FALSE)
  expect_identical(colnames(des2$mat), c("cov", "cov2"))
  ## the data: another table of the same shape
  d2 <- ydFixture(seed = 8)
  expect_identical(ydObjective(d2), {ydClear(); ydUncached(d2)})
  expect_false(identical(ydObjective(d2), ydObjective(d)))
})

test_that("the crop is kept with the design and follows the ignition cells", {
  d <- ydFixture()
  design <- fireSenseUtils:::yearDesign("2004", d$ann, d$nonAnn, nonAnnualIndex(d$nonAnn), NULL, NULL,
                                        c("cov", "cov2"), FALSE)
  a <- fireSenseUtils:::yearCrop(design, wlLandscape, wlCell(30L, 30L))
  expect_identical(fireSenseUtils:::yearCrop(design, wlLandscape, wlCell(30L, 30L)), a)
  b <- fireSenseUtils:::yearCrop(design, wlLandscape, wlCell(1L, 1L))
  expect_false(identical(a$ncell, b$ncell))
})

test_that("the logistic's ceiling warning is given at every evaluation, not only when the design is built", {
  d <- ydFixture()
  ydClear()
  for (i in 1:2)  # the first builds the design, the second reads it
    expect_warning(ydObjective(d, maxFireSpread = 0.28), "first parameter of the logistic")
  expect_no_warning(ydObjective(d, maxFireSpread = 0.28, doAssertions = FALSE))
})


## The cached design of a fire year holds the integer data, not the doubles of the model (yearDesign()): design column
## j is a_j * x_j + b_j, so the linear predictor is sum_j (beta_j a_j) x_j plus a constant that designLinear() gives.
## Nothing the objective computes may change by it. The reference is the design as it was cached before: the doubles,
## as.matrix(spreadProbCovsOfYear()[, ..colsToUse]), with the intercept column.

diPix <- 1:300
diFixture <- function(seed = 5) {
  set.seed(seed)
  list(ann = data.table::data.table(pixelID = diPix, clim = sample(200:1000, 300, TRUE),
                                    clim2 = sample(0:1000, 300, TRUE)),
       nonAnn = list(`2000` = data.table::data.table(pixelID = diPix, fuel = sample(100:1000, 300, TRUE),
                                                     fuel2 = sample(0:900, 300, TRUE),
                                                     youngAge = as.integer(runif(300) < 0.2) * 1000L)))
}
diMinMax <- data.table::data.table(clim = c(0.1, 1.3), clim2 = c(0, 1), fuel = c(0.012, 1.02), fuel2 = c(0, 1), youngAge = c(0, 1))
diCentre <- list(clim = 0.41, clim2 = 0.52, fuel = 0.33, fuel2 = 0.2, youngAge = 0.05)
diMutex <- list(youngAge = c("fuel"))
diCols <- c(spreadInterceptTxt, "clim", "clim2", "fuel", "fuel2", "youngAge", "clim:fuel", "fuel:fuel2")

diDesign <- function(d, cols = diCols, covMinMax = diMinMax, covCentre = diCentre, mutex = diMutex) {
  ydClear()
  fireSenseUtils:::yearDesign("2004", data.table::copy(d$ann), data.table::copy(d$nonAnn), nonAnnualIndex(d$nonAnn),
                              covMinMax, mutex, cols, TRUE, covCentre)
}
## the design as the doubles of the model, as before the integers
diOld <- function(d, cols = diCols, covMinMax = diMinMax, covCentre = diCentre, mutex = diMutex) {
  covs <- fireSenseUtils:::spreadProbCovsOfYear("2004", data.table::copy(d$ann), data.table::copy(d$nonAnn), nonAnnualIndex(d$nonAnn),
                                                covMinMax, mutex, cols, TRUE, NULL, NULL, NULL, NULL, covCentre = covCentre)
  as.matrix(covs[, ..cols])
}
diMaxDiff <- function(a, b) max(abs(as.numeric(a) - as.numeric(b)), na.rm = TRUE)

test_that("the stored design is integers without the intercept, and puts back the design matrix", {
  d <- diFixture()
  des <- diDesign(d)
  expect_true(is.integer(des$mat))
  expect_identical(colnames(des$mat), c("clim", "clim2", "fuel", "fuel2", "youngAge"))
  expect_identical(colnames(des$extra), c("clim:fuel", "fuel:fuel2"))
  old <- diOld(d)
  back <- fireSenseUtils:::designMatrix(des)
  expect_identical(colnames(back), colnames(old))
  expect_identical(back[, spreadInterceptTxt], old[, spreadInterceptTxt])
  expect_identical(back[, c("clim:fuel", "fuel:fuel2")], old[, c("clim:fuel", "fuel:fuel2")])
  ## the cleared cells are -centre, as before; the affine fold changes the last bits only
  expect_lt(diMaxDiff(back, old), 1e-12)
  expect_gt(sum(des$mat[, "youngAge"] > 0), 0L)
  expect_true(all(back[des$mat[, "youngAge"] > 0, "fuel"] == old[des$mat[, "youngAge"] > 0, "fuel"] |
                    abs(back[des$mat[, "youngAge"] > 0, "fuel"] + diCentre$fuel) < 1e-12))
})

test_that("a year whose columns are not integer data keeps its doubles, with the same results", {
  d <- diFixture()
  d$nonAnn[[1]]$fuel2 <- d$nonAnn[[1]]$fuel2 + 0.5
  des <- diDesign(d)
  expect_true(is.double(des$mat))
  expect_equal(unname(des$a), rep(1, 5))
  expect_lt(diMaxDiff(fireSenseUtils:::designMatrix(des), diOld(d)), 1e-15)
  ## a zero of the mutually exclusive step that is no integer (covMinMax min * 1000 = 12.3) cannot be an integer either
  mm <- data.table::copy(diMinMax); data.table::set(mm, NULL, "fuel", c(0.0123, 1.02))
  des2 <- diDesign(diFixture(), covMinMax = mm)
  expect_true(is.double(des2$mat))
  expect_lt(diMaxDiff(fireSenseUtils:::designMatrix(des2), diOld(diFixture(), covMinMax = mm)), 1e-15)
})

## the spreadProb of the design as it was cached (doubles, intercept column) and as it is (integers, folded)
diBoth <- function(d, covPars, climateRef = NULL, cols = diCols, ...) {
  des <- diDesign(d, cols)
  old <- diOld(d, cols)
  lin <- fireSenseUtils:::designLinear(des, covPars, climateRef)
  list(old = spreadProbFromCovs(old, ..., covPars = covPars, climateRef = climateRef),
       new = spreadProbFromCovs(lin$mat, ..., covPars = lin$covPars, climateRef = lin$climateRef, offset = lin$offset))
}

test_that("spreadProb of every link and climate setting is that of the doubles", {
  d <- diFixture()
  b <- c(-0.7, 2, 1.5, -1.2, 0.8, -2, 1.1, -0.9)
  ## climate refs are on the design scale (centred): clim, clim2
  ref <- c(clim = 0.12, clim2 = -0.1)
  worst <- 0
  chk <- function(r) {
    expect_equal(r$new, r$old, tolerance = 1e-12)
    worst <<- max(worst, diMaxDiff(r$new, r$old))
  }
  chk(diBoth(d, b, logisticPars = c(0.27, 1, 1), lowerSpreadProb = 0.13))
  chk(diBoth(d, b, logisticPars = c(0.27, 1, 1, -0.3), lowerSpreadProb = 0.13, link = "logistic3pUpper"))
  chk(diBoth(d, b, ref, logisticPars = c(0.27, 1, 1), lowerSpreadProb = 0.13))
  chk(diBoth(d, b, as.list(ref), logisticPars = c(0.27, 1, 1), lowerSpreadProb = 0.13))
  for (lk in c("powerLaw", "powerLawSmooth")) {
    chk(diBoth(d, b, logisticPars = c(0.27, 1, 1), lowerSpreadProb = 0.13, link = lk))
    chk(diBoth(d, b, ref, logisticPars = c(0.2, 1, 1), lowerSpreadProb = 0.13, link = lk, powerLawPc50 = 0.3))
    chk(diBoth(d, b, ref, logisticPars = c(0.2, 1, 1), lowerSpreadProb = 0.13, link = lk, powerLawPc50 = 0.3, climateAtRef = TRUE))
  }
  chk(diBoth(d, b, ref, logisticPars = c(0.3, 1, 1), lowerSpreadProb = 0.13, link = "powerLawSmooth", powerLawPc50 = 0.3,
             activationIntercept = 1.2, lowerAsymptote = 0.13))
  chk(diBoth(d, b, logisticPars = c(0.27, 1, 1), lowerSpreadProb = 0.13, link = "richards"))
  ## no intercept, no interactions
  chk(diBoth(d, b[2:6], cols = c("clim", "clim2", "fuel", "fuel2", "youngAge"), logisticPars = c(0.27, 1, 1), lowerSpreadProb = 0.13))
  ## the null model: an intercept and nothing else
  chk(diBoth(d, 0.4, cols = spreadInterceptTxt, logisticPars = c(0.27, 1, 1), lowerSpreadProb = 0.13))
  message("max |spreadProb new - old| over these links: ", format(worst))
})

test_that("the objective is the same with the integer design as with the doubles it replaces", {
  d <- ydFixture()
  ## the objective as #282 had it: the doubles with an intercept column, and no folding
  oldDesign <- function(yr, ann, nonAnn, ind, covMinMax, mutex, cols, doAssertions, covCentre) {
    covs <- fireSenseUtils:::spreadProbCovsOfYear(yr, ann, nonAnn, ind, covMinMax, mutex, cols, doAssertions,
                                                  NULL, NULL, NULL, NULL, covCentre = covCentre)
    des <- new.env(); des$pixelID <- covs$pixelID; des$mat <- as.matrix(covs[, ..cols]); des
  }
  for (extra in list(list(), list(covCentre = list(cov = 0.3, cov2 = 0.4)),
                     list(covMinMax = data.table::data.table(cov = c(0, 1.2), cov2 = c(0, 1)),
                          covCentre = list(cov = 0.3, cov2 = 0.4)))) {
    ydClear()
    new <- do.call(ydObjective, c(list(d), extra))
    ydClear()
    old <- local({
      local_mocked_bindings(
        yearDesign = function(yr, annDTx1000, nonAnnualDTx1000, indexNonAnnual, covMinMax, mutuallyExclusive,
                              colsToUse, doAssertions, covCentre = NULL)
          oldDesign(yr, annDTx1000, nonAnnualDTx1000, indexNonAnnual, covMinMax, mutuallyExclusive, colsToUse,
                    doAssertions, covCentre),
        designLinear = function(design, covPars, climateRef = NULL)
          list(mat = design$mat, covPars = covPars, climateRef = climateRef, offset = 0),
        .package = "fireSenseUtils")
      do.call(ydObjective, c(list(d), extra))
    })
    expect_equal(new, old, tolerance = 1e-12)
    message("objective identical to the doubles: ", identical(new, old))
  }
})

test_that("the integer design is smaller than the doubles it stands for", {
  d <- diFixture()
  des <- diDesign(d)
  full <- diOld(d)
  stored <- as.numeric(utils::object.size(des$mat) + utils::object.size(des$extra))
  expect_lt(stored, as.numeric(utils::object.size(full)))
  d1 <- diDesign(d, c(spreadInterceptTxt, "clim", "clim2", "fuel", "fuel2", "youngAge"))
  expect_lt(as.numeric(utils::object.size(d1$mat)), 0.55 * as.numeric(utils::object.size(diOld(d, c(spreadInterceptTxt, "clim", "clim2", "fuel", "fuel2", "youngAge")))))
})
