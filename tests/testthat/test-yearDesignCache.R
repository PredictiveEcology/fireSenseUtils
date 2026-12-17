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
