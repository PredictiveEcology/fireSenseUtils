## readFitLedger(): which ledger a module reads as its existing fit, by doFit and filename. Local ledgers
## (cloudFolderID = NULL); the "latest" listing of a Drive folder is mocked, as in test-readSpreadFitLedger.R.

square <- function(x0, crs = 3978) {
  sf::st_sfc(sf::st_polygon(list(rbind(c(x0, 0), c(x0 + 1e4, 0), c(x0 + 1e4, 1e4), c(x0, 1e4), c(x0, 0)))),
             crs = crs)
}
## a ledger as the fits write it: one row per polygon, geometry, crs, parameters
ledger <- function(ids, value) {
  geoms <- do.call(c, lapply(ids, function(id) square(as.numeric(sub(".*\\.", "", id)) * 2e4)))
  df <- data.frame(polygonID = ids, objFunVal = value, crs = I(rep(sf::st_crs(3978)$wkt, length(ids))))
  df$geometry <- geoms
  df
}
domain41 <- function() sf::st_as_sf(square(1 * 2e4))                    # polygon 4.1
domain43 <- function() sf::st_as_sf(square(3 * 2e4))                    # polygon 4.3
saveLedger <- function(dir, file, ids, value) saveRDS(ledger(ids, value), file.path(dir, file))
## `latest*Fits()` of the production folder: records the folder asked, gives the rows with their source files
mockLatest <- function(model, rec, env = parent.frame()) {
  fun <- function(cloudFolderID, destinationPath, polygonIDs = NULL, escapeDefinition = NULL) {
    rec$folder <- c(rec$folder, cloudFolderID)
    out <- ledger(c("4.1", "4.3"), c(10, 30))
    attr(out, if (model == "spread") "spreadFitFiles" else "ignitionFitFiles") <- c("4.1" = "prodA.rds", "4.3" = "prodB.rds")
    out
  }
  args <- list(fun); names(args) <- if (model == "spread") "latestSpreadFits" else "latestIgnitionFits"
  do.call(testthat::local_mocked_bindings, c(args, list(.package = "fireSenseUtils", .env = env)))
}

for (model in c("spread", "ignition")) {
  local({
    model <- model
    read <- function(filename, d, doFit, domain = domain41(), ...)
      readFitLedger(model, filename, NULL, domain, d, doFit = doFit, productionFolder = "prodFolder", ...)

    test_that(paste(model, ": 'latest' reads the newest fits of the folder, whatever doFit"), {
      d <- withr::local_tempdir(); rec <- new.env(); mockLatest(model, rec)
      for (doFit in list(TRUE, NA, FALSE)) {
        out <- suppressMessages(readFitLedger(model, "latest", "someFolder", domain43(), d, doFit = doFit,
                                              productionFolder = "prodFolder"))
        expect_identical(as.character(out$polygonID), "4.3")
      }
      expect_identical(rec$folder, rep("someFolder", 3))              # not the production folder
    })

    test_that(paste(model, ": doFit NA or TRUE reads only the named file, even when it is empty or missing"), {
      d <- withr::local_tempdir(); rec <- new.env(); mockLatest(model, rec)
      saveLedger(d, "mine.rds", "4.1", 1)
      for (doFit in list(NA, TRUE))
        expect_equal(read("mine.rds", d, doFit)$objFunVal, 1)
      expect_null(read("absent.rds", d, NA))
      expect_null(rec$folder)                                          # latest*Fits() never called
    })

    test_that(paste(model, ": doFit FALSE with a named file that has rows reads it"), {
      d <- withr::local_tempdir(); rec <- new.env(); mockLatest(model, rec)
      saveLedger(d, "mine.rds", c("4.1", "4.3"), c(1, 3))
      out <- read("mine.rds", d, FALSE)
      expect_equal(out$objFunVal, 1)
      expect_null(rec$folder)
    })

    test_that(paste(model, ": doFit FALSE with the named file missing reads the production folder, with a message"), {
      d <- withr::local_tempdir(); rec <- new.env(); mockLatest(model, rec)
      expect_message(out <- read("absent.rds", d, FALSE), "prodA.rds")
      expect_identical(rec$folder, "prodFolder")
      expect_identical(as.character(out$polygonID), "4.1")
      expect_equal(out$objFunVal, 10)
      expect_false(file.exists(file.path(d, "absent.rds")))            # nothing written under the run's name
    })

    test_that(paste(model, ": doFit FALSE with the named file empty reads the production folder"), {
      d <- withr::local_tempdir(); rec <- new.env(); mockLatest(model, rec)
      saveRDS(ledger("4.1", 1)[integer(0), , drop = FALSE], file.path(d, "empty.rds"))
      expect_message(out <- read("empty.rds", d, FALSE), "empty.rds")
      expect_identical(rec$folder, "prodFolder")
      expect_equal(out$objFunVal, 10)
    })

    test_that(paste(model, ": doFit FALSE with a file that lacks this ELF is not topped up from production"), {
      d <- withr::local_tempdir(); rec <- new.env(); mockLatest(model, rec)
      saveLedger(d, "other.rds", "4.3", 3)                             # has rows, not for 4.1
      out <- read("other.rds", d, FALSE)
      expect_true(NROW(out) == 0L || !"4.1" %in% out$polygonID)
      expect_null(rec$folder)
    })

    test_that(paste(model, ": domain NULL reads all the rows of the named file, or of the production fallback"), {
      d <- withr::local_tempdir(); rec <- new.env(); mockLatest(model, rec)
      saveLedger(d, "mine.rds", c("4.1", "4.3"), c(1, 3))
      expect_equal(read("mine.rds", d, NA, domain = NULL)$objFunVal, c(1, 3))
      expect_equal(read("mine.rds", d, FALSE, domain = NULL)$objFunVal, c(1, 3))
      expect_null(rec$folder)
      expect_null(read("absent.rds", d, NA, domain = NULL))
      expect_message(out <- read("absent.rds", d, FALSE, domain = NULL), "prodA.rds")
      expect_equal(out$objFunVal, c(10, 30))                           # every polygon, not one study area
      expect_identical(rec$folder, "prodFolder")
    })
  })
}

test_that("rows of the latest path keep the file each polygon came from, also from the fallback", {
  d <- withr::local_tempdir()
  for (model in c("spread", "ignition")) {
    mockLatest(model, new.env())
    a <- if (model == "spread") "spreadFitFiles" else "ignitionFitFiles"
    out <- suppressMessages(readFitLedger(model, "latest", "f", domain41(), d))
    expect_identical(attr(out, a)[["4.1"]], "prodA.rds")
    out <- suppressMessages(readFitLedger(model, "absent.rds", NULL, domain41(), d, doFit = FALSE, productionFolder = "p"))
    expect_identical(attr(out, a)[["4.1"]], "prodA.rds")
  }
})

test_that("polygonIDs go to the latest-fits listing", {
  d <- withr::local_tempdir(); asked <- NULL
  local_mocked_bindings(latestSpreadFits = function(cloudFolderID, destinationPath, polygonIDs = NULL, escapeDefinition = NULL) {
    asked <<- polygonIDs; ledger("4.1", 1) }, .package = "fireSenseUtils")
  readFitLedger("spread", "latest", "f", NULL, d, polygonIDs = c("4.1", "4.3"))
  expect_identical(asked, c("4.1", "4.3"))
})

test_that("the fallback folder is the production folder, not the one an option sets", {
  rec <- new.env(); mockLatest("spread", rec)
  withr::local_options(fireSenseUtils.spreadFitLedgerFolder = "optionFolder")
  d <- withr::local_tempdir()
  suppressMessages(readFitLedger("spread", "absent.rds", NULL, domain41(), d, doFit = FALSE))
  expect_identical(rec$folder, "optionFolder")                         # the production option is the package default
  rec$folder <- NULL
  withr::local_options(fireSenseUtils.spreadFitLedgerFolderTesting = "testingFolder")
  suppressMessages(readFitLedger("spread", "absent.rds", NULL, domain41(), d, doFit = FALSE))
  expect_identical(rec$folder, "optionFolder")                         # never the testing folder
})
