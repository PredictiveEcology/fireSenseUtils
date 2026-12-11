## newestLedgerSuffix(): the suffix of the newest production ledger, so a run with no named ledger can name the fit it uses

sp <- function(years, suffix) spreadFitFilenameFor(years, suffix)

test_that("the suffix of the newest file of the run's fire years, by the date in the suffix", {
  d <- withr::local_tempdir()
  fakeDrive(setNames(list(
    list(modified = "2026-12-01T10:00:00Z", ledger = ledgerRows("4.1", 1)),   # modified last, but an older fit
    list(modified = "2026-11-24T10:00:00Z", ledger = ledgerRows("4.1", 1)),
    list(modified = "2026-12-02T10:00:00Z", ledger = ledgerRows("4.1", 1))),  # newest, but other fire years
    c(sp(1986:2024, "_bufIndep20261024"), sp(1986:2024, "_crpsCauseAnnNat_20261118"), sp(1986:2025, "_x_20261201"))))
  expect_identical(newestLedgerSuffix("spread", c(1986, 2024), "folder", d), "_crpsCauseAnnNat_20261118")
})

test_that("ignition: the ignition file names", {
  d <- withr::local_tempdir()
  fakeDrive(setNames(list(list(modified = "2026-11-19T10:00:00Z", ledger = ledgerRows("4.1", 1)),
                          list(modified = "2026-11-20T10:00:00Z", ledger = ledgerRows("4.1", 1))),
                     c(ignitionFitFilenameFor(c(1986, 2024), "_crpsCauseAnnNat_20261118"),
                       sp(1986:2024, "_spreadOnly_20261130"))))
  expect_identical(newestLedgerSuffix("ignition", c(1986, 2024), "folder", d), "_crpsCauseAnnNat_20261118")
})

test_that("no ledger file of the fire years: an error naming the folder", {
  d <- withr::local_tempdir()
  fakeDrive(setNames(list(list(modified = "2026-11-24T10:00:00Z", ledger = ledgerRows("4.1", 1))),
                     sp(1986:2025, "_a_20261118")))
  expect_error(newestLedgerSuffix("spread", c(1986, 2024), "folder", d), "no fireSenseParams_1986-2024.*folder")
})

test_that("the default folder is the production folder, whatever the options say", {
  d <- withr::local_tempdir()
  seen <- NULL
  testthat::local_mocked_bindings(CacheGeoLs = function(remote, ...) {
    seen <<- remote
    data.frame(name = c(sp(1986:2024, "_a_20261118"), ignitionFitFilenameFor(c(1986, 2024), "_b_20261118")),
               modifiedTime = rep("2026-11-24T10:00:00Z", 2))
  }, .package = "reproducible")
  withr::local_options(fireSenseUtils.spreadFitLedgerFolder = "someTestingFolder",
                       fireSenseUtils.ignitionFitLedgerFolder = "someTestingFolder")
  expect_identical(newestLedgerSuffix("spread", c(1986, 2024), destinationPath = d), "_a_20261118")
  expect_identical(seen, spreadFitLedgerProductionFolder)
  expect_identical(newestLedgerSuffix("ignition", c(1986, 2024), destinationPath = d), "_b_20261118")
  expect_identical(seen, ignitionFitLedgerProductionFolder)
})

test_that("the listing is asked for in destinationPath, for offline runs", {
  d <- withr::local_tempdir()
  drive <- fakeDrive(setNames(list(list(modified = "2026-11-24T10:00:00Z", ledger = ledgerRows("4.1", 1))),
                              sp(1986:2024, "_crpsCauseAnnNat_20261118")))
  newestLedgerSuffix("spread", c(1986, 2024), "folder", d)
  expect_identical(drive$listed, list(remote = "folder", destinationPath = d))
})
