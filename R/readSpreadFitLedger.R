#' Read the SpreadFit ledger rows for a study area
#'
#' The rows are chosen spatially, by `reproducible::CacheGeo()`: those whose polygons intersect `domain`
#' (the study area), never by ELF name. Used by `fireSense_dataPrepFit` and, in a run without it,
#' `fireSense_dataPrepPredict`. This is [readFitLedger()] for the spread model; see there for `"latest"`
#' and for what a run that only reads a fit (`doFit = FALSE`) does when its own ledger file is not there.
#'
#' @param spreadFitFilename The module's `spreadFitFilename`: a file in `cloudFolderID`, or `"latest"`.
#' @param cloudFolderID The Google Drive folder holding the ledger files.
#' @param domain The study area, an `sf` object.
#' @param destinationPath Where the ledger files are downloaded.
#' @param escapeDefinition With `"latest"`, the run's [escapeDefinition()]: rows fitted under another are skipped
#'   (see `latestSpreadFits()`). `NULL` (default): not checked.
#' @param doFit The module's `doFit` (`TRUE`, `NA` or `FALSE`), see [readFitLedger()]. Default `NA`: the named file only.
#' @return What `CacheGeo()` returns: the ledger rows within `domain`, or `NULL`.
#' @export
readSpreadFitLedger <- function(spreadFitFilename, cloudFolderID, domain, destinationPath, escapeDefinition = NULL,
                                doFit = NA) {
  readFitLedger("spread", spreadFitFilename, cloudFolderID, domain, destinationPath, doFit = doFit,
                escapeDefinition = escapeDefinition)
}
