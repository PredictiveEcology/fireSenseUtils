#' Read the fit ledger rows of a model for a study area
#'
#' What a module reads as its existing fit, for the spread model or the ignition (and escape) model. The rows
#' are chosen spatially, by `reproducible::CacheGeo()`: those whose polygons intersect `domain`, never by ELF name.
#'
#' The ledger read depends on the module's `doFit` and on `filename`:
#'
#' | `filename` | `doFit` | read |
#' |---|---|---|
#' | `"latest"` | any | [latestSpreadFits()] / [latestIgnitionFits()] over `cloudFolderID` |
#' | a file | `TRUE` or `NA` | that file in `cloudFolderID`; the module decides whether to fit or reuse |
#' | a file | `FALSE`, file has rows | that file (an ELF it lacks is the module's to stop on) |
#' | a file | `FALSE`, file missing or no rows | `"latest"` over `productionFolder`, with a message |
#'
#' A run that does not fit therefore needs no ledger of its own. The fallback is per file, never per ELF: a file
#' with rows but not for this ELF is read as it is, not topped up from the production folder. Nothing is written.
#'
#' With `"latest"` the combined rows go to a local file named by their content (`prepInputs()` would otherwise find
#' its checksum changed and try to download it).
#'
#' @param model `"spread"` or `"ignition"`.
#' @param filename The module's ledger filename: a file in `cloudFolderID`, or `"latest"`.
#' @param cloudFolderID The Google Drive folder holding the ledger files; `NULL` keeps a named ledger local, in
#'   `destinationPath`.
#' @param domain The study area, an `sf` object; `NULL` for all the rows of the ledger.
#' @param destinationPath Where the ledger files are downloaded.
#' @param doFit The module's `doFit` for this model: `TRUE`, `NA` or `FALSE`.
#' @param escapeDefinition With `"latest"`, the run's [escapeDefinition()]: rows fitted under another are skipped.
#'   `NULL` (default): not checked.
#' @param polygonIDs With `"latest"`, the polygons wanted, passed to [latestSpreadFits()] / [latestIgnitionFits()]
#'   (they stop reading files once each has a newer row). `NULL` (default): all.
#' @param productionFolder The folder the fallback reads: by default the model's production folder,
#'   [spreadFitLedgerFolder()] or [ignitionFitLedgerFolder()] with `testing = FALSE`, not a folder set by option.
#' @return What `CacheGeo()` returns: the ledger rows within `domain`, or `NULL`. Rows from "latest" (also the
#'   fallback) keep the attribute `"spreadFitFiles"` / `"ignitionFitFiles"` of [latestSpreadFits()] /
#'   [latestIgnitionFits()]: the file each polygon came from.
#' @export
readFitLedger <- function(model = c("spread", "ignition"), filename, cloudFolderID, domain, destinationPath,
                          doFit = NA, escapeDefinition = NULL, polygonIDs = NULL,
                          productionFolder = switch(model, spread = spreadFitLedgerFolder(testing = FALSE),
                                                    ignition = ignitionFitLedgerFolder(testing = FALSE))) {
  model <- match.arg(model)
  latestFits <- switch(model, spread = latestSpreadFits, ignition = latestIgnitionFits)
  filesAttr <- switch(model, spread = "spreadFitFiles", ignition = "ignitionFitFiles")
  prefix <- switch(model, spread = spreadFitFilePrefix, ignition = ignitionFitFilePrefix)
  purge <- 7                                         # download the named file again: it changes on Drive
  fallback <- FALSE
  ## the whole named file, as the fit writes it (CacheGeoLedger): missing and empty both read as no rows
  readNamed <- function()
    reproducible::CacheGeoRead(
      reproducible::CacheGeoLedger(filename, remote = cloudFolderID, destinationPath = destinationPath,
                                   key = "polygonID"), area = NULL)
  if (isFALSE(doFit) && !identical(filename, "latest")) {
    fallback <- NROW(readNamed()) == 0L
    if (fallback) {
      message("readFitLedger(): no rows in '", filename, "'; this run does not fit, so it reads the latest ",
              model, " fits in ", productionFolder)
      filename <- "latest"
      cloudFolderID <- productionFolder
    }
  }
  files <- NULL
  if (identical(filename, "latest")) {
    latest <- latestFits(cloudFolderID, destinationPath, polygonIDs = polygonIDs, escapeDefinition = escapeDefinition)
    if (is.null(latest))
      return(NULL)
    files <- attr(latest, filesAttr)
    if (is.null(domain)) {
      if (fallback) .messageFallback(latest, files)
      return(latest)
    }
    tf <- tempfile(fileext = ".rds")
    on.exit(unlink(tf), add = TRUE)
    saveRDS(latest, tf)
    filename <- paste0(prefix, "latest_", substr(tools::md5sum(tf), 1, 12), ".rds")
    ## jobs starting together write the same name and read it at once: copyFile() renames a temporary file into place
    reproducible::copyFile(tf, file.path(destinationPath, filename))
    cloudFolderID <- NULL
    purge <- FALSE                                   # local, with nothing to download it from
  }
  if (is.null(domain))
    return(if (NROW(rows <- readNamed()) == 0L) NULL else rows)
  out <- reproducible::CacheGeo(cloudFolderID = cloudFolderID, targetFile = filename, purge = purge,
                                domain = domain, action = "nothing", useCache = FALSE,
                                destinationPath = destinationPath, bufferOK = TRUE)
  if (fallback && NROW(out))
    .messageFallback(out, files)
  if (!is.null(files) && !is.null(out))
    attr(out, filesAttr) <- files                    # as latest*Fits() gives it: the file each polygon came from
  out
}

## Say which production file each fallback row came from.
.messageFallback <- function(rows, files)
  message("readFitLedger(): read from the production folder: ",
          paste0(as.character(rows$polygonID), " <- ", files[as.character(rows$polygonID)], collapse = "; "))
