#' Small public whole-blood example for GlobalClock
#'
#' A list of 167 CpGs and 42 healthy whole-blood samples from GSE141682.
#' The samples span ages 18 to 62 years (21 female, 21 male), measured on
#' Illumina EPIC v1. Beta values were calculated from the public IDATs using
#' minfi preprocessNoob with single-sample dye correction. These are not the
#' ChAMP/BMIQ values posted in the original GEO sample tables.
#'
#' @format A list with `beta` (167-by-42 numeric matrix), `metadata`
#'   (sample_id, gsm, chronAge, sex, tissue, platform, accession) and `expected`
#'   (84 model/sample rows of age, DeltaAge and whole-cohort ResidualEAA).
#' @source \url{https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141682}
#' @details All 42 samples passed the retained sample quality criteria and have
#'   age metadata and finite values at the 167 model CpGs; no samples were
#'   excluded by prediction error. No missing values were artificially added.
#'   The example demonstrates use of the package, not a new validation cohort.
#'   CSV copies are in the installed package's extdata directory.
#' @examples
#' data(globalclock_example)
#' dim(globalclock_example$beta)
#' head(globalclock_example$metadata)
"globalclock_example"
