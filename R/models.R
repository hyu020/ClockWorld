#' List bundled Clock.World models
#'
#' @return A data frame containing model identifiers and CpG counts.
#' @export
clockworld_models <- function() {
  parent <- utils::read.csv(system.file("extdata", "PARENT_FINAL_COEFFICIENTS_V4.csv", package = "ClockWorld"), stringsAsFactors = FALSE)
  lite <- utils::read.csv(system.file("extdata", "LITE_K3_TO_K12_FINAL_COEFFICIENTS_V4.csv", package = "ClockWorld"), stringsAsFactors = FALSE)
  data.frame(model = c("parent", paste0("lite_k", 3:12)),
             n_cpg = c(sum(parent$term != "(Intercept)"), vapply(3:12, function(k) sum(lite$k == k & lite$term != "(Intercept)"), integer(1))),
             assay_status = c("array model", rep("computational candidate; qMSP not analytically validated", 10)), stringsAsFactors = FALSE)
}

.clockworld_coefficients <- function(model = c("parent", "lite"), k = NULL) {
  model <- match.arg(model)
  if (model == "parent") return(utils::read.csv(system.file("extdata", "PARENT_FINAL_COEFFICIENTS_V4.csv", package = "ClockWorld"), stringsAsFactors = FALSE))
  if (length(k) != 1L || !is.numeric(k) || !k %in% 3:12) stop("For model='lite', k must be one integer from 3 through 12.", call. = FALSE)
  x <- utils::read.csv(system.file("extdata", "LITE_K3_TO_K12_FINAL_COEFFICIENTS_V4.csv", package = "ClockWorld"), stringsAsFactors = FALSE)
  x[x$k == k, c("term", "coefficient")]
}
