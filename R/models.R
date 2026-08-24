#' List bundled Clock.World models
#'
#' @param generation One of `"v5"`, `"v4"`, or `"all"`.
#' @return A data frame containing model identifiers, generations, and CpG counts.
#' @export
clockworld_models <- function(generation = c("v5", "v4", "all")) {
  generation <- match.arg(generation)
  generations <- if (generation == "all") c("v5", "v4") else generation
  rows <- lapply(generations, function(g) {
    parent <- .clockworld_coefficients("parent", generation = g)
    ks <- if (g == "v5") c(3L, 4L, 5L, 6L, 8L, 11L, 12L) else 3:12
    lite <- lapply(ks, function(k) .clockworld_coefficients("lite", k, g))
    data.frame(generation = g, model = c("parent", paste0("lite_k", ks)),
               n_cpg = c(sum(parent$term != "(Intercept)"), vapply(lite, function(x) sum(x$term != "(Intercept)"), integer(1))),
               assay_status = c("array-scale computational model", rep("computational candidate; qMSP not analytically validated", length(ks))),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

.clockworld_coefficients <- function(model = c("parent", "lite"), k = NULL,
                                     generation = c("v5", "v4")) {
  model <- match.arg(model)
  generation <- match.arg(generation)
  suffix <- toupper(generation)
  if (model == "parent") {
    path <- system.file("extdata", paste0("PARENT_FINAL_COEFFICIENTS_", suffix, ".csv"), package = "ClockWorld")
    if (!nzchar(path)) stop("Bundled Parent coefficients are unavailable for generation=", generation, ".", call. = FALSE)
    return(utils::read.csv(path, stringsAsFactors = FALSE))
  }
  allowed <- if (generation == "v5") c(3L, 4L, 5L, 6L, 8L, 11L, 12L) else 3:12
  if (length(k) != 1L || !is.numeric(k) || !k %in% allowed)
    stop("For model='lite', k must be one of: ", paste(allowed, collapse = ", "), " for generation=", generation, ".", call. = FALSE)
  file <- if (generation == "v5") "LITE_K3_K4_K5_K6_K8_K11_K12_COEFFICIENTS_V5.csv" else "LITE_K3_TO_K12_FINAL_COEFFICIENTS_V4.csv"
  path <- system.file("extdata", file, package = "ClockWorld")
  if (!nzchar(path)) stop("Bundled Lite coefficients are unavailable for generation=", generation, ".", call. = FALSE)
  x <- utils::read.csv(path, stringsAsFactors = FALSE)
  x[x$k == k, c("term", "coefficient")]
}
