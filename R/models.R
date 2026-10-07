#' List the two bundled GlobalClock models
#' @return A data frame of model names, CpG counts, intercepts, input scale,
#'   output unit and sources.
#' @export
#' @examples
#' clockworld_models()
clockworld_models <- function() {
  utils::read.csv(system.file("extdata", "models.csv", package = "ClockWorld"),
                  stringsAsFactors = FALSE)
}
.model_cache <- new.env(parent = emptyenv())
.select_models <- function(model) {
  if (!is.character(model) || !length(model) || anyNA(model) ||
      any(!model %in% c("GC160", "GC12")) || anyDuplicated(model))
    stop("Use model = 'GC160', 'GC12', or c('GC160', 'GC12'). Historical parent/lite models require an older package tag.", call. = FALSE)
  model
}
.globalclock_model <- function(model) {
  .select_models(model)
  if (exists(model, .model_cache, inherits = FALSE)) return(get(model, .model_cache))
  entry <- clockworld_models()
  entry <- entry[entry$model == model, , drop = FALSE]
  w <- utils::read.csv(system.file("extdata", paste0(model, "_coefficients.csv"),
                                 package = "ClockWorld"))
  if (nrow(entry) != 1L || nrow(w) != entry$n_cpg ||
      !all(c("cpg", "coefficient", "training_median") %in% names(w)) ||
      anyNA(w$cpg) || anyDuplicated(w$cpg) || any(!is.finite(w$coefficient)) ||
      any(!is.finite(w$training_median)) ||
      any(w$training_median < 0 | w$training_median > 1))
    stop("Invalid bundled GlobalClock coefficients.", call. = FALSE)
  result <- list(intercept = entry$intercept, weights = w)
  assign(model, result, .model_cache)
  result
}
