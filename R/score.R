#' Report structural probe coverage
#'
#' @param beta Numeric CpG-by-sample beta matrix with CpG row names.
#' @param model Either `"parent"` or `"lite"`.
#' @param k Lite model size supported by the selected generation.
#' @param generation Either `"v5"` (default) or `"v4"`.
#' @return A one-row data frame with required, observed, and missing probes.
#' @export
clockworld_probe_coverage <- function(beta, model = c("parent", "lite"), k = NULL,
                                      generation = c("v5", "v4")) {
  model <- match.arg(model); generation <- match.arg(generation)
  cf <- .clockworld_coefficients(model, k, generation)
  required <- cf$term[cf$term != "(Intercept)"]; observed <- intersect(required, rownames(beta)); missing <- setdiff(required, rownames(beta))
  data.frame(generation = generation, model = if (model == "parent") "parent" else paste0("lite_k", k), required_cpg = length(required), observed_cpg = length(observed),
             coverage = length(observed) / length(required), missing_cpg = paste(missing, collapse = ";"), stringsAsFactors = FALSE)
}

.validate_clockworld_beta <- function(beta) {
  if (!is.matrix(beta) || !is.numeric(beta)) stop("beta must be a numeric CpG-by-sample matrix.", call. = FALSE)
  if (is.null(rownames(beta)) || anyDuplicated(rownames(beta))) stop("beta must have unique CpG row names.", call. = FALSE)
  if (is.null(colnames(beta))) colnames(beta) <- paste0("sample_", seq_len(ncol(beta)))
  bad <- is.finite(beta) & (beta < 0 | beta > 1)
  if (any(bad)) stop("Finite beta values must lie in [0, 1].", call. = FALSE)
  beta
}

#' Score a frozen Clock.World model
#'
#' @param beta Numeric CpG-by-sample beta matrix.
#' @param model Either `"parent"` or `"lite"`.
#' @param k Lite model size supported by the selected generation.
#' @param missing_policy Currently only strict complete-probe scoring is allowed.
#' @param generation Either `"v5"` (default) or `"v4"`.
#' @return A list with prediction vector, QC table, and coefficients.
#' @export
score_clockworld <- function(beta, model = c("parent", "lite"), k = NULL,
                             missing_policy = "strict", generation = c("v5", "v4")) {
  model <- match.arg(model); generation <- match.arg(generation)
  if (!identical(missing_policy, "strict")) stop("Only missing_policy='strict' is supported for frozen Clock.World claims.", call. = FALSE)
  beta <- .validate_clockworld_beta(beta); cf <- .clockworld_coefficients(model, k, generation)
  required <- cf$term[cf$term != "(Intercept)"]; coverage <- clockworld_probe_coverage(beta, model, k, generation)
  prediction <- rep(NA_real_, ncol(beta)); names(prediction) <- colnames(beta)
  status <- if (coverage$coverage == 1) "OK" else "MISSING_REQUIRED_CPG"
  if (status == "OK") {
    complete <- colSums(!is.finite(beta[required, , drop = FALSE])) == 0L
    weights <- cf$coefficient[match(required, cf$term)]; intercept <- cf$coefficient[cf$term == "(Intercept)"]
    prediction[complete] <- as.numeric(intercept + crossprod(weights, beta[required, complete, drop = FALSE]))
    if (any(!complete)) status <- "SAMPLE_LEVEL_MISSING_BETA"
  }
  qc <- data.frame(sample_id = colnames(beta), generation = generation, model = if (model == "parent") "parent" else paste0("lite_k", k),
                   structural_coverage = coverage$coverage, prediction_available = is.finite(prediction), status = ifelse(is.finite(prediction), "OK", status), stringsAsFactors = FALSE)
  list(predicted_age = prediction, qc = qc, coverage = coverage, coefficients = cf,
       provenance = list(version = "0.3.0", model_generation = paste0("Clock.World ", toupper(generation), " remediation"),
                         missing_policy = "strict", qMSP_analytical_validation = FALSE,
                         clinical_use = "not validated"))
}
