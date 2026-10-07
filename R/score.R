 .valid_ids <- function(ids, label) {
  if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    stop(label, " must be non-empty, unique identifiers.", call. = FALSE)
}
.validate_beta <- function(beta) {
  if (!is.matrix(beta) || !is.numeric(beta) || !nrow(beta) || !ncol(beta))
    stop("beta must be a non-empty numeric CpG-by-sample matrix.", call. = FALSE)
  .valid_ids(rownames(beta), "CpG row names")
  .valid_ids(colnames(beta), "Sample column names")
  if (any(is.infinite(beta)) || any(is.finite(beta) & (beta < 0 | beta > 1)))
    stop("beta must contain values in [0, 1] or NA.", call. = FALSE)
  beta
}
.model_input <- function(beta, model) {
  m <- .globalclock_model(model); w <- m$weights
  x <- matrix(NA_real_, nrow(w), ncol(beta), dimnames = list(w$cpg, colnames(beta)))
  j <- match(w$cpg, rownames(beta)); present <- !is.na(j)
  x[present, ] <- beta[j[present], , drop = FALSE]
  observed <- is.finite(x)
  coverage <- data.frame(sample_id = colnames(beta), model = model,
    required_cpg_n = nrow(w), structural_cpg_n = sum(present),
    structural_coverage = mean(present), observed_cpg_fraction = colMeans(observed),
    observed_abs_weight_fraction = as.numeric(crossprod(abs(w$coefficient), observed)) /
      sum(abs(w$coefficient)), missing_cpg_n = colSums(!observed),
    stringsAsFactors = FALSE)
  list(m = m, x = x, observed = observed, coverage = coverage)
}

#' Report per-sample GlobalClock probe coverage
#' @param beta Numeric CpG-by-sample beta matrix with unique row and column names.
#' @param model One or both of `"GC160"` and `"GC12"`.
#' @return A sample-by-model table of structural, valid-value and absolute-weight
#'   coverage. Missing rows and missing values are both counted.
#' @export
#' @examples
#' data(globalclock_example)
#' clockworld_probe_coverage(globalclock_example$beta)
clockworld_probe_coverage <- function(beta, model = c("GC160", "GC12")) {
  beta <- .validate_beta(beta); model <- .select_models(model)
  do.call(rbind, lapply(model, function(id) .model_input(beta, id)$coverage))
}

#' Compute GlobalClock methylation age and age acceleration
#' @param beta Numeric CpG-by-sample beta matrix with unique row and column names.
#' @param model One or both of `"GC160"` and `"GC12"`; default is both.
#' @param chronAge Optional chronological ages in years. Named vectors are
#'   matched by identifier; unnamed vectors follow beta columns.
#' @param missing_policy `"strict"` or explicit `"training_median"`. Imputation
#'   requires at least 80\% valid CpGs and 90\% observed absolute coefficient
#'   weight, and uses only the bundled training medians.
#' @param eaa_method Measures: `"DeltaAge"`, `"ResidualEAA"`, `"IEAA"`.
#' @param cellCounts Optional sample-by-cell-type proportion matrix for IEAA.
#' @param reference_samples Optional reference sample IDs or logical selector.
#' @param reference A reusable reference from `compute_eaa()`, or a model-named
#'   list from `attr(score_globalclock(...), "eaa_reference")`.
#' @param group Optional group vector for separate reference regressions.
#' @return A sample-by-model data frame of ages, coverage, imputation and EAA
#'   with individual computation statuses. Attribute `eaa_reference` stores
#'   model-specific reusable regressions. Ages and accelerations are in years.
#' @details Uses the frozen intercept and raw-beta coefficients without additional
#'   standardization. Chronological age is used only for acceleration. Old
#'   parent/lite selectors require historical package tags. A reference for
#'   strict scoring must not be applied to imputed scores, or vice versa.
#' @export
#' @examples
#' data(globalclock_example)
#' d <- globalclock_example
#' age <- setNames(d$metadata$chronAge, d$metadata$sample_id)
#' result <- score_globalclock(d$beta, chronAge = age)
#' head(result[, c("sample_id", "model", "DNAmAge", "DeltaAge", "ResidualEAA")])
score_globalclock <- function(beta, model = c("GC160", "GC12"), chronAge = NULL,
  missing_policy = c("strict", "training_median"),
  eaa_method = c("DeltaAge", "ResidualEAA"), cellCounts = NULL,
  reference_samples = NULL, reference = NULL, group = NULL) {
  beta <- .validate_beta(beta); model <- .select_models(model)
  missing_policy <- match.arg(missing_policy)
  if (inherits(reference, "globalclock_eaa_reference") && length(model) != 1L)
    stop("For two models supply the model-named eaa_reference list.", call. = FALSE)
  if (!is.null(reference) && !inherits(reference, "globalclock_eaa_reference") &&
      (!is.list(reference) || !all(model %in% names(reference))))
    stop("reference must contain every requested model.", call. = FALSE)
  refs <- list()
  tables <- lapply(model, function(id) {
    input <- .model_input(beta, id); x <- input$x; w <- input$m$weights
    out <- input$coverage; complete <- out$missing_cpg_n == 0L
    eligible <- complete
    if (missing_policy == "training_median") {
      eligible <- out$observed_cpg_fraction >= 0.8 & out$observed_abs_weight_fraction >= 0.9
      med <- matrix(w$training_median, nrow(w), ncol(beta))
      x[!input$observed] <- med[!input$observed]
    }
    out$DNAmAge <- NA_real_
    out$DNAmAge[eligible] <- input$m$intercept +
      as.numeric(crossprod(w$coefficient, x[, eligible, drop = FALSE]))
    out$scoring_method <- missing_policy
    out$imputed_cpg_n <- if (missing_policy == "training_median")
      ifelse(eligible, out$missing_cpg_n, 0L) else 0L
    out$status <- ifelse(complete, "complete", ifelse(eligible, "training_median_imputed",
      if (missing_policy == "strict") "missing_required_cpg" else "insufficient_coverage"))
    age <- if (is.null(chronAge)) rep(NA_real_, ncol(beta)) else chronAge
    selected_ref <- if (is.null(reference) || inherits(reference, "globalclock_eaa_reference"))
      reference else reference[[id]]
    eaa <- compute_eaa(stats::setNames(out$DNAmAge, out$sample_id), age,
      cellCounts = cellCounts, method = eaa_method, reference_samples = reference_samples,
      reference = selected_ref, group = group, clock_id = id, scoring_method = missing_policy)
    refs[[id]] <<- attr(eaa, "reference")
    out <- cbind(out, eaa[, setdiff(names(eaa), c("sample_id", "clock_id", "clockAge")), drop = FALSE])
    out[, c("sample_id", "model", "DNAmAge", "chronAge",
      setdiff(names(out), c("sample_id", "model", "DNAmAge", "chronAge"))), drop = FALSE]
  })
  result <- do.call(rbind, tables); rownames(result) <- NULL
  attr(result, "eaa_reference") <- refs
  result
}
#' @rdname score_globalclock
#' @export
score_clockworld <- score_globalclock
