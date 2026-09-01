.clockworld_base_cg <- function(ids) {
  ids <- as.character(ids)
  is_cg <- grepl("^[cC][gG][0-9]{8}", ids)
  ids[is_cg] <- paste0("cg", substr(ids[is_cg], 3L, 10L))
  ids
}

.clockworld_resolve_request <- function(model, k, generation, variant) {
  if (generation == "production" && model == "lite" &&
      (length(k) != 1L || !is.numeric(k) || is.na(k) ||
       !k %in% c(3L, 4L, 5L, 6L, 8L, 11L, 12L))) {
    stop("For production Lite scoring, k must be one of: 3, 4, 5, 6, 8, 11, 12.",
         call. = FALSE)
  }
  if (generation != "production") {
    return(list(
      generation = generation,
      variant = variant,
      selection_reason = "explicit_generation"
    ))
  }
  if (!is.null(variant)) {
    stop("variant must be NULL when generation='production'; use generation='v6' for an explicit V6 variant.",
         call. = FALSE)
  }

  registry <- .clockworld_registry()
  priority <- c("ea_full", "ea_public", "core")
  for (candidate_variant in priority) {
    candidate <- registry[
      registry$generation == "v6" &
        registry$model_family == model &
        registry$variant == candidate_variant,
      , drop = FALSE
    ]
    if (model == "parent") {
      candidate <- candidate[is.na(candidate$k), , drop = FALSE]
    } else {
      candidate <- candidate[!is.na(candidate$k) & candidate$k == as.integer(k),
                             , drop = FALSE]
    }
    if (nrow(candidate) == 1L) {
      return(list(
        generation = "v6",
        variant = candidate_variant,
        selection_reason = paste0(
          "prespecified_input_availability_priority:",
          paste(priority, collapse = ">"), ";selected=", candidate_variant
        )
      ))
    }
    if (nrow(candidate) > 1L) {
      stop("The model registry contains duplicate production candidates.",
           call. = FALSE)
    }
  }

  legacy <- registry[
    registry$generation == "v5" & registry$model_family == model &
      registry$variant == "default",
    , drop = FALSE
  ]
  if (model == "parent") {
    legacy <- legacy[is.na(legacy$k), , drop = FALSE]
  } else {
    legacy <- legacy[!is.na(legacy$k) & legacy$k == as.integer(k),
                     , drop = FALSE]
  }
  if (nrow(legacy) == 1L) {
    return(list(
      generation = "v5",
      variant = "default",
      selection_reason = "no_materialized_v6_artifact;legacy_v5_compatibility_fallback"
    ))
  }
  stop("No production-eligible V6 artifact or compatible V5 fallback is bundled.",
       call. = FALSE)
}

.clockworld_prepare_beta <- function(beta,
                                     duplicate_policy = c("error", "collapse_median")) {
  duplicate_policy <- match.arg(duplicate_policy)
  if (!is.matrix(beta) || !is.numeric(beta)) {
    stop("beta must be a numeric CpG-by-sample matrix.", call. = FALSE)
  }
  if (is.null(rownames(beta)) || anyNA(rownames(beta)) ||
      any(!nzchar(rownames(beta)))) {
    stop("beta must have non-empty CpG row names.", call. = FALSE)
  }
  if (is.null(colnames(beta))) {
    colnames(beta) <- paste0("sample_", seq_len(ncol(beta)))
  }
  if (anyDuplicated(colnames(beta))) {
    stop("beta must have unique sample column names.", call. = FALSE)
  }
  bad <- is.finite(beta) & (beta < 0 | beta > 1)
  if (any(bad)) {
    stop("Finite beta values must lie in [0, 1].", call. = FALSE)
  }

  original_ids <- rownames(beta)
  base_ids <- .clockworld_base_cg(original_ids)
  duplicated_base <- unique(base_ids[duplicated(base_ids) |
                                      duplicated(base_ids, fromLast = TRUE)])
  if (length(duplicated_base) && duplicate_policy == "error") {
    preview <- paste(utils::head(duplicated_base, 10L), collapse = ";")
    stop(
      "EPICv2/base-cg duplicate rows detected (", preview,
      if (length(duplicated_base) > 10L) ";..." else "",
      "). Use duplicate_policy='collapse_median' to opt in to audited median collapse.",
      call. = FALSE
    )
  }

  if (length(duplicated_base)) {
    keep <- !duplicated(base_ids)
    collapsed <- beta[keep, , drop = FALSE]
    collapsed_ids <- base_ids[keep]
    rownames(collapsed) <- collapsed_ids
    for (id in duplicated_base) {
      values <- beta[base_ids == id, , drop = FALSE]
      med <- apply(values, 2L, function(z) {
        z <- z[is.finite(z)]
        if (length(z)) stats::median(z) else NA_real_
      })
      collapsed[id, ] <- med
    }
    beta <- collapsed
  } else {
    rownames(beta) <- base_ids
  }

  duplicate_rows <- if (length(duplicated_base)) {
    sum(base_ids %in% duplicated_base)
  } else 0L
  audit <- data.frame(
    duplicate_policy = duplicate_policy,
    original_row_count = length(original_ids),
    canonical_base_cg_row_count = nrow(beta),
    canonicalized_row_name_count = sum(original_ids != base_ids),
    duplicate_base_cg_group_count = length(duplicated_base),
    rows_in_duplicate_groups = duplicate_rows,
    collapsed_row_count = length(original_ids) - nrow(beta),
    duplicate_base_cg_ids = paste(duplicated_base, collapse = ";"),
    stringsAsFactors = FALSE
  )
  list(beta = beta, duplicate_audit = audit)
}

.validate_clockworld_beta <- function(beta,
                                      duplicate_policy = c("error", "collapse_median")) {
  .clockworld_prepare_beta(beta, duplicate_policy)$beta
}

.clockworld_coverage_from_prepared <- function(beta, cf, entry) {
  required <- cf$term[cf$term != "(Intercept)"]
  weights <- cf$coefficient[match(required, cf$term)]
  present <- intersect(required, rownames(beta))
  missing <- setdiff(required, rownames(beta))
  total_abs_weight <- sum(abs(weights))
  present_abs_weight <- sum(abs(weights[required %in% present]))
  weight_coverage <- if (total_abs_weight > 0) {
    present_abs_weight / total_abs_weight
  } else {
    length(present) / length(required)
  }
  data.frame(
    model_id = entry$model_id,
    generation = entry$generation,
    model = if (entry$model_family == "parent") "parent" else paste0("lite_k", entry$k),
    model_family = entry$model_family,
    variant = entry$variant,
    k = entry$k,
    required_cpg = length(required),
    present_cpg_count = length(present),
    missing_cpg_count = length(missing),
    cpg_fraction = length(present) / length(required),
    observed_cpg = length(present),
    coverage = length(present) / length(required),
    required_abs_coefficient_weight = total_abs_weight,
    present_abs_coefficient_weight = present_abs_weight,
    weight_coverage = weight_coverage,
    present_cpg = paste(present, collapse = ";"),
    missing_cpg = paste(missing, collapse = ";"),
    coefficient_sha256 = entry$coefficient_sha256,
    registry_evidence_tier = entry$evidence_tier,
    stringsAsFactors = FALSE
  )
}

#' Report structural probe coverage
#'
#' @param beta Numeric CpG-by-sample beta matrix with CpG row names.
#' @param model Either `"parent"` or `"lite"`.
#' @param k Lite model size supported by the selected generation.
#' @param generation `"production"` (default), `"v6"`, `"v5"`, or `"v4"`.
#'   Production selection is fixed by bundled-input availability: V6
#'   `ea_full`, then `ea_public`, then `core`; an installation without any
#'   materialized V6 artifact falls back to V5 for compatibility.
#' @param variant Registry variant. It must be `NULL` for
#'   `generation = "production"`; explicit V6 scoring accepts a named variant.
#' @param duplicate_policy Either `"error"` (default) or the explicit EPICv2
#'   base-cg policy `"collapse_median"`.
#' @return A one-row data frame with required, present, and missing probes,
#'   CpG fraction, coefficient-weight coverage, and registry provenance.
#' @export
clockworld_probe_coverage <- function(
    beta, model = c("parent", "lite"), k = NULL,
    generation = c("production", "v6", "v5", "v4"), variant = NULL,
    duplicate_policy = c("error", "collapse_median")) {
  model <- match.arg(model)
  generation <- match.arg(generation)
  duplicate_policy <- match.arg(duplicate_policy)
  resolved <- .clockworld_resolve_request(model, k, generation, variant)
  generation <- resolved$generation
  variant <- resolved$variant
  prepared <- .clockworld_prepare_beta(beta, duplicate_policy)
  cf <- .clockworld_coefficients(model, k, generation, variant)
  entry <- attr(cf, "clockworld_registry_entry")
  out <- .clockworld_coverage_from_prepared(prepared$beta, cf, entry)
  out$duplicate_policy <- prepared$duplicate_audit$duplicate_policy
  out$duplicate_base_cg_group_count <-
    prepared$duplicate_audit$duplicate_base_cg_group_count
  out$collapsed_row_count <- prepared$duplicate_audit$collapsed_row_count
  out
}

.clockworld_score_coefficients <- function(
    beta, cf, entry, duplicate_audit,
    missing_policy = c("strict", "training_median_fallback"),
    minimum_cpg_fraction = 0.80, minimum_weight_coverage = 0.90) {
  missing_policy <- match.arg(missing_policy)
  required <- cf$term[cf$term != "(Intercept)"]
  weights <- cf$coefficient[match(required, cf$term)]
  intercept <- cf$coefficient[cf$term == "(Intercept)"]
  total_abs_weight <- sum(abs(weights))
  present_structural <- required %in% rownames(beta)

  values <- matrix(NA_real_, nrow = length(required), ncol = ncol(beta),
                   dimnames = list(required, colnames(beta)))
  if (any(present_structural)) {
    values[present_structural, ] <-
      beta[required[present_structural], , drop = FALSE]
  }
  observed <- is.finite(values)
  observed_n <- colSums(observed)
  cpg_fraction <- observed_n / length(required)
  observed_weight <- vapply(seq_len(ncol(values)), function(j) {
    sum(abs(weights[observed[, j]]))
  }, numeric(1))
  weight_coverage <- if (total_abs_weight > 0) {
    observed_weight / total_abs_weight
  } else {
    cpg_fraction
  }

  prediction <- rep(NA_real_, ncol(values))
  names(prediction) <- colnames(values)
  scoring_mode <- rep("unavailable", ncol(values))
  effective_tier <- rep(NA_character_, ncol(values))
  status <- rep("UNAVAILABLE", ncol(values))
  imputed_n <- colSums(!observed)

  complete <- observed_n == length(required)
  if (any(complete)) {
    prediction[complete] <- as.numeric(
      intercept + crossprod(weights, values[, complete, drop = FALSE])
    )
    scoring_mode[complete] <- "strict"
    effective_tier[complete] <- entry$evidence_tier
    # Keep the legacy success status while scoring_mode records strictness.
    status[complete] <- "OK"
    imputed_n[complete] <- 0L
  }

  incomplete <- !complete
  structural_missing <- any(!present_structural)
  if (missing_policy == "strict" && any(incomplete)) {
    status[incomplete] <- if (structural_missing) {
      "MISSING_REQUIRED_CPG"
    } else {
      "SAMPLE_LEVEL_MISSING_BETA"
    }
  }

  if (missing_policy == "training_median_fallback" && any(incomplete)) {
    has_medians <- "training_median" %in% names(cf)
    medians_valid <- has_medians &&
      all(is.finite(cf$training_median[cf$term != "(Intercept)"])) &&
      all(cf$training_median[cf$term != "(Intercept)"] >= 0 &
            cf$training_median[cf$term != "(Intercept)"] <= 1)
    fallback_declared <- isTRUE(entry$fallback_available)
    eligible <- incomplete & cpg_fraction >= minimum_cpg_fraction &
      weight_coverage >= minimum_weight_coverage

    if (!fallback_declared || !medians_valid) {
      status[incomplete] <- "FALLBACK_TRAINING_MEDIANS_UNAVAILABLE"
    } else {
      status[incomplete & !eligible] <- "FALLBACK_COVERAGE_BELOW_THRESHOLD"
      medians <- cf$training_median[match(required, cf$term)]
      for (j in which(eligible)) {
        filled <- values[, j]
        filled[!observed[, j]] <- medians[!observed[, j]]
        prediction[j] <- intercept + sum(weights * filled)
      }
      scoring_mode[eligible] <- "training_median_fallback"
      effective_tier[eligible] <- "C"
      status[eligible] <- "OK_TRAINING_MEDIAN_FALLBACK_EVIDENCE_C"
    }
  }

  missing_by_sample <- vapply(seq_len(ncol(values)), function(j) {
    paste(required[!observed[, j]], collapse = ";")
  }, character(1))
  qc <- data.frame(
    sample_id = colnames(values),
    model_id = entry$model_id,
    generation = entry$generation,
    model = if (entry$model_family == "parent") "parent" else paste0("lite_k", entry$k),
    model_family = entry$model_family,
    variant = entry$variant,
    k = entry$k,
    required_cpg = length(required),
    present_finite_cpg = observed_n,
    missing_cpg_count = length(required) - observed_n,
    cpg_fraction = cpg_fraction,
    structural_coverage = sum(present_structural) / length(required),
    required_abs_coefficient_weight = total_abs_weight,
    present_abs_coefficient_weight = observed_weight,
    weight_coverage = weight_coverage,
    fallback_minimum_cpg_fraction = minimum_cpg_fraction,
    fallback_minimum_weight_coverage = minimum_weight_coverage,
    imputed_cpg_count = imputed_n,
    missing_cpg = missing_by_sample,
    prediction_available = is.finite(prediction),
    requested_missing_policy = missing_policy,
    scoring_mode = scoring_mode,
    registry_evidence_tier = entry$evidence_tier,
    effective_evidence_tier = effective_tier,
    status = status,
    duplicate_policy = duplicate_audit$duplicate_policy,
    duplicate_base_cg_group_count =
      duplicate_audit$duplicate_base_cg_group_count,
    collapsed_row_count = duplicate_audit$collapsed_row_count,
    stringsAsFactors = FALSE
  )
  list(prediction = prediction, qc = qc)
}

#' Score a frozen Clock.World model
#'
#' @param beta Numeric CpG-by-sample beta matrix.
#' @param model Either `"parent"` or `"lite"`.
#' @param k Lite model size supported by the selected generation.
#' @param missing_policy `"strict"` (default) or the explicitly requested
#'   `"training_median_fallback"`. Fallback is permitted only when at least
#'   80 percent of CpGs and 90 percent of absolute coefficient weight are
#'   observed and the registry artifact contains frozen training medians.
#' @param generation `"production"` (default), `"v6"`, `"v5"`, or `"v4"`.
#'   Production selection follows the frozen availability priority
#'   `ea_full`, `ea_public`, `core`, then a V5 compatibility fallback only
#'   when no materialized V6 artifact is bundled.
#' @param variant Registry variant. It must be `NULL` for
#'   `generation = "production"`; explicit V6 scoring accepts a named variant.
#' @param duplicate_policy Either `"error"` (default) or the explicit EPICv2
#'   base-cg policy `"collapse_median"`.
#' @return A list with prediction vector, sample QC, structural coverage,
#'   duplicate-collapse audit, coefficients, and registry provenance.
#' @export
score_clockworld <- function(
    beta, model = c("parent", "lite"), k = NULL,
    missing_policy = c("strict", "training_median_fallback"),
    generation = c("production", "v6", "v5", "v4"), variant = NULL,
    duplicate_policy = c("error", "collapse_median")) {
  model <- match.arg(model)
  generation <- match.arg(generation)
  missing_policy <- match.arg(missing_policy)
  duplicate_policy <- match.arg(duplicate_policy)
  requested_generation <- generation
  resolved <- .clockworld_resolve_request(model, k, generation, variant)
  generation <- resolved$generation
  variant <- resolved$variant
  prepared <- .clockworld_prepare_beta(beta, duplicate_policy)
  cf <- .clockworld_coefficients(model, k, generation, variant)
  entry <- attr(cf, "clockworld_registry_entry")
  coverage <- .clockworld_coverage_from_prepared(prepared$beta, cf, entry)
  scored <- .clockworld_score_coefficients(
    prepared$beta, cf, entry, prepared$duplicate_audit, missing_policy,
    minimum_cpg_fraction = 0.80,
    minimum_weight_coverage = 0.90
  )

  list(
    predicted_age = scored$prediction,
    qc = scored$qc,
    coverage = coverage,
    duplicate_audit = prepared$duplicate_audit,
    coefficients = cf,
    provenance = list(
      version = "0.4.0",
      package_version = "0.4.0",
      requested_generation = requested_generation,
      production_selection_policy = "ea_full > ea_public > core > V5 only if no V6 artifact is materialized",
      production_selection_reason = resolved$selection_reason,
      model_id = entry$model_id,
      model_generation = entry$generation,
      model_family = entry$model_family,
      variant = entry$variant,
      k = entry$k,
      coefficient_file = entry$coefficient_file,
      coefficient_sha256 = entry$coefficient_sha256,
      provenance = entry$provenance,
      provenance_file = entry$provenance_file,
      provenance_sha256 = entry$provenance_sha256,
      registry_evidence_tier = entry$evidence_tier,
      requested_missing_policy = missing_policy,
      fallback_evidence_tier = if (missing_policy ==
                                   "training_median_fallback") "C" else NA_character_,
      fallback_minimum_cpg_fraction = 0.80,
      fallback_minimum_weight_coverage = 0.90,
      duplicate_policy = duplicate_policy,
      qMSP_analytical_validation = FALSE,
      clinical_use = "not validated"
    )
  )
}
