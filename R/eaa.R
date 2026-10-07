.align_vector <- function(x, ids, label, numeric = TRUE) {
  if (length(x) != length(ids) || (numeric && !is.numeric(x)) ||
      (!numeric && !is.atomic(x))) stop(label, " must have one value per sample.", call. = FALSE)
  if (!is.null(names(x))) {
    .valid_ids(names(x), paste(label, "names"))
    if (!setequal(names(x), ids)) stop(label, " names must match samples.", call. = FALSE)
    x <- x[match(ids, names(x))]
  }
  if (numeric && (any(is.infinite(x)) || any(is.finite(x) & x < 0)))
    stop(label, " must contain nonnegative finite ages or NA.", call. = FALSE)
  unname(x)
}
.align_cells <- function(cells, ids) {
  if (!is.matrix(cells) || !is.numeric(cells) || nrow(cells) != length(ids) || !ncol(cells))
    stop("cellCounts must be a numeric sample-by-cell-type matrix.", call. = FALSE)
  .valid_ids(rownames(cells), "cellCounts sample names")
  .valid_ids(colnames(cells), "cellCounts cell-type names")
  if (!setequal(rownames(cells), ids)) stop("cellCounts names must match samples.", call. = FALSE)
  if (any(colnames(cells) %in% c("(Intercept)", "chronAge"))) stop("Reserved cell-type name.", call. = FALSE)
  cells <- cells[match(ids, rownames(cells)), , drop = FALSE]
  if (any(is.infinite(cells)) || any(is.finite(cells) & (cells < 0 | cells > 1)))
    stop("Cell proportions must lie in [0, 1] or be NA.", call. = FALSE)
  cells
}
.fit_eaa <- function(y, age, cells, rows, ids, measure) {
  ok <- rows & is.finite(y) & is.finite(age)
  if (measure == "IEAA") {
    if (is.null(cells)) return(list(status = "cell_counts_required"))
    ok <- ok & rowSums(!is.finite(cells)) == 0L
  }
  n <- sum(ok)
  if (n < 3L || length(unique(age[ok])) < 2L)
    return(list(status = "insufficient_reference_age_variation", n = n))
  design <- cbind("(Intercept)" = 1, chronAge = age[ok]); dropped <- character()
  if (measure == "IEAA") {
    varying <- apply(cells[ok, , drop = FALSE], 2L, function(z) length(unique(z)) > 1L)
    if (!any(varying)) return(list(status = "no_varying_cell_counts", n = n))
    selected <- colnames(cells)[varying]; dropped <- colnames(cells)[!varying]
    if (all(abs(rowSums(cells[ok, , drop = FALSE]) - 1) < 1e-6)) {
      omitted <- utils::tail(selected, 1L); selected <- setdiff(selected, omitted)
      dropped <- c(dropped, omitted)
    }
    design <- cbind(design, cells[ok, selected, drop = FALSE])
  }
  q <- qr(design)
  if (q$rank < ncol(design)) {
    keep <- sort(q$pivot[seq_len(q$rank)])
    dropped <- c(dropped, setdiff(colnames(design), colnames(design)[keep]))
    design <- design[, keep, drop = FALSE]
  }
  extra <- if (measure == "IEAA") 2L else 0L
  if (!"chronAge" %in% colnames(design) || n <= ncol(design) + extra)
    return(list(status = "insufficient_residual_degrees_of_freedom", n = n))
  fit <- stats::lm.fit(design, y[ok])
  list(status = "fitted", coefficients = stats::setNames(fit$coefficients, colnames(design)),
    reference_sample_ids = ids[ok], n = n, df_residual = n - fit$rank,
    omitted_cell_types = unique(dropped))
}
.apply_eaa <- function(fit, y, age, cells, rows, measure) {
  value <- rep(NA_real_, length(y)); status <- rep("missing_age_or_prediction", length(y))
  ok <- rows & is.finite(y) & is.finite(age)
  if (fit$status != "fitted") {
    status[ok] <- fit$status; return(list(value = value, status = status))
  }
  terms <- setdiff(names(fit$coefficients), c("(Intercept)", "chronAge"))
  if (measure == "IEAA") {
    if (is.null(cells)) { status[ok] <- "cell_counts_required"; return(list(value = value, status = status)) }
    if (!all(terms %in% colnames(cells))) {
      status[ok] <- "reference_cell_types_missing"; return(list(value = value, status = status))
    }
    valid <- rowSums(!is.finite(cells[, terms, drop = FALSE])) == 0L
    status[ok & !valid] <- "missing_cell_proportions"; ok <- ok & valid
  }
  design <- cbind("(Intercept)" = rep(1, sum(ok)), chronAge = age[ok])
  if (length(terms)) design <- cbind(design, cells[ok, terms, drop = FALSE])
  value[ok] <- y[ok] - as.numeric(design[, names(fit$coefficients), drop = FALSE] %*% fit$coefficients)
  status[ok] <- "computed_reference_residual"
  list(value = value, status = status)
}
#' Compute age differences and epigenetic age acceleration
#' @param clockAge Numeric methylation ages in years, optionally named by sample.
#' @param chronAge Chronological ages in years; named vectors are reordered by
#'   sample identifier, otherwise matched by position.
#' @param cellCounts Optional numeric sample-by-cell-type proportion matrix
#'   with unique row and column names, used only for IEAA.
#' @param method Requested measures: `"DeltaAge"`, `"ResidualEAA"`, `"IEAA"`.
#' @param reference_samples Reference sample IDs or logical selector; default
#'   is all complete samples in each group.
#' @param reference A reusable reference attribute from an earlier call;
#'   cannot also specify reference_samples.
#' @param group Optional named or position-aligned group vector for separate
#'   regressions, for example tissue or cohort.
#' @param clock_id Model identifier stored in results and reference.
#' @param scoring_method Scoring method stored in reference. Declared model IDs
#'   and scoring methods must match when a reference is reused.
#' @return A data frame with ages, DeltaAge, ResidualEAA, IEAA and individual
#'   statuses. Attribute `reference` stores regression coefficients, sample IDs,
#'   sample counts, residual degrees of freedom and omitted cell types.
#' @details ResidualEAA is the residual from methylation age regressed on
#'   chronological age with an intercept. IEAA additionally adjusts for supplied
#'   cell proportions. Constant and redundant cell columns are omitted; when
#'   proportions sum to one, one reference cell type is omitted. ResidualEAA
#'   requires at least three complete reference samples with age variation.
#'   IEAA requires more than two residual degrees of freedom. A fixed reference
#'   can be applied to a single sample. Missing inputs affect only the relevant
#'   measure. For case-control comparisons use a common reference; independently
#'   centered groups may hide group differences. Both outcomes have units of years,
#'   and do not measure a longitudinal rate. GC160/GC12 have no defined EEAA index.
#' @export
#' @examples
#' a <- setNames(c(31, 43, 47, 65), letters[1:4])
#' compute_eaa(a, c(30, 40, 50, 60))
compute_eaa <- function(clockAge, chronAge, cellCounts = NULL,
  method = c("DeltaAge", "ResidualEAA"), reference_samples = NULL, reference = NULL,
  group = NULL, clock_id = NA_character_, scoring_method = NA_character_) {
  if (!is.numeric(clockAge) || !length(clockAge) || any(is.infinite(clockAge)))
    stop("clockAge must be a non-empty numeric vector with finite values or NA.", call. = FALSE)
  ids <- names(clockAge)
  if (is.null(ids)) ids <- paste0("sample_", seq_along(clockAge))
  .valid_ids(ids, "clockAge sample names"); age <- .align_vector(chronAge, ids, "chronAge")
  if (!is.character(method) || !length(method) || anyNA(method) ||
      any(!method %in% c("DeltaAge", "ResidualEAA", "IEAA")))
    stop("Use DeltaAge, ResidualEAA, or IEAA. GC160/GC12 do not define EEAA.", call. = FALSE)
  method <- unique(method)
  if (length(clock_id) != 1L || length(scoring_method) != 1L ||
      !is.character(clock_id) || !is.character(scoring_method))
    stop("clock_id and scoring_method must each be a character value or NA.", call. = FALSE)
  cells <- if ("IEAA" %in% method && !is.null(cellCounts)) .align_cells(cellCounts, ids) else NULL
  groups <- if (is.null(group)) rep("all", length(ids)) else
    as.character(.align_vector(group, ids, "group", numeric = FALSE))
  if (anyNA(groups) || any(!nzchar(groups))) stop("group must have non-missing labels.", call. = FALSE)
  rows <- rep(TRUE, length(ids))
  if (!is.null(reference_samples)) {
    if (!is.null(reference)) stop("Use reference or reference_samples, not both.", call. = FALSE)
    if (is.logical(reference_samples) && length(reference_samples) == length(ids) && !anyNA(reference_samples))
      rows <- .align_vector(reference_samples, ids, "reference_samples", numeric = FALSE)
    else if (is.character(reference_samples) && !anyNA(reference_samples) &&
             !anyDuplicated(reference_samples) && all(reference_samples %in% ids))
      rows <- ids %in% reference_samples
    else stop("reference_samples must be sample IDs or a complete logical selector.", call. = FALSE)
  }
  if (!is.null(reference)) {
    if (!inherits(reference, "globalclock_eaa_reference"))
      stop("reference must be obtained from compute_eaa.", call. = FALSE)
    for (field in c("clock_id", "scoring_method")) {
      current <- if (field == "clock_id") clock_id else scoring_method
      previous <- reference[[field]]
      if (!is.na(previous) && (is.na(current) || !identical(previous, current)))
        stop("The reference ", field, " does not match this calculation.", call. = FALSE)
    }
  }
  out <- data.frame(sample_id = ids, clock_id = clock_id, clockAge = unname(clockAge),
    chronAge = age, DeltaAge = NA_real_, ResidualEAA = NA_real_, IEAA = NA_real_,
    DeltaAge_status = "not_requested", ResidualEAA_status = "not_requested",
    IEAA_status = "not_requested", stringsAsFactors = FALSE)
  if ("DeltaAge" %in% method) {
    ok <- is.finite(clockAge) & is.finite(age)
    out$DeltaAge[ok] <- clockAge[ok] - age[ok]
    out$DeltaAge_status <- ifelse(ok, "computed_difference", "missing_age_or_prediction")
  }
  refs <- if (is.null(reference)) structure(list(clock_id = clock_id,
    scoring_method = scoring_method, measures = list()), class = "globalclock_eaa_reference") else reference
  for (measure in intersect(method, c("ResidualEAA", "IEAA"))) {
    if (is.null(reference)) refs$measures[[measure]] <- list()
    for (g in unique(groups)) {
      idx <- groups == g
      fit <- if (is.null(reference)) .fit_eaa(clockAge, age, cells, rows & idx, ids, measure)
        else reference$measures[[measure]][[g]]
      if (is.null(fit)) fit <- list(status = "reference_group_or_measure_unavailable")
      if (is.null(reference)) refs$measures[[measure]][[g]] <- fit
      applied <- .apply_eaa(fit, clockAge, age, cells, idx, measure)
      out[[measure]][idx] <- applied$value[idx]
      out[[paste0(measure, "_status")]][idx] <- applied$status[idx]
    }
  }
  attr(out, "reference") <- refs
  out
}
