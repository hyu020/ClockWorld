#' List bundled Clock.World models
#'
#' @param generation One of `"v6"`, `"v5"`, `"v4"`, or `"all"`.
#' @return A data frame containing the registry metadata for models that are
#'   actually bundled in the installed package. A zero-row result means that
#'   no frozen artifact for the requested generation is bundled.
#' @export
clockworld_models <- function(generation = c("v5", "v4", "v6", "all")) {
  generation <- match.arg(generation)
  registry <- .clockworld_registry()
  if (generation != "all") {
    registry <- registry[registry$generation == generation, , drop = FALSE]
  }

  keep <- c(
    "model_id", "generation", "model_family", "variant", "k", "n_cpg",
    "evidence_tier", "claims_scope", "assay_status", "model_status",
    "fallback_available", "coefficient_sha256", "provenance",
    "provenance_file", "provenance_sha256"
  )
  out <- registry[, keep, drop = FALSE]
  out$model <- ifelse(
    out$model_family == "parent", "parent", paste0("lite_k", out$k)
  )
  out <- out[, c("generation", "model", "n_cpg", setdiff(names(out),
                  c("generation", "model", "n_cpg"))), drop = FALSE]
  rownames(out) <- NULL
  out
}

.clockworld_registry <- function() {
  path <- system.file("extdata", "MODEL_REGISTRY.csv", package = "ClockWorld")
  if (!nzchar(path)) {
    stop("The bundled Clock.World model registry is unavailable.", call. = FALSE)
  }
  x <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                       na.strings = character())
  required <- c(
    "model_id", "generation", "model_family", "variant", "k", "n_cpg",
    "coefficient_file", "coefficient_sha256", "provenance",
    "provenance_file", "provenance_sha256", "evidence_tier",
    "claims_scope", "assay_status", "model_status", "fallback_available"
  )
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    stop("The model registry is malformed; missing columns: ",
         paste(missing, collapse = ", "), ".", call. = FALSE)
  }
  if (anyDuplicated(x$model_id)) {
    stop("The model registry contains duplicate model_id values.", call. = FALSE)
  }
  x$generation <- tolower(x$generation)
  x$model_family <- tolower(x$model_family)
  x$variant <- .clockworld_normalize_variant(x$variant)
  x$k <- suppressWarnings(as.integer(x$k))
  x$n_cpg <- suppressWarnings(as.integer(x$n_cpg))
  x$fallback_available <- toupper(x$fallback_available) %in% c("TRUE", "T", "1", "YES")
  bad_sha <- nzchar(x$coefficient_sha256) &
    !grepl("^[[:xdigit:]]{64}$", x$coefficient_sha256)
  if (any(bad_sha)) {
    stop("The model registry contains an invalid coefficient SHA-256.",
         call. = FALSE)
  }
  x
}

.clockworld_normalize_variant <- function(variant) {
  variant <- tolower(trimws(as.character(variant)))
  variant <- gsub("[- ]+", "_", variant)
  variant
}

.clockworld_select_registry <- function(model = c("parent", "lite"), k = NULL,
                                        generation = c("v5", "v4", "v6"),
                                        variant = NULL) {
  model <- match.arg(model)
  generation <- match.arg(generation)
  if (is.null(variant)) {
    variant <- if (generation == "v6") "core" else "default"
  }
  if (length(variant) != 1L || is.na(variant) || !nzchar(variant)) {
    stop("variant must be one non-empty value.", call. = FALSE)
  }
  variant <- .clockworld_normalize_variant(variant)

  registry <- .clockworld_registry()
  candidate <- registry[
    registry$generation == generation &
      registry$model_family == model &
      registry$variant == variant,
    , drop = FALSE
  ]

  if (model == "parent") {
    if (!is.null(k)) {
      stop("k must be NULL for model='parent'.", call. = FALSE)
    }
    candidate <- candidate[is.na(candidate$k), , drop = FALSE]
  } else {
    allowed <- if (generation == "v4") 3:12 else
      c(3L, 4L, 5L, 6L, 8L, 11L, 12L)
    if (length(k) != 1L || !is.numeric(k) || is.na(k) || !k %in% allowed) {
      stop("For model='lite', k must be one of: ",
           paste(allowed, collapse = ", "), " for generation=", generation,
           ".", call. = FALSE)
    }
    candidate <- candidate[!is.na(candidate$k) & candidate$k == as.integer(k),
                           , drop = FALSE]
  }

  if (nrow(candidate) == 0L) {
    available <- unique(registry$variant[
      registry$generation == generation & registry$model_family == model
    ])
    suffix <- if (length(available)) {
      paste0(" Available bundled variants: ", paste(available, collapse = ", "), ".")
    } else {
      " No frozen artifact for this generation/model family is bundled."
    }
    stop("Bundled coefficients are unavailable for generation=", generation,
         ", model=", model, ", variant=", variant,
         if (model == "lite") paste0(", k=", as.integer(k)) else "",
         ".", suffix, call. = FALSE)
  }
  if (nrow(candidate) != 1L) {
    stop("The model registry does not resolve to exactly one artifact.",
         call. = FALSE)
  }
  candidate
}

.clockworld_coefficients <- function(model = c("parent", "lite"), k = NULL,
                                     generation = c("v5", "v4", "v6"),
                                     variant = NULL) {
  model <- match.arg(model)
  generation <- match.arg(generation)
  entry <- .clockworld_select_registry(model, k, generation, variant)
  path <- system.file("extdata", entry$coefficient_file, package = "ClockWorld")
  if (!nzchar(path)) {
    stop("Registry-selected coefficient file is unavailable: ",
         entry$coefficient_file, ".", call. = FALSE)
  }
  x <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)

  # Legacy files can contain all sparse K values. Canonical V6 files contain
  # one model, but accepting these selector columns keeps the registry format
  # auditable and forward compatible.
  if ("model_id" %in% names(x)) {
    x <- x[x$model_id == entry$model_id, , drop = FALSE]
  }
  if ("variant" %in% names(x)) {
    x <- x[.clockworld_normalize_variant(x$variant) == entry$variant,
           , drop = FALSE]
  }
  if (model == "lite" && "k" %in% names(x)) {
    x <- x[!is.na(x$k) & as.integer(x$k) == as.integer(k), , drop = FALSE]
  }
  required <- c("term", "coefficient")
  if (!all(required %in% names(x))) {
    stop("Coefficient artifact must contain term and coefficient columns.",
         call. = FALSE)
  }
  keep <- intersect(c("term", "coefficient", "training_median"), names(x))
  x <- x[, keep, drop = FALSE]
  x$term <- as.character(x$term)
  x$coefficient <- suppressWarnings(as.numeric(x$coefficient))
  if ("training_median" %in% names(x)) {
    x$training_median <- suppressWarnings(as.numeric(x$training_median))
  }
  if (nrow(x) == 0L || anyDuplicated(x$term) ||
      sum(x$term == "(Intercept)") != 1L || any(!is.finite(x$coefficient))) {
    stop("Coefficient artifact failed structural validation.", call. = FALSE)
  }
  actual_n <- sum(x$term != "(Intercept)")
  if (!is.na(entry$n_cpg) && actual_n != entry$n_cpg) {
    stop("Coefficient count disagrees with the model registry for ",
         entry$model_id, ".", call. = FALSE)
  }
  attr(x, "clockworld_registry_entry") <- entry
  x
}
