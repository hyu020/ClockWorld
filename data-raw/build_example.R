# Rebuild the public example from existing processed data.
# Run from the package root: Rscript data-raw/build_example.R PROJECT_ROOT SOURCE_CACHE
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply the analysis project root and processed cache root.")
project <- normalizePath(args[1], mustWork = TRUE)
cache <- normalizePath(args[2], mustWork = TRUE)
package_root <- normalizePath(".", mustWork = TRUE)
dir.create("inst/extdata", recursive = TRUE, showWarnings = FALSE)
dir.create("data", showWarnings = FALSE)
source_dir <- file.path(project, "M09/V1005.3/models")
registry <- list(); models <- list()
write_precise_csv <- function(x, path) {
  for (name in names(x)) if (is.numeric(x[[name]]))
    x[[name]] <- vapply(x[[name]], function(z) sprintf("%.17g", z), character(1))
  write.csv(x, path, row.names = FALSE)
}
for (id in c("GC160", "GC12")) {
  w <- read.csv(file.path(source_dir, paste0(id, "_coefficients.csv")))
  names(w)[1] <- "cpg"
  j <- jsonlite::fromJSON(file.path(source_dir, paste0(id, "_original.json")))
  intercept <- if (id == "GC160") j$intercept else j$model$intercept
  if (id == "GC12") stopifnot(identical(w$cpg, j$features),
    max(abs(w$coefficient - j$model$coefficients)) < 1e-12)
  stopifnot(nrow(w) == if (id == "GC160") 160L else 12L,
    !anyDuplicated(w$cpg), all(is.finite(w$coefficient)),
    all(is.finite(w$training_median)))
  write_precise_csv(w, file.path("inst/extdata", paste0(id, "_coefficients.csv")))
  registry[[id]] <- data.frame(model = id, n_cpg = nrow(w), intercept = intercept,
    input_scale = "beta_0_1", output_unit = "years",
    source_model = paste("GlobalClock", id))
  models[[id]] <- list(weights = w, intercept = intercept)
}
registry <- do.call(rbind, registry)
write_precise_csv(registry, "inst/extdata/models.csv")
targets <- sort(unique(unlist(lapply(models, function(m) m$weights$cpg))))
stopifnot(length(targets) == 167L)
qc <- read.csv(file.path(project, "M01/GSE141682/IDAT_SAMPLE_QC.csv"), fileEncoding = "UTF-8-BOM")
meta <- read.csv(file.path(project, "M00/geo_metadata/GSE141682.csv"), check.names = FALSE, fileEncoding = "UTF-8-BOM")
qc <- qc[qc$qc_main & qc$readable, , drop = FALSE]
j <- match(qc$gsm, meta$gsm)
stopifnot(!anyNA(j), !anyDuplicated(qc$gsm))
metadata <- data.frame(sample_id = qc$gsm, gsm = qc$gsm,
  chronAge = as.numeric(meta$characteristic_age[j]),
  sex = meta$characteristic_gender[j], tissue = "whole blood",
  platform = "EPIC v1", accession = "GSE141682", matrix_column = qc$matrix_column)
stopifnot(all(is.finite(metadata$chronAge)), nrow(metadata) == 42L)
beta <- matrix(NA_real_, length(targets), nrow(metadata),
  dimnames = list(targets, metadata$sample_id))
seen <- character()
batches <- list.files(file.path(cache, "full_noob/GSE141682"),
  pattern = "^batch_[0-9]+\\.rds$", full.names = TRUE)
for (p in batches) {
  object <- readRDS(p)
  cols <- intersect(colnames(object$beta), metadata$matrix_column)
  if (!length(cols)) next
  stopifnot(!any(cols %in% seen), all(targets %in% rownames(object$beta)))
  output_cols <- match(cols, metadata$matrix_column)
  beta[, output_cols] <- object$beta[targets, cols, drop = FALSE]
  seen <- c(seen, cols)
  rm(object); invisible(gc())
}
stopifnot(setequal(seen, metadata$matrix_column), all(is.finite(beta)),
          all(beta >= 0 & beta <= 1))
expected <- do.call(rbind, lapply(names(models), function(id) {
  m <- models[[id]]
  prediction <- m$intercept + as.numeric(crossprod(m$weights$coefficient,
    beta[m$weights$cpg, , drop = FALSE]))
  age <- metadata$chronAge
  data.frame(sample_id = metadata$sample_id, model = id, DNAmAge = prediction,
    chronAge = age, DeltaAge = prediction - age,
    ResidualEAA = unname(residuals(lm(prediction ~ age))))
}))
original_models <- readRDS(file.path(project, "M10/ClockWorld/inst/extdata/V7_RESEARCH_MODELS.rds"))
original <- original_models[["Parent_V7_A4_EA_PUBLIC_RESCUED"]]
stopifnot(!is.null(original))
original_prediction <- original$intercept + as.numeric(crossprod(
  original$weights$coefficient, beta[original$weights$cpg, , drop = FALSE]))
gc160_expected <- expected[expected$model == "GC160", , drop = FALSE]
stopifnot(max(abs(gc160_expected$DNAmAge - original_prediction)) < 1e-8)
globalclock_example <- list(beta = beta,
  metadata = metadata[, setdiff(names(metadata), "matrix_column"), drop = FALSE],
  expected = expected)
save(globalclock_example, file = "data/globalclock_example.rda", compress = "xz", version = 2)
write_precise_csv(data.frame(cpg = rownames(beta), beta, check.names = FALSE),
  "inst/extdata/example_beta.csv")
write_precise_csv(globalclock_example$metadata, "inst/extdata/example_metadata.csv")
write_precise_csv(expected, "inst/extdata/example_expected.csv")
cat("Saved 167 CpGs, 42 samples, 84 age/EAA results. GC160 matches canonical model on identical noob input; GC12 coefficients match original JSON.\n")
