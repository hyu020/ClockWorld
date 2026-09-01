test_that("legacy strict scoring remains coefficient-equation compatible", {
  cf <- ClockWorld:::.clockworld_coefficients("lite", 3, "v5")
  probes <- cf$term[cf$term != "(Intercept)"]
  beta <- matrix(0.5, nrow = length(probes), ncol = 2,
                 dimnames = list(probes, c("a", "b")))

  # Positional arguments through generation preserve the 0.3.0 interface.
  result <- score_clockworld(beta, "lite", 3, "strict", "v5")
  expected <- cf$coefficient[cf$term == "(Intercept)"] +
    sum(cf$coefficient[match(probes, cf$term)] * 0.5)
  expect_equal(unname(result$predicted_age), rep(expected, 2))
  expect_true(all(result$qc$status == "OK"))
  expect_true(all(result$qc$scoring_mode == "strict"))
  expect_identical(result$provenance$coefficient_sha256,
                   "4e4badab8fd7a5ca8aa6e981a270d80f15bf39bd731e594a34aa33d19436a556")
})

test_that("missing probes and invalid beta values fail explicitly", {
  cf <- ClockWorld:::.clockworld_coefficients("lite", 3, "v5")
  probes <- cf$term[cf$term != "(Intercept)"]
  beta <- matrix(0.5, nrow = length(probes) - 1L, ncol = 1,
                 dimnames = list(probes[-1], "a"))
  result <- score_clockworld(beta, "lite", 3, generation = "v5")
  expect_false(is.finite(result$predicted_age))
  expect_identical(result$qc$status, "MISSING_REQUIRED_CPG")
  expect_gt(result$qc$missing_cpg_count, 0)

  beta2 <- matrix(1.2, nrow = length(probes), ncol = 1,
                  dimnames = list(probes, "a"))
  expect_error(score_clockworld(beta2, "lite", 3, generation = "v5"),
               "[0, 1]", fixed = TRUE)
})

test_that("V4 remains available and V5 rejects unsupported K", {
  models <- clockworld_models("all")
  expect_true(any(models$generation == "v4"))
  expect_true(any(models$generation == "v5"))
  expect_true(all(grepl("^[[:xdigit:]]{64}$", models$coefficient_sha256)))
  cf_v4_k7 <- ClockWorld:::.clockworld_coefficients("lite", 7, "v4")
  probes_v4_k7 <- cf_v4_k7$term[cf_v4_k7$term != "(Intercept)"]
  beta_v4_k7 <- matrix(
    0.5, nrow = length(probes_v4_k7), ncol = 1,
    dimnames = list(probes_v4_k7, "v4_k7")
  )
  expect_true(is.finite(score_clockworld(
    beta_v4_k7, "lite", 7, generation = "v4"
  )$predicted_age))
  expect_error(ClockWorld:::.clockworld_coefficients("lite", 7, "v5"),
               "3, 4, 5, 6, 8, 11, 12", fixed = TRUE)
})

test_that("coverage exposes required present missing and coefficient weight", {
  cf <- ClockWorld:::.clockworld_coefficients("lite", 3, "v5")
  probes <- cf$term[cf$term != "(Intercept)"]
  beta <- matrix(0.5, nrow = 2, ncol = 1,
                 dimnames = list(probes[1:2], "a"))
  coverage <- clockworld_probe_coverage(beta, "lite", 3, generation = "v5")
  expect_identical(coverage$required_cpg, 3L)
  expect_identical(coverage$present_cpg_count, 2L)
  expect_identical(coverage$missing_cpg_count, 1L)
  expect_true(nzchar(coverage$present_cpg))
  expect_true(nzchar(coverage$missing_cpg))
  expect_lt(coverage$weight_coverage, 1)
})

test_that("production default follows frozen input-availability priority", {
  registry <- ClockWorld:::.clockworld_registry()
  available <- registry$variant[
    registry$generation == "v6" & registry$model_family == "parent"
  ]
  priority <- c("ea_full", "ea_public", "core")
  expected <- priority[priority %in% available][1]
  resolved <- ClockWorld:::.clockworld_resolve_request(
    "parent", NULL, "production", NULL
  )
  if (length(expected) && !is.na(expected)) {
    expect_identical(resolved$generation, "v6")
    expect_identical(resolved$variant, expected)
  } else {
    expect_identical(resolved$generation, "v5")
    expect_identical(resolved$variant, "default")
  }
  expect_error(
    ClockWorld:::.clockworld_resolve_request(
      "parent", NULL, "production", "core"
    ),
    "variant must be NULL",
    fixed = TRUE
  )
})

test_that("training-median fallback requires both frozen coverage gates", {
  cf <- data.frame(
    term = c("(Intercept)", paste0("p", 1:5)),
    coefficient = c(0, 0.05, 0.20, 0.25, 0.25, 0.25),
    training_median = c(NA, rep(0.5, 5)),
    stringsAsFactors = FALSE
  )
  entry <- data.frame(
    model_id = "synthetic_gate_test", generation = "v6",
    model_family = "parent", variant = "core", k = NA_integer_,
    evidence_tier = "A", fallback_available = TRUE,
    stringsAsFactors = FALSE
  )
  audit <- data.frame(
    duplicate_policy = "error", duplicate_base_cg_group_count = 0L,
    collapsed_row_count = 0L, stringsAsFactors = FALSE
  )

  # Missing p1 retains 4/5 CpGs and 95% of absolute coefficient weight.
  eligible_beta <- matrix(0.5, nrow = 4, ncol = 1,
                          dimnames = list(paste0("p", 2:5), "eligible"))
  eligible <- ClockWorld:::.clockworld_score_coefficients(
    eligible_beta, cf, entry, audit, "training_median_fallback"
  )
  expect_equal(unname(eligible$prediction), 0.5)
  expect_identical(eligible$qc$scoring_mode, "training_median_fallback")
  expect_identical(eligible$qc$effective_evidence_tier, "C")
  expect_identical(eligible$qc$status,
                   "OK_TRAINING_MEDIAN_FALLBACK_EVIDENCE_C")

  # Missing p5 retains 4/5 CpGs but only 75% of coefficient weight.
  low_weight_beta <- matrix(0.5, nrow = 4, ncol = 1,
                            dimnames = list(paste0("p", 1:4), "low_weight"))
  low_weight <- ClockWorld:::.clockworld_score_coefficients(
    low_weight_beta, cf, entry, audit, "training_median_fallback"
  )
  expect_false(is.finite(low_weight$prediction))
  expect_identical(low_weight$qc$status,
                   "FALLBACK_COVERAGE_BELOW_THRESHOLD")
})

test_that("EPICv2 base-cg duplicate handling is error by default and audited", {
  beta <- matrix(c(0.4, 0.6, 0.2, 0.8), nrow = 2, byrow = TRUE,
                 dimnames = list(c("cg00000001_BC11", "cg00000001_TC12"),
                                 c("a", "b")))
  expect_error(ClockWorld:::.clockworld_prepare_beta(beta, "error"),
               "base-cg duplicate", fixed = TRUE)
  prepared <- ClockWorld:::.clockworld_prepare_beta(beta, "collapse_median")
  expect_identical(rownames(prepared$beta), "cg00000001")
  expect_equal(unname(prepared$beta[1, ]), c(0.3, 0.7))
  expect_identical(prepared$duplicate_audit$duplicate_base_cg_group_count, 1L)
  expect_identical(prepared$duplicate_audit$collapsed_row_count, 1L)
})

test_that("materialized V6 artifacts reproduce their frozen coefficient equations", {
  v6 <- clockworld_models("v6")
  skip_if(nrow(v6) == 0L, "real V6 artifacts are installed only after model freeze")

  # The signed highest-available release contract always contains Parent-Core.
  # Other Parent variants are optional and only formally gated K4/K11 Lite
  # artifacts may be materialized; Parent-only is a valid degraded release.
  expect_true("v6_parent_core" %in% v6$model_id)
  expect_true(all(grepl("^v6_(parent_[a-z0-9_]+|lite_[a-z0-9_]+_k(4|11))$",
                        v6$model_id)))
  lite <- v6[v6$model_family == "lite", , drop = FALSE]
  expect_true(all(lite$k %in% c(4L, 11L)))
  expect_true(all(grepl("^FROZEN", toupper(v6$model_status))))
  expect_true(all(grepl("^[[:xdigit:]]{64}$", v6$coefficient_sha256)))
  expect_true(all(grepl("^[[:xdigit:]]{64}$", v6$provenance_sha256)))
  expect_true(all(v6$evidence_tier %in% c("A", "B", "C")))

  available_parent <- v6$variant[v6$model_family == "parent"]
  priority <- c("ea_full", "ea_public", "core")
  expected_variant <- priority[priority %in% available_parent][1]
  production <- ClockWorld:::.clockworld_resolve_request(
    "parent", NULL, "production", NULL
  )
  expect_identical(production$generation, "v6")
  expect_identical(production$variant, expected_variant)

  for (i in seq_len(nrow(v6))) {
    meta <- v6[i, , drop = FALSE]
    k <- if (meta$model_family == "lite") meta$k else NULL
    cf <- ClockWorld:::.clockworld_coefficients(
      meta$model_family, k, "v6", meta$variant
    )
    probes <- cf$term[cf$term != "(Intercept)"]
    if (isTRUE(meta$fallback_available)) {
      expect_true("training_median" %in% names(cf))
      expect_true(all(is.finite(
        cf$training_median[cf$term != "(Intercept)"]
      )))
    }
    beta <- matrix(
      seq(0.25, 0.75, length.out = length(probes)), ncol = 1,
      dimnames = list(probes, "equation_audit")
    )
    observed <- score_clockworld(
      beta, meta$model_family, k, "strict", "v6", meta$variant
    )
    expected <- cf$coefficient[cf$term == "(Intercept)"] +
      sum(cf$coefficient[match(probes, cf$term)] * beta[, 1])
    expect_equal(unname(observed$predicted_age), expected, tolerance = 1e-12)
    expect_identical(observed$qc$status, "OK")
    expect_identical(observed$qc$scoring_mode, "strict")
  }
})
