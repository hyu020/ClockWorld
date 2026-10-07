data(globalclock_example)
d <- globalclock_example
age <- setNames(d$metadata$chronAge, d$metadata$sample_id)

test_that("the frozen two-model scores and acceleration equal independent results", {
  expect_identical(clockworld_models()$model, c("GC160", "GC12"))
  expect_equal(clockworld_models()$n_cpg, c(160L, 12L))
  r <- score_globalclock(d$beta, chronAge = age)
  for (term in c("DNAmAge", "DeltaAge", "ResidualEAA"))
    expect_equal(r[[term]], d$expected[[term]], tolerance = 1e-8)
  expect_true(all(r$status == "complete"))
  expect_error(score_globalclock(d$beta, "parent"), "GC160")
  expect_equal(score_clockworld(d$beta), score_globalclock(d$beta))
})

test_that("sample names, probes and covariates retain numerical alignment", {
  cols <- rev(colnames(d$beta)); rows <- rev(rownames(d$beta))
  r <- score_globalclock(d$beta[rows, cols], chronAge = age)
  expected <- score_globalclock(d$beta, chronAge = age)
  ix <- match(paste(expected$sample_id, expected$model), paste(r$sample_id, r$model))
  expect_equal(r$DNAmAge[ix], expected$DNAmAge, tolerance = 1e-10)
  expect_equal(r$ResidualEAA[ix], expected$ResidualEAA, tolerance = 1e-10)
  bad <- d$beta; colnames(bad)[1] <- colnames(bad)[2]
  expect_error(score_globalclock(bad), "unique")
  bad <- d$beta; bad[1, 1] <- 1.1
  expect_error(score_globalclock(bad), "\\[0, 1\\]")
  expect_error(score_globalclock(d$beta, chronAge = age[-1]), "one value")
})

test_that("missingness affects only relevant samples and models", {
  weights <- read.csv(system.file("extdata", "GC12_coefficients.csv", package = "ClockWorld"))
  absent <- weights$cpg[which.min(abs(weights$coefficient))]
  x <- d$beta; x[absent, 1] <- NA
  strict <- score_globalclock(x, chronAge = age)
  imputed <- score_globalclock(x, chronAge = age, missing_policy = "training_median")
  i <- which(strict$model == "GC12" & strict$sample_id == colnames(x)[1])
  expect_true(is.na(strict$DNAmAge[i]))
  expected_beta <- x; expected_beta[absent, 1] <- weights$training_median[match(absent, weights$cpg)]
  expect_equal(imputed$DNAmAge[i], score_globalclock(expected_beta)$DNAmAge[i])
  expect_equal(imputed$imputed_cpg_n[i], 1L)
  expect_equal(imputed$scoring_method[i], "training_median")
  x[, 2] <- NA
  empty <- score_globalclock(x, missing_policy = "training_median")
  expect_true(all(is.na(empty$DNAmAge[empty$sample_id == colnames(x)[2]])))
  x <- d$beta
  high <- weights$cpg[which.max(abs(weights$coefficient))]
  x[high, 1] <- NA
  r <- score_globalclock(x, model = "GC12", missing_policy = "training_median")
  expect_true(r$observed_cpg_fraction[1] >= .8)
  expect_true(r$observed_abs_weight_fraction[1] < .9)
  expect_true(is.na(r$DNAmAge[1]))
  x <- d$beta[!rownames(d$beta) %in% absent, , drop = FALSE]
  cov <- clockworld_probe_coverage(x, "GC12")
  expect_equal(cov$structural_cpg_n, rep(11L, 42))
})

test_that("missing ages and insufficient reference data preserve valid results", {
  r <- score_globalclock(d$beta)
  expect_true(all(is.finite(r$DNAmAge)))
  expect_true(all(is.na(r$ResidualEAA)))
  y <- setNames(c(31, 42), c("a", "b"))
  z <- compute_eaa(y, c(30, 40))
  expect_equal(z$DeltaAge, c(1, 2))
  expect_true(all(is.na(z$ResidualEAA)))
  z <- compute_eaa(setNames(c(40, 45, 60), letters[1:3]), rep(40, 3))
  expect_true(all(is.na(z$ResidualEAA)))
})

test_that("a common reference is frozen and reusable on single samples", {
  r <- score_globalclock(d$beta, chronAge = age, reference_samples = colnames(d$beta)[1:21])
  references <- attr(r, "eaa_reference")
  one <- score_globalclock(d$beta[, 42, drop = FALSE], chronAge = age[42], reference = references)
  expect_equal(one$ResidualEAA, r$ResidualEAA[r$sample_id == colnames(d$beta)[42]])
  permuted <- score_globalclock(d$beta[, 42:1], chronAge = age, reference = references)
  expect_equal(attr(permuted, "eaa_reference"), references)
  expect_error(score_globalclock(d$beta, chronAge = age, reference = references,
                                 missing_policy = "training_median"), "scoring_method")
  expect_error(score_globalclock(d$beta, model = "GC12", chronAge = age,
                                reference = references$GC160), "clock_id")
  grouped <- compute_eaa(setNames(d$expected$DNAmAge[1:42], names(age)), age,
                         group = setNames(rep(c("a", "b"), each = 21), names(age)))
  expect_equal(grouped$ResidualEAA[1:21],
    unname(residuals(lm(d$expected$DNAmAge[1:21] ~ age[1:21]))), tolerance = 1e-10)
  named_selector <- setNames(seq_along(age) <= 21, names(age))
  selection <- score_globalclock(d$beta[, 42:1], chronAge = age,
                                 reference_samples = named_selector)
  expect_equal(attr(selection, "eaa_reference")$GC160$measures$ResidualEAA$all$coefficients,
               references$GC160$measures$ResidualEAA$all$coefficients, tolerance = 1e-10)
})

test_that("cell-adjusted residuals agree with lm and isolate missing cell data", {
  ids <- names(age)
  cells <- cbind(cell_a = seq(.1, .35, length.out = 42),
                 cell_b = .2 + .1 * sin(seq_len(42)))
  cells <- cbind(cells, cell_c = 1 - rowSums(cells)); rownames(cells) <- ids
  y <- setNames(d$expected$DNAmAge[1:42], ids)
  r <- compute_eaa(y, age, cellCounts = cells, method = c("DeltaAge", "ResidualEAA", "IEAA"))
  independent <- residuals(lm(unname(y) ~ unname(age) + cells[, "cell_a"] + cells[, "cell_b"]))
  expect_equal(r$IEAA, unname(independent), tolerance = 1e-8)
  expect_true(all(is.finite(r$IEAA)))
  expect_identical(attr(r, "reference")$measures$IEAA$all$omitted_cell_types, "cell_c")
  cells[1, 1] <- NA
  missing <- compute_eaa(y, age, cellCounts = cells, method = c("DeltaAge", "IEAA"))
  expect_true(is.na(missing$IEAA[1]))
  expect_true(is.finite(missing$DeltaAge[1]))
  missing <- compute_eaa(y, age, method = c("DeltaAge", "IEAA"))
  expect_true(all(is.na(missing$IEAA)))
  expect_true(all(is.finite(missing$DeltaAge)))
})
