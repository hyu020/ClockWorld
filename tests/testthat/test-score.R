test_that("strict scoring reproduces the coefficient equation", {
  cf <- ClockWorld:::.clockworld_coefficients("lite", 3, "v5")
  probes <- cf$term[cf$term != "(Intercept)"]
  beta <- matrix(0.5, nrow = length(probes), ncol = 2, dimnames = list(probes, c("a", "b")))
  result <- score_clockworld(beta, "lite", 3, generation = "v5")
  expected <- cf$coefficient[cf$term == "(Intercept)"] + sum(cf$coefficient[match(probes, cf$term)] * 0.5)
  expect_equal(unname(result$predicted_age), rep(expected, 2))
  expect_true(all(result$qc$status == "OK"))
})

test_that("missing probes and invalid beta values fail explicitly", {
  cf <- ClockWorld:::.clockworld_coefficients("lite", 3, "v5")
  probes <- cf$term[cf$term != "(Intercept)"]
  beta <- matrix(0.5, nrow = length(probes) - 1L, ncol = 1, dimnames = list(probes[-1], "a"))
  expect_false(is.finite(score_clockworld(beta, "lite", 3, generation = "v5")$predicted_age))
  beta2 <- matrix(1.2, nrow = length(probes), ncol = 1, dimnames = list(probes, "a"))
  expect_error(score_clockworld(beta2, "lite", 3, generation = "v5"), "[0, 1]", fixed = TRUE)
})

test_that("V4 remains available and V5 rejects unsupported K", {
  expect_true(any(clockworld_models("all")$generation == "v4"))
  expect_error(ClockWorld:::.clockworld_coefficients("lite", 7, "v5"), "3, 4, 5, 6, 8, 11, 12", fixed = TRUE)
})
