# ClockWorld 0.4.0

ClockWorld provides registry-driven scoring for frozen Clock.World models. The
default `generation = "production"` follows a prespecified input-availability
order: V6 `ea_full`, then `ea_public`, then `core`. It never uses external
performance to select a default. An installation without any materialized V6
artifact falls back to V5 only for compatibility, and archived V4/V5 models
remain explicitly available for exact reproducibility.

## Installation

```r
# install.packages("remotes")
remotes::install_github("hyu020/ClockWorld")
```

## Discover and score models

```r
library(ClockWorld)

# Lists only artifacts actually bundled in this installation.
clockworld_models("all")

# Production strict scoring. When the V6 public-data artifact is bundled this
# resolves to variant = "ea_public"; otherwise it uses the highest available
# frozen variant. The provenance records the resolution rule.
fit <- score_clockworld(beta_matrix, model = "parent")
fit$predicted_age
fit$qc
fit$provenance$coefficient_sha256
fit$provenance$production_selection_reason

# V6 selection after frozen artifacts have been bundled.
v6 <- score_clockworld(
  beta_matrix,
  model = "parent",
  generation = "v6",
  variant = "ea_public"
)

# Reproduce an archived V4 sparse score.
old <- score_clockworld(
  beta_matrix,
  model = "lite",
  k = 11,
  generation = "v4"
)
```

## Missing probes: explicit policies only

`missing_policy = "strict"` is the default. It requires every model CpG to be
finite for a sample and never imputes.

`missing_policy = "training_median_fallback"` is opt-in. It works only for a
registry artifact that contains frozen training medians and declares fallback
availability. A sample must retain both:

- at least 80% of required CpGs; and
- at least 90% of total absolute coefficient weight.

An actual fallback score is distinctly named
`OK_TRAINING_MEDIAN_FALLBACK_EVIDENCE_C`, reports the imputed CpG count, and is
always downgraded to effective evidence tier C. Below-threshold or unavailable
fallbacks return an explicit unavailable prediction; they do not terminate
scoring of other samples.

```r
fallback <- score_clockworld(
  beta_matrix,
  generation = "v6",
  variant = "core",
  missing_policy = "training_median_fallback"
)
fallback$qc[, c("cpg_fraction", "weight_coverage", "scoring_mode",
                "effective_evidence_tier", "status")]
```

## EPICv2 base-CpG duplicate handling

EPICv2 suffixes are mapped to base `cg` identifiers. If this creates duplicate
base-CpG rows, the default is an error. Median collapse must be requested
explicitly and is returned as `duplicate_audit`:

```r
fit <- score_clockworld(
  epicv2_beta,
  duplicate_policy = "collapse_median"
)
fit$duplicate_audit
```

Inputs must be numeric CpG-by-sample beta matrices; finite values must lie in
`[0, 1]`. The Lite models are computational distillation candidates. The
package does not claim qMSP primer validation, analytical performance, clinical
validity, or clinical utility.
