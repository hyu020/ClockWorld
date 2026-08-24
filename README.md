# ClockWorld 0.3.0

ClockWorld scores the frozen Clock.World V5 Parent model and the prespecified V5 Lite candidates (K = 3, 4, 5, 6, 8, 11, and 12). Archived V4 models remain available for reproducibility. The package performs strict probe and beta-value validation and returns an audit table with every prediction.

## Installation

```r
# install.packages("remotes")
remotes::install_github("hyu020/ClockWorld")
```

## Usage

```r
library(ClockWorld)
# V5 is the default generation.
fit <- score_clockworld(beta_matrix, model = "parent")
fit$predicted_age
fit$qc

# Reproduce an archived V4 sparse score.
old <- score_clockworld(beta_matrix, model = "lite", k = 11,
                        generation = "v4")
```

Input must be a numeric CpG-by-sample beta matrix with unique CpG row names and finite values in `[0, 1]`. A structurally missing model CpG or a non-finite sample-level beta produces an explicit unavailable prediction rather than silent imputation.

The Lite models are computational distillation candidates. The package does not claim qMSP primer validation, analytical performance, clinical validity, or clinical utility.
