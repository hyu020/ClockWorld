# ClockWorld 0.2.0

ClockWorld scores the frozen Parent V4 array model and the development-stage 3–12 CpG Lite candidates. It performs strict probe and beta-value validation and returns an audit table with every prediction.

## Installation

```r
# install.packages("remotes")
remotes::install_github("hyu020/ClockWorld")
```

## Usage

```r
library(ClockWorld)
fit <- score_clockworld(beta_matrix, model = "parent")
fit$predicted_age
fit$qc
```

The Lite models are computational distillation candidates. The package does not claim qMSP analytical validation, clinical validity, or clinical utility.
