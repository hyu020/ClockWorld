# ClockWorld 0.6.0

ClockWorld provides **GC160** and **GC12**, the two frozen GlobalClock DNA
methylation age models, together with age acceleration calculations in R.

| Model | CpGs | Input | Output |
|---|---:|---|---|
| GC160 | 160 | Beta values from 0 to 1 | Age in years |
| GC12 | 12 | Beta values from 0 to 1 | Age in years |

GC12 has its own coefficients and intercept. It is not a subset of the GC160
equation. The models share five CpGs and require 167 distinct CpGs in total.

## Installation

```r
install.packages("remotes")
remotes::install_github("hyu020/ClockWorld")
library(ClockWorld)
```

For the exact release, use `ref = "v0.6.0"`. If authenticated repository access
is required, make your GitHub token available through `GITHUB_PAT`.
Prediction uses base R packages. The release source tarball includes a compiled
vignette. To build it from GitHub source, install knitr and rmarkdown, ensure
Pandoc is available, and add `build_vignettes = TRUE` to the installation call.

## A complete example

The package includes 42 public whole-blood samples and the 167 model CpGs.
No additional data download is required.

```r
library(ClockWorld)
data(globalclock_example)
d <- globalclock_example
age <- setNames(d$metadata$chronAge, d$metadata$sample_id)

result <- score_globalclock(d$beta, chronAge = age)
head(result[, c("sample_id", "model", "DNAmAge",
                "chronAge", "DeltaAge", "ResidualEAA")])
clockworld_models()

# One model
gc12 <- score_globalclock(d$beta, model = "GC12", chronAge = age)

# Export the sample-by-model results
write.csv(result, "GlobalClock_results.csv", row.names = FALSE)
```

`beta` must be a numeric **CpG-by-sample** matrix with unique row and column
names. Named age vectors are matched by sample ID. Without chronological ages,
the models still return methylation ages.

- **DeltaAge** is methylation age minus chronological age.
- **ResidualEAA** is the residual from methylation age regressed on
  chronological age, separately for each clock.
- **IEAA** optionally adds supplied cell proportions to that regression.
  Cell deconvolution is not performed by this package.

All measures are in years. A positive residual indicates an older methylation
age relative to the specified age reference; it is not a longitudinal rate.
Whole-cohort residuals have a mean near zero by construction.

## A fixed reference for comparisons

Use a shared reference for case-control comparisons or successive batches.
The following selects an age-spanning subset of the example to demonstrate
reference fitting, then applies the same regressions to one sample.

```r
reference_ids <- d$metadata$sample_id[seq(1, nrow(d$metadata), by = 2)]
reference_result <- score_globalclock(
  d$beta, chronAge = age, reference_samples = reference_ids)
reference <- attr(reference_result, "eaa_reference")

one_sample <- score_globalclock(
  d$beta[, 42, drop = FALSE], chronAge = age[42], reference = reference)
saveRDS(reference, "GlobalClock_EAA_reference.rds")
```

A fixed regression can score a single sample; fitting a new ResidualEAA reference
needs at least three complete samples with chronological-age variation.
`group` optionally fits separate references by tissue or cohort. Do not center
case and control groups separately when estimating their difference.

## Missing CpGs

The default `missing_policy = "strict"` requires all CpGs for each sample and
model. Missingness in one model does not disable the other model.

```r
coverage <- clockworld_probe_coverage(d$beta)
imputed_result <- score_globalclock(
  d$beta, chronAge = age, missing_policy = "training_median")
```

Training-median imputation is explicit: it uses only frozen model medians and
requires at least 80% valid CpGs and 90% of absolute coefficient weight observed.
Results record the scoring method, missingness and number of imputed CpGs.
Strict and imputed scores use separate EAA references.

## Example data and documentation

The example comes from [GSE141682](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141682):
42 healthy Han Chinese adults, 18–62 years, measured on EPIC v1.
The supplied beta values were computed from the public IDATs with minfi
`preprocessNoob(dyeMethod = "single")`; they differ from the ChAMP/BMIQ
values posted in GEO sample tables. No prediction-error filtering was used.
CSV copies are available through
`system.file("extdata", "example_beta.csv", package = "ClockWorld")`.

- [中文用户指南](docs/User_Guide_zh.md)
- Installed Chinese guide: `system.file("guide", "User_Guide_zh.html", package = "ClockWorld")`
- [Worked example source](vignettes/GlobalClock.Rmd)
- `vignette("GlobalClock", package = "ClockWorld")` after installation with vignettes
- `?score_globalclock`, `?compute_eaa`, `?globalclock_example`
- [Changes and migration](NEWS.md)

## Migration and use

Version 0.6.0 contains only GC160 and GC12. `score_clockworld()` calls the same
implementation as `score_globalclock()`. Old parent/lite selectors, generation
arguments and other historical models are available through their older Git
tags; they are not silently mapped onto a new model.

The included example supports learning and reproducibility of the calculations.
The models use frozen array-beta equations. qPCR/Ct conversion, clinical
diagnosis, and a GC160/GC12-specific EEAA composite are not implemented.
See `citation("ClockWorld")` for the software citation.
