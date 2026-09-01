\name{score_clockworld}
\alias{score_clockworld}
\title{Score a frozen Clock.World model}
\usage{
score_clockworld(
  beta,
  model = c("parent", "lite"),
  k = NULL,
  missing_policy = c("strict", "training_median_fallback"),
  generation = c("production", "v6", "v5", "v4"),
  variant = NULL,
  duplicate_policy = c("error", "collapse_median")
)
}
\arguments{
  \item{beta}{Numeric CpG-by-sample beta matrix with finite values in zero through one.}
  \item{model}{Either \code{"parent"} or \code{"lite"}.}
  \item{k}{For Lite models, a model size supported by the selected generation.}
  \item{missing_policy}{\code{"strict"} or the explicitly requested \code{"training_median_fallback"}. Fallback requires frozen training medians, at least 0.80 observed CpG fraction, and at least 0.90 observed absolute coefficient-weight coverage.}
  \item{generation}{One of \code{"production"} (default), \code{"v6"}, \code{"v5"}, or \code{"v4"}. Production selection follows the frozen availability priority V6 \code{ea_full}, \code{ea_public}, \code{core}, then a V5 compatibility fallback only when no V6 artifact is materialized.}
  \item{variant}{Registry variant. It must be NULL for \code{generation = "production"}; explicit V6 scoring accepts a named variant.}
  \item{duplicate_policy}{Either \code{"error"} (default) or the explicit EPICv2 base-CpG policy \code{"collapse_median"}.}
}
\value{A list containing predicted age, sample-level QC, structural coverage, an EPICv2 duplicate audit, coefficients, and registry provenance.}
\description{Validates a beta matrix and scores a registry-selected frozen Clock.World model. Strict scoring never imputes. Explicit training-median fallback is allowed only after both coverage gates pass and is always labeled as effective evidence tier C. Sparse models are not represented as analytically or clinically validated assays.}
