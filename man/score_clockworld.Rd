\name{score_clockworld}
\alias{score_clockworld}
\title{Score a frozen Clock.World model}
\usage{score_clockworld(beta, model = c("parent", "lite"), k = NULL,
missing_policy = "strict", generation = c("v5", "v4"))}
\arguments{
  \item{beta}{Numeric CpG-by-sample beta matrix with values in zero through one.}
  \item{model}{Either \code{"parent"} or \code{"lite"}.}
  \item{k}{For Lite models, a model size supported by the selected generation.}
  \item{missing_policy}{Only strict complete-probe scoring is supported.}
  \item{generation}{Either \code{"v5"} (default) or \code{"v4"}.}
}
\value{A list containing predicted age, sample-level QC, structural coverage, coefficients, and provenance.}
\description{Validates a beta matrix and scores a frozen Clock.World V5 or archived V4 Parent/Lite model. Missing required CpGs return an explicit failure rather than an imputed prediction. Sparse models are not represented as analytically or clinically validated assays.}
