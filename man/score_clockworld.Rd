\name{score_clockworld}
\alias{score_clockworld}
\title{Score a frozen Clock.World model}
\usage{score_clockworld(beta, model = c("parent", "lite"), k = NULL, missing_policy = "strict")}
\arguments{
  \item{beta}{Numeric CpG-by-sample beta matrix with values in zero through one.}
  \item{model}{Either \code{"parent"} or \code{"lite"}.}
  \item{k}{For Lite models, an integer from 3 through 12.}
  \item{missing_policy}{Only strict complete-probe scoring is supported for frozen V4 claims.}
}
\value{A list containing predicted age, sample-level QC, structural coverage, coefficients, and provenance.}
\description{Validates a beta matrix and scores the frozen Clock.World Parent V4 or a computational Lite candidate. Missing required CpGs return an explicit failure rather than an imputed prediction.}
