\name{clockworld_probe_coverage}
\alias{clockworld_probe_coverage}
\title{Report structural probe coverage}
\usage{clockworld_probe_coverage(beta, model = c("parent", "lite"), k = NULL)}
\arguments{
  \item{beta}{Numeric CpG-by-sample beta matrix with unique CpG row names.}
  \item{model}{Either \code{"parent"} or \code{"lite"}.}
  \item{k}{For Lite models, an integer from 3 through 12.}
}
\value{A one-row data frame containing required, observed, and missing probes.}
\description{Checks structural availability of all CpGs required by a frozen Clock.World model.}
