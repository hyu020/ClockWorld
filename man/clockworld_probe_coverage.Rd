\name{clockworld_probe_coverage}
\alias{clockworld_probe_coverage}
\title{Report structural probe coverage}
\usage{clockworld_probe_coverage(beta, model = c("parent", "lite"), k = NULL,
generation = c("v5", "v4"))}
\arguments{
  \item{beta}{Numeric CpG-by-sample beta matrix with unique CpG row names.}
  \item{model}{Either \code{"parent"} or \code{"lite"}.}
  \item{k}{For Lite models, a model size supported by the selected generation.}
  \item{generation}{Either \code{"v5"} (default) or \code{"v4"}.}
}
\value{A one-row data frame containing required, observed, and missing probes.}
\description{Checks structural availability of all CpGs required by a frozen Clock.World V5 or archived V4 model.}
