\name{clockworld_models}
\alias{clockworld_models}
\title{List bundled Clock.World models}
\usage{clockworld_models(generation = c("v5", "v4", "v6", "all"))}
\arguments{
  \item{generation}{One of \code{"v6"}, \code{"v5"}, \code{"v4"}, or \code{"all"}.}
}
\value{A data frame containing registry model identifiers, variants, CpG counts, coefficient SHA-256 values, provenance, claims scope, and evidence metadata.}
\description{Lists only frozen model artifacts actually bundled in the installed package. A zero-row V6 result means that no V6 artifact has been materialized; it is not replaced by placeholder coefficients.}
