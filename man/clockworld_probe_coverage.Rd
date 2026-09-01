\name{clockworld_probe_coverage}
\alias{clockworld_probe_coverage}
\title{Report structural probe and coefficient-weight coverage}
\usage{
clockworld_probe_coverage(
  beta,
  model = c("parent", "lite"),
  k = NULL,
  generation = c("production", "v6", "v5", "v4"),
  variant = NULL,
  duplicate_policy = c("error", "collapse_median")
)
}
\arguments{
  \item{beta}{Numeric CpG-by-sample beta matrix with CpG row names.}
  \item{model}{Either \code{"parent"} or \code{"lite"}.}
  \item{k}{For Lite models, a model size supported by the selected generation.}
  \item{generation}{One of \code{"production"} (default), \code{"v6"}, \code{"v5"}, or \code{"v4"}. Production selection follows the frozen availability priority V6 \code{ea_full}, \code{ea_public}, \code{core}, then a V5 compatibility fallback only when no V6 artifact is materialized.}
  \item{variant}{Registry variant. It must be NULL for \code{generation = "production"}; explicit V6 scoring accepts a named variant.}
  \item{duplicate_policy}{Either \code{"error"} (default) or the explicit EPICv2 base-CpG policy \code{"collapse_median"}.}
}
\value{A one-row data frame containing required, present, and missing probes, observed CpG fraction, absolute coefficient-weight coverage, duplicate-collapse counts, artifact SHA-256, and registry evidence tier.}
\description{Checks structural availability of CpGs required by a registry-selected frozen Clock.World model. EPICv2 base-CpG duplicates error by default; an explicitly requested median collapse is audited.}
