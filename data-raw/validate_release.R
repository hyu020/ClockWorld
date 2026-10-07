# Validate an installed release and execute the documented examples.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Supply package source root, result directory and MethylOmni source root.")
root <- normalizePath(args[1], mustWork = TRUE)
output <- args[2]; dir.create(output, recursive = TRUE, showWarnings = FALSE)
library(ClockWorld)
stopifnot(as.character(packageVersion("ClockWorld")) == "0.6.0")
data(globalclock_example)
d <- globalclock_example
age <- setNames(d$metadata$chronAge, d$metadata$sample_id)
r <- score_globalclock(d$beta, chronAge = age)
checks <- data.frame(check = character(), max_absolute_difference = numeric(), tolerance = numeric())
for (term in c("DNAmAge", "DeltaAge", "ResidualEAA")) {
  error <- max(abs(r[[term]] - d$expected[[term]]))
  stopifnot(error < 1e-8)
  checks <- rbind(checks, data.frame(check = paste("independent_expected", term),
                                    max_absolute_difference = error, tolerance = 1e-8))
}
# Use the other package's actual EAA flow without modifying it or depending on it.
other <- new.env(parent = globalenv())
sys.source(file.path(args[3], "R/input.R"), envir = other)
sys.source(file.path(args[3], "R/eaa.R"), envir = other)
for (id in c("GC160", "GC12")) {
  x <- r[r$model == id, ]
  external <- other$compute_eaa(setNames(x$DNAmAge, x$sample_id), age,
     method = c("DeltaAge", "ResidualEAA"), clock_id = id)
  error <- max(abs(x$ResidualEAA - external$ResidualEAA))
  stopifnot(error < 1e-8)
  checks <- rbind(checks, data.frame(check = paste("MethylOmni_ResidualEAA", id),
                                    max_absolute_difference = error, tolerance = 1e-8))
}
write.csv(r, file.path(output, "example_results.csv"), row.names = FALSE)
write.csv(checks, file.path(output, "numerical_equivalence.csv"), row.names = FALSE)
# Every runnable fenced R block in the README and Chinese guide, excluding install instructions.
old <- setwd(output)
for (doc in c("README.md", "docs/User_Guide_zh.md")) {
  lines <- readLines(file.path(root, doc), encoding = "UTF-8", warn = FALSE)
  starts <- which(lines == "```r")
  ends <- which(lines == "```")
  context <- new.env(parent = globalenv())
  for (start in starts) {
    finish <- min(ends[ends > start])
    code <- paste(lines[seq.int(start + 1L, finish - 1L)], collapse = "\n")
    if (grepl("install.packages|install_github", code, fixed = FALSE)) next
    eval(parse(text = code), envir = context)
  }
  cat("Executed documented R blocks:", doc, "\n")
}
setwd(old)
stopifnot(nzchar(system.file("guide", "User_Guide_zh.html", package = "ClockWorld")))
stopifnot(nzchar(system.file("doc", "GlobalClock.html", package = "ClockWorld")))
versions <- data.frame(package = c("R", "ClockWorld", "testthat", "knitr", "rmarkdown"),
  version = c(as.character(getRversion()), vapply(c("ClockWorld", "testthat", "knitr", "rmarkdown"),
    function(p) as.character(packageVersion(p)), character(1))))
write.csv(versions, file.path(output, "software_versions.csv"), row.names = FALSE)
cat("Installed release, original EAA flow and documentation validated.\n")
