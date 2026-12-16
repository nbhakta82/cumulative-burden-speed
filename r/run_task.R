#!/usr/bin/env Rscript
# Run one or more cumulative burden tasks with one of the R arms and write the results and a time log.
#
#   Rscript r/run_task.R --arm ARM --list FILE --nboot N [--estimator baseline|aj]
#
#   ARM   baseline   MCCfunctions_Revised.R, unchanged (fast engine, grid = "original")
#         survfit    the same file with km_engine = "survfit" (its reference engine)
#         direct     the direct formula in plain R (cb_direct.R)
#         python     R interface and random numbers, arithmetic in Python (cb_hybrid_python.R)
#         rust       R interface and random numbers, arithmetic in Rust (cb_hybrid_rust.R)
#   FILE  one task per line: name <tab> input csv <tab> output prefix
#
# For each task: PREFIX.curve.csv (time, SumCIs, low, up), PREFIX.reps.f64 (the replicate curves, one after
# another, 8-byte numbers) and PREFIX.time.json (seconds per stage).

args <- commandArgs(trailingOnly = TRUE)
opt <- list(estimator = "baseline", nboot = "1000")
for (i in seq(1, length(args), by = 2)) opt[[sub("^--", "", args[i])]] <- args[i + 1]
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
here <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE)))   # Rscript writes spaces in a path as ~+~
nboot <- as.integer(opt$nboot)
arm <- opt$arm
clock <- function() proc.time()[["elapsed"]]

t0 <- clock()
suppressPackageStartupMessages({
  if (arm %in% c("baseline", "survfit")) {
    source(file.path(here, "MCCfunctions_Revised.R"))
  } else {
    source(file.path(here, "cb_common.R"))
    source(file.path(here, switch(arm, direct = "cb_direct.R", python = "cb_hybrid_python.R",
                                  rust = "cb_hybrid_rust.R", stop("unknown arm: ", arm))))
  }
})
t_load <- clock() - t0
if (arm != "baseline" && arm != "survfit") {
  run <- switch(arm, direct = MCC_direct, python = MCC_python, rust = MCC_rust)
} else if (opt$estimator != "baseline") {
  stop("the base case has one estimator")
}

tasks <- read.delim(opt$list, header = FALSE, col.names = c("task", "input", "prefix"),
                    stringsAsFactors = FALSE, quote = "")
for (j in seq_len(nrow(tasks))) {
  cpu0 <- sum(proc.time()[c("user.self", "sys.self")])
  t0 <- clock()
  d <- read.csv(tasks$input[j], colClasses = c("character", "numeric", "integer", "numeric"))
  t_read <- clock() - t0

  t0 <- clock()
  if (arm %in% c("baseline", "survfit")) {
    engine <- if (arm == "baseline") "fast" else "survfit"
    point <- MCC(d$id, d$time, d$cause, Tstart = d$tstart, km_engine = engine)
    t_point <- clock() - t0
    t0 <- clock()
    out <- MCC_boot_fast(d$id, d$time, d$cause, d$tstart, nboot = nboot, km_engine = engine,
                         grid = "original", progress_every = 0L, on_error = "skip")
    stages <- list(point = t_point, bootstrap = clock() - t0)
  } else {
    out <- run(d$id, d$time, d$cause, d$tstart, c_interval = TRUE, nboot = nboot, estimator = opt$estimator)
    stages <- c(attr(out, "stages"), list(all = clock() - t0))
  }

  t0 <- clock()
  ci <- out$MCC_CI
  writeLines(c("time,SumCIs,low,up", sprintf("%.17g,%.17g,%.17g,%.17g", ci$time, ci$SumCIs, ci$low, ci$up)),
             paste0(tasks$prefix[j], ".curve.csv"))
  writeBin(as.vector(as.matrix(out$MCCw1000vals[, -(1:2)])), paste0(tasks$prefix[j], ".reps.f64"))
  t_write <- clock() - t0
  log <- list(arm = paste0("r_", arm), task = tasks$task[j], estimator = opt$estimator, nboot = nboot,
              subjects = length(unique(d$id)), rows = nrow(d), grid = nrow(ci), n_success = out$n_success,
              near_ties = if (is.null(attr(out, "near_ties"))) NA else attr(out, "near_ties"),
              load = if (j == 1L) t_load else 0, read = t_read, stages = stages, write = t_write,
              cpu = sum(proc.time()[c("user.self", "sys.self")]) - cpu0)
  writeLines(jsonlite::toJSON(log, auto_unbox = TRUE, digits = 9), paste0(tasks$prefix[j], ".time.json"))
}
