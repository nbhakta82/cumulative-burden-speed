#!/usr/bin/env Rscript
# Check estimator = "aj" against the survival package, which is independent of every arm here.
#
#   Rscript checks/check_aj.R --list FILE --out results.csv
#
# FILE: one task per line, name <tab> input csv (id,time,cause,tstart) [<tab> anything].
# For each task the curve of MCC_direct(estimator = "aj") is compared with the sum over event orders of the
# Aalen-Johansen cumulative incidence from survival::survfit (delayed entry, death as a competing event),
# at every time at which either curve can change.

args <- commandArgs(trailingOnly = TRUE)
opt <- list()
for (i in seq(1, length(args), by = 2)) opt[[sub("^--", "", args[i])]] <- args[i + 1]
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
here <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE)))
suppressPackageStartupMessages(library(survival))
source(file.path(here, "..", "r", "cb_common.R"))
source(file.path(here, "..", "r", "cb_direct.R"))

step_at <- function(times, values, at) c(0, values)[findInterval(at, times) + 1L]

reference <- function(d) {
  at_entry <- d$time == d$tstart
  d$time[at_entry] <- d$tstart[at_entry] + exp(-13)
  key <- ifelse(d$cause == 1, 0, ifelse(d$cause == 0, 1, 2))
  d <- d[order(d$id, d$time, key), ]
  d$k <- ave(seq_len(nrow(d)), d$id, FUN = seq_along)
  d$count <- ave(d$k, d$id, FUN = length)
  curves <- list()
  for (k in seq_len(max(c(0, d$k[d$cause == 1])))) {
    e <- d[d$k == pmin(d$count, k), ]
    e$cause[e$count < k & e$cause == 1] <- 0
    if (!any(e$cause == 1)) next
    fit <- survfit(Surv(tstart, time, factor(cause, 0:2)) ~ 1, data = e, id = id)
    curves[[length(curves) + 1L]] <- list(time = fit$time, cif = fit$pstate[, 2])
  }
  curves
}

tasks <- read.delim(opt$list, header = FALSE, stringsAsFactors = FALSE, quote = "")
rows <- vector("list", nrow(tasks))
for (j in seq_len(nrow(tasks))) {
  d <- read.csv(tasks[j, 2], colClasses = c("character", "numeric", "integer", "numeric"))
  mine <- MCC_direct(d$id, d$time, d$cause, d$tstart, estimator = "aj")
  ref <- reference(d)
  at <- sort(unique(c(mine$time, unlist(lapply(ref, `[[`, "time")))))
  total <- if (length(ref)) Reduce(`+`, lapply(ref, function(r) step_at(r$time, r$cif, at))) else 0 * at
  rows[[j]] <- data.frame(task = tasks[j, 1], subjects = length(unique(d$id)), events = sum(d$cause == 1),
                          event_orders = length(ref), times_checked = length(at),
                          largest_difference = max(abs(total - step_at(mine$time, mine$SumCIs, at))),
                          burden_at_end = tail(mine$SumCIs, 1))
}
out <- do.call(rbind, rows)
write.csv(out, opt$out, row.names = FALSE)
cat(sprintf("%d tasks, %d times checked: largest difference between the direct formula (aj) and survival::survfit %.3g\n",
            nrow(out), sum(out$times_checked), max(out$largest_difference)))
