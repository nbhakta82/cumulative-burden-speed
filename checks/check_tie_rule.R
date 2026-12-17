#!/usr/bin/env Rscript
# Where the R base case and the Aalen-Johansen estimator part: the rule for tied times.
#
#   Rscript checks/check_tie_rule.R [input csv (id,time,cause,tstart)]      default: the dummy data
#
# Uses the first event order only (each subject's first record), where the cumulative burden is one
# cumulative incidence, and shows:
#   1. the value from mstate::crprep as installed, from the corrected crprep in MCCfunctions_Revised.R, and
#      from survival::survfit (Aalen-Johansen with delayed entry);
#   2. that the censoring weights of the corrected crprep follow rule B below, not rule A:
#        rule A  a subject with an event at time c has left the risk set before a censoring at c
#        rule B  a subject with an event at time c is still in the risk set of a censoring at c
#      Rule A is the convention under which the weighted estimator equals Aalen-Johansen.

args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
here <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE)))
input <- if (length(args)) args[1] else file.path(here, "..", "data", "workloads", "dummy", "inputs", "dummy.csv")
suppressPackageStartupMessages({
  library(survival)
  library(mstate)
  source(file.path(here, "..", "r", "MCCfunctions_Revised.R"))
})
options(digits = 12)

d <- read.csv(input, colClasses = c("character", "numeric", "integer", "numeric"))
at_entry <- d$time == d$tstart                       # as the base case: an event at entry is moved just after it
d$time[at_entry] <- d$tstart[at_entry] + exp(-13)
key <- ifelse(d$cause == 1, 0, ifelse(d$cause == 0, 1, 2))
d <- d[order(d$id, d$time, key), ]
k1 <- d[!duplicated(d$id), ]
a <- k1$tstart; x <- k1$time; s <- k1$cause
cat(sprintf("%s\n%d subjects; first record: %d events, %d competing events, %d censored\n", basename(input),
            nrow(k1), sum(s == 1), sum(s == 2), sum(s == 0)))
cat(sprintf("censoring times that are also the time of another subject's event or competing event: %d of %d\n",
            sum(unique(x[s == 0]) %in% x[s != 0]), length(unique(x[s == 0]))))
cat(sprintf("R %s, survival %s, mstate %s\n\n", getRversion(), packageVersion("survival"), packageVersion("mstate")))

cif <- function(crp) {
  e <- crp(Tstop = "time", status = "cause", data = k1, trans = 1, cens = 0, Tstart = "tstart", id = "id")
  tail(1 - weighted_KM_fast(e)$surv, 1)
}
installed <- getS3method("crprep", "default", envir = asNamespace("mstate"))
aj <- survfit(Surv(tstart, time, factor(cause, 0:2)) ~ 1, data = k1, id = id)
cat("1. Cumulative incidence of the first event at the last event time\n")
cat(sprintf("   mstate::crprep as installed, then weighted Kaplan-Meier      %.10f   (changes with the order of the rows)\n",
            cif(installed)))
cat(sprintf("   corrected crprep in MCCfunctions_Revised.R (the base case)   %.10f\n", cif(crprep_fixed)))
cat(sprintf("   survival::survfit, Aalen-Johansen with delayed entry         %.10f\n\n", max(aj$pstate[, 2])))

e <- crprep_fixed(Tstop = "time", status = "cause", data = k1, trans = 1, cens = 0, Tstart = "tstart", id = "id",
                  shorten = FALSE)
at_exit <- ave(e$Tstop, e$id, FUN = function(z) z[1])
competing <- e$status == 2
uc <- sort(unique(x[s == 0]))
weights <- function(events_leave_first) {
  at_risk <- vapply(uc, function(v) sum(a < v & x >= v) - if (events_leave_first) sum(x == v & s != 0) else 0, 0)
  g <- c(1, cumprod(1 - vapply(uc, function(v) sum(x == v & s == 0), 0) / at_risk))
  g_before <- function(t) g[findInterval(t, uc, left.open = TRUE) + 1]
  w <- g_before(e$Tstop) / g_before(at_exit)
  w[!competing] <- 1
  w
}
cat(sprintf("2. Censoring weights of the corrected crprep (%s rows), largest difference from\n", format(nrow(e), big.mark = ",")))
cat(sprintf("   rule A (events leave before a censoring at the same time)    %.3g\n", max(abs(e$weight.cens - weights(TRUE)))))
cat(sprintf("   rule B (events still at risk at a censoring at the same time) %.3g\n", max(abs(e$weight.cens - weights(FALSE)))))
