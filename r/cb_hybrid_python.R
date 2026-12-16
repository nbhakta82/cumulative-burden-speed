# R + Python: R keeps the interface and draws the bootstrap samples; the arithmetic is done by the Python
# package python/cbkernel (compiled with Numba when it is installed, otherwise NumPy), through reticulate.
#
#   MCC_python(id, time, cause, Tstart = 0)                        the curve, as MCC()
#   MCC_python(id, time, cause, Tstart, c_interval = TRUE)         with bootstrap, as MCC_boot_fast()
#
# Python is the one named in RETICULATE_PYTHON; the package is found through PYTHONPATH (bench/env.sh sets
# both). Needs cb_common.R.

cb_python <- local({
  api <- NULL
  function() {
    if (is.null(api)) {
      api <<- reticulate::import("cbkernel.api", convert = TRUE)
      api$warm_up()                       # load the kernel now, so that the first analysis is not slower
    }
    api
  }
})

MCC_python <- function(id, time, cause, Tstart = 0, c_interval = FALSE, nboot = 1000L,
                       estimator = c("baseline", "aj"), seed_offset = 2016L) {
  estimator <- match.arg(estimator)
  mark <- proc.time()[["elapsed"]]
  lap <- function() { now <- proc.time()[["elapsed"]]; d <- now - mark; mark <<- now; d }
  api <- cb_python()
  Tstart <- cb_check(id, time, cause, Tstart)
  s <- cb_subjects(id)
  nboot <- if (c_interval) as.integer(nboot) else 1L
  stages <- list(prepare = lap())
  w <- if (c_interval) cb_weights(s$nsub, nboot, seed_offset) else matrix(1, s$nsub, 1L)
  stages$draws <- lap()
  r <- api$from_r(as.integer(s$group), as.numeric(time), as.integer(cause), Tstart, w, estimator)
  times <- as.numeric(r$time); point <- as.numeric(r$point)
  stages$kernel <- lap()
  if (r$near_ties > 0L)
    warning(r$near_ties, " warnings about times (close enough for survival::aeqSurv to treat as equal in some bootstrap resample, or ages so large that crprep's tie-breaking shift is lost): the R base case ",
            "may then differ from this code", call. = FALSE)
  if (!c_interval) return(structure(data.frame(time = times, SumCIs = point), near_ties = r$near_ties))
  out <- cb_result(times, point, t(r$reps), nboot)
  stages$interval <- lap()
  attr(out, "stages") <- stages
  attr(out, "kernel") <- r$kernel
  attr(out, "near_ties") <- r$near_ties
  out
}
