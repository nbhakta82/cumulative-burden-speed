# R + Rust: R keeps the interface and draws the bootstrap samples; the arithmetic is done by the Rust
# library (rust/, built with "cargo build --release"), called through .C().
#
#   MCC_rust(id, time, cause, Tstart = 0)                          the curve, as MCC()
#   MCC_rust(id, time, cause, Tstart, c_interval = TRUE)           with bootstrap, as MCC_boot_fast()
#
# The library is found through the environment variable CB_RUST_LIB (bench/env.sh sets it).
# Needs cb_common.R.

cb_rust_load <- function() {
  if (is.loaded("cb_bootstrap_r")) return(invisible(TRUE))
  lib <- Sys.getenv("CB_RUST_LIB")
  if (!nzchar(lib) || !file.exists(lib))
    stop("Rust library not found: build it (cargo build --release in rust/) and set CB_RUST_LIB to its path")
  dyn.load(lib)
  invisible(TRUE)
}

MCC_rust <- function(id, time, cause, Tstart = 0, c_interval = FALSE, nboot = 1000L,
                     estimator = c("baseline", "aj"), seed_offset = 2016L) {
  estimator <- match.arg(estimator)
  mark <- proc.time()[["elapsed"]]
  lap <- function() { now <- proc.time()[["elapsed"]]; d <- now - mark; mark <<- now; d }
  cb_rust_load()
  Tstart <- cb_check(id, time, cause, Tstart)
  s <- cb_subjects(id)
  nboot <- if (c_interval) as.integer(nboot) else 0L
  stages <- list(prepare = lap())
  w <- if (c_interval) cb_weights(s$nsub, nboot, seed_offset) else numeric(0)
  stages$draws <- lap()
  room <- sum(cause == 1) + 1L
  if (as.numeric(room) * max(nboot, 1L) >= .Machine$integer.max) stop("too many replicates for one call: split them")
  r <- .C("cb_bootstrap_r", n = length(id), group = as.integer(s$group), time = as.double(time),
          cause = as.integer(cause), tstart = Tstart, nsub = s$nsub, nboot = nboot, weights = w,
          estimator = if (estimator == "baseline") 0L else 1L, max_grid = as.integer(room),
          ngrid = integer(1), near = integer(1), grid = double(room), point = double(room), reps = double(room * nboot),
          status = integer(1), NAOK = TRUE)
  if (r$status != 0L)
    stop(switch(r$status, "Tstop must be greater than Tstart", "invalid input", "not enough room for the result"))
  g <- seq_len(r$ngrid)
  stages$kernel <- lap()
  if (r$near > 0L)
    warning(r$near, " warnings about times (close enough for survival::aeqSurv to treat as equal in some bootstrap resample, or ages so large that crprep's tie-breaking shift is lost): the R base case ",
            "may then differ from this code", call. = FALSE)
  if (!c_interval) return(structure(data.frame(time = r$grid[g], SumCIs = r$point[g]), near_ties = r$near))
  out <- cb_result(r$grid[g], r$point[g], matrix(r$reps[seq_len(r$ngrid * nboot)], r$ngrid, nboot), nboot)
  stages$interval <- lap()
  attr(out, "stages") <- stages
  attr(out, "near_ties") <- r$near
  out
}
