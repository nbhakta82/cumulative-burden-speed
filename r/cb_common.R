# Shared by the fast R arms (direct formula in R, R + Python, R + Rust).
# R keeps the interface and the random numbers; the arithmetic is done by cb_direct.R or by a kernel.

# Subjects in order of first appearance, as unique(id) in the base case.
cb_subjects <- function(id) {
  uid <- unique(id)
  list(uid = uid, group = match(id, uid), nsub = length(uid))
}

# Column b: how many times each subject is drawn in replicate b. The draws are those of the base case:
# set.seed(b + seed_offset); sample(uid, replace = TRUE) (for subject labels that are text, as in the task files;
# R's sample() of a single positive number would draw from 1:x).
cb_weights <- function(nsub, nboot, seed_offset = 2016L) {
  w <- matrix(0, nsub, nboot)
  for (b in seq_len(nboot)) {
    set.seed(b + seed_offset)
    w[, b] <- tabulate(sample.int(nsub, nsub, replace = TRUE), nsub)
  }
  w
}

cb_check <- function(id, time, cause, Tstart) {
  n <- length(id)
  stopifnot(length(time) == n, length(cause) == n, length(Tstart) %in% c(1L, n), !anyNA(id), !anyNA(time),
            !anyNA(cause), !anyNA(Tstart), all(cause %in% c(0, 1, 2)))
  if (!all(is.finite(time)) || !all(is.finite(Tstart))) stop("missing or infinite times")
  if (any(time < 0) || any(Tstart < 0)) stop("negative times are not supported")
  if (length(Tstart) == 1L) rep(as.numeric(Tstart), n) else as.numeric(Tstart)
}

# The list MCC_boot_fast() returns, from the time points, the full-data curve and the replicate curves
# (mat: one row per time point, one column per replicate). Percentiles as in the base case.
cb_result <- function(times, point, mat, nboot) {
  if (!all(is.finite(point))) stop("the cumulative burden is not finite (empty risk set or undefined weights)")
  valid <- which(colSums(is.finite(mat)) == nrow(mat))
  if (length(valid) < 2L) stop("Fewer than 2 successful bootstrap replicates")
  mat[, setdiff(seq_len(nboot), valid)] <- NA_real_     # a failed replicate fails as a whole
  lo <- max(1L, ceiling(0.025 * length(valid)))
  hi <- max(1L, ceiling(0.975 * length(valid)))
  ends <- apply(mat[, valid, drop = FALSE], 1L, function(x) sort.int(x, partial = unique(c(lo, hi)))[c(lo, hi)])
  out <- data.frame(time = times, SumCIs = point, low = ends[1L, ], up = ends[2L, ])
  allvals <- data.frame(time = times, SumCIs = point, mat, check.names = FALSE)
  names(allvals)[-(1:2)] <- paste0("MCC", seq_len(nboot))
  failed <- setdiff(seq_len(nboot), valid)
  list(MCC_CI = out, MCCw1000vals = allvals,
       failures = data.frame(boot = failed, message = rep("not finite", length(failed))),
       n_success = length(valid), grid = "original", nboot = nboot)
}
