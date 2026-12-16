# Cumulative burden by the direct formula, in plain R (no mstate, no data expansion).
#
#   MCC_direct(id, time, cause, Tstart = 0)                        the curve, as MCC()
#   MCC_direct(id, time, cause, Tstart, c_interval = TRUE)         with bootstrap, as MCC_boot_fast()
#
# estimator = "baseline" reproduces MCCfunctions_Revised.R; estimator = "aj" is the Aalen-Johansen
# estimator with delayed entry (survival::survfit). The formulas are in python/cbkernel/core.py.
# Needs cb_common.R.

cb_prepare <- function(id, time, cause, Tstart = 0, estimator = "baseline") {
  Tstart <- cb_check(id, time, cause, Tstart)
  n <- length(id)
  at_entry <- time == Tstart
  time[at_entry] <- Tstart[at_entry] + exp(-13)
  s <- cb_subjects(id)
  nsub <- s$nsub
  cause1 <- cause
  cause1[cause == 2L] <- -1L
  ord <- order(s$group, time, -cause1)
  group <- s$group[ord]; time <- time[ord]; cause <- cause[ord]; Tstart <- Tstart[ord]
  counts <- tabulate(group, nsub)
  first_idx <- cumsum(counts) - counts + 1L
  event_order <- seq_len(n) - rep.int(first_idx, counts) + 1L
  delayed <- tabulate(group[Tstart != 0], nsub) > 0L
  p <- list(nsub = nsub, delayed = delayed, truncated = any(delayed), orders = list(), near_ties = 0L)
  n_orders <- if (any(cause == 1L)) max(event_order[cause == 1L]) else 0L
  for (k in seq_len(n_orders)) {
    idx <- first_idx + pmin(counts, k) - 1L
    status <- cause[idx]
    status[counts < k & status == 1L] <- 0L
    if (!any(status == 1L)) next
    a <- Tstart[idx]; x <- time[idx]
    if (p$truncated && any(a >= x)) stop("Tstop must be greater than Tstart")
    tt <- sort(unique(c(x, a)))
    nt <- length(tt)
    # pairs of distinct times that survival::aeqSurv treats as equal and this code does not
    if (p$truncated) p$near_ties <- p$near_ties + sum(diff(tt) <= sqrt(.Machine$double.eps) * max(1, max(abs(tt))) + 1e-9)
    # ages so large that crprep's tie-breaking shift (1000 eps) is lost in floating point
    if (p$truncated && length(p$orders) == 0L && (any(x + 1000 * .Machine$double.eps == x) || any(a + 2000 * .Machine$double.eps == a)))
      p$near_ties <- p$near_ties + 1L
    ix <- match(x, tt); ia <- match(a, tt)
    # for weighted counts at each time: the subjects sorted by time, and how many fall at or before each time
    by_time <- function(sel, pos) list(o = sel[order(pos[sel])], upto = cumsum(tabulate(pos[sel], nt)) + 1L)
    p$orders[[length(p$orders) + 1L]] <- list(
      times = tt, events = which(tabulate(ix[status == 1L], nt) > 0L), delayed = which(a != 0),
      sa = by_time(seq_len(nsub), ia), s0 = by_time(which(status == 0L), ix),
      s1 = by_time(which(status == 1L), ix), s2 = by_time(which(status == 2L), ix))
  }
  if (p$near_ties > 0L)
    warning(p$near_ties, " warnings about times (pairs of distinct times close enough for survival::aeqSurv to treat them ",
            "as equal in some bootstrap resample, or ages so large that crprep's tie-breaking shift is lost): the R base case ",
            "may then differ from this code", call. = FALSE)
  cb_set_grid(p, estimator)
}

# The rise of one order's cumulative incidence at each of its possible event times.
cb_increments <- function(od, w, estimator, truncated) {
  upto <- function(s) c(0, cumsum(w[s$o]))[s$upto]
  step <- function(z) z - c(0, z[-length(z)])
  before <- function(f, start, fun) c(start, fun(f[-length(f)]))
  ca <- upto(od$sa); c0 <- upto(od$s0); c1 <- upto(od$s1); c2 <- upto(od$s2)
  wa <- step(ca); w0 <- step(c0); w1 <- step(c1); w2 <- step(c2)
  wx <- w0 + w1 + w2
  cx <- c0 + c1 + c2
  n <- (ca - wa) - (cx - wx)
  ev <- od$events
  if (estimator == "aj" || !truncated) {
    h <- (w1 + w2) / n
    h[!(n > 0)] <- 0
    h1 <- w1[ev] / n[ev]
    h1[!(w1[ev] > 0)] <- 0
    return(before(1 - h, 1, cumprod)[ev] * h1)
  }
  fc <- 1 - w0 / n
  fc[!(w0 > 0)] <- 1
  fe <- 1 - wa / (ca - cx)
  fe[!(wa > 0)] <- 1
  weight <- before(fc, 1, cumprod) * rev(cumprod(rev(fe)))
  q <- w2 / weight
  q[w2 > 0 & !(weight > 1e-100)] <- NaN
  q[!(w2 > 0)] <- 0
  hazard <- w1[ev] / (n[ev] + weight[ev] * before(q, 0, cumsum)[ev])
  hazard[!(w1[ev] > 0)] <- 0
  # the base case stops a replicate when a weighted hazard is outside 0 to 1 (by more than 1e-10), else clamps it
  if (anyNA(hazard) || any(hazard < -1e-10 | hazard > 1 + 1e-10)) return(rep(NA_real_, length(ev)))
  hazard <- pmin(1, pmax(0, hazard))
  cif <- 1 - cumprod(1 - hazard)
  step(cif)
}

# Time points of the full-data curve, and where each order's event times fall on them.
cb_set_grid <- function(p, estimator) {
  w <- rep(1, p$nsub)
  kept <- lapply(p$orders, function(od) {
    inc <- cb_increments(od, w, estimator, p$truncated)
    if (anyNA(inc)) stop("the weights are not defined at an event time (empty risk set, or a weighted hazard outside 0 to 1)")
    od$times[od$events][inc != 0]
  })
  p$grid <- if (!length(p$orders)) 20 else sort(unique(c(unlist(kept), if (!p$truncated) 0)))
  if (!length(p$grid) || !all(is.finite(p$grid)))
    stop("no estimable event times: the risk set is empty or the weights are not defined")
  for (j in seq_along(p$orders)) {
    od <- p$orders[[j]]
    pos <- findInterval(od$times[od$events], p$grid, left.open = TRUE) + 1L
    p$orders[[j]]$pos <- pos
    p$orders[[j]]$repeated <- anyDuplicated(pos) > 0L
  }
  p
}

# Cumulative burden on p$grid for subject weights w.
cb_curve <- function(p, w, estimator) {
  ng <- length(p$grid)
  total <- numeric(ng + 1L)
  truncated <- p$truncated && any(w[p$delayed] != 0)
  if (truncated && estimator == "baseline") {
    # the base case's crprep fails when an order with events has no subject with a non-zero entry time
    for (od in p$orders) if (sum(w[od$s1$o]) > 0 && sum(w[od$delayed]) == 0) return(rep(NA_real_, ng))
  }
  for (od in p$orders) {
    inc <- cb_increments(od, w, estimator, truncated)
    if (od$repeated) {
      for (j in seq_along(inc)) total[od$pos[j]] <- total[od$pos[j]] + inc[j]
    } else {
      total[od$pos] <- total[od$pos] + inc
    }
  }
  cumsum(total[seq_len(ng)])
}

MCC_direct <- function(id, time, cause, Tstart = 0, c_interval = FALSE, nboot = 1000L,
                       estimator = c("baseline", "aj"), seed_offset = 2016L, weights = NULL) {
  estimator <- match.arg(estimator)
  mark <- proc.time()[["elapsed"]]
  lap <- function() { now <- proc.time()[["elapsed"]]; d <- now - mark; mark <<- now; d }
  p <- cb_prepare(id, time, cause, Tstart, estimator)
  point <- cb_curve(p, rep(1, p$nsub), estimator)
  if (!all(is.finite(point))) stop("the cumulative burden is not finite (empty risk set or undefined weights)")
  if (!c_interval) return(structure(data.frame(time = p$grid, SumCIs = point), near_ties = p$near_ties))
  stages <- list(point = lap())
  nboot <- as.integer(nboot)
  if (is.null(weights)) weights <- cb_weights(p$nsub, nboot, seed_offset)
  stages$draws <- lap()
  mat <- matrix(NA_real_, length(p$grid), nboot)
  for (b in seq_len(nboot)) mat[, b] <- cb_curve(p, weights[, b], estimator)
  stages$bootstrap <- lap()
  out <- cb_result(p$grid, point, mat, nboot)
  stages$interval <- lap()
  attr(out, "stages") <- stages
  attr(out, "near_ties") <- p$near_ties
  out
}
