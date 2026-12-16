"""Cumulative burden (mean cumulative count by summed cumulative incidence) without data expansion.

The R base case (MCCfunctions_Revised.R) builds, for every event order k (first event, second event, ...), a
competing-risks data set with one row per subject, expands it with mstate::crprep into weighted rows and runs a
weighted Kaplan-Meier. The same numbers follow from sums over sorted times, with no expansion:

    n(t)   = number with entry < t <= exit                               (the risk set)
    G(t-)  = product over censoring times c < t of 1 - censored(c) / n(c)
    H(t-)  = product over entry times v >= t of 1 - entered(v) / #(entry <= v < exit)
    C(t-)  = sum over competing events at x < t of 1 / (G(x-) H(x-))
    hazard = events(t) / (n(t) + G(t-) H(t-) C(t-));   CIF_k(t) = 1 - product(1 - hazard)

estimator "baseline" is exactly that, and reproduces the R base case. In it, a subject with an event at time c
is still counted in n(c) when another subject is censored at c.
estimator "aj" is the Aalen-Johansen estimator with delayed entry (S(t-) * events(t) / n(t)), which is what
survival::survfit gives; it removes events before censorings at the same time. Without delayed entry the base
case uses cmprsk::cuminc, which is "aj".

Where the base case and these formulas can differ (with delayed entry):
  - the base case reads its times through survival::survfit, which treats times closer than aeqSurv's tolerance
    (about 1.5e-8 times the mean of the times, at least 1.5e-8) as equal. Exact ties are covered by the formulas
    above. Times that are close but not equal are not: this code uses them as given. prepare() counts, in each
    event order, pairs of distinct times that are no further apart than the largest tolerance aeqSurv could use in
    any bootstrap resample or after its small time shifts (Prepared.near_ties), and warns. If the count is 0 the
    base case cannot merge two distinct ages of the data: a resample's adjacent times are a subset of the full
    data's, so a merged pair in a resample implies a close pair in the full data; the mean that sets the tolerance
    is at most the largest time; the shifts are about 1e-12. (It can still merge the two shifted copies of one
    exact age, which is the exact-tie rule above.) With ages computed from dates the count is 0, because two
    dates differ by at least a day.
  - the base case breaks ties by adding 1000 * machine epsilon (2.2e-13) to censoring times. For ages of about
    2,048 or more that sum equals the age in floating point, the tie rule above is lost, and the base case then
    treats exact ties differently. prepare() adds 1 to near_ties and warns in that case (ages in days).
  - the base case fails a replicate whose weights are extreme: its sums of weights overflow near 1e308. This
    code stops a replicate when 1 / (G H) at a competing event exceeds 1e100, which also covers the base case's
    overflow, and so is stricter than the base case where the weights are between 1e100 and 1e308.
  - the base case stops a replicate when a weighted hazard falls outside 0 to 1 (more than 1e-10 beyond) and
    clamps it to that range otherwise. increments() does the same.
  - the base case's crprep needs, in every event order of a resample that has events, at least one subject with
    a non-zero entry time (when the resample has any). Otherwise that replicate fails. curve() applies the same
    rule, so such a replicate fails here too.

A bootstrap replicate is the same calculation with each subject weighted by the number of times it was drawn.
"""
import math
import warnings

import numpy as np

from .rrandom import r_sample_indices

TIE_SHIFT = 2.2603294069810542e-06          # exp(-13) as R gives it: added when an event falls at the entry time
NO_EVENT_TIME = 20.0                         # the base case returns one row (time 20, burden 0) when there is no event
TIME_TOLERANCE = 1.4901161193847656e-08      # sqrt(.Machine$double.eps), survival::aeqSurv's default
NEAR_MARGIN = 1e-9                           # added to the cutoff for the shifts of 2e-13 to 4e-13 that crprep makes
HAZARD_TOL = 1e-10                           # the base case's tolerance for a hazard outside 0 to 1
PREC = 1000 * 2.220446049250313e-16         # crprep's tie-breaking shift
MIN_WEIGHT = 1e-100                          # G(t-) H(t-) below this at a competing event: refuse (reciprocal would overflow)
ESTIMATORS = ("baseline", "aj")


class Order:
    """One event order: one row per subject, and the positions of its times on the order's own time axis."""
    __slots__ = ("times", "ia", "ix", "status", "sub", "ixs", "events", "pos", "dsub", "dsub_mask")


class Prepared:
    __slots__ = ("nsub", "orders", "truncated", "delayed", "grid", "point", "near_ties")


def prepare(ids, time, cause, tstart=0.0):
    time = np.array(time, dtype=np.float64)
    cause = np.asarray(cause)
    if not np.isin(cause, (0, 1, 2)).all():
        raise ValueError("cause must be 0, 1 or 2")
    cause = cause.astype(np.int64)
    tstart = np.array(np.broadcast_to(np.asarray(tstart, dtype=np.float64), time.shape))
    ids = np.asarray(ids)
    if (ids.dtype.kind == "f" and np.isnan(ids).any()) or (ids.dtype == object and any(
            i is None or (isinstance(i, float) and i != i) for i in ids)):
        raise ValueError("missing subject id")
    if len(ids) >= 2**31:
        raise ValueError("more than 2^31 rows is not supported")
    if not (len(ids) == len(time) == len(cause)):
        raise ValueError("id, time and cause must have the same length")
    if not (np.isfinite(time).all() and np.isfinite(tstart).all()):
        raise ValueError("missing or infinite times")
    if (time < 0).any() or (tstart < 0).any():
        raise ValueError("negative times are not supported")
    same = time == tstart
    time[same] = tstart[same] + TIE_SHIFT

    # subjects numbered in order of first appearance, as R's unique(id)
    _, first_pos, inverse = np.unique(ids, return_index=True, return_inverse=True)
    rank = np.empty(len(first_pos), dtype=np.int64)
    rank[np.argsort(first_pos, kind="stable")] = np.arange(len(first_pos))
    subject = rank[inverse]
    nsub = len(first_pos)

    key = np.where(cause == 1, 0, np.where(cause == 0, 1, 2))      # tied times: event, censoring, competing
    o = np.lexsort((key, time, subject))
    time, cause, tstart, subject = time[o], cause[o], tstart[o], subject[o]
    counts = np.bincount(subject, minlength=nsub)
    first = np.cumsum(counts) - counts
    order_in_subject = np.arange(len(time)) - np.repeat(first, counts) + 1

    p = Prepared()
    p.nsub = nsub
    p.delayed = np.bincount(subject, tstart != 0, minlength=nsub) > 0
    p.truncated = bool(p.delayed.any())
    p.orders = []
    p.near_ties = 0
    is_event = cause == 1
    n_orders = int(order_in_subject[is_event].max()) if is_event.any() else 0
    for k in range(1, n_orders + 1):
        idx = first + np.minimum(counts, k) - 1                    # the kth record, or the last one
        status = cause[idx].copy()
        status[(counts < k) & (status == 1)] = 0                   # a last record that is an event: censored there
        if not (status == 1).any():
            continue
        a, x = tstart[idx], time[idx]
        if p.truncated and (a >= x).any():
            raise ValueError("an entry time is not before the exit time")
        od = Order()
        od.times, inv = np.unique(np.concatenate([x, a]), return_inverse=True)
        od.ix, od.ia, od.status = inv[:nsub], inv[nsub:], status
        od.sub = [np.flatnonzero(status == s) for s in (0, 1, 2)]
        od.dsub_mask = a != 0
        od.dsub = np.flatnonzero(od.dsub_mask)
        od.ixs = [od.ix[i] for i in od.sub]
        od.events = np.flatnonzero(np.bincount(od.ixs[1], minlength=len(od.times)) > 0)
        if p.truncated:
            p.near_ties += int((np.diff(od.times) <= TIME_TOLERANCE * max(1.0, np.abs(od.times).max()) + NEAR_MARGIN).sum())
        p.orders.append(od)
    if p.truncated and p.orders and (((time + PREC) == time).any() or ((tstart + 2 * PREC) == tstart).any()):
        p.near_ties += 1                                           # ages so large that crprep's shift is lost
    if p.near_ties:
        warnings.warn(f"{p.near_ties} warnings about times: pairs of distinct times close enough for survival::aeqSurv to "
                      "treat them as equal in some bootstrap resample, or ages so large (about 2,000 or more) that crprep's "
                      "tie-breaking shift of 2e-13 is lost in floating point. The R base case may then differ from this "
                      "code, so the results can differ from it",
                      RuntimeWarning, stacklevel=2)
    _set_grid(p)
    return p


def _exclusive(x, op, start):
    out = np.empty_like(x)
    out[0] = start
    op(x[:-1], out=out[1:])
    return out


def increments(od, w, estimator, truncated):
    """The rise of the order's cumulative incidence at each of its possible event times (od.events)."""
    nt = len(od.times)
    wa = np.bincount(od.ia, w, nt)
    w0, w1, w2 = (np.bincount(od.ixs[s], w[od.sub[s]], nt) for s in (0, 1, 2))
    wx = w0 + w1 + w2
    ca, cx = np.cumsum(wa), np.cumsum(wx)
    n = (ca - wa) - (cx - wx)
    ev = od.events
    with np.errstate(divide="ignore", invalid="ignore"):
        if estimator == "aj" or not truncated:
            h = np.where(n > 0, (w1 + w2) / n, 0.0)
            return _exclusive(1.0 - h, np.cumprod, 1.0)[ev] * np.where(w1[ev] > 0, w1[ev] / n[ev], 0.0)
        g = _exclusive(np.where(w0 > 0, 1.0 - w0 / n, 1.0), np.cumprod, 1.0)
        fe = np.where(wa > 0, 1.0 - wa / (ca - cx), 1.0)
        weight = g * np.cumprod(fe[::-1])[::-1]
        c = _exclusive(np.where(w2 > 0, np.where(weight > MIN_WEIGHT, w2 / weight, np.nan), 0.0), np.cumsum, 0.0)
        hazard = np.where(w1[ev] > 0, w1[ev] / (n[ev] + weight[ev] * c[ev]), 0.0)
        if not ((hazard >= -HAZARD_TOL) & (hazard <= 1.0 + HAZARD_TOL)).all():     # also catches NaN
            return np.full(len(ev), np.nan)
        hazard = np.clip(hazard, 0.0, 1.0)
        return np.diff(1.0 - np.cumprod(1.0 - hazard), prepend=0.0)


def _set_grid(p, estimator="baseline"):
    """Time points of the full-data curve, and where each order's event times fall on them."""
    w = np.ones(p.nsub)
    kept = [od.times[od.events][increments(od, w, estimator, p.truncated) != 0] for od in p.orders]
    if not p.orders:
        p.grid = np.array([NO_EVENT_TIME])
    else:
        p.grid = np.unique(np.concatenate(kept + ([] if p.truncated else [np.zeros(1)])))
        if not np.isfinite(p.grid).all() or (len(p.grid) == 0):
            raise ValueError("no estimable event times: the risk set is empty or the weights are not defined")
    for od in p.orders:
        od.pos = np.searchsorted(p.grid, od.times[od.events])


def curve(p, w, estimator):
    """Cumulative burden on p.grid for subject weights w."""
    total = np.zeros(len(p.grid) + 1)
    truncated = p.truncated and bool(w[p.delayed].any())
    if truncated and estimator == "baseline":
        for od in p.orders:
            if w[od.sub[1]].sum() > 0 and w[od.dsub].sum() == 0:       # the base case's crprep fails here
                return np.full(len(p.grid), np.nan)
    for od in p.orders:
        np.add.at(total, od.pos, increments(od, w, estimator, truncated))
    return np.cumsum(total[:-1])


def point_estimate(ids, time, cause, tstart=0.0, estimator="baseline"):
    p = prepare(ids, time, cause, tstart)
    if estimator != "baseline":
        _set_grid(p, estimator)
    point = curve(p, np.ones(p.nsub), estimator)
    if not np.isfinite(point).all():
        raise ValueError("the cumulative burden is not finite (empty risk set or undefined weights)")
    return p, point


def draw_weights(nsub, nboot, seed_offset=2016):
    """Row b: how many times each subject is drawn in replicate b, as set.seed(b + seed_offset); sample(uid, TRUE)."""
    w = np.empty((nboot, nsub))
    for b in range(nboot):
        w[b] = np.bincount(r_sample_indices(b + 1 + seed_offset, nsub), minlength=nsub)
    return w


def percentile_interval(mat):
    """Order statistics as in the base case: the ceiling(0.025 n)th and ceiling(0.975 n)th of the valid replicates."""
    valid = np.isfinite(mat).all(axis=1)
    nv = int(valid.sum())
    if nv < 2:
        raise ValueError("fewer than 2 successful bootstrap replicates")
    s = np.sort(mat[valid], axis=0)
    lo, hi = max(1, math.ceil(0.025 * nv)), max(1, math.ceil(0.975 * nv))
    return s[lo - 1], s[hi - 1], nv


def bootstrap(p, weights, estimator="baseline", kernel=None):
    """Replicate curves (one row per replicate) on p.grid. kernel: None for NumPy, or a compiled replacement."""
    weights = np.asarray(weights, dtype=np.float64)
    if weights.ndim != 2 or weights.shape[1] != p.nsub or not np.isfinite(weights).all() or (weights < 0).any():
        raise ValueError(f"weights must be non-negative numbers, one row per replicate and one column per subject "
                         f"({p.nsub}); got shape {weights.shape}")
    if kernel is not None:
        mat = kernel(p, weights, estimator)
    else:
        mat = np.empty((len(weights), len(p.grid)))
        for b, w in enumerate(weights):
            mat[b] = curve(p, w, estimator)
    mat[~np.isfinite(mat).all(axis=1)] = np.nan                       # a failed replicate fails as a whole
    return mat
