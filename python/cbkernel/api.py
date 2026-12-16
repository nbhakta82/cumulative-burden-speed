"""One call that does the whole analysis of one data set. Used by run_task.py and by the R + Python arm."""
import importlib.util
import time

import numpy as np

from . import core


def get_kernel(name):
    """Returns (the name used, the compiled bootstrap loop or None for NumPy). "auto": Numba if installed."""
    if name == "numpy":
        return name, None
    if name == "auto" and importlib.util.find_spec("numba") is None:
        return "numpy", None
    if name in ("numba", "auto"):
        from .numba_kernel import kernel
        return "numba", kernel
    raise ValueError(f"unknown kernel: {name}")


def warm_up(kernel="auto"):
    """Load the kernel (and compile it, the first time on a computer) before any timing. Returns its name."""
    r = cumulative_burden(np.array([1, 1, 2, 3]), np.array([2.0, 3.0, 2.5, 4.0]), np.array([1, 0, 2, 0]),
                          np.array([1.0, 1.0, 1.0, 1.5]), nboot=2, kernel=kernel)
    return r["kernel"]


def cumulative_burden(ids, times, cause, tstart=0.0, nboot=1000, estimator="baseline", kernel="numpy",
                      weights=None, seed_offset=2016, limits=True):
    """The curve, its replicates and the 95% limits.

    weights: None to draw the subjects as R does, or one row per replicate with the number of times each
    subject (in order of first appearance) is drawn.
    Returns a dict: time, point, low, up, reps (one row per replicate), n_success, stages (seconds).
    limits=False leaves out the 95% limits (the R + Python arm computes them in R).
    """
    if estimator not in core.ESTIMATORS:
        raise ValueError(f"estimator must be one of {core.ESTIMATORS}")
    stages, mark = {}, time.perf_counter()

    def lap(name):
        nonlocal mark
        now = time.perf_counter()
        stages[name] = now - mark
        mark = now

    p, point = core.point_estimate(ids, times, cause, tstart, estimator)
    lap("point")
    if weights is None:
        weights = core.draw_weights(p.nsub, int(nboot), seed_offset)
    else:
        weights = np.asarray(weights, dtype=np.float64)
    lap("draws")
    kernel, compiled = get_kernel(kernel)
    reps = core.bootstrap(p, weights, estimator, compiled)
    lap("bootstrap")
    low = up = n_success = None
    if limits:
        low, up, n_success = core.percentile_interval(reps)
        lap("interval")
    return {"time": p.grid, "point": point, "low": low, "up": up, "reps": reps, "n_success": n_success,
            "subjects": p.nsub, "stages": stages, "kernel": kernel, "near_ties": p.near_ties}


def from_r(group, times, cause, tstart, weights, estimator="baseline", kernel="auto"):
    """For the R + Python arm: R passes the subject numbers and its own draws (one column per replicate)."""
    r = cumulative_burden(np.asarray(group), np.asarray(times, dtype=np.float64), np.asarray(cause),
                          np.asarray(tstart, dtype=np.float64), estimator=estimator, kernel=kernel,
                          weights=np.asarray(weights, dtype=np.float64).T, limits=False)
    return {"time": r["time"], "point": r["point"], "reps": r["reps"], "stages": r["stages"], "kernel": r["kernel"],
            "near_ties": r["near_ties"]}
