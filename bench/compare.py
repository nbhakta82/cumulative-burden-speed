#!/usr/bin/env python3
"""Compare the results of one run with those of a reference run (the R base case), task by task.

    python bench/compare.py RUN REFERENCE [--csv FILE] [--fail-above 1e-9]

The tasks compared are those of the REFERENCE run: a task the reference has and the run lacks is a failure.
For each task:
  time points   the same count, and the same numbers bit for bit (a signed zero counts as different)
  curve         largest absolute difference in the full-data curve
  replicates    the same replicates failed (a failed replicate is a whole row of NaN, in both runs), and the
                largest absolute difference over every other replicate curve
  95% limits    largest absolute difference in the lower and upper limits
  files         the curve file has exactly four fields per row, the replicate file is exactly replicates x
                time points numbers long, the time points are finite and increase, the curve and limits are
                finite with low <= up, a failed replicate is a whole row of NaN (not Inf, not partly NaN), and
                at least two replicates succeeded, and the limits are the ceiling(0.025 n)th and ceiling(0.975 n)th
                smallest of the n successful replicates at each time point
The differences are absolute, in the units of the burden (events per person). relative = the largest of the
three absolute differences divided by the largest value of the reference curve.
With --fail-above X the exit code is 1 unless every task was compared, nothing was malformed, the same
replicates failed, and the relative difference is at most X (a difference that is not a number fails).
The run and the reference must have the same number of replicates. With --allow-prefix the first replicates of
the one with more are compared with all of the other, and the limits are not compared; both files are still
checked in full.
"""
import argparse
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def runs_root():
    return Path(os.environ.get("CB_RUNS", Path.home() / "cb-optimization-local" / "runs"))


def bits(x):
    return np.ascontiguousarray(x, dtype=np.float64).view(np.uint64)


def problems(c, r):
    """What is wrong with one task's curve (data frame) and replicates (replicates x time points), or None."""
    t = c.time.to_numpy()
    if not np.isfinite(t).all() or (np.diff(t) <= 0).any():
        return "time points are not finite and increasing"
    if not np.isfinite(c[["SumCIs", "low", "up"]].to_numpy()).all():
        return "curve or limits not finite"
    if (c.low > c.up).any():
        return "a lower limit is above its upper limit"
    failed = ~np.isfinite(r).all(axis=1)
    if np.isinf(r).any() or np.isfinite(r[failed]).any():
        return "a failed replicate is not a whole row of NaN"
    nv = int((~failed).sum())
    if nv < 2:
        return "fewer than 2 successful replicates"
    # a cumulative burden is a sum of cumulative incidences: not negative and not decreasing
    tol = 1e-9
    if (c.SumCIs.to_numpy() < -tol).any() or (np.diff(c.SumCIs.to_numpy()) < -tol).any() \
            or (r[~failed] < -tol).any() or (np.diff(r[~failed], axis=1) < -tol).any():
        return "a burden curve or replicate is negative or decreasing"
    s = np.sort(r[~failed], axis=0)                   # the limits are the order statistics of the replicates
    lo, hi = max(1, math.ceil(0.025 * nv)), max(1, math.ceil(0.975 * nv))
    if not (np.array_equal(c.low.to_numpy(), s[lo - 1]) and np.array_equal(c.up.to_numpy(), s[hi - 1])):
        return "the 95% limits are not the order statistics of the replicates"
    return None


def load(prefix, nboot):
    """The curve and the replicates of one task, or the reason they cannot be used."""
    cf, rf = Path(f"{prefix}.curve.csv"), Path(f"{prefix}.reps.f64")
    if not cf.exists() or not rf.exists():
        return None, None, "no result"
    lines = cf.read_text().splitlines()
    if not lines or lines[0].strip() != "time,SumCIs,low,up" or len(lines) < 2 or any(l.count(",") != 3 for l in lines):
        return None, None, "malformed curve file"
    try:
        c = pd.read_csv(cf, dtype=np.float64, index_col=False)
    except Exception as e:
        return None, None, f"malformed curve file ({type(e).__name__})"
    if rf.stat().st_size != 8 * nboot * len(c):
        return None, None, f"replicate file has {rf.stat().st_size} bytes, expected {8 * nboot * len(c)}"
    r = np.fromfile(rf).reshape(nboot, len(c))
    bad = problems(c, r)
    tf = Path(f"{prefix}.time.json")
    if not bad and tf.exists():
        n_success = json.loads(tf.read_text()).get("n_success")
        if n_success is not None and n_success != int(np.isfinite(r).all(axis=1).sum()):
            bad = f"the time log says {n_success} successful replicates, the results hold {int(np.isfinite(r).all(axis=1).sum())}"
    return (None, None, bad) if bad else (c, r, None)


def compare(run, ref, limit=None, allow_prefix=False):
    a_dir, b_dir = runs_root() / run, runs_root() / ref
    ma = json.loads((a_dir / "manifest.json").read_text())
    mb = json.loads((b_dir / "manifest.json").read_text())
    run_tasks = {t["task"]: t for t in ma["tasks"]}
    for m, label in ((ma, "the run"), (mb, "the reference")):
        names = [t["task"] for t in m["tasks"]]
        if len(set(names)) != len(names):
            return pd.DataFrame([{"task": t["task"], "workload": t["workload"], "subjects": t["subjects"], "events": t["events"],
                                  "status": f"duplicate task names in the manifest of {label}"} for t in mb["tasks"][:limit]]), ma, mb
    nboot = min(ma["nboot"], mb["nboot"])
    same_n = ma["nboot"] == mb["nboot"]
    rows = []
    if not same_n and not allow_prefix:
        return pd.DataFrame([{"task": t["task"], "workload": t["workload"], "subjects": t["subjects"], "events": t["events"],
                              "status": f"different number of replicates ({ma['nboot']} and {mb['nboot']})"}
                             for t in mb["tasks"][:limit]]), ma, mb
    for tb in mb["tasks"][:limit]:
        ta = run_tasks.get(tb["task"])
        row = {"task": tb["task"], "workload": tb["workload"], "subjects": tb["subjects"], "events": tb["events"]}
        if ta is None:
            rows.append(dict(row, status="not in the run"))
            continue
        cb, rb, why = load(tb["prefix"], mb["nboot"])
        if why:
            rows.append(dict(row, status=f"reference: {why}"))
            continue
        ca, ra, why = load(ta["prefix"], ma["nboot"])
        if why:
            rows.append(dict(row, status=why))
            continue
        ra, rb = ra[:nboot], rb[:nboot]
        row["time_points"], row["replicates"] = len(cb), nboot
        if len(ca) != len(cb) or not np.array_equal(bits(ca.time), bits(cb.time)):
            rows.append(dict(row, status="time points differ", time_points_run=len(ca)))
            continue
        fa, fb = ~np.isfinite(ra).all(axis=1), ~np.isfinite(rb).all(axis=1)
        ok = ~fa & ~fb
        if ok.sum() < 2:
            rows.append(dict(row, status="fewer than 2 replicates succeeded in both"))
            continue
        scale = max(float(np.max(np.abs(cb.SumCIs))), np.finfo(float).tiny)
        point = float(np.max(np.abs(ca.SumCIs - cb.SumCIs)))
        rep = float(np.max(np.abs(ra[ok] - rb[ok]))) if ok.any() else np.nan
        lim = float(max(np.max(np.abs(ca.low - cb.low)), np.max(np.abs(ca.up - cb.up)))) if same_n else np.nan
        worst = max(point, rep if ok.any() else np.nan, lim if same_n else 0.0)
        row.update(status="compared", point=point, replicate=rep, interval=lim,
                   failed_run=int(fa.sum()), failed_reference=int(fb.sum()), same_failures=bool(np.array_equal(fa, fb)),
                   values_compared=int(ok.sum() * ra.shape[1]), largest_value=scale,
                   relative=worst / scale if np.isfinite(worst) else np.nan)
        rows.append(row)
    return pd.DataFrame(rows), ma, mb


def summarise(d):
    if d.empty:
        return {"tasks": 0, "compared": 0, "time_points_differ": 0, "no_result": 0, "other_problems": 0,
                "values_compared": 0, "point": float("nan"), "replicate": float("nan"), "interval": float("nan"),
                "relative": float("nan"), "failed_reference": 0, "same_failures": False}
    c = d[d.status == "compared"]
    pick = lambda col, f=np.nanmax: float(f(c[col])) if len(c) and c[col].notna().any() else float("nan")
    return {"tasks": len(d), "compared": len(c),
            "time_points_differ": int((d.status == "time points differ").sum()),
            "no_result": int(d.status.isin(["no result", "not in the run"]).sum()),
            "other_problems": int((~d.status.isin(["compared", "time points differ", "no result", "not in the run"])).sum()),
            "values_compared": int(c.values_compared.sum()) if len(c) else 0,
            "point": pick("point"), "replicate": pick("replicate"), "interval": pick("interval"),
            "relative": float(c.relative.max(skipna=False)) if len(c) else float("nan"),
            "failed_reference": int(c.failed_reference.sum()) if len(c) else 0,
            "same_failures": bool(c.same_failures.all()) if len(c) else False}


def passes(s, limit):
    return (s["compared"] == s["tasks"] and s["tasks"] > 0 and s["same_failures"] and bool(s["relative"] <= limit))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run")
    ap.add_argument("reference")
    ap.add_argument("--csv")
    ap.add_argument("--allow-prefix", action="store_true", help="allow different numbers of replicates (see above)")
    ap.add_argument("--fail-above", type=float, help="exit with code 1 unless every task is compared and the "
                    "relative difference is at most this")
    a = ap.parse_args()
    d, ma, mb = compare(a.run, a.reference, allow_prefix=a.allow_prefix)
    s = summarise(d)
    print(f"{a.run} ({ma['arm']}, {ma['estimator']}) against {a.reference} ({mb['arm']}): {s['compared']} of "
          f"{s['tasks']} tasks compared, {s['values_compared']:,} replicate values")
    print(f"  time points differ in {s['time_points_differ']} task(s); no result for {s['no_result']}; "
          f"other problems in {s['other_problems']}")
    print(f"  largest absolute difference: curve {s['point']:.3g}, replicates {s['replicate']:.3g}, "
          f"95% limits {s['interval']:.3g}; largest relative {s['relative']:.3g}")
    print(f"  replicates that failed in the reference: {s['failed_reference']}; same ones failed in the run: "
          f"{s['same_failures']}")
    if a.csv:
        d.to_csv(a.csv, index=False)
    if d.empty:
        print("  the reference has no tasks")
    else:
        with pd.option_context("display.width", 200):
            bad = d[(d.status != "compared") | (d.get("relative", 0) > 1e-9) | (d.get("same_failures") == False)]
            if len(bad):
                print(bad.head(20).to_string(index=False))
    sys.exit(1 if a.fail_above is not None and not passes(s, a.fail_above) else 0)


if __name__ == "__main__":
    main()
