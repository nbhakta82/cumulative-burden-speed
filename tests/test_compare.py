#!/usr/bin/env python3
"""Tests of bench/compare.py: it must pass a good run and fail each kind of bad one.

    python tests/test_compare.py

Builds small fake runs in a temporary folder (no real data), then checks the exit code of
`compare.py RUN REF --fail-above 1e-9` for each. The bad runs include the false passes that an independent
verification found in the first two versions of the comparator. "same fault in the reference" cases have the
reference damaged in the same way, so that equality alone cannot be what fails them.
"""
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent / "bench"
G, B = 5, 6                                   # time points, replicates


def make_run(root, name, tasks=("t1", "t2"), nboot=B, mutate=None, post=None):
    d = Path(root) / name
    (d / "out").mkdir(parents=True)
    rng = np.random.default_rng(1)
    manifest = {"run": name, "arm": "x", "estimator": "baseline", "nboot": nboot, "tasks": []}
    for t in tasks:
        prefix = str(d / "out" / t)
        grid = np.arange(1.0, G + 1)
        curve = 1 + np.cumsum(rng.random(G) * 0.1)
        reps = np.sort(curve + rng.normal(0, 0.01, (nboot, 1)), axis=0)
        low, up = reps[0].copy(), reps[-1].copy()
        parts = dict(time=grid, SumCIs=curve, low=low, up=up, reps=reps)
        if mutate and t == tasks[0]:
            mutate(parts)
        with open(prefix + ".curve.csv", "w") as f:
            f.write("time,SumCIs,low,up\n")
            for i in range(G):
                f.write(",".join(repr(float(parts[k][i])) for k in ("time", "SumCIs", "low", "up")) + "\n")
        np.ascontiguousarray(parts["reps"], dtype=np.float64).tofile(prefix + ".reps.f64")
        if post and t == tasks[0]:
            post(prefix)
        n_ok = int(np.isfinite(parts["reps"]).all(axis=1).sum())
        Path(prefix + ".time.json").write_text(json.dumps({"n_success": n_ok}))
        if post and t == tasks[0] and post.__name__ == "lie_about_successes":
            Path(prefix + ".time.json").write_text(json.dumps({"n_success": n_ok + 1}))
        manifest["tasks"].append({"task": t, "workload": "w", "prefix": prefix, "subjects": 10, "events": 5})
    (d / "manifest.json").write_text(json.dumps(manifest))


def exit_code(root, run, ref):
    env = dict(os.environ, CB_RUNS=str(root))
    r = subprocess.run([sys.executable, str(BENCH / "compare.py"), run, ref, "--fail-above", "1e-9"],
                       env=env, capture_output=True, text=True)
    # a crash of the tool also exits with 1: it must not count as a correct rejection
    return 99 if "Traceback" in r.stderr else r.returncode


def add_to(column, amount):
    return lambda p: p[column].__iadd__(amount)


def set_item(column, index, value):
    return lambda p: p[column].__setitem__(index, value)


def append_byte(prefix):
    with open(prefix + ".reps.f64", "ab") as f:
        f.write(b"\0")


def five_columns(prefix):
    lines = Path(prefix + ".curve.csv").read_text().splitlines()
    Path(prefix + ".curve.csv").write_text("\n".join(l + ",0" for l in lines) + "\n")


def swap_limits(p):
    p["low"], p["up"] = p["up"].copy(), p["low"].copy()


def lie_about_successes(prefix):
    pass                                      # make_run writes a time log with one success too many


def decreasing(p):
    p["SumCIs"] = p["SumCIs"][::-1].copy()
    p["low"], p["up"] = p["low"][::-1].copy(), p["up"][::-1].copy()
    p["reps"] = p["reps"][:, ::-1].copy()


def negative(p):
    for k in ("SumCIs", "low", "up", "reps"):
        p[k] -= 5.0


def descending(p):
    p["time"] = p["time"][::-1].copy()


# name: (mutate the run, post-process the run's files, give the reference the same fault, expected exit code)
CASES = {
    "identical": (None, None, False, 0),
    "rounding-size difference": (add_to("SumCIs", 1e-13), None, False, 0),
    "curve differs by 1e-3": (add_to("SumCIs", 1e-3), None, False, 1),
    "limit differs by 0.1 (curve and replicates the same)": (add_to("up", 0.1), None, False, 1),
    "one replicate differs": (lambda p: p["reps"].__setitem__((2, 3), p["reps"][2, 3] + 0.01), None, False, 1),
    "curve not finite": (set_item("SumCIs", 1, np.inf), None, False, 1),
    "curve not finite, same fault in the reference": (set_item("SumCIs", 1, np.inf), None, True, 1),
    "limit not a number": (set_item("low", 0, np.nan), None, False, 1),
    "limits are not the percentiles of the replicates, same fault in the reference": (add_to("up", 0.1), None, True, 1),
    "time grid differs in the last bit": (set_item("time", 2, np.nextafter(3.0, 4.0)), None, False, 1),
    "signed zero in the time grid": (set_item("time", 0, -0.0), None, False, 1),
    "time point infinite, same fault in the reference": (set_item("time", 4, np.inf), None, True, 1),
    "time points descending, same fault in the reference": (descending, None, True, 1),
    "a replicate is only partly NaN": (lambda p: p["reps"].__setitem__((1, 2), np.nan), None, False, 1),
    "a replicate is only partly NaN, same fault in the reference": (lambda p: p["reps"].__setitem__((1, 2), np.nan), None, True, 1),
    "a failed replicate is all Inf, same fault in the reference": (lambda p: p["reps"].__setitem__(1, np.inf), None, True, 1),
    "a replicate failed in the run only": (lambda p: p["reps"].__setitem__(1, np.nan), None, False, 1),
    "no replicate succeeded, same fault in the reference": (lambda p: p["reps"].__setitem__(slice(None), np.nan), None, True, 1),
    "lower limit above upper limit, same fault in the reference": (swap_limits, None, True, 1),
    "a trailing byte in the replicate file, same fault in the reference": (None, append_byte, True, 1),
    "a fifth column in the curve file, same fault in the reference": (None, five_columns, True, 1),
    "time log claims one more success than the results hold": (None, lie_about_successes, False, 1),
    "burden decreasing in time, same fault in the reference": (decreasing, None, True, 1),
    "burden negative, same fault in the reference": (negative, None, True, 1),
    "duplicate task names in both manifests": ("duplicate", None, False, 1),
    "task missing from the run": ("missing", None, False, 1),
    "fewer replicates in the run (no --allow-prefix)": ("fewer", None, False, 1),
    "the reference has no tasks": ("empty", None, False, 1),
}


def main():
    failures = 0
    with tempfile.TemporaryDirectory() as root:
        make_run(root, "ref")
        make_run(root, "ref_zero", mutate=lambda p: p["time"].__setitem__(0, 0.0))
        for k, (label, (mut, post, same_fault, want)) in enumerate(CASES.items()):
            name, ref = f"run{k}", "ref"
            if mut == "missing":
                make_run(root, name, tasks=("t1",))
            elif mut == "duplicate":
                make_run(root, name, tasks=("t1", "t1"))
                make_run(root, "ref_dup", tasks=("t1", "t1"))
                ref = "ref_dup"
            elif mut == "fewer":
                make_run(root, name, nboot=B - 2)
            elif mut == "empty":
                make_run(root, name)
                make_run(root, "ref_empty", tasks=())
                ref = "ref_empty"
            else:
                make_run(root, name, mutate=mut, post=post)
                if same_fault:
                    ref = f"ref{k}"
                    make_run(root, ref, mutate=mut, post=post)
                elif label.startswith("signed zero"):
                    ref = "ref_zero"
            got = exit_code(root, name, ref)
            print(f"{'ok  ' if got == want else 'FAIL'}  {label}: exit code {got}, wanted {want}")
            failures += got != want
    print(f"{len(CASES) - failures} of {len(CASES)} as expected")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
