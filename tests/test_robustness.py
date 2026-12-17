#!/usr/bin/env python3
"""Run every arm on the robustness inputs (data/workloads/robust) and check one safety property:

    an arm never returns a result that is not finite, and never silently differs from the R base case.

    python tests/test_robustness.py [--nboot 20] [--arms r_direct rust ...] [--write results/robustness-table.md]

For each input and arm the outcome is one of
    matches        same grid, and curve, replicates and limits within 1e-9 (relative) of the base case
    differs        a result that differs from the base case. Acceptable only if the arm flagged near-tied times
                   (near_ties > 0 in its time log: the base case treats such times as equal, the arm does not)
    errors         the arm stopped with an error message (the safe way to refuse an input)
    malformed      the arm wrote a result that fails the checks of bench/compare.py (a value that is not finite, a
                   failed replicate that is not a whole row of NaN, fewer than 2 successful replicates, ...), or
                   exited with code 0 without writing its results. Always a failure
    crash          the program panicked instead of refusing the input with a message. Always a failure
    no reference   the base case itself stopped, so there is nothing to compare with; the arm's result is listed
The exit code is 1 if any arm "differs" without a flag, is "malformed" or "crash"es. This tests behaviour on the
inputs in data/workloads/robust only: it is a regression test, not a proof for other inputs.
"""
import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "bench"))
from arms import ARMS, BASE, command
from compare import bits, problems


def run_arm(arm, name, source, nboot, estimator, workdir):
    prefix = workdir / f"{arm}_{name}"
    lst = workdir / f"{arm}_{name}.tsv"
    lst.write_text(f"{name}\t{source}\t{prefix}\n")
    r = subprocess.run(command(arm, ROOT, lst, nboot, estimator), capture_output=True, text=True, timeout=600)
    curve, reps, log = Path(f"{prefix}.curve.csv"), Path(f"{prefix}.reps.f64"), Path(f"{prefix}.time.json")
    out = {"exit": r.returncode, "error": (r.stderr.strip().splitlines() or [""])[-1][:90],
           "crash": "panicked" in r.stderr}
    if r.returncode == 0:
        if not (curve.exists() and reps.exists() and log.exists()):
            out["exit"], out["error"] = 0, "exit code 0 but no result files"
            return out
        c = pd.read_csv(curve, dtype=np.float64, index_col=False)
        raw = np.fromfile(reps)
        if raw.nbytes != 8 * nboot * len(c):
            out["problem"] = f"replicate file has {raw.size} numbers, expected {nboot} x {len(c)}"
            return out
        out.update(curve=c, reps=raw.reshape(nboot, len(c)))
        out["problem"] = problems(c, out["reps"])
        out["near_ties"] = json.loads(log.read_text()).get("near_ties")
    return out


def classify(arm_out, base_out):
    if arm_out.get("crash"):
        return "crash", arm_out["error"]
    if arm_out["exit"] != 0:
        return "errors", arm_out["error"]
    if arm_out.get("problem"):
        return "malformed", arm_out["problem"]
    if "curve" not in arm_out:
        return "malformed", arm_out["error"]
    c, r = arm_out["curve"], arm_out["reps"]
    if base_out is None or "curve" not in base_out or base_out.get("problem"):
        return "no reference", f"grid {len(c)}, burden at end {c.SumCIs.iloc[-1]:.4g}"
    bc, br = base_out["curve"], base_out["reps"]
    if len(c) != len(bc) or not np.array_equal(bits(c.time), bits(bc.time)):
        return "differs", "time points differ"
    fa, fb = ~np.isfinite(r).all(axis=1), ~np.isfinite(br).all(axis=1)
    if not np.array_equal(fa, fb):
        return "differs", f"{fa.sum()} replicates failed, base case {fb.sum()}"
    ok = ~fa
    diff = max(np.abs(c.SumCIs - bc.SumCIs).max(), np.abs(r[ok] - br[ok]).max() if ok.any() else 0.0,
               np.abs(c.low - bc.low).max(), np.abs(c.up - bc.up).max())
    scale = max(np.abs(bc.SumCIs).max(), 1e-300)
    if diff / scale <= 1e-9:
        return "matches", f"{diff:.1e}"
    return "differs", f"{diff:.2g} ({100 * diff / scale:.2f}% of the largest value)"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nboot", type=int, default=100)  # enough for rare failures (one input fails in replicate 48)
    ap.add_argument("--estimator", default="baseline")
    ap.add_argument("--arms", nargs="+", default=[a for a in ARMS if a not in (BASE, "r_survfit")])
    ap.add_argument("--write")
    a = ap.parse_args()
    tasks = pd.read_csv(ROOT / "data/workloads/robust/tasks.csv")
    rows, bad = [], []
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for _, t in tasks.iterrows():
            source = ROOT / "data/workloads/robust" / t.input
            base = run_arm(BASE, t.task, source, a.nboot, "baseline", work)
            if base["exit"] != 0:
                base_text = "stops: " + base["error"]
            elif base.get("problem") or "reps" not in base:
                base_text = "unusable: " + str(base.get("problem") or base["error"])
            else:
                lost = int((~np.isfinite(base["reps"]).all(axis=1)).sum())
                base_text = f"{lost} of {a.nboot} replicates fail" if lost else "ok"
            row = {"input": t.task, "what": t.label, "base case": base_text[:60]}
            for arm in a.arms:
                out = run_arm(arm, t.task, source, a.nboot, a.estimator, work)
                kind, note = classify(out, base)
                flagged = bool(out.get("near_ties"))
                row[arm] = kind + (" (flagged)" if kind == "differs" and flagged else "")
                if kind in ("crash", "malformed") or (kind == "differs" and not flagged):
                    bad.append(f"{t.task}: {arm}: {kind} ({note})")
            rows.append(row)
    d = pd.DataFrame(rows)
    text = ("| " + " | ".join(d.columns) + " |\n|" + "|".join("---" for _ in d.columns) + "|\n"
            + "\n".join("| " + " | ".join(str(v) for v in r) + " |" for r in d.itertuples(index=False)) + "\n")
    print(text)
    if a.write:
        Path(a.write).write_text(text)
    print("violations:", "none" if not bad else "")
    for b in bad:
        print("  ", b)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
