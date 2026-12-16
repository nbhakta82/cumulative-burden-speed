#!/usr/bin/env python3
"""Run one or more cumulative burden tasks in Python and write the results and a time log.

    python python/run_task.py --kernel numpy|numba --list FILE --nboot N [--estimator baseline|aj]

FILE has one task per line: name <tab> input csv (id,time,cause,tstart) <tab> output prefix.
Output per task as r/run_task.R: PREFIX.curve.csv, PREFIX.reps.f64, PREFIX.time.json.
"""
import argparse
import csv
import json
import sys
import time
from pathlib import Path

t_start = time.perf_counter()
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np

from cbkernel import api


def read_input(path):
    with open(path, newline="") as f:
        rows = [r for r in list(csv.reader(f))[1:] if r]                   # blank lines are skipped
    for i, r in enumerate(rows):
        if len(r) != 4:
            raise ValueError(f"{path}: row {i + 2} has {len(r)} fields, expected 4 (id,time,cause,tstart)")
    ids = np.array([r[0] for r in rows])
    return ids, np.array([float(r[1]) for r in rows]), np.array([int(r[2]) for r in rows]), \
        np.array([float(r[3]) for r in rows])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--kernel", default="numpy", choices=["numpy", "numba"])
    ap.add_argument("--list", required=True)
    ap.add_argument("--nboot", type=int, default=1000)
    ap.add_argument("--estimator", default="baseline", choices=["baseline", "aj"])
    a = ap.parse_args()
    api.warm_up(a.kernel)
    t_load = time.perf_counter() - t_start
    for j, line in enumerate(Path(a.list).read_text().splitlines()):
        task, source, prefix = line.split("\t")
        cpu0 = time.process_time()
        t0 = time.perf_counter()
        ids, times, cause, tstart = read_input(source)
        t_read = time.perf_counter() - t0
        t0 = time.perf_counter()
        r = api.cumulative_burden(ids, times, cause, tstart, a.nboot, a.estimator, a.kernel)
        t_all = time.perf_counter() - t0
        t0 = time.perf_counter()
        with open(f"{prefix}.curve.csv", "w") as f:
            f.write("time,SumCIs,low,up\n")
            f.writelines(f"{t!r},{p!r},{lo!r},{hi!r}\n" for t, p, lo, hi in
                         zip(r["time"].tolist(), r["point"].tolist(), r["low"].tolist(), r["up"].tolist()))
        r["reps"].tofile(f"{prefix}.reps.f64")
        t_write = time.perf_counter() - t0
        log = {"arm": f"python_{a.kernel}", "task": task, "estimator": a.estimator, "nboot": a.nboot,
               "subjects": r["subjects"], "rows": len(ids), "grid": len(r["time"]), "n_success": r["n_success"],
               "near_ties": r["near_ties"],
               "load": t_load if j == 0 else 0.0, "read": t_read, "stages": dict(r["stages"], all=t_all),
               "write": t_write, "cpu": time.process_time() - cpu0}
        Path(f"{prefix}.time.json").write_text(json.dumps(log))


if __name__ == "__main__":
    main()
