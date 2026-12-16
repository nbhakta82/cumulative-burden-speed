#!/usr/bin/env python3
"""Prepare a run: one arm on one or more workloads, as an LSF array job.

    python bench/make_jobs.py RUN --arm ARM --workload NAME [NAME ...] --nboot N
                              [--estimator baseline|aj] [--tasks-per-job K] [--cores C] [--first-tasks M]
                              [--hours H] [--memory-mb M] [--queue NAME]

Writes $CB_RUNS/RUN/: manifest.json (the arm, the settings and every task), jobs.lsf (the array job) and the
folders out/, logs/ and lists/. Then, from that folder:

    on this computer   python "$CB_ROOT/bench/mock_hpc.py" bsub jobs.lsf --slots 4
    on the cluster     bsub < jobs.lsf

Job i runs tasks (i-1)K+1 .. iK in one process (bench/run_job.py).
"""
import argparse
import csv
import json
import math
import os
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from arms import ARMS

ROOT = Path(__file__).resolve().parents[1]

SCRIPT = """#!/bin/bash
#BSUB -J {run}[1-{jobs}]
#BSUB -n {cores}
#BSUB -R "span[hosts=1] rusage[mem={memory}]"
#BSUB -W {hours}:00
#BSUB -o logs/%J_%I.out
#BSUB -e logs/%J_%I.err
{queue}source "{root}/bench/env.sh"
export OMP_NUM_THREADS={cores} NUMBA_NUM_THREADS={cores}
cd "${{LS_SUBCWD:-$PWD}}"
python "$CB_ROOT/bench/run_job.py" "$LSB_JOBINDEX"
"""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run")
    ap.add_argument("--arm", required=True, choices=list(ARMS))
    ap.add_argument("--workload", nargs="+", required=True)
    ap.add_argument("--nboot", type=int, required=True)
    ap.add_argument("--estimator", default="baseline", choices=["baseline", "aj"])
    ap.add_argument("--tasks-per-job", type=int, default=1)
    ap.add_argument("--cores", type=int, default=1)
    ap.add_argument("--first-tasks", type=int, help="only the first M tasks of each workload")
    ap.add_argument("--hours", type=int, default=4)
    ap.add_argument("--memory-mb", type=int, default=2000)
    ap.add_argument("--queue")
    a = ap.parse_args()

    run_dir = Path(os.environ.get("CB_RUNS", Path.home() / "cb-optimization-local" / "runs")) / a.run
    if run_dir.exists():
        shutil.rmtree(run_dir)
    for sub in ("out", "logs", "lists"):
        (run_dir / sub).mkdir(parents=True)
    tasks = []
    for name in a.workload:
        folder = ROOT / "data" / "workloads" / name
        with open(folder / "tasks.csv", newline="") as f:
            rows = list(csv.DictReader(f))
        for r in rows[: a.first_tasks]:
            tasks.append({"task": r["task"], "workload": name, "input": str(folder / r["input"]),
                          "prefix": str(run_dir / "out" / r["task"]), "subjects": int(r["subjects"]),
                          "rows": int(r["rows"]), "events": int(r["events"])})
    jobs = math.ceil(len(tasks) / a.tasks_per_job)
    manifest = {"run": a.run, "arm": a.arm, "estimator": a.estimator, "nboot": a.nboot, "cores": a.cores,
                "tasks_per_job": a.tasks_per_job, "jobs": jobs, "workloads": a.workload, "tasks": tasks}
    (run_dir / "manifest.json").write_text(json.dumps(manifest, indent=1))
    (run_dir / "jobs.lsf").write_text(SCRIPT.format(
        run=a.run, jobs=jobs, cores=a.cores, memory=a.memory_mb, hours=a.hours, root=ROOT,
        queue=f"#BSUB -q {a.queue}\n" if a.queue else ""))
    print(f"{run_dir}: {len(tasks)} tasks in {jobs} jobs, arm {a.arm}, {a.nboot} replicates")


if __name__ == "__main__":
    main()
