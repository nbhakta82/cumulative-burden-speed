#!/usr/bin/env python3
"""Write acct.csv for a run that was submitted to LSF, from the job output files.

    python bench/hpc/collect_acct.py RUN

LSF puts a summary at the end of every job's output file (logs/JOBID_INDEX.out): when the job was submitted, started
and ended, its CPU time and the most memory it held. This script reads those into the same acct.csv that
bench/mock_hpc.py writes for the stand-in scheduler, so that compare.py, report.py and the time logs treat a run on the
cluster like any other. Seconds on the clock come from the run itself (the line "job N: ... X s" that
bench/run_job.py prints) where present, because LSF's own run time has a resolution of one second.
Limits: LSF reports CPU time as one number (user + system), so cpu_sys_s is 0.
"""
import csv
import datetime
import json
import os
import re
import sys
from pathlib import Path


def when(text):
    return datetime.datetime.strptime(text.strip().rstrip("."), "%a %b %d %H:%M:%S %Y")


def seconds(block, name):
    m = re.search(rf"{name}\s*:\s*([\d.]+)\s*sec", block)
    return float(m.group(1)) if m else float("nan")


def memory_mb(block):
    m = re.search(r"Max Memory\s*:\s*([\d.]+)\s*(KB|MB|GB|TB)", block)
    if not m:
        return float("nan")
    return float(m.group(1)) * {"KB": 1 / 1024, "MB": 1, "GB": 1024, "TB": 1024 * 1024}[m.group(2)]


def main():
    run = sys.argv[1]
    root = Path(os.environ.get("CB_RUNS", Path.home() / "cb-optimization-local" / "runs")) / run
    manifest = json.loads((root / "manifest.json").read_text())
    rows = []
    for f in sorted((root / "logs").glob("*_*.out")):
        job_id, index = f.stem.split("_")
        text = f.read_text(errors="replace")
        sub = re.search(r"was submitted from host <[^>]*> by user <[^>]*>(?: in cluster <[^>]*>)? at ([^\n]+)", text)
        started = re.search(r"Started at ([^\n]+)", text)
        ended = re.search(r"Terminated at ([^\n]+)", text)
        if not (sub and started and ended):
            continue
        sub, started, ended = when(sub.group(1)), when(started.group(1)), when(ended.group(1))
        exit_code = 0 if "Successfully completed." in text else int(
            (re.search(r"Exited with exit code (\d+)", text) or re.search(r"(\d+)", "1")).group(1))
        own = re.search(rf"^job {index}: .*?, ([\d.]+) s, exit code (\d+)", text, re.M)
        wall = float(own.group(1)) if own else (ended - started).total_seconds()
        rows.append({"job_id": job_id, "index": int(index),
                     "submitted": sub.astimezone().isoformat(timespec="milliseconds"),
                     "started": started.astimezone().isoformat(timespec="milliseconds"),
                     "ended": ended.astimezone().isoformat(timespec="milliseconds"),
                     "wait_s": (started - sub).total_seconds(), "wall_s": round(wall, 3),
                     "cpu_user_s": seconds(text, "CPU time"), "cpu_sys_s": 0.0,
                     "max_rss_mb": round(memory_mb(text), 1), "exit_code": int(own.group(2)) if own else exit_code,
                     "cores": manifest["cores"], "slots": ""})
    if not rows:
        sys.exit(f"no finished jobs found in {root / 'logs'}")
    rows.sort(key=lambda r: r["index"])
    with open(root / "acct.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    failed = [r["index"] for r in rows if r["exit_code"] != 0]
    print(f"{run}: {len(rows)} of {manifest['jobs']} jobs, failed: {failed or 'none'}, "
          f"wait up to {max(r['wait_s'] for r in rows):.0f} s, CPU {sum(r['cpu_user_s'] for r in rows):.1f} s")


if __name__ == "__main__":
    main()
