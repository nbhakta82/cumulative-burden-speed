#!/usr/bin/env python3
"""Run one array job of a prepared run: python bench/run_job.py INDEX, from inside the run's folder."""
import json
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from arms import command

ROOT = Path(__file__).resolve().parents[1]


def main():
    index = int(sys.argv[1])
    m = json.loads(Path("manifest.json").read_text())
    k = m["tasks_per_job"]
    tasks = m["tasks"][(index - 1) * k: index * k]
    list_file = Path("lists") / f"job-{index:05d}.tsv"
    list_file.write_text("".join(f"{t['task']}\t{t['input']}\t{t['prefix']}\n" for t in tasks))
    cmd = command(m["arm"], ROOT, list_file, m["nboot"], m["estimator"], m["cores"])
    t0 = time.time()
    code = subprocess.run(cmd).returncode
    print(f"job {index}: {len(tasks)} task(s), arm {m['arm']}, {time.time() - t0:.2f} s, exit code {code}")
    sys.exit(code)


if __name__ == "__main__":
    main()
