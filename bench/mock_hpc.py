#!/usr/bin/env python3
"""A stand-in for an LSF cluster on one computer, to test array jobs before they go to a real one.

    python bench/mock_hpc.py bsub JOBSCRIPT [--slots N]

Reads the #BSUB lines of the job script as LSF does (-J name[1-N], -n cores, -o, -e), then runs the script
once per array index with the variables a job sees on the cluster (LSB_JOBID, LSB_JOBINDEX, LSB_JOBNAME,
LS_SUBCWD, LSB_DJOB_NUMPROC). At most slots/cores jobs run at the same time; the others wait, as in a queue.
The same script is submitted on the cluster with "bsub < JOBSCRIPT" from the same folder.

Written into the folder of the job script:
  the -o and -e files, each ended with a summary like the one LSF writes (CPU time, max memory, run time)
  acct.csv   one row per job: when it was submitted, started and ended, seconds waiting, seconds on the
             clock, CPU seconds, most memory held (MB), exit code, cores per job, slots

Not imitated: memory and time limits (read, not enforced), several hosts, priorities.
"""
import argparse
import csv
import datetime
import os
import re
import shlex
import subprocess
import sys
import time
from pathlib import Path


def read_directives(script):
    d = {"name": script.stem, "first": 1, "last": 1, "cores": 1, "out": None, "err": None}
    for line in script.read_text().splitlines():
        if not line.startswith("#BSUB"):
            continue
        words = shlex.split(line[5:])
        for flag, value in zip(words[::2], words[1::2]):
            if flag == "-J":
                m = re.fullmatch(r"(.+?)(?:\[(\d+)-(\d+)\])?", value)
                d["name"] = m.group(1)
                if m.group(2):
                    d["first"], d["last"] = int(m.group(2)), int(m.group(3))
            elif flag == "-n":
                d["cores"] = int(value)
            elif flag == "-o":
                d["out"] = value
            elif flag == "-e":
                d["err"] = value
    return d


def stamp(t):
    return datetime.datetime.fromtimestamp(t).astimezone().isoformat(timespec="milliseconds")


def bsub(script, slots):
    script = Path(script).resolve()
    cwd = script.parent
    d = read_directives(script)
    at_once = max(1, slots // d["cores"])
    job_id = int(time.time())
    indices = list(range(d["first"], d["last"] + 1))
    print(f"Job <{job_id}> is submitted: {d['name']}[{d['first']}-{d['last']}], {d['cores']} core(s) each, "
          f"{at_once} at a time on {slots} slots")
    rss_unit = 1 / 1048576 if sys.platform == "darwin" else 1 / 1024          # bytes on macOS, kB on Linux
    submitted = time.time()
    running, rows, waiting = {}, [], list(indices)

    def path_for(pattern, index):
        p = cwd / pattern.replace("%J", str(job_id)).replace("%I", str(index))
        p.parent.mkdir(parents=True, exist_ok=True)
        return p

    def start(index):
        env = dict(os.environ, LSB_JOBID=str(job_id), LSB_JOBINDEX=str(index), LSB_JOBNAME=d["name"],
                   LS_SUBCWD=str(cwd), LSB_DJOB_NUMPROC=str(d["cores"]))
        out = path_for(d["out"] or f"{d['name']}_%J_%I.out", index)
        err = path_for(d["err"], index) if d["err"] else None
        fo = open(out, "w")
        fe = open(err, "w") if err else subprocess.STDOUT
        proc = subprocess.Popen(["/bin/bash", str(script)], cwd=cwd, env=env, stdout=fo, stderr=fe)
        running[proc.pid] = (index, time.time(), proc, out, fo, fe)

    while waiting or running:
        while waiting and len(running) < at_once:
            start(waiting.pop(0))
        pid, status, usage = os.wait4(-1, 0)
        if pid not in running:
            continue
        index, started, proc, out, fo, fe = running.pop(pid)
        ended = time.time()
        proc.returncode = os.waitstatus_to_exitcode(status)
        fo.close()
        if hasattr(fe, "close"):
            fe.close()
        cpu = usage.ru_utime + usage.ru_stime
        mem = usage.ru_maxrss * rss_unit
        with open(out, "a") as f:
            f.write(f"\n------------------------------------------------------------\n"
                    f"Job <{job_id}[{index}]> {'Successfully completed.' if proc.returncode == 0 else f'Exited with exit code {proc.returncode}.'}\n\n"
                    f"Resource usage summary:\n\n"
                    f"    CPU time :               {cpu:.2f} sec.\n"
                    f"    Max Memory :             {mem:.0f} MB\n"
                    f"    Run time :               {ended - started:.2f} sec.\n")
        rows.append({"job_id": job_id, "index": index, "submitted": stamp(submitted), "started": stamp(started),
                     "ended": stamp(ended), "wait_s": round(started - submitted, 3),
                     "wall_s": round(ended - started, 3), "cpu_user_s": round(usage.ru_utime, 3),
                     "cpu_sys_s": round(usage.ru_stime, 3), "max_rss_mb": round(mem, 1),
                     "exit_code": proc.returncode, "cores": d["cores"], "slots": slots})
    rows.sort(key=lambda r: r["index"])
    with open(cwd / "acct.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    failed = [r["index"] for r in rows if r["exit_code"] != 0]
    total = time.time() - submitted
    print(f"Job <{job_id}> done: {len(rows)} jobs in {total:.1f} s on the clock, "
          f"{sum(r['cpu_user_s'] + r['cpu_sys_s'] for r in rows):.1f} CPU s, "
          f"most memory {max(r['max_rss_mb'] for r in rows):.0f} MB, failed: {failed or 'none'}")
    return 1 if failed else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("action", choices=["bsub"])
    ap.add_argument("script")
    ap.add_argument("--slots", type=int, default=os.cpu_count())
    a = ap.parse_args()
    sys.exit(bsub(a.script, a.slots))


if __name__ == "__main__":
    main()
