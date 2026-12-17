#!/usr/bin/env python3
"""Build the efficiency report, the reproducibility report and the time logs from the runs that exist.

    python bench/report.py

Reads the runs in $CB_RUNS by name:
    full_ARM        every task of dummy, sjlife and hl, one task per array job (the main comparison)
    packed_ARM      the same tasks in one job (one process for everything)
    aj_ARM          the same tasks with estimator = "aj"
    edge_ARM        the edge cases
    scale_ARM_sN    a fixed set of tasks on N slots
Writes into results/: efficiency-report.md, reproducibility-report.md, time_logs/*.csv, reproducibility/*.csv.
"""
import datetime
import json
import os
import platform
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from arms import ARMS, BASE
from compare import compare, runs_root, summarise

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
FAST = [a for a in ARMS if a not in (BASE, "r_survfit")]
WORKLOADS = {"dummy": "Dummy data", "sjlife": "SJLIFE (2017 cohort files)", "hl": "Hodgkin lymphoma (2016 cohort files)",
             "edge": "Edge cases"}


def load_run(name):
    d = runs_root() / name
    if not (d / "manifest.json").exists():
        return None
    m = json.loads((d / "manifest.json").read_text())
    logs = []
    for t in m["tasks"]:
        f = Path(f"{t['prefix']}.time.json")
        if f.exists():
            j = json.loads(f.read_text())
            st = j.pop("stages")
            j.update({f"stage_{k}": v for k, v in st.items()})
            j["workload"] = t["workload"]
            j["events"] = t["events"]
            logs.append(j)
    tasks = pd.DataFrame(logs)
    if len(tasks):
        parts = [c for c in ("stage_point", "stage_draws", "stage_bootstrap", "stage_kernel", "stage_interval") if c in tasks]
        tasks["analysis"] = tasks[parts].fillna(0.0).sum(axis=1)
        if m["arm"] in ("r_baseline", "r_survfit"):
            # MCC_boot_fast() computes the full-data curve itself, inside the replicates stage; the separate
            # "point" stage of the log repeats that work and is not counted
            tasks["analysis"] = tasks.stage_bootstrap
        tasks["startup"] = tasks.load + (tasks.stage_prepare if "stage_prepare" in tasks else 0.0)
    acct = pd.read_csv(d / "acct.csv") if (d / "acct.csv").exists() else None
    return {"name": name, "manifest": m, "tasks": tasks, "acct": acct}


def wall(acct):
    s = pd.to_datetime(acct.submitted).min()
    return (pd.to_datetime(acct.ended).max() - s).total_seconds()


def at_once(acct):
    """The most jobs that ran at the same time, from the start and end times in the scheduler's record."""
    marks = sorted([(t, 1) for t in pd.to_datetime(acct.started)] + [(t, -1) for t in pd.to_datetime(acct.ended)],
                   key=lambda m: (m[0], m[1]))
    most = now = 0
    for _, step in marks:
        now += step
        most = max(most, now)
    return most


def secs(x):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "n/a"
    if x >= 3600:
        return f"{x / 3600:.2f} h"
    if x >= 100:
        return f"{x:,.0f} s"
    if x >= 10:
        return f"{x:.1f} s"
    if x >= 1:
        return f"{x:.2f} s"
    return f"{x * 1000:.0f} ms" if x >= 0.01 else f"{x * 1000:.2f} ms"


def times(x):
    return "n/a" if not np.isfinite(x) else f"{x:,.0f}×" if x >= 10 else f"{x:.1f}×"


def sci(x):
    return "n/a" if x is None or not np.isfinite(x) else "0" if x == 0 else f"{x:.1e}"


def table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out) + "\n"


def tool(cmd):
    try:
        return subprocess.run(cmd, capture_output=True, text=True, timeout=60).stdout.strip()
    except Exception:
        return "not found"


def environment():
    r = tool(["Rscript", "-e", 'cat(R.version.string, "; mstate", as.character(packageVersion("mstate")), '
              '"; survival", as.character(packageVersion("survival")), "; cmprsk", '
              'as.character(packageVersion("cmprsk")), "; reticulate", as.character(packageVersion("reticulate")))'])
    py = tool(["python", "-c", "import sys, numpy, numba; print('Python', sys.version.split()[0], '; NumPy', "
               "numpy.__version__, '; Numba', numba.__version__)"])
    cpu = tool(["sysctl", "-n", "machdep.cpu.brand_string"]) if sys.platform == "darwin" else platform.processor()
    mem = tool(["sysctl", "-n", "hw.memsize"])
    cores = (tool(["sysctl", "-n", "hw.perflevel0.physicalcpu"]), tool(["sysctl", "-n", "hw.perflevel1.physicalcpu"]))
    lines = [f"Computer: {cpu}, {os.cpu_count()} cores"
             + (f" ({cores[0]} performance, {cores[1]} efficiency)" if cores[0].isdigit() else "")
             + (f", {int(mem) / 2**30:.0f} GB memory" if mem.isdigit() else "") + f", {platform.system()} {platform.release()}",
             r, py, tool(["rustc", "--version"])]
    return lines


def write_logs(runs):
    out = RESULTS / "time_logs"
    out.mkdir(parents=True, exist_ok=True)
    for r in runs.values():
        if r is None:
            continue
        if r["acct"] is not None:
            a = r["acct"].copy()
            k = r["manifest"]["tasks_per_job"]
            names = [t["task"] for t in r["manifest"]["tasks"]]
            a.insert(2, "tasks", [" ".join(names[(i - 1) * k: i * k]) if k == 1 else f"{len(names[(i - 1) * k: i * k])} tasks"
                                  for i in a["index"]])
            a.to_csv(out / f"jobs_{r['name']}.csv", index=False)
        if len(r["tasks"]):
            r["tasks"].to_csv(out / f"tasks_{r['name']}.csv", index=False)


def efficiency(runs, env):
    base = runs.get(f"full_{BASE}")
    L = ["# Cumulative burden: computational efficiency report\n",
         f"Made by `bench/report.py` on {datetime.date.today().isoformat()} from the time logs in `results/time_logs/`.\n",
         "## What was run\n", "\n".join(f"- {e}" for e in env) + "\n"]
    if base is not None and len(base["tasks"]):
        m = base["manifest"]
        rows = []
        for w in m["workloads"]:
            t = [x for x in m["tasks"] if x["workload"] == w]
            rows.append([WORKLOADS.get(w, w), len(t), f"{t[0]['subjects']:,}", f"{min(x['events'] for x in t):,} to {max(x['events'] for x in t):,}",
                         f"{m['nboot']:,}"])
        L += ["One task is one data set in the shape `MCC()` takes (one condition, one imputation, one grade range): "
              "the curve, the bootstrap replicates and the 95% limits.\n",
              table(["Workload", "Tasks", "Subjects per task", "Events per task", "Bootstrap replicates"], rows),
              "All arms ran the same tasks through the mock scheduler (`bench/mock_hpc.py`), which runs an LSF array "
              "job script on this computer and records, for every job, the time on the clock, the CPU time and the "
              "most memory held.\n"]

    # 1. the main comparison
    L.append("## 1. Every task, one task per array job\n")
    rows, cpu_base, ana_base, slots = [], None, None, "several"
    if base is not None and base["acct"] is not None:
        slots = at_once(base["acct"])
        cpu_base = (base["acct"].cpu_user_s + base["acct"].cpu_sys_s).sum()
        ana_base = base["tasks"].analysis.sum()
        setup_base = (base["tasks"].analysis + base["tasks"].startup).sum()
    for arm in [BASE] + FAST:
        r = runs.get(f"full_{arm}")
        if r is None or r["acct"] is None:
            continue
        a, t = r["acct"], r["tasks"]
        cpu = (a.cpu_user_s + a.cpu_sys_s).sum()
        ana = t.analysis.sum()
        setup = (t.analysis + t.startup).sum()
        rows.append([ARMS[arm][0], len(a), secs(wall(a)), secs(cpu), times(cpu_base / cpu) if cpu_base else "n/a",
                     secs(ana), times(ana_base / ana) if ana_base else "n/a",
                     secs(setup), times(setup_base / setup) if ana_base else "n/a", f"{a.max_rss_mb.max():,.0f} MB",
                     int((a.exit_code != 0).sum())])
    L += [table(["Arm", "Jobs", "Time on the clock", "CPU time, all jobs", "Faster than base case (CPU)",
                 "Analysis time only", "Faster than base case (analysis)", "Analysis + set-up",
                 "Faster than base case (analysis + set-up)", "Most memory, one job", "Failed jobs"], rows),
          f"- **Time on the clock**: from submission to the end of the last job, with {slots} jobs running at a "
          "time (the same for every arm).\n"
          "- **CPU time, all jobs**: what a cluster would charge. It includes starting R or Python in every job, "
          "reading the input and writing the results.\n"
          "- **Analysis time only**: the curve, the draws, the replicates and the limits, from each arm's own "
          "time log. It leaves out start-up, reading and writing, so it is the best measure of the method itself.\n"
          "- **Analysis + set-up**: the same plus each job's start-up on the arm's own clock: loading the code, "
          "starting Python inside R (about 3 seconds per job for R + Python), compiling or loading the Numba kernel, and the "
          "per-task checks and grouping of the hybrids. It is the fairer figure for the two hybrids.\n"]

    # 2. by workload
    L.append("## 2. Analysis time by workload\n")
    L.append("Seconds for one task (median over the tasks of the workload), start-up and file reading and writing left out.\n")
    wls = base["manifest"]["workloads"] if base else []
    rows = []
    for arm in [BASE] + FAST:
        r = runs.get(f"full_{arm}")
        if r is None or not len(r["tasks"]):
            continue
        row = [ARMS[arm][0]]
        for w in wls:
            x = r["tasks"][r["tasks"].workload == w].analysis
            b = base["tasks"][base["tasks"].workload == w].analysis
            row.append(f"{secs(x.median())} ({times(b.sum() / x.sum())})" if len(x) else "n/a")
        rows.append(row)
    L += [table(["Arm"] + [f"{WORKLOADS.get(w, w)}" for w in wls], rows),
          "In brackets: how many times faster than the base case, on the total over the workload's tasks.\n"]

    # 3. stages
    L.append("## 3. Where each arm spends its time\n")
    L.append("Seconds summed over all tasks. Start-up is counted once per job.\n")
    rows = []
    for arm in [BASE] + FAST:
        r = runs.get(f"full_{arm}")
        if r is None or not len(r["tasks"]):
            continue
        t = r["tasks"]
        g = lambda c: t[c].sum() if c in t else 0.0
        draws = g("stage_draws")
        boot = g("stage_bootstrap") + g("stage_kernel")
        rows.append([ARMS[arm][0], secs(g("startup")), secs(g("read")), secs(g("stage_point")) if g("stage_point") else "in replicates",
                     secs(draws) if draws else "in replicates", secs(boot), secs(g("stage_interval")) if g("stage_interval") else "in replicates",
                     secs(g("write"))])
    L += [table(["Arm", "Start-up", "Read input", "Curve", "Draw subjects", "Replicates", "95% limits", "Write results"], rows),
          "- **Start-up**: loading the code and its packages, once per job; for the R + Python arm it includes starting "
          "Python inside R, and for the Numba arms loading the compiled kernel.\n"
          "- For the two hybrids, \"Replicates\" is the call into the Python or Rust kernel, which also computes the curve.\n"
          "- These are the arms' own clocks. They do not include starting the R, Python or Rust program itself or "
          "the scheduler's wrapper; the CPU times in section 1 do.\n"]

    prof = RESULTS / "time_logs" / "profile_r_baseline_dummy.csv"
    if prof.exists():
        p = pd.read_csv(prof).set_index("fn").pct_total
        pick = [("crprep_fun", "`crprep` (expanding the data into weighted rows), all of it"),
                ("summary.survfit", "  of which: looking up the censoring and truncation weights (`summary.survfit`)"),
                ("survival::survfit", "  of which: fitting the censoring and truncation curves (`survfit`)"),
                ("create.wData.omega", "  of which: building the expanded rows (`create.wData.omega`)"),
                ("tapply", "  of which: scaling the weights within subject (`tapply`)"),
                ("weighted_KM_fast", "Weighted Kaplan-Meier on the expanded rows (`weighted_KM_fast`)")]
        L += ["### The base case, profiled\n",
              "R's sampling profiler on the dummy data, 20 replicates (share of the run time; the parts overlap "
              "because a function's share includes what it calls).\n",
              table(["Part of the base case", "Share of time"], [[lab, f"{p[k]:.0f}%"] for k, lab in pick if k in p.index])]

    # 4. packed
    rows = []
    for arm in FAST:
        r, f = runs.get(f"packed_{arm}"), runs.get(f"full_{arm}")
        if r is None or r["acct"] is None:
            continue
        a = r["acct"]
        fc = (f["acct"].cpu_user_s + f["acct"].cpu_sys_s).sum() if f and f["acct"] is not None else np.nan
        rows.append([ARMS[arm][0], len(r["tasks"]), secs(a.wall_s.sum()), secs((a.cpu_user_s + a.cpu_sys_s).sum()),
                     secs(fc), f"{a.max_rss_mb.max():,.0f} MB"])
    if rows:
        L += ["## 4. All tasks in one job\n",
              "The same tasks, handed to one process on one core. This removes the cost of starting R or Python "
              "once per task, which is most of what the fast arms spend in section 1.\n",
              table(["Arm", "Tasks", "Time on the clock, one core", "CPU time", "CPU time with one job per task (section 1)",
                     "Most memory"], rows)]

    # 5. scaling
    rows = []
    for arm in [BASE] + FAST:
        found = sorted((int(n.split("_s")[-1]), r) for n, r in runs.items()
                       if r is not None and n.startswith(f"scale_{arm}_s") and r["acct"] is not None)
        if not found:
            continue
        one = wall(found[0][1]["acct"]) * found[0][0]
        for s, r in found:
            a = r["acct"]
            rows.append([ARMS[arm][0], len(a), s, secs(wall(a)), times(one / wall(a)) if found[0][0] == 1 else "n/a",
                         secs((a.cpu_user_s + a.cpu_sys_s).sum()), secs(a.wait_s.max())])
    if rows:
        L += ["## 5. More slots\n",
              "The same array job with 1, 2, 4 and 8 jobs running at a time. This computer has 4 fast cores and 4 "
              "slower ones, so 8 slots cannot give 8 times. Where the CPU time rises with the number of slots, "
              "the jobs are slowing each other (they share memory and the fast cores).\n",
              table(["Arm", "Jobs", "Slots", "Time on the clock", "Faster than 1 slot", "CPU time, all jobs", "Longest wait in the queue"], rows)]

    # 6. one job at a time
    rows, ref = [], runs.get(f"solo_{BASE}")
    if ref is not None and ref["acct"] is not None:
        cpu0 = (ref["acct"].cpu_user_s + ref["acct"].cpu_sys_s).sum()
        for arm in [BASE] + FAST:
            r = runs.get(f"solo_{arm}")
            if r is None or r["acct"] is None:
                continue
            cpu = (r["acct"].cpu_user_s + r["acct"].cpu_sys_s).sum()
            su = (r["tasks"].analysis + r["tasks"].startup).sum()
            su0 = (ref["tasks"].analysis + ref["tasks"].startup).sum()
            row = [ARMS[arm][0], secs(cpu), times(cpu0 / cpu), secs(r["tasks"].analysis.sum()),
                   times(ref["tasks"].analysis.sum() / r["tasks"].analysis.sum()), times(su0 / su)]
            for w in ref["manifest"]["workloads"]:
                x, y = r["tasks"][r["tasks"].workload == w].analysis.sum(), ref["tasks"][ref["tasks"].workload == w].analysis.sum()
                row.append(f"{secs(x)} ({times(y / x)})")
            rows.append(row)
        m = ref["manifest"]
        n_by = {w: sum(t["workload"] == w for t in m["tasks"]) for w in m["workloads"]}
        L += ["## 6. One job at a time, nothing else running\n",
              "Sections 1 and 2 ran four jobs at a time for every arm, as a cluster would. On this computer, jobs that "
              "run together slow each other (section 5), and the base case, which holds the most memory, is slowed "
              f"the most. This table repeats the comparison with one job at a time: {len(m['tasks'])} tasks "
              f"({', '.join(f'{n_by[w]} {WORKLOADS.get(w, w)}' for w in m['workloads'])}), {m['nboot']} replicates each. "
              "It is the fairest measure of the methods themselves.\n",
              table(["Arm", "CPU time, all jobs", "Faster than base case (CPU)", "Analysis time only",
                     "Faster than base case (analysis)", "Faster than base case (analysis + set-up)"]
                    + [f"Analysis: {WORKLOADS.get(w, w)}" for w in m["workloads"]], rows)]

    # 7. cores within one job
    found = sorted((int(n.split("_c")[-1]), r) for n, r in runs.items()
                   if r is not None and n.startswith("threads_rust_c") and r["acct"] is not None and len(r["tasks"]))
    if found:
        one = found[0][1]["tasks"].stage_bootstrap.sum()
        m = found[0][1]["manifest"]
        rows = [[c, secs(r["tasks"].stage_bootstrap.sum()), times(one / r["tasks"].stage_bootstrap.sum()),
                 secs(r["acct"].wall_s.sum()), secs((r["acct"].cpu_user_s + r["acct"].cpu_sys_s).sum()),
                 f"{r['acct'].max_rss_mb.max():,.0f} MB"] for c, r in found]
        L += ["## 7. More cores for one job (Rust)\n",
              f"One task ({m['tasks'][0]['task']}: {m['tasks'][0]['subjects']:,} subjects) with {m['nboot']:,} replicates, "
              "the replicates shared among the cores of one job (`#BSUB -n`). The results do not depend on the number "
              "of cores: each replicate has its own seed.\n",
              table(["Cores", "Replicates", "Faster than 1 core", "Whole job, time on the clock", "CPU time", "Most memory"], rows)]

    # 8. the base case's two engines
    a, b = runs.get("engine_r_baseline"), runs.get("engine_r_survfit")
    if a is not None and b is not None and len(a["tasks"]) and len(b["tasks"]):
        rows = []
        for w in a["manifest"]["workloads"]:
            x = a["tasks"][a["tasks"].workload == w].stage_bootstrap.sum()
            y = b["tasks"][b["tasks"].workload == w].stage_bootstrap.sum()
            rows.append([WORKLOADS.get(w, w), int((a["tasks"].workload == w).sum()), secs(x), secs(y), times(y / x)])
        L += ["## 8. The base case's own two engines\n",
              f"`MCCfunctions_Revised.R` has a fast engine (the base case here) and a reference engine "
              f"(`km_engine = \"survfit\"`). Replicates stage, {a['manifest']['nboot']} replicates per task:\n",
              table(["Workload", "Tasks", "Fast engine (base case)", "Reference engine (survfit)", "Fast engine is faster by"], rows)]

    extra = ROOT / "docs" / "notes" / "notes_efficiency.md"
    if extra.exists():
        L.append(extra.read_text())
    (RESULTS / "efficiency-report.md").write_text("\n".join(L))


def reproducibility(runs, env):
    out = RESULTS / "reproducibility"
    out.mkdir(parents=True, exist_ok=True)
    L = ["# Cumulative burden: reproducibility report\n",
         f"Made by `bench/report.py` on {datetime.date.today().isoformat()}. The per-task numbers are in `results/reproducibility/`.\n",
         "## What is compared\n",
         "The reference is the R base case, `r/MCCfunctions_Revised.R`, unchanged (fast engine, `grid = \"original\"`, "
         "seeds `b + 2016`). For every task, each arm's result is set against it:\n\n"
         "- **Time points**: the times of the curve must be the same numbers, bit for bit.\n"
         "- **Curve**: the full-data cumulative burden at every time point.\n"
         "- **Replicates**: every bootstrap replicate curve at every time point. This can only agree if the arm "
         "drew the same subjects as R in every replicate.\n"
         "- **95% limits**: the lower and upper limits at every time point.\n\n"
         "Differences are absolute, in events per person. \"Relative\" divides the largest of the curve, "
         "replicate and limit differences by the largest value of the curve. Double-precision arithmetic carries about 16 significant digits, so "
         "differences near 1e-13 or smaller are rounding, from adding the same numbers in a different order.\n",
         "\n".join(f"- {e}" for e in env) + "\n",
         "## 1. Each arm against the R base case (estimator = \"baseline\")\n"]
    rows = []
    for prefix, label in (("full", None), ("edge", "edge")):
        ref = f"{prefix}_{BASE}"
        if runs.get(ref) is None:
            continue
        for arm in FAST:
            name = f"{prefix}_{arm}"
            if runs.get(name) is None:
                continue
            d, _, _ = compare(name, ref)
            d.to_csv(out / f"{name}_vs_{ref}.csv", index=False)
            for w, dw in d.groupby("workload", sort=False):
                s = summarise(dw)
                rows.append([ARMS[arm][0], WORKLOADS.get(w, w), f"{s['compared']} of {s['tasks']}",
                             f"{s['values_compared']:,}", "all" if s["time_points_differ"] == 0 and s["no_result"] == 0 and s["other_problems"] == 0 else
                             f"{s['time_points_differ']} differ, {s['no_result']} missing, {s['other_problems']} malformed", sci(s["point"]), sci(s["replicate"]),
                             sci(s["interval"]), sci(s["relative"])])
    L += [table(["Arm", "Workload", "Tasks compared", "Replicate values compared", "Time points identical",
                 "Curve", "Replicates", "95% limits", "Relative"], rows)]

    # against the base case's reference engine
    rows = []
    if runs.get("engine_r_survfit") is not None:
        for name, label in [("engine_r_baseline", "R base case, fast engine")] + [(f"full_{arm}", ARMS[arm][0]) for arm in FAST]:
            if runs.get(name) is None:
                continue
            d, _, _ = compare(name, "engine_r_survfit", allow_prefix=True)
            d.to_csv(out / f"{name}_vs_engine_r_survfit.csv", index=False)
            for w, dw in d.groupby("workload", sort=False):
                s = summarise(dw)
                rows.append([label, WORKLOADS.get(w, w), s["compared"], f"{s['values_compared']:,}",
                             "all" if s["time_points_differ"] == 0 else f"{s['time_points_differ']} differ",
                             sci(s["point"]), sci(s["replicate"]), sci(s["relative"])])
    if rows:
        n = runs["engine_r_survfit"]["manifest"]["nboot"]
        L += ["### Against the base case's reference engine\n",
              f"`MCCfunctions_Revised.R` also has a reference engine (`km_engine = \"survfit\"`), which uses "
              f"`survival::survfit` on the expanded rows. It is slower, so it was run with {n} replicates on the dummy "
              f"and SJLIFE tasks; the first {n} replicates of each arm are compared with it. The first row is the "
              "base case's fast engine against its own reference engine, which shows how closely the base case "
              "agrees with itself.\n",
              table(["Arm", "Workload", "Tasks", "Replicate values compared", "Time points identical", "Curve", "Replicates",
                     "Relative"], rows)]

    # fast arms among themselves
    rows = []
    for prefix in ("full", "edge"):
        ref = f"{prefix}_rust"
        if runs.get(ref) is None:
            continue
        for arm in FAST:
            if arm == "rust" or runs.get(f"{prefix}_{arm}") is None:
                continue
            s = summarise(compare(f"{prefix}_{arm}", ref)[0])
            rows.append([ARMS[arm][0], "edge cases" if prefix == "edge" else "dummy, SJLIFE, Hodgkin lymphoma", s["compared"],
                         f"{s['values_compared']:,}", sci(s["point"]), sci(s["replicate"]), sci(s["interval"])])
    if rows:
        L += ["## 2. The fast arms against each other\n",
              "Each fast arm against the Rust arm. A difference of 0 means the two wrote the same numbers to the last bit.\n",
              table(["Arm", "Workload", "Tasks", "Replicate values compared", "Curve", "Replicates", "95% limits"], rows)]

    # estimator aj against baseline
    rows = []
    for arm in FAST:
        a, b = f"aj_{arm}", f"full_{arm}"
        if runs.get(a) is None or runs.get(b) is None:
            continue
        d, _, _ = compare(a, b)
        d.to_csv(out / f"{a}_vs_{b}.csv", index=False)
        for w, dw in d.groupby("workload", sort=False):
            c = dw[dw.status == "compared"]
            if not len(c):
                continue
            rows.append([WORKLOADS.get(w, w), f"{len(c)} of {len(dw)}", int((c.point > 1e-12).sum()), sci(c.point.max()),
                         sci(c.interval.max()), sci((c.point / c.largest_value).max()),
                         f"{100 * (c.point / c.largest_value).max():.4f}%"])
        break
    if rows:
        L += ["## 3. The two estimators\n",
              "`estimator = \"baseline\"` reproduces the R base case. `estimator = \"aj\"` is the Aalen-Johansen estimator "
              "with delayed entry. They differ where an event and a censoring fall at the same time: the base "
              "case still counts the subject with the event in the risk set of that censoring; Aalen-Johansen has "
              "already removed it. The table shows how far apart the two are on the test data. The difference is "
              "not bounded: it grows with the number of ties (0.15% in a made-up data set with half-year ages, 28% "
              "in a stress case built to be all ties).\n",
              table(["Workload", "Tasks compared", "Tasks where the curves differ", "Largest difference, curve",
                     "Largest difference, 95% limits", "Largest relative difference", "As a percentage"], rows)]
    aj = out / "aj_estimator_vs_survival_package.csv"
    if aj.exists():
        d = pd.read_csv(aj)
        L += [f"`estimator = \"aj\"` was checked against `survival::survfit` (which shares no code with the arms) on "
              f"{len(d)} tasks and {d.times_checked.sum():,} time points: largest difference "
              f"{sci(d.largest_difference.max())} (`results/reproducibility/aj_estimator_vs_survival_package.csv`).\n"]

    # near-tied times
    near, total = 0, 0
    for name in ("full_rust", "full_python_numba"):
        r = runs.get(name)
        if r is not None and len(r["tasks"]) and "near_ties" in r["tasks"]:
            near = int((r["tasks"].near_ties.fillna(0) > 0).sum())
            total = len(r["tasks"])
            break
    if total:
        L += ["### Near-tied times\n",
              "With delayed entry the base case reads its times through `survival::survfit`, which treats two times as "
              "equal if they are closer than about 1.5e-8 times the mean of the times (at least 1.5e-8). The fast arms "
              "use the times as given, so the two can differ when times are close but not equal. Each fast arm counts "
              "pairs of distinct times within twice that tolerance and warns. This is a heuristic, not a proof: the base "
              "case applies the rule to shifted times and to every bootstrap resample, which can differ from the full "
              f"data (the verification built inputs where the count was 0 and the results differed). In the {total} full "
              f"tasks the count was above zero in {near}: with ages computed from dates, two different dates are at "
              "least a day (0.0027 years) apart. Section 4 shows what happens on inputs that do contain near ties; "
              "`bench/spot_check.sh` runs the base case against a fast arm on a few tasks of any data set.\n"]

    table_file = RESULTS / "robustness-table.md"
    if table_file.exists():
        L += ["## 4. Inputs that break assumptions\n",
              "`tests/test_robustness.py` runs every arm on 35 small inputs (`data/workloads/robust`): near-tied times, a "
              "single subject, ids that differ only by spaces or contain commas, negative or infinite times, "
              "disjoint risk intervals, and others, most of them found by the independent verification (part E of the "
              "appendix). The property tested, on these inputs only: **an arm never returns a result that is "
              "malformed, never crashes, and never differs from the base case unless it warned about near-tied times**. \"errors\" means the arm refused the input with a message; "
              "\"differs (flagged)\" means it gave a different number but reported near-tied times; \"no reference\" "
              "means the base case itself stops, so there is nothing to compare with. The test passes when no cell "
              "is \"differs\" without a flag, \"malformed\" or \"crash\".\n", table_file.read_text()]

    extra = ROOT / "docs" / "notes" / "notes_reproducibility.md"
    if extra.exists():
        L.append(extra.read_text())
    (RESULTS / "reproducibility-report.md").write_text("\n".join(L))


def main():
    names = [p.name for p in runs_root().iterdir() if (p / "manifest.json").exists()]
    runs = {n: load_run(n) for n in sorted(names)}
    env = environment()
    RESULTS.mkdir(exist_ok=True)
    write_logs(runs)
    efficiency(runs, env)
    reproducibility(runs, env)
    print(f"reports written to {RESULTS} from {len(runs)} runs")


if __name__ == "__main__":
    main()
