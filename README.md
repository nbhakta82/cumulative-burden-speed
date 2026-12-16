# Cumulative burden: making it run faster

First round, 16 December 2026. The question was whether the run time of the cumulative burden (CB) method can
be reduced, how much, by which route, and whether the faster versions give the same results as the R code.

- **Start here:** [summary report](results/CB-optimization-summary.pdf) (2 pages; Word and Markdown versions beside it)
  and [appendix](results/CB-optimization-appendix.pdf) (methods, every table, the independent verification, and the
  complete source code). All the code as one text file: [CB-optimization-code.txt](results/CB-optimization-code.txt)
- [Efficiency report](results/efficiency-report.md) and [reproducibility report](results/reproducibility-report.md)
- Independent verification by a second AI agent (OpenAI gpt-6.2-sol), in three rounds, and my response (the last
  round's fixes are not yet re-checked by the verifier):
  [first report](results/verification/sol-verification.md), [re-check](results/verification/sol-reverification.md),
  [third report](results/verification/sol-reverification-2.md), [response](results/verification/builder-response.md)
- What is not fully fixed, and what follows: [known-limits.md](results/known-limits.md)
- Time logs: [results/time_logs/](results/time_logs/) (one file per run from the scheduler, one from each arm's own clock)
- Per-task differences: [results/reproducibility/](results/reproducibility/)

## What was found

**1. The run time can be cut by a factor of several hundred, and the gain comes from the formula, not the
language.** The R base case spends 93% of its time expanding the data into weighted rows (`mstate::crprep`),
once for every event order in every bootstrap replicate. The same numbers follow from sums over the sorted
times, with no expansion, and a bootstrap replicate becomes the same sums with each subject counted as many
times as it was drawn.

Analysis time against the base case, one job at a time with nothing else running (33 tasks, 100 replicates each):

| Arm | Faster than the R base case |
|---|---|
| R, direct formula (no new software) | 35× |
| R + Python hybrid | 175× |
| R + Rust hybrid | 196× |
| Python (NumPy) | 219× |
| Python (Numba, compiled) | 376× |
| Rust | 585× |

On the full test set (372 tasks, 1,000 replicates each, run as an array job four at a time) the base case took
57 minutes on the clock and 3.3 hours of CPU time. The Rust arm did the same work in 13 seconds on one core
when given all tasks in one job.

**2. The results are reproduced.** On all 372 tasks every fast arm gives the same time points as the base case,
bit for bit, and the same curve, bootstrap replicates and 95% limits to within 1.1e-11 (17.8 million replicate
values compared; the independent verification recomputed this without the comparison tool and agrees). That last digit of difference is rounding inside the base case's own fast engine: against its
reference engine (`km_engine = "survfit"`, run on 22 of the tasks) the fast arms agree to 6e-15. The six fast
arms agree with each other to the last bit. The Python and Rust arms draw the same subjects as R's `set.seed()` and `sample()`.

**3. One point about the method needs a decision.** With delayed entry, the base case is not exactly the
Aalen-Johansen estimate. It treats a subject who has an event at the same time as another subject's censoring
as still at risk for that censoring, and it treats times that are close but not equal (closer than about 1.5e-8
times their mean) as equal. The cause is in how `mstate::crprep` and the current `survival` package handle
tied times, not in the CB code. The effect is at most 0.04% of the burden in the test data, but it is not
bounded: it grows with ties (0.15% with half-year ages). The fast arms use close-but-unequal times as given, and
warn when the data contain any (none of the test data do). Every fast arm offers both: `estimator = "baseline"` (reproduces the R code) and `estimator = "aj"` (Aalen-Johansen,
checked against `survival::survfit` to 4e-15).

**4. `mstate::crprep` as installed gives wrong weights with the current `survival` package.** The R file
already corrects this in its own copy, so CB results are not affected. Other code that calls `crprep` with
delayed entry should be checked. See section 6 of the reproducibility report.

## Opinion on the routes

- **The direct formula in plain R** is the control that shows where the gain comes from. It needs nothing
  installed, it is about 170 lines of R that a statistician can read against the base case, and it is 14 to 140
  times faster depending on the data. It is the natural replacement for day-to-day use.
- **Rust** is the fastest and lightest (28 MB against 825 MB), and it is one file to copy to the cluster. It is
  the one to use for sensitivity analyses. The cost is a compiled tool to maintain.
- **R + Rust** keeps the R interface. Once the arithmetic is in Rust, what remains is R's own work: drawing the
  samples and building the result tables. It is about half as fast as Rust alone when tasks share a job.
- **Python (Numba or NumPy)** is close to Rust for the analysis and fits the SHEENA tools. Loading the compiled
  kernel costs about half a second per job, so tasks should share a job.
- **R + Python** is not worth keeping. Its analysis is as fast as R + Rust, but starting Python inside R costs
  about 3 seconds in every job, and it needs both runtimes.
- **The cluster question changes.** With the base case, the work had to be spread over many jobs. With the fast
  arms, starting R or Python costs more than the analysis, so the efficient layout is many tasks per job. An
  analysis the size of the 2017 paper is estimated at about 8 days of CPU time for the base case and about 20
  minutes for the Rust arm (efficiency report, section 9; an estimate, not a measurement).

## Decisions for you

1. **Tie rule.** Keep the base case's behaviour or move to Aalen-Johansen? This is for you and the statistician
   who maintains the R code. `Rscript r/check_tie_rule.R` shows the difference on one data set.
2. **Which arms to carry forward.** Suggested: plain-R direct formula as the reference, Rust for large runs,
   Python if CB is to be used inside SHEENA projects; drop R + Python.
3. **The papers' analysis files.** The test data here were assembled from the cohort files and are not the
   published analysis files (the Hodgkin lymphoma test set gives 403.5 per 100 at age 50 against the published
   430.6). Checking against the published tables needs the original event files and imputation outputs.
4. **Larger runs on the St. Jude cluster.** The 372 tasks and all seven arms were run there on 16 December 2026 (see
   below). The `standard` queue and an analysis of the full 2017-paper size were not tried.

## The arms

| Arm | What it is | Code | How it is called |
|---|---|---|---|
| `r_baseline` | The R code as supplied, unchanged | `r/MCCfunctions_Revised.R` | `MCC()`, `MCC_boot_fast()` |
| `r_direct` | Direct formula in plain R | `r/cb_direct.R`, `r/cb_common.R` | `MCC_direct()` |
| `r_python` | R interface and R's random numbers; arithmetic in Python | `r/cb_hybrid_python.R` | `MCC_python()` |
| `r_rust` | R interface and R's random numbers; arithmetic in Rust | `r/cb_hybrid_rust.R` | `MCC_rust()` |
| `python_numpy`, `python_numba` | Python from scratch | `python/cbkernel/`, `python/run_task.py` | `cbkernel.api.cumulative_burden()` |
| `rust` | Rust from scratch (standard library only) | `rust/src/` | `cbkernel --list FILE --nboot N` |

The three R functions take the arguments of `MCC()` and return what `MCC()` and `MCC_boot_fast()` return:

```r
source("r/cb_common.R"); source("r/cb_direct.R")
curve <- MCC_direct(id, time, cause, Tstart = astart)                           # as MCC()
out   <- MCC_direct(id, time, cause, Tstart = astart, c_interval = TRUE)        # as MCC_boot_fast()
out_aj <- MCC_direct(id, time, cause, Tstart = astart, c_interval = TRUE, estimator = "aj")
```

The method and both estimators are written out at the top of `python/cbkernel/core.py`.

## Folders

| Folder | Contents |
|---|---|
| `r/` | The base case, the three R arms, `run_task.R` (runs any R arm on a list of tasks), `check_aj.R`, `check_tie_rule.R` |
| `python/` | The `cbkernel` package (NumPy kernel, Numba kernel, R's random numbers) and `run_task.py` |
| `rust/` | The Rust library, its command-line program and the function R calls |
| `bench/` | The stand-in scheduler (`mock_hpc.py`), job preparation, comparison (`compare.py`, tested by `test_compare.py`), the robustness test (`test_robustness.py`), the report and document builders, `run_benchmarks.sh`, `make_repo.sh` |
| `data/` | `build_test_data.py` and the test tasks it writes (`workloads/`: dummy, edge, robust, hl, sjlife) |
| `results/` | The summary report and appendix, the two detailed reports, the verification, the time logs and the per-task differences |

Tools (R, Python, Rust) and the raw outputs of the runs (2.5 GB) are kept outside this synced folder, in
`~/cb-optimization-local/`. The reports can be rebuilt from the runs there.

## Running it again

```bash
bash bench/setup_env.sh                       # once: R 4.5.3, Python 3.12, Rust, in ~/cb-optimization-local
source bench/env.sh
python data/build_test_data.py                # the test tasks, from the dummy data and the cohort files
bash bench/run_benchmarks.sh edge check       # every arm on the edge cases, then pass or fail (1 minute)
python bench/test_compare.py                  # the comparison tool itself: must pass good runs and fail bad ones
python bench/test_robustness.py               # every arm on 35 inputs that break assumptions (2 minutes)
bash bench/spot_check.sh hl rust 10           # new data: the base case against a fast arm on 10 tasks
bash bench/run_benchmarks.sh base             # the R base case on all tasks (about an hour)
bash bench/run_benchmarks.sh fast packed aj solo threads engine scale report
python bench/build_documents.py               # summary, appendix and code file, as Markdown, Word and PDF
```

`bash bench/run_benchmarks.sh edge check` is the test to run after any change to the code.

## The stand-in scheduler, and the real cluster

`bench/make_jobs.py` writes an LSF array job (`jobs.lsf`, with `#BSUB` lines) for one arm and a set of tasks.
`bench/mock_hpc.py bsub jobs.lsf --slots N` runs that script on this computer as LSF would: one run per array
index, with `LSB_JOBINDEX` set, at most N at a time, the others waiting. It records for each job the time on the
clock, the CPU time and the most memory held, and ends each job's output file with a summary like LSF's.

On the cluster the same script is submitted with `bsub < jobs.lsf` from the run's folder, after:

1. copying this folder and running `bash bench/setup_env.sh` there (or loading the cluster's R and Python
   modules and building the Rust kernel with `cargo build --release`);
2. running `bash bench/run_benchmarks.sh edge check` on a compute node, because a compute node can differ from
   this laptop in its last digits;
3. choosing `--tasks-per-job` so that each job runs for minutes, not seconds.

### Run on the St. Jude cluster (16 December 2026)

LSF 10.1; login node RHEL 9, compute nodes RHEL 8. The project is in one folder (`project/` for the code, `local/`
for the tools), mode 700. The commands, from the folder that holds `project/` and with the SSH connection open
(`playbooks/cluster-st-jude.md` in the SHEENA kit describes how):

```bash
bsub < project/bench/hpc/setup.lsf            # builds R, Python and Rust on a compute node (about 2 minutes)
bash project/bench/hpc/submit.sh full_rust --arm rust --workload dummy sjlife hl --nboot 1000   # a run as an array job
python project/bench/hpc/collect_acct.py full_rust   # LSF's job summaries into acct.csv, as the stand-in scheduler writes
bsub < project/bench/hpc/tests.lsf            # the comparison-tool tests and the robustness inputs, on a compute node
```

`CB_QUEUE` sets the queue (default `short`, which has a 30-minute limit per job: the slowest R task used 1,297 of
1,800 CPU seconds there; use `standard` for long jobs). The results are in `results/hpc/` and part E of the appendix.
Results: all seven arms agree with the R code run on the cluster to a relative 1.5e-12; the Rust results are
identical, number for number, to those from the laptop; the robustness table is identical to the laptop's; no job failed.

## Test data

`data/build_test_data.py` states the rules. In short: `dummy` is the dummy data supplied with the R code;
`edge` is nine small made-up data sets; `hl` is the 670 Hodgkin lymphoma survivors of the 2016 paper (events
from `hlcard15` and `hlcard35`, donors from `finala1` to `finala10`); `sjlife` is the 5,522 survivors of the 2017
paper with the 21 conditions in `impute1`. Subject identifiers are replaced by 1, 2, 3, ... in the task files.
All processing was on this computer.

## Not done yet

What is only partly fixed, what it would take to fix it, and what follows if it is left: [results/known-limits.md](results/known-limits.md).

- A comparison with the published tables (needs the original analysis files).
- The cluster's `standard` queue, and an analysis of the full 2017-paper size on the cluster.
- `grid = "union"` and `type = "MCC"` in the fast arms.
- Sharing the draws between conditions: every condition of a cohort uses the same resamples, so they could be
  drawn once per cohort instead of once per condition.
