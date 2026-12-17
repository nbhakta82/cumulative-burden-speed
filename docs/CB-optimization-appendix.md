---
title: "Cumulative burden: faster computation. Appendix"
date: "2026-12-17"
---

This appendix supports the summary report. Part A states the method and the estimators. Part B describes the test data. Part C is the computational efficiency report and part D the reproducibility report, both as generated from the run logs on the laptop. Part E is the same two reports for the run on the St. Jude cluster. Part F is the independent verification. Part G lists the limits. Part H explains the findings in detail (what was moved out of the summary report). Part I is the complete source code. The same code is in one plain-text file, `CB-optimization-code.txt`.

# A. Method

## A.1 The estimators

```text
Cumulative burden (mean cumulative count by summed cumulative incidence) without data expansion.

The R base case (MCCfunctions_Revised.R) builds, for every event order k (first event, second event, ...), a
competing-risks data set with one row per subject, expands it with mstate::crprep into weighted rows and runs a
weighted Kaplan-Meier. The same numbers follow from sums over sorted times, with no expansion:

    n(t)   = number with entry < t <= exit                               (the risk set)
    G(t-)  = product over censoring times c < t of 1 - censored(c) / n(c)
    H(t-)  = product over entry times v >= t of 1 - entered(v) / #(entry <= v < exit)
    C(t-)  = sum over competing events at x < t of 1 / (G(x-) H(x-))
    hazard = events(t) / (n(t) + G(t-) H(t-) C(t-));   CIF_k(t) = 1 - product(1 - hazard)

estimator "baseline" is exactly that, and reproduces the R base case. In it, a subject with an event at time c
is still counted in n(c) when another subject is censored at c.
estimator "aj" is the Aalen-Johansen estimator with delayed entry (S(t-) * events(t) / n(t)), which is what
survival::survfit gives; it removes events before censorings at the same time. Without delayed entry the base
case uses cmprsk::cuminc, which is "aj".

Where the base case and these formulas can differ (with delayed entry):
  - the base case reads its times through survival::survfit, which treats times closer than aeqSurv's tolerance
    (about 1.5e-8 times the mean of the times, at least 1.5e-8) as equal. Exact ties are covered by the formulas
    above. Times that are close but not equal are not: this code uses them as given. prepare() counts, in each
    event order, pairs of distinct times that are no further apart than the largest tolerance aeqSurv could use in
    any bootstrap resample or after its small time shifts (Prepared.near_ties), and warns. If the count is 0 the
    base case cannot merge two distinct ages of the data: a resample's adjacent times are a subset of the full
    data's, so a merged pair in a resample implies a close pair in the full data; the mean that sets the tolerance
    is at most the largest time; the shifts are about 1e-12. (It can still merge the two shifted copies of one
    exact age, which is the exact-tie rule above.) With ages computed from dates the count is 0, because two
    dates differ by at least a day.
  - the base case breaks ties by adding 1000 * machine epsilon (2.2e-13) to censoring times. For ages of about
    2,048 or more that sum equals the age in floating point, the tie rule above is lost, and the base case then
    treats exact ties differently. prepare() adds 1 to near_ties and warns in that case (ages in days).
  - the base case fails a replicate whose weights are extreme: its sums of weights overflow near 1e308. This
    code stops a replicate when 1 / (G H) at a competing event exceeds 1e100, which also covers the base case's
    overflow, and so is stricter than the base case where the weights are between 1e100 and 1e308.
  - the base case stops a replicate when a weighted hazard falls outside 0 to 1 (more than 1e-10 beyond) and
    clamps it to that range otherwise. increments() does the same.
  - the base case's crprep needs, in every event order of a resample that has events, at least one subject with
    a non-zero entry time (when the resample has any). Otherwise that replicate fails. curve() applies the same
    rule, so such a replicate fails here too.

A bootstrap replicate is the same calculation with each subject weighted by the number of times it was drawn.
```

## A.2 The arms

| Arm | What it is | Code |
|---|---|---|
| `r_baseline` | The R code as supplied, unchanged | `r/MCCfunctions_Revised.R` |
| `r_direct` | Direct formula in plain R | `r/cb_direct.R`, `r/cb_common.R` |
| `r_python` | R interface and R's random numbers; arithmetic in Python | `r/cb_hybrid_python.R`, `python/cbkernel/` |
| `r_rust` | R interface and R's random numbers; arithmetic in Rust | `r/cb_hybrid_rust.R`, `rust/` |
| `python_numpy`, `python_numba` | Python from scratch | `python/cbkernel/`, `python/run_task.py` |
| `rust` | Rust from scratch (standard library only) | `rust/src/` |

# B. Test data

The test tasks are written by `data/build_test_data.py`, whose header states the rules. Subject identifiers are replaced by 1, 2, 3, ... in the task files. The task files are not part of the appendix or the code repository: they contain deidentified patient-level ages and stay on the computers they were made on.

| Workload | Source | Tasks | Subjects per task |
|---|---|---|---|
| `dummy` | The dummy data supplied with the R code | 1 | 4,311 |
| `edge` | Nine small made-up data sets: ties, no delayed entry, no events, one event, text ids | 9 | 8 to 400 |
| `hl` | Hodgkin lymphoma survivors of the 2016 paper: 21 cardiovascular conditions, grades 1-5 and 3-5, ten imputations | 350 | 670 |
| `sjlife` | SJLIFE survivors of the 2017 paper: 21 conditions, imputation 1 | 21 | 5,522 |

# C. Computational efficiency report

## Cumulative burden: computational efficiency report

Made by `bench/report.py` on 2026-12-17 from the time logs in `results/time_logs/`.

### What was run

- Computer: Apple M3, 8 cores (4 performance, 4 efficiency), 16 GB memory, Darwin 27.2.0
- R version 4.5.3 (2026-03-11) ; mstate 0.3.3 ; survival 3.8.12 ; cmprsk 2.2.12 ; reticulate 1.47.0
- Python 3.12.16 ; NumPy 2.5.5 ; Numba 0.68.1
- rustc 1.100.1 (20ddd0171 2026-11-25)

One task is one data set in the shape `MCC()` takes (one condition, one imputation, one grade range): the curve, the bootstrap replicates and the 95% limits.

| Workload | Tasks | Subjects per task | Events per task | Bootstrap replicates |
|---|---|---|---|---|
| Dummy data | 1 | 4,311 | 1,693 to 1,693 | 1,000 |
| SJLIFE (2017 cohort files) | 21 | 5,522 | 1 to 698 | 1,000 |
| Hodgkin lymphoma (2016 cohort files) | 350 | 670 | 1 to 361 | 1,000 |

All arms ran the same tasks through the mock scheduler (`bench/mock_hpc.py`), which runs an LSF array job script on this computer and records, for every job, the time on the clock, the CPU time and the most memory held.

### 1. Every task, one task per array job

| Arm | Jobs | Time on the clock | CPU time, all jobs | Faster than base case (CPU) | Analysis time only | Faster than base case (analysis) | Analysis + set-up | Faster than base case (analysis + set-up) | Most memory, one job | Failed jobs |
|---|---|---|---|---|---|---|---|---|---|---|
| R base case: MCCfunctions_Revised.R, unchanged | 372 | 3,444 s | 3.29 h | 1.0× | 3.53 h | 1.0× | 3.66 h | 1.0× | 825 MB | 0 |
| R, direct formula | 372 | 145 s | 497 s | 24× | 238 s | 53× | 251 s | 52× | 429 MB | 0 |
| R + Python hybrid | 372 | 302 s | 822 s | 14× | 36.2 s | 351× | 896 s | 15× | 519 MB | 0 |
| R + Rust hybrid | 372 | 83.2 s | 281 s | 42× | 33.6 s | 378× | 48.9 s | 269× | 329 MB | 0 |
| Python (NumPy) | 372 | 37.5 s | 130 s | 91× | 76.9 s | 165× | 107 s | 123× | 120 MB | 0 |
| Python (Numba, compiled) | 372 | 59.6 s | 185 s | 64× | 29.4 s | 432× | 154 s | 86× | 187 MB | 0 |
| Rust | 372 | 11.4 s | 31.3 s | 378× | 15.0 s | 844× | 15.4 s | 855× | 28 MB | 0 |

- **Time on the clock**: from submission to the end of the last job, with 4 jobs running at a time (the same for every arm).
- **CPU time, all jobs**: what a cluster would charge. It includes starting R or Python in every job, reading the input and writing the results.
- **Analysis time only**: the curve, the draws, the replicates and the limits, from each arm's own time log. It leaves out start-up, reading and writing, so it is the best measure of the method itself.
- **Analysis + set-up**: the same plus each job's start-up on the arm's own clock: loading the code, starting Python inside R (about 3 seconds per job for R + Python), compiling or loading the Numba kernel, and the per-task checks and grouping of the hybrids. It is the fairer figure for the two hybrids.

### 2. Analysis time by workload

Seconds for one task (median over the tasks of the workload), start-up and file reading and writing left out.

| Arm | Dummy data | SJLIFE (2017 cohort files) | Hodgkin lymphoma (2016 cohort files) |
|---|---|---|---|
| R base case: MCCfunctions_Revised.R, unchanged | 1,201 s (1.0×) | 79.1 s (1.0×) | 20.7 s (1.0×) |
| R, direct formula | 5.45 s (220×) | 1.36 s (70×) | 421 ms (46×) |
| R + Python hybrid | 1.10 s (1,097×) | 505 ms (210×) | 65 ms (379×) |
| R + Rust hybrid | 837 ms (1,435×) | 404 ms (251×) | 64 ms (387×) |
| Python (NumPy) | 1.21 s (996×) | 350 ms (274×) | 134 ms (137×) |
| Python (Numba, compiled) | 637 ms (1,886×) | 238 ms (410×) | 61 ms (398×) |
| Rust | 454 ms (2,645×) | 131 ms (715×) | 26 ms (807×) |

In brackets: how many times faster than the base case, on the total over the workload's tasks.

### 3. Where each arm spends its time

Seconds summed over all tasks. Start-up is counted once per job.

| Arm | Start-up | Read input | Curve | Draw subjects | Replicates | 95% limits | Write results |
|---|---|---|---|---|---|---|---|
| R base case: MCCfunctions_Revised.R, unchanged | 468 s | 37.4 s | 101 s | in replicates | 3.53 h | in replicates | 4.00 s |
| R, direct formula | 13.2 s | 28.5 s | 39.7 s | 16.0 s | 176 s | 6.01 s | 3.01 s |
| R + Python hybrid | 860 s | 26.8 s | in replicates | 17.1 s | 13.6 s | 5.50 s | 1.94 s |
| R + Rust hybrid | 15.3 s | 24.5 s | in replicates | 14.1 s | 13.2 s | 6.33 s | 2.12 s |
| Python (NumPy) | 30.0 s | 707 ms | 367 ms | 17.0 s | 59.2 s | 405 ms | 614 ms |
| Python (Numba, compiled) | 124 s | 936 ms | 384 ms | 16.8 s | 11.8 s | 412 ms | 475 ms |
| Rust | 346 ms | 523 ms | 71 ms | in replicates | 14.9 s | 77 ms | 579 ms |

- **Start-up**: loading the code and its packages, once per job; for the R + Python arm it includes starting Python inside R, and for the Numba arms loading the compiled kernel.
- For the two hybrids, "Replicates" is the call into the Python or Rust kernel, which also computes the curve.
- These are the arms' own clocks. They do not include starting the R, Python or Rust program itself or the scheduler's wrapper; the CPU times in section 1 do.

#### The base case, profiled

R's sampling profiler on the dummy data, 20 replicates (share of the run time; the parts overlap because a function's share includes what it calls).

| Part of the base case | Share of time |
|---|---|
| `crprep` (expanding the data into weighted rows), all of it | 93% |
|   of which: looking up the censoring and truncation weights (`summary.survfit`) | 22% |
|   of which: fitting the censoring and truncation curves (`survfit`) | 12% |
|   of which: building the expanded rows (`create.wData.omega`) | 11% |
|   of which: scaling the weights within subject (`tapply`) | 11% |
| Weighted Kaplan-Meier on the expanded rows (`weighted_KM_fast`) | 6% |

### 4. All tasks in one job

The same tasks, handed to one process on one core. This removes the cost of starting R or Python once per task, which is most of what the fast arms spend in section 1.

| Arm | Tasks | Time on the clock, one core | CPU time | CPU time with one job per task (section 1) | Most memory |
|---|---|---|---|---|---|
| R, direct formula | 372 | 138 s | 135 s | 497 s | 577 MB |
| R + Python hybrid | 372 | 27.6 s | 25.4 s | 822 s | 732 MB |
| R + Rust hybrid | 372 | 25.1 s | 23.9 s | 281 s | 641 MB |
| Python (NumPy) | 372 | 62.3 s | 61.4 s | 130 s | 182 MB |
| Python (Numba, compiled) | 372 | 26.5 s | 25.3 s | 185 s | 261 MB |
| Rust | 372 | 13.8 s | 13.1 s | 31.3 s | 31 MB |

### 5. More slots

The same array job with 1, 2, 4 and 8 jobs running at a time. This computer has 4 fast cores and 4 slower ones, so 8 slots cannot give 8 times. Where the CPU time rises with the number of slots, the jobs are slowing each other (they share memory and the fast cores).

| Arm | Jobs | Slots | Time on the clock | Faster than 1 slot | CPU time, all jobs | Longest wait in the queue |
|---|---|---|---|---|---|---|
| R base case: MCCfunctions_Revised.R, unchanged | 16 | 1 | 324 s | 1.0× | 300 s | 314 s |
| R base case: MCCfunctions_Revised.R, unchanged | 16 | 2 | 168 s | 1.9× | 315 s | 157 s |
| R base case: MCCfunctions_Revised.R, unchanged | 16 | 4 | 145 s | 2.2× | 448 s | 135 s |
| R base case: MCCfunctions_Revised.R, unchanged | 16 | 8 | 85.6 s | 3.8× | 475 s | 54.7 s |
| R, direct formula | 16 | 1 | 17.2 s | 1.0× | 14.9 s | 16.2 s |
| R, direct formula | 16 | 2 | 9.39 s | 1.8× | 15.7 s | 8.43 s |
| R, direct formula | 16 | 4 | 5.59 s | 3.1× | 17.5 s | 4.60 s |
| R, direct formula | 16 | 8 | 4.57 s | 3.8× | 22.8 s | 3.01 s |

### 6. One job at a time, nothing else running

Sections 1 and 2 ran four jobs at a time for every arm, as a cluster would. On this computer, jobs that run together slow each other (section 5), and the base case, which holds the most memory, is slowed the most. This table repeats the comparison with one job at a time: 33 tasks (1 Dummy data, 16 SJLIFE (2017 cohort files), 16 Hodgkin lymphoma (2016 cohort files)), 100 replicates each. It is the fairest measure of the methods themselves.

| Arm | CPU time, all jobs | Faster than base case (CPU) | Analysis time only | Faster than base case (analysis) | Faster than base case (analysis + set-up) | Analysis: Dummy data | Analysis: SJLIFE (2017 cohort files) | Analysis: Hodgkin lymphoma (2016 cohort files) |
|---|---|---|---|---|---|---|---|---|
| R base case: MCCfunctions_Revised.R, unchanged | 229 s | 1.0× | 187 s | 1.0× | 1.0× | 64.1 s (1.0×) | 97.4 s (1.0×) | 25.3 s (1.0×) |
| R, direct formula | 23.0 s | 10.0× | 5.30 s | 35× | 34× | 491 ms (131×) | 2.93 s (33×) | 1.89 s (13×) |
| R + Python hybrid | 54.5 s | 4.2× | 1.07 s | 175× | 3.3× | 90 ms (713×) | 652 ms (149×) | 328 ms (77×) |
| R + Rust hybrid | 19.0 s | 12× | 953 ms | 196× | 99× | 82 ms (782×) | 592 ms (165×) | 279 ms (91×) |
| Python (NumPy) | 4.71 s | 49× | 853 ms | 219× | 72× | 104 ms (617×) | 510 ms (191×) | 240 ms (106×) |
| Python (Numba, compiled) | 10.5 s | 22× | 498 ms | 376× | 19× | 52 ms (1,222×) | 344 ms (283×) | 101 ms (250×) |
| Rust | 1.52 s | 151× | 319 ms | 585× | 598× | 44 ms (1,466×) | 224 ms (435×) | 51 ms (492×) |

### 7. More cores for one job (Rust)

One task (dummy: 4,311 subjects) with 10,000 replicates, the replicates shared among the cores of one job (`#BSUB -n`). The results do not depend on the number of cores: each replicate has its own seed.

| Cores | Replicates | Faster than 1 core | Whole job, time on the clock | CPU time | Most memory |
|---|---|---|---|---|---|
| 1 | 4.16 s | 1.0× | 4.42 s | 4.34 s | 247 MB |
| 2 | 2.12 s | 2.0× | 2.38 s | 4.38 s | 248 MB |
| 4 | 1.13 s | 3.7× | 1.37 s | 4.54 s | 250 MB |
| 8 | 706 ms | 5.9× | 945 ms | 5.36 s | 251 MB |

### 8. The base case's own two engines

`MCCfunctions_Revised.R` has a fast engine (the base case here) and a reference engine (`km_engine = "survfit"`). Replicates stage, 100 replicates per task:

| Workload | Tasks | Fast engine (base case) | Reference engine (survfit) | Fast engine is faster by |
|---|---|---|---|---|
| Dummy data | 1 | 162 s | 197 s | 1.2× |
| SJLIFE (2017 cohort files) | 21 | 340 s | 364 s | 1.1× |

### 9. An analysis the size of the 2017 paper (an estimate, not a measurement)

The 2017 paper estimated the burden of 168 conditions, in 10 imputed data sets, for two grade ranges: 3,360
analyses of all 5,522 survivors, each with its bootstrap. The diagnosis groups repeat this on parts of the same
cohort, which roughly doubles the work.

| | Per analysis, measured on the 21 SJLIFE test tasks (1,000 replicates) | 3,360 analyses | With the diagnosis groups (about twice) |
|---|---|---|---|
| R base case | 107 s | about 100 hours of CPU time | about 8 days of CPU time |
| Rust arm | 0.18 s | about 10 minutes | about 20 minutes |

What this rests on: the 21 test conditions (1 to 698 events each) stand for all 168; the times are those of
section 2 (four jobs at a time on this laptop); a cluster's processors differ. Conditions with more events cost
more in every arm. The header of the R file says the version before November 2026 was about half as fast as the
base case; that earlier file was not among the files supplied and was not timed.

### Reading these numbers

- **Repeated runs differ by about 15%.** The solo analysis total for the Rust arm was 0.277, 0.289, 0.321 and 0.319 s in four runs of the same tasks (683×, 675×, 590× and 585× the base case); the verifier's fresh timings agreed within that range. Treat ratios to two significant figures at most.
- **One computer.** Everything was timed on one laptop. The ratios between arms should carry over to a cluster
  better than the seconds do.
- **Jobs that run together slow each other here.** Sections 1 to 4 ran four jobs at a time. Section 6 repeats the
  comparison with one job at a time. Use section 6 for "how much faster is the method" and section 1 for "what
  would an array job cost".
- **The base case was not alone for all of its main run.** For about the first 30 of its 57 minutes, short tests
  of the other arms were run on the same computer. Section 6 was run with nothing else running.
- **What "analysis time" counts.** For every arm: the full-data curve, the subject draws, the replicates and the
  95% limits. For the base case, `MCC_boot_fast()` computes the full-data curve inside the replicates; the
  benchmark also called `MCC()` once more for its own log, and that repeat (3%) is not counted. The hybrids
  load the other language once per job (about 3 seconds for Python, 0.04 s for Rust); that is counted under
  start-up, not analysis. The fast arms skip checks the base case makes on its weighted intervals; none of
  the 372 tasks triggered one.
- **Start-up decides the cost of small jobs.** Once the analysis takes a fraction of a second, starting R or
  Python in every job costs more than the analysis (compare sections 1 and 4). With the fast arms, put many
  tasks in one job.
- **Time on the clock for an array job cannot go below its longest job** (section 5: one of the 16 tasks takes
  far longer than the others).
- **Not measured:** the St. Jude cluster itself; the original pre-revision R code; data sets larger than 5,522
  subjects; the papers' permutation tests and regression models, which are separate code.

# D. Reproducibility report

## Cumulative burden: reproducibility report

Made by `bench/report.py` on 2026-12-17. The per-task numbers are in `results/reproducibility/`.

### What is compared

The reference is the R base case, `r/MCCfunctions_Revised.R`, unchanged (fast engine, `grid = "original"`, seeds `b + 2016`). For every task, each arm's result is set against it:

- **Time points**: the times of the curve must be the same numbers, bit for bit.
- **Curve**: the full-data cumulative burden at every time point.
- **Replicates**: every bootstrap replicate curve at every time point. This can only agree if the arm drew the same subjects as R in every replicate.
- **95% limits**: the lower and upper limits at every time point.

Differences are absolute, in events per person. "Relative" divides the largest of the curve, replicate and limit differences by the largest value of the curve. Double-precision arithmetic carries about 16 significant digits, so differences near 1e-13 or smaller are rounding, from adding the same numbers in a different order.

- Computer: Apple M3, 8 cores (4 performance, 4 efficiency), 16 GB memory, Darwin 27.2.0
- R version 4.5.3 (2026-03-11) ; mstate 0.3.3 ; survival 3.8.12 ; cmprsk 2.2.12 ; reticulate 1.47.0
- Python 3.12.16 ; NumPy 2.5.5 ; Numba 0.68.1
- rustc 1.100.1 (20ddd0171 2026-11-25)

### 1. Each arm against the R base case (estimator = "baseline")

| Arm | Workload | Tasks compared | Replicate values compared | Time points identical | Curve | Replicates | 95% limits | Relative |
|---|---|---|---|---|---|---|---|---|
| R, direct formula | Dummy data | 1 of 1 | 1,604,000 | all | 1.0e-13 | 1.5e-12 | 6.4e-13 | 1.1e-12 |
| R, direct formula | SJLIFE (2017 cohort files) | 21 of 21 | 1,612,000 | all | 7.0e-12 | 1.1e-11 | 1.4e-12 | 2.0e-11 |
| R, direct formula | Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 14,556,000 | all | 2.1e-14 | 1.9e-13 | 6.1e-14 | 5.1e-13 |
| R + Python hybrid | Dummy data | 1 of 1 | 1,604,000 | all | 1.0e-13 | 1.5e-12 | 6.4e-13 | 1.1e-12 |
| R + Python hybrid | SJLIFE (2017 cohort files) | 21 of 21 | 1,612,000 | all | 7.0e-12 | 1.1e-11 | 1.4e-12 | 2.0e-11 |
| R + Python hybrid | Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 14,556,000 | all | 2.1e-14 | 1.9e-13 | 6.1e-14 | 5.1e-13 |
| R + Rust hybrid | Dummy data | 1 of 1 | 1,604,000 | all | 1.0e-13 | 1.5e-12 | 6.4e-13 | 1.1e-12 |
| R + Rust hybrid | SJLIFE (2017 cohort files) | 21 of 21 | 1,612,000 | all | 7.0e-12 | 1.1e-11 | 1.4e-12 | 2.0e-11 |
| R + Rust hybrid | Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 14,556,000 | all | 2.1e-14 | 1.9e-13 | 6.1e-14 | 5.1e-13 |
| Python (NumPy) | Dummy data | 1 of 1 | 1,604,000 | all | 1.0e-13 | 1.5e-12 | 6.4e-13 | 1.1e-12 |
| Python (NumPy) | SJLIFE (2017 cohort files) | 21 of 21 | 1,612,000 | all | 7.0e-12 | 1.1e-11 | 1.4e-12 | 2.0e-11 |
| Python (NumPy) | Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 14,556,000 | all | 2.1e-14 | 1.9e-13 | 6.1e-14 | 5.1e-13 |
| Python (Numba, compiled) | Dummy data | 1 of 1 | 1,604,000 | all | 1.0e-13 | 1.5e-12 | 6.4e-13 | 1.1e-12 |
| Python (Numba, compiled) | SJLIFE (2017 cohort files) | 21 of 21 | 1,612,000 | all | 7.0e-12 | 1.1e-11 | 1.4e-12 | 2.0e-11 |
| Python (Numba, compiled) | Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 14,556,000 | all | 2.1e-14 | 1.9e-13 | 6.1e-14 | 5.1e-13 |
| Rust | Dummy data | 1 of 1 | 1,604,000 | all | 1.0e-13 | 1.5e-12 | 6.4e-13 | 1.1e-12 |
| Rust | SJLIFE (2017 cohort files) | 21 of 21 | 1,612,000 | all | 7.0e-12 | 1.1e-11 | 1.4e-12 | 2.0e-11 |
| Rust | Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 14,556,000 | all | 2.1e-14 | 1.9e-13 | 6.1e-14 | 5.1e-13 |
| R, direct formula | Edge cases | 9 of 9 | 66,600 | all | 2.2e-15 | 3.0e-14 | 4.4e-15 | 1.2e-14 |
| R + Python hybrid | Edge cases | 9 of 9 | 66,600 | all | 2.2e-15 | 3.0e-14 | 4.4e-15 | 1.2e-14 |
| R + Rust hybrid | Edge cases | 9 of 9 | 66,600 | all | 2.2e-15 | 3.0e-14 | 4.4e-15 | 1.2e-14 |
| Python (NumPy) | Edge cases | 9 of 9 | 66,600 | all | 2.2e-15 | 3.0e-14 | 4.4e-15 | 1.2e-14 |
| Python (Numba, compiled) | Edge cases | 9 of 9 | 66,600 | all | 2.2e-15 | 3.0e-14 | 4.4e-15 | 1.2e-14 |
| Rust | Edge cases | 9 of 9 | 66,600 | all | 2.2e-15 | 3.0e-14 | 4.4e-15 | 1.2e-14 |

#### Against the base case's reference engine

`MCCfunctions_Revised.R` also has a reference engine (`km_engine = "survfit"`), which uses `survival::survfit` on the expanded rows. It is slower, so it was run with 100 replicates on the dummy and SJLIFE tasks; the first 100 replicates of each arm are compared with it. The first row is the base case's fast engine against its own reference engine, which shows how closely the base case agrees with itself.

| Arm | Workload | Tasks | Replicate values compared | Time points identical | Curve | Replicates | Relative |
|---|---|---|---|---|---|---|---|
| R base case, fast engine | Dummy data | 1 | 160,400 | all | 1.0e-13 | 6.8e-13 | 5.2e-13 |
| R base case, fast engine | SJLIFE (2017 cohort files) | 21 | 161,200 | all | 7.0e-12 | 8.7e-12 | 1.7e-11 |
| R, direct formula | Dummy data | 1 | 160,400 | all | 1.2e-15 | 6.0e-15 | 4.6e-15 |
| R, direct formula | SJLIFE (2017 cohort files) | 21 | 161,200 | all | 4.4e-16 | 1.2e-15 | 1.2e-13 |
| R + Python hybrid | Dummy data | 1 | 160,400 | all | 1.2e-15 | 6.0e-15 | 4.6e-15 |
| R + Python hybrid | SJLIFE (2017 cohort files) | 21 | 161,200 | all | 4.4e-16 | 1.2e-15 | 1.2e-13 |
| R + Rust hybrid | Dummy data | 1 | 160,400 | all | 1.2e-15 | 6.0e-15 | 4.6e-15 |
| R + Rust hybrid | SJLIFE (2017 cohort files) | 21 | 161,200 | all | 4.4e-16 | 1.2e-15 | 1.2e-13 |
| Python (NumPy) | Dummy data | 1 | 160,400 | all | 1.2e-15 | 6.0e-15 | 4.6e-15 |
| Python (NumPy) | SJLIFE (2017 cohort files) | 21 | 161,200 | all | 4.4e-16 | 1.2e-15 | 1.2e-13 |
| Python (Numba, compiled) | Dummy data | 1 | 160,400 | all | 1.2e-15 | 6.0e-15 | 4.6e-15 |
| Python (Numba, compiled) | SJLIFE (2017 cohort files) | 21 | 161,200 | all | 4.4e-16 | 1.2e-15 | 1.2e-13 |
| Rust | Dummy data | 1 | 160,400 | all | 1.2e-15 | 6.0e-15 | 4.6e-15 |
| Rust | SJLIFE (2017 cohort files) | 21 | 161,200 | all | 4.4e-16 | 1.2e-15 | 1.2e-13 |

### 2. The fast arms against each other

Each fast arm against the Rust arm. A difference of 0 means the two wrote the same numbers to the last bit.

| Arm | Workload | Tasks | Replicate values compared | Curve | Replicates | 95% limits |
|---|---|---|---|---|---|---|
| R, direct formula | dummy, SJLIFE, Hodgkin lymphoma | 372 | 17,772,000 | 0 | 0 | 0 |
| R + Python hybrid | dummy, SJLIFE, Hodgkin lymphoma | 372 | 17,772,000 | 0 | 0 | 0 |
| R + Rust hybrid | dummy, SJLIFE, Hodgkin lymphoma | 372 | 17,772,000 | 0 | 0 | 0 |
| Python (NumPy) | dummy, SJLIFE, Hodgkin lymphoma | 372 | 17,772,000 | 0 | 0 | 0 |
| Python (Numba, compiled) | dummy, SJLIFE, Hodgkin lymphoma | 372 | 17,772,000 | 0 | 0 | 0 |
| R, direct formula | edge cases | 9 | 66,600 | 0 | 0 | 0 |
| R + Python hybrid | edge cases | 9 | 66,600 | 0 | 0 | 0 |
| R + Rust hybrid | edge cases | 9 | 66,600 | 0 | 0 | 0 |
| Python (NumPy) | edge cases | 9 | 66,600 | 0 | 0 | 0 |
| Python (Numba, compiled) | edge cases | 9 | 66,600 | 0 | 0 | 0 |

### 3. The two estimators

`estimator = "baseline"` reproduces the R base case. `estimator = "aj"` is the Aalen-Johansen estimator with delayed entry. They differ where an event and a censoring fall at the same time: the base case still counts the subject with the event in the risk set of that censoring; Aalen-Johansen has already removed it. The table shows how far apart the two are on the test data. The difference is not bounded: it grows with the number of ties (0.15% in a made-up data set with half-year ages, 28% in a stress case built to be all ties).

| Workload | Tasks compared | Tasks where the curves differ | Largest difference, curve | Largest difference, 95% limits | Largest relative difference | As a percentage |
|---|---|---|---|---|---|---|
| Dummy data | 1 of 1 | 1 | 8.2e-05 | 7.6e-05 | 6.3e-05 | 0.0063% |
| SJLIFE (2017 cohort files) | 21 of 21 | 21 | 1.1e-04 | 1.2e-04 | 2.4e-04 | 0.0241% |
| Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 324 | 1.7e-04 | 1.4e-03 | 3.6e-04 | 0.0358% |

`estimator = "aj"` was checked against `survival::survfit` (which shares no code with the arms) on 101 tasks and 146,331 time points: largest difference 3.6e-15 (`results/reproducibility/aj_estimator_vs_survival_package.csv`).

#### Near-tied times

With delayed entry the base case reads its times through `survival::survfit`, which treats two times as equal if they are closer than about 1.5e-8 times the mean of the times (at least 1.5e-8). The fast arms use the times as given, so the two can differ when times are close but not equal. Each fast arm counts pairs of distinct times within twice that tolerance and warns. This is a heuristic, not a proof: the base case applies the rule to shifted times and to every bootstrap resample, which can differ from the full data (the verification built inputs where the count was 0 and the results differed). In the 372 full tasks the count was above zero in 0: with ages computed from dates, two different dates are at least a day (0.0027 years) apart. Section 4 shows what happens on inputs that do contain near ties; `bench/spot_check.sh` runs the base case against a fast arm on a few tasks of any data set.

### 4. Inputs that break assumptions

`tests/test_robustness.py` runs every arm on 35 small inputs (`data/workloads/robust`): near-tied times, a single subject, ids that differ only by spaces or contain commas, negative or infinite times, disjoint risk intervals, and others, most of them found by the independent verification (part E of the appendix). The property tested, on these inputs only: **an arm never returns a result that is malformed, never crashes, and never differs from the base case unless it warned about near-tied times**. "errors" means the arm refused the input with a message; "differs (flagged)" means it gave a different number but reported near-tied times; "no reference" means the base case itself stops, so there is nothing to compare with. The test passes when no cell is "differs" without a flag, "malformed" or "crash".

| input | what | base case | r_direct | r_python | r_rust | python_numpy | python_numba | rust |
|---|---|---|---|---|---|---|---|---|
| days_shift_rounds_away | ages in days: crprep's tie-breaking shift of 2e-13 is lost in floating point | ok | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| years_exact_ties | exact ties on a years scale (the intended tie rule) | ok | matches | matches | matches | matches | matches | matches |
| chain_near | three times in a chain of near ties | 20 of 100 replicates fail | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| days_event_at_entry_merge | ages in days, an event at entry that the base case merges with the entry | stops: Execution halted | no reference | no reference | no reference | no reference | no reference | no reference |
| days_event_at_entry_conservative | ages in days, one very large age: the guard warns although nothing is merged | 40 of 100 replicates fail | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| replicate_hazard | 1,249 subjects: weights near 1e307 overflow the base case's sums in one resample | 18 of 100 replicates fail | errors | errors | errors | errors | errors | errors |
| reciprocal_overflow | 1,034 subjects: a weight of 1e-310 makes a reciprocal overflow | 15 of 100 replicates fail | errors | errors | errors | errors | errors | errors |
| risk_sum_overflow | 1,030 subjects: the base case's risk sums overflow on the full data | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| risk_sum_overflow2 | 1,027 subjects: a similar entry pattern that does not overflow | 45 of 100 replicates fail | errors | errors | errors | errors | errors | errors |
| inactive_invalid_order | a record whose entry is after its exit, in a later order that has no events | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| sparse_origin_bins | few subjects at risk at the late event times | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| close_entry | an entry 1e-8 before an exit (near tie) | 21 of 100 replicates fail | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| entry_censor | a censoring exactly at entry | ok | matches | matches | matches | matches | matches | matches |
| entry_event | an event exactly at entry | ok | matches | matches | matches | matches | matches | matches |
| entry_exit_cross | a subject whose entry is at the same time as the exit of other subjects | 16 of 100 replicates fail | matches | matches | matches | matches | matches | matches |
| gaps_and_death | disjoint risk intervals | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| grid_collisions | event times that collapse onto one grid point | ok | matches | matches | matches | matches | matches | matches |
| infinite_time | an infinite time | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| missing_time | a missing time | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| nodelay_negatives | negative times without delayed entry | ok | errors | errors | errors | errors | errors | errors |
| numeric_like_interleaved | ids that look like numbers, rows interleaved | ok | matches | matches | matches | matches | matches | matches |
| post_death_event | an event recorded after the subject's death | ok | matches | matches | matches | matches | matches | matches |
| pre_entry | records before entry | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| quoted_id | a quoted id containing a comma | ok | matches | matches | matches | matches | matches | matches |
| single_subject | one subject | ok | matches | matches | matches | matches | matches | matches |
| split_exit | an exit 1e-8 after another exit (near tie) | 5 of 100 replicates fail | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| tiny_interval | an interval of length 1e-8 (near tie) | stops: Execution halted | no reference | no reference | no reference | no reference | no reference | no reference |
| two_first_ids | two distinct numeric-looking text ids | ok | matches | matches | matches | matches | matches | matches |
| two_tied_events | two events of one subject at the same time | ok | matches | matches | matches | matches | matches | matches |
| whitespace_id | ids that differ only by spaces | ok | matches | matches | matches | matches | matches | matches |
| zero_entry_selected_order | delayed entry in the data but not in the order with the events | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| bootstrap_only_tie | a pair of times that is a near tie only in some bootstrap resamples | ok | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| shifted_reverse_pair | a pair of times that is a near tie only after survival's own time shifts | 2 of 100 replicates fail | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| order_loses_delayed | an event order whose only subject with a non-zero entry is missing from some resamples | 23 of 100 replicates fail | matches | matches | matches | matches | matches | matches |
| undefined_tail | a later event whose weights are undefined | stops: Execution halted | errors | errors | errors | errors | errors | errors |

### 5. What the checks cover, and what they do not

Covered:

- 372 tasks from three sources (the dummy data; the 2017 SJLIFE cohort file with 21 conditions; the 2016 Hodgkin
  lymphoma cohort with ten imputations, two grade ranges and up to 21 conditions), 9 made-up edge cases and 20
  tiny inputs that break assumptions (section 4). The edge cases cover: no delayed entry, heavy ties, events at
  the entry time, up to 8 events per subject, no competing events, every subject ending in a competing event, a
  single event, no event at all, text ids.
- The subject draws. The Python and Rust arms regenerate R's draws (`set.seed(b + 2016)`,
  `sample(uid, replace = TRUE)`); the three R arms let R draw. The independent verification compared 40 complete
  draw streams (four seeds, ten sizes up to 70,000 subjects) between R, Python and Rust: all identical.
- No bootstrap replicate failed in the base case on any of the 372 tasks, and none failed in any arm.
- The comparison tool itself (`tests/test_compare.py`): it passes good runs and fails each of the bad ones in its 28 tests.

Not covered:

- **The papers' own analysis files.** The Hodgkin lymphoma and SJLIFE tasks were assembled for this test from
  the cohort files by the rules in `data/build_test_data.py`. They are realistic, not the published analysis:
  summed over conditions, the Hodgkin lymphoma test set gives 403.5 events per 100 survivors at age 50 for
  grades 1-5 and 90.9 for grades 3-5 (mean of the ten imputations), against the published 430.6 (95% CI 380.7
  to 480.6) and 100.8 (77.3 to 124.3). Comparing with the published tables needs the original analysis files.
- **`grid = "union"`** (the default of the older `SCI_95CI()` wrapper) and **`type = "MCC"`** (`MCC_eq()`): the
  fast arms implement `grid = "original"` and `type = "SCI"`, the defaults of `MCC()`.
- **Other computers.** One laptop (Apple M3, macOS). The same checks should be run once on the cluster's
  compute nodes; `bash bench/run_benchmarks.sh edge check` takes about a minute there.
- **Inputs with more than about 15 significant digits.** The test inputs have at most 12 and are read as the
  same numbers by R, Python and Rust (checked on the dummy data). Longer decimals can be read differently by R.
- **Times that are close but not equal** (next section) and **inputs the base case itself rejects or cannot
  evaluate.**

### 6. Findings about the base case

1. **How the base case treats tied and near-tied times.** With delayed entry, the base case's result is not
   exactly the Aalen-Johansen estimate. Two things are involved, and the independent verification showed that
   the first alone does not explain everything:
   - *Exact ties.* `mstate::crprep` moves censoring times by 2e-13 so that events come first at tied times;
     `survival` then treats times that close as equal, which undoes the move. The base case therefore keeps a
     subject with an event at time c in the risk set of a censoring at c. In the test data this changes the
     burden by at most 0.04%; with half-year ages it is 0.15%; in a stress case built to be all ties it is 28%.
   - *Near ties.* `survival::aeqSurv` treats times as equal if they are closer than 1.5e-8 times the mean of the
     times (at least 1.5e-8), whether or not an event and a censoring are involved, and entry times count. The
     fast arms use the times as given. On inputs with near ties (`split_exit`, `close_entry`, `tiny_interval`) the
     arms give different numbers; each arm now counts such pairs and warns, and none occurs in the 372 tasks.

   `Rscript checks/check_tie_rule.R` shows the exact-tie effect on three data sets
   (`results/reproducibility/tie_rule_check.txt`). Which rule is intended is a decision for the method's owners;
   every fast arm offers both (`estimator = "baseline"` or `"aj"`). The `"aj"` estimator was compared with
   `survival::survfit` on the 381 test tasks and agrees to 3.6e-15 (also reproduced by the verifier).
2. **`mstate::crprep` as installed gives wrong weights with the current `survival` package** (mstate 0.3.3,
   survival 3.8.12): 0.536 where the corrected version gives 0.649 on the dummy data, and the value changes
   with the order of the rows (0.500 after permuting the rows). The verifier found that two separate re-indexing
   steps in `crprep` are wrong, and both have to be removed (one alone gives 0.704 or 0.452);
   `MCCfunctions_Revised.R` removes both in its own copy. Other code that calls `crprep` directly with delayed
   entry should be checked. The finding applies to these package versions; older `survival` releases were not tried.
3. **The base case's fast engine and its reference engine differ by up to 1e-11** at the oldest ages, where few
   people remain at risk (section 1, second table). This is rounding in the fast engine (it subtracts two large
   running totals) and has no practical effect. The fast arms agree with the reference engine to 6e-15.
4. **The base case stops, or gives a result that is not defined, on some inputs.** `MCC_boot_fast()` stops at the
   first failed replicate by default; the benchmark runs it with `on_error = "skip"`. It also stops when the
   data have delayed entry but the event-bearing order has none (`zero_entry_selected_order`), and on disjoint
   risk intervals or intervals of length 1e-8. The fast arms either refuse such inputs with a message or return
   a finite result; in both cases they are listed in section 4.

The R file's comments name mstate 0.3.7. The newest release on CRAN and on GitHub is 0.3.3, which is what was
used; the file's own check of the `crprep` source passed with it.

### 7. Defects found in this project by the independent verification

The verification (part E of the appendix) was done by a separate AI agent (OpenAI gpt-6.2-sol) that was given the
claims and the code but not the builder's reasoning, in three rounds: before and after the first set of fixes, and after the second. (The last fixes, listed below as the third round, have not been re-checked by the verifier.) It
confirmed the main results and found these defects. The builder's response, finding by finding, is
`docs/verification/builder-response.md`; in short:

| Finding | Status |
|---|---|
| The comparison tool could pass incomplete, non-finite, malformed or wrong-limit results | Fixed for every case the verifier listed; 28 tests (`tests/test_compare.py`). The tool now also recomputes each run's limits from its replicates, checks the time log's success count, rejects decreasing or negative burdens and duplicate task names. It is a regression check, not a proof |
| A zero denominator gave `Inf` in Python and `NaN` elsewhere; `Inf` was not a failure; failed replicates were left partly filled | Fixed: a replicate with any non-finite value fails as a whole in every arm; a non-finite curve is an error |
| Standalone Rust merged IDs that differ only by spaces and failed on quoted IDs | Fixed; IDs with line breaks inside quotes are refused with a message |
| Negative, infinite or missing times and invalid causes were accepted by some arms | Rejected by all fast arms (the base case itself computes negative times when there is no delayed entry) |
| The R arms refused a single subject; Python accepted malformed weights | Fixed |
| Python's shared random-number generator was not safe for concurrent use | Fixed (one generator per thread); no benchmark ran Python concurrently |
| An empty set of event times caused a panic in Rust and an empty result in Python; an order with events but no entry time gave a number where the base case stops | An error in every arm |
| Near-tied times gave different results without notice | **Partly fixed**: counted and warned (`near_ties`: distinct ages closer than the largest tolerance `aeqSurv` could use, and ages so large, about 2,000 or more, that `crprep`'s tie-breaking shift is lost). It is a guard, not a proof, and it is cautious on some inputs. The third-round fixes have not been re-checked by the verifier. For new data use `bench/spot_check.sh` and keep ages in years |
| In a bootstrap resample an order with events can have no subject with a non-zero entry time, and the base case's `crprep` then fails | Reproduced in every arm (the replicate fails) |
| The "time points identical" wording and the edge-case tolerance mixed absolute and relative differences; the base case's timing counted a repeated full-data curve | Corrected |
| Index widths, scale, and the base case's own unsupported inputs | Not changed. Guards at 2^31 rows were added; the base case is unchanged |

# E. Run on the St. Jude cluster

The same tasks, run as LSF jobs on the cluster (queue `short`, compute nodes with RHEL 8). The reports are those of parts C and D, built from the cluster's run logs by the same code. The "Computer" line names the node that built the report, not the nodes that ran the jobs. "Time on the clock" includes the time jobs waited in the queue.

## Cumulative burden: computational efficiency report

Made by `bench/report.py` on 2026-12-16 from the time logs in `results/time_logs/`.

### What was run

- Computer: x86_64, 64 cores, Linux 4.18.0-553.144.1.el8_10.x86_64
- R version 4.5.3 (2026-03-11) ; mstate 0.3.3 ; survival 3.8.12 ; cmprsk 2.2.12 ; reticulate 1.47.0
- Python 3.12.16 ; NumPy 2.5.5 ; Numba 0.68.1
- rustc 1.100.1 (20ddd0171 2026-11-25)

One task is one data set in the shape `MCC()` takes (one condition, one imputation, one grade range): the curve, the bootstrap replicates and the 95% limits.

| Workload | Tasks | Subjects per task | Events per task | Bootstrap replicates |
|---|---|---|---|---|
| Dummy data | 1 | 4,311 | 1,693 to 1,693 | 1,000 |
| SJLIFE (2017 cohort files) | 21 | 5,522 | 1 to 698 | 1,000 |
| Hodgkin lymphoma (2016 cohort files) | 350 | 670 | 1 to 361 | 1,000 |

All arms ran the same tasks as LSF jobs on the St. Jude cluster (`bench/hpc/submit.sh`, `short` queue). The scheduler's summary of every job gives the time on the clock, the CPU time and the most memory held. "Time on the clock" includes the wait for a free slot, which varies from run to run. In this report "this computer" means a cluster compute node.

### 1. Every task, one task per array job

| Arm | Jobs | Time on the clock | CPU time, all jobs | Faster than base case (CPU) | Analysis time only | Faster than base case (analysis) | Analysis + set-up | Faster than base case (analysis + set-up) | Most memory, one job | Failed jobs |
|---|---|---|---|---|---|---|---|---|---|---|
| R base case: MCCfunctions_Revised.R, unchanged | 372 | 1,308 s | 4.41 h | 1.0× | 4.27 h | 1.0× | 4.38 h | 1.0× | 505 MB | 0 |
| R, direct formula | 372 | 36.0 s | 412 s | 38× | 274 s | 56× | 276 s | 57× | 160 MB | 0 |
| R + Python hybrid | 372 | 83.0 s | 1,249 s | 13× | 67.3 s | 229× | 3,337 s | 4.7× | 331 MB | 0 |
| R + Rust hybrid | 372 | 108 s | 197 s | 81× | 49.5 s | 311× | 55.5 s | 285× | 163 MB | 0 |
| Python (NumPy) | 372 | 136 s | 241 s | 66× | 149 s | 103× | 197 s | 80× | 84 MB | 0 |
| Python (Numba, compiled) | 372 | 162 s | 295 s | 54× | 51.1 s | 301× | 222 s | 71× | 83 MB | 0 |
| Rust | 372 | 191 s | 55.9 s | 284× | 20.1 s | 766× | 20.2 s | 781× | 25 MB | 0 |

- **Time on the clock**: from submission to the end of the last job, with 139 jobs running at a time (the same for every arm).
- **CPU time, all jobs**: what a cluster would charge. It includes starting R or Python in every job, reading the input and writing the results.
- **Analysis time only**: the curve, the draws, the replicates and the limits, from each arm's own time log. It leaves out start-up, reading and writing, so it is the best measure of the method itself.
- **Analysis + set-up**: the same plus each job's start-up on the arm's own clock: loading the code, starting Python inside R (about 3 seconds per job for R + Python), compiling or loading the Numba kernel, and the per-task checks and grouping of the hybrids. It is the fairer figure for the two hybrids.

### 2. Analysis time by workload

Seconds for one task (median over the tasks of the workload), start-up and file reading and writing left out.

| Arm | Dummy data | SJLIFE (2017 cohort files) | Hodgkin lymphoma (2016 cohort files) |
|---|---|---|---|
| R base case: MCCfunctions_Revised.R, unchanged | 1,299 s (1.0×) | 98.8 s (1.0×) | 25.3 s (1.0×) |
| R, direct formula | 5.52 s (235×) | 1.41 s (75×) | 464 ms (49×) |
| R + Python hybrid | 1.49 s (870×) | 826 ms (120×) | 108 ms (261×) |
| R + Rust hybrid | 950 ms (1,367×) | 443 ms (240×) | 98 ms (305×) |
| Python (NumPy) | 2.20 s (591×) | 542 ms (200×) | 237 ms (85×) |
| Python (Numba, compiled) | 936 ms (1,388×) | 318 ms (334×) | 105 ms (270×) |
| Rust | 732 ms (1,775×) | 171 ms (600×) | 30 ms (766×) |

In brackets: how many times faster than the base case, on the total over the workload's tasks.

### 3. Where each arm spends its time

Seconds summed over all tasks. Start-up is counted once per job.

| Arm | Start-up | Read input | Curve | Draw subjects | Replicates | 95% limits | Write results |
|---|---|---|---|---|---|---|---|
| R base case: MCCfunctions_Revised.R, unchanged | 401 s | 1.93 s | 75.0 s | in replicates | 4.27 h | in replicates | 3.92 s |
| R, direct formula | 1.84 s | 5.80 s | 48.4 s | 22.5 s | 194 s | 8.53 s | 5.90 s |
| R + Python hybrid | 3,270 s | 4.74 s | in replicates | 24.0 s | 34.3 s | 8.91 s | 5.82 s |
| R + Rust hybrid | 6.00 s | 4.16 s | in replicates | 22.5 s | 18.1 s | 8.92 s | 4.81 s |
| Python (NumPy) | 47.8 s | 4.22 s | 649 ms | 31.3 s | 117 s | 266 ms | 2.11 s |
| Python (Numba, compiled) | 171 s | 3.11 s | 667 ms | 31.5 s | 18.7 s | 267 ms | 6.56 s |
| Rust | 129 ms | 3.46 s | 131 ms | in replicates | 19.8 s | 136 ms | 45.1 s |

- **Start-up**: loading the code and its packages, once per job; for the R + Python arm it includes starting Python inside R, and for the Numba arms loading the compiled kernel.
- For the two hybrids, "Replicates" is the call into the Python or Rust kernel, which also computes the curve.
- These are the arms' own clocks. They do not include starting the R, Python or Rust program itself or the scheduler's wrapper; the CPU times in section 1 do.

### 4. All tasks in one job

The same tasks, handed to one process on one core. This removes the cost of starting R or Python once per task, which is most of what the fast arms spend in section 1.

| Arm | Tasks | Time on the clock, one core | CPU time | CPU time with one job per task (section 1) | Most memory |
|---|---|---|---|---|---|
| R, direct formula | 372 | 207 s | 200 s | 412 s | 220 MB |
| R + Python hybrid | 372 | 48.2 s | 40.6 s | 1,249 s | 402 MB |
| R + Rust hybrid | 372 | 40.8 s | 40.1 s | 197 s | 227 MB |
| Python (NumPy) | 372 | 115 s | 114 s | 241 s | 90 MB |
| Python (Numba, compiled) | 372 | 54.4 s | 48.1 s | 295 s | 117 MB |
| Rust | 372 | 19.3 s | 18.9 s | 55.9 s | 26 MB |

### 7. More cores for one job (Rust)

One task (dummy: 4,311 subjects) with 10,000 replicates, the replicates shared among the cores of one job (`#BSUB -n`). The results do not depend on the number of cores: each replicate has its own seed.

| Cores | Replicates | Faster than 1 core | Whole job, time on the clock | CPU time | Most memory |
|---|---|---|---|---|---|
| 1 | 6.86 s | 1.0× | 7.06 s | 7.10 s | 121 MB |
| 2 | 3.48 s | 2.0× | 3.73 s | 7.20 s | 38 MB |
| 4 | 2.10 s | 3.3× | 2.36 s | 7.21 s | 43 MB |
| 8 | 1.08 s | 6.3× | 1.28 s | 7.14 s | 83 MB |

### 9. An analysis the size of the 2017 paper (an estimate, not a measurement)

The 2017 paper estimated the burden of 168 conditions, in 10 imputed data sets, for two grade ranges: 3,360
analyses of all 5,522 survivors, each with its bootstrap. The diagnosis groups repeat this on parts of the same
cohort, which roughly doubles the work.

| | Per analysis, measured on the 21 SJLIFE test tasks (1,000 replicates) | 3,360 analyses | With the diagnosis groups (about twice) |
|---|---|---|---|
| R base case | 107 s | about 100 hours of CPU time | about 8 days of CPU time |
| Rust arm | 0.18 s | about 10 minutes | about 20 minutes |

What this rests on: the 21 test conditions (1 to 698 events each) stand for all 168; the times are those of
section 2 (four jobs at a time on this laptop); a cluster's processors differ. Conditions with more events cost
more in every arm. The header of the R file says the version before November 2026 was about half as fast as the
base case; that earlier file was not among the files supplied and was not timed.

### Reading these numbers

- **Repeated runs differ by about 15%.** The solo analysis total for the Rust arm was 0.277, 0.289, 0.321 and 0.319 s in four runs of the same tasks (683×, 675×, 590× and 585× the base case); the verifier's fresh timings agreed within that range. Treat ratios to two significant figures at most.
- **One computer.** Everything was timed on one laptop. The ratios between arms should carry over to a cluster
  better than the seconds do.
- **Jobs that run together slow each other here.** Sections 1 to 4 ran four jobs at a time. Section 6 repeats the
  comparison with one job at a time. Use section 6 for "how much faster is the method" and section 1 for "what
  would an array job cost".
- **The base case was not alone for all of its main run.** For about the first 30 of its 57 minutes, short tests
  of the other arms were run on the same computer. Section 6 was run with nothing else running.
- **What "analysis time" counts.** For every arm: the full-data curve, the subject draws, the replicates and the
  95% limits. For the base case, `MCC_boot_fast()` computes the full-data curve inside the replicates; the
  benchmark also called `MCC()` once more for its own log, and that repeat (3%) is not counted. The hybrids
  load the other language once per job (about 3 seconds for Python, 0.04 s for Rust); that is counted under
  start-up, not analysis. The fast arms skip checks the base case makes on its weighted intervals; none of
  the 372 tasks triggered one.
- **Start-up decides the cost of small jobs.** Once the analysis takes a fraction of a second, starting R or
  Python in every job costs more than the analysis (compare sections 1 and 4). With the fast arms, put many
  tasks in one job.
- **Time on the clock for an array job cannot go below its longest job** (section 5: one of the 16 tasks takes
  far longer than the others).
- **Not measured:** the St. Jude cluster itself; the original pre-revision R code; data sets larger than 5,522
  subjects; the papers' permutation tests and regression models, which are separate code.

## Cumulative burden: reproducibility report

Made by `bench/report.py` on 2026-12-16. The per-task numbers are in `results/reproducibility/`.

### What is compared

The reference is the R base case, `r/MCCfunctions_Revised.R`, unchanged (fast engine, `grid = "original"`, seeds `b + 2016`). For every task, each arm's result is set against it:

- **Time points**: the times of the curve must be the same numbers, bit for bit.
- **Curve**: the full-data cumulative burden at every time point.
- **Replicates**: every bootstrap replicate curve at every time point. This can only agree if the arm drew the same subjects as R in every replicate.
- **95% limits**: the lower and upper limits at every time point.

Differences are absolute, in events per person. "Relative" divides the largest of the curve, replicate and limit differences by the largest value of the curve. Double-precision arithmetic carries about 16 significant digits, so differences near 1e-13 or smaller are rounding, from adding the same numbers in a different order.

- Computer: x86_64, 64 cores, Linux 4.18.0-553.144.1.el8_10.x86_64
- R version 4.5.3 (2026-03-11) ; mstate 0.3.3 ; survival 3.8.12 ; cmprsk 2.2.12 ; reticulate 1.47.0
- Python 3.12.16 ; NumPy 2.5.5 ; Numba 0.68.1
- rustc 1.100.1 (20ddd0171 2026-11-25)

### 1. Each arm against the R base case (estimator = "baseline")

| Arm | Workload | Tasks compared | Replicate values compared | Time points identical | Curve | Replicates | 95% limits | Relative |
|---|---|---|---|---|---|---|---|---|
| R, direct formula | Dummy data | 1 of 1 | 1,604,000 | all | 8.4e-15 | 4.9e-14 | 2.1e-14 | 3.7e-14 |
| R, direct formula | SJLIFE (2017 cohort files) | 21 of 21 | 1,612,000 | all | 5.0e-13 | 7.6e-13 | 3.8e-13 | 1.5e-12 |
| R, direct formula | Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 14,556,000 | all | 2.6e-15 | 3.3e-14 | 1.0e-14 | 7.0e-14 |
| R + Python hybrid | Dummy data | 1 of 1 | 1,604,000 | all | 8.2e-15 | 4.8e-14 | 2.1e-14 | 3.7e-14 |
| R + Python hybrid | SJLIFE (2017 cohort files) | 21 of 21 | 1,612,000 | all | 5.0e-13 | 7.6e-13 | 3.8e-13 | 1.5e-12 |
| R + Python hybrid | Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 14,556,000 | all | 2.4e-15 | 3.3e-14 | 1.0e-14 | 7.0e-14 |
| R + Rust hybrid | Dummy data | 1 of 1 | 1,604,000 | all | 8.2e-15 | 4.8e-14 | 2.1e-14 | 3.7e-14 |
| R + Rust hybrid | SJLIFE (2017 cohort files) | 21 of 21 | 1,612,000 | all | 5.0e-13 | 7.6e-13 | 3.8e-13 | 1.5e-12 |
| R + Rust hybrid | Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 14,556,000 | all | 2.4e-15 | 3.3e-14 | 1.0e-14 | 7.0e-14 |
| Python (NumPy) | Dummy data | 1 of 1 | 1,604,000 | all | 8.2e-15 | 4.8e-14 | 2.1e-14 | 3.7e-14 |
| Python (NumPy) | SJLIFE (2017 cohort files) | 21 of 21 | 1,612,000 | all | 5.0e-13 | 7.6e-13 | 3.8e-13 | 1.5e-12 |
| Python (NumPy) | Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 14,556,000 | all | 2.4e-15 | 3.3e-14 | 1.0e-14 | 7.0e-14 |
| Python (Numba, compiled) | Dummy data | 1 of 1 | 1,604,000 | all | 8.2e-15 | 4.8e-14 | 2.1e-14 | 3.7e-14 |
| Python (Numba, compiled) | SJLIFE (2017 cohort files) | 21 of 21 | 1,612,000 | all | 5.0e-13 | 7.6e-13 | 3.8e-13 | 1.5e-12 |
| Python (Numba, compiled) | Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 14,556,000 | all | 2.4e-15 | 3.3e-14 | 1.0e-14 | 7.0e-14 |
| Rust | Dummy data | 1 of 1 | 1,604,000 | all | 8.2e-15 | 4.8e-14 | 2.1e-14 | 3.7e-14 |
| Rust | SJLIFE (2017 cohort files) | 21 of 21 | 1,612,000 | all | 5.0e-13 | 7.6e-13 | 3.8e-13 | 1.5e-12 |
| Rust | Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 14,556,000 | all | 2.4e-15 | 3.3e-14 | 1.0e-14 | 7.0e-14 |
| R, direct formula | Edge cases | 9 of 9 | 66,600 | all | 8.9e-16 | 1.2e-14 | 8.9e-16 | 1.2e-14 |
| R + Python hybrid | Edge cases | 9 of 9 | 66,600 | all | 8.9e-16 | 1.1e-14 | 1.8e-15 | 1.2e-14 |
| R + Rust hybrid | Edge cases | 9 of 9 | 66,600 | all | 8.9e-16 | 1.1e-14 | 1.8e-15 | 1.2e-14 |
| Python (NumPy) | Edge cases | 9 of 9 | 66,600 | all | 8.9e-16 | 1.1e-14 | 1.8e-15 | 1.2e-14 |
| Python (Numba, compiled) | Edge cases | 9 of 9 | 66,600 | all | 8.9e-16 | 1.1e-14 | 1.8e-15 | 1.2e-14 |
| Rust | Edge cases | 9 of 9 | 66,600 | all | 8.9e-16 | 1.1e-14 | 1.8e-15 | 1.2e-14 |

### 2. The fast arms against each other

Each fast arm against the Rust arm. A difference of 0 means the two wrote the same numbers to the last bit.

| Arm | Workload | Tasks | Replicate values compared | Curve | Replicates | 95% limits |
|---|---|---|---|---|---|---|
| R, direct formula | dummy, SJLIFE, Hodgkin lymphoma | 372 | 17,772,000 | 1.1e-15 | 3.1e-15 | 2.1e-15 |
| R + Python hybrid | dummy, SJLIFE, Hodgkin lymphoma | 372 | 17,772,000 | 0 | 0 | 0 |
| R + Rust hybrid | dummy, SJLIFE, Hodgkin lymphoma | 372 | 17,772,000 | 0 | 0 | 0 |
| Python (NumPy) | dummy, SJLIFE, Hodgkin lymphoma | 372 | 17,772,000 | 0 | 0 | 0 |
| Python (Numba, compiled) | dummy, SJLIFE, Hodgkin lymphoma | 372 | 17,772,000 | 0 | 0 | 0 |
| R, direct formula | edge cases | 9 | 66,600 | 8.9e-16 | 3.6e-15 | 1.8e-15 |
| R + Python hybrid | edge cases | 9 | 66,600 | 0 | 0 | 0 |
| R + Rust hybrid | edge cases | 9 | 66,600 | 0 | 0 | 0 |
| Python (NumPy) | edge cases | 9 | 66,600 | 0 | 0 | 0 |
| Python (Numba, compiled) | edge cases | 9 | 66,600 | 0 | 0 | 0 |

### 3. The two estimators

`estimator = "baseline"` reproduces the R base case. `estimator = "aj"` is the Aalen-Johansen estimator with delayed entry. They differ where an event and a censoring fall at the same time: the base case still counts the subject with the event in the risk set of that censoring; Aalen-Johansen has already removed it. The table shows how far apart the two are on the test data. The difference is not bounded: it grows with the number of ties (0.15% in a made-up data set with half-year ages, 28% in a stress case built to be all ties).

| Workload | Tasks compared | Tasks where the curves differ | Largest difference, curve | Largest difference, 95% limits | Largest relative difference | As a percentage |
|---|---|---|---|---|---|---|
| Dummy data | 1 of 1 | 1 | 8.2e-05 | 7.6e-05 | 6.3e-05 | 0.0063% |
| SJLIFE (2017 cohort files) | 21 of 21 | 21 | 1.1e-04 | 1.2e-04 | 2.4e-04 | 0.0241% |
| Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 324 | 1.7e-04 | 1.4e-03 | 3.6e-04 | 0.0358% |

#### Near-tied times

With delayed entry the base case reads its times through `survival::survfit`, which treats two times as equal if they are closer than about 1.5e-8 times the mean of the times (at least 1.5e-8). The fast arms use the times as given, so the two can differ when times are close but not equal. Each fast arm counts pairs of distinct times within twice that tolerance and warns. This is a heuristic, not a proof: the base case applies the rule to shifted times and to every bootstrap resample, which can differ from the full data (the verification built inputs where the count was 0 and the results differed). In the 372 full tasks the count was above zero in 0: with ages computed from dates, two different dates are at least a day (0.0027 years) apart. Section 4 shows what happens on inputs that do contain near ties; `bench/spot_check.sh` runs the base case against a fast arm on a few tasks of any data set.

### 4. Inputs that break assumptions

`tests/test_robustness.py` runs every arm on 35 small inputs (`data/workloads/robust`): near-tied times, a single subject, ids that differ only by spaces or contain commas, negative or infinite times, disjoint risk intervals, and others, most of them found by the independent verification (part E of the appendix). The property tested, on these inputs only: **an arm never returns a result that is malformed, never crashes, and never differs from the base case unless it warned about near-tied times**. "errors" means the arm refused the input with a message; "differs (flagged)" means it gave a different number but reported near-tied times; "no reference" means the base case itself stops, so there is nothing to compare with. The test passes when no cell is "differs" without a flag, "malformed" or "crash".

| input | what | base case | r_direct | r_python | r_rust | python_numpy | python_numba | rust |
|---|---|---|---|---|---|---|---|---|
| days_shift_rounds_away | ages in days: crprep's tie-breaking shift of 2e-13 is lost in floating point | ok | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| years_exact_ties | exact ties on a years scale (the intended tie rule) | ok | matches | matches | matches | matches | matches | matches |
| chain_near | three times in a chain of near ties | 20 of 100 replicates fail | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| days_event_at_entry_merge | ages in days, an event at entry that the base case merges with the entry | stops: Execution halted | no reference | no reference | no reference | no reference | no reference | no reference |
| days_event_at_entry_conservative | ages in days, one very large age: the guard warns although nothing is merged | 40 of 100 replicates fail | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| replicate_hazard | 1,249 subjects: weights near 1e307 overflow the base case's sums in one resample | 18 of 100 replicates fail | errors | errors | errors | errors | errors | errors |
| reciprocal_overflow | 1,034 subjects: a weight of 1e-310 makes a reciprocal overflow | 15 of 100 replicates fail | errors | errors | errors | errors | errors | errors |
| risk_sum_overflow | 1,030 subjects: the base case's risk sums overflow on the full data | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| risk_sum_overflow2 | 1,027 subjects: a similar entry pattern that does not overflow | 45 of 100 replicates fail | errors | errors | errors | errors | errors | errors |
| inactive_invalid_order | a record whose entry is after its exit, in a later order that has no events | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| sparse_origin_bins | few subjects at risk at the late event times | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| close_entry | an entry 1e-8 before an exit (near tie) | 21 of 100 replicates fail | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| entry_censor | a censoring exactly at entry | ok | matches | matches | matches | matches | matches | matches |
| entry_event | an event exactly at entry | ok | matches | matches | matches | matches | matches | matches |
| entry_exit_cross | a subject whose entry is at the same time as the exit of other subjects | 16 of 100 replicates fail | matches | matches | matches | matches | matches | matches |
| gaps_and_death | disjoint risk intervals | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| grid_collisions | event times that collapse onto one grid point | ok | matches | matches | matches | matches | matches | matches |
| infinite_time | an infinite time | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| missing_time | a missing time | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| nodelay_negatives | negative times without delayed entry | ok | errors | errors | errors | errors | errors | errors |
| numeric_like_interleaved | ids that look like numbers, rows interleaved | ok | matches | matches | matches | matches | matches | matches |
| post_death_event | an event recorded after the subject's death | ok | matches | matches | matches | matches | matches | matches |
| pre_entry | records before entry | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| quoted_id | a quoted id containing a comma | ok | matches | matches | matches | matches | matches | matches |
| single_subject | one subject | ok | matches | matches | matches | matches | matches | matches |
| split_exit | an exit 1e-8 after another exit (near tie) | 5 of 100 replicates fail | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| tiny_interval | an interval of length 1e-8 (near tie) | stops: Execution halted | no reference | no reference | no reference | no reference | no reference | no reference |
| two_first_ids | two distinct numeric-looking text ids | ok | matches | matches | matches | matches | matches | matches |
| two_tied_events | two events of one subject at the same time | ok | matches | matches | matches | matches | matches | matches |
| whitespace_id | ids that differ only by spaces | ok | matches | matches | matches | matches | matches | matches |
| zero_entry_selected_order | delayed entry in the data but not in the order with the events | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| bootstrap_only_tie | a pair of times that is a near tie only in some bootstrap resamples | ok | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| shifted_reverse_pair | a pair of times that is a near tie only after survival's own time shifts | 2 of 100 replicates fail | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| order_loses_delayed | an event order whose only subject with a non-zero entry is missing from some resamples | 23 of 100 replicates fail | matches | matches | matches | matches | matches | matches |
| undefined_tail | a later event whose weights are undefined | stops: Execution halted | errors | errors | errors | errors | errors | errors |

### 5. What the checks cover, and what they do not

Covered:

- 372 tasks from three sources (the dummy data; the 2017 SJLIFE cohort file with 21 conditions; the 2016 Hodgkin
  lymphoma cohort with ten imputations, two grade ranges and up to 21 conditions), 9 made-up edge cases and 20
  tiny inputs that break assumptions (section 4). The edge cases cover: no delayed entry, heavy ties, events at
  the entry time, up to 8 events per subject, no competing events, every subject ending in a competing event, a
  single event, no event at all, text ids.
- The subject draws. The Python and Rust arms regenerate R's draws (`set.seed(b + 2016)`,
  `sample(uid, replace = TRUE)`); the three R arms let R draw. The independent verification compared 40 complete
  draw streams (four seeds, ten sizes up to 70,000 subjects) between R, Python and Rust: all identical.
- No bootstrap replicate failed in the base case on any of the 372 tasks, and none failed in any arm.
- The comparison tool itself (`tests/test_compare.py`): it passes a good run and fails each of 11 kinds of bad one.

Not covered:

- **The papers' own analysis files.** The Hodgkin lymphoma and SJLIFE tasks were assembled for this test from
  the cohort files by the rules in `data/build_test_data.py`. They are realistic, not the published analysis:
  summed over conditions, the Hodgkin lymphoma test set gives 403.5 events per 100 survivors at age 50 for
  grades 1-5 and 90.9 for grades 3-5 (mean of the ten imputations), against the published 430.6 (95% CI 380.7
  to 480.6) and 100.8 (77.3 to 124.3). Comparing with the published tables needs the original analysis files.
- **`grid = "union"`** (the default of the older `SCI_95CI()` wrapper) and **`type = "MCC"`** (`MCC_eq()`): the
  fast arms implement `grid = "original"` and `type = "SCI"`, the defaults of `MCC()`.
- **Other computers.** One laptop (Apple M3, macOS). The same checks should be run once on the cluster's
  compute nodes; `bash bench/run_benchmarks.sh edge check` takes about a minute there.
- **Inputs with more than about 15 significant digits.** The test inputs have at most 12 and are read as the
  same numbers by R, Python and Rust (checked on the dummy data). Longer decimals can be read differently by R.
- **Times that are close but not equal** (next section) and **inputs the base case itself rejects or cannot
  evaluate.**

### 6. Findings about the base case

1. **How the base case treats tied and near-tied times.** With delayed entry, the base case's result is not
   exactly the Aalen-Johansen estimate. Two things are involved, and the independent verification showed that
   the first alone does not explain everything:
   - *Exact ties.* `mstate::crprep` moves censoring times by 2e-13 so that events come first at tied times;
     `survival` then treats times that close as equal, which undoes the move. The base case therefore keeps a
     subject with an event at time c in the risk set of a censoring at c. In the test data this changes the
     burden by at most 0.04%; with half-year ages it is 0.15%; in a stress case built to be all ties it is 28%.
   - *Near ties.* `survival::aeqSurv` treats times as equal if they are closer than 1.5e-8 times the mean of the
     times (at least 1.5e-8), whether or not an event and a censoring are involved, and entry times count. The
     fast arms use the times as given. On inputs with near ties (`split_exit`, `close_entry`, `tiny_interval`) the
     arms give different numbers; each arm now counts such pairs and warns, and none occurs in the 372 tasks.

   `Rscript checks/check_tie_rule.R` shows the exact-tie effect on three data sets
   (`results/reproducibility/tie_rule_check.txt`). Which rule is intended is a decision for the method's owners;
   every fast arm offers both (`estimator = "baseline"` or `"aj"`). The `"aj"` estimator was compared with
   `survival::survfit` on the 381 test tasks and agrees to 3.6e-15 (also reproduced by the verifier).
2. **`mstate::crprep` as installed gives wrong weights with the current `survival` package** (mstate 0.3.3,
   survival 3.8.12): 0.536 where the corrected version gives 0.649 on the dummy data, and the value changes
   with the order of the rows (0.500 after permuting the rows). The verifier found that two separate re-indexing
   steps in `crprep` are wrong, and both have to be removed (one alone gives 0.704 or 0.452);
   `MCCfunctions_Revised.R` removes both in its own copy. Other code that calls `crprep` directly with delayed
   entry should be checked. The finding applies to these package versions; older `survival` releases were not tried.
3. **The base case's fast engine and its reference engine differ by up to 1e-11** at the oldest ages, where few
   people remain at risk (section 1, second table). This is rounding in the fast engine (it subtracts two large
   running totals) and has no practical effect. The fast arms agree with the reference engine to 6e-15.
4. **The base case stops, or gives a result that is not defined, on some inputs.** `MCC_boot_fast()` stops at the
   first failed replicate by default; the benchmark runs it with `on_error = "skip"`. It also stops when the
   data have delayed entry but the event-bearing order has none (`zero_entry_selected_order`), and on disjoint
   risk intervals or intervals of length 1e-8. The fast arms either refuse such inputs with a message or return
   a finite result; in both cases they are listed in section 4.

The R file's comments name mstate 0.3.7. The newest release on CRAN and on GitHub is 0.3.3, which is what was
used; the file's own check of the `crprep` source passed with it.

### 7. Defects found in this project by the independent verification

The verification (part E of the appendix) was done by a separate AI agent (OpenAI gpt-6.2-sol) that was given the
claims and the code but not the builder's reasoning, in three rounds: before and after the first set of fixes, and after the second. (The last fixes, listed below as the third round, have not been re-checked by the verifier.) It
confirmed the main results and found these defects. The builder's response, finding by finding, is
`docs/verification/builder-response.md`; in short:

| Finding | Status |
|---|---|
| The comparison tool could pass incomplete, non-finite, malformed or wrong-limit results | Fixed for every case the verifier listed; 28 tests (`tests/test_compare.py`). The tool now also recomputes each run's limits from its replicates, checks the time log's success count, rejects decreasing or negative burdens and duplicate task names. It is a regression check, not a proof |
| A zero denominator gave `Inf` in Python and `NaN` elsewhere; `Inf` was not a failure; failed replicates were left partly filled | Fixed: a replicate with any non-finite value fails as a whole in every arm; a non-finite curve is an error |
| Standalone Rust merged IDs that differ only by spaces and failed on quoted IDs | Fixed; IDs with line breaks inside quotes are refused with a message |
| Negative, infinite or missing times and invalid causes were accepted by some arms | Rejected by all fast arms (the base case itself computes negative times when there is no delayed entry) |
| The R arms refused a single subject; Python accepted malformed weights | Fixed |
| Python's shared random-number generator was not safe for concurrent use | Fixed (one generator per thread); no benchmark ran Python concurrently |
| An empty set of event times caused a panic in Rust and an empty result in Python; an order with events but no entry time gave a number where the base case stops | An error in every arm |
| Near-tied times gave different results without notice | **Partly fixed**: counted and warned (`near_ties`: distinct ages closer than the largest tolerance `aeqSurv` could use, and ages so large, about 2,000 or more, that `crprep`'s tie-breaking shift is lost). It is a guard, not a proof, and it is cautious on some inputs. The third-round fixes have not been re-checked by the verifier. For new data use `bench/spot_check.sh` and keep ages in years |
| In a bootstrap resample an order with events can have no subject with a non-zero entry time, and the base case's `crprep` then fails | Reproduced in every arm (the replicate fails) |
| The "time points identical" wording and the edge-case tolerance mixed absolute and relative differences; the base case's timing counted a repeated full-data curve | Corrected |
| Index widths, scale, and the base case's own unsupported inputs | Not changed. Guards at 2^31 rows were added; the base case is unchanged |

# F. Independent verification

## Independent verification of cumulative-burden optimization

16 December 2026 · R 4.5.3, survival 3.8.12, mstate 0.3.3 · local runs only

### 1. Verdicts

| Claim | Verdict | Evidence |
|---|---|---|
| **A · Reproduction** | **NOT CONFIRMED as stated** | All 372 full tasks meet **1.1e-11 absolute**. All nine supplied edges have identical grids, but the maximum replicate difference is **3.019806626980426e-14 absolute**, not 1.2e-14. The builder's report labels 1.2e-14 **relative**. The six fast arms are bit-identical on all 381 saved tasks. New inputs show that this is not general equivalence. |
| **B · R bootstrap draws** | **CONFIRMED WITH CAVEATS** | Forty complete ordered streams matched R, Python and Rust, not just their counts. First-appearance order was verified. This applies to default Mersenne-Twister/Rejection and CLI text IDs; R's length-one positive **numeric** `sample()` has special semantics. Independently, the three fast R interfaces unnecessarily reject a single **text** subject when bootstrapping. |
| **C · Speed** | **CONFIRMED WITH CAVEATS** | Stored solo ratios round to **42, 194, 214, 245, 431, 675**. Fresh equal-count timed runs also showed large analysis gains. Fresh CPU profile: **90.95%** in the patched `crprep` path; stored profile 92.8%. These are analysis ratios, not end-to-end speedups or strictly identical work. |
| **D · Rule B / AJ** | **CONFIRMED WITH CAVEATS** | Censoring weights and CIFs support rule B on the dummy data. Fresh `survfit(id=...)` agrees with fast AJ to **3.553e-15** over 381 supplied point curves. The stated effect sizes reproduce there. The statement that differences occur **only** with exact event/censor ties is false: `survival` also coalesces *near* times, including entry times. There is no general 0.15% bound. |
| **E · Installed `crprep`** | **CONFIRMED** | Dummy first-event CIF **0.53600079925866584** installed, **0.64927937296898497** patched, **0.64929829620945478** AJ. Both ordering corrections are needed; the unpatched result changed to 0.49995678200423244 on permuting rows. |
| **F · Comparison and accounting** | **CONFIRMED WITH CAVEATS** | Main stored measurements and tables match independent calculations, including the distinction between absolute and relative edge error. But the comparator can pass incomplete, nonfinite, malformed, or wrong-limit results; `report.py` inherits the blind spots. Timing categorization has material caveats for the hybrids. |

#### A · Independent point estimates and fresh bootstraps

Before opening the fast estimator sources, I read `SCI_fast`, `weighted_KM_fast`, the actual patched package function, and `survival`'s time normalization and summary definitions. I wrote `independent.R`, which calls none of those estimators. It selects the kth record (or the subject's last record, with the prescribed censoring substitution), computes forward and reverse risk-set products, retains subjects after competing events with independently calculated weight ratios, and sums each order's CIF on the union of its changing times. Without delayed entry it uses a separate ordinary competing-risks product. This version did not reconstruct the expanded weighted rows.

All 18 independently derived grids agreed bitwise with freshly run `MCC(..., km_engine="fast")`. Maximum point disagreement by workload: dummy **1.013e-13**; three SJLIFE **2.343e-14**; five HL **5.552e-16**; nine edges **3.109e-15**. The fresh R grids **and point values** were bit-identical to the saved baseline for all 18 when the CSV was parsed with round-trip binary64 conversion. R's default `read.csv()` of the *output* CSV produced some apparent last-bit discrepancies that disappeared when comparing the fresh binary doubles with the decimal CSV parsed by Python. This is separate from reading the task input in R.

I ran `MCC_boot_fast(nboot=20, grid="original", km_engine="fast", progress_every=0)` with its default failure policy. Each fresh replicate matrix exactly matched the stored baseline's first 20. Max absolute differences against stored Rust **and** Numba, separately, were identical:

| Task | Max absolute difference |
|---|---:|
| `dummy` (the only dummy task) | 6.841194277740215e-13 |
| `sj_i01_c01` | 5.551115123125783e-16 |
| `sj_i01_c19` | 8.193445921733655e-14 |
| `hl_i01_g15_c01` | 1.332267629550188e-15 |
| `hl_i01_g15_c04` | 1.332267629550188e-15 |
| `e01_example`, `e02_nodelay_ties`, `e03_ties_whole_years` | 1.110e-16, 0, 2.220e-15 |
| `e04_many_events`, `e05_no_competing`, `e06_all_die` | 5.329e-15, 8.882e-16, 6.661e-16 |
| `e07_no_events`, `e08_one_event`, `e09_rare` | 0, 0, 2.220e-16 |

The two HL tasks have 5 and 4 distinct first-order exact failure/censor overlap times, respectively. No second dummy input exists in `data/workloads/dummy/inputs`.

**Independent exhaustive check:** enumerated the task files rather than using a comparator manifest as the universe, required all three outputs for each task, checked lengths and finiteness explicitly, compared binary64 time bits including signed zero, and rederived nearest-rank limits from each arm's own replicate matrix. No nonfinite data, malformed output, incorrect rank limits, or grid discrepancy was found in the saved benchmark files. Every fast arm had these same maxima:

| Set (replicate values per arm) | Point | Replicates | Limits | Worst task |
|---|---:|---:|---:|---|
| Full, 372 (17,772,000) | 7.006173419199513e-12 | 1.0517919868391346e-11 | 1.3866685577568205e-12 | `sj_i01_c13` |
| Edge, 9 (66,600) | 2.220446049250313e-15 | 3.019806626980426e-14 | 4.440892098500626e-15 | `e04_many_events` |

Using the report's relative metric (maximum of point/replicate absolute error divided by that task's peak baseline), my independent maximum on the edges was **1.1589043311442847e-14** (`e08_one_event`), which rounds to the reported 1.2e-14.


Rerunning the exact worst seeds reproduced fresh baseline values bitwise: edge replicate **74**, full replicate **244**. Using the baseline's weighted `survfit` engine instead, discrepancies at those cells dropped to **5.329e-15** and **2.220e-16**. Across the 22 stored reference-engine tasks and their first 100 replicates, Rust's maximum difference was **5.995e-15** (point **1.221e-15**). This supports a numerical rather than estimator explanation for the largest errors found *in the supplied benchmark*: the fast R baseline forms risk by subtracting cumulative weighted starts and stops (`MCCfunctions_Revised.R:96–109`).

**Contamination audit:** `cmp` and SHA-256 confirm the baseline is the downloaded source byte for byte (`74f58cc30404175db351589b4f2574180d50a23c1537480cc5f1b5b4ece525fe`). `r/run_task.R:27–33,42–61` sources the original on the baseline branch and invokes its `MCC` and `MCC_boot_fast`; CLI bootstrap uses `on_error="skip"`. I checked every full/edge/solo manifest **and actual job TSV**: arms use the identical task CSV paths and distinct output prefixes. `bench/run_job.py:16–25`, the R wrappers, `python/run_task.py:23–60`, and `rust/src/main.rs:21–39,73–125` lead from the listed input to the result; no fast estimator path reads baseline or peer outputs. The R hybrids pass arrays and fresh R subject weights to their kernels. The harness produced new results with isolated prefixes. This is source and recorded-job provenance, not a historical syscall or binary attestation. The parsers are not semantically identical on arbitrary CSV (see below).

#### B · Bootstrap streams

For `b = 1, 2, 20, 1000` and `n = 1, 2, 13, 670, 4311, 5522, 32768, 32769, 65536, 70000`, I compared `set.seed(b+2016); sample.int(n,n,replace=TRUE)-1L` with `r_sample_indices()` and with `RSampler::index()` linked from the existing release Rust library. All **40 ordered streams** matched, including the multiple 16-bit-piece cases. For a non-contiguous synthetic text ID sequence, mapping those positions through R `unique(id)` gave exactly the same labels at b=1 and b=1000. Python's prepared indices, Rust's first insertion into the ID map, and complete CLI replicate curves on `numeric_like_interleaved` checked order end to end. In R, `sample(unique(c(10,10)), replace=TRUE)` draws ten values from `1:10`, unlike `sample(unique(c("10","10")), replace=TRUE)`. The CLI consistently uses text for the benchmark.

#### C · Timing, profiling, and fairness

I independently summed `point + draws + bootstrap + kernel + interval`, using only stages present. This is `bench/report.py:53–55`, not `stages.all` and not CPU. Baseline solo analysis total was **195.076 s** over 33 tasks × 100 replicates; scheduler CPU was **229.122 s** and wall **237.802 s**.

| Arm | Solo analysis s | Ratio | Whole-job CPU ratio |
|---|---:|---:|---:|
| R direct | 4.643 | 42.015 | 10.286 |
| R + Python | 1.007 | 193.720 | 4.189 |
| R + Rust | 0.913 | 213.665 | 12.342 |
| NumPy | 0.796409 | 244.944 | 48.471 |
| Numba | 0.452751 | 430.868 | 21.178 |
| Rust | 0.288974 | 675.063 | 157.472 |

Raw accounting also reproduced full baseline wall **3,444.029 s**, CPU **11,849.978 s**, and packed Rust wall **15.281 s** for all 372 × 1,000. Stored solo runs had one active scheduled job; full runs had four. `mock_hpc.py:30–48,55–59,73–108` schedules slots and uses `wait4` for user/system/peak RSS. It does not pin cores or enforce LSF memory/wall directives, and cannot show that no other users or processes were active. Peak is the OS-reported job RSS, not simultaneous process-tree or cluster-wide memory.

| Task | Baseline fresh 20: bootstrap stage s / rep | Saved solo 100: s / rep | Saved full 1000: s / rep | Fresh 100 analysis s: direct / Numba / Rust |
|---|---:|---:|---:|---:|
| `hl_i01_g15_c01` | 0.02645 | 0.00877 | 0.015268 | 0.260 / 0.00759 / 0.00261 |
| `sj_i01_c01` | 0.07015 | 0.02595 | 0.035929 | 0.308 / 0.02471 / 0.01462 |
| `dummy` | 1.44160 | 0.66544 | 1.20071 | 0.734 / 0.06569 / 0.07966 |

Fresh one-process-at-a-time **20 vs 20** aggregate analysis ratios over the three tasks were **49.4×, 1,259×, 1,549×** for direct, Numba, Rust. Using stored baseline solo and fresh fast timings at **100 vs 100**, the corresponding ratios were **55.1×, 731×, 740×** (not a concurrent paired experiment). Individual same-count measured ratios varied widely; Rust was not always faster than Numba in the fresh trial. First-call overhead and different host load matter, especially on small jobs. Fresh `Rprof(event="cpu", interval=.01)` on dummy bootstrap gave 12.87 out of 14.15 sampled seconds in `crprep_fun` (**90.95% inclusive**); the stored profile reports **92.8%**. This is the locally patched/optimized derivative, not a call to the currently installed unpatched exported function.

Same input, seeds, successful replicate count, grid, and output work in the saved comparison; disk input/output are excluded by all analysis timers. Fast kernels legitimately avoid expansion, reuse prepared indices and multiplicity weights, evaluate at the fixed output grid, and in some arms select quantiles without full sorting. There are nevertheless asymmetries:

- `r/run_task.R:53–57` times a **second, redundant full point calculation** in addition to the one inside `MCC_boot_fast` (`:234`); fast arms reuse preparation. Solo redundant point time was **6.500 s of 195.076 s**. Using the stored bootstrap stage alone would change 675× to about **653×**.
- `report.py:53–55` excludes the hybrid `prepare` stage (`r/cb_hybrid_python.R:24–30`, `r/cb_hybrid_rust.R:22–28`), which mixes warm-up or library load with per-task `cb_check` and subject grouping. The R+Python solo analysis ratio includes **1.007 s**, but the raw `all` stage totals **64.603 s** including preparation/first use. Whole-job CPU is more actionable for many small jobs. Numba warm-up is explicitly outside analysis as well.
- The baseline validates weighted intervals and hazards and catches failures. The fast implementations do not run those same checks or preserve the default stop contract. No saved benchmark replicate failed, so this did not exclude rows or gain speed by skipping replicates on the published suite; it is not fair to claim identical behavior outside it.

#### D/E · Derivation and counterexamples

For an order, write entry/exit as `a,x`. At exact times, `N(c)=#{a<c<=x}`. The independently derived forward factor is `1-C(c)/N(c)` at each censor time, and reverse factor `1-E(v)/#{a<=v<x}` at each entry time. At event time `t`, `G(t-)` multiplies forward factors at `c<t`, `H(t-)` multiplies reverse factors at `v>=t`. Subjects with a prior death at `x<t` contribute the ratio `G(t-)H(t-)/[G(x-)H(x-)]` to the weighted risk. This yields the per-order weighted KM CIF. `crprep` adds about `2.22e-13` to censor exits; `survival::aeqSurv` generally absorbs that shift at a failure tied with censoring. The failure therefore still counts in the censor denominator (**B**). Subtracting tied failures from this denominator (**A**) recovers dummy AJ to **2.45e-15** across the first-order curve. There were **253** censoring times with different denominators (279 censor records); the independently normalized rule-B product weights agree with patched weights to **1.066e-14**. Rule-B CIF from my risk sums ended at **0.64927937296909022**; first-order patched-versus-AJ difference was **1.892324e-05**.

For the entire summed burden, I compared fresh native `survfit` point curves on the union of grids. The largest per-task max absolute difference divided by that task's peak baseline was **0.006259%** dummy, **0.024087%** SJLIFE, **0.035801%** HL, and **0.148195%** on supplied half-year `e04_many_events` (absolute **0.005860603**). Fresh R direct AJ agrees with native AJ within **3.553e-15** across all 381; stored Rust AJ full plus fresh Rust AJ on the supplied edges gives the same bound.

**Not just exact ties:** the near-time normalization acts on all entries/exits in the censoring and reverse fits; expanded fast KM then uses *raw* times. With no exact failure/censor tie, `split_exit` ends **0.49090909** in the patched baseline vs **0.50000000** in AJ and all fast baseline arms. My independent estimator with coalescing recovers the patched answer; without coalescing both exact-time weight rules give 0.5. `close_entry` has no exact failure/censor tie either: survival AJ coalesces an entry with an exit, and ends **0.5**, versus **0.44444444** for Rust AJ and **0.4375** for the patched baseline. Ignoring the small jump-time shift, the final levels still differ. In the new exact-ties stress case the baseline and AJ end at **0.47957560** and **0.61538462** (difference **28.32%** of peak baseline). The reported effect sizes are descriptive, not bounds.

**Installed weight bug:** I also removed each of the two re-indexings *separately* in local function copies. Fix censoring alone: **0.70382268262866499**; fix truncation alone: **0.45243792965171492**; fix both: **0.64927937296898497**. Installed `summary.survfit` looks up and returns values in requested order (`findInterval` on `times`); the package re-indexes them as if they were returned in sorted order. The base-case substitutions at `MCCfunctions_Revised.R:20–36` remove that extra permutation. On the same seeded row permutation, patched CIF moved only **1.14e-13** versus **0.03604** installed. This confirms the dummy failure and cause on the tested package versions; it does not establish which older `survival` releases behaved differently.

#### New adversarial cases · all seven arms, 20 draws

“R CLI” below means the baseline wrapper with `on_error="skip"`; a separate fresh R call used default `stop`. Differences are absolute. All synthetic inputs and per-arm console logs are under `~/cb-optimization-local/verify/adversarial/`.

| New case | R baseline and fast-arm outcomes |
|---|---|
| `entry_event`, `entry_censor` | All exact. The equality-at-entry adjustment is applied to censoring too; these also exercise common nonzero integer entry. |
| `two_tied_events`, `two_first_ids` | All exact, including duplicate same-subject events and two distinct numeric-like text subjects. |
| `numeric_like_interleaved` | All matched; max replicate roundoff **3.331e-16**. |
| `single_subject` | Baseline, both standalone Python arms and Rust exact. R direct, R+Python, R+Rust error `nsub >= 2L`. |
| `post_death_event` | All exact (end 1.0833333); none rejects a cause-1 record after the same subject's death. |
| `entry_exit_cross` | Baseline default stops at b=4. R CLI 15/20, entire failed rows NA. R direct/hybrids/Numba/Rust 15/20 with correct failed-row IDs but partial finite values in b=4 and 14. NumPy 16/20, incorrectly keeps b=4 and partially fills b=14. Comparable finite points/reps/limits equal. |
| `split_exit` | All 20 successful, same grid; **all six** fast arms differ by **0.00909091** point and **0.06666667** replicate; limits happened to match at 20. |
| `close_entry` | Default stops at b=1; R CLI **14/20** (fail 1,8,9,15,16,20); R direct/hybrids/Numba/Rust **19/20** (only b=20, partially nonfinite); NumPy **20/20**. All six point/finite-replicate max difference **0.02777778**; limits happened to match. |
| `tiny_interval` | Baseline errors `aeqSurv ... effective length 0`; all fast arms return finite results. No defined base-case value to compare. |
| `pre_entry` | All seven reject a subject whose records are both before entry in a relevant order. |
| `zero_entry_selected_order` | Baseline errors `incorrect length for 'group'`: delayed input globally, but the event-bearing order has all-zero entries and no `weight.trunc` column. All fast arms finite, end 0.5. |
| `nodelay_negatives` | R baseline finite (end 0.5). R direct/R+Rust/NumPy/Rust write Inf with 39 nonfinite replicate cells, reporting 20 successes. R+Python/Numba error division by zero. |
| `grid_collisions` | All exact; omitted point times 4 and 5 both map to grid index for 6 and add correctly in replicates. Full grid `[2,6,8]`. |
| `gaps_and_death` | Baseline errors nonfinite weights. R direct/R+Python error on empty interval assembly. NumPy/Numba return **empty grids and 20/20 success**; Rust/R+Rust return NaN point values and **7/20** success. Separately, Rust **AJ** panics `chunk size must be non-zero`; the Python AJ API reported success on an equivalent empty grid. |
| `quoted_id` | Only standalone Rust errors on a valid quoted CSV ID containing a comma. Other arms exact. |
| `whitespace_id` | Only standalone Rust silently merges two text IDs. End **1 vs 2/3**; max point/replicate/limit differences **1/3, 1, 2/3**. |
| `missing_time` | All reject NaN time. |
| `infinite_time` | Baseline errors in `cuminc`; all fast arms return a nonfinite grid time and claim 20 successes. |
| `heavy_exact_ties` | All baseline arms match within **6.662e-16**; AJ contrast above. |

### 2. Defects and doubtful points, ranked by importance

1. **High — Valid delayed-entry near-times give different answers.** Fast kernels form exact grids and exact-time hazards (`core.py:80–88,103–118`, `numba_kernel.py:51–89`, `kernel.rs:139–151,199–245`, `cb_direct.R:32–42,52–76`). They do not model the baseline's `survival::aeqSurv` inside `crprep`, or the AJ engine's canonical event times. Verified by `split_exit`, `close_entry`, and `tiny_interval`, including the independently fused and unfused estimators. `core.py:15–17` and `bench/report.py:436–439` overstate the exact-tie explanation.
2. **High — Comparator false passes.** `bench/compare.py:29–30,39–43,53–67,74–82,108–110` takes the smaller replicate count, can omit a missing reference task, never verifies replicate columns against the grid, does ordinary numeric time equality, ignores nonfinite values improperly, drops whole NaN-containing rows, and gates on relative point/replicate error but **not CI error**. Tested isolated fixtures: nonfinite point/shared Inf, missing reference, 99.9 limit error, signed-zero difference, matched all-NaN replicates, and one-column replicate data broadcasting against two columns: **all exit 0** with `--fail-above 1e-9`. `report.py:36–56,366–373,410–416` can quietly sum incomplete logs or inherit omitted cases and label numeric zero “last bit.” None of these defects hid a discrepancy in the supplied saved tasks I independently checked.
3. **High — Zero denominators report inconsistent failure and may return plausible numbers.** `core.py:114–129` uses `w2/0 → Inf` then may yield zero hazard where Numba/R/Rust substitute NaN (`numba_kernel.py:81–89`, `cb_direct.R:69–74`, `kernel.rs:234–245`). `entry_exit_cross`, `close_entry` establish failure-policy and array mismatches beyond ordinary rounding. `gaps_and_death` demonstrates successful EMPTY Python results, Rust nonfinite point and a separate AJ panic (`kernel.rs:282–305,314`). The baseline explicitly validates the weighted intervals and aborts by default (`MCCfunctions_Revised.R:85–107,253–258`); the benchmark wrapper skips failed curves. NaN-only filtering in `core.py:158–166`, `kernel.rs:312–317`, `cb_common.R:31–42` leaves Inf undetected, as `nodelay_negatives` and `infinite_time` show.
4. **High — Rust reader can silently change the number of subjects.** `rust/src/main.rs:25–38` splits commas and trims spaces/quotes without CSV semantics. `quoted_id` fails loudly; `whitespace_id` changes the point estimate by 0.3333. R+Rust does not use this reader and passes both tests.
5. **Medium — Single-subject bootstrap is rejected in the three fast R frontends.** `r/cb_common.R:10–18`; reproducible on a text ID that authoritative R and the standalone fast arms handle. The special R numeric singleton issue is separate (`MCCfunctions_Revised.R:236–252`).
6. **Medium — Python direct API does not validate weight dimensions or integer causes before casting.** `api.py:50–56`, `core.py:41–49`, `numba_kernel.py:8,36–46`. Safe probes: a three-subject input with two weight columns raised in NumPy but silently computed in Numba, and cause `1.9` was treated as an event by both Python APIs. Excess columns could index outside prepared arrays in Numba; not exercised. R `cb_check` does validate allowed causes. Python's RNG uses a shared module generator (`rrandom.py:21–34`); a two-worker stress probe showed **0/120** ordered-stream mismatches, not a thread-safety proof.
7. **Medium — Baseline has its own unsupported inputs.** `MCCfunctions_Revised.R:126,155–162` chooses delayed entry at whole-input level, but package `crprep` omits reverse weights when an individual order has zero entries; `weighted_KM_fast:84,92` then errors (`zero_entry_selected_order`). Disjoint intervals and near-tie collapsed intervals can also make base-case weights undefined; a fast numeric result then is not a mismatch to a defined estimate. Neither baseline nor fast arms validate allowed event histories (`:130–154`, and corresponding preparation loops); `post_death_event` was accepted identically.
8. **Low / scale and public API limits — Unchecked indexes and products.** `kernel.rs:79–124` assumes dense subject groups in its public API; CLI/hybrid constructs dense groups, but gaps can underflow record indexing. `kernel.rs:142,159,172` uses `u32` indices, `numba_kernel.py:101–102` uses signed `int32`, and `cb_hybrid_rust.R:31–35` computes a buffer length with R integer multiplication. Rust CLI `main.rs:66,93` narrows seed offset or multiplies allocation dimensions without explicit range checks. These are static findings, not observed benchmark overflows. The observed empty-grid zero-chunk panic is separate. `w==0` and empty **orders with no events** worked on supplied and adversarial data; the failure is an empty **grid after preparing event-bearing orders**. Per-order positions/collisions worked in `grid_collisions`; no observed index error on conforming inputs.
9. **Low — Timing and framing.** Redundant baseline point work and hybrid timing classification above; `mock_hpc.py` is a scheduler stand-in, not isolation. The edge **absolute** tolerance in claim A was a relative column in `results/reproducibility-report.md:43–48`. The stated 93% is a measured profile on a particular input, not a universal decomposition.

**Rust thread safety:** `kernel.rs:283–308` uses independent sampler/scratch state and disjoint mutable output chunks; each seed depends on the global replicate index. Fresh `--threads 1,2,8` runs (`nboot=4`, so 8 clamps to at most 4 workers) produced byte-identical CSV and binary output for dummy, `sj_i01_c19`, and `grid_collisions`. The pre-existing genuine 1-, 2-, 4-, and 8-thread runs (dummy, **10,000** reps each) were also byte-identical for curve and replicate files. I did not start a fresh eight-worker run due to the four-core limit.

### 3. Repeat commands and scope limits

Run from the project root. Test scripts and detailed logs remain in the local verification folder; they were not added to the project. No software was installed. No stored benchmark run or existing project file was overwritten.

```bash
source bench/env.sh
V="$CB_LOCAL/verify"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONPYCACHEPREFIX="$V/pycache" NUMBA_CACHE_DIR="$V/numba-cache"
set -o pipefail

# Independent reconstruction was run before inspecting the fast kernels.
Rscript "$V/fresh.R" | tee "$V/fresh-point.log"
Rscript "$V/independent.R" | tee "$V/independent.log"
Rscript "$V/fresh.R" dummy sj_i01_c01 hl_i01_g15_c01 sj_i01_c19 hl_i01_g15_c04 \
  e01_example e02_nodelay_ties e03_ties_whole_years e04_many_events e05_no_competing \
  e06_all_die e07_no_events e08_one_event e09_rare | tee "$V/fresh-bootstrap.log"
python "$V/compare_saved.py" | tee "$V/saved.log"
python "$V/worst.py" | tee "$V/worst.log"
Rscript "$V/worst.R" | tee -a "$V/worst.log"
cmp r/MCCfunctions_Revised.R "$HOME/Downloads/MCCfunctions_Revised.R"
shasum -a 256 r/MCCfunctions_Revised.R "$HOME/Downloads/MCCfunctions_Revised.R"

mkdir -p "$V/draws"
Rscript "$V/draws.R"
rustc --edition=2021 -O --extern "cbkernel=$CARGO_TARGET_DIR/release/libcbkernel.rlib" \
  -L "dependency=$CARGO_TARGET_DIR/release/deps" "$V/draws.rs" -o "$V/draws/check"
"$V/draws/check" "$V/draws"
python "$V/draws.py" | tee "$V/draws.log"

# Run timings/profiling without other verification jobs running.
python "$V/timing.py" | tee "$V/timing.log"
Rscript "$V/profile.R" | tee "$V/profile.log"
python "$V/log_audit.py" | tee "$V/log-audit.log"
python "$V/comparator_trap.py" | tee "$V/comparator-trap.log"

# The harness prints/records exact commands from bench/arms.py, one TSV per run.
python "$V/adversarial.py" | tee "$V/adversarial.log"
Rscript "$V/adversarial-default.R" | tee "$V/adversarial-default.log"
python "$V/adversarial.py" threads | tee "$V/threads.log"
python "$V/api_audit.py" | tee "$V/api-audit.log"
python "$V/edge_summary.py" | tee "$V/edge-summary.log"

Rscript "$V/tie.R" | tee "$V/tie.log"
"$CB_RUST_BIN" --list "$V/edge-aj/tasks.tsv" --nboot 20 --estimator aj
"$CB_RUST_BIN" --list "$V/adversarial/rust_aj/tasks.tsv" --nboot 20 --estimator aj
Rscript "$V/tie-extra.R" | tee "$V/tie-extra.log"
Rscript "$V/direct-aj.R"
python "$V/aj_audit.py" | tee "$V/aj-audit.log"
```

**Not checked:** the full baseline was not rerun; only the listed fresh points and bootstraps and two exact worst-seed replays were run. There is only one supplied dummy task. I did not run fresh eight-worker Rust, rebuild the Rust release, attest historical executable hashes, assert system-wide idleness, exercise integer-limit allocations, reproduce the original papers, run on actual LSF, test old versions of the R packages, or verify unsupported `grid="union"` / `type="MCC"`. AJ verification was of point curves, not an independent AJ bootstrap of all 381 tasks. I did not execute `bench/report.py` against the project because it would overwrite the existing reports; I read its logic and independently recalculated the relevant figures from raw outputs/logs.

## Independent re-verification of the cumulative-burden fixes

16 December 2026 · same laptop and software as the [first verification](sol-verification.md) · source inspection, fresh synthetic inputs, and independent reading of saved benchmark files.

**Bottom line:** The benchmark results and revised solo ratios reproduce. Several targeted fixes work, but **`near_ties = 0` does not establish equivalence**: all six fast arms silently differed on three new inputs. The new comparator and robustness test are useful regression checks, not sufficient validity or release gates.

### 1. Status of the nine original ranked findings

| # | Original finding | Status and evidence |
|---|---|---|
| 1 | Near-time statistical mismatch | **PARTLY FIXED.** The warning detects all three old near-time examples, but the calculations still use raw times. Two new fixtures produce unflagged numeric errors, including one in the full-data point estimate. |
| 2 | False passes in comparator/report | **PARTLY FIXED.** 13/13 builder tests and five of six original traps now reject as intended. The shared all-NaN trap still passes; additional malformed or incomplete runs pass below. |
| 3 | Zero weights, nonfinite output, inconsistent failure and empty grids | **PARTLY FIXED.** The old `entry_exit_cross` result now agrees, with whole failed rows in all six arms; old nonfinite/empty fast outputs become errors. New R direct cases expose a discarded undefined tail and a nonfinite point-only return. Failure-mask equivalence is still not guaranteed. |
| 4 | Rust CSV parsing changes subject IDs | **PARTLY FIXED.** Quoted comma, whitespace, quote escaping, CRLF and BOM succeeded; a valid quoted multiline ID still errors. Blank and extra-field treatment differs across languages. |
| 5 | Fast R arms reject one text subject | **FIXED.** All seven arms give identical point, replicate and interval values on `single_subject`. The unchanged R baseline's positive numeric singleton `sample()` behavior is a separate issue. |
| 6 | Python accepts malformed weights and casts causes before validation | **FIXED for the original defects.** Both kernels reject short/long/flat, negative, Inf and NaN weights and reject cause 1.9. Valid weights still compute. The RNG race and NaN ID acceptance are separate (below). |
| 7 | Unsupported inputs in the baseline and unvalidated histories | **NOT FIXED.** Downloaded baseline stays byte-identical; it still fails on event-bearing all-zero-entry orders within delayed data, disjoint support, and some collapsed intervals, and all arms still accept the tested post-death event history. |
| 8 | Index widths, unchecked dimensions/conversions | **NOT FIXED.** `kernel.rs:79–84,156–161,178,194`, `numba_kernel.py:101–102`, `cb_hybrid_rust.R:31–35`, `main.rs:85,115,128` retain narrow indices or unchecked conversions/products. Static scale/API concerns; no large allocation attempted. |
| 9 | Timing and numerical framing | **PARTLY FIXED.** The 3% extra point pass is excluded from analysis, edge absolute/relative wording is corrected, ratios independently reproduced. Hybrid `prepare` still excludes per-task validation and grouping alongside startup; the additional R point pass still runs and counts in actual job CPU/wall. |

### 2. Near-time guard: derivation, successful checks, and refutation

`survival:::aeqSurv` takes sorted unique finite start/stop times **of the supplied Surv object**, and joins adjacent gaps if `dy <= sqrt(eps)` **or** `dy / mean(abs(times)) <= sqrt(eps)`; adjacent marked gaps form chains. The code's `sqrt(eps)*max(1,mean(abs(tt)))` is the algebraic equivalent on **that same set of times** (up to rounding). The guard instead checks each unshifted, full-data order after the shared equal-entry adjustment (`core.py:88–109`, `kernel.rs:133–168`, `cb_direct.R:27–48`). In the patched package, the forward survival fit uses censor exits `x + prec`, and the reverse fit uses `(-x, -(a + 2*prec))`, where `prec = 1000*eps`. Those sets can differ in gaps **and in the unique-time mean**. The baseline recomputes those risk sets for each resample; fast arms count raw pairs only during preparation. This is a heuristic, not a faithful `timefix` preflight. The fast **baseline** remains exact-time; the AJ option also does not generally reproduce `survfit` canonicalization (first report's `close_entry`).

**Observed warnings:** All six fast CLI arms emitted a warning (or Rust stderr notice) and logged `near_ties=1` on `split_exit`, `close_entry`, and `tiny_interval`. The first two still differ numerically as expected; the last has no valid baseline. Every one of the **2,232** fast full `.time.json` records (6×372) explicitly logged zero and all recorded 1,000 successful replicates; likewise for the fast edge records. The baseline does not implement the guard; its full timing logs do not have this field. In point-only R calls all three return no `near_ties` attribute; plain R emits an R warning, R+Python emits Python stderr (not an R condition), and **R+Rust emits neither** (`cb_hybrid_rust.R:41,45–48`). In interval mode the R attributes were all 1 and R+Rust emitted a warning.

**Three successful attacks on the stated equivalence property:** On each case all six fast CLI arms returned with no warning and `near_ties=0`, and the builder's own `classify()` marked all six `differs`. The independent raw check required bitwise time grids, exact file sizes, finite point/limits, and complete NaN rows for failures.

| Synthetic input | Measured outcome and cause |
|---|---|
| `bootstrap_only_tie` | Full point matches. Raw pair near 5 is separated by **1.2000000e-7**; full cutoff **1.0960632e-7**. For b=2 and 7 the draw drops a low-age subject, increasing the mean of unique times and cutoff to **1.3411045e-7**. The actual forward Surv pair (shifted gap 1.2000022e-7) coalesces in both draws, not in the full input. All replicates are finite; maximum replicate discrepancy **0.012820512820512775** (2.56% of peak); limits happen to match. |
| `shifted_reverse_pair` | On the **full** data, raw gap **6.95388529e-8** is just over cutoff **6.95387521e-8**. Reverse shift `a + 2*prec` makes the actual gap **6.95384088e-8**, and `aeqSurv` changes one cell; forward fit does not coalesce it. All arms have the same failure mask ([20]); max point/replicate error **0.02777777777777779**, different from roundoff. Final burden **0.4375** baseline vs **0.4444444** fast. |
| `order_loses_delayed` | No near times are required. Full point matches; some draws contain a delayed **later** record while losing the only nonzero start selected for the event-bearing order. `crprep` omits that order's truncation-weight column, which the baseline requires. Baseline CLI fails b=4,11,13,14,18,19; fast arms claim 20/20. Maximum limit error **0.6**. |

A replicate can also *remove* a potential near tie by not selecting its subject. Multiplicity itself does not change the mean of unique times; it changes the support and which subjects or order-specific truncation are represented. A more conservative bound could use the largest possible mean across resamples and both shifted axes; it would still not guarantee identical behavior on unsupported risk sets, as the third fixture shows. For equivalence on arbitrary inputs, reproduce or explicitly check the time transformations and validity conditions per order and resample (or fall back/refuse); do not use the current count as a certificate.

### 3. Failure handling, CSV and API regression checks

Independent replay of the old fixtures, 20 replicates each:

| Fixture | Current result |
|---|---|
| `entry_exit_cross` | All seven CLI arms agree exactly, including whole failed rows b=4,11,14,18,19. Unchanged R API default still stops at first error, unlike the CLI's `on_error="skip"`. |
| `close_entry` | All six fast arms now consistently fail only b=20 (whole row); baseline fails b=1,8,9,15,16,20. Max finite replicate and point differences 0.0277778; all fast CLI arms flag it. |
| `split_exit` / `tiny_interval` | `split_exit` has matching masks but errors **0.00909091** point, **0.06666667** replicate, flagged by all. `tiny_interval`: baseline stops, six fast arms give finite results and flag. |
| `gaps_and_death` | All seven baseline-mode CLIs reject, rather than return NaN or empty data. All six fast **AJ** CLIs reject the empty grid; standalone Rust now exits 1 without panicking. |
| `infinite_time` / `nodelay_negatives` | All six fast arms reject both; baseline rejects Inf but **still computes** the negative-time case (finite, end 0.5). `negative_entry` is also deliberately unsupported by fast arms; see per-case log. |
| `quoted_id`, `whitespace_id`, `single_subject` | All seven now match exactly. |

**New R direct exception to the advertised validation:** `undefined_tail` has a valid early event and undefined later weighted hazards. The authoritative R baseline and five fast arms refuse. `cb_direct.R:85–90` indexes on `inc != 0`, then `sort()` drops the missing times. Its last grid position is 1.8, burden 0.5; it returns **20/20** with no flag and silently drops later event times rather than refusing. A two-order variant makes another order retain time 5; the point-only `MCC_direct()` returns **NaN** at 5 because it returns before the check in `cb_result` (`cb_direct.R:121–123`, `cb_common.R:33–37`); the bootstrap call correctly errors. Validate per-order increments before grid construction, and apply the same point check before both returns.

**CSV.** `rust/src/main.rs:21–58` implements parsing of one physical line, not a full CSV record stream. Quoted commas, doubled quotes, distinct whitespace, CRLF and UTF-8 BOM on the header work and agree with R. A valid embedded newline in a quoted ID is rejected by standalone Rust; the R and Python readers correctly accept it. The Rust reader skips blank lines and rejects five fields; standalone Python indexes an empty row and errors on blank lines, but silently drops an extra fifth field. The Rust numeric fields **are** trimmed (`:55–57`); ID whitespace is preserved, which is the meaningful fix. The standalone Python APIs also accept `np.nan` IDs, unlike R's missing-ID check; in the literal `NA` CSV case that becomes an actual R reader/validator difference, not a benchmark-data mismatch. An additional Rust CLI issue: task list name `name"quoted` exits zero but produces invalid timing JSON, because `main.rs:138–148` interpolates task name without JSON escaping.

**Weights and RNG.** Tested short and long 2-D arrays, flat arrays and negative, NaN and Inf weights, and cause 1.9 under both Python kernels; each rejected, and correctly shaped finite nonnegative arrays still work (`core.py:49–54,194–206`). A new forced scheduling test established the Python RNG race, rather than merely noting shared state: thread A pauses **after** setting generator state, thread B draws completely, then A continues, using B's state. The unmodified `r_sample_indices(2017,1000)` produced **1,000/1,000 positions different** from its serial stream; B matched its own serial stream. The tracing hook only schedules threads, it does not change RNG operations. `rrandom.py:21–42` needs a local generator or a lock around **state set plus all draws** if Python calls can be concurrent. The serial benchmark lanes are unaffected. Standalone Rust owns samplers per thread; this finding is about standalone Python, not Rust.

### 4. Comparison and robustness gates

#### Exhaustive saved-output check (not `compare.py`)

I enumerated expected task CSVs, demanded all outputs, compared time grids using binary64 bits with round-trip decimal parsing, checked all values finite, and independently verified the nearest-rank limits. **All maxima and worst task IDs are unchanged** for all six fast arms; all six agree with each other bitwise on both suites. Fresh point binaries retained from the first audit continue to match the saved R baseline. Full fast and edge logs were regenerated; **full `r_baseline` is the earlier 09:24–10:22 run**, not freshly rerun in this round (no `near_ties` field and original timestamp). This is reasonable for a byte-identical baseline, but “full_* were rerun” is not literally true.

| Suite | Tasks / replicate values per arm | Max point | Max replicate | Max limits | Max relative |
|---|---:|---:|---:|---:|---:|
| Full | 372 / 17,772,000 | 7.006173419199513e-12 | 1.0517919868391346e-11 | 1.3866685577568205e-12 | 2.0144075857071806e-11 |
| Supplied edge | 9 / 66,600 | 2.220446049250313e-15 | 3.019806626980426e-14 | 4.440892098500626e-15 | 1.1589043311442847e-14 |

#### Revised comparator

`python bench/test_compare.py` passed **13/13** (it is a script; `unittest discover` runs zero tests). I replayed all six previous fixtures: missing reference, NaN point/Inf cell, wrong limits, signed zero and short replicate width now fail. **Both runs with an entire task of all-NaN replicates still pass**; a valid producer cannot issue limits with zero successes. Adjacent positive doubles were correctly distinguished in the current pandas environment; signed-zero case also rejected.

Still reproducible `--fail-above 1e-9` false passes:

- **All-Inf row** accepted as a valid failed row, and **zero successful replicates** accepted. `compare.py:88–101` tests “no finite element”, not “all NaN” and not `>=2` valid rows.
- **Identical Inf time**, **identical descending grid**, and **a binary file with a trailing byte** all pass (`:46–54,81–86`). A malformed five-column curve CSV can be parsed as a pandas implicit index; two such files with the same extra column pass. With only one malformed file, arithmetic index alignment produced NaN differences and gated out, not an explicit format rejection.
- **Truncated replicate run with bad saved limits**, and **corrupted trailing replicate in a longer run** pass (`:62–63,79,84–96`). Prefix comparison is a valid deliberate mode for the reference-engine comparison, but not a full validation gate. The “fewer replicates” unit test changes the replicated simulation rather than preserving the prefix (`test_compare.py:23–33,78–79`), so its exit 1 does not test this case. Require equal lengths or an explicit prefix mode; validate the complete files before slicing.
- **Matching but impossible CI bounds** pass. Equality alone is not percentile validation; I verified limits separately on the actual data. An empty reference exits 1 with an `AttributeError` in `summarise`, not a clean refusal. `bench/report.py` inherits the comparison behavior; its time-log loader can still silently drop missing logs and its near-time paragraph uses one selected run and `fillna(0)` (`report.py:36–61,455–470`). For the supplied runs the independent checks find no actual discrepancy or omitted result.

#### Robustness test and new inputs

Reran `bench/test_robustness.py` exactly as shipped, redirecting its table to verification storage. **Exit 0, “violations: none”; table byte-identical** to `results/robustness-table.md`. I ran **13 new synthetic datasets** plus 10 old fixtures via the same `run_arm()` and `classify()`, retaining actual stderr and independently reading results; the three unflagged counterexamples above account for **18** policy violations. The other new CSV/invalid cases and the `undefined_tail` exception are documented above and per-arm logs are retained. The expected-header order was used for the five-field test (extra field on every data row). Minor publication error: `data/build_test_data.py:54–55` and the table say `entry_exit_cross` has a subject entering after their own exit; actually one subject enters at the **same** time as other subjects exit, and every subject has a positive-length interval.

`bench/test_robustness.py:39–69,85–96` does not prove its stated property. Direct probes of `classify()` passed two partial-NaN rows with the **same failed mask but different finite values** as `matches`, accepted an **all-Inf failed row** in place of a NaN row, and returned `no reference` before checking such malformed replicates. Exit 0 with no output files is classified as acceptable `errors`; a panic is treated like a clean input refusal. There is no minimum number of good rows, checking of per-case expected successes, or validation that the flag is a positive integer and actually explains the disagreement. The relative tolerance is intentional (I verified a 0.025 absolute discrepancy at reference peak 5e7 passed), not proof against every meaningful absolute difference. Align the two comparators' strict validation and give each fixture expected outcomes, not simply a list of disallowed classes.

### 5. Timing and claims in the published text

`bench/report.py:53–59` now uses **only baseline `stage_bootstrap`** (the bootstrap already includes its own original point). I independently summed the 33 matched solo tasks × 100 replicates and checked that every saved job succeeded. Baseline **189.314 s** analysis (plus excluded separate point **6.572 s**), whole-job CPU **232.545 s**. The new section 6 figures follow from the raw logs:

| Arm | Saved solo analysis (s) | Ratio |
|---|---:|---:|
| R direct | 5.210 | 36.3367× |
| R + Python | 1.071 | 176.7638× |
| R + Rust | 0.949 | 199.4879× |
| NumPy | 0.835610 | 226.5578× |
| Numba | 0.459988 | 411.5627× |
| Rust | 0.276996 | 683.4529× |

#### Fresh one-process timing sanity check

Three input files, arm commands from `bench/arms.py`, one process at a time. Analysis times exclude file I/O and the separate base-case point pass, like the updated report.

| Task | Fresh baseline 20: analysis s | Fresh baseline: s/rep | Saved baseline solo / full: s/rep | Fresh 100 analysis s: direct / Numba / Rust |
|---|---:|---:|---:|---:|
| `hl_i01_g15_c01` | 0.288 | 0.01440 | 0.00895 / 0.015268 | 0.092 / 0.005342 / 0.001738 |
| `sj_i01_c01` | 0.677 | 0.03385 | 0.02625 / 0.035929 | 0.175 / 0.018606 / 0.011158 |
| `dummy` | 15.155 | 0.75775 | 0.67222 / 1.20071 | 0.517 / 0.048116 / 0.039219 |

Fresh 20-vs-20 aggregate analysis times were **16.120 / 0.367 / 0.023679 / 0.012749 s** for base/direct/Numba/Rust, or approximately **44× / 681× / 1,264×** for the three fast arms. This is a sanity check on this particular task mix and load, not a rerun of the 33-task ratios. All timed replicates succeeded. Durations including startup and I/O, commands and seed policy are in `timing.log` and per-task logs.

Review of explicit wording:

| Location | Wording that needs qualification |
|---|---|
| `results/CB-optimization-summary.md:15,19–29` | “The same results … 36 to 683 times faster” is supported **on the tested inputs, for this analysis metric**, not end-to-end or in general. “Nothing else running” is not measured; one scheduled job at a time is. The right column is packed-job **CPU** times for the fast arms (e.g., R+Python 25.093 s CPU vs 27.809 s wall); baseline 3.3 hours is summed CPU from the array, not one packed run. Label the column accordingly. |
| `results/CB-optimization-summary.md:35–41` | Full/edge accuracy and exact fast-arm agreement are supported. The 6e-15 `survfit` reference-engine comparison was **22 tasks, first 100 replicates**, not all 372. “Exactly the same subjects” is supported for tested default serial draws, not concurrent calls into Python's shared RNG or arbitrary R RNG settings/ID types. |
| `results/CB-optimization-summary.md:49–55,59` | “Found, and fixed” and “every arm refuses” are too broad: unchanged base R computes negative-time data, fast arms compute some inputs R rejects, and R direct can return truncated/NaN output. “They now warn when the data contain such pairs” needs “heuristic, raw full-data order only.” The stated near-tie and AJ generalizations are refuted by the fixtures; the numerical **test-suite** bounds and the exact-tie explanation there are supported. |
| `results/reproducibility-report.md:11,102,106,171–179` | Equal replicate curves do **not logically imply** identical draws (e.g., subjects with identical histories); the direct RNG test is the evidence. Use “0/372 tasks flagged by the heuristic,” not proof about each Surv fit/resample. Limit the robustness claim to tested cases and actual gate behavior; three counterexamples and malformed-array probes refute a universal claim. AJ agreement at 3.6e-15 applies to **point curves on 381 inputs**, not arbitrary inputs or AJ bootstrap replicates. |
| `results/reproducibility-report.md:200–215` and `results/reproducibility/notes_reproducibility.md:70–85` | Replace “all of which were fixed”: gate/validation/CSV/near-time fixes are partial. “Proper CSV (nothing trimmed)” omits multiline and numeric trimming. “Negative, infinite or non-integer inputs” means non-finite/negative **times** and invalid **causes**, and the rejection applies to fast arms, not unchanged baseline. The warning field is for successful fast-arm task logs; not present in full R baseline and not returned by R point-only APIs. Explicitly keep the u32/int32/FFI scale caveats and add the Python RNG race. |
| `results/reproducibility/notes_reproducibility.md:37–49,59–63` | Exact/near tie distinction and tested effect sizes are accurate; no statistical bound or monotone relationship to tie count follows. “Counts such pairs and warns” still needs qualification. The caveat about input failures and baseline default `stop` vs CLI `skip` is correct and should remain. `undefined_tail` is a new case where a finite result is not a valid whole curve. |
| `results/efficiency-report.md:36,170–177` | Correctly describes the exclusion of the repeated base-case calculation. “Analysis time” still excludes the hybrids' whole `prepare` stage, which includes per-task validation and subject grouping (`r/cb_hybrid_python.R:24–30`, `r/cb_hybrid_rust.R:22–28`); distinguish necessary per-input work from warm-up. Saved scheduler counts verify concurrency, not host-wide idleness. |

### 6. Remaining risks, commands, and limits

1. **Statistical silent divergence:** `near_ties=0` misses both actual shifted-Surv coalescence and bootstrap-only coalescence, and says nothing about unmatched failure masks.
2. **Incomplete gate and validation:** reported equality and a passing robustness run can admit malformed outputs; validate actual benchmark/task data separately, including all rows, finite times and the percentile contract. Do not ship R direct with undefined increments dropped silently.
3. **Concurrent Python bootstraps:** the shared mutable RNG can silently corrupt the serial-equivalent subject draws. Keep the Python sampler serial until the seed/reset/draw scope is isolated.

Run from the project root. Files under `$D` and the earlier verifier directory are local verification evidence; **no new project files other than this report**, no edits to saved runs, and no installation/rebuild. The robustness script's temporary directory was directed under verification storage. The complete builder arm command lines are retained in `timing.log` and `cases/*.process.log`.

```bash
source bench/env.sh
D="$CB_LOCAL/verify/reverify"
export TMPDIR="$D/tmp" PYTHONPYCACHEPREFIX="$D/pycache" NUMBA_CACHE_DIR="$D/numba-cache"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cmp r/MCCfunctions_Revised.R "$HOME/Downloads/MCCfunctions_Revised.R"
python bench/test_compare.py
python "$D/comparator_audit.py"
python "$CB_LOCAL/verify/compare_saved.py" > "$D/exhaustive.log"
python bench/test_robustness.py --write "$D/robustness-table.md" > "$D/robustness.log" 2>&1
cmp results/robustness-table.md "$D/robustness-table.md"
python "$D/new_cases.py" bootstrap_only_tie shifted_reverse_pair order_loses_delayed undefined_tail
python "$D/new_cases.py" gaps_and_death infinite_time nodelay_negatives entry_exit_cross close_entry \
  split_exit tiny_interval single_subject quoted_id whitespace_id csv_crlf csv_double_quote \
  csv_multiline csv_bom csv_five_fields csv_blanks csv_literal_na fractional_status negative_entry
Rscript "$D/tie_diagnose.R"
Rscript "$D/r-api.R"
python "$D/probe_api.py"
python "$D/extra_cli.py"
python "$D/timing_recheck.py" saved
# Run after all other verification processes finish.
python "$D/timing_recheck.py" | tee "$D/timing.log"
```

I did not rerun the 372-task baseline, prove safety on arbitrary inputs, stress huge index allocations, verify Rust/library build history beyond the installed release artifacts and observed behavior, profile cluster performance, or reenact the original papers' analyses. The underlying AJ and installed-`crprep` reference checks are in the first report; the base-case file still has its original SHA-256.

## Independent re-verification of the third cumulative-burden revision

16 December 2026 · laptop and copied cluster artifacts only · no cluster connection

### Verdicts

| Change | Verdict | What was verified |
|---|---|---|
| **1. Near-time guard** | **PARTLY FIXED** | The maximum-based argument excludes coalescence of **distinct original numeric ages** after preparation and the small shifts, under the bounds below. It does **not** exclude merging distinct **shifted** representations of one exact age or establish numerical equivalence. With `near_ties=0`, all six fast arms silently differed on a five-subject days-scale input by **0.01053** point and **0.08571** replicate. All five named robust near-tie cases now flag. |
| **2. Own-replicate limit validation** | **FIXED for the limit contract** | 24/24 unit tests passed; all previous false-pass traps now reject. Exact rank-limit comparisons agreed across all saved laptop outputs and in a cross-writer binary64 test. Duplicate manifest entries and inconsistent timing metadata can still pass; the gate checks numerical results, not full provenance. |
| **3. Hazard handling** | **PARTLY FIXED** | The four kernels check/clamp the same mathematical hazard at observed positive-weight events before multiplying survival. They do not reproduce the baseline's expanded-row checks or finite-precision arithmetic. A fresh 100-replicate test gives **82** successes in R and **83** in every fast arm: replicate 48 has an invalid weighted hazard only in R. |
| **4. Analysis + set-up** | **FIXED as a reported metric** | The new columns reproduce from raw logs in sections 1 and 6; they include the hybrid preparation and standalone Numba warm-up. These are arm-clock subtotals, not interchangeable with process startup, end-to-end wall, or CPU. |

### 1. Guard: what the proof does and does not prove

`core.py:19–30,111–129`, `kernel.rs:163–181` and `cb_direct.R:32–48` use adjacent distinct full-data ages, after matching `SCI_fast`'s `exp(-13)` shift for `time == Tstart`. For an event order, a resample retains a subset of its original rows; repeated draws do not add original ages. If all adjacent gaps of the sorted full set exceed `sqrt(eps)*max(1,max(abs(age))) + 1e-9`, then all pairs from distinct raw ages exceed that cutoff. The censoring fit uses `(a, x + prec*I(censored)]`; the reverse fit uses `(-x, -(a + 2*prec)]`, for `prec=1000*eps`. Base `aeqSurv` sorts unique **finite** start/stop values of each fitted `Surv` object, then merges adjacent gaps if `dy <= tol` or `dy / mean(abs(y)) <= tol`. Thus the mean, including in the all-negative reverse time axis, is at most the maximum absolute age including the shift. The shifts can shorten a gap and increase that bound, but the margin comfortably exceeds both effects: a displacement that survives round-to-nearest is at most about twice the explicit `2*prec` shift. A chain cannot bridge distinct raw ages without an adjacent link between distinct raw ages. The expansion's stops (`tms`) are original cause-1 stops; it occurs **after** the fits. `weighted_KM_fast` uses exact expanded start/stop values and does not call `aeqSurv` on them. I found no counterexample to this **distinct-raw-age** argument on valid, finite input.

Two qualifications are material:

1. **The docstring's literal “cannot merge any times” is false.** An exact shared age can become two distinct *shifted* values: `years_exact_ties` has 6 raw ages, `near_ties=0`, but the actual forward `Surv` starts/stops have **7** distinct values before `aeqSurv` and **6** after it. This is the intended exact-tie treatment in the supplied years-scale data. All six fast arms match this test to 1.11e-16 at 100 replicates. Wording should explicitly say “cannot merge two distinct prepared raw ages.”
2. **The guard cannot justify equivalence, even without any merging.** `days_shift_rounds_away` simply multiplies the same five-subject input by 1,000. At age 5,000, `5000 - prec == 5000`, so the patched R query for the pre-time censoring survival returns **0.75**, not **1** (the latter is returned at age `5 - prec` in the unscaled fixture). The forward shifted censor-stop ties collapse at *addition*, not in `aeqSurv`; all six original distinct raw ages survive `aeqSurv` on both axes. The fast formulas still use `G(t-)`. R ends at **0.4976076555023924**, all six fast arms at **0.49090909090909085**, with the same binary64 grid, all 100 replicates successful, **no warning and `near_ties=0`**. Max point / replicate / limit absolute differences: **0.010526315789473717 / 0.085714285714285743 / 0**. This is not a refutation of the narrow distinct-age result; it is a separate, practical failure of the fixed epsilon used to implement the exact-tie convention. Common day-scale values can hit it: the subtraction already rounds away around age 2,048 on binary64 for this `prec`.

**Required positives and negatives.** Every fast CLI both warned and logged `near_ties=1` on `bootstrap_only_tie`, `shifted_reverse_pair`, `close_entry`, `split_exit`, and `tiny_interval` (100 replicates). The old unflagged `order_loses_delayed` now matches all 100 failure outcomes (77 successes), with `near_ties=0`. On `chain_near` the guard counts two adjacent pairs; `aeqSurv` collapses three points to one although the end-to-end gap exceeds its cutoff, as the chain argument predicts. On the full benchmark all **2,232** fast-arm logs explicitly have `near_ties=0`, no failures; the baseline does not log the guard. All nine benchmark edges in all fast arms also logged zero.

**Entry exactly equal to exit.** `days_event_at_entry_merge` uses days-scale ages with an event at entry 16,000. The post-adjustment separation is about **2.26e-6**, versus **2.70e-4** actual mean-based coalescence cutoff; the unchanged base R dies with `aeqSurv ... effective length 0`. All fast arms flag and return finite results, not a match to a defined R estimate. In `days_event_at_entry_conservative`, a 30,000 outlier and many low distinct ages cause the maximum-based guard to flag while neither full-data fit merges (359 unique values before and after; actual cutoff 1.65e-6) and the **full input** R point matches the fast point. The warning is conservative, not proof that the full-data fit merged. At 100 draws 40 baseline replicates fail with effective-length-zero versus zero fast (limits differ **0.002849**); see local logs. “Calendar dates are at least a day apart” does not cover the *artificial* entry shift or floating-point cancellation in the small `prec` lookups.

**AJ scope.** In `close_entry`, fresh `survfit(..., id=)` ends at **0.5** under default `timefix=TRUE`, versus **0.44444444444444453** with `timefix=FALSE`; all six fast AJ arms give the latter. The 381 supplied point-curve agreement at about 4e-15 from the previous audit is a test-set result. The fast AJ is an exact-input-time estimator, not a promise to reproduce default `survfit` on near ties, contrary to the unqualified “identical to `survival::survfit`” in the summary table.

### 2. Limit validator and remaining gate blind spots

- `bench/compare.py:45–83` validates entire replicate files *before* any prefix comparison: finite strictly increasing times, finite point/limits, only whole NaN failed rows, at least two successes and exact percentile consistency. `:86–120` rejects a different `nboot` unless `--allow-prefix`; even with opt-in the full files' limits are checked (cross-run intervals are not compared when counts differ). A clean comparison to an empty reference now fails without the old traceback.
- R `%.17g`, Python binary64 `repr`, and Rust `{:?}` round-trip tested directly with **159,930 values per writer**: random finite binary64 bit patterns plus signed zero, subnormals, maximum finite double and representative decimals. The installed pandas 3.1.2 parsed **zero bit errors**. `read_csv` is not explicitly configured for round-trip precision; do not infer this across arbitrary pandas/parser versions. An explicit round-trip parser or Python's `float` would make that dependency clear. Equality of **limits** is numeric (`+0 == -0`), unlike time-grid equality; this is harmless for probabilities but not a bitwise assertion.
- Order ranks match integer `(nv+39)//40`, `(39*nv+39)//40` for the tested counts, including every `nv=2..2,000,000`, ±1,000 around `2^31`, and actual duplicate values/whole NaN rows bracketing the 40/80/1000 boundaries. I found no percentile-only false pass/false rejection with valid stored replicates. The implemented ranks and equality cannot detect **jointly wrong replicates and limits**: for instance, if both runs contain corrupt but internally consistent replicates, there is no independent truth in this validator.
- **All six original traps now fail**, as do shared all-Inf or all-NaN replicates, shared non-finite times, descending grids, trailing binary bytes, both malformed five-field curve files, wrong shared limits, different counts without opt-in, invalid extra replicate tail and empty reference. **New traps that still pass:** a duplicate manifest task silently overwrites another (`compare.py:90`); a `n_success=0` timing log for a valid-looking replicate file is ignored; mutually matching negative/decreasing point burdens pass. The latter two are out of scope for percentile equality but matter if treating the gate as a general validity/provenance check.
- The current `bench/test_robustness.py` calls `problems()` and fixes the earlier classifier's all-Inf/partial-NaN blind spot; 24 checked fixtures pass, table identical to the checked-in table. It still uses `raw.size` rather than byte length and bypasses the comparator's CSV layout checks (`:45–56`); a trailing byte would be ignored there, and invalid reference results become “no reference.” A warning from some other order is still sufficient to classify a difference as flagged, not proof of causation. The day-scale and extreme-weight cases below are not in its 24-case suite.

### 3. Hazard tests: clamp is aligned, computations and validation are not

`MCCfunctions_Revised.R:84–109` validates **every expanded row** for finite starts, stops and weights, strict `start < stop`, and nonnegative weights before computing any hazards. It then groups all event weight by time, sets `keep=event_weight>0`, computes the ratio at those times only, rejects nonfinite or values beyond the inclusive `[-1e-10,1+1e-10]`, and clamps **before** `cumprod`. In the ideal arithmetic of the benchmark, cause-1 rows have weight 1, so that active-event set is exactly `w1>0` and no test of risk with zero event weight is required. The four fast kernels now implement the same check and clamp on **their own** hazards (`core.py:150–162`, `numba_kernel.py:91–109`, `kernel.rs:287–296`, `cb_direct.R:70–84`). AJ/non-delayed paths correctly do not pretend to run the weighted baseline hazard check. This does not reproduce all the baseline preconditions, its cumulative expanded risk arithmetic, or its overflow/underflow behavior. Example: finite hazard 0 passes even if it is the quotient of a finite event count by an overflowed `+Inf` denominator.

**Fresh discrepancy with the actual R hazard check, not only a theoretical example.** `replicate_hazard.csv` has **1,249 subjects**, two long-followed bridge subjects, early competing events and successive entry cohorts, no near ties. On **replicate 48**, the unchanged baseline's expanded weights are all finite, maximum **3.114e307**. At the final event, its cumulative start and stop sums are both `Inf`, so `risk=Inf−Inf=NaN`, and `weighted_KM_fast` throws **`Invalid weighted hazard; inspect risk sets`**. In the fast calculation the cumulative competing-event term overflows independently; final denominator is `Inf`, so computed hazard is 0 and passes. The baseline CLI skips that replicate, while **all six fast arms retain it without warning (`near_ties=0`)**, giving **82 vs 83** successes. Other compared values and limits happen to match on the fixed output grid. A second fixture (`risk_sum_overflow`) triggers the same weighted hazard error on the **full point**; all fast arms give finite results, with no reference estimate. A nearby control (`risk_sum_overflow2`) matches 55/100 successes, showing the distinguishing factor is arithmetic, not all staggered entry patterns.

**Separate silent numerical failure:** `reciprocal_overflow.csv` has **1,034 subjects**, including many later entrants. At early death the weight product is **8.69e-311**. A ratio of two such small weights is representable (the reference expanded weights are finite with max 1), but the fast `1/weight` accumulation overflows to `Inf` and is multiplied back after overflow. All six fast arms drop the event at time 3: baseline ends **0.5**, fast **0.25**, `near_ties=0`, both have 85/100 successful replicates. This is a grid and estimator discrepancy on valid full input, not a near-tie failure. Use stable/scaled ratio accumulation or an explicit overflow check with a base-case fallback when exact matching is required. A policy of simply refusing such inputs is safer than returning a value, but not exact equivalence with the authoritative R code when it succeeds. These are synthetic stress cases; there was no hazard failure in the stored real suite.

### 4. Laptop benchmark and timing recheck

Independent binary64 re-read (no builder comparator) checked task coverage, exact byte sizes, finite numbers, increasing bit-identical time grids and exact own-replicate rank limits. All six fast arms agree bitwise, and every maximum is unchanged:

| Suite | Tasks / replicate values per arm | Max point | Max replicate | Max limits | Max relative |
|---|---:|---:|---:|---:|---:|
| Full | 372 / 17,772,000 | 7.006173419199513e-12 | 1.0517919868391346e-11 | 1.3866685577568205e-12 | 2.0144075857071806e-11 |
| Edge | 9 / 66,600 | 2.220446049250313e-15 | 3.019806626980426e-14 | 4.440892098500626e-15 | 1.1589043311442847e-14 |

I confirmed the timestamps and task counts for `full_*`, `edge_*`, `packed_*`, `solo_*`, `aj_rust`, and the four thread logs. The full baseline is reused (09:25–10:22 local); the baseline file still matches the supplied download, SHA-256 `74f58cc30404175db351589b4f2574180d50a23c1537480cc5f1b5b4ece525fe`. The full/packed float64 outputs match for all six arms, and the newly saved Rust 1/2/4/8-thread dummy files are byte-identical (10,000 replicates). I did not launch eight workers. No benchmark was rerun for this accounting check.

`bench/report.py:53–59,168–198,290–317` adds `load + stage_prepare` (when present) to the same analysis stage sum; for the baseline analysis is the inclusive bootstrap stage, excluding the redundant point pass. Each exact analysis / analysis-plus-setup ratio below reproduces the printed rounding in efficiency report §§1 and 6. Baseline denominators are **12,693.177 / 13,161.057 s** full and **200.741 / 223.311 s** solo.

| Arm | Full analysis / with setup | Solo analysis / with setup |
|---|---:|---:|
| R direct | 42.457 / 41.483 | 32.785 / 31.532 |
| R+Python | 282.441 / 10.873 | 160.850 / 3.180 |
| R+Rust | 310.696 / 217.330 | 193.206 / 98.985 |
| NumPy | 133.447 / 98.007 | 226.316 / 71.910 |
| Numba | 378.181 / 62.527 | 384.266 / 19.936 |
| Rust | 761.005 / 767.935 | 620.580 / 654.264 |

**Fairness.** Standalone Python clocks `load` from after the initial standard-library imports, through NumPy import and `api.warm_up`, which loads/compiles Numba (`python/run_task.py:9–21,40–42`). So warm-up is excluded from *analysis* but **included** in *analysis + set-up*. R `load` wraps its `source()` branches, not launching R, parsing arguments or loading the task list (`r/run_task.R:16–43`). The hybrids add per-task validation and grouping **and** first-use foreign runtime/kernel work through `prepare`. R direct does per-task checks in analysis; summing setup now removes that accounting advantage for the hybrids. Rust starts its clock at `run()` and includes reading the task list in `load` (`rust/src/main.rs:70–94`); R/Python do not account for that I/O in their `load`. No arm's subtotal counts every interpreter or launcher startup, and all exclude timed input/output CSV/binary work, benchmark-runner overhead and the separate baseline point pass. The baseline still performs that pass on actual jobs, and the other estimator checks are not equivalent (see above). Cite the precise metric; use accounting CPU and scheduler wall for job cost (including separate point, launcher, I/O and queue where relevant). “Nothing else running” is not established by knowing one job was scheduled.

### 5. Cluster: confirmed historical binary equality; latest comparison not independently complete

I read only files already present locally. The `runs_x/full_*` entries are symlinks to laptop runs, not cluster copies. For the **previous** cluster run I independently read `runs_x/hpc_full_rust/out` and `hpc_full_r_baseline/out`, checking all 372 tasks, finite output, exact ranks and matching grid bits. Results:

| Comparison | Max point / replicate / limits (absolute) | Max relative |
|---|---|---:|
| **Current laptop Rust vs previous cluster Rust** | **0 / 0 / 0**, no bit mismatches for any grid, curve, limit or replicate, 17,772,000 replicate values | 0 |
| **Previous cluster Rust vs previous cluster R** | 4.987121826616203e-13 / 7.627232179174825e-13 / 3.843592111252292e-13 | **1.4607787995857851e-12** |
| **Laptop R vs previous cluster R** | 6.5074612365378925e-12 / 1.0202172440187951e-11 / 1.7710277688820497e-12 | **1.953935170747257e-11** |

The **latest** copied `results/hpc/reproducibility-report-hpc.md` reports maximum relative **1.5e-12** for each arm, consistent with the older raw Rust data, but the latest float files and per-task comparison evidence for the other arms are not in `results/hpc/`. The report also shows small nonzero differences between cluster direct R and standalone Rust; do not extend the laptop six-way bitwise claim to all cluster arms. The historical Rust equality is verified, not latest cluster identity or latest all-arm accuracy.

**Needed to close this:** Copy the current seven cluster `full_*` task manifests and their 372 × `out/PREFIX.curve.csv` and `out/PREFIX.reps.f64` files. Include `PREFIX.time.json` (or its existing consolidated task log) and run revision/tool versions for provenance. If the current baseline or Rust outputs are byte-identical to the previous cluster artifacts already here, a cluster-generated **per-task SHA-256 list** naming curve and replicate files with the run ID is sufficient to reuse the copies. Matching a CSV **text** hash proves it is identical; if only its decimal formatting changed, raw CSV or a canonical little-endian binary64 checksum of its four columns is needed. The five other arms still need their float artifacts for an independent tolerance calculation. No subject-level inputs or cluster access are needed. For the latest cluster stress-test equivalence, supply stdout/exit status of both test scripts and the generated table.

**Cluster accounting checked independently:** all seven copied full accounting files show 372 exits and zero job errors. Base R totals **15,875.96 s CPU** (4.41 h) and **1,308 s submit-to-end** (21.8 minutes); packed Rust **19.73 CPU s**. The latest full Rust data show **165 s submit-to-end** (2.75 min), **56.8 CPU s** and only **20 s from first start to last finish**—not the summary's five minutes, though queue/scheduler delay plainly matters. Latest thread logs show bootstrap **7.1849 to 1.1281 s** (6.37×, not 6.8 to 1.0 s as printed); latest cluster thread output equality cannot be re-established from timings. The baseline schedule reached about **139** concurrent reported intervals by the report's method, not clearly 100; second-resolution clock logs are not precise occupancy traces. The “cluster's processors are about 1.4 times slower” sentence describes timings under these jobs (19.73 cluster vs 13.7 laptop packed Rust CPU, about 1.44), not a portable processor speed ratio.

### 6. Public wording and other changes

| File and lines | Evidence / qualification |
|---|---|
| `results/known-limits.md:9–11` | Replace item 1's blanket proof with the narrow distinct-raw-age guarantee and separate days-scale warning. Item 2 can say the validator verifies limits of the saved successful replicates (not validity of the replicates themselves). Item 3 is only partially fixed; the b=48 hazard test shows why, beyond zero-length intervals. Item 7's analysis-plus-setup column is implemented; retain metric distinctions. |
| `results/known-limits.md:4–5,12–15,21–22` | Benchmark numerical maxima unchanged; no sweeping claim about all unsupported inputs. Case-by-case baseline restrictions and CSV limitations remain. Some size guards have been added, but `core.py:72–73` checks rows before `numba_kernel.py:124–125` casts **up to 2× as many distinct time positions** to int32. A row-count cap alone does not bound that cast at signed-int32 range. Rust's unsigned width is separately bounded by `kernel.rs:85–89`; public sparse group indices are still assumed dense (`:102,132–155`). Hybrid R+Rust now guards the output allocation product, not every possible allocation. `spot_check.sh:18–28` tests **first tasks and first draws only**, not a proof against all of these. |
| `results/CB-optimization-summary.md:35–45`; `README.md:24–37` | Current §6 gives **33, 161, 193, 226, 384, 621×**, not the stale ratios presented as current here (e.g. Rust 590× and R+Python 173×). Historical measurements may be retained if labeled by run. Packed Rust is **13.7 CPU s** and **15.1 elapsed s** in current laptop §4. README's “13 seconds” needs a metric and revision. |
| `results/CB-optimization-summary.md:63–67,127` | The comparator now has **24**, not 23, laptop tests; cannot infer which revision ran on the cluster from copied report text. “Every arm refuses it or fails the replicate as a whole” conflates treatment of its own nonfinite result with matching the baseline's failures. Old raw-time misses are fixed for the cited examples; the new counterexamples invalidate a general guarantee. I did independently replay the original two-thread race: both streams now match serial (thread-local sampler at `rrandom.py:26–43`). |
| `results/CB-optimization-summary.md:73–85` | The `crprep` mechanism is correct: `summary.survfit` preserves request order and the installed copy applies two wrong re-indexings. Fresh first-order dummy CIFs are **0.5360007993** installed, **0.4999567820** after permuting, **0.6492793730** patched. “Stops if code is not exactly what it expects” overstates the source-fragment checks (`MCCfunctions_Revised.R:20–69`); they are not whole-source validation. Not **every** comparison uses the patch (AJ and installed diagnostic comparisons do not). The **1e-14 weights** comparison was an independently derived dummy first-order product-weight check (~1.07e-14), not weights checked in all arms/data. “Faulty version is the only one that disagrees” is false without scope; patched differs from AJ on ties and from the fast approximation on new cases. Never interpret 0.04% as a bound for untested or older analyses. |
| `results/CB-optimization-summary.md:89–107`; `README.md:45–52` | **253 of 2,318** counts distinct *first-order* dummy censor times sharing a cause-1 or cause-2 exit; clarify what is counted. The displayed convention follows independently derived censoring weights: AJ is equivalent here to removing both failures before making the tied **censoring-weight** denominator; AJ itself need not compute censoring weights. The R code **usually** keeps those failures in that denominator because coalescence undoes the forward stop nudge, but the exact behavior depends on numerical scale, not just package versions. The actual tolerance is scale-dependent and uses mean absolute **unique fitted** times, not an absolute `1e-8` applied to all ages. The **0.04%, 0.15%, 28%** figures are correct as rounded empirical maxima for the full input set, half-year edge, and extreme synthetic case, respectively (previous independent maxima 0.035801%, 0.148195%, 28.3186% of peak baseline); neither a universal bound nor a monotone rule about tie counts. Confirmed dummy ends **1.30873068 vs 1.30881259**; grouped HL at age 50 rounds identically to one decimal (403.5 and 90.9 per 100). “Identical to `survival::survfit`” and “too small to change any conclusion” exceed those data. |
| `results/CB-optimization-summary.md:121–127`; `README.md:169–172` | Historical cross-machine Rust equality and previous Rust/cluster R tolerance verified. Label latest all-arm accuracy and current cluster Rust equality **reported, not independently verified** here. New copied log timings contradict two stale figures above. “About 2e-11” is **relative** for the laptop/cluster R comparison; largest absolute replicate difference is **1.02e-11**. This plus prior `survfit` reference results supports rounding, not a proof of sole cause just from comparing machines. |

### 7. Reproduction and scope

Run from the project root. Private verification code, synthetic CSVs, per-arm process logs and independent outputs are under `~/cb-optimization-local/verify/reverify2/`. The following use only local data. The harness writes the precise `bench/arms.py` commands to `cases-*/*.process.log`; for example each baseline task uses `Rscript r/run_task.R --arm baseline --list FILE --nboot 100 --estimator baseline`, and each Rust task uses `$CB_RUST_BIN --list FILE --nboot 100 --estimator baseline`.

```bash
source bench/env.sh
D="$CB_LOCAL/verify/reverify2"
export TMPDIR="$D/tmp" PYTHONPYCACHEPREFIX="$D/pycache" NUMBA_CACHE_DIR="$D/numba-cache"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python bench/test_compare.py
python "$D/comparator_traps.py"
rustc "$D/float_writer.rs" -o "$D/float_writer"
python "$D/limit_audit.py"
python bench/test_robustness.py --write "$D/robustness-table.md"
cmp results/robustness-table.md "$D/robustness-table.md"
python "$D/new_cases.py" 100 baseline days_shift_rounds_away years_exact_ties days_event_at_entry_merge \
  days_event_at_entry_conservative chain_near inactive_invalid_order sparse_origin_bins order_loses_delayed \
  bootstrap_only_tie shifted_reverse_pair split_exit close_entry tiny_interval
python "$D/hazard_cases.py"
Rscript "$D/timefix_hazards.R"
Rscript "$D/find_hazard_replicate.R"
python "$D/new_cases.py" 100 baseline replicate_hazard reciprocal_overflow risk_sum_overflow risk_sum_overflow2
python "$D/hazard_detail.py"
Rscript "$D/diagnostics.R"
python "$D/new_cases.py" 100 aj close_entry
python "$CB_LOCAL/verify/compare_saved.py"
python "$D/saved_audit.py"
python "$D/more_saved.py"
python "$D/public_numbers.py"
```

Not independently checked: latest cluster numerical equality without the files listed above; genuine cluster occupancy and wall/CPU clock accuracy; older R/pandas versions, multi-billion-record capacity, and reproducing the two published papers. I did not connect to St. Jude, rerun the full baseline, run the report generator (it would overwrite current reports), or modify project inputs/source or stored runs.

**Top remaining risks:** (1) exact-tie numerical divergence at ordinary day-scale ages despite a zero near-time count; (2) rare large-weight overflow changing the retained bootstrap sample or deleting genuine curve steps; (3) treating the latest cross-machine and release-gate results as independently verified when raw cluster outputs or run provenance are missing.

## Builder's response to the independent verification

Three rounds. After the first report (`sol-verification.md`) the code was changed and the benchmarks rerun; the
verifier then checked the changes (`sol-reverification.md`); the code was changed again, and the benchmarks, tests and
reports were rerun a second time. The third report (`sol-reverification-2.md`) checked the second round's changes to four items; its findings and what was done are at the end of this page. This page says, for each finding, what was done and what was not.
"Not fixed" means the code still has the limitation; the documents say so.

### Round 1: nine ranked findings

| # | Finding | Action | After round 2 |
|---|---|---|---|
| 1 | Near-tied times give different results without notice | Pairs of near-tied times are counted and warned (`near_ties`) | Partly fixed: see round 2, finding 1 |
| 2 | Comparison tool passes bad results | `bench/compare.py` rewritten; `tests/test_compare.py` | Partly fixed: see round 2, finding 2 |
| 3 | Inconsistent failure handling, `Inf` not a failure | A replicate with any non-finite value fails as a whole in every arm; a non-finite curve is an error | Fixed for the cases tested; see round 2, finding 3 |
| 4 | Standalone Rust merges IDs that differ by spaces | Proper CSV reader | Fixed except multi-line quoted IDs (not supported; refused with a message) |
| 5 | R arms refuse a single subject | Allowed | Fixed |
| 6 | Python accepts malformed weights, casts causes first | Checked | Fixed |
| 7 | The base case rejects or cannot evaluate some inputs | The base-case file is unchanged (byte-identical). Where it stops, the fast arms now stop or are listed as "no reference" in `results/robustness-table.md` | Not changed in the base case; documented |
| 8 | Narrow index types, unchecked products | Guards for more than 2^31 rows or subjects in Python, Numba and Rust | Partly fixed: other static concerns remain (see below) |
| 9 | Timing: repeated point calculation, hybrid accounting | The repeat (3%) is excluded from the base case's analysis time; wording of absolute and relative differences corrected | Partly fixed: see below |

### Round 2: the verifier's re-check

| Verifier's finding | Action |
|---|---|
| **1. `near_ties = 0` does not prove equivalence.** Three inputs differed silently: a pair that is a near tie only in some bootstrap resamples (`bootstrap_only_tie`), a pair that becomes one only after `survival`'s own time shifts (`shifted_reverse_pair`), and an order whose only subject with a non-zero entry time is missing from some resamples (`order_loses_delayed`) | The guard now warns within **twice** `aeqSurv`'s tolerance, which catches the first two (both are now in the robustness test, flagged). The third was a different mechanism, a failure the base case has and the fast arms did not: `crprep` fails in a resample when an order with events has no subject with a non-zero entry time. All arms now apply the same rule (replicate fails; if it happens in the full data, an error). **The guard is still a heuristic, not a proof.** For new data, run `bash bench/spot_check.sh WORKLOAD` (base case against a fast arm on a few tasks) |
| **2. The comparison tool still passes some malformed results** (all-`Inf` row, no successful replicate, `Inf` or descending times in both runs, a trailing byte, a fifth column, a truncated run, `low > up`) | All now fail. A truncated run needs `--allow-prefix`. 23 tests, and a test that counts a crash of the tool as a failure of the test. **Not done:** the tool checks that two runs agree, not that a run's 95% limits are the percentiles of its replicates; the verifier checked that separately on the actual data |
| **3. Failure handling** (R direct dropped a later event with undefined weights and returned a result; point-only R returned `NaN`) | R direct stops when weights are undefined at an event time, and every R entry point checks that the curve is finite. `undefined_tail` is in the robustness test |
| **4. Rust CSV**: multi-line quoted IDs fail; blank and extra fields are treated differently by the languages | Multi-line IDs are refused with a message and documented as unsupported in the standalone Rust program (R+Rust and Python read them). Python's reader now requires exactly four fields |
| **5, 6.** Fixed | Also: Python no longer accepts missing IDs |
| **7. Baseline limitations** | Unchanged, documented |
| **8. Index widths** | Guards added at 2^31; the remaining concerns are about inputs far larger than any here (billions of rows) and are not tested |
| **9. Timing** | The hybrids' `prepare` stage (loading the other language once per job, plus per-task checks and grouping) is not in "analysis time" and is reported under start-up; documented in the efficiency report |
| **New: shared random-number generator in Python** (a forced thread interleaving gave 1,000 of 1,000 wrong draws) | Each call has its own generator. Not used concurrently by any benchmark |
| **New: the robustness test could pass malformed results** (partly-NaN rows, `Inf` rows, exit 0 without results, a panic counted as a refusal) | It now uses the comparison tool's checks, and counts a panic or an exit with no results as a failure |
| **New: invalid JSON from a task name with a quote** (Rust) | Escaped |
| **Wording** (summary, reproducibility report, notes) | Revised: "nothing else running" is "one scheduled job at a time"; the right-hand column of the summary table is CPU time; the 6e-15 comparison with the reference engine is on 22 tasks and 100 replicates; "found and fixed" now says what is only partly fixed; the near-time warning is described as a heuristic |

### What a reader should take from this

- The numerical results on the 372 tasks and 9 edge cases, the bootstrap draws, the `crprep` finding and the speed
  ratios were confirmed independently, and none of the later changes altered them (the maxima are unchanged).
- Where the fast arms and the base case can still differ silently is on inputs with close-but-unequal times that
  the warning misses. None of the test data has such times (dates give times at least a day apart). The check for new
  data is `bench/spot_check.sh`.
- The verifier is another AI model. It had the same tools and the same data, not an independent statistician's view
  of the method; the choice of the tie rule, in particular, is not something either of us can settle.


### Round 3: the verifier's check of four items (`sol-reverification-2.md`)

The verifier rated the near-time guard and the hazard check as partly fixed, the limit check of the comparison tool as
fixed for the limits (with new blind spots), and the extra timing column as fixed. What I did, and what remains. **These changes were
checked by my own tests and reruns only, not by the verifier.**

| # | Finding | Action | Status |
|---|---|---|---|
| 1 | With ages of about 2,048 or more (days), the base case's tie-breaking shift of 2e-13 is lost in rounding, so it handles exact ties differently and the fast arms differ silently (`days_shift_rounds_away`: 0.4976 against 0.4909) | All arms count such an age in `near_ties` and warn; the test input is now in `data/synthetic` and the robustness table lists it as "differs (flagged)" for every arm | Flagged, not reproduced. Convert ages to years |
| 1 | The docstring said the guard "cannot merge any times" | Reworded: it cannot merge two distinct ages of the data; the two shifted copies of one exact age are the exact-tie rule | Fixed |
| 1 | The warning is cautious on some inputs (`days_event_at_entry_conservative`) | Documented as such | Left |
| 2 | The comparison tool passed duplicate task names, a time log whose success count disagrees with the results, and burdens that are negative or decrease; `test_robustness.py` compared a count of numbers with a byte length | All four added to `bench/compare.py` and `tests/test_robustness.py`; 5 new tests (28 in all) | Fixed |
| 3 | A weight below about 5e-309 makes a reciprocal overflow in the fast arms (`reciprocal_overflow`: 0.5 against 0.25); the base case fails a replicate when its sums of weights overflow (`replicate_hazard`, `risk_sum_overflow`) | A weight below 1e-100 at a competing event now fails the replicate (refuses the task, if on the full data) in every arm. The three inputs, run with 100 replicates, are refused by every fast arm | Fixed in the safe direction. The base case's own overflow rule is not copied: where weights lie between 1e-100 and 1e-308 the base case returns a number and the fast arms refuse |
| 4 | The report's added timing column | Accepted | Fixed |
| - | Wording of the summary and README: old speed ratios, 23 tests, "about 100 jobs", "5 minutes", "2e-11" for an absolute difference, the `crprep` source check, and others | Corrected in the summary, README and reports; the latest cluster accuracy is reported as checked by me, not by the verifier | Fixed |

The robustness suite now holds 35 inputs (11 of them from this round, in `data/synthetic/`); no arm returned a wrong number
without a flag on any of them. The full test set (372 tasks) and the edge cases gave the same maxima as before on the laptop and
on the cluster, and no real task triggered a guard.

# G. Limits

- Part C was timed on one laptop (Apple M3, 16 GB) and part E on the St. Jude cluster's `short` queue; the `standard` queue and full-size analyses were not tried.
- The Hodgkin lymphoma and SJLIFE tasks were assembled from the cohort files by the rules in `data/build_test_data.py`; they are not the published analysis files.
- `grid = "union"` and `type = "MCC"` of the R code are not implemented in the fast arms.
- The estimate for an analysis the size of the 2017 paper is an extrapolation.
- The R base case was timed with the file as supplied, with mstate 0.3.3 (the file's comments name 0.3.7).

### Known limits: what is not fully fixed, what it would take, and what follows if it is left

Updated after the third round of independent verification. "Effort" is my estimate of the work including tests and a
rerun of the checks. None of these items changed any number on the 372 test tasks, the 9 edge cases or the 35 stress
inputs. The fixes made in the third round were checked by my own tests, not yet by the independent verifier.

| # | What is not fully fixed | If left as it is | What fixing it takes | Effort | My advice |
|---|---|---|---|---|---|
| 1 | **The near-time and large-age warnings are guards, not a reproduction of the R code.** The R code treats ages closer than about 1e-8 times their mean as equal, in every bootstrap resample and after small time shifts. The fast arms use ages as given. They warn when two distinct ages are closer than the largest cutoff any resample could use (using the largest age, with a margin of 1e-9). They also warn when the ages are so large (about 2,000 or more, for example ages in days) that the R code's tie-breaking shift of 2e-13 is lost in floating point, because the R code then handles exact ties differently. The warning is cautious: it also fires on some inputs where nothing is merged | On ages in years from calendar dates (the test data) the warning never fires and the arms match. On ages in days, or on ages closer than about 1e-6 years that are not equal, the fast arms can differ from the R code, and they say so with a warning and a count in the time log. They did not differ silently on any input the verifier built | **Cheap, done:** the guards above. **Expensive:** reproduce `survival`'s merging and the R code's shift inside every replicate: slower arms and a large amount of care, with little to gain for data in years | Cheap: done. Expensive: days | Keep the guards. For ages in days, convert to years before any run. Run `bench/spot_check.sh` on any new data set |
| 2 | **The comparison tool is a regression check, not a proof.** It now recomputes each run's 95% limits from its own replicates, requires the time log's count of successful replicates to match the results, requires burden curves not to be negative or decreasing, and rejects duplicate task names and malformed files (28 tests of the tool itself) | A comparison can still pass if a run and its reference are wrong in a way none of these tests describes. The verifier found no wrong value on the real results | Add checks when a new kind of fault is found | Ongoing | Keep the tests, add to them as faults are found |
| 3 | **Extreme weights.** A weighted hazard outside 0 to 1 now fails the replicate, as in the R code. The fast arms also refuse a task, or fail a replicate, when a weight falls below 1e-100 at a competing event (its reciprocal would overflow). The R code has no such rule: it fails only when its sums overflow near 1e308, so in between the R code returns a number and the fast arms refuse | Only for weights below 1e-100, which never occurs in real data (the smallest weight in the test data is about 0.017). Such inputs stop the fast arms with an error. They do not return a wrong number | A rule that fails exactly where the R code does needs the R code's own sums in every arm | Half a day | Leave. The refusal is the safe direction |
| 4 | **Inputs the R code cannot evaluate, and impossible histories.** The R code stops on disjoint risk intervals, on an event order with no entry times, and on some near ties. It accepts negative ages with no delayed entry, which the fast arms refuse. No arm checks histories, for example an event recorded after a death | A data error such as an event after death is counted by the R code and by every fast arm. Where the R code stops, the fast arms refuse or return a number with nothing to compare it with | The R file should stay unchanged. Add one shared input check, run before every arm (events not after death or censoring, entry before exit, ages not negative). Which histories are legitimate is a question for the data owner | 2 hours, plus the decision | Add the check once the rules are agreed |
| 5 | **The standalone Rust program reads one line at a time.** It refuses a quoted ID that contains a line break, and trims spaces around the numbers | None in practice: IDs here are numbers, the program refuses rather than guesses, and the R + Rust arm does not use this reader | A full CSV reader (about 40 lines), or the standard `csv` package | 1 hour | Leave |
| 6 | **Size limits.** Some index types are 32-bit (Rust, Numba). The fast arms check for more than 2^31 rows | Only for billions of rows. The largest task here has 5,522 subjects | Change the types to 64-bit and test on a large synthetic input on a large-memory node | Half a day | Leave |
| 7 | **Timing is of the analysis only.** The summary table's middle column leaves out loading the other language and the per-task checks for the hybrids. The R code's repeated full-data curve is excluded (3%) | The speed ratios in that column flatter the two hybrids a little. The efficiency report now has a column "analysis plus per-task set-up", and whole-job CPU times include everything | Done: a column in the report | Done | Use the "analysis plus set-up" column when quoting a hybrid |
| 8 | **Not ported:** `grid = "union"` (the older `SCI_95CI()` default) and `type = "MCC"` (`MCC_eq()`) | Analyses that use those options must still use the R code | `MCC_eq()` is a short formula, but it is the paper's equation 3: a different estimator from the sum of cumulative incidences once there is censoring (the paper's note added in proof), and it takes no entry times. The union grid needs every replicate's own time points kept | 2 hours for `MCC_eq()`, half a day for the union grid | Port the union grid if it is still used. Port `MCC_eq()` only as a comparison, never as a faster route to the same numbers |

| 9 | **The estimator under delayed entry is not covered by the paper** (added 16 December 2026). Dong et al. (2015) define the sum of cumulative incidences with everyone at risk from time 0. Delayed entry is the R code's extension. On the test tasks the sum of cumulative incidences and equation 3 (written with delayed entry in `checks/check_estimators.py`) differ by 1.3% (SJLIFE), 17% (Hodgkin lymphoma) and 19% (dummy data) at age 50. In a simulation with a known answer they agree under censoring alone and part under delayed entry, by an amount that depends on how events before entry are handled | The fast versions reproduce the R code whatever the answer, so the speed-up and the reproduction stand. What is open is whether the R code's estimator is the intended one with delayed entry, and whether the test tasks' rule (an event before entry is placed at entry) matches the published analyses | A decision by the statistician. If equation 3 with delayed entry is wanted, it is one pass over the events (the check script has it) and would need the same verification as the rest. My check is not independently verified | Half a day to add it as an option, plus verification | Ask the statistician before any new analysis. See appendix H.4 (`docs/findings-detail.md`) and `results/reproducibility/estimator_check.txt` |

**Two things that are decisions, not defects:** the tie rule (keep the R code's or move to Aalen-Johansen; the paper supports Aalen-Johansen), and which versions to carry forward. They
are in the summary and in appendix H.3.

**What already protects against all of these:** `bench/spot_check.sh` runs the R code and a fast arm on a sample of any
data set and compares every replicate. On the real test tasks every replicate was compared (17.8 million values).

# H. Findings in detail

This part holds what was moved out of the summary report because it does not bear on the summary's question
(can the cumulative burden be computed faster, and are the numbers the same). Nothing here changes the speed-up or
the reproduction. Sections H.2 and H.4 raise points that reach beyond this project.

## H.1 Independent verification: what was confirmed, fixed and left

A second AI agent (OpenAI gpt-6.2-sol) was given the claims and the code, but not my reasoning, and checked them three times (the third check covered only part of my fixes; the fixes made after it have not been re-checked by the verifier). It rebuilt the estimator from the R file, re-ran the R code, recomputed the comparisons without my tool and tried inputs I had not tested. Its reports and my response are in part F.

**Confirmed:** the reproduction on all 372 tasks (the maxima did not change after the fixes); the bootstrap draws (40 complete streams identical in R, Python and Rust, up to 70,000 subjects); the `crprep` problem and its cause; the speed ratios; that no arm reads the base case's output.

**Found and fixed:** my comparison tool could pass incomplete or malformed results (now 28 tests, including time logs that disagree with the results, burdens that decrease, and duplicate task names); the arms handled invalid or degenerate input differently (now a replicate with a result that is not finite fails as a whole in every arm, and a weight below 1e-100 makes an arm refuse the task); standalone Rust merged identifiers that differ only by spaces; Python's random-number generator was not safe to call from several threads; my explanation of the tie rule was incomplete (section H.3); and the base case's timing counted one repeated calculation (3%).

**Only partly fixed, and why it matters:** the fast arms can differ from the R code on two kinds of input: times that are close but not equal, and ages so large (about 2,000 or more, for example ages in days) that the R code's own tie-breaking shift is lost in rounding. The arms now warn about both and count them in the time log, but the warning is a guard, not a proof, and it also fires on some inputs where nothing differs. None of the test data trigger it (ages are in years from dates). **For new data, keep ages in years and run `bash bench/spot_check.sh` (the R code against a fast arm on a few tasks).** The R code itself stops or gives no defined result on some inputs, and a few extreme inputs overflow in the R code; the arms are tested on 35 such inputs, and none returns a wrong number. Details: `known-limits.md`.

## H.2 The `crprep` problem: why it does not affect the results

**What `crprep` does.** It makes the weighted copies of each person that the R code relies on, and it gives each copy a weight. To do that it looks up a weight for every row and writes it back into the table.

**What goes wrong.** With the current `survival` package (3.8.12), the look-up returns the weights in the order they were asked for. `mstate::crprep` then writes them back as if they had come back sorted by time. Unless the rows happen to be in time order already, the weights land on the wrong rows. The tell-tale sign is that shuffling the rows changes the answer (0.536 on the dummy data, 0.500 after shuffling), which no estimator should do. The correct value is 0.649. The cause is two re-sorting steps inside `crprep`. I did not test older versions of `survival`; the code may be correct with them.

**Why the CB results are not affected, although these weights differ.** The tests never used the faulty weights:
- Your R file does not call the installed `crprep`. It copies `crprep`'s source, removes the two faulty re-sorting steps, and uses the copy. It checks for a few fragments of `mstate`'s source before it removes the two steps, and stops if they are not found.
- Every comparison of the CB results in this project is against that corrected copy (the demonstration of the fault itself is the exception).
- The fast versions do not use `crprep` at all. They compute the weights from a formula. Those weights agree with the corrected copy's to 1e-14, and the resulting curve agrees with the standard Aalen-Johansen estimate from `survival::survfit` to within 0.04%.
- On the dummy data the installed, unpatched `crprep` was the only calculation that disagreed with the corrected copy, the formula and Aalen-Johansen, and that is how the problem was found.

So "all tests agree" does not mean the faulty weights were tried and found harmless. It means they were never part of the calculation.

**Who could be affected.** Anyone who calls `mstate::crprep` directly on data with delayed entry, using current packages, for example in other scripts or in an older copy of the CB code without the patch. The 2016 and 2017 results were computed with older software that I did not test. As a check, the corrected code and the standard estimator agree to 0.04%, so an earlier output that differs from the current code by clearly more than that would deserve a second look.

## H.3 The tie rule: the R code's rule or Aalen-Johansen

**What a tie is.** Two things happen at exactly the same age: one person has an event or dies, and another person's follow-up ends (censoring). Ages calculated from dates make this common: in the dummy data, 253 of 2,318 distinct first-order censoring ages are shared with someone's cause-1 or cause-2 exit.

**Why it matters.** To allow for people who die, the method re-weights by the chance of still being followed, which needs a count of how many people were still being followed just before each censoring. With a tie you must decide whether the person who had the event at that age is still counted.
- **Aalen-Johansen** (the standard convention, and what `survfit` gives): the event comes first, so that person is no longer counted.
- **The current R code:** that person is still counted. This is not a designed rule. `mstate` nudges times by 2e-13 so that events come first, and `survival` then treats times that close as equal and undoes the nudge. Which rule you get depends on the software versions.

**How big the difference is.** It is one person among thousands. In the test data it changes the burden by at most 0.04%: the dummy data end at 1.3087 under the R code's rule and 1.3088 under Aalen-Johansen. The Hodgkin lymphoma totals at age 50 are the same to the first decimal. It grows with coarser ages: 0.15% with ages rounded to half years, and 28% in an extreme stress case in which almost everything is tied.

| | Keep the R code's rule | Move to Aalen-Johansen |
|---|---|---|
| **Numbers** | Identical to the current outputs | Change in about the 4th or 5th significant digit (at most 0.04% here) |
| **Standing** | Not a textbook estimator; depends on package versions; hard to describe in a methods section | Standard and citable ("Aalen-Johansen with delayed entry"); identical to `survival::survfit` |
| **Code** | Needs `mstate`, the patch and the weights | No weights and no `mstate`: simpler and faster |
| **Comparing with earlier runs** | Directly comparable | Small break in comparability; earlier results would need rerunning or a note |
| **Risk** | A package update could shift the numbers slightly | None from that source |

**My view.** The difference is too small to change any conclusion, so this is about defensibility and stability, not accuracy. For new analyses I would move to Aalen-Johansen and keep the R code's rule available (`estimator = "baseline"`) so that earlier numbers can still be reproduced. The paper supports this (section H.4): its cumulative incidence is the Aalen-Johansen estimate, and it describes no tie rule like the R code's. The decision is yours and your statistician's. In the fast versions it is one argument: `estimator = "baseline"` or `"aj"`. The supplied R file has no such switch.

A related detail: `survival` also merges ages that differ by less than about 1e-8. Ages computed from dates never differ by so little, so this has no effect on the test data. The fast versions warn when it occurs.

**Speed.** Aalen-Johansen needs no weights. In Rust the 372 tasks took 7.3 seconds of analysis time with `estimator = "aj"` against 15.0 seconds with `estimator = "baseline"` (one run of each on the laptop; `results/time_logs/tasks_aj_rust.csv` and `tasks_full_rust.csv`).

## H.4 The mean cumulative count paper, its note added in proof, and delayed entry

Added on 16 December 2026, after reading Dong et al., Am J Epidemiol 2015;181:532-540. Not seen by the independent
verifier.

The cumulative burden was built on Dong et al. (2015). The paper defines two things: the mean cumulative count (its equation 3, one pass over all events, with subjects staying at risk after an event) and the sum of cumulative incidences (one cumulative incidence for the first event, one for the second, and so on, added up). The printed proof said the two are identical. The note added in proof corrects this: they are identical only when there is no censoring.

**What does not change.** The speed-up and the reproduced numbers. The R code (`type = "SCI"`) and every fast version compute the sum of cumulative incidences, one event order at a time. None of them uses the identity that the note restricts. The bootstrap is the one the paper describes (resample subjects, percentile limits).

**What it settles about Aalen-Johansen.**
- The paper's cumulative incidence (its equation 4) is the Aalen-Johansen estimate, written in the form of Gooley et al. The paper has no rule under which a subject with an event is still counted at another subject's censoring. The R code's tie rule therefore comes from the software, not from the method.
- Without delayed entry the R code already gives Aalen-Johansen (it calls `cmprsk::cuminc`). Only its delayed-entry path differs.
- The accurate description for a methods section is "the sum over event orders of Aalen-Johansen cumulative incidence estimates, with delayed entry", not a single Aalen-Johansen estimate and not equation 3.

**What it adds: two points larger than the tie rule.**
- **Equation 3 is a different estimator, not a faster route.** It would be a single pass, but the note rules it out as a shortcut. `type = "MCC"` in the R file (`MCC_eq()`) is equation 3 and takes no entry times.
- **The paper has no delayed entry.** Everyone is at risk from time 0. Delayed entry (age 18, or 10 years after diagnosis) is the R code's own extension, and the paper gives no result for it. With delayed entry the two estimators can differ by much more than the tie rule, and the answer depends on how events before entry are handled.

I checked this with `checks/check_estimators.py`, which writes equation 3 with delayed entry (my extension; it reproduces the paper's five-subject example). Events per person at age 50, summed over conditions:

| Test set | Sum of cumulative incidences (the CB code) | Equation 3 | Difference | Tie rule, for scale |
|---|---|---|---|---|
| Dummy data | 0.829 | 0.985 | +19% | 0.0014% |
| SJLIFE, 21 conditions, imputation 1 | 0.736 | 0.745 | +1.3% | 0.0003% |
| Hodgkin lymphoma, grades 1-5, imputation 1 | 4.12 | 4.82 | +17% | 0.0009% |

A simulation with a known answer (20,000 subjects, a constant event rate, death and independent censoring; true mean count 1.357 at age 50) points to delayed entry, not censoring:

| Scenario | Equation 3 | Sum of cumulative incidences |
|---|---|---|
| Censoring only, no delayed entry | 1.358 | 1.358 |
| Delayed entry, events before entry not counted | 1.361 | 1.126 |
| Delayed entry, events before entry placed at entry | 2.150 | 1.601 |

**How to read this.** With censoring alone, both estimate the same quantity and agree. With delayed entry they part, and in this simulation the sum of cumulative incidences is 17% low when earlier events are not counted, because a subject's "second event" after entry is not their second event in life. This is one simple simulation (events at a constant rate that does not depend on earlier events). It shows that the two can diverge under delayed entry. It does not show which is right for the cohort data: the paper preferred the sum of cumulative incidences because an earlier event can change the risk of the next, which this simulation leaves out. The test tasks place an event before entry at entry. That was my rule when I built them, and I do not know what the published analyses did.

**Not verified.** These numbers are from my own check. The independent verifier has not seen them, and they are on the test tasks, not the published analysis files.

**Question for the statistician:** how were events before study entry handled in the published analyses, and is the sum of cumulative incidences the intended estimator under delayed entry? This matters far more than the tie rule.

## H.5 The run on the St. Jude cluster: details

The reports generated from the cluster's run logs are in part E.

The same 372 tasks were run with all seven versions as LSF jobs on the cluster (`short` queue, compute nodes with RHEL 8). No job failed.

- **Same answers.** Every version agrees with the R code run on the cluster to a relative 1.5e-12. The Rust results from the cluster are identical, number for number (17.8 million), to the Rust results from the laptop. The R code's own results differ between the laptop and the cluster by up to 2e-11, as large as the differences above, which shows that this is rounding inside the R code.
- **Time.** The R code took 4.4 hours of CPU time, 22 minutes on the clock with about 139 jobs running at a time. Rust did all 372 tasks in one job in 19 seconds of CPU time (14 s on the laptop), so the cluster's processors were about 1.4 times slower under these jobs.
- **Many small jobs.** With one task per job, the fast versions were limited by the scheduler, not the calculation: 372 Rust jobs took 191 seconds from submission to the last job's end (31 seconds from the first job's start) for 56 seconds of CPU time. Give each job many tasks.
- **More cores.** Rust on 8 cores ran 6.3 times faster than on 1 (6.9 s to 1.1 s for the replicates), with identical results.
- **Tests on a compute node.** The comparison tool's 28 tests passed, and the 35 stress inputs gave no violation.
- **Who checked what.** I compared the cluster files with the laptop's on the laptop after copying them (every arm against the cluster R code, and cluster Rust against laptop Rust). The independent verifier has not seen the latest cluster files; it checked an earlier cluster run's reports.

## H.6 What this round does not show

- **The published tables.** The Hodgkin lymphoma and SJLIFE test tasks were assembled from the cohort files by stated rules. They are not the published analysis files. Summed over conditions the Hodgkin lymphoma test set gives 403.5 events per 100 survivors at age 50 for grades 1-5, against the published 430.6. Checking the published tables needs the original analysis files.
- **Large runs on the cluster.** The cluster test used the `short` queue (30-minute limit per job). The `standard` queue, which has about 40,000 jobs waiting, and an analysis of the full 2017-paper size were not tried.
- **Parts of the R code that were not ported:** `grid = "union"` and `type = "MCC"`. The second is the paper's equation 3, a different estimator (section H.4).
- **Which estimator is right under delayed entry.** The paper covers no delayed entry. On the test tasks equation 3 and the sum of cumulative incidences differ by 1% to 19% at age 50, and a simulation shows that the handling of events before entry drives this. The check is mine and is not independently verified.
- **Inputs the R code itself cannot evaluate** (for example disjoint risk intervals): the fast arms refuse them or, for a few, return a number with no reference to compare with.
- **Concurrency and scale.** The Python and Rust arms were run one process per task; very large inputs (billions of rows) were not tried.

## H.7 Sharing the code

The code is in a private GitHub repository. Check with the author of the R file before sharing it more widely,
because the repository contains that file.


# I. Source code

Every file is listed in full. The files are in the project folder under the paths shown.

## I.1 `r/MCCfunctions_Revised.R`

The base case, as supplied (unchanged) (403 lines).

```R
# Revised on 2026-11-09. Compared to the original version "SumCumIs w 95CI.R", this version changed the 4 stages below and it is ~2 times faster.
#
# Stage 1: efficient SCI data construction.
# Stage 2A: subject-level bootstrap with reproducible replicate seeds.
# Stage 2B: fast weighted Kaplan-Meier for left-truncated data.
# Stage 2C: faster crprep data expansion, retaining corrected weights.

# Requires mstate, cmprsk, survival. 

#
# Validation on user's test_data.csv, R 4.5.3 and R 4.4.3:


if (!requireNamespace("mstate", quietly = TRUE)) stop("Install package 'mstate'")
if (!requireNamespace("cmprsk", quietly = TRUE)) stop("Install package 'cmprsk'")
if (!requireNamespace("survival", quietly = TRUE)) stop("Install package 'survival'")

# Correct crprep in a local copy; do not modify the installed package.
# Applies to stratified and unstratified code where the original patterns occur.
make_crprep_fixed <- function() {
  f <- getS3method("crprep", "default", envir = asNamespace("mstate"))
  src <- paste(deparse(f, width.cutoff = 500L), collapse = "\n")
  patterns <- c("weight.cens\\[order\\(tmp.time\\)\\]",
                "weight.trunc\\[order\\(-tmp.time\\)\\]")
  replacements <- c("weight.cens", "weight.trunc")
  counts <- vapply(patterns, function(p) {
    m <- gregexpr(p, src, perl = TRUE)[[1L]]
    if (m[1L] == -1L) 0L else length(m)
  }, integer(1L))
  if (any(counts == 0L)) {
    stop("crprep source differs from the tested version; inspect mstate before patching")
  }
  for (i in seq_along(patterns))
    src <- gsub(patterns[i], replacements[i], src, perl = TRUE)
  g <- eval(parse(text = src), envir = asNamespace("mstate"))
  environment(g) <- asNamespace("mstate")
  g
}
crprep_fixed <- make_crprep_fixed()

# Stage 2C: optimize only the known, locally validated expansion expressions.
# Construct from the corrected reference, never from the installed unpatched
# mstate function. Abort if package source differs from expected patterns.
make_crprep_fast3 <- function(reference = crprep_fixed) {
  src <- paste(deparse(reference, width.cutoff = 500L), collapse = "\n")
  old_seq <- "unlist(mapply(seq, 1, tbl))"
  matches <- gregexpr(old_seq, src, fixed = TRUE)[[1L]]
  n_seq <- if (matches[1L] == -1L) 0L else length(matches)
  if (n_seq != 2L)
    stop("Unexpected crprep sequence expressions; inspect mstate source")
  src <- gsub(old_seq, "sequence(as.integer(tbl))", src, fixed = TRUE)

  # Replace the full three-line keep.start expression from the validated
  # mstate 0.3.7 code. Explicitly retain ID-block boundaries.
  lines <- strsplit(src, "\n", fixed = TRUE)[[1L]]
  ix <- grep("keep.start <- data.weight\\$Tstart\\[unlist\\(tapply", lines)
  if (length(ix) != 1L || ix + 2L > length(lines) ||
      !grepl("else c(TRUE, x[-length(x)])))", lines[ix + 2L], fixed = TRUE))
    stop("Unexpected crprep keep.start expression; inspect mstate source")
  replacement <- c(
    "first_in_id <- c(TRUE, data.weight$id[-1L] != data.weight$id[-nrow(data.weight)])",
    "previous_keep <- c(TRUE, head(keep.rows, -1L))",
    "previous_keep[first_in_id] <- TRUE",
    "keep.start <- data.weight$Tstart[previous_keep]"
  )
  lines <- append(lines[-seq.int(ix, ix + 2L)], replacement, after = ix - 1L)
  f <- eval(parse(text = paste(lines, collapse = "\n")),
            envir = environment(reference))
  environment(f) <- environment(reference)
  f
}
crprep_fast3 <- make_crprep_fast3()

# Backward-compatible alias for the optimized crprep implementation.
crprep_fast <- crprep_fast3

# Stage 2B: weighted KM from expanded crprep data.
# Uses the same (start, stop] risk-set convention as survival::survfit.
# Validated on full MCC and 100 bootstrap replicates of test_data.csv.
weighted_KM_fast <- function(expdata) {
  a <- expdata$Tstart
  b <- expdata$Tstop
  event <- expdata$status == 1
  w <- expdata$weight.cens * expdata$weight.trunc
  stopifnot(all(is.finite(a)), all(is.finite(b)), all(is.finite(w)),
            all(a < b), all(w >= 0))
  tt <- sort(unique(c(a, b)))
  n <- length(tt)
  sum_at_time <- function(times, weights) {
    ans <- numeric(n)
    if (!length(times)) return(ans)
    z <- rowsum(weights, match(times, tt), reorder = TRUE)
    ans[as.integer(rownames(z))] <- z[, 1L]
    ans
  }
  starts <- sum_at_time(a, w)
  stops <- sum_at_time(b, w)
  before <- function(x) c(0, head(cumsum(x), -1L))
  risk <- before(starts) - before(stops)
  event_weight <- sum_at_time(b[event], w[event])
  keep <- which(event_weight > 0)
  if (!length(keep))
    return(data.frame(time = numeric(0), surv = numeric(0)))
  hazard <- event_weight[keep] / risk[keep]
  if (any(!is.finite(hazard)) || any(hazard < -1e-10) ||
      any(hazard > 1 + 1e-10))
    stop("Invalid weighted hazard; inspect risk sets")
  hazard <- pmin(1, pmax(0, hazard))
  data.frame(time = tt[keep], surv = cumprod(1 - hazard))
}

# MCC Stage 1: faster data preparation, same CIF estimators.
# Uses corrected crprep_fixed() for reference or crprep_fast3() by default.

SCI_fast <- function(id, time, cause, Tstart = 0, crprep_fun = NULL,
                     km_engine = c("fast", "survfit")) {
  km_engine <- match.arg(km_engine)
  n <- length(id)
  stopifnot(length(time) == n, length(cause) == n,
            length(Tstart) %in% c(1L, n), !anyNA(id), !anyNA(time),
            !anyNA(cause), !anyNA(Tstart), all(cause %in% c(0,1,2)))
  if (length(Tstart) == 1L) Tstart <- rep(Tstart, n)
  if (!any(cause == 1L)) {
    return(data.frame(time = 20, SumCIs = 0))
  }
  calc_trunc <- any(Tstart != 0)
  if (calc_trunc && is.null(crprep_fun)) {
    crprep_fun <- crprep_fast3
  }
  time[time == Tstart] <- Tstart[time == Tstart] + exp(-13)
  # Reproduce original order: event 1, censor 0, competing 2 at tied times.
  cause1 <- cause
  cause1[cause == 2L] <- -1L
  ord <- order(id, time, -cause1)
  id <- id[ord]; time <- time[ord]; cause <- cause[ord]; Tstart <- Tstart[ord]
  # Consecutive subject groups, and record order within subject.
  first_row <- !duplicated(id)
  group <- cumsum(first_row)
  ng <- group[n]
  counts <- tabulate(group, nbins = ng)
  last_idx <- cumsum(counts)
  first_idx <- last_idx - counts + 1L
  event_order <- seq_len(n) - rep.int(first_idx, counts) + 1L
  M <- max(event_order[cause == 1L])
  # For each k, use the kth record if present; otherwise use the last record.
  # If the last record was event 1, change its status to censoring (0).
  # This is equivalent to original SCI() construction, without merge/rbind.
  pieces_time <- vector("list", M)
  pieces_delta <- vector("list", M)
  for (k in seq_len(M)) {
    idx <- first_idx + pmin(counts, k) - 1L
    status <- cause[idx]
    status[counts < k & status == 1L] <- 0L
    if (!any(status == 1L)) next
    if (calc_trunc) {
      dataj <- data.frame(id = id[idx], time = time[idx],
                          cause = status, Tstart = Tstart[idx])
      expdata <- crprep_fun(Tstop = "time", status = "cause",
                            data = dataj, trans = 1, cens = 0,
                            Tstart = "Tstart", id = "id")
      if (km_engine == "fast") {
        km <- weighted_KM_fast(expdata)
        tt <- km$time
        cc <- 1 - km$surv
      } else {
        fit <- survival::survfit(
          survival::Surv(Tstart, Tstop, status == 1) ~ 1,
          data = expdata, weights = weight.cens * weight.trunc)
        s <- summary(fit)
        tt <- s$time
        cc <- 1 - s$surv
      }
    } else {
      ci <- cmprsk::cuminc(time[idx], status)
      tt <- ci[[1L]]$time
      cc <- ci[[1L]]$est
    }
    # Match original SCI: remove duplicate cumulative values within event order.
    keep <- !duplicated(cc)
    tt <- tt[keep]
    cc <- cc[keep]
    pieces_time[[k]] <- tt
    pieces_delta[[k]] <- c(cc[1L], diff(cc))
  }
  tt <- unlist(pieces_time, use.names = FALSE)
  dd <- unlist(pieces_delta, use.names = FALSE)
  if (!length(tt)) return(data.frame(time = 20, SumCIs = 0))
  # At tied event times, sum CIF increments across event orders.
  # Original SCI uses aggregate(max) after cumsum; for nonnegative CIF
  # increments this gives the same final step value at each time.
  o <- order(tt)
  tt <- tt[o]; dd <- dd[o]
  ends <- !duplicated(tt, fromLast = TRUE)
  data.frame(time = tt[ends], SumCIs = cumsum(dd)[ends])
}

# Stage 2A: subject-level bootstrap with no repeated curve merges.
# Requires SCI_fast() and corrected crprep_fixed
# for left-truncated data. Does not overwrite original functions.

mcc_step_on_grid <- function(curve, grid) {
  stopifnot(all(c('time', 'SumCIs') %in% names(curve)),
            !anyNA(curve$time), !anyNA(curve$SumCIs),
            !is.unsorted(curve$time), !anyDuplicated(curve$time))
  j <- findInterval(grid, curve$time)
  out <- numeric(length(grid))
  ok <- j > 0L
  out[ok] <- curve$SumCIs[j[ok]]
  out
}

MCC_boot_fast <- function(id, time, cause, Tstart = 0,
                          nboot = 1000L, seed_offset = 2016L,
                          grid = c('original', 'union'),
                          crprep_fun = NULL, progress_every = 50L,
                          km_engine = c("survfit", "fast"),
                          on_error = c('stop', 'skip')) {
  km_engine <- match.arg(km_engine)
  grid <- match.arg(grid)
  on_error <- match.arg(on_error)
  nboot <- as.integer(nboot)
  stopifnot(length(nboot) == 1L, !is.na(nboot), nboot >= 1L,
            length(id) == length(time), length(id) == length(cause),
            length(Tstart) %in% c(1L, length(id)), !anyNA(id),
            !anyNA(time), !anyNA(cause), !anyNA(Tstart),
            !anyDuplicated(seq_along(id)))
  if (length(Tstart) == 1L) Tstart <- rep(Tstart, length(id))
  trunc <- any(Tstart != 0)
  if (trunc && is.null(crprep_fun)) crprep_fun <- crprep_fast3
  calc <- function(ii, newid) SCI_fast(
    id = newid, time = time[ii], cause = cause[ii],
    Tstart = Tstart[ii], crprep_fun = crprep_fun, km_engine = km_engine)

  original <- SCI_fast(id, time, cause, Tstart, crprep_fun = crprep_fun,
                       km_engine = km_engine)
  uid <- unique(id)  # same order as original SCI_95CI()
  group <- match(id, uid)
  rows_by_subject <- split(seq_along(id), factor(group, levels = seq_along(uid)))
  nsub <- length(uid)
  # Preallocated output on original event-time grid; optional union mode
  # reproduces the original bootstrap's union-of-times output grid.
  curves <- if (grid == 'union') vector('list', nboot) else NULL
  mat <- if (grid == 'original') matrix(NA_real_, nrow(original), nboot) else NULL
  failures <- data.frame(boot = integer(), message = character())
  for (b in seq_len(nboot)) {
    # Exact original per-replicate seeding and subject draws.
    set.seed(b + seed_offset)
    selected <- sample(uid, replace = TRUE)
    selected_group <- match(selected, uid)
    lens <- lengths(rows_by_subject)[selected_group]
    ii <- unlist(rows_by_subject[selected_group], use.names = FALSE)
    newid <- rep.int(seq_len(nsub), lens)
    ans <- tryCatch(calc(ii, newid), error = function(e) e)
    if (inherits(ans, 'error')) {
      failures <- rbind(failures, data.frame(boot = b,
                                            message = conditionMessage(ans)))
      if (on_error == 'stop') stop(sprintf('Bootstrap %d failed: %s',
                                            b, conditionMessage(ans)), call. = FALSE)
    } else if (grid == 'original') {
      mat[, b] <- mcc_step_on_grid(ans, original$time)
    } else {
      curves[[b]] <- ans
    }
    if (progress_every > 0L && (b %% progress_every == 0L || b == nboot)) {
      cat(sprintf('Bootstrap %d/%d; failures: %d\n', b, nboot, nrow(failures)))
    }
  }
  if (grid == 'union') {
    times <- sort(unique(c(original$time,
                           unlist(lapply(curves, function(x) if (is.null(x)) numeric(0) else x$time),
                                  use.names = FALSE))))
    mat <- matrix(NA_real_, length(times), nboot)
    for (b in seq_len(nboot)) {
      if (!is.null(curves[[b]])) mat[, b] <- mcc_step_on_grid(curves[[b]], times)
    }
    orgval <- mcc_step_on_grid(original, times)
  } else {
    times <- original$time
    orgval <- original$SumCIs
  }
  valid <- which(colSums(!is.na(mat)) == nrow(mat))
  if (length(valid) < 2L) stop('Fewer than 2 successful bootstrap replicates')
  # Original 1000-bootstrap code uses the 25th and 975th ORDER STATISTICS,
  # not quantile(type=7). For nboot != 1000 use nearest-rank percentiles.
  sorted <- t(apply(mat[, valid, drop = FALSE], 1L, sort))
  if (is.null(dim(sorted))) sorted <- matrix(sorted, nrow = length(times), byrow = TRUE)
  lo <- max(1L, ceiling(0.025 * length(valid)))
  hi <- max(1L, ceiling(0.975 * length(valid)))
  out <- data.frame(time = times, SumCIs = orgval,
                    low = sorted[, lo], up = sorted[, hi])
  allvals <- data.frame(time = times, SumCIs = orgval, mat, check.names = FALSE)
  names(allvals)[-(1:2)] <- paste0('MCC', seq_len(nboot))
  list(MCC_CI = out, MCCw1000vals = allvals,
       failures = failures, n_success = length(valid),
       grid = grid, nboot = nboot)
}

# Main entry point: fast KM + Fast3 crprep by default.
# For reference: km_engine="survfit", crprep_fun=crprep_fixed.
MCC <- function(id, time, cause, Tstart = 0, type = "SCI",
                c_interval = FALSE, nboot = 1000L,
                grid = "original", km_engine = "fast",
                progress_every = 50L, on_error = "stop",
                crprep_fun = NULL) {
  if (type == "MCC") {
    if (!exists("MCC_eq", mode = "function"))
      stop("Legacy MCC_eq() was not included in the uploaded source")
    return(MCC_eq(id, time, cause))
  }
  if (type != "SCI") stop("type must be 'SCI' or 'MCC'")
  if (!c_interval)
    return(SCI_fast(id, time, cause, Tstart, km_engine = km_engine,
                    crprep_fun = crprep_fun))
  MCC_boot_fast(id, time, cause, Tstart, nboot = nboot,
                grid = grid, km_engine = km_engine, crprep_fun = crprep_fun,
                progress_every = progress_every, on_error = on_error)
}

# Compatibility wrappers. SCI_95CI retains its historical union-grid default.
SCI <- function(id, time, cause, Tstart = 0, km_engine = "fast",
                crprep_fun = NULL)
  SCI_fast(id, time, cause, Tstart, km_engine = km_engine,
           crprep_fun = crprep_fun)
SCI_95CI <- function(id, time, cause, Tstart = 0,
                     nboot = 1000L, grid = "union", km_engine = "fast",
                     crprep_fun = NULL)
  MCC_boot_fast(id, time, cause, Tstart, nboot = nboot,
                grid = grid, km_engine = km_engine, crprep_fun = crprep_fun)



library(reshape) #for the "cast" function

######### -----------------------  MCC function by equation ---------------##################
MCC_eq=function(id,time,cause)
{
indata=data.frame(id,time,cause)
ii=order(indata$id,indata$time,-indata$cause)  ##if time is the same for 0/1 or 0/2 of the same person, make 0 last
sort_data=indata[ii,]
#### take the last row of each person; if some people had the last row as event=1, need to add a row withe vent=0;
lastr=aggregate(sort_data, list(sort_data$id), tail, 1)
lastr=lastr[lastr$cause==1,]
if(dim(lastr)[1]>0){ ## only if there are people whose last row is an event
lastr$cause=0
sort_data=rbind(sort_data,lastr[,c("id","time","cause")])
ii=order(sort_data$id,sort_data$time,-sort_data$cause)  ##if time is the same for 0/1 or 0/2 of the same person, make 0 last
sort_data=sort_data[ii,]
}

ntotal=length(unique(id)) 
indata=sort_data
time=sort_data$time
cause=sort_data$cause
id=sort_data$id
count=rep(1,length(id))

freq_cause=aggregate(count~time+cause, data=indata,sum)

lifetable_1 <- cast(freq_cause, time~cause,value="count",fill=0)  
colnames(lifetable_1)[colnames(lifetable_1)=="1"]="event"
colnames(lifetable_1)[colnames(lifetable_1)=="0"]="censor"
colnames(lifetable_1)[colnames(lifetable_1)=="2"]="cmprk"
lifetable_1

### need to consider the situation that there is no censor 0, or event 1, competing risk 2 in the data at all.
cause_in=unique(freq_cause$cause)  
if(0 %in% cause_in==FALSE){
	censor=rep(0,dim(lifetable_1)[1])
	lifetable_1=data.frame(lifetable_1,censor)
}
if(1 %in% cause_in==FALSE){
	event=rep(0,dim(lifetable_1)[1])
	lifetable_1=data.frame(lifetable_1,event)
}
if(2 %in% cause_in==FALSE){
	cmprk=rep(0,dim(lifetable_1)[1])
	lifetable_1=data.frame(lifetable_1,cmprk)
}


## n at risk at j = n at risk at j-1 -C-R, so get the running sum of C and R over time
sum_censor=cumsum(lifetable_1[,"censor"])
sum_cmprk=cumsum(lifetable_1[,"cmprk"])
lifetable_2=cbind(lifetable_1,sum_censor,sum_cmprk)
nrisk=ntotal-(sum_censor+sum_cmprk)
nrisk_previous=c(ntotal,nrisk[1:(length(nrisk)-1)]) ## at the first time point, n at risk is the original number

lifetable=data.frame(time=lifetable_1$time,nrisk=nrisk_previous,lifetable_1[,c("censor","event","cmprk")])
lifetable

surv_prob=1-lifetable$cmprk/lifetable$nrisk
overall_surv=cumprod(surv_prob)
overall_surv_previous=c(1,overall_surv[1:(length(overall_surv)-1)])   ###KM(Tj-1) is used in the MCC equation.
Ave_events=overall_surv_previous*lifetable$event/lifetable$nrisk
MCC=cumsum(Ave_events)

MCCtable=data.frame(lifetable,MCC)
MCC.final=do.call(rbind, lapply(split(MCCtable, MCCtable$MCC), head, 1))[,c("time","MCC")]
rownames(MCC.final)=NULL
return(MCC.final)
}
#-------------------------------------------------------------------------------------------------#
```

## I.2 `r/cb_common.R`

Shared by the three R arms: subjects, R's draws, result tables (48 lines).

```R
# Shared by the fast R arms (direct formula in R, R + Python, R + Rust).
# R keeps the interface and the random numbers; the arithmetic is done by cb_direct.R or by a kernel.

# Subjects in order of first appearance, as unique(id) in the base case.
cb_subjects <- function(id) {
  uid <- unique(id)
  list(uid = uid, group = match(id, uid), nsub = length(uid))
}

# Column b: how many times each subject is drawn in replicate b. The draws are those of the base case:
# set.seed(b + seed_offset); sample(uid, replace = TRUE) (for subject labels that are text, as in the task files;
# R's sample() of a single positive number would draw from 1:x).
cb_weights <- function(nsub, nboot, seed_offset = 2016L) {
  w <- matrix(0, nsub, nboot)
  for (b in seq_len(nboot)) {
    set.seed(b + seed_offset)
    w[, b] <- tabulate(sample.int(nsub, nsub, replace = TRUE), nsub)
  }
  w
}

cb_check <- function(id, time, cause, Tstart) {
  n <- length(id)
  stopifnot(length(time) == n, length(cause) == n, length(Tstart) %in% c(1L, n), !anyNA(id), !anyNA(time),
            !anyNA(cause), !anyNA(Tstart), all(cause %in% c(0, 1, 2)))
  if (!all(is.finite(time)) || !all(is.finite(Tstart))) stop("missing or infinite times")
  if (any(time < 0) || any(Tstart < 0)) stop("negative times are not supported")
  if (length(Tstart) == 1L) rep(as.numeric(Tstart), n) else as.numeric(Tstart)
}

# The list MCC_boot_fast() returns, from the time points, the full-data curve and the replicate curves
# (mat: one row per time point, one column per replicate). Percentiles as in the base case.
cb_result <- function(times, point, mat, nboot) {
  if (!all(is.finite(point))) stop("the cumulative burden is not finite (empty risk set or undefined weights)")
  valid <- which(colSums(is.finite(mat)) == nrow(mat))
  if (length(valid) < 2L) stop("Fewer than 2 successful bootstrap replicates")
  mat[, setdiff(seq_len(nboot), valid)] <- NA_real_     # a failed replicate fails as a whole
  lo <- max(1L, ceiling(0.025 * length(valid)))
  hi <- max(1L, ceiling(0.975 * length(valid)))
  ends <- apply(mat[, valid, drop = FALSE], 1L, function(x) sort.int(x, partial = unique(c(lo, hi)))[c(lo, hi)])
  out <- data.frame(time = times, SumCIs = point, low = ends[1L, ], up = ends[2L, ])
  allvals <- data.frame(time = times, SumCIs = point, mat, check.names = FALSE)
  names(allvals)[-(1:2)] <- paste0("MCC", seq_len(nboot))
  failed <- setdiff(seq_len(nboot), valid)
  list(MCC_CI = out, MCCw1000vals = allvals,
       failures = data.frame(boot = failed, message = rep("not finite", length(failed))),
       n_success = length(valid), grid = "original", nboot = nboot)
}
```

## I.3 `r/cb_direct.R`

R arm: the direct formula in plain R (152 lines).

```R
# Cumulative burden by the direct formula, in plain R (no mstate, no data expansion).
#
#   MCC_direct(id, time, cause, Tstart = 0)                        the curve, as MCC()
#   MCC_direct(id, time, cause, Tstart, c_interval = TRUE)         with bootstrap, as MCC_boot_fast()
#
# estimator = "baseline" reproduces MCCfunctions_Revised.R; estimator = "aj" is the Aalen-Johansen
# estimator with delayed entry (survival::survfit). The formulas are in python/cbkernel/core.py.
# Needs cb_common.R.

cb_prepare <- function(id, time, cause, Tstart = 0, estimator = "baseline") {
  Tstart <- cb_check(id, time, cause, Tstart)
  n <- length(id)
  at_entry <- time == Tstart
  time[at_entry] <- Tstart[at_entry] + exp(-13)
  s <- cb_subjects(id)
  nsub <- s$nsub
  cause1 <- cause
  cause1[cause == 2L] <- -1L
  ord <- order(s$group, time, -cause1)
  group <- s$group[ord]; time <- time[ord]; cause <- cause[ord]; Tstart <- Tstart[ord]
  counts <- tabulate(group, nsub)
  first_idx <- cumsum(counts) - counts + 1L
  event_order <- seq_len(n) - rep.int(first_idx, counts) + 1L
  delayed <- tabulate(group[Tstart != 0], nsub) > 0L
  p <- list(nsub = nsub, delayed = delayed, truncated = any(delayed), orders = list(), near_ties = 0L)
  n_orders <- if (any(cause == 1L)) max(event_order[cause == 1L]) else 0L
  for (k in seq_len(n_orders)) {
    idx <- first_idx + pmin(counts, k) - 1L
    status <- cause[idx]
    status[counts < k & status == 1L] <- 0L
    if (!any(status == 1L)) next
    a <- Tstart[idx]; x <- time[idx]
    if (p$truncated && any(a >= x)) stop("Tstop must be greater than Tstart")
    tt <- sort(unique(c(x, a)))
    nt <- length(tt)
    # pairs of distinct times that survival::aeqSurv treats as equal and this code does not
    if (p$truncated) p$near_ties <- p$near_ties + sum(diff(tt) <= sqrt(.Machine$double.eps) * max(1, max(abs(tt))) + 1e-9)
    # ages so large that crprep's tie-breaking shift (1000 eps) is lost in floating point
    if (p$truncated && length(p$orders) == 0L && (any(x + 1000 * .Machine$double.eps == x) || any(a + 2000 * .Machine$double.eps == a)))
      p$near_ties <- p$near_ties + 1L
    ix <- match(x, tt); ia <- match(a, tt)
    # for weighted counts at each time: the subjects sorted by time, and how many fall at or before each time
    by_time <- function(sel, pos) list(o = sel[order(pos[sel])], upto = cumsum(tabulate(pos[sel], nt)) + 1L)
    p$orders[[length(p$orders) + 1L]] <- list(
      times = tt, events = which(tabulate(ix[status == 1L], nt) > 0L), delayed = which(a != 0),
      sa = by_time(seq_len(nsub), ia), s0 = by_time(which(status == 0L), ix),
      s1 = by_time(which(status == 1L), ix), s2 = by_time(which(status == 2L), ix))
  }
  if (p$near_ties > 0L)
    warning(p$near_ties, " warnings about times (pairs of distinct times close enough for survival::aeqSurv to treat them ",
            "as equal in some bootstrap resample, or ages so large that crprep's tie-breaking shift is lost): the R base case ",
            "may then differ from this code", call. = FALSE)
  cb_set_grid(p, estimator)
}

# The rise of one order's cumulative incidence at each of its possible event times.
cb_increments <- function(od, w, estimator, truncated) {
  upto <- function(s) c(0, cumsum(w[s$o]))[s$upto]
  step <- function(z) z - c(0, z[-length(z)])
  before <- function(f, start, fun) c(start, fun(f[-length(f)]))
  ca <- upto(od$sa); c0 <- upto(od$s0); c1 <- upto(od$s1); c2 <- upto(od$s2)
  wa <- step(ca); w0 <- step(c0); w1 <- step(c1); w2 <- step(c2)
  wx <- w0 + w1 + w2
  cx <- c0 + c1 + c2
  n <- (ca - wa) - (cx - wx)
  ev <- od$events
  if (estimator == "aj" || !truncated) {
    h <- (w1 + w2) / n
    h[!(n > 0)] <- 0
    h1 <- w1[ev] / n[ev]
    h1[!(w1[ev] > 0)] <- 0
    return(before(1 - h, 1, cumprod)[ev] * h1)
  }
  fc <- 1 - w0 / n
  fc[!(w0 > 0)] <- 1
  fe <- 1 - wa / (ca - cx)
  fe[!(wa > 0)] <- 1
  weight <- before(fc, 1, cumprod) * rev(cumprod(rev(fe)))
  q <- w2 / weight
  q[w2 > 0 & !(weight > 1e-100)] <- NaN
  q[!(w2 > 0)] <- 0
  hazard <- w1[ev] / (n[ev] + weight[ev] * before(q, 0, cumsum)[ev])
  hazard[!(w1[ev] > 0)] <- 0
  # the base case stops a replicate when a weighted hazard is outside 0 to 1 (by more than 1e-10), else clamps it
  if (anyNA(hazard) || any(hazard < -1e-10 | hazard > 1 + 1e-10)) return(rep(NA_real_, length(ev)))
  hazard <- pmin(1, pmax(0, hazard))
  cif <- 1 - cumprod(1 - hazard)
  step(cif)
}

# Time points of the full-data curve, and where each order's event times fall on them.
cb_set_grid <- function(p, estimator) {
  w <- rep(1, p$nsub)
  kept <- lapply(p$orders, function(od) {
    inc <- cb_increments(od, w, estimator, p$truncated)
    if (anyNA(inc)) stop("the weights are not defined at an event time (empty risk set, or a weighted hazard outside 0 to 1)")
    od$times[od$events][inc != 0]
  })
  p$grid <- if (!length(p$orders)) 20 else sort(unique(c(unlist(kept), if (!p$truncated) 0)))
  if (!length(p$grid) || !all(is.finite(p$grid)))
    stop("no estimable event times: the risk set is empty or the weights are not defined")
  for (j in seq_along(p$orders)) {
    od <- p$orders[[j]]
    pos <- findInterval(od$times[od$events], p$grid, left.open = TRUE) + 1L
    p$orders[[j]]$pos <- pos
    p$orders[[j]]$repeated <- anyDuplicated(pos) > 0L
  }
  p
}

# Cumulative burden on p$grid for subject weights w.
cb_curve <- function(p, w, estimator) {
  ng <- length(p$grid)
  total <- numeric(ng + 1L)
  truncated <- p$truncated && any(w[p$delayed] != 0)
  if (truncated && estimator == "baseline") {
    # the base case's crprep fails when an order with events has no subject with a non-zero entry time
    for (od in p$orders) if (sum(w[od$s1$o]) > 0 && sum(w[od$delayed]) == 0) return(rep(NA_real_, ng))
  }
  for (od in p$orders) {
    inc <- cb_increments(od, w, estimator, truncated)
    if (od$repeated) {
      for (j in seq_along(inc)) total[od$pos[j]] <- total[od$pos[j]] + inc[j]
    } else {
      total[od$pos] <- total[od$pos] + inc
    }
  }
  cumsum(total[seq_len(ng)])
}

MCC_direct <- function(id, time, cause, Tstart = 0, c_interval = FALSE, nboot = 1000L,
                       estimator = c("baseline", "aj"), seed_offset = 2016L, weights = NULL) {
  estimator <- match.arg(estimator)
  mark <- proc.time()[["elapsed"]]
  lap <- function() { now <- proc.time()[["elapsed"]]; d <- now - mark; mark <<- now; d }
  p <- cb_prepare(id, time, cause, Tstart, estimator)
  point <- cb_curve(p, rep(1, p$nsub), estimator)
  if (!all(is.finite(point))) stop("the cumulative burden is not finite (empty risk set or undefined weights)")
  if (!c_interval) return(structure(data.frame(time = p$grid, SumCIs = point), near_ties = p$near_ties))
  stages <- list(point = lap())
  nboot <- as.integer(nboot)
  if (is.null(weights)) weights <- cb_weights(p$nsub, nboot, seed_offset)
  stages$draws <- lap()
  mat <- matrix(NA_real_, length(p$grid), nboot)
  for (b in seq_len(nboot)) mat[, b] <- cb_curve(p, weights[, b], estimator)
  stages$bootstrap <- lap()
  out <- cb_result(p$grid, point, mat, nboot)
  stages$interval <- lap()
  attr(out, "stages") <- stages
  attr(out, "near_ties") <- p$near_ties
  out
}
```

## I.4 `r/cb_hybrid_rust.R`

R + Rust arm: R interface, arithmetic in Rust (51 lines).

```R
# R + Rust: R keeps the interface and draws the bootstrap samples; the arithmetic is done by the Rust
# library (rust/, built with "cargo build --release"), called through .C().
#
#   MCC_rust(id, time, cause, Tstart = 0)                          the curve, as MCC()
#   MCC_rust(id, time, cause, Tstart, c_interval = TRUE)           with bootstrap, as MCC_boot_fast()
#
# The library is found through the environment variable CB_RUST_LIB (bench/env.sh sets it).
# Needs cb_common.R.

cb_rust_load <- function() {
  if (is.loaded("cb_bootstrap_r")) return(invisible(TRUE))
  lib <- Sys.getenv("CB_RUST_LIB")
  if (!nzchar(lib) || !file.exists(lib))
    stop("Rust library not found: build it (cargo build --release in rust/) and set CB_RUST_LIB to its path")
  dyn.load(lib)
  invisible(TRUE)
}

MCC_rust <- function(id, time, cause, Tstart = 0, c_interval = FALSE, nboot = 1000L,
                     estimator = c("baseline", "aj"), seed_offset = 2016L) {
  estimator <- match.arg(estimator)
  mark <- proc.time()[["elapsed"]]
  lap <- function() { now <- proc.time()[["elapsed"]]; d <- now - mark; mark <<- now; d }
  cb_rust_load()
  Tstart <- cb_check(id, time, cause, Tstart)
  s <- cb_subjects(id)
  nboot <- if (c_interval) as.integer(nboot) else 0L
  stages <- list(prepare = lap())
  w <- if (c_interval) cb_weights(s$nsub, nboot, seed_offset) else numeric(0)
  stages$draws <- lap()
  room <- sum(cause == 1) + 1L
  if (as.numeric(room) * max(nboot, 1L) >= .Machine$integer.max) stop("too many replicates for one call: split them")
  r <- .C("cb_bootstrap_r", n = length(id), group = as.integer(s$group), time = as.double(time),
          cause = as.integer(cause), tstart = Tstart, nsub = s$nsub, nboot = nboot, weights = w,
          estimator = if (estimator == "baseline") 0L else 1L, max_grid = as.integer(room),
          ngrid = integer(1), near = integer(1), grid = double(room), point = double(room), reps = double(room * nboot),
          status = integer(1), NAOK = TRUE)
  if (r$status != 0L)
    stop(switch(r$status, "Tstop must be greater than Tstart", "invalid input", "not enough room for the result"))
  g <- seq_len(r$ngrid)
  stages$kernel <- lap()
  if (r$near > 0L)
    warning(r$near, " warnings about times (close enough for survival::aeqSurv to treat as equal in some bootstrap resample, or ages so large that crprep's tie-breaking shift is lost): the R base case ",
            "may then differ from this code", call. = FALSE)
  if (!c_interval) return(structure(data.frame(time = r$grid[g], SumCIs = r$point[g]), near_ties = r$near))
  out <- cb_result(r$grid[g], r$point[g], matrix(r$reps[seq_len(r$ngrid * nboot)], r$ngrid, nboot), nboot)
  stages$interval <- lap()
  attr(out, "stages") <- stages
  attr(out, "near_ties") <- r$near
  out
}
```

## I.5 `r/cb_hybrid_python.R`

R + Python arm: R interface, arithmetic in Python (46 lines).

```R
# R + Python: R keeps the interface and draws the bootstrap samples; the arithmetic is done by the Python
# package python/cbkernel (compiled with Numba when it is installed, otherwise NumPy), through reticulate.
#
#   MCC_python(id, time, cause, Tstart = 0)                        the curve, as MCC()
#   MCC_python(id, time, cause, Tstart, c_interval = TRUE)         with bootstrap, as MCC_boot_fast()
#
# Python is the one named in RETICULATE_PYTHON; the package is found through PYTHONPATH (bench/env.sh sets
# both). Needs cb_common.R.

cb_python <- local({
  api <- NULL
  function() {
    if (is.null(api)) {
      api <<- reticulate::import("cbkernel.api", convert = TRUE)
      api$warm_up()                       # load the kernel now, so that the first analysis is not slower
    }
    api
  }
})

MCC_python <- function(id, time, cause, Tstart = 0, c_interval = FALSE, nboot = 1000L,
                       estimator = c("baseline", "aj"), seed_offset = 2016L) {
  estimator <- match.arg(estimator)
  mark <- proc.time()[["elapsed"]]
  lap <- function() { now <- proc.time()[["elapsed"]]; d <- now - mark; mark <<- now; d }
  api <- cb_python()
  Tstart <- cb_check(id, time, cause, Tstart)
  s <- cb_subjects(id)
  nboot <- if (c_interval) as.integer(nboot) else 1L
  stages <- list(prepare = lap())
  w <- if (c_interval) cb_weights(s$nsub, nboot, seed_offset) else matrix(1, s$nsub, 1L)
  stages$draws <- lap()
  r <- api$from_r(as.integer(s$group), as.numeric(time), as.integer(cause), Tstart, w, estimator)
  times <- as.numeric(r$time); point <- as.numeric(r$point)
  stages$kernel <- lap()
  if (r$near_ties > 0L)
    warning(r$near_ties, " warnings about times (close enough for survival::aeqSurv to treat as equal in some bootstrap resample, or ages so large that crprep's tie-breaking shift is lost): the R base case ",
            "may then differ from this code", call. = FALSE)
  if (!c_interval) return(structure(data.frame(time = times, SumCIs = point), near_ties = r$near_ties))
  out <- cb_result(times, point, t(r$reps), nboot)
  stages$interval <- lap()
  attr(out, "stages") <- stages
  attr(out, "kernel") <- r$kernel
  attr(out, "near_ties") <- r$near_ties
  out
}
```

## I.6 `r/run_task.R`

Runs any R arm on a list of tasks and writes results and a time log (76 lines).

```R
#!/usr/bin/env Rscript
# Run one or more cumulative burden tasks with one of the R arms and write the results and a time log.
#
#   Rscript r/run_task.R --arm ARM --list FILE --nboot N [--estimator baseline|aj]
#
#   ARM   baseline   MCCfunctions_Revised.R, unchanged (fast engine, grid = "original")
#         survfit    the same file with km_engine = "survfit" (its reference engine)
#         direct     the direct formula in plain R (cb_direct.R)
#         python     R interface and random numbers, arithmetic in Python (cb_hybrid_python.R)
#         rust       R interface and random numbers, arithmetic in Rust (cb_hybrid_rust.R)
#   FILE  one task per line: name <tab> input csv <tab> output prefix
#
# For each task: PREFIX.curve.csv (time, SumCIs, low, up), PREFIX.reps.f64 (the replicate curves, one after
# another, 8-byte numbers) and PREFIX.time.json (seconds per stage).

args <- commandArgs(trailingOnly = TRUE)
opt <- list(estimator = "baseline", nboot = "1000")
for (i in seq(1, length(args), by = 2)) opt[[sub("^--", "", args[i])]] <- args[i + 1]
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
here <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE)))   # Rscript writes spaces in a path as ~+~
nboot <- as.integer(opt$nboot)
arm <- opt$arm
clock <- function() proc.time()[["elapsed"]]

t0 <- clock()
suppressPackageStartupMessages({
  if (arm %in% c("baseline", "survfit")) {
    source(file.path(here, "MCCfunctions_Revised.R"))
  } else {
    source(file.path(here, "cb_common.R"))
    source(file.path(here, switch(arm, direct = "cb_direct.R", python = "cb_hybrid_python.R",
                                  rust = "cb_hybrid_rust.R", stop("unknown arm: ", arm))))
  }
})
t_load <- clock() - t0
if (arm != "baseline" && arm != "survfit") {
  run <- switch(arm, direct = MCC_direct, python = MCC_python, rust = MCC_rust)
} else if (opt$estimator != "baseline") {
  stop("the base case has one estimator")
}

tasks <- read.delim(opt$list, header = FALSE, col.names = c("task", "input", "prefix"),
                    stringsAsFactors = FALSE, quote = "")
for (j in seq_len(nrow(tasks))) {
  cpu0 <- sum(proc.time()[c("user.self", "sys.self")])
  t0 <- clock()
  d <- read.csv(tasks$input[j], colClasses = c("character", "numeric", "integer", "numeric"))
  t_read <- clock() - t0

  t0 <- clock()
  if (arm %in% c("baseline", "survfit")) {
    engine <- if (arm == "baseline") "fast" else "survfit"
    point <- MCC(d$id, d$time, d$cause, Tstart = d$tstart, km_engine = engine)
    t_point <- clock() - t0
    t0 <- clock()
    out <- MCC_boot_fast(d$id, d$time, d$cause, d$tstart, nboot = nboot, km_engine = engine,
                         grid = "original", progress_every = 0L, on_error = "skip")
    stages <- list(point = t_point, bootstrap = clock() - t0)
  } else {
    out <- run(d$id, d$time, d$cause, d$tstart, c_interval = TRUE, nboot = nboot, estimator = opt$estimator)
    stages <- c(attr(out, "stages"), list(all = clock() - t0))
  }

  t0 <- clock()
  ci <- out$MCC_CI
  writeLines(c("time,SumCIs,low,up", sprintf("%.17g,%.17g,%.17g,%.17g", ci$time, ci$SumCIs, ci$low, ci$up)),
             paste0(tasks$prefix[j], ".curve.csv"))
  writeBin(as.vector(as.matrix(out$MCCw1000vals[, -(1:2)])), paste0(tasks$prefix[j], ".reps.f64"))
  t_write <- clock() - t0
  log <- list(arm = paste0("r_", arm), task = tasks$task[j], estimator = opt$estimator, nboot = nboot,
              subjects = length(unique(d$id)), rows = nrow(d), grid = nrow(ci), n_success = out$n_success,
              near_ties = if (is.null(attr(out, "near_ties"))) NA else attr(out, "near_ties"),
              load = if (j == 1L) t_load else 0, read = t_read, stages = stages, write = t_write,
              cpu = sum(proc.time()[c("user.self", "sys.self")]) - cpu0)
  writeLines(jsonlite::toJSON(log, auto_unbox = TRUE, digits = 9), paste0(tasks$prefix[j], ".time.json"))
}
```

## I.7 `checks/check_aj.R`

Checks estimator 'aj' against survival::survfit (56 lines).

```R
#!/usr/bin/env Rscript
# Check estimator = "aj" against the survival package, which is independent of every arm here.
#
#   Rscript checks/check_aj.R --list FILE --out results.csv
#
# FILE: one task per line, name <tab> input csv (id,time,cause,tstart) [<tab> anything].
# For each task the curve of MCC_direct(estimator = "aj") is compared with the sum over event orders of the
# Aalen-Johansen cumulative incidence from survival::survfit (delayed entry, death as a competing event),
# at every time at which either curve can change.

args <- commandArgs(trailingOnly = TRUE)
opt <- list()
for (i in seq(1, length(args), by = 2)) opt[[sub("^--", "", args[i])]] <- args[i + 1]
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
here <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE)))
suppressPackageStartupMessages(library(survival))
source(file.path(here, "..", "r", "cb_common.R"))
source(file.path(here, "..", "r", "cb_direct.R"))

step_at <- function(times, values, at) c(0, values)[findInterval(at, times) + 1L]

reference <- function(d) {
  at_entry <- d$time == d$tstart
  d$time[at_entry] <- d$tstart[at_entry] + exp(-13)
  key <- ifelse(d$cause == 1, 0, ifelse(d$cause == 0, 1, 2))
  d <- d[order(d$id, d$time, key), ]
  d$k <- ave(seq_len(nrow(d)), d$id, FUN = seq_along)
  d$count <- ave(d$k, d$id, FUN = length)
  curves <- list()
  for (k in seq_len(max(c(0, d$k[d$cause == 1])))) {
    e <- d[d$k == pmin(d$count, k), ]
    e$cause[e$count < k & e$cause == 1] <- 0
    if (!any(e$cause == 1)) next
    fit <- survfit(Surv(tstart, time, factor(cause, 0:2)) ~ 1, data = e, id = id)
    curves[[length(curves) + 1L]] <- list(time = fit$time, cif = fit$pstate[, 2])
  }
  curves
}

tasks <- read.delim(opt$list, header = FALSE, stringsAsFactors = FALSE, quote = "")
rows <- vector("list", nrow(tasks))
for (j in seq_len(nrow(tasks))) {
  d <- read.csv(tasks[j, 2], colClasses = c("character", "numeric", "integer", "numeric"))
  mine <- MCC_direct(d$id, d$time, d$cause, d$tstart, estimator = "aj")
  ref <- reference(d)
  at <- sort(unique(c(mine$time, unlist(lapply(ref, `[[`, "time")))))
  total <- if (length(ref)) Reduce(`+`, lapply(ref, function(r) step_at(r$time, r$cif, at))) else 0 * at
  rows[[j]] <- data.frame(task = tasks[j, 1], subjects = length(unique(d$id)), events = sum(d$cause == 1),
                          event_orders = length(ref), times_checked = length(at),
                          largest_difference = max(abs(total - step_at(mine$time, mine$SumCIs, at))),
                          burden_at_end = tail(mine$SumCIs, 1))
}
out <- do.call(rbind, rows)
write.csv(out, opt$out, row.names = FALSE)
cat(sprintf("%d tasks, %d times checked: largest difference between the direct formula (aj) and survival::survfit %.3g\n",
            nrow(out), sum(out$times_checked), max(out$largest_difference)))
```

## I.8 `checks/check_tie_rule.R`

Shows the tie-rule difference on one data set (66 lines).

```R
#!/usr/bin/env Rscript
# Where the R base case and the Aalen-Johansen estimator part: the rule for tied times.
#
#   Rscript checks/check_tie_rule.R [input csv (id,time,cause,tstart)]      default: the dummy data
#
# Uses the first event order only (each subject's first record), where the cumulative burden is one
# cumulative incidence, and shows:
#   1. the value from mstate::crprep as installed, from the corrected crprep in MCCfunctions_Revised.R, and
#      from survival::survfit (Aalen-Johansen with delayed entry);
#   2. that the censoring weights of the corrected crprep follow rule B below, not rule A:
#        rule A  a subject with an event at time c has left the risk set before a censoring at c
#        rule B  a subject with an event at time c is still in the risk set of a censoring at c
#      Rule A is the convention under which the weighted estimator equals Aalen-Johansen.

args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
here <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE)))
input <- if (length(args)) args[1] else file.path(here, "..", "data", "workloads", "dummy", "inputs", "dummy.csv")
suppressPackageStartupMessages({
  library(survival)
  library(mstate)
  source(file.path(here, "..", "r", "MCCfunctions_Revised.R"))
})
options(digits = 12)

d <- read.csv(input, colClasses = c("character", "numeric", "integer", "numeric"))
at_entry <- d$time == d$tstart                       # as the base case: an event at entry is moved just after it
d$time[at_entry] <- d$tstart[at_entry] + exp(-13)
key <- ifelse(d$cause == 1, 0, ifelse(d$cause == 0, 1, 2))
d <- d[order(d$id, d$time, key), ]
k1 <- d[!duplicated(d$id), ]
a <- k1$tstart; x <- k1$time; s <- k1$cause
cat(sprintf("%s\n%d subjects; first record: %d events, %d competing events, %d censored\n", basename(input),
            nrow(k1), sum(s == 1), sum(s == 2), sum(s == 0)))
cat(sprintf("censoring times that are also the time of another subject's event or competing event: %d of %d\n",
            sum(unique(x[s == 0]) %in% x[s != 0]), length(unique(x[s == 0]))))
cat(sprintf("R %s, survival %s, mstate %s\n\n", getRversion(), packageVersion("survival"), packageVersion("mstate")))

cif <- function(crp) {
  e <- crp(Tstop = "time", status = "cause", data = k1, trans = 1, cens = 0, Tstart = "tstart", id = "id")
  tail(1 - weighted_KM_fast(e)$surv, 1)
}
installed <- getS3method("crprep", "default", envir = asNamespace("mstate"))
aj <- survfit(Surv(tstart, time, factor(cause, 0:2)) ~ 1, data = k1, id = id)
cat("1. Cumulative incidence of the first event at the last event time\n")
cat(sprintf("   mstate::crprep as installed, then weighted Kaplan-Meier      %.10f   (changes with the order of the rows)\n",
            cif(installed)))
cat(sprintf("   corrected crprep in MCCfunctions_Revised.R (the base case)   %.10f\n", cif(crprep_fixed)))
cat(sprintf("   survival::survfit, Aalen-Johansen with delayed entry         %.10f\n\n", max(aj$pstate[, 2])))

e <- crprep_fixed(Tstop = "time", status = "cause", data = k1, trans = 1, cens = 0, Tstart = "tstart", id = "id",
                  shorten = FALSE)
at_exit <- ave(e$Tstop, e$id, FUN = function(z) z[1])
competing <- e$status == 2
uc <- sort(unique(x[s == 0]))
weights <- function(events_leave_first) {
  at_risk <- vapply(uc, function(v) sum(a < v & x >= v) - if (events_leave_first) sum(x == v & s != 0) else 0, 0)
  g <- c(1, cumprod(1 - vapply(uc, function(v) sum(x == v & s == 0), 0) / at_risk))
  g_before <- function(t) g[findInterval(t, uc, left.open = TRUE) + 1]
  w <- g_before(e$Tstop) / g_before(at_exit)
  w[!competing] <- 1
  w
}
cat(sprintf("2. Censoring weights of the corrected crprep (%s rows), largest difference from\n", format(nrow(e), big.mark = ",")))
cat(sprintf("   rule A (events leave before a censoring at the same time)    %.3g\n", max(abs(e$weight.cens - weights(TRUE)))))
cat(sprintf("   rule B (events still at risk at a censoring at the same time) %.3g\n", max(abs(e$weight.cens - weights(FALSE)))))
```

## I.9 `python/cbkernel/core.py`

Python: the estimator (NumPy) (246 lines).

```python
"""Cumulative burden (mean cumulative count by summed cumulative incidence) without data expansion.

The R base case (MCCfunctions_Revised.R) builds, for every event order k (first event, second event, ...), a
competing-risks data set with one row per subject, expands it with mstate::crprep into weighted rows and runs a
weighted Kaplan-Meier. The same numbers follow from sums over sorted times, with no expansion:

    n(t)   = number with entry < t <= exit                               (the risk set)
    G(t-)  = product over censoring times c < t of 1 - censored(c) / n(c)
    H(t-)  = product over entry times v >= t of 1 - entered(v) / #(entry <= v < exit)
    C(t-)  = sum over competing events at x < t of 1 / (G(x-) H(x-))
    hazard = events(t) / (n(t) + G(t-) H(t-) C(t-));   CIF_k(t) = 1 - product(1 - hazard)

estimator "baseline" is exactly that, and reproduces the R base case. In it, a subject with an event at time c
is still counted in n(c) when another subject is censored at c.
estimator "aj" is the Aalen-Johansen estimator with delayed entry (S(t-) * events(t) / n(t)), which is what
survival::survfit gives; it removes events before censorings at the same time. Without delayed entry the base
case uses cmprsk::cuminc, which is "aj".

Where the base case and these formulas can differ (with delayed entry):
  - the base case reads its times through survival::survfit, which treats times closer than aeqSurv's tolerance
    (about 1.5e-8 times the mean of the times, at least 1.5e-8) as equal. Exact ties are covered by the formulas
    above. Times that are close but not equal are not: this code uses them as given. prepare() counts, in each
    event order, pairs of distinct times that are no further apart than the largest tolerance aeqSurv could use in
    any bootstrap resample or after its small time shifts (Prepared.near_ties), and warns. If the count is 0 the
    base case cannot merge two distinct ages of the data: a resample's adjacent times are a subset of the full
    data's, so a merged pair in a resample implies a close pair in the full data; the mean that sets the tolerance
    is at most the largest time; the shifts are about 1e-12. (It can still merge the two shifted copies of one
    exact age, which is the exact-tie rule above.) With ages computed from dates the count is 0, because two
    dates differ by at least a day.
  - the base case breaks ties by adding 1000 * machine epsilon (2.2e-13) to censoring times. For ages of about
    2,048 or more that sum equals the age in floating point, the tie rule above is lost, and the base case then
    treats exact ties differently. prepare() adds 1 to near_ties and warns in that case (ages in days).
  - the base case fails a replicate whose weights are extreme: its sums of weights overflow near 1e308. This
    code stops a replicate when 1 / (G H) at a competing event exceeds 1e100, which also covers the base case's
    overflow, and so is stricter than the base case where the weights are between 1e100 and 1e308.
  - the base case stops a replicate when a weighted hazard falls outside 0 to 1 (more than 1e-10 beyond) and
    clamps it to that range otherwise. increments() does the same.
  - the base case's crprep needs, in every event order of a resample that has events, at least one subject with
    a non-zero entry time (when the resample has any). Otherwise that replicate fails. curve() applies the same
    rule, so such a replicate fails here too.

A bootstrap replicate is the same calculation with each subject weighted by the number of times it was drawn.
"""
import math
import warnings

import numpy as np

from .rrandom import r_sample_indices

TIE_SHIFT = 2.2603294069810542e-06          # exp(-13) as R gives it: added when an event falls at the entry time
NO_EVENT_TIME = 20.0                         # the base case returns one row (time 20, burden 0) when there is no event
TIME_TOLERANCE = 1.4901161193847656e-08      # sqrt(.Machine$double.eps), survival::aeqSurv's default
NEAR_MARGIN = 1e-9                           # added to the cutoff for the shifts of 2e-13 to 4e-13 that crprep makes
HAZARD_TOL = 1e-10                           # the base case's tolerance for a hazard outside 0 to 1
PREC = 1000 * 2.220446049250313e-16         # crprep's tie-breaking shift
MIN_WEIGHT = 1e-100                          # G(t-) H(t-) below this at a competing event: refuse (reciprocal would overflow)
ESTIMATORS = ("baseline", "aj")


class Order:
    """One event order: one row per subject, and the positions of its times on the order's own time axis."""
    __slots__ = ("times", "ia", "ix", "status", "sub", "ixs", "events", "pos", "dsub", "dsub_mask")


class Prepared:
    __slots__ = ("nsub", "orders", "truncated", "delayed", "grid", "point", "near_ties")


def prepare(ids, time, cause, tstart=0.0):
    time = np.array(time, dtype=np.float64)
    cause = np.asarray(cause)
    if not np.isin(cause, (0, 1, 2)).all():
        raise ValueError("cause must be 0, 1 or 2")
    cause = cause.astype(np.int64)
    tstart = np.array(np.broadcast_to(np.asarray(tstart, dtype=np.float64), time.shape))
    ids = np.asarray(ids)
    if (ids.dtype.kind == "f" and np.isnan(ids).any()) or (ids.dtype == object and any(
            i is None or (isinstance(i, float) and i != i) for i in ids)):
        raise ValueError("missing subject id")
    if len(ids) >= 2**31:
        raise ValueError("more than 2^31 rows is not supported")
    if not (len(ids) == len(time) == len(cause)):
        raise ValueError("id, time and cause must have the same length")
    if not (np.isfinite(time).all() and np.isfinite(tstart).all()):
        raise ValueError("missing or infinite times")
    if (time < 0).any() or (tstart < 0).any():
        raise ValueError("negative times are not supported")
    same = time == tstart
    time[same] = tstart[same] + TIE_SHIFT

    # subjects numbered in order of first appearance, as R's unique(id)
    _, first_pos, inverse = np.unique(ids, return_index=True, return_inverse=True)
    rank = np.empty(len(first_pos), dtype=np.int64)
    rank[np.argsort(first_pos, kind="stable")] = np.arange(len(first_pos))
    subject = rank[inverse]
    nsub = len(first_pos)

    key = np.where(cause == 1, 0, np.where(cause == 0, 1, 2))      # tied times: event, censoring, competing
    o = np.lexsort((key, time, subject))
    time, cause, tstart, subject = time[o], cause[o], tstart[o], subject[o]
    counts = np.bincount(subject, minlength=nsub)
    first = np.cumsum(counts) - counts
    order_in_subject = np.arange(len(time)) - np.repeat(first, counts) + 1

    p = Prepared()
    p.nsub = nsub
    p.delayed = np.bincount(subject, tstart != 0, minlength=nsub) > 0
    p.truncated = bool(p.delayed.any())
    p.orders = []
    p.near_ties = 0
    is_event = cause == 1
    n_orders = int(order_in_subject[is_event].max()) if is_event.any() else 0
    for k in range(1, n_orders + 1):
        idx = first + np.minimum(counts, k) - 1                    # the kth record, or the last one
        status = cause[idx].copy()
        status[(counts < k) & (status == 1)] = 0                   # a last record that is an event: censored there
        if not (status == 1).any():
            continue
        a, x = tstart[idx], time[idx]
        if p.truncated and (a >= x).any():
            raise ValueError("an entry time is not before the exit time")
        od = Order()
        od.times, inv = np.unique(np.concatenate([x, a]), return_inverse=True)
        od.ix, od.ia, od.status = inv[:nsub], inv[nsub:], status
        od.sub = [np.flatnonzero(status == s) for s in (0, 1, 2)]
        od.dsub_mask = a != 0
        od.dsub = np.flatnonzero(od.dsub_mask)
        od.ixs = [od.ix[i] for i in od.sub]
        od.events = np.flatnonzero(np.bincount(od.ixs[1], minlength=len(od.times)) > 0)
        if p.truncated:
            p.near_ties += int((np.diff(od.times) <= TIME_TOLERANCE * max(1.0, np.abs(od.times).max()) + NEAR_MARGIN).sum())
        p.orders.append(od)
    if p.truncated and p.orders and (((time + PREC) == time).any() or ((tstart + 2 * PREC) == tstart).any()):
        p.near_ties += 1                                           # ages so large that crprep's shift is lost
    if p.near_ties:
        warnings.warn(f"{p.near_ties} warnings about times: pairs of distinct times close enough for survival::aeqSurv to "
                      "treat them as equal in some bootstrap resample, or ages so large (about 2,000 or more) that crprep's "
                      "tie-breaking shift of 2e-13 is lost in floating point. The R base case may then differ from this "
                      "code, so the results can differ from it",
                      RuntimeWarning, stacklevel=2)
    _set_grid(p)
    return p


def _exclusive(x, op, start):
    out = np.empty_like(x)
    out[0] = start
    op(x[:-1], out=out[1:])
    return out


def increments(od, w, estimator, truncated):
    """The rise of the order's cumulative incidence at each of its possible event times (od.events)."""
    nt = len(od.times)
    wa = np.bincount(od.ia, w, nt)
    w0, w1, w2 = (np.bincount(od.ixs[s], w[od.sub[s]], nt) for s in (0, 1, 2))
    wx = w0 + w1 + w2
    ca, cx = np.cumsum(wa), np.cumsum(wx)
    n = (ca - wa) - (cx - wx)
    ev = od.events
    with np.errstate(divide="ignore", invalid="ignore"):
        if estimator == "aj" or not truncated:
            h = np.where(n > 0, (w1 + w2) / n, 0.0)
            return _exclusive(1.0 - h, np.cumprod, 1.0)[ev] * np.where(w1[ev] > 0, w1[ev] / n[ev], 0.0)
        g = _exclusive(np.where(w0 > 0, 1.0 - w0 / n, 1.0), np.cumprod, 1.0)
        fe = np.where(wa > 0, 1.0 - wa / (ca - cx), 1.0)
        weight = g * np.cumprod(fe[::-1])[::-1]
        c = _exclusive(np.where(w2 > 0, np.where(weight > MIN_WEIGHT, w2 / weight, np.nan), 0.0), np.cumsum, 0.0)
        hazard = np.where(w1[ev] > 0, w1[ev] / (n[ev] + weight[ev] * c[ev]), 0.0)
        if not ((hazard >= -HAZARD_TOL) & (hazard <= 1.0 + HAZARD_TOL)).all():     # also catches NaN
            return np.full(len(ev), np.nan)
        hazard = np.clip(hazard, 0.0, 1.0)
        return np.diff(1.0 - np.cumprod(1.0 - hazard), prepend=0.0)


def _set_grid(p, estimator="baseline"):
    """Time points of the full-data curve, and where each order's event times fall on them."""
    w = np.ones(p.nsub)
    kept = [od.times[od.events][increments(od, w, estimator, p.truncated) != 0] for od in p.orders]
    if not p.orders:
        p.grid = np.array([NO_EVENT_TIME])
    else:
        p.grid = np.unique(np.concatenate(kept + ([] if p.truncated else [np.zeros(1)])))
        if not np.isfinite(p.grid).all() or (len(p.grid) == 0):
            raise ValueError("no estimable event times: the risk set is empty or the weights are not defined")
    for od in p.orders:
        od.pos = np.searchsorted(p.grid, od.times[od.events])


def curve(p, w, estimator):
    """Cumulative burden on p.grid for subject weights w."""
    total = np.zeros(len(p.grid) + 1)
    truncated = p.truncated and bool(w[p.delayed].any())
    if truncated and estimator == "baseline":
        for od in p.orders:
            if w[od.sub[1]].sum() > 0 and w[od.dsub].sum() == 0:       # the base case's crprep fails here
                return np.full(len(p.grid), np.nan)
    for od in p.orders:
        np.add.at(total, od.pos, increments(od, w, estimator, truncated))
    return np.cumsum(total[:-1])


def point_estimate(ids, time, cause, tstart=0.0, estimator="baseline"):
    p = prepare(ids, time, cause, tstart)
    if estimator != "baseline":
        _set_grid(p, estimator)
    point = curve(p, np.ones(p.nsub), estimator)
    if not np.isfinite(point).all():
        raise ValueError("the cumulative burden is not finite (empty risk set or undefined weights)")
    return p, point


def draw_weights(nsub, nboot, seed_offset=2016):
    """Row b: how many times each subject is drawn in replicate b, as set.seed(b + seed_offset); sample(uid, TRUE)."""
    w = np.empty((nboot, nsub))
    for b in range(nboot):
        w[b] = np.bincount(r_sample_indices(b + 1 + seed_offset, nsub), minlength=nsub)
    return w


def percentile_interval(mat):
    """Order statistics as in the base case: the ceiling(0.025 n)th and ceiling(0.975 n)th of the valid replicates."""
    valid = np.isfinite(mat).all(axis=1)
    nv = int(valid.sum())
    if nv < 2:
        raise ValueError("fewer than 2 successful bootstrap replicates")
    s = np.sort(mat[valid], axis=0)
    lo, hi = max(1, math.ceil(0.025 * nv)), max(1, math.ceil(0.975 * nv))
    return s[lo - 1], s[hi - 1], nv


def bootstrap(p, weights, estimator="baseline", kernel=None):
    """Replicate curves (one row per replicate) on p.grid. kernel: None for NumPy, or a compiled replacement."""
    weights = np.asarray(weights, dtype=np.float64)
    if weights.ndim != 2 or weights.shape[1] != p.nsub or not np.isfinite(weights).all() or (weights < 0).any():
        raise ValueError(f"weights must be non-negative numbers, one row per replicate and one column per subject "
                         f"({p.nsub}); got shape {weights.shape}")
    if kernel is not None:
        mat = kernel(p, weights, estimator)
    else:
        mat = np.empty((len(weights), len(p.grid)))
        for b, w in enumerate(weights):
            mat[b] = curve(p, w, estimator)
    mat[~np.isfinite(mat).all(axis=1)] = np.nan                       # a failed replicate fails as a whole
    return mat
```

## I.10 `python/cbkernel/numba_kernel.py`

Python: the compiled bootstrap loop (Numba) (138 lines).

```python
"""The bootstrap loop of core.py, compiled with Numba. Same arithmetic in the same order, one subject at a time."""
import numpy as np
from numba import njit


@njit(cache=True)
def _replicates(weights, nt, ia, ix, status, dl, ev_ptr, ev_idx, ev_pos, delayed, truncated, baseline, ngrid):
    nboot, nsub = weights.shape
    n_orders = len(nt)
    m_max = 1
    for k in range(n_orders):
        m_max = max(m_max, nt[k])
    wa = np.empty(m_max)
    w0 = np.empty(m_max)
    w1 = np.empty(m_max)
    w2 = np.empty(m_max)
    risk = np.empty(m_max)
    hm = np.empty(m_max)
    total = np.empty(ngrid + 1)
    out = np.empty((nboot, ngrid))
    for b in range(nboot):
        w = weights[b]
        weighted = False
        if truncated and baseline:
            for i in range(nsub):
                if delayed[i] and w[i] != 0.0:
                    weighted = True
                    break
        total[:] = 0.0
        failed = False
        for k in range(n_orders):
            m = nt[k]
            if weighted:
                # the base case's crprep fails if an order with events has no subject with a non-zero entry
                evw = 0.0
                dw = 0.0
                for i in range(nsub):
                    if w[i] != 0.0:
                        if status[k, i] == 1:
                            evw += w[i]
                        if dl[k, i]:
                            dw += w[i]
                if evw > 0.0 and dw == 0.0:
                    failed = True
                    break
            wa[:m] = 0.0
            w0[:m] = 0.0
            w1[:m] = 0.0
            w2[:m] = 0.0
            for i in range(nsub):
                wi = w[i]
                if wi != 0.0:
                    wa[ia[k, i]] += wi
                    s = status[k, i]
                    if s == 0:
                        w0[ix[k, i]] += wi
                    elif s == 1:
                        w1[ix[k, i]] += wi
                    else:
                        w2[ix[k, i]] += wi
            e = ev_ptr[k]
            e_end = ev_ptr[k + 1]
            ca = 0.0
            cx = 0.0
            if not weighted:
                surv = 1.0
                for u in range(m):
                    n = ca - cx
                    if e < e_end and ev_idx[e] == u:
                        if w1[u] > 0.0:
                            total[ev_pos[e]] += surv * (w1[u] / n)
                        e += 1
                    if n > 0.0:
                        surv *= 1.0 - (w1[u] + w2[u]) / n
                    ca += wa[u]
                    cx += w0[u] + w1[u] + w2[u]
                continue
            for u in range(m):
                risk[u] = ca - cx
                ca += wa[u]
                cx += w0[u] + w1[u] + w2[u]
                hm[u] = 1.0 - wa[u] / (ca - cx) if wa[u] > 0.0 else 1.0
            acc = 1.0
            for u in range(m - 1, -1, -1):
                acc *= hm[u]
                hm[u] = acc
            g = 1.0
            c = 0.0
            surv = 1.0
            before = 0.0
            for u in range(m):
                weight = g * hm[u]
                if e < e_end and ev_idx[e] == u:
                    if w1[u] > 0.0:
                        h = w1[u] / (risk[u] + weight * c)
                        if not (h >= -1e-10 and h <= 1.0 + 1e-10):          # also catches NaN
                            failed = True
                            break
                        surv *= 1.0 - min(1.0, max(0.0, h))
                    cif = 1.0 - surv
                    total[ev_pos[e]] += cif - before
                    before = cif
                    e += 1
                if w0[u] > 0.0:
                    g *= 1.0 - w0[u] / risk[u]
                if w2[u] > 0.0:
                    c += w2[u] / weight if weight > 1e-100 else np.nan
            if failed:
                break
        if failed:
            out[b, :] = np.nan
            continue
        acc = 0.0
        for j in range(ngrid):
            acc += total[j]
            out[b, j] = acc
    return out


def pack(p):
    """The prepared orders as flat arrays."""
    k = len(p.orders)
    nt = np.array([len(od.times) for od in p.orders], dtype=np.int64)
    ia = np.array([od.ia for od in p.orders], dtype=np.int32).reshape(k, p.nsub)
    ix = np.array([od.ix for od in p.orders], dtype=np.int32).reshape(k, p.nsub)
    status = np.array([od.status for od in p.orders], dtype=np.int8).reshape(k, p.nsub)
    if p.nsub >= 2**31 or int(nt.max(initial=0)) >= 2**31:
        raise ValueError("more than 2^31 subjects or time points is not supported by the Numba kernel")
    dl = np.array([od.dsub_mask for od in p.orders], dtype=np.int8).reshape(k, p.nsub)
    ev_ptr = np.zeros(k + 1, dtype=np.int64)
    ev_ptr[1:] = np.cumsum([len(od.events) for od in p.orders])
    ev_idx = np.concatenate([od.events for od in p.orders] + [np.zeros(0, dtype=np.int64)]).astype(np.int64)
    ev_pos = np.concatenate([od.pos for od in p.orders] + [np.zeros(0, dtype=np.int64)]).astype(np.int64)
    return nt, ia, ix, status, dl, ev_ptr, ev_idx, ev_pos, p.delayed, p.truncated


def kernel(p, weights, estimator):
    return _replicates(np.ascontiguousarray(weights, dtype=np.float64), *pack(p), estimator == "baseline", len(p.grid))
```

## I.11 `python/cbkernel/rrandom.py`

Python: R's set.seed() and sample(), reproduced (59 lines).

```python
"""R's subject resampling, reproduced: set.seed(seed); sample(uid, replace = TRUE).

Covers R 3.6 and later with the default generator (Mersenne-Twister) and the default sample kind
("Rejection"). The approach follows tools/r_random.py in the SHEENA kit; this version also handles more
than 32,768 subjects (R then draws two or more 16-bit pieces per try).
"""
import threading

import numpy as np


def _lcg_table():
    """R fills the generator's 624 numbers with s -> 69069 s + 1 (mod 2^32), after 51 warm-up steps.
    Step j from a start s is A[j] * s + C[j], so the whole table is one multiplication."""
    a, c, mult, add = 1, 0, [], []
    for j in range(675):
        a, c = (69069 * a) & 0xFFFFFFFF, (69069 * c + 1) & 0xFFFFFFFF
        if j >= 51:
            mult.append(a), add.append(c)
    return np.array(mult, dtype=np.uint64), np.array(add, dtype=np.uint64)


_MULT, _ADD = _lcg_table()


class _PerThread(threading.local):
    def __init__(self):
        self.generator = np.random.MT19937(0)


_local = _PerThread()


def _mt_state(seed):
    s = np.uint64(int(seed) & 0xFFFFFFFF)
    return ((_MULT * s + _ADD) & np.uint64(0xFFFFFFFF)).astype(np.uint32)


def r_sample_indices(seed, n):
    """Positions (0-based) that R's sample.int(n, n, replace = TRUE) returns after set.seed(seed)."""
    n = int(n)
    bg = _local.generator                                 # one generator per thread: its state is replaced at every call
    bg.state = {"bit_generator": "MT19937", "state": {"key": _mt_state(seed), "pos": 624}}
    bits = (n - 1).bit_length()                           # ceiling(log2(n)), as R
    pieces = bits // 16 + 1
    mask = np.uint64((1 << bits) - 1)
    out = np.empty(n, dtype=np.int64)
    filled = 0
    while filled < n:
        tries = int((n - filled) * (1 << bits) / n * 1.1) + 64
        raw = (bg.random_raw(tries * pieces) >> np.uint64(16)).reshape(tries, pieces)
        v = np.zeros(tries, dtype=np.uint64)
        for j in range(pieces):
            v = v * np.uint64(65536) + raw[:, j]
        v &= mask
        ok = v[v < np.uint64(n)][: n - filled]
        out[filled: filled + len(ok)] = ok
        filled += len(ok)
    return out
```

## I.12 `python/cbkernel/api.py`

Python: one call for a whole analysis (72 lines).

```python
"""One call that does the whole analysis of one data set. Used by run_task.py and by the R + Python arm."""
import importlib.util
import time

import numpy as np

from . import core


def get_kernel(name):
    """Returns (the name used, the compiled bootstrap loop or None for NumPy). "auto": Numba if installed."""
    if name == "numpy":
        return name, None
    if name == "auto" and importlib.util.find_spec("numba") is None:
        return "numpy", None
    if name in ("numba", "auto"):
        from .numba_kernel import kernel
        return "numba", kernel
    raise ValueError(f"unknown kernel: {name}")


def warm_up(kernel="auto"):
    """Load the kernel (and compile it, the first time on a computer) before any timing. Returns its name."""
    r = cumulative_burden(np.array([1, 1, 2, 3]), np.array([2.0, 3.0, 2.5, 4.0]), np.array([1, 0, 2, 0]),
                          np.array([1.0, 1.0, 1.0, 1.5]), nboot=2, kernel=kernel)
    return r["kernel"]


def cumulative_burden(ids, times, cause, tstart=0.0, nboot=1000, estimator="baseline", kernel="numpy",
                      weights=None, seed_offset=2016, limits=True):
    """The curve, its replicates and the 95% limits.

    weights: None to draw the subjects as R does, or one row per replicate with the number of times each
    subject (in order of first appearance) is drawn.
    Returns a dict: time, point, low, up, reps (one row per replicate), n_success, stages (seconds).
    limits=False leaves out the 95% limits (the R + Python arm computes them in R).
    """
    if estimator not in core.ESTIMATORS:
        raise ValueError(f"estimator must be one of {core.ESTIMATORS}")
    stages, mark = {}, time.perf_counter()

    def lap(name):
        nonlocal mark
        now = time.perf_counter()
        stages[name] = now - mark
        mark = now

    p, point = core.point_estimate(ids, times, cause, tstart, estimator)
    lap("point")
    if weights is None:
        weights = core.draw_weights(p.nsub, int(nboot), seed_offset)
    else:
        weights = np.asarray(weights, dtype=np.float64)
    lap("draws")
    kernel, compiled = get_kernel(kernel)
    reps = core.bootstrap(p, weights, estimator, compiled)
    lap("bootstrap")
    low = up = n_success = None
    if limits:
        low, up, n_success = core.percentile_interval(reps)
        lap("interval")
    return {"time": p.grid, "point": point, "low": low, "up": up, "reps": reps, "n_success": n_success,
            "subjects": p.nsub, "stages": stages, "kernel": kernel, "near_ties": p.near_ties}


def from_r(group, times, cause, tstart, weights, estimator="baseline", kernel="auto"):
    """For the R + Python arm: R passes the subject numbers and its own draws (one column per replicate)."""
    r = cumulative_burden(np.asarray(group), np.asarray(times, dtype=np.float64), np.asarray(cause),
                          np.asarray(tstart, dtype=np.float64), estimator=estimator, kernel=kernel,
                          weights=np.asarray(weights, dtype=np.float64).T, limits=False)
    return {"time": r["time"], "point": r["point"], "reps": r["reps"], "stages": r["stages"], "kernel": r["kernel"],
            "near_ties": r["near_ties"]}
```

## I.13 `python/run_task.py`

Python: runs a list of tasks and writes results and a time log (68 lines).

```python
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
```

## I.14 `checks/check_estimators.py`

Check: the sum of cumulative incidences against the paper's equation 3 (157 lines).

```python
#!/usr/bin/env python3
"""The sum of cumulative incidences (what the cumulative burden code computes) against equation 3 of
Dong et al., Am J Epidemiol 2015;181:532-540 (the mean cumulative count), on the test tasks and on simulated data.

    python checks/check_estimators.py [workloads folder] > results/reproducibility/estimator_check.txt

Why: the paper's note added in proof says the two are identical only without censoring. The R base case and every
fast arm compute the sum of cumulative incidences (type = "SCI"). Equation 3 is the R file's MCC_eq(), which takes
no entry times. Here equation 3 is written with delayed entry:

    n(u)   = number with entry < u <= exit (subjects stay in it after an event)
    S(u-)  = product over death times d < u of 1 - deaths(d) / n(d)
    MCC(t) = sum over event times u <= t of S(u-) * events(u) / n(u)

That extension is this file's, not the paper's and not the R file's. It is checked here on the paper's five-subject
example only. The sum of cumulative incidences is cbkernel's (estimator "aj", and "baseline" for the tie rule).

Three parts:
  1. the paper's five-subject example (both must give 1.0);
  2. simulated data (constant event rate, death, independent censoring), where the true mean count is known:
     A. no delayed entry;  B. delayed entry, events before entry not counted;  C. delayed entry, events before
     entry placed at entry (the rule data/build_test_data.py uses for the hl and sjlife tasks);
  3. the test tasks, summed over conditions, at ages 30, 40 and 50, as built and with the at-entry events removed.
"""
import glob
import io
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from cbkernel import core  # noqa: E402

warnings.simplefilter("ignore")            # the near-tie warning concerns the R base case, not this comparison


def equation3(d):
    """Equation 3 with delayed entry. Returns the event times and the mean cumulative count at each."""
    d = d.copy()
    same = d.time == d.tstart
    d.loc[same, "time"] = d.tstart[same] + np.exp(-13)      # as the base case: an event at entry is just after it
    g = d.groupby("id", sort=False)
    entry = np.sort(g.tstart.first().values)
    exit_by_subject = g.time.max().values
    died = g.cause.max().values == 2
    exits = np.sort(exit_by_subject)

    def at_risk(t):                                          # entry < t <= exit
        return np.searchsorted(entry, t, side="left") - np.searchsorted(exits, t, side="left")

    death_times, deaths = np.unique(exit_by_subject[died], return_counts=True)
    survival = np.concatenate([[1.0], np.cumprod(1 - deaths / at_risk(death_times))])
    event_times, events = np.unique(d.time[d.cause == 1].values, return_counts=True)
    before = survival[np.searchsorted(death_times, event_times, side="left")]      # deaths strictly before
    return event_times, np.cumsum(before * events / at_risk(event_times))


def sum_of_cumulative_incidences(d, estimator="aj"):
    p, point = core.point_estimate(d.id.values, d.time.values, d.cause.values, d.tstart.values, estimator)
    return np.asarray(p.grid), np.asarray(point)


def value_at(times, values, ages):
    i = np.searchsorted(times, ages, side="right") - 1
    return np.where(i >= 0, np.asarray(values)[np.maximum(i, 0)], 0.0)


def simulate(delayed, at_entry, n=20000, seed=1, rate=1 / 25, mean_death=60.0):
    """Events at a constant rate from age 0 until death or censoring; entry uniform on 0 to 25 if delayed."""
    rng = np.random.default_rng(seed)
    death = rng.exponential(mean_death, n)
    censor = rng.uniform(20, 70, n)
    entry = rng.uniform(0, 25, n) if delayed else np.zeros(n)
    rows = []
    for i in range(n):
        end = min(death[i], censor[i])
        if end <= entry[i] + 1e-6:
            continue                                         # died or lost before entry: never in the study
        t = 0.0
        while True:
            t += rng.exponential(1 / rate)
            if t >= end:
                break
            if t > entry[i]:
                rows.append((i, t, 1, entry[i]))
            elif at_entry:
                rows.append((i, entry[i], 1, entry[i]))
        rows.append((i, end, 2 if death[i] < censor[i] else 0, entry[i]))
    return pd.DataFrame(rows, columns=["id", "time", "cause", "tstart"])


def fmt(a, digits=4):
    return "  ".join(f"{v:9.{digits}f}" for v in np.atleast_1d(a))


def main():
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / "data" / "workloads"

    print("1. The paper's five-subject example (Dong et al. 2015, tables 1 to 3): both must be 1.0")
    toy = pd.read_csv(io.StringIO(
        "id,time,cause,tstart\n1,8,0,0\n2,1,0,0\n3,5,2,0\n4,2,1,0\n4,6,1,0\n4,7,1,0\n4,8,0,0\n5,3,1,0\n5,3.0001,2,0\n"))
    print(f"   equation 3 {equation3(toy)[1][-1]:.6f}    sum of cumulative incidences "
          f"{sum_of_cumulative_incidences(toy)[1][-1]:.6f}\n")

    ages = np.array([30.0, 40.0, 50.0, 60.0])
    print("2. Simulated data: 20,000 subjects, one event per 25 years on average, death at a mean of 60 years,")
    print("   censoring uniform on 20 to 70, entry uniform on 0 to 25 when delayed. Mean number of events by age:")
    print(f"   {'age':46s}{fmt(ages, 0)}")
    print(f"   {'true value':46s}{fmt(60 / 25 * (1 - np.exp(-ages / 60)), 3)}")
    for label, delayed, at_entry in (("A. no delayed entry (censoring only)", False, False),
                                     ("B. delayed entry, earlier events not counted", True, False),
                                     ("C. delayed entry, earlier events placed at entry", True, True)):
        d = simulate(delayed, at_entry)
        print(f"   {label}")
        print(f"   {'      equation 3':46s}{fmt(value_at(*equation3(d), ages), 3)}")
        print(f"   {'      sum of cumulative incidences':46s}{fmt(value_at(*sum_of_cumulative_incidences(d), ages), 3)}")
    print()

    ages = np.array([30.0, 40.0, 50.0])
    sets = (("dummy data", [root / "dummy" / "inputs" / "dummy.csv"]),
            ("sjlife: 21 conditions, imputation 1", sorted(glob.glob(str(root / "sjlife" / "inputs" / "sj_i01_c*.csv")))),
            ("hl: grades 1-5, imputation 1, all conditions", sorted(glob.glob(str(root / "hl" / "inputs" / "hl_i01_g15_c*.csv")))))
    print("3. The test tasks, summed over conditions: events per person by age")
    for name, files in sets:
        for drop in (False, True):
            total = {"baseline": 0.0, "aj": 0.0, "eq3": 0.0}
            n_events = n_entry = 0
            for f in files:
                d = pd.read_csv(f)
                is_entry_event = (d.cause == 1) & (d.time == d.tstart)
                n_events += int((d.cause == 1).sum())
                n_entry += int(is_entry_event.sum())
                if drop:
                    d = d[~is_entry_event]
                if not (d.cause == 1).any():
                    continue
                for estimator in ("baseline", "aj"):
                    total[estimator] = total[estimator] + value_at(*sum_of_cumulative_incidences(d, estimator), ages)
                total["eq3"] = total["eq3"] + value_at(*equation3(d), ages)
            if drop and n_entry == 0:
                continue
            print(f"   {name}: {n_events} events, {n_entry} of them at entry"
                  + (" -- with the at-entry events removed" if drop else ""))
            print(f"   {'      age':46s}{fmt(ages, 0)}")
            print(f"   {'      sum of cumulative incidences, R rule':46s}{fmt(total['baseline'])}")
            print(f"   {'      sum of cumulative incidences, AJ':46s}{fmt(total['aj'])}")
            print(f"   {'      equation 3':46s}{fmt(total['eq3'])}")
            print(f"   {'      equation 3 against AJ, %':46s}{fmt(100 * (total['eq3'] / total['aj'] - 1), 2)}")
            print(f"   {'      AJ against R rule, %':46s}{fmt(100 * (total['aj'] / total['baseline'] - 1), 4)}", flush=True)
    print()


if __name__ == "__main__":
    main()
```

## I.15 `rust/Cargo.toml`

Rust: package file (17 lines).

```toml
[package]
name = "cbkernel"
version = "0.1.0"
edition = "2021"
description = "Cumulative burden (mean cumulative count) by the direct formula, with R-identical bootstrap resampling"

[lib]
crate-type = ["rlib", "cdylib"]

[[bin]]
name = "cbkernel"
path = "src/main.rs"

[profile.release]
opt-level = 3
lto = true
codegen-units = 1
```

## I.16 `rust/src/kernel.rs`

Rust: the estimator and the bootstrap (415 lines).

```rust
//! Cumulative burden by the direct formula. The method and the two estimators are described in
//! python/cbkernel/core.py; this file does the same arithmetic in the same order.

use crate::rrandom::RSampler;

/// exp(-13) as R gives it: added when an event falls at the entry time.
pub const TIE_SHIFT: f64 = 2.2603294069810542e-06;
/// The base case returns one row (time 20, burden 0) when there is no event.
pub const NO_EVENT_TIME: f64 = 20.0;
/// sqrt(.Machine$double.eps), survival::aeqSurv's default tolerance for treating times as equal.
pub const TIME_TOLERANCE: f64 = 1.4901161193847656e-8;
/// Added to the cutoff for the shifts of 2e-13 to 4e-13 that crprep makes.
pub const NEAR_MARGIN: f64 = 1e-9;
/// The base case's tolerance for a weighted hazard outside 0 to 1.
pub const HAZARD_TOL: f64 = 1e-10;
/// crprep's tie-breaking shift.
pub const PREC: f64 = 1000.0 * f64::EPSILON;
/// G(t-) H(t-) below this at a competing event: refuse, its reciprocal would overflow.
pub const MIN_WEIGHT: f64 = 1e-100;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Estimator {
    /// Reproduces MCCfunctions_Revised.R.
    Baseline,
    /// Aalen-Johansen with delayed entry.
    Aj,
}

/// One event order: one record per subject, and where its times fall on the order's own time axis.
pub struct Order {
    nt: usize,
    ia: Vec<u32>,
    ix: Vec<u32>,
    status: Vec<u8>,
    /// subjects whose entry time in this order is not zero
    del: Vec<bool>,
    ev_idx: Vec<u32>,
    ev_time: Vec<f64>,
    ev_pos: Vec<u32>,
}

pub struct Prepared {
    pub nsub: usize,
    pub grid: Vec<f64>,
    /// Pairs of distinct times closer than aeqSurv's tolerance (delayed entry only). The R base case treats
    /// them as equal and this code does not, so the results can differ from it.
    pub near_ties: usize,
    delayed: Vec<bool>,
    truncated: bool,
    orders: Vec<Order>,
    max_nt: usize,
}

pub struct Scratch {
    wa: Vec<f64>,
    w0: Vec<f64>,
    w1: Vec<f64>,
    w2: Vec<f64>,
    risk: Vec<f64>,
    hm: Vec<f64>,
    total: Vec<f64>,
    /// set when the base case's crprep would fail: an order with events has no subject with a non-zero entry
    failed: bool,
}

impl Scratch {
    pub fn new(p: &Prepared) -> Self {
        let m = p.max_nt.max(1);
        Scratch {
            wa: vec![0.0; m],
            w0: vec![0.0; m],
            w1: vec![0.0; m],
            w2: vec![0.0; m],
            risk: vec![0.0; m],
            hm: vec![0.0; m],
            total: vec![0.0; p.grid.len() + 1],
            failed: false,
        }
    }
}

/// group: the subject of each row, numbered from 0 in order of first appearance.
pub fn prepare(
    group: &[usize],
    time: &[f64],
    cause: &[u8],
    tstart: &[f64],
    est: Estimator,
) -> Result<Prepared, String> {
    let n = group.len();
    if n >= u32::MAX as usize / 2 {
        return Err("more than 2^31 rows is not supported".into());
    }
    if time.len() != n || cause.len() != n || tstart.len() != n {
        return Err("id, time, cause and Tstart must have the same length".into());
    }
    if time.iter().chain(tstart).any(|v| !v.is_finite()) {
        return Err("missing or infinite times".into());
    }
    if time.iter().chain(tstart).any(|&v| v < 0.0) {
        return Err("negative times are not supported".into());
    }
    if cause.iter().any(|&c| c > 2) {
        return Err("cause must be 0, 1 or 2".into());
    }
    let nsub = group.iter().max().map_or(0, |m| m + 1);
    let time: Vec<f64> = (0..n)
        .map(|i| if time[i] == tstart[i] { tstart[i] + TIE_SHIFT } else { time[i] })
        .collect();
    // tied times within a subject: event, censoring, competing event
    let key = |c: u8| match c {
        1 => 0u8,
        0 => 1,
        _ => 2,
    };
    let mut rows: Vec<usize> = (0..n).collect();
    rows.sort_by(|&i, &j| {
        group[i]
            .cmp(&group[j])
            .then(time[i].partial_cmp(&time[j]).unwrap())
            .then(key(cause[i]).cmp(&key(cause[j])))
    });
    let mut counts = vec![0usize; nsub];
    let mut delayed = vec![false; nsub];
    for i in 0..n {
        counts[group[i]] += 1;
        if tstart[i] != 0.0 {
            delayed[group[i]] = true;
        }
    }
    if counts.iter().any(|&c| c == 0) {
        return Err("subject numbers must run from 0 to n-1 without gaps".into());
    }
    let truncated = delayed.iter().any(|&d| d);
    let mut first = vec![0usize; nsub];
    for s in 1..nsub {
        first[s] = first[s - 1] + counts[s - 1];
    }
    let mut n_orders = 0;
    for s in 0..nsub {
        for k in 0..counts[s] {
            if cause[rows[first[s] + k]] == 1 {
                n_orders = n_orders.max(k + 1);
            }
        }
    }

    let mut p = Prepared { nsub, grid: Vec::new(), near_ties: 0, delayed, truncated, orders: Vec::new(), max_nt: 0 };
    for k in 1..=n_orders {
        let mut a = Vec::with_capacity(nsub);
        let mut x = Vec::with_capacity(nsub);
        let mut status = Vec::with_capacity(nsub);
        for s in 0..nsub {
            let r = rows[first[s] + counts[s].min(k) - 1]; // the kth record, or the last one
            let mut st = cause[r];
            if counts[s] < k && st == 1 {
                st = 0; // a last record that is an event: censored there
            }
            a.push(tstart[r]);
            x.push(time[r]);
            status.push(st);
        }
        if !status.iter().any(|&s| s == 1) {
            continue;
        }
        if truncated && (0..nsub).any(|s| a[s] >= x[s]) {
            return Err("Tstop must be greater than Tstart".into());
        }
        let mut times: Vec<f64> = x.iter().chain(a.iter()).copied().collect();
        times.sort_by(|u, v| u.partial_cmp(v).unwrap());
        times.dedup();
        let at = |v: f64| times.partition_point(|&t| t < v) as u32;
        let ix: Vec<u32> = x.iter().map(|&v| at(v)).collect();
        let ia: Vec<u32> = a.iter().map(|&v| at(v)).collect();
        let mut ev_idx: Vec<u32> = (0..nsub).filter(|&s| status[s] == 1).map(|s| ix[s]).collect();
        ev_idx.sort_unstable();
        ev_idx.dedup();
        let ev_time = ev_idx.iter().map(|&u| times[u as usize]).collect();
        p.max_nt = p.max_nt.max(times.len());
        if truncated && p.orders.is_empty() {
            // ages so large that crprep's tie-breaking shift is lost in floating point
            if x.iter().any(|&v| v + PREC == v) || a.iter().any(|&v| v + 2.0 * PREC == v) {
                p.near_ties += 1;
            }
        }
        if truncated {
            // the largest tolerance aeqSurv could use in any resample: its mean is at most the largest time
            let largest = times.iter().fold(0.0f64, |m, t| m.max(t.abs()));
            let tol = TIME_TOLERANCE * largest.max(1.0) + NEAR_MARGIN;
            p.near_ties += times.windows(2).filter(|w| w[1] - w[0] <= tol).count();
        }
        let del: Vec<bool> = a.iter().map(|&v| v != 0.0).collect();
        p.orders.push(Order { nt: times.len(), ia, ix, status, del, ev_idx, ev_time, ev_pos: Vec::new() });
    }

    // The time points of the full-data curve: event times where the order's cumulative incidence rises.
    let ones = vec![1.0; nsub];
    let mut s = Scratch::new(&p);
    let mut grid: Vec<f64> = Vec::new();
    for k in 0..p.orders.len() {
        let m = p.orders[k].ev_idx.len();
        p.orders[k].ev_pos = (0..m as u32).collect();
        s.total = vec![0.0; m + 1];
        s.failed = false;
        order_increments(&p.orders[k], &ones, est, truncated, &mut s);
        if s.failed {
            return Err("the base case's weighted estimator fails here: an order with events has no subject with a non-zero entry time, or a weighted hazard is outside 0 to 1".into());
        }
        grid.extend((0..m).filter(|&j| s.total[j] != 0.0).map(|j| p.orders[k].ev_time[j]));
    }
    if p.orders.is_empty() {
        grid.push(NO_EVENT_TIME);
    } else if !truncated {
        grid.push(0.0);
    }
    grid.sort_by(|u, v| u.partial_cmp(v).unwrap());
    grid.dedup();
    if grid.is_empty() {
        return Err("no estimable event times: the risk set is empty or the weights are not defined".into());
    }
    for od in p.orders.iter_mut() {
        od.ev_pos = od.ev_time.iter().map(|&t| grid.partition_point(|&g| g < t) as u32).collect();
    }
    p.grid = grid;
    Ok(p)
}

/// Adds to s.total, at the order's positions, the rise of its cumulative incidence for subject weights w.
fn order_increments(od: &Order, w: &[f64], est: Estimator, truncated: bool, s: &mut Scratch) {
    let m = od.nt;
    s.wa[..m].fill(0.0);
    s.w0[..m].fill(0.0);
    s.w1[..m].fill(0.0);
    s.w2[..m].fill(0.0);
    for i in 0..w.len() {
        let wi = w[i];
        if wi != 0.0 {
            s.wa[od.ia[i] as usize] += wi;
            let j = od.ix[i] as usize;
            match od.status[i] {
                0 => s.w0[j] += wi,
                1 => s.w1[j] += wi,
                _ => s.w2[j] += wi,
            }
        }
    }
    let mut e = 0;
    let n_ev = od.ev_idx.len();
    let (mut ca, mut cx) = (0.0f64, 0.0f64);
    if est == Estimator::Baseline && truncated {
        let (mut evw, mut dw) = (0.0f64, 0.0f64);
        for i in 0..w.len() {
            if w[i] != 0.0 {
                if od.status[i] == 1 {
                    evw += w[i];
                }
                if od.del[i] {
                    dw += w[i];
                }
            }
        }
        if evw > 0.0 && dw == 0.0 {
            s.failed = true;
            return;
        }
    }
    if est == Estimator::Aj || !truncated {
        let mut surv = 1.0f64;
        for u in 0..m {
            let n = ca - cx;
            if e < n_ev && od.ev_idx[e] as usize == u {
                if s.w1[u] > 0.0 {
                    s.total[od.ev_pos[e] as usize] += surv * (s.w1[u] / n);
                }
                e += 1;
            }
            if n > 0.0 {
                surv *= 1.0 - (s.w1[u] + s.w2[u]) / n;
            }
            ca += s.wa[u];
            cx += s.w0[u] + s.w1[u] + s.w2[u];
        }
        return;
    }
    for u in 0..m {
        s.risk[u] = ca - cx;
        ca += s.wa[u];
        cx += s.w0[u] + s.w1[u] + s.w2[u];
        s.hm[u] = if s.wa[u] > 0.0 { 1.0 - s.wa[u] / (ca - cx) } else { 1.0 };
    }
    let mut acc = 1.0f64;
    for u in (0..m).rev() {
        acc *= s.hm[u];
        s.hm[u] = acc;
    }
    let (mut g, mut c, mut surv, mut before) = (1.0f64, 0.0f64, 1.0f64, 0.0f64);
    for u in 0..m {
        let weight = g * s.hm[u];
        if e < n_ev && od.ev_idx[e] as usize == u {
            if s.w1[u] > 0.0 {
                let h = s.w1[u] / (s.risk[u] + weight * c);
                if !(h >= -HAZARD_TOL && h <= 1.0 + HAZARD_TOL) {
                    s.failed = true; // also catches NaN
                    return;
                }
                surv *= 1.0 - h.clamp(0.0, 1.0);
            }
            let cif = 1.0 - surv;
            s.total[od.ev_pos[e] as usize] += cif - before;
            before = cif;
            e += 1;
        }
        if s.w0[u] > 0.0 {
            g *= 1.0 - s.w0[u] / s.risk[u];
        }
        if s.w2[u] > 0.0 {
            c += if weight > MIN_WEIGHT { s.w2[u] / weight } else { f64::NAN };
        }
    }
}

/// Cumulative burden on p.grid for subject weights w.
pub fn curve(p: &Prepared, w: &[f64], est: Estimator, s: &mut Scratch, out: &mut [f64]) {
    let truncated = p.truncated && (0..p.nsub).any(|i| p.delayed[i] && w[i] != 0.0);
    s.total.fill(0.0);
    s.failed = false;
    for od in &p.orders {
        order_increments(od, w, est, truncated, s);
    }
    if s.failed {
        out.fill(f64::NAN);
        return;
    }
    let mut acc = 0.0;
    for j in 0..p.grid.len() {
        acc += s.total[j];
        out[j] = acc;
    }
}

pub fn point(p: &Prepared, est: Estimator) -> Result<Vec<f64>, String> {
    let mut out = vec![0.0; p.grid.len()];
    curve(p, &vec![1.0; p.nsub], est, &mut Scratch::new(p), &mut out);
    if out.iter().any(|v| !v.is_finite()) {
        return Err("the cumulative burden is not finite (empty risk set or undefined weights)".into());
    }
    Ok(out)
}

/// Replicate curves, one after another (replicate b at b * grid length).
/// weights: None to draw the subjects as R does (set.seed(b + seed_offset); sample(uid, replace = TRUE)),
/// or the number of times each subject is drawn, replicate after replicate.
pub fn replicates(
    p: &Prepared,
    est: Estimator,
    nboot: usize,
    seed_offset: u32,
    weights: Option<&[f64]>,
    threads: usize,
    out: &mut [f64],
) {
    let g = p.grid.len();
    let work = |first: usize, chunk: &mut [f64]| {
        let mut s = Scratch::new(p);
        let mut sampler = RSampler::new();
        let mut w = vec![0.0; p.nsub];
        for (j, row) in chunk.chunks_mut(g).enumerate() {
            let b = first + j;
            match weights {
                Some(all) => curve(p, &all[b * p.nsub..(b + 1) * p.nsub], est, &mut s, row),
                None => {
                    sampler.counts((b as u32 + 1).wrapping_add(seed_offset), &mut w);
                    curve(p, &w, est, &mut s, row);
                }
            }
            if row.iter().any(|v| !v.is_finite()) {
                row.fill(f64::NAN); // a failed replicate fails as a whole
            }
        }
    };
    let threads = threads.clamp(1, nboot.max(1));
    if threads == 1 {
        work(0, out);
        return;
    }
    let per = nboot.div_ceil(threads);
    std::thread::scope(|scope| {
        for (t, chunk) in out.chunks_mut(per * g).enumerate() {
            let work = &work;
            scope.spawn(move || work(t * per, chunk));
        }
    });
}

/// The ceiling(0.025 n)th and ceiling(0.975 n)th smallest of the valid replicates at each time point.
pub fn interval(reps: &[f64], g: usize) -> Result<(Vec<f64>, Vec<f64>, usize), String> {
    let valid: Vec<&[f64]> = reps.chunks(g).filter(|r| r.iter().all(|v| v.is_finite())).collect();
    let nv = valid.len();
    if nv < 2 {
        return Err("Fewer than 2 successful bootstrap replicates".into());
    }
    let lo = ((0.025 * nv as f64).ceil() as usize).max(1) - 1;
    let hi = ((0.975 * nv as f64).ceil() as usize).max(1) - 1;
    let (mut low, mut up) = (vec![0.0; g], vec![0.0; g]);
    let mut col = vec![0.0; nv];
    for j in 0..g {
        for (b, r) in valid.iter().enumerate() {
            col[b] = r[j];
        }
        let cmp = |u: &f64, v: &f64| u.partial_cmp(v).unwrap();
        low[j] = *col.select_nth_unstable_by(lo, cmp).1;
        up[j] = *col.select_nth_unstable_by(hi, cmp).1;
    }
    Ok((low, up, nv))
}
```

## I.17 `rust/src/rrandom.rs`

Rust: R's set.seed() and sample(), reproduced (81 lines).

```rust
//! R's subject resampling: `set.seed(seed); sample.int(n, n, replace = TRUE)`.
//! R 3.6 and later, default generator (Mersenne-Twister) and default sample kind ("Rejection").

const N: usize = 624;
const M: usize = 397;

pub struct RSampler {
    mt: [u32; N],
    mti: usize,
}

impl RSampler {
    pub fn new() -> Self {
        RSampler { mt: [0; N], mti: N }
    }

    /// set.seed(seed)
    pub fn seed(&mut self, seed: u32) {
        let mut s = seed;
        for _ in 0..50 {
            s = s.wrapping_mul(69069).wrapping_add(1);
        }
        s = s.wrapping_mul(69069).wrapping_add(1); // R keeps the position in this first value
        for j in 0..N {
            s = s.wrapping_mul(69069).wrapping_add(1);
            self.mt[j] = s;
        }
        self.mti = N;
    }

    fn next_u32(&mut self) -> u32 {
        if self.mti >= N {
            let mag = |y: u32| if y & 1 == 1 { 0x9908_b0df } else { 0 };
            for k in 0..N - M {
                let y = (self.mt[k] & 0x8000_0000) | (self.mt[k + 1] & 0x7fff_ffff);
                self.mt[k] = self.mt[k + M] ^ (y >> 1) ^ mag(y);
            }
            for k in N - M..N - 1 {
                let y = (self.mt[k] & 0x8000_0000) | (self.mt[k + 1] & 0x7fff_ffff);
                self.mt[k] = self.mt[k + M - N] ^ (y >> 1) ^ mag(y);
            }
            let y = (self.mt[N - 1] & 0x8000_0000) | (self.mt[0] & 0x7fff_ffff);
            self.mt[N - 1] = self.mt[M - 1] ^ (y >> 1) ^ mag(y);
            self.mti = 0;
        }
        let mut y = self.mt[self.mti];
        self.mti += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^ (y >> 18)
    }

    /// One value of sample.int(n, ., replace = TRUE), from 0 to n - 1.
    pub fn index(&mut self, n: u64) -> u64 {
        let bits = if n > 1 { 64 - (n - 1).leading_zeros() } else { 0 };
        let mask = if bits < 64 { (1u64 << bits) - 1 } else { u64::MAX };
        loop {
            let mut v: u64 = 0;
            let mut done = 0;
            while done <= bits {
                v = v.wrapping_mul(65536).wrapping_add((self.next_u32() >> 16) as u64);
                done += 16;
            }
            v &= mask;
            if v < n {
                return v;
            }
        }
    }

    /// How many times each of n subjects is drawn in n draws, after set.seed(seed).
    pub fn counts(&mut self, seed: u32, counts: &mut [f64]) {
        self.seed(seed);
        counts.fill(0.0);
        let n = counts.len() as u64;
        for _ in 0..n {
            counts[self.index(n) as usize] += 1.0;
        }
    }
}
```

## I.18 `rust/src/lib.rs`

Rust: the function R calls (73 lines).

```rust
//! Cumulative burden kernel: a Rust library, a command-line program (main.rs) and one function that R
//! calls through `.C()` (the R + Rust arm, r/cb_hybrid_rust.R).

pub mod kernel;
pub mod rrandom;

use kernel::Estimator;

/// For R's `.C()`: every argument is a pointer to memory that R owns.
///
/// In:  n rows (group numbered from 1 in order of first appearance, time, cause, tstart); nboot and the
///      weights R drew (nsub numbers per replicate, replicate after replicate); estimator 0 = base case,
///      1 = Aalen-Johansen; max_grid, the room in grid and point (reps has max_grid * nboot).
/// Out: ngrid; near, the pairs of distinct times closer than aeqSurv's tolerance; grid and point (ngrid
///      numbers each); reps (ngrid numbers per replicate, replicate after replicate; a failed replicate is
///      all NaN); status 0 = done, 1 = an entry time is not before the exit time, 2 = other invalid input or
///      a result that is not finite, 3 = not enough room.
///
/// # Safety
/// The pointers must be valid for the lengths given above, as they are when R makes the call.
#[no_mangle]
pub unsafe extern "C" fn cb_bootstrap_r(
    n: *const i32,
    group: *const i32,
    time: *const f64,
    cause: *const i32,
    tstart: *const f64,
    nsub: *const i32,
    nboot: *const i32,
    weights: *const f64,
    estimator: *const i32,
    max_grid: *const i32,
    ngrid: *mut i32,
    near: *mut i32,
    grid: *mut f64,
    point: *mut f64,
    reps: *mut f64,
    status: *mut i32,
) {
    let result = std::panic::catch_unwind(|| {
        let (n, nsub, nboot, room) = (*n as usize, *nsub as usize, *nboot as usize, *max_grid as usize);
        let group: Vec<usize> = std::slice::from_raw_parts(group, n).iter().map(|&g| (g - 1) as usize).collect();
        let cause: Vec<u8> = std::slice::from_raw_parts(cause, n).iter().map(|&c| c.clamp(0, 3) as u8).collect();
        let est = if *estimator == 0 { Estimator::Baseline } else { Estimator::Aj };
        let p = match kernel::prepare(
            &group,
            std::slice::from_raw_parts(time, n),
            &cause,
            std::slice::from_raw_parts(tstart, n),
            est,
        ) {
            Ok(p) => p,
            Err(e) => return if e.starts_with("Tstop") { 1 } else { 2 },
        };
        let g = p.grid.len();
        if g > room || p.nsub != nsub {
            return 3;
        }
        *ngrid = g as i32;
        std::slice::from_raw_parts_mut(grid, g).copy_from_slice(&p.grid);
        match kernel::point(&p, est) {
            Ok(v) => std::slice::from_raw_parts_mut(point, g).copy_from_slice(&v),
            Err(_) => return 2,
        }
        *near = p.near_ties as i32;
        if nboot > 0 {
            let w = std::slice::from_raw_parts(weights, nsub * nboot);
            kernel::replicates(&p, est, nboot, 0, Some(w), 1, std::slice::from_raw_parts_mut(reps, g * nboot));
        }
        0
    });
    *status = result.unwrap_or(2);
}
```

## I.19 `rust/src/main.rs`

Rust: the command-line program (159 lines).

```rust
//! Run one or more cumulative burden tasks and write the results and a time log.
//!
//!     cbkernel --list FILE --nboot N [--estimator baseline|aj] [--threads T] [--seed-offset 2016]
//!
//! FILE has one task per line: name <tab> input csv (id,time,cause,tstart) <tab> output prefix.
//! Output per task as r/run_task.R: PREFIX.curve.csv, PREFIX.reps.f64, PREFIX.time.json.

use cbkernel::kernel::{self, Estimator};
use std::collections::HashMap;
use std::fs;
use std::io::Write;
use std::time::Instant;

struct Input {
    group: Vec<usize>,
    time: Vec<f64>,
    cause: Vec<u8>,
    tstart: Vec<f64>,
}

/// One CSV line as fields: commas inside double quotes belong to the field, "" is a quote. Nothing is trimmed.
fn split_csv(line: &str) -> Vec<String> {
    let (mut fields, mut cur, mut quoted) = (Vec::new(), String::new(), false);
    let mut chars = line.trim_end_matches(['\r', '\n']).chars().peekable();
    while let Some(c) = chars.next() {
        match (c, quoted) {
            ('"', true) if chars.peek() == Some(&'"') => {
                cur.push('"');
                chars.next();
            }
            ('"', _) => quoted = !quoted,
            (',', false) => fields.push(std::mem::take(&mut cur)),
            _ => cur.push(c),
        }
    }
    fields.push(cur);
    fields
}

fn read_input(path: &str) -> Result<Input, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let mut d = Input { group: vec![], time: vec![], cause: vec![], tstart: vec![] };
    let mut subjects: HashMap<String, usize> = HashMap::new();
    for (i, line) in text.lines().enumerate().skip(1) {
        if line.trim().is_empty() {
            continue;
        }
        let f = split_csv(line);
        if f.len() != 4 {
            return Err(format!("{path}, line {}: expected 4 fields (id,time,cause,tstart), found {}", i + 1, f.len()));
        }
        let bad = |what: &str| format!("{path}, line {}: {what} is not a number", i + 1);
        let next = subjects.len();
        d.group.push(*subjects.entry(f[0].clone()).or_insert(next));
        d.time.push(f[1].trim().parse().map_err(|_| bad("time"))?);
        d.cause.push(f[2].trim().parse().map_err(|_| bad("cause"))?);
        d.tstart.push(f[3].trim().parse().map_err(|_| bad("tstart"))?);
    }
    Ok(d)
}

/// CPU seconds used by this process so far (all threads).
fn cpu_seconds() -> f64 {
    extern "C" {
        fn clock() -> std::os::raw::c_long;
    }
    unsafe { clock() as f64 / 1e6 }
}

fn run() -> Result<(), String> {
    let start = Instant::now();
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut opt: HashMap<&str, &str> = HashMap::new();
    for pair in args.chunks(2) {
        if pair.len() != 2 || !pair[0].starts_with("--") {
            return Err("usage: cbkernel --list FILE --nboot N [--estimator baseline|aj] [--threads T]".into());
        }
        opt.insert(&pair[0][2..], &pair[1]);
    }
    let number = |key: &str, default: usize| -> Result<usize, String> {
        opt.get(key).map_or(Ok(default), |v| v.parse().map_err(|_| format!("--{key} must be a number")))
    };
    let nboot = number("nboot", 1000)?;
    let threads = number("threads", 1)?;
    let seed_offset = number("seed-offset", 2016)? as u32;
    let est_name = *opt.get("estimator").unwrap_or(&"baseline");
    let est = match est_name {
        "baseline" => Estimator::Baseline,
        "aj" => Estimator::Aj,
        _ => return Err("--estimator must be baseline or aj".into()),
    };
    let list = fs::read_to_string(opt.get("list").ok_or("--list is required")?).map_err(|e| e.to_string())?;
    let load = start.elapsed().as_secs_f64();

    for (j, line) in list.lines().filter(|l| !l.trim().is_empty()).enumerate() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() != 3 {
            return Err("each line of the list: name <tab> input <tab> output prefix".into());
        }
        let (task, source, prefix) = (f[0], f[1], f[2]);
        let cpu0 = cpu_seconds();
        let t = Instant::now();
        let d = read_input(source)?;
        let t_read = t.elapsed().as_secs_f64();

        let t = Instant::now();
        let p = kernel::prepare(&d.group, &d.time, &d.cause, &d.tstart, est)?;
        let point = kernel::point(&p, est)?;
        if p.near_ties > 0 {
            eprintln!("cbkernel: {task}: {} warnings about times (pairs of distinct times close enough for survival::aeqSurv to treat them as equal in some bootstrap resample, or ages so large that crprep's tie-breaking shift is lost): the R base case may then differ from this program", p.near_ties);
        }
        let t_point = t.elapsed().as_secs_f64();
        let g = p.grid.len();
        let t = Instant::now();
        let mut reps = vec![0.0f64; g * nboot];
        kernel::replicates(&p, est, nboot, seed_offset, None, threads, &mut reps);
        let t_boot = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let (low, up, n_success) = kernel::interval(&reps, g)?;
        let t_interval = t.elapsed().as_secs_f64();

        let t = Instant::now();
        let mut csv = String::from("time,SumCIs,low,up\n");
        for i in 0..g {
            csv.push_str(&format!("{:?},{:?},{:?},{:?}\n", p.grid[i], point[i], low[i], up[i]));
        }
        fs::write(format!("{prefix}.curve.csv"), csv).map_err(|e| e.to_string())?;
        let mut bytes = Vec::with_capacity(reps.len() * 8);
        for v in &reps {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        fs::File::create(format!("{prefix}.reps.f64"))
            .and_then(|mut file| file.write_all(&bytes))
            .map_err(|e| e.to_string())?;
        let t_write = t.elapsed().as_secs_f64();
        let all = t_point + t_boot + t_interval;
        let task_json = task.replace('\\', "\\\\").replace('"', "\\\"");
        let log = format!(
            "{{\"arm\": \"rust\", \"task\": \"{task_json}\", \"estimator\": \"{est_name}\", \"nboot\": {nboot}, \
             \"threads\": {threads}, \"subjects\": {}, \"rows\": {}, \"grid\": {g}, \"n_success\": {n_success}, \"near_ties\": {}, \
             \"load\": {}, \"read\": {t_read}, \"stages\": {{\"point\": {t_point}, \"bootstrap\": {t_boot}, \
             \"interval\": {t_interval}, \"all\": {all}}}, \"write\": {t_write}, \"cpu\": {}}}\n",
            p.nsub,
            d.group.len(),
            p.near_ties,
            if j == 0 { load } else { 0.0 },
            cpu_seconds() - cpu0
        );
        fs::write(format!("{prefix}.time.json"), log).map_err(|e| e.to_string())?;
    }
    Ok(())
}

fn main() {
    if let Err(e) = run() {
        eprintln!("cbkernel: {e}");
        std::process::exit(1);
    }
}
```

## I.20 `bench/arms.py`

Benchmark: the arms and their commands (22 lines).

```python
"""The arms that are compared, and the command that runs each one."""
import os

ARMS = {
    "r_baseline": ("R base case: MCCfunctions_Revised.R, unchanged", ["Rscript", "{root}/r/run_task.R", "--arm", "baseline"]),
    "r_survfit": ("R base case with its reference engine (km_engine = \"survfit\")", ["Rscript", "{root}/r/run_task.R", "--arm", "survfit"]),
    "r_direct": ("R, direct formula", ["Rscript", "{root}/r/run_task.R", "--arm", "direct"]),
    "r_python": ("R + Python hybrid", ["Rscript", "{root}/r/run_task.R", "--arm", "python"]),
    "r_rust": ("R + Rust hybrid", ["Rscript", "{root}/r/run_task.R", "--arm", "rust"]),
    "python_numpy": ("Python (NumPy)", ["python", "{root}/python/run_task.py", "--kernel", "numpy"]),
    "python_numba": ("Python (Numba, compiled)", ["python", "{root}/python/run_task.py", "--kernel", "numba"]),
    "rust": ("Rust", ["{rust}"]),
}
BASE = "r_baseline"


def command(arm, root, list_file, nboot, estimator, cores=1):
    cmd = [c.format(root=root, rust=os.environ.get("CB_RUST_BIN", "cbkernel")) for c in ARMS[arm][1]]
    cmd += ["--list", str(list_file), "--nboot", str(nboot), "--estimator", estimator]
    if arm == "rust" and cores > 1:
        cmd += ["--threads", str(cores)]
    return cmd
```

## I.21 `bench/make_jobs.py`

Benchmark: writes an LSF array job for an arm and a set of tasks (84 lines).

```python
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
```

## I.22 `bench/run_job.py`

Benchmark: runs one array job (30 lines).

```python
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
```

## I.23 `bench/mock_hpc.py`

Benchmark: the stand-in LSF scheduler (132 lines).

```python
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
```

## I.24 `bench/compare.py`

Benchmark: compares a run with a reference run (204 lines).

```python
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
```

## I.25 `tests/test_compare.py`

Tests of the comparison tool: it must fail bad runs (170 lines).

```python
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
```

## I.26 `tests/test_robustness.py`

Runs every arm on inputs that break assumptions (131 lines).

```python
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
```

## I.27 `bench/report.py`

Benchmark: builds the two reports and the time logs (515 lines).

```python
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
```

## I.28 `bench/run_benchmarks.sh`

Benchmark: every step, in order (49 lines).

```bash
#!/bin/bash
# The whole benchmark, step by step, through the mock scheduler.
#
#   bash bench/run_benchmarks.sh STEP [STEP ...]
#
#   edge     the edge cases, every arm, 200 replicates
#   check    compare every fast arm with the base case on the edge cases; stops if one differs by more
#            than 1e-9 (relative). Run after edge: a quick test after any change to the code
#   base     the R base case on dummy, sjlife and hl, 1,000 replicates, one task per job   (about 45 minutes)
#   fast     the six fast arms on the same tasks, one task per job
#   packed   the six fast arms, all tasks in one job on one core
#   aj       the Rust arm with estimator = "aj"
#   scale    the R base case and the R direct arm on the first 16 hl tasks, with 1, 2, 4 and 8 slots
#   solo     every arm on dummy, 16 sjlife and 16 hl tasks, 100 replicates, one job at a time with nothing
#            else running: the comparison without jobs slowing each other
#   threads  the Rust arm on the dummy data with 10,000 replicates, 1, 2, 4 and 8 cores in one job
#   engine   the base case's two engines (fast and survfit) on dummy and sjlife, 100 replicates
#   report   build the reports
#
# SLOTS (default 4) is the number of jobs the mock scheduler runs at a time in base, fast, aj and edge.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
SLOTS="${SLOTS:-4}"
FAST="r_direct r_python r_rust python_numpy python_numba rust"

submit() {            # submit RUN SLOTS make_jobs-arguments...
  local run="$1" slots="$2"; shift 2
  python "$CB_ROOT/bench/make_jobs.py" "$run" "$@"
  (cd "$CB_RUNS/$run" && python "$CB_ROOT/bench/mock_hpc.py" bsub jobs.lsf --slots "$slots")
}

for step in "$@"; do
  case "$step" in
    edge)    for arm in r_baseline $FAST; do submit "edge_$arm" "$SLOTS" --arm "$arm" --workload edge --nboot 200; done ;;
    check)   for arm in $FAST; do python "$CB_ROOT/bench/compare.py" "edge_$arm" edge_r_baseline --fail-above 1e-9; done ;;
    base)    submit full_r_baseline "$SLOTS" --arm r_baseline --workload dummy sjlife hl --nboot 1000 ;;
    fast)    for arm in $FAST; do submit "full_$arm" "$SLOTS" --arm "$arm" --workload dummy sjlife hl --nboot 1000; done ;;
    packed)  for arm in $FAST; do submit "packed_$arm" 1 --arm "$arm" --workload dummy sjlife hl --nboot 1000 --tasks-per-job 100000; done ;;
    aj)      submit aj_rust "$SLOTS" --arm rust --workload dummy sjlife hl --nboot 1000 --estimator aj ;;
    scale)   for arm in r_baseline r_direct; do for s in 1 2 4 8; do
               submit "scale_${arm}_s$s" "$s" --arm "$arm" --workload hl --first-tasks 16 --nboot 1000; done; done ;;
    solo)    for arm in r_baseline $FAST; do
               submit "solo_$arm" 1 --arm "$arm" --workload dummy sjlife hl --first-tasks 16 --nboot 100; done ;;
    threads) for c in 1 2 4 8; do submit "threads_rust_c$c" 8 --arm rust --workload dummy --nboot 10000 --cores "$c"; done ;;
    engine)  for arm in r_baseline r_survfit; do submit "engine_$arm" "$SLOTS" --arm "$arm" --workload dummy sjlife --nboot 100; done ;;
    report)  python "$CB_ROOT/bench/report.py" ;;
    *)       echo "unknown step: $step" >&2; exit 2 ;;
  esac
done
```

## I.29 `bench/env.sh`

Environment variables (18 lines).

```bash
# Source this file before running anything:  source bench/env.sh
# Tools (R, Python, Rust) and everything large or machine-specific live outside the synced project folder.
export CB_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# the tools live in ../local next to project/ on a cluster, in ~/cb-optimization-local on a laptop
if [ -z "${CB_LOCAL:-}" ]; then
  if [ -d "$CB_ROOT/../local/env" ]; then CB_LOCAL="$(cd "$CB_ROOT/.." && pwd)/local"; else CB_LOCAL="$HOME/cb-optimization-local"; fi
fi
export CB_LOCAL
export CB_RUNS="${CB_RUNS:-$CB_LOCAL/runs}"
export PATH="$CB_LOCAL/env/bin:$PATH"
export CARGO_TARGET_DIR="$CB_LOCAL/rust-target"
export PYTHONPYCACHEPREFIX="$CB_LOCAL/pycache"
export NUMBA_CACHE_DIR="$CB_LOCAL/numba-cache"
export PYTHONPATH="$CB_ROOT/python${PYTHONPATH:+:$PYTHONPATH}"
export RETICULATE_PYTHON="$CB_LOCAL/env/bin/python"
case "$(uname)" in Darwin) CB_LIB_EXT=dylib ;; *) CB_LIB_EXT=so ;; esac
export CB_RUST_LIB="$CARGO_TARGET_DIR/release/libcbkernel.$CB_LIB_EXT"
export CB_RUST_BIN="$CARGO_TARGET_DIR/release/cbkernel"
```

## I.30 `bench/hpc/setup.lsf`

Cluster: builds the tools on a compute node (33 lines).

```bash
#!/bin/bash
# Build the tools (R, Python, Rust) on a compute node of an LSF cluster, then the Rust kernel.
# Submit from the folder that holds project/ (the project's parent), in the window logged in to the cluster:
#
#     cd /path/to/cb-optimization && bsub < project/bench/hpc/setup.lsf
#
# Everything is written under ./local, next to project/. Nothing is installed system-wide.
# The environment is built on a compute node, not the login node: the two can run different system versions.
#BSUB -J cb-setup
#BSUB -n 4
#BSUB -R "span[hosts=1] rusage[mem=8000]"
#BSUB -W 0:30
#BSUB -q short
#BSUB -o logs/setup_%J.out
#BSUB -e logs/setup_%J.err
set -euo pipefail
BASE="${LS_SUBCWD:-$PWD}"
cd "$BASE"
export CB_LOCAL="$BASE/local"
mkdir -p "$CB_LOCAL/src" "$CB_LOCAL/bin"
echo "node: $(hostname); $(grep PRETTY_NAME /etc/os-release); cores: $(nproc); memory: $(free -g | awk '/Mem:/ {print $2}') GB"
date

if [ ! -x "$CB_LOCAL/bin/micromamba" ]; then
  curl -sSL -o "$CB_LOCAL/src/micromamba.tar.bz2" https://conda.anaconda.org/conda-forge/linux-64/micromamba-2.0.5-0.tar.bz2
  tar -xjf "$CB_LOCAL/src/micromamba.tar.bz2" -C "$CB_LOCAL" bin/micromamba
fi
export MICROMAMBA="$CB_LOCAL/bin/micromamba"
"$MICROMAMBA" --version

bash "$BASE/project/bench/setup_env.sh"
date
echo "setup done"
```

## I.31 `bench/hpc/submit.sh`

Cluster: prepares a run and submits it to LSF (14 lines).

```bash
#!/bin/bash
# Prepare a run and submit it to LSF, on the cluster (not the mock scheduler):
#
#     bash bench/hpc/submit.sh RUN make_jobs.py-arguments...
#
# For example:  bash bench/hpc/submit.sh edge_rust --arm rust --workload edge --nboot 200
# The queue is $CB_QUEUE (default short, which has a 30-minute limit; use standard for long runs).
# The job's folder is $CB_RUNS/RUN (default: local/runs/RUN, under the folder that holds project/).
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../env.sh"
RUN="$1"; shift
python "$CB_ROOT/bench/make_jobs.py" "$RUN" --queue "${CB_QUEUE:-short}" "$@"
cd "$CB_RUNS/$RUN"
bsub < jobs.lsf
```

## I.32 `bench/hpc/tests.lsf`

Cluster: runs the tests on a compute node (20 lines).

```bash
#!/bin/bash
# Run the tests of the comparison tool and of the robustness inputs on a compute node. Submit from the folder
# that holds project/:   cd /path/to/cb-optimization && bsub < project/bench/hpc/tests.lsf
#BSUB -J cb-tests
#BSUB -n 4
#BSUB -R "span[hosts=1] rusage[mem=8000]"
#BSUB -W 0:30
#BSUB -q short
#BSUB -o logs/tests_%J.out
#BSUB -e logs/tests_%J.err
set -uo pipefail
BASE="${LS_SUBCWD:-$PWD}"
cd "$BASE/project"
source bench/env.sh
echo "node: $(hostname); $(grep PRETTY_NAME /etc/os-release)"
python tests/test_compare.py
echo "test_compare exit: $?"
python data/build_test_data.py --only robust
python tests/test_robustness.py --write "$CB_LOCAL/robustness-table-cluster.md"
echo "test_robustness exit: $?"
```

## I.33 `bench/hpc/collect_acct.py`

Cluster: LSF job summaries into acct.csv (77 lines).

```python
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
```

## I.34 `bench/make_repo.sh`

Makes a clean copy of the code for a Git repository (30 lines).

```bash
#!/bin/bash
# Make a clean copy of the code for a Git repository, outside the synced project folder.
#
#   bash bench/make_repo.sh [DESTINATION]          default ~/cb-optimization-repo
#
# Copies the code, the documents, the reports and the time logs (including .gitignore). Leaves out the test tasks (data/workloads: deidentified
# patient-level ages) and every raw run output. Then initializes a Git repository with one commit.
set -euo pipefail
SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DEST="${1:-$HOME/cb-optimization-repo}"
[ -e "$DEST/.git" ] && { echo "$DEST is already a repository; remove it or choose another folder" >&2; exit 1; }
mkdir -p "$DEST"
rsync -a --delete \
  --exclude 'data/workloads/' --exclude '__pycache__/' --exclude '.DS_Store' --exclude 'target/' \
  --exclude '*.f64' --exclude '*.pyc' --exclude '*.html' \
  "$SRC/" "$DEST/"
cd "$DEST"
git init -q -b main
git add -A
if [ -n "$(git config user.name || true)" ] && [ -n "$(git config user.email || true)" ]; then
  git commit -q -m "Cumulative burden: faster computation (first round)

Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
  echo "Committed."
else
  echo "Files are staged but not committed: set your name and email first, then commit:"
  echo "  git -C \"$DEST\" config user.name \"Your Name\" && git -C \"$DEST\" config user.email you@example.org"
  echo "  git -C \"$DEST\" commit -m \"Cumulative burden: faster computation (first round)\""
fi
echo "Repository ready in $DEST: $(git ls-files | wc -l) files tracked or staged. Test tasks tracked: $(git ls-files data/workloads | tr '\n' ' ')"
```

## I.35 `bench/build_documents.py`

Builds the appendix, the code file and the Word and PDF versions (209 lines).

~~~~python
#!/usr/bin/env python3
"""Build the appendix and the Word and PDF versions of both reports.

    python bench/build_documents.py

Reads   results/efficiency-report.md, results/reproducibility-report.md, docs/verification/*.md (if any),
        docs/CB-optimization-summary.md, docs/known-limits.md and docs/findings-detail.md (written by hand),
        the source files listed in SOURCES.
Writes  docs/CB-optimization-appendix.md   the appendix: method, data, all tables, limits, the full source code
        docs/CB-optimization-code.txt      every source file in one plain-text file, with a header per file
        docs/*.docx, docs/*.pdf            Word and PDF versions of the summary and the appendix

The code listings are read from the files each time, so the appendix cannot differ from the code.
Needs pandoc (bench/setup_env.sh installs it) and, for the PDF, Google Chrome.
"""
import datetime
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"          # generated reports (input)
DOCS = ROOT / "docs"                # hand-written and built documents

SOURCES = [
    ("r/MCCfunctions_Revised.R", "R", "The base case, as supplied (unchanged)"),
    ("r/cb_common.R", "R", "Shared by the three R arms: subjects, R's draws, result tables"),
    ("r/cb_direct.R", "R", "R arm: the direct formula in plain R"),
    ("r/cb_hybrid_rust.R", "R", "R + Rust arm: R interface, arithmetic in Rust"),
    ("r/cb_hybrid_python.R", "R", "R + Python arm: R interface, arithmetic in Python"),
    ("r/run_task.R", "R", "Runs any R arm on a list of tasks and writes results and a time log"),
    ("checks/check_aj.R", "R", "Checks estimator 'aj' against survival::survfit"),
    ("checks/check_tie_rule.R", "R", "Shows the tie-rule difference on one data set"),
    ("python/cbkernel/core.py", "python", "Python: the estimator (NumPy)"),
    ("python/cbkernel/numba_kernel.py", "python", "Python: the compiled bootstrap loop (Numba)"),
    ("python/cbkernel/rrandom.py", "python", "Python: R's set.seed() and sample(), reproduced"),
    ("python/cbkernel/api.py", "python", "Python: one call for a whole analysis"),
    ("python/run_task.py", "python", "Python: runs a list of tasks and writes results and a time log"),
    ("checks/check_estimators.py", "python", "Check: the sum of cumulative incidences against the paper's equation 3"),
    ("rust/Cargo.toml", "toml", "Rust: package file"),
    ("rust/src/kernel.rs", "rust", "Rust: the estimator and the bootstrap"),
    ("rust/src/rrandom.rs", "rust", "Rust: R's set.seed() and sample(), reproduced"),
    ("rust/src/lib.rs", "rust", "Rust: the function R calls"),
    ("rust/src/main.rs", "rust", "Rust: the command-line program"),
    ("bench/arms.py", "python", "Benchmark: the arms and their commands"),
    ("bench/make_jobs.py", "python", "Benchmark: writes an LSF array job for an arm and a set of tasks"),
    ("bench/run_job.py", "python", "Benchmark: runs one array job"),
    ("bench/mock_hpc.py", "python", "Benchmark: the stand-in LSF scheduler"),
    ("bench/compare.py", "python", "Benchmark: compares a run with a reference run"),
    ("tests/test_compare.py", "python", "Tests of the comparison tool: it must fail bad runs"),
    ("tests/test_robustness.py", "python", "Runs every arm on inputs that break assumptions"),
    ("bench/report.py", "python", "Benchmark: builds the two reports and the time logs"),
    ("bench/run_benchmarks.sh", "bash", "Benchmark: every step, in order"),
    ("bench/env.sh", "bash", "Environment variables"),
    ("bench/hpc/setup.lsf", "bash", "Cluster: builds the tools on a compute node"),
    ("bench/hpc/submit.sh", "bash", "Cluster: prepares a run and submits it to LSF"),
    ("bench/hpc/tests.lsf", "bash", "Cluster: runs the tests on a compute node"),
    ("bench/hpc/collect_acct.py", "python", "Cluster: LSF job summaries into acct.csv"),
    ("bench/make_repo.sh", "bash", "Makes a clean copy of the code for a Git repository"),
    ("bench/build_documents.py", "python", "Builds the appendix, the code file and the Word and PDF versions"),
    ("bench/setup_env.sh", "bash", "Installs R, Python and Rust locally and builds the Rust kernel"),
    ("data/build_test_data.py", "python", "Builds the test tasks from the dummy data and the cohort files"),
]


def read(path):
    p = (RESULTS if path.endswith("-report.md") else DOCS) / path
    return p.read_text() if p.exists() else ""


def demote(text, by=1):
    """Move every Markdown heading down by `by` levels (outside code blocks)."""
    out, fenced = [], False
    for line in text.splitlines():
        if line.startswith("```"):
            fenced = not fenced
        if not fenced and line.startswith("#"):
            line = "#" * by + line
        out.append(line)
    return "\n".join(out)


def method_text():
    src = (ROOT / "python/cbkernel/core.py").read_text()
    doc = re.match(r'"""(.*?)"""', src, re.S).group(1).strip()
    return doc


def build_appendix():
    today = datetime.date.today().isoformat()
    order = ["sol-verification.md", "sol-reverification.md", "sol-reverification-2.md", "builder-response.md"]
    files = [DOCS / "verification" / n for n in order if (DOCS / "verification" / n).exists()]
    verification = "\n\n".join(demote(p.read_text(), 1) for p in files)
    lines = [
        "---", 'title: "Cumulative burden: faster computation. Appendix"',
        f'date: "{today}"', "---", "",
        "This appendix supports the summary report. Part A states the method and the estimators. Part B describes "
        "the test data. Part C is the computational efficiency report and part D the reproducibility report, "
        "both as generated from the run logs on the laptop. Part E is the same two reports for the run on the "
        "St. Jude cluster. Part F is the independent verification. Part G lists the limits. Part H explains the "
        "findings in detail (what was moved out of the summary report). Part I is the complete source code. The same code is in one plain-text file, `CB-optimization-code.txt`.",
        "", "# A. Method", "", "## A.1 The estimators", "", "```text", method_text(), "```", "",
        "## A.2 The arms", "",
        "| Arm | What it is | Code |", "|---|---|---|",
        "| `r_baseline` | The R code as supplied, unchanged | `r/MCCfunctions_Revised.R` |",
        "| `r_direct` | Direct formula in plain R | `r/cb_direct.R`, `r/cb_common.R` |",
        "| `r_python` | R interface and R's random numbers; arithmetic in Python | `r/cb_hybrid_python.R`, `python/cbkernel/` |",
        "| `r_rust` | R interface and R's random numbers; arithmetic in Rust | `r/cb_hybrid_rust.R`, `rust/` |",
        "| `python_numpy`, `python_numba` | Python from scratch | `python/cbkernel/`, `python/run_task.py` |",
        "| `rust` | Rust from scratch (standard library only) | `rust/src/` |", "",
        "# B. Test data", "",
        "The test tasks are written by `data/build_test_data.py`, whose header states the rules. Subject "
        "identifiers are replaced by 1, 2, 3, ... in the task files. The task files are not part of the appendix "
        "or the code repository: they contain deidentified patient-level ages and stay on the computers they were "
        "made on.", "",
        "| Workload | Source | Tasks | Subjects per task |", "|---|---|---|---|",
        "| `dummy` | The dummy data supplied with the R code | 1 | 4,311 |",
        "| `edge` | Nine small made-up data sets: ties, no delayed entry, no events, one event, text ids | 9 | 8 to 400 |",
        "| `hl` | Hodgkin lymphoma survivors of the 2016 paper: 21 cardiovascular conditions, grades 1-5 and 3-5, "
        "ten imputations | 350 | 670 |",
        "| `sjlife` | SJLIFE survivors of the 2017 paper: 21 conditions, imputation 1 | 21 | 5,522 |", "",
        "# C. Computational efficiency report", "", demote(read("efficiency-report.md"), 1), "",
        "# D. Reproducibility report", "", demote(read("reproducibility-report.md"), 1), "",
    ]
    hpc = [RESULTS / "hpc" / n for n in ("efficiency-report-hpc.md", "reproducibility-report-hpc.md")]
    if all(f.exists() for f in hpc):
        lines += ["# E. Run on the St. Jude cluster", "",
                  "The same tasks, run as LSF jobs on the cluster (queue `short`, compute nodes with RHEL 8). The reports "
                  "are those of parts C and D, built from the cluster's run logs by the same code. The \"Computer\" line "
                  "names the node that built the report, not the nodes that ran the jobs. \"Time on the clock\" includes "
                  "the time jobs waited in the queue.", "",
                  demote(hpc[0].read_text(), 1), "", demote(hpc[1].read_text(), 1), ""]
    if verification:
        lines += ["# F. Independent verification", "", verification, ""]
    else:
        lines += ["# F. Independent verification", "", "Not yet run.", ""]
    lines += ["# G. Limits", "",
              "- Part C was timed on one laptop (Apple M3, 16 GB) and part E on the St. Jude cluster's `short` queue; the `standard` queue and full-size analyses were not tried.",
              "- The Hodgkin lymphoma and SJLIFE tasks were assembled from the cohort files by the rules in "
              "`data/build_test_data.py`; they are not the published analysis files.",
              "- `grid = \"union\"` and `type = \"MCC\"` of the R code are not implemented in the fast arms.",
              "- The estimate for an analysis the size of the 2017 paper is an extrapolation.",
              "- The R base case was timed with the file as supplied, with mstate 0.3.3 (the file's comments name 0.3.7).",
              "", demote(read("known-limits.md"), 1), "",
              "# H. Findings in detail", "", read("findings-detail.md"), "", "# I. Source code", "",
              "Every file is listed in full. The files are in the project folder under the paths shown.", ""]
    for path, lang, what in SOURCES:
        text = (ROOT / path).read_text()
        fence = "~~~~" if "```" in text else "```"
        lines += [f"## I.{SOURCES.index((path, lang, what)) + 1} `{path}`", "", what + f" ({len(text.splitlines())} lines).", "",
                  f"{fence}{lang}", text.rstrip("\n"), fence, ""]
    (DOCS / "CB-optimization-appendix.md").write_text("\n".join(lines))


def build_code_text():
    parts = [f"Cumulative burden: faster computation. All source code, {datetime.date.today().isoformat()}.\n"
             "One section per file; the line '===== FILE: path =====' starts each.\n"]
    for path, _, what in SOURCES:
        parts.append(f"\n===== FILE: {path} =====\n# {what}\n\n" + (ROOT / path).read_text().rstrip("\n") + "\n")
    (DOCS / "CB-optimization-code.txt").write_text("".join(parts))


CSS = """
body { font-family: -apple-system, Helvetica, Arial, sans-serif; max-width: 960px; margin: 2em auto; line-height: 1.45; font-size: 14px; }
table { border-collapse: collapse; margin: 1em 0; font-size: 12.5px; }
th, td { border: 1px solid #bbb; padding: 4px 8px; vertical-align: top; }
th { background: #eee; }
pre { background: #f5f5f5; padding: 8px; overflow-x: auto; font-size: 11px; page-break-inside: auto; }
code { font-size: 90%; }
h1 { border-bottom: 2px solid #333; padding-bottom: 4px; }
"""


def convert(md, toc):
    pandoc = shutil.which("pandoc")
    if not pandoc:
        print("pandoc not found: the Word and PDF versions were not made", file=sys.stderr)
        return
    base = md.with_suffix("")
    subprocess.run([pandoc, str(md), "-o", str(base.with_suffix(".docx"))] + (["--toc", "--toc-depth=2"] if toc else []),
                   check=True)
    css = DOCS / ".style.css"
    css.write_text(CSS)
    html = base.with_suffix(".html")
    subprocess.run([pandoc, str(md), "-s", "-c", str(css), "--embed-resources",
                    "--standalone", "-o", str(html)] + (["--toc", "--toc-depth=2"] if toc else []), check=True)
    chrome = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
    if Path(chrome).exists():
        subprocess.run([chrome, "--headless=new", "--disable-gpu", "--no-pdf-header-footer",
                        f"--print-to-pdf={base.with_suffix('.pdf')}", html.as_uri()],
                       check=True, capture_output=True, timeout=300)
    html.unlink()
    css.unlink()


def main():
    build_appendix()
    build_code_text()
    for name, toc in (("CB-optimization-summary.md", False), ("CB-optimization-appendix.md", True)):
        md = DOCS / name
        if md.exists():
            convert(md, toc)
    print("documents written to", DOCS)


if __name__ == "__main__":
    main()
~~~~

## I.36 `bench/setup_env.sh`

Installs R, Python and Rust locally and builds the Rust kernel (32 lines).

```bash
#!/bin/bash
# Create the tools this project needs: R 4.5.3 (survival, cmprsk, mstate, reshape, reticulate, jsonlite),
# Python 3.12 (NumPy, Numba, pandas) and Rust, then build the Rust kernel.
#
#   bash bench/setup_env.sh
#
# Everything goes into $CB_LOCAL (default ~/cb-optimization-local), outside the synced project folder.
# Nothing is installed system-wide and no password is asked. Needs micromamba
# (https://mamba.readthedocs.io); give its path in MICROMAMBA if it is not on the PATH.
set -euo pipefail
CB_LOCAL="${CB_LOCAL:-$HOME/cb-optimization-local}"
MICROMAMBA="${MICROMAMBA:-micromamba}"
export MAMBA_ROOT_PREFIX="$CB_LOCAL/mamba"
mkdir -p "$CB_LOCAL/src"

if [ ! -x "$CB_LOCAL/env/bin/R" ]; then
"$MICROMAMBA" create -y -p "$CB_LOCAL/env" -c conda-forge --override-channels \
  r-base=4.5.3 r-survival r-cmprsk r-reshape r-data.table r-rcolorbrewer r-lattice r-viridislite r-rlang \
  r-reticulate r-jsonlite c-compiler cxx-compiler python=3.12 numpy numba pandas rust
fi

# the compilers of the environment must be on the PATH when R compiles a package
export PATH="$CB_LOCAL/env/bin:$PATH"

# mstate is not on conda-forge. Its source file is downloaded with curl and installed from the file, because
# R inside the environment could not verify CRAN's certificate on the hospital network.
curl -sS -o "$CB_LOCAL/src/mstate_0.3.3.tar.gz" https://cloud.r-project.org/src/contrib/mstate_0.3.3.tar.gz
"$CB_LOCAL/env/bin/R" CMD INSTALL "$CB_LOCAL/src/mstate_0.3.3.tar.gz"

source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
(cd "$CB_ROOT/rust" && cargo build --release)
echo "Ready. Next: source bench/env.sh"
```

## I.37 `data/build_test_data.py`

Builds the test tasks from the dummy data and the cohort files (290 lines).

```python
#!/usr/bin/env python3
"""Build the test workloads: one small CSV per task (id, time, cause, tstart), in the shape MCC() takes.

    python data/build_test_data.py [--dummy PATH] [--hl FOLDER] [--sjlife FOLDER]

Workloads (written to data/workloads/NAME/, with tasks.csv listing the tasks):

  dummy    the dummy data set supplied with the R code (test_data.csv), unchanged apart from column names
  edge     small made-up data sets that exercise ties, no delayed entry, no events, text ids
  robust   35 small inputs that break assumptions (near-tied times, a single subject, odd ids, negative times)
  hl       Hodgkin lymphoma survivors (the 2016 paper's cohort files): 670 survivors, each cardiovascular
           condition, grades 1-5 and 3-5, ten imputations
  sjlife   SJLIFE survivors (the 2017 paper's cohort file): 5,522 survivors, 21 conditions, imputation 1

hl and sjlife are assembled here from the source files by the rules below. They are realistic inputs for
timing and for comparing implementations. They are not the papers' analysis files, and nothing here
reproduces the papers' imputation.

Rules used for hl and sjlife
  time scale   age in years
  entry        age 18 or age at diagnosis + 10 years, whichever is later
  exit         age at last contact; cause 2 if dead, otherwise 0
  events       cause 1 at the age of onset; an event before entry is placed at entry; one after exit is dropped
  hl imputed   a survivor without a campus visit takes the event ages of the donor named in finalaN.sas7bdat
  ids          replaced by 1..N in the order of the cohort file
"""
import argparse
import csv
import shutil
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "workloads"
BOX = ROOT.parents[2]
DEC = 10                                    # decimals kept in ages: every reader then parses the same number


def EXACT(v):
    return repr(float(v))


# Small inputs that break assumptions. Each is checked by tests/test_robustness.py.
ROBUSTNESS_CASES = {
    'close_entry': ('an entry 1e-8 before an exit (near tie)',
        'id,time,cause,tstart\nearly,5,1,1\nnear,6,1,4.99999999\nlate,8,0,1\ndead,3,2,1\n'),
    'entry_censor': ('a censoring exactly at entry',
        'id,time,cause,tstart\na,2,0,2\nb,3,1,2\nc,4,2,2\nd,5,0,2\n'),
    'entry_event': ('an event exactly at entry',
        'id,time,cause,tstart\nb,1,1,1\na,4,1,1\nc,3,2,1\nd,5,0,1\n'),
    'entry_exit_cross': ('a subject whose entry is at the same time as the exit of other subjects',
        'id,time,cause,tstart\nprior,3,2,1\ncensor,5,0,1\ntied,5,1,1\nentry,7,1,5\nrisk,8,0,1\n'),
    'gaps_and_death': ('disjoint risk intervals',
        'id,time,cause,tstart\ndead,2,2,1\nlate,5,1,4\ncensor,6,0,4\nentry2,7,1,4\n'),
    'grid_collisions': ('event times that collapse onto one grid point',
        'id,time,cause,tstart\na,2,1,1\nb,4,1,3\nc,5,1,3\nb,6,1,3\nc,8,1,3\n'),
    'infinite_time': ('an infinite time',
        'id,time,cause,tstart\na,Inf,1,0\nb,4,1,0\nc,6,0,0\n'),
    'missing_time': ('a missing time',
        'id,time,cause,tstart\na,NaN,1,1\nb,4,1,1\nc,6,0,1\n'),
    'nodelay_negatives': ('negative times without delayed entry',
        'id,time,cause,tstart\na,-4,1,0\nb,-2,2,0\nc,3,1,0\nd,8,0,0\n'),
    'numeric_like_interleaved': ('ids that look like numbers, rows interleaved',
        'id,time,cause,tstart\n90,2,1,1\n2,6,1,2\n090,3,2,1\n2,7,0,2\n90,4,1,1\n0002,5,0,1\n'),
    'post_death_event': ("an event recorded after the subject's death",
        'id,time,cause,tstart\ndead,3,2,1\nlive,7,1,1\ndead,5,1,1\nlate,5,0,1\nother,4,1,1\n'),
    'pre_entry': ('records before entry',
        'id,time,cause,tstart\ninvalid,1,1,3\ninvalid,2,0,3\nother,5,1,1\nlater,8,0,1\n'),
    'quoted_id': ('a quoted id containing a comma',
        'id,time,cause,tstart\n"a,b",3,1,1\n007,2,2,1\n"a,b",6,0,1\nz,7,1,1\n'),
    'single_subject': ('one subject',
        'id,time,cause,tstart\n42,3,1,1\n42,5,0,1\n'),
    'split_exit': ('an exit 1e-8 after another exit (near tie)',
        'id,time,cause,tstart\nprior,3,2,1\ncensor,5.00000001,0,1\ntied,5,1,1\nlate,7,1,2\nrisk,8,0,1\n'),
    'tiny_interval': ('an interval of length 1e-8 (near tie)',
        'id,time,cause,tstart\nb,50.00000001,1,50\na,53,1,50\nc,52,2,50\nd,55,0,50\n'),
    'two_first_ids': ('two distinct numeric-looking text ids',
        'id,time,cause,tstart\n010,3,0,1\n10,2,1,1\n010,2,2,1\n10,4,0,1\n'),
    'two_tied_events': ('two events of one subject at the same time',
        'id,time,cause,tstart\nb,4,1,1\na,3,1,2\nb,4,1,1\nc,3,0,1\nd,5,0,1\n'),
    'whitespace_id': ('ids that differ only by spaces',
        'id,time,cause,tstart\n a ,3,1,1\na,2,2,1\n a ,6,0,1\nz,7,1,1\n'),
    'zero_entry_selected_order': ('delayed entry in the data but not in the order with the events',
        'id,time,cause,tstart\na,2,1,0\na,5,0,1\nb,3,1,0\nc,4,2,0\nd,6,0,0\n'),
    'bootstrap_only_tie': ('a pair of times that is a near tie only in some bootstrap resamples',
        'id,time,cause,tstart\ndeath,3,2,1\ncens,5.00000012,0,1\nevent,5,1,1\nlate,7,1,2\nlong,40,0,1\nfiller,2.1,0,1.1\n'),
    'shifted_reverse_pair': ("a pair of times that is a near tie only after survival's own time shifts",
        'id,time,cause,tstart\nearly,5,1,1\nnear,6,1,4.999999930461147\nlate,8,0,1\ndead,3,2,1\n'),
    'order_loses_delayed': ('an event order whose only subject with a non-zero entry is missing from some resamples',
        'id,time,cause,tstart\na,2,1,0\na,5,0,1\nb,3,1,0\nc,4,2,0\nd,6,0,0\nselected_delayed,8,0,1\n'),
    'undefined_tail': ('a later event whose weights are undefined',
        'id,time,cause,tstart\nearly,1.8,1,1\ndead,2,2,1\nlate,5,1,4\ncensor,6,0,4\nentry2,7,1,4\n'),
}


def read_sas(path):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return pd.read_sas(path, encoding="latin-1")


def years(later, earlier):
    return (later - earlier).dt.days / 365.25


def write_task(folder, name, cohort, events, label, rows):
    """cohort: id, entry, exit, dead. events: id, age."""
    ev = events.merge(cohort, on="id")
    ev = ev[ev.age <= ev.exit]
    ev = pd.DataFrame({"id": ev.id, "time": np.maximum(ev.age, ev.entry), "cause": 1, "tstart": ev.entry})
    end = pd.DataFrame({"id": cohort.id, "time": cohort.exit, "cause": np.where(cohort.dead == 1, 2, 0),
                        "tstart": cohort.entry})
    d = pd.concat([ev, end]).sort_values(["id", "time", "cause"], kind="stable")
    d["cause"] = d.cause.astype(int)
    d.to_csv(folder / "inputs" / f"{name}.csv", index=False, float_format=EXACT)
    rows.append({"task": name, "input": f"inputs/{name}.csv", "subjects": len(cohort), "rows": len(d),
                 "events": int((d.cause == 1).sum()), "label": label})


def start(name):
    folder = OUT / name
    if folder.exists():
        shutil.rmtree(folder)
    (folder / "inputs").mkdir(parents=True)
    return folder, []


def finish(folder, rows):
    pd.DataFrame(rows).to_csv(folder / "tasks.csv", index=False, quoting=csv.QUOTE_NONNUMERIC)
    print(f"{folder.name}: {len(rows)} tasks, {sum(r['rows'] for r in rows):,} rows")


def build_dummy(path):
    folder, rows = start("dummy")
    d = pd.read_csv(path, dtype=str).rename(columns={"timebirth": "time", "status15": "cause", "astart": "tstart"})
    d[["id", "time", "cause", "tstart"]].to_csv(folder / "inputs" / "dummy.csv", index=False)
    rows.append({"task": "dummy", "input": "inputs/dummy.csv", "subjects": d.id.nunique(), "rows": len(d),
                 "events": int((d.cause == "1").sum()), "label": "dummy data supplied with the R code"})
    finish(folder, rows)


def build_edge():
    folder, rows = start("edge")

    def add(name, label, ids, time, cause, tstart):
        d = pd.DataFrame({"id": ids, "time": np.round(np.asarray(time, dtype=float), DEC), "cause": cause,
                          "tstart": np.round(np.broadcast_to(np.asarray(tstart, dtype=float), len(ids)), DEC)})
        d.to_csv(folder / "inputs" / f"{name}.csv", index=False, float_format=EXACT)
        rows.append({"task": name, "input": f"inputs/{name}.csv", "subjects": d.id.nunique(), "rows": len(d),
                     "events": int((d.cause == 1).sum()), "label": label})

    add("e01_example", "the small example in 'Code to run Examples.R' (no delayed entry)",
        [1, 1] + list(range(2, 11)), [5, 10, 15, 7] + [16] * 7, [1, 1, 1] + [0] * 8, 0.0)
    add("e02_nodelay_ties", "no delayed entry, competing events, tied times",
        [1, 1, 2, 3, 3, 4, 5, 6, 7, 8], [2, 4, 3, 3, 6, 5, 5, 5, 7, 8], [1, 0, 2, 1, 2, 1, 0, 2, 1, 0], 0.0)

    def simulate(seed, n, step, max_events, p_dead, text_ids=False, p_event=0.5, entry_events=False):
        r = np.random.default_rng(seed)
        ids, time, cause, tstart = [], [], [], []
        for i in range(n):
            a = np.round(r.uniform(18, 30) / step) * step
            x = a + step * r.integers(1, int(30 / step) + 1)
            k = r.integers(0, max_events + 1) if r.random() < p_event else 0
            ev = np.sort(a + step * r.integers(0 if entry_events else 1, int((x - a) / step) + 1, size=k))
            name = f"S{i + 1:04d}" if text_ids else i + 1
            for t in ev:
                ids.append(name), time.append(t), cause.append(1), tstart.append(a)
            ids.append(name), time.append(x), cause.append(2 if r.random() < p_dead else 0), tstart.append(a)
        return ids, time, cause, tstart

    add("e03_ties_whole_years", "delayed entry, ages in whole years (many ties), events at entry, text ids",
        *simulate(11, 150, 1.0, 4, 0.3, text_ids=True, entry_events=True))
    add("e04_many_events", "delayed entry, up to 8 events per subject, half-year ages",
        *simulate(12, 300, 0.5, 8, 0.25, entry_events=True))
    add("e05_no_competing", "delayed entry, no competing events", *simulate(13, 200, 0.25, 3, 0.0))
    add("e06_all_die", "delayed entry, every subject ends with a competing event", *simulate(14, 200, 0.25, 3, 1.0))
    ids, time, cause, tstart = simulate(15, 120, 0.5, 0, 0.3)
    add("e07_no_events", "delayed entry, no events at all", ids, time, cause, tstart)
    k = len(ids) // 2
    add("e08_one_event", "delayed entry, a single event in the whole data set",
        ids[:k] + [ids[k]] + ids[k:], time[:k] + [(time[k] + tstart[k]) / 2] + time[k:],
        cause[:k] + [1] + cause[k:], tstart[:k] + [tstart[k]] + tstart[k:])
    add("e09_rare", "delayed entry, 1 subject in 20 has events", *simulate(16, 400, 0.01, 2, 0.2, p_event=0.05))
    finish(folder, rows)


# Inputs found by the independent verification, kept as files in data/synthetic (made-up numbers)
SYNTHETIC_CASES = {
    "days_shift_rounds_away": "ages in days: crprep's tie-breaking shift of 2e-13 is lost in floating point",
    "years_exact_ties": "exact ties on a years scale (the intended tie rule)",
    "chain_near": "three times in a chain of near ties",
    "days_event_at_entry_merge": "ages in days, an event at entry that the base case merges with the entry",
    "days_event_at_entry_conservative": "ages in days, one very large age: the guard warns although nothing is merged",
    "replicate_hazard": "1,249 subjects: weights near 1e307 overflow the base case's sums in one resample",
    "reciprocal_overflow": "1,034 subjects: a weight of 1e-310 makes a reciprocal overflow",
    "risk_sum_overflow": "1,030 subjects: the base case's risk sums overflow on the full data",
    "risk_sum_overflow2": "1,027 subjects: a similar entry pattern that does not overflow",
    "inactive_invalid_order": "a record whose entry is after its exit, in a later order that has no events",
    "sparse_origin_bins": "few subjects at risk at the late event times",
}


def build_robust():
    folder, rows = start("robust")
    for name, what in SYNTHETIC_CASES.items():
        text = (ROOT / "synthetic" / f"{name}.csv").read_text()
        (folder / "inputs" / f"{name}.csv").write_text(text)
        lines = text.strip().splitlines()[1:]
        rows.append({"task": name, "input": f"inputs/{name}.csv", "subjects": len({l.split(",")[0] for l in lines}),
                     "rows": len(lines), "events": sum(1 for l in lines if l.split(",")[-2] == "1"), "label": what})
    for name, (what, text) in ROBUSTNESS_CASES.items():
        (folder / "inputs" / f"{name}.csv").write_text(text)
        n = len(text.strip().splitlines()) - 1
        rows.append({"task": name, "input": f"inputs/{name}.csv", "subjects": len({l.split(",")[0] for l in text.strip().splitlines()[1:]}),
                     "rows": n, "events": sum(1 for l in text.strip().splitlines()[1:] if l.split(",")[-2] == "1"), "label": what})
    finish(folder, rows)


def build_hl(src):
    folder, rows = start("hl")
    q = Path(src)
    hl = read_sas(q / "hl.sas7bdat")
    hl["id"] = np.arange(1, len(hl) + 1)
    hl["entry"] = np.round(np.maximum(18.0, hl.agedx + 10.0), DEC)
    hl["exit"] = np.round(years(hl.lstcondt, hl.dob), DEC)
    cohort = hl[["id", "entry", "exit", "dead"]]
    conditions = None
    for grades, source in (("g15", "hlcard15.sas7bdat"), ("g35", "hlcard35.sas7bdat")):
        ev = read_sas(q / source).rename(columns={"MRN": "mrn"})
        ev = ev.merge(hl[["mrn", "id", "dob"]], on="mrn")
        ev["age"] = np.round(years(ev.STARTDT, ev.dob), DEC)
        ev["cond"] = ev.cond21.astype(int)
        if conditions is None:
            conditions = ev.drop_duplicates("cond").set_index("cond").condition.to_dict()
        own = ev[["id", "cond", "age"]]
        for m in range(1, 11):
            donors = read_sas(q / f"finala{m}.sas7bdat")[["mrn", "mrnI"]]
            donors = donors.merge(hl[["mrn", "id"]], on="mrn").merge(
                hl[["mrn", "id"]].rename(columns={"mrn": "mrnI", "id": "donor"}), on="mrnI")
            given = donors[["id", "donor"]].merge(own.rename(columns={"id": "donor"}), on="donor")
            both = pd.concat([own, given[["id", "cond", "age"]]])
            for cond, e in both.groupby("cond"):
                write_task(folder, f"hl_i{m:02d}_{grades}_c{cond:02d}", cohort, e[["id", "age"]],
                           f"imputation {m}; grades {grades[1]}-{grades[2]}; {conditions.get(cond, cond)}", rows)
    finish(folder, rows)


def build_sjlife(src):
    folder, rows = start("sjlife")
    p = Path(src)
    g = read_sas(p / "global_len.sas7bdat")
    ev = read_sas(p / "impute1.sas7bdat")
    g["id"] = np.arange(1, len(g) + 1)
    given = ev.drop_duplicates("sjlid").set_index("sjlid").agecohort
    g["entry"] = np.round(g.sjlid.map(given).fillna(np.maximum(18.0, g.agedx + 10.0)), DEC)
    g["exit"] = np.round(g.agecensor, DEC)
    cohort = g[["id", "entry", "exit", "dead"]]
    ev = ev.merge(g[["sjlid", "id"]], on="sjlid")
    ev["age"] = np.round(ev.ageevent, DEC)
    for number, (cond, e) in enumerate(sorted(ev.groupby("condition"), key=lambda z: z[0]), start=1):
        write_task(folder, f"sj_i01_c{number:02d}", cohort, e[["id", "age"]], f"imputation 1; {cond}", rows)
    finish(folder, rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dummy", default=str(Path.home() / "Downloads" / "test_data.csv"))
    ap.add_argument("--hl", default=str(BOX / "HL CV Impute" / "QALY"))
    ap.add_argument("--sjlife", default=str(BOX / "Phase 2 Cumulative Burden"))
    ap.add_argument("--only", nargs="*", choices=["dummy", "edge", "robust", "hl", "sjlife"])
    a = ap.parse_args()
    todo = a.only or ["dummy", "edge", "robust", "hl", "sjlife"]
    OUT.mkdir(exist_ok=True)
    if "dummy" in todo:
        build_dummy(a.dummy)
    if "edge" in todo:
        build_edge()
    if "robust" in todo:
        build_robust()
    if "hl" in todo:
        build_hl(a.hl)
    if "sjlife" in todo:
        build_sjlife(a.sjlife)


if __name__ == "__main__":
    main()
```
