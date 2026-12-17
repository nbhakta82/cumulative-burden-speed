# Cumulative burden: computational efficiency report

Made by `bench/report.py` on 2026-12-17 from the time logs in `results/time_logs/`.

## What was run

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

## 1. Every task, one task per array job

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

## 2. Analysis time by workload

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

## 3. Where each arm spends its time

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

### The base case, profiled

R's sampling profiler on the dummy data, 20 replicates (share of the run time; the parts overlap because a function's share includes what it calls).

| Part of the base case | Share of time |
|---|---|
| `crprep` (expanding the data into weighted rows), all of it | 93% |
|   of which: looking up the censoring and truncation weights (`summary.survfit`) | 22% |
|   of which: fitting the censoring and truncation curves (`survfit`) | 12% |
|   of which: building the expanded rows (`create.wData.omega`) | 11% |
|   of which: scaling the weights within subject (`tapply`) | 11% |
| Weighted Kaplan-Meier on the expanded rows (`weighted_KM_fast`) | 6% |

## 4. All tasks in one job

The same tasks, handed to one process on one core. This removes the cost of starting R or Python once per task, which is most of what the fast arms spend in section 1.

| Arm | Tasks | Time on the clock, one core | CPU time | CPU time with one job per task (section 1) | Most memory |
|---|---|---|---|---|---|
| R, direct formula | 372 | 138 s | 135 s | 497 s | 577 MB |
| R + Python hybrid | 372 | 27.6 s | 25.4 s | 822 s | 732 MB |
| R + Rust hybrid | 372 | 25.1 s | 23.9 s | 281 s | 641 MB |
| Python (NumPy) | 372 | 62.3 s | 61.4 s | 130 s | 182 MB |
| Python (Numba, compiled) | 372 | 26.5 s | 25.3 s | 185 s | 261 MB |
| Rust | 372 | 13.8 s | 13.1 s | 31.3 s | 31 MB |

## 5. More slots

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

## 6. One job at a time, nothing else running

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

## 7. More cores for one job (Rust)

One task (dummy: 4,311 subjects) with 10,000 replicates, the replicates shared among the cores of one job (`#BSUB -n`). The results do not depend on the number of cores: each replicate has its own seed.

| Cores | Replicates | Faster than 1 core | Whole job, time on the clock | CPU time | Most memory |
|---|---|---|---|---|---|
| 1 | 4.16 s | 1.0× | 4.42 s | 4.34 s | 247 MB |
| 2 | 2.12 s | 2.0× | 2.38 s | 4.38 s | 248 MB |
| 4 | 1.13 s | 3.7× | 1.37 s | 4.54 s | 250 MB |
| 8 | 706 ms | 5.9× | 945 ms | 5.36 s | 251 MB |

## 8. The base case's own two engines

`MCCfunctions_Revised.R` has a fast engine (the base case here) and a reference engine (`km_engine = "survfit"`). Replicates stage, 100 replicates per task:

| Workload | Tasks | Fast engine (base case) | Reference engine (survfit) | Fast engine is faster by |
|---|---|---|---|---|
| Dummy data | 1 | 162 s | 197 s | 1.2× |
| SJLIFE (2017 cohort files) | 21 | 340 s | 364 s | 1.1× |

## 9. An analysis the size of the 2017 paper (an estimate, not a measurement)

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

## Reading these numbers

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
