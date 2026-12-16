# Cumulative burden: computational efficiency report

Made by `bench/report.py` on 2026-12-16 from the time logs in `results/time_logs/`.

## What was run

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

## 1. Every task, one task per array job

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

## 2. Analysis time by workload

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

## 3. Where each arm spends its time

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

## 4. All tasks in one job

The same tasks, handed to one process on one core. This removes the cost of starting R or Python once per task, which is most of what the fast arms spend in section 1.

| Arm | Tasks | Time on the clock, one core | CPU time | CPU time with one job per task (section 1) | Most memory |
|---|---|---|---|---|---|
| R, direct formula | 372 | 207 s | 200 s | 412 s | 220 MB |
| R + Python hybrid | 372 | 48.2 s | 40.6 s | 1,249 s | 402 MB |
| R + Rust hybrid | 372 | 40.8 s | 40.1 s | 197 s | 227 MB |
| Python (NumPy) | 372 | 115 s | 114 s | 241 s | 90 MB |
| Python (Numba, compiled) | 372 | 54.4 s | 48.1 s | 295 s | 117 MB |
| Rust | 372 | 19.3 s | 18.9 s | 55.9 s | 26 MB |

## 7. More cores for one job (Rust)

One task (dummy: 4,311 subjects) with 10,000 replicates, the replicates shared among the cores of one job (`#BSUB -n`). The results do not depend on the number of cores: each replicate has its own seed.

| Cores | Replicates | Faster than 1 core | Whole job, time on the clock | CPU time | Most memory |
|---|---|---|---|---|---|
| 1 | 6.86 s | 1.0× | 7.06 s | 7.10 s | 121 MB |
| 2 | 3.48 s | 2.0× | 3.73 s | 7.20 s | 38 MB |
| 4 | 2.10 s | 3.3× | 2.36 s | 7.21 s | 43 MB |
| 8 | 1.08 s | 6.3× | 1.28 s | 7.14 s | 83 MB |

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
