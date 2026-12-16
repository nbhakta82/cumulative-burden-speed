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

All arms ran the same tasks through the mock scheduler (`bench/mock_hpc.py`), which runs an LSF array job script on this computer and records, for every job, the time on the clock, the CPU time and the most memory held.

## 1. Every task, one task per array job

| Arm | Jobs | Time on the clock | CPU time, all jobs | Faster than base case (CPU) | Analysis time only | Faster than base case (analysis) | Most memory, one job | Failed jobs |
|---|---|---|---|---|---|---|---|---|
| R base case: MCCfunctions_Revised.R, unchanged | 372 | 1,308 s | 4.41 h | 1.0× | 4.27 h | 1.0× | 505 MB | 0 |
| R, direct formula | 372 | 154 s | 398 s | 40× | 257 s | 60× | 159 MB | 0 |
| R + Python hybrid | 372 | 214 s | 1,230 s | 13× | 55.3 s | 278× | 326 MB | 0 |
| R + Rust hybrid | 372 | 234 s | 196 s | 81× | 49.0 s | 314× | 172 MB | 0 |
| Python (NumPy) | 372 | 258 s | 237 s | 67× | 143 s | 108× | 83 MB | 0 |
| Python (Numba, compiled) | 372 | 302 s | 297 s | 53× | 50.7 s | 303× | 120 MB | 0 |
| Rust | 372 | 314 s | 57.2 s | 277× | 20.6 s | 747× | 19 MB | 0 |

- **Time on the clock**: from submission to the end of the last job, with 139 jobs running at a time (the same for every arm).
- **CPU time, all jobs**: what a cluster would charge. It includes starting R or Python in every job, reading the input and writing the results.
- **Analysis time only**: the curve, the draws, the replicates and the limits, from each arm's own time log. It leaves out start-up, reading and writing, so it is the best measure of the method itself.

## 2. Analysis time by workload

Seconds for one task (median over the tasks of the workload), start-up and file reading and writing left out.

| Arm | Dummy data | SJLIFE (2017 cohort files) | Hodgkin lymphoma (2016 cohort files) |
|---|---|---|---|
| R base case: MCCfunctions_Revised.R, unchanged | 1,299 s (1.0×) | 98.8 s (1.0×) | 25.3 s (1.0×) |
| R, direct formula | 5.55 s (234×) | 1.40 s (80×) | 434 ms (52×) |
| R + Python hybrid | 1.45 s (894×) | 554 ms (187×) | 106 ms (288×) |
| R + Rust hybrid | 1.13 s (1,152×) | 451 ms (252×) | 98 ms (306×) |
| Python (NumPy) | 2.14 s (607×) | 531 ms (199×) | 227 ms (90×) |
| Python (Numba, compiled) | 1.83 s (710×) | 313 ms (369×) | 104 ms (274×) |
| Rust | 1.32 s (985×) | 170 ms (566×) | 30 ms (782×) |

In brackets: how many times faster than the base case, on the total over the workload's tasks.

## 3. Where each arm spends its time

Seconds summed over all tasks. Start-up is counted once per job.

| Arm | Start-up | Read input | Curve | Draw subjects | Replicates | 95% limits | Write results |
|---|---|---|---|---|---|---|---|
| R base case: MCCfunctions_Revised.R, unchanged | 401 s | 1.93 s | 75.0 s | in replicates | 4.27 h | in replicates | 3.92 s |
| R, direct formula | 1.83 s | 1.50 s | 45.5 s | 22.4 s | 181 s | 8.62 s | 4.07 s |
| R + Python hybrid | 1.11 h | 1.44 s | in replicates | 24.4 s | 21.9 s | 8.90 s | 3.77 s |
| R + Rust hybrid | 7.16 s | 4.59 s | in replicates | 22.3 s | 17.8 s | 8.93 s | 7.53 s |
| Python (NumPy) | 203 s | 7.14 s | 964 ms | 31.6 s | 109 s | 909 ms | 10.9 s |
| Python (Numba, compiled) | 1,344 s | 14.0 s | 651 ms | 31.0 s | 18.7 s | 273 ms | 7.28 s |
| Rust | 1.38 s | 21.0 s | 141 ms | in replicates | 20.3 s | 147 ms | 16.6 s |

- **Start-up**: loading the code and its packages, once per job; for the R + Python arm it includes starting Python inside R, and for the Numba arms loading the compiled kernel.
- For the two hybrids, "Replicates" is the call into the Python or Rust kernel, which also computes the curve.
- These are the arms' own clocks. They do not include starting the R, Python or Rust program itself or the scheduler's wrapper; the CPU times in section 1 do.

## 4. All tasks in one job

The same tasks, handed to one process on one core. This removes the cost of starting R or Python once per task, which is most of what the fast arms spend in section 1.

| Arm | Tasks | Time on the clock, one core | CPU time | CPU time with one job per task (section 1) | Most memory |
|---|---|---|---|---|---|
| R, direct formula | 372 | 220 s | 188 s | 398 s | 227 MB |
| R + Python hybrid | 372 | 68.7 s | 47.0 s | 1,230 s | 407 MB |
| R + Rust hybrid | 372 | 60.1 s | 50.2 s | 196 s | 255 MB |
| Python (NumPy) | 372 | 135 s | 112 s | 237 s | 58 MB |
| Python (Numba, compiled) | 372 | 44.3 s | 38.1 s | 297 s | 96 MB |
| Rust | 372 | 21.2 s | 19.0 s | 57.2 s | 26 MB |

## 7. More cores for one job (Rust)

One task (dummy: 4,311 subjects) with 10,000 replicates, the replicates shared among the cores of one job (`#BSUB -n`). The results do not depend on the number of cores: each replicate has its own seed.

| Cores | Replicates | Faster than 1 core | Whole job, time on the clock | CPU time | Most memory |
|---|---|---|---|---|---|
| 1 | 6.81 s | 1.0× | 7.02 s | 7.06 s | 115 MB |
| 2 | 3.42 s | 2.0× | 3.67 s | 7.10 s | 36 MB |
| 4 | 1.43 s | 4.8× | 1.58 s | 5.88 s | 59 MB |
| 8 | 1.04 s | 6.5× | 1.27 s | 7.11 s | 79 MB |
