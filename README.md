# Cumulative burden: faster computation

The cumulative burden (CB) method estimates the mean cumulative count of health conditions in a cohort, with death as
a competing risk, delayed entry and a bootstrap. Its R code (`MCCfunctions_Revised.R`) took days on the cluster for the
sensitivity analyses. This project asks whether the run time can be cut, by which route, and whether the faster
versions give the same results as the R code. First round, 16 December 2026.

> **Status.** Results come from a laptop and the St. Jude cluster, on test data assembled from the cohort files (not the
> published analysis files). Checked by a second, independent AI agent (OpenAI gpt-6.2-sol) in three rounds; the
> fixes made after the third round are not yet re-checked by it. See [known limits](docs/known-limits.md).
> The repository is private: it contains `MCCfunctions_Revised.R`, which is not ours to share.

## Read this first

| | |
|---|---|
| **Summary report** | [PDF](docs/CB-optimization-summary.pdf) · [Word](docs/CB-optimization-summary.docx) · [Markdown](docs/CB-optimization-summary.md) |
| **Appendix** (methods, every table, verification, source code) | [PDF](docs/CB-optimization-appendix.pdf) · [Word](docs/CB-optimization-appendix.docx) · [Markdown](docs/CB-optimization-appendix.md) |
| All source code in one text file | [CB-optimization-code.txt](docs/CB-optimization-code.txt) |
| What is not fully fixed, and what follows | [known-limits.md](docs/known-limits.md) |
| The findings in detail | [findings-detail.md](docs/findings-detail.md) |
| Independent verification | [docs/verification/](docs/verification/) |
| Efficiency and reproducibility reports | [efficiency](results/efficiency-report.md) · [reproducibility](results/reproducibility-report.md) · [robustness table](results/robustness-table.md) |
| Cluster reports | [results/hpc/](results/hpc/) |

## What was found

1. **The run time can be cut by a factor of several hundred, and the gain comes from the formula, not the
   language.** The R code spends 93% of its time expanding the data into weighted rows (`mstate::crprep`), once for
   every event order in every bootstrap replicate. The same numbers follow from sums over the sorted times, and a
   bootstrap replicate is the same sums with each subject counted as many times as it was drawn.

   | Arm | Faster than the R code (analysis time, one job at a time) |
   |---|---|
   | R, direct formula (no new software) | 35× |
   | R + Python hybrid | 175× |
   | R + Rust hybrid | 196× |
   | Python (NumPy) | 219× |
   | Python (Numba, compiled) | 376× |
   | Rust | 585× |

   On the full test set (372 tasks, 1,000 replicates each) the R code took 57 minutes on the clock and 3.3 hours of CPU
   time on a laptop (4.4 hours on the cluster). Rust did the same work in 13 seconds on one core with all tasks in one
   job. Repeated runs differ by about 15%.

2. **The results are reproduced.** On all 372 tasks every fast arm gives the same time points, bit for bit, and the same
   curve, replicates and 95% limits to within 1.1e-11 (relative 2.0e-11; 17.8 million values). On the cluster the
   difference is 1.5e-12 relative, and cluster Rust is identical to laptop Rust.
3. **One point needs a decision: the tie rule.** With delayed entry the R code is not exactly the Aalen-Johansen
   estimate (at most 0.04% of the burden in the test data). Every fast arm offers both: `estimator = "baseline"`
   reproduces the R code, `estimator = "aj"` is Aalen-Johansen.
4. **`mstate::crprep` as installed gives wrong weights with the current `survival` package.** The R file corrects this
   in its own copy, so the CB results are not affected; other code that calls `crprep` with delayed entry should be checked.
5. **The mean cumulative count paper** (Dong et al., 2015): the speed-up and the reproduction stand; with delayed entry the sum of
   cumulative incidences and the paper's equation 3 differ by 1% to 19% at age 50. Not independently verified. See
   [findings-detail.md](docs/findings-detail.md).

## The arms

| Arm | What it is | Code |
|---|---|---|
| `r_baseline` | The R code as supplied, unchanged | `r/MCCfunctions_Revised.R` |
| `r_direct` | Direct formula in plain R: `MCC_direct()` | `r/cb_direct.R`, `r/cb_common.R` |
| `r_python` | R interface and R's random numbers; arithmetic in Python: `MCC_python()` | `r/cb_hybrid_python.R` |
| `r_rust` | R interface and R's random numbers; arithmetic in Rust: `MCC_rust()` | `r/cb_hybrid_rust.R` |
| `python_numpy`, `python_numba` | Python from scratch: `cbkernel.api.cumulative_burden()` | `python/cbkernel/` |
| `rust` | Rust from scratch, standard library only: `cbkernel --list FILE --nboot N` | `rust/src/` |

The R functions take the arguments of `MCC()` and return what `MCC()` and `MCC_boot_fast()` return:

```r
source("r/cb_common.R"); source("r/cb_direct.R")
curve  <- MCC_direct(id, time, cause, Tstart = astart)                      # as MCC()
out    <- MCC_direct(id, time, cause, Tstart = astart, c_interval = TRUE)   # as MCC_boot_fast()
out_aj <- MCC_direct(id, time, cause, Tstart = astart, c_interval = TRUE, estimator = "aj")
```

The method and both estimators are written out at the top of [python/cbkernel/core.py](python/cbkernel/core.py).

## Repository layout

```
r/            the R code as supplied (unchanged) and the three R arms
python/       cbkernel package (NumPy and Numba kernels, R's random numbers) and run_task.py
rust/         Rust library, command-line program, and the function R calls
bench/        benchmark harness: stand-in scheduler, job preparation, comparison, reports, document builder
  hpc/        LSF scripts for the St. Jude cluster
tests/        tests of the comparison tool and the robustness test (every arm on 35 inputs that break assumptions)
checks/       standalone checks: tie rule, Aalen-Johansen against survival::survfit, the estimator against the paper
data/         build_test_data.py, small made-up inputs (synthetic/); the cohort-derived tasks are never committed
results/      generated: reports, time logs, per-task differences, cluster results
docs/         summary, appendix, known limits, findings, verification reports, notes, running instructions
environment.yml   the software used
```

## Run it

```bash
bash bench/setup_env.sh && source bench/env.sh   # once: R, Python and Rust, locally
python tests/test_compare.py                     # the comparison tool must fail bad runs and pass good ones
bash bench/run_benchmarks.sh edge check          # every arm against the R code on the edge cases (1 minute)
```

`bash bench/run_benchmarks.sh edge check` is the test to run after any change to the code. The rest of the benchmark, the
stand-in scheduler, the cluster commands and the test data are in [docs/running.md](docs/running.md).

## Decisions and next steps

1. **Tie rule:** keep the R code's behaviour or move to Aalen-Johansen? Supported by the paper; see the summary.
2. **The estimator under delayed entry:** ask the statistician how events before study entry were handled in the
   published analyses.
3. **Which arms to carry forward.** Suggested: plain-R direct formula as the reference, Rust for large runs, Python if
   CB is to be used inside SHEENA projects; drop R + Python.
4. **Published tables:** the test data are not the published analysis files (the Hodgkin lymphoma test set gives 403.5
   per 100 at age 50 against the published 430.6). Checking needs the original files.
5. **Larger runs:** an analysis of the full 2017-paper size on the cluster's `standard` queue was not tried
   (estimated about 8 days of CPU time for the R code and 20 minutes for Rust).
6. Not ported: `grid = "union"` and `type = "MCC"`.

## Data and privacy

The cohort-derived test tasks are deidentified patient-level data used with IRB and PI approval, as in the published
papers. They stay on the computers where they were built and are excluded from the repository (`.gitignore`).
Everything in `data/synthetic/` and the dummy data is made up.

## License

None chosen yet. The repository contains `MCCfunctions_Revised.R`; agree its terms with its author before adding a license or sharing more widely.
