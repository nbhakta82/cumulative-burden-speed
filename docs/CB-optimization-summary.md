---
title: "Cumulative burden: can the computation be made faster?"
subtitle: "Summary report"
date: "16 December 2026"
---

**Prepared for** Nickhill Bhakta. **Status:** first round, run on one laptop and on the St. Jude cluster, and checked by a second, independent AI agent. The check against the published tables is still to do. The appendix has the methods, every table, the verification, the findings in detail (part H) and the complete source code.

## Question

The cumulative burden (CB) analyses took days on the HPC. Can the run time be reduced, by how much, by which route, and do the faster versions give the same numbers as the R code? Five routes were compared with the R code (the base case): R with Python, R with Rust, Python from scratch and Rust from scratch. A sixth was added as a control: the same method written directly in plain R.

## How it works, in plain words

**What is being calculated.** The cumulative burden is the average number of health conditions a person has had by a given age, counting repeat conditions, and allowing for two facts: some people die before they could have had more conditions, and people enter the study late (at 18, or 10 years after diagnosis). To show how certain the answer is, the whole calculation is repeated 1,000 times on random re-draws of the patients (the bootstrap), for every condition and every imputed data set. A paper-sized analysis is therefore tens of thousands of repeats.

**Why the R code is slow.** To handle people who died or entered late, the R code makes many weighted copies of each person, every time. On the dummy data, 4,311 people become about 278,000 rows, for each of the 1,000 repeats. Most of the run time goes into making and tidying those copies.

**What the faster versions do.** They work out the same weights directly, by adding up columns of numbers, without making the copies. It is like totalling a column instead of photocopying each ledger line first. For the bootstrap they do not rebuild the table for each re-draw: they note how many times each patient was drawn and use that as the weight. They use R's own random draws, so exactly the same patients are picked as in the R code.

**What does not change.** The method and the answer. The faster versions agree with the R code to about 11 decimal places, which is rounding. Nothing about the science, the data or how results are read changes.

| Version | In plain words | What a user does |
|---|---|---|
| R, direct formula | The same recipe written in R, without the copies | Call `MCC_direct()` instead of `MCC()` |
| R + Python, R + Rust | R stays the front door; the arithmetic is done by Python or Rust | The same as above, with Python or Rust installed behind it |
| Python, Rust | A complete program that does not need R | Run one command on a list of data files |

## Answer

**Yes. The same results can be computed 35 to 585 times faster.** Most of the gain comes from how the estimate is calculated, not from the programming language.

The R code expands the data into weighted rows (`mstate::crprep`) for every event order in every bootstrap replicate. That step takes 91 to 93% of its time. The same numbers follow from sums over the sorted times, with no expansion. A bootstrap replicate is then the same sums with each subject counted as many times as it was drawn.

| Arm | Faster than the R base case (analysis time) | Full test set: CPU time, one core, all tasks in one job |
|---|---|---|
| R base case | 1× | about 3.3 hours of CPU time |
| R, direct formula | 35× | 2.3 minutes |
| R + Python | 175× | 28 seconds |
| R + Rust | 196× | 25 seconds |
| Python (NumPy) | 219× | 62 seconds |
| Python (Numba) | 376× | 27 seconds |
| Rust | 585× | 14 seconds |

The middle column was measured with one scheduled job at a time (33 tasks, 100 replicates each); it counts the analysis itself, not start-up or file reading, and the ratio is for these inputs and this computer (repeated runs differ by about 15%: the Rust total was 0.277, 0.289, 0.321 and 0.319 s in four runs, i.e. 683×, 675×, 590× and 585×). The right column is 372 tasks with 1,000 replicates each (the dummy data, the SJLIFE cohort and the Hodgkin lymphoma cohort). The R base case took 57 minutes on the clock with four jobs at a time.

**For an analysis the size of the 2017 paper**, I estimate about 8 days of CPU time for the base case and about 20 minutes for Rust. This is an extrapolation from 21 test conditions, not a measurement.

## Are the results the same?

Yes, to rounding. Every arm was compared with the R base case on all 372 tasks (17.8 million replicate values):

- The time points are identical, bit for bit.
- The curve, every bootstrap replicate and the 95% limits agree to within 1.1e-11 events per person (largest relative difference 2.0e-11). On the nine made-up edge cases the largest difference is 3.0e-14.
- The difference comes from the base case's own fast engine. Against its `survfit` reference engine (run on 22 tasks with 100 replicates) the new code agrees to 6e-15.
- Python and Rust draw exactly the same subjects as R's `set.seed()` and `sample()`.
- The six fast arms match each other exactly.

**Independent check.** A second AI agent (OpenAI gpt-6.2-sol) was given the claims and the code, but not my reasoning. It rebuilt the estimator from the R file, re-ran the R code and recomputed the comparisons without my tool. It confirmed the reproduction on all 372 tasks, the bootstrap draws and the speed ratios. The faults it found were in my comparison tool and in how the versions handle invalid input. They are fixed, and none changed a result. The fixes made after its third check have not been re-checked by it (appendix H.1).

**Where a fast version can differ from the R code.** On two kinds of input: ages that are close but not equal, and ages so large (about 2,000 or more, for example ages in days) that the R code's own tie-breaking is lost in rounding. The fast versions warn about both. None of the test data trigger the warning. **For new data, keep ages in years and run `bash bench/spot_check.sh`** (the R code against a fast version on a few tasks).

## One decision that changes the numbers: the tie rule

With delayed entry, the R code is not exactly the Aalen-Johansen estimate. When one person has an event at exactly the age at which another person's follow-up ends, the R code still counts the first person as being followed. Aalen-Johansen does not. The R code's rule was not designed: it comes from how `mstate` and `survival` handle tied times, and it can change with their versions.

- **Size.** At most 0.04% of the burden in the test data (the dummy data end at 1.3087 under the R code's rule and 1.3088 under Aalen-Johansen).
- **Both are available.** Every fast version takes `estimator = "baseline"` (reproduces the R code) or `estimator = "aj"` (Aalen-Johansen, identical to `survival::survfit`).
- **Speed.** Aalen-Johansen needs no weights, so it is simpler and about twice as fast: in Rust, 7.3 seconds against 15.0 seconds of analysis time for the 372 tasks (one run of each).
- **The method paper agrees.** The cumulative incidence in the paper the cumulative burden was built on (Dong et al., 2015) is the Aalen-Johansen estimate, and the paper has no tie rule like the R code's. Its note added in proof does not affect the speed-up: every version computes the sum of cumulative incidences one event order at a time, as the R code does.

**My view.** Move to Aalen-Johansen for new analyses, and keep `estimator = "baseline"` so that earlier numbers can still be reproduced. Details are in appendix H.3 and H.4.

**Decision for you and your statistician:** keep the R code's rule or move to Aalen-Johansen?

## Recommendation

- **Make the plain-R direct formula the reference.** About 170 lines that a statistician can read against the base case; 13 to 131 times faster.
- **Use Rust for large sensitivity analyses.** The fastest, and it uses 28 MB against 825 MB. It is one file to copy to the cluster.
- **Keep Python (Numba) if CB is to be used inside SHEENA projects.**
- **Drop R + Python.** Starting Python inside R costs about 3 seconds in every job, and it needs both runtimes.
- **Change the cluster layout.** With the fast arms, starting R or Python costs more than the analysis, so give each job many tasks.

## Tested on the St. Jude cluster

The same 372 tasks were run with all seven versions as LSF jobs on the cluster (`short` queue). No job failed.

- **Same answers.** Every version agrees with the R code run on the cluster to a relative 1.5e-12. The Rust results are identical, number for number, to those from the laptop.
- **Time.** The R code took 4.4 hours of CPU time (22 minutes on the clock with about 139 jobs running at a time). Rust did all 372 tasks in one job in 19 seconds of CPU time.
- **Many small jobs.** With one task per job, the fast versions were limited by the scheduler, not the calculation: 372 Rust jobs took 191 seconds for 56 seconds of CPU time. Give each job many tasks.
- **More cores.** Rust on 8 cores ran 6.3 times faster than on 1, with identical results.

## What this does not yet show

- **The published tables.** The test tasks were assembled from the cohort files and are not the published analysis files (the Hodgkin lymphoma test set gives 403.5 events per 100 survivors at age 50 against the published 430.6). Checking the published tables needs the original analysis files.
- **Large runs on the cluster.** The `standard` queue and an analysis of the full 2017-paper size were not tried.
- **Two options of the R code are not in the fast versions:** `grid = "union"` and `type = "MCC"`.

## Also found, in the appendix

These do not bear on the speed-up, so they are in appendix H.

- **`mstate::crprep` as installed gives wrong weights with the current `survival` package.** The cumulative burden results are not affected, because the R file uses its own corrected copy and the fast versions do not use `crprep`. Other code that calls `crprep` with delayed entry should be checked (H.2).
- **A methods question for the statistician:** how events before study entry are handled, and which estimator is intended under delayed entry (H.4).

## Next steps

1. Run the original analysis files and compare with the published tables.
2. Run an analysis of the full 2017-paper size on the cluster, in the `standard` queue, with many tasks per job.
3. Decide the tie rule and which versions to carry forward.
