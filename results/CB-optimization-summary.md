---
title: "Cumulative burden: can the computation be made faster?"
subtitle: "Summary report"
date: "16 December 2026"
---

**Prepared for** Nickhill Bhakta. **Status:** first round, run on one laptop and on the St. Jude cluster, and checked by a second, independent AI agent. The check against the published tables is still to do. The appendix has the methods, every table, the verification and the complete source code.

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

**Yes. The same results can be computed 36 to 590 times faster.** Most of the gain comes from how the estimate is calculated, not from the programming language.

The R code expands the data into weighted rows (`mstate::crprep`) for every event order in every bootstrap replicate. That step takes 91 to 93% of its time. The same numbers follow from sums over the sorted times, with no expansion. A bootstrap replicate is then the same sums with each subject counted as many times as it was drawn.

| Arm | Faster than the R base case (analysis time) | Full test set: CPU time, one core, all tasks in one job |
|---|---|---|
| R base case | 1× | about 3.3 hours of CPU time |
| R, direct formula | 36× | 2.2 minutes |
| R + Python | 173× | 26 seconds |
| R + Rust | 191× | 25 seconds |
| Python (NumPy) | 215× | 60 seconds |
| Python (Numba) | 381× | 25 seconds |
| Rust | 590× | 13 seconds |

The middle column was measured with one scheduled job at a time (33 tasks, 100 replicates each); it counts the analysis itself, not start-up or file reading, and the ratio is for these inputs and this computer (repeated runs differ by about 15%: the Rust total was 0.277, 0.289 and 0.321 s in three runs, i.e. 683×, 675× and 590×). The right column is 372 tasks with 1,000 replicates each (the dummy data, the SJLIFE cohort and the Hodgkin lymphoma cohort). The R base case took 57 minutes on the clock with four jobs at a time.

**For an analysis the size of the 2017 paper**, I estimate about 8 days of CPU time for the base case and about 20 minutes for Rust. This is an extrapolation from 21 test conditions, not a measurement.

## Are the results the same?

Yes, to rounding. Every arm was compared with the R base case on all 372 tasks (17.8 million replicate values):

- The time points are identical, bit for bit.
- The curve, every bootstrap replicate and the 95% limits agree to within 1.1e-11 events per person (relative 2e-11). On the nine made-up edge cases the largest difference is 3.0e-14.
- The difference comes from the base case's own fast engine. Against its `survfit` reference engine (run on 22 tasks with 100 replicates) the new code agrees to 6e-15.
- Python and Rust draw exactly the same subjects as R's `set.seed()` and `sample()`.
- The six fast arms match each other exactly.

## Independent verification

A second AI agent (OpenAI gpt-6.2-sol) was given the claims and the code, but not my reasoning, and checked them twice (before and after my fixes). It rebuilt the estimator from the R file, re-ran the R code, recomputed the comparisons without my tool and tried inputs I had not tested. Its reports and my response are in appendix E.

**Confirmed:** the reproduction on all 372 tasks (the maxima did not change after the fixes); the bootstrap draws (40 complete streams identical in R, Python and Rust, up to 70,000 subjects); the `crprep` problem and its cause; the speed ratios; that no arm reads the base case's output.

**Found and fixed:** my comparison tool could pass incomplete or malformed results (now 23 tests); the arms handled invalid or degenerate input differently (now every arm refuses it or fails the replicate as a whole); standalone Rust merged identifiers that differ only by spaces; Python's random-number generator was not safe to call from several threads; my explanation of the tie rule was incomplete (next section); and the base case's timing counted one repeated calculation (3%).

**Only partly fixed, and why it matters:** the fast arms can differ from the R code on inputs with times that are close but not equal. The arms warn about this, but the warning is a heuristic. The verifier found three inputs where it missed a difference (two are now caught; the third was a failure the R code has and the arms now reproduce). None of the test data have such times, because two dates are at least a day apart. **For new data, run `bash bench/spot_check.sh` (the R code against a fast arm on a few tasks).** The R code itself stops or gives no defined result on some inputs; the arms are tested on 24 such inputs.

## Findings that need your decision

1. **How ties are treated.** With delayed entry, the R code is not exactly the Aalen-Johansen estimate. When one subject has an event at the same age as another subject's censoring, the R code keeps the first subject at risk for that censoring. In addition, `survival` treats times closer than about 1.5e-8 times their mean as equal, and the fast arms use times as given; they warn when the data contain such pairs (none of the 372 tasks do), though the warning is a heuristic. In the test data the tie rule changes the burden by at most 0.04%; it grows with ties (0.15% with half-year ages). Every fast arm offers both rules (`estimator = "baseline"` reproduces the R code; `"aj"` is Aalen-Johansen and matches `survival::survfit` to 4e-15 on the 381 test curves). **Decision: keep the R code's rule or move to Aalen-Johansen?**
2. **`mstate::crprep` as installed gives wrong weights** with the current `survival` package (0.536 against 0.649 on the dummy data, and the value changes with the order of the rows). Your R file already corrects its own copy, so CB results are not affected. Any other code that calls `crprep` with delayed entry should be checked.

## Recommendation

- **Make the plain-R direct formula the reference.** About 170 lines that a statistician can read against the base case; 14 to 140 times faster.
- **Use Rust for large sensitivity analyses.** The fastest, and it uses 28 MB against 825 MB. It is one file to copy to the cluster.
- **Keep Python (Numba) if CB is to be used inside SHEENA projects.**
- **Drop R + Python.** Starting Python inside R costs about 3 seconds in every job, and it needs both runtimes.
- **Change the cluster layout.** With the fast arms, starting R or Python costs more than the analysis, so give each job many tasks.

## Tested on the St. Jude cluster

The same 372 tasks were run with all seven versions as LSF jobs on the cluster (`short` queue, compute nodes with RHEL 8). No job failed.

- **Same answers.** Every version agrees with the R code run on the cluster to a relative 1.5e-12. The Rust results from the cluster are identical, number for number (17.8 million), to the Rust results from the laptop. The R code's own results differ between the laptop and the cluster by up to 2e-11, as large as the differences above, which shows that this is rounding inside the R code.
- **Time.** The R code took 4.4 hours of CPU time, 22 minutes on the clock with about 100 jobs running at a time. Rust did all 372 tasks in one job in 19 seconds of CPU time. The cluster's processors are about 1.4 times slower than the laptop's.
- **Many small jobs.** With one task per job, the fast versions were limited by the scheduler, not the calculation: 372 Rust jobs took 5 minutes on the clock for 57 seconds of CPU time. Give each job many tasks.
- **More cores.** Rust on 8 cores ran 6.5 times faster than on 1 (6.8 s to 1.0 s), with identical results.
- **Tests on a compute node.** The comparison tool's 23 tests passed, and the 24 stress inputs gave exactly the table from the laptop.

## What this does not yet show

- **The published tables.** The Hodgkin lymphoma and SJLIFE test tasks were assembled from the cohort files by stated rules. They are not the published analysis files. Summed over conditions the Hodgkin lymphoma test set gives 403.5 events per 100 survivors at age 50 for grades 1-5, against the published 430.6. Checking the published tables needs the original analysis files.
- **Large runs on the cluster.** The cluster test used the `short` queue (30-minute limit per job). The `standard` queue, which has about 40,000 jobs waiting, and an analysis of the full 2017-paper size were not tried.
- **Parts of the R code that were not ported:** `grid = "union"` and `type = "MCC"`.
- **Inputs the R code itself cannot evaluate** (for example disjoint risk intervals): the fast arms refuse them or, for a few, return a number with no reference to compare with.
- **Concurrency and scale.** The Python and Rust arms were run one process per task; very large inputs (billions of rows) were not tried.

## Next steps

1. Run the original analysis files and compare with the published tables.
2. Run an analysis of the full 2017-paper size on the cluster, in the `standard` queue, with many tasks per job.
3. Decide the tie rule and which arms to carry forward.
4. The code is in a private GitHub repository. Check with the author of the R file before sharing it more widely, because the repository contains that file.
