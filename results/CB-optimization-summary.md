---
title: "Cumulative burden: can the computation be made faster?"
subtitle: "Summary report"
date: "16 December 2026"
---

**Prepared for** Nickhill Bhakta. **Status:** first round, run on one laptop and checked by a second, independent AI agent. The HPC test and the check against the published tables are still to do. The appendix has the methods, every table, the verification and the complete source code.

## Question

The cumulative burden (CB) analyses took days on the HPC. Can the run time be reduced, by how much, by which route, and do the faster versions give the same numbers as the R code? Five routes were compared with the R code (the base case): R with Python, R with Rust, Python from scratch and Rust from scratch. A sixth was added as a control: the same method written directly in plain R.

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

## What this does not yet show

- **The published tables.** The Hodgkin lymphoma and SJLIFE test tasks were assembled from the cohort files by stated rules. They are not the published analysis files. Summed over conditions the Hodgkin lymphoma test set gives 403.5 events per 100 survivors at age 50 for grades 1-5, against the published 430.6. Checking the published tables needs the original analysis files.
- **The cluster.** All timing was on one laptop (Apple M3, 16 GB) through a stand-in LSF scheduler. The job scripts are LSF scripts and have not been submitted to the St. Jude cluster.
- **Parts of the R code that were not ported:** `grid = "union"` and `type = "MCC"`.
- **Inputs the R code itself cannot evaluate** (for example disjoint risk intervals): the fast arms refuse them or, for a few, return a number with no reference to compare with.
- **Concurrency and scale.** The Python and Rust arms were run one process per task; very large inputs (billions of rows) were not tried.

## Next steps

1. Test on the St. Jude cluster: one small job, then the edge-case check on a compute node, then the full run.
2. Run the original analysis files and compare with the published tables.
3. Decide the tie rule and which arms to carry forward.
4. Put the code in a private GitHub repository (`bench/make_repo.sh` prepares it; check with the author of the R file before sharing it beyond a private repository).
