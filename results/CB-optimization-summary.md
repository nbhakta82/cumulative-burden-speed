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

## Independent verification

A second AI agent (OpenAI gpt-6.2-sol) was given the claims and the code, but not my reasoning, and checked them three times (the third check covered only part of my fixes; the fixes made after it have not been re-checked by the verifier). It rebuilt the estimator from the R file, re-ran the R code, recomputed the comparisons without my tool and tried inputs I had not tested. Its reports and my response are in appendix E.

**Confirmed:** the reproduction on all 372 tasks (the maxima did not change after the fixes); the bootstrap draws (40 complete streams identical in R, Python and Rust, up to 70,000 subjects); the `crprep` problem and its cause; the speed ratios; that no arm reads the base case's output.

**Found and fixed:** my comparison tool could pass incomplete or malformed results (now 28 tests, including time logs that disagree with the results, burdens that decrease, and duplicate task names); the arms handled invalid or degenerate input differently (now a replicate with a result that is not finite fails as a whole in every arm, and a weight below 1e-100 makes an arm refuse the task); standalone Rust merged identifiers that differ only by spaces; Python's random-number generator was not safe to call from several threads; my explanation of the tie rule was incomplete (next section); and the base case's timing counted one repeated calculation (3%).

**Only partly fixed, and why it matters:** the fast arms can differ from the R code on two kinds of input: times that are close but not equal, and ages so large (about 2,000 or more, for example ages in days) that the R code's own tie-breaking shift is lost in rounding. The arms now warn about both and count them in the time log, but the warning is a guard, not a proof, and it also fires on some inputs where nothing differs. None of the test data trigger it (ages are in years from dates). **For new data, keep ages in years and run `bash bench/spot_check.sh` (the R code against a fast arm on a few tasks).** The R code itself stops or gives no defined result on some inputs, and a few extreme inputs overflow in the R code; the arms are tested on 35 such inputs, and none returns a wrong number. Details: `known-limits.md`.

## Two findings, explained

### 1. The `crprep` problem: why it does not affect the results

**What `crprep` does.** It makes the weighted copies of each person that the R code relies on, and it gives each copy a weight. To do that it looks up a weight for every row and writes it back into the table.

**What goes wrong.** With the current `survival` package (3.8.12), the look-up returns the weights in the order they were asked for. `mstate::crprep` then writes them back as if they had come back sorted by time. Unless the rows happen to be in time order already, the weights land on the wrong rows. The tell-tale sign is that shuffling the rows changes the answer (0.536 on the dummy data, 0.500 after shuffling), which no estimator should do. The correct value is 0.649. The cause is two re-sorting steps inside `crprep`. I did not test older versions of `survival`; the code may be correct with them.

**Why the CB results are not affected, although these weights differ.** The tests never used the faulty weights:
- Your R file does not call the installed `crprep`. It copies `crprep`'s source, removes the two faulty re-sorting steps, and uses the copy. It checks for a few fragments of `mstate`'s source before it removes the two steps, and stops if they are not found.
- Every comparison of the CB results in this project is against that corrected copy (the demonstration of the fault itself is the exception).
- The fast versions do not use `crprep` at all. They compute the weights from a formula. Those weights agree with the corrected copy's to 1e-14, and the resulting curve agrees with the standard Aalen-Johansen estimate from `survival::survfit` to within 0.04%.
- On the dummy data the installed, unpatched `crprep` was the only calculation that disagreed with the corrected copy, the formula and Aalen-Johansen, and that is how the problem was found.

So "all tests agree" does not mean the faulty weights were tried and found harmless. It means they were never part of the calculation.

**Who could be affected.** Anyone who calls `mstate::crprep` directly on data with delayed entry, using current packages, for example in other scripts or in an older copy of the CB code without the patch. The 2016 and 2017 results were computed with older software that I did not test. As a check, the corrected code and the standard estimator agree to 0.04%, so an earlier output that differs from the current code by clearly more than that would deserve a second look.

### 2. Keep the R code's tie rule, or move to Aalen-Johansen?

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

**My view.** The difference is too small to change any conclusion, so this is about defensibility and stability, not accuracy. For new analyses I would lean to Aalen-Johansen and keep the R code's rule available (`estimator = "baseline"`) so that earlier numbers can still be reproduced. The decision is yours and your statistician's. In the fast versions it is one argument: `estimator = "baseline"` or `"aj"`. The supplied R file has no such switch.

A related detail: `survival` also merges ages that differ by less than about 1e-8. Ages computed from dates never differ by so little, so this has no effect on the test data. The fast versions warn when it occurs.

**Decision for you:** keep the R code's rule or move to Aalen-Johansen?

## Recommendation

- **Make the plain-R direct formula the reference.** About 170 lines that a statistician can read against the base case; 13 to 131 times faster.
- **Use Rust for large sensitivity analyses.** The fastest, and it uses 28 MB against 825 MB. It is one file to copy to the cluster.
- **Keep Python (Numba) if CB is to be used inside SHEENA projects.**
- **Drop R + Python.** Starting Python inside R costs about 3 seconds in every job, and it needs both runtimes.
- **Change the cluster layout.** With the fast arms, starting R or Python costs more than the analysis, so give each job many tasks.

## Tested on the St. Jude cluster

The same 372 tasks were run with all seven versions as LSF jobs on the cluster (`short` queue, compute nodes with RHEL 8). No job failed.

- **Same answers.** Every version agrees with the R code run on the cluster to a relative 1.5e-12. The Rust results from the cluster are identical, number for number (17.8 million), to the Rust results from the laptop. The R code's own results differ between the laptop and the cluster by up to 2e-11, as large as the differences above, which shows that this is rounding inside the R code.
- **Time.** The R code took 4.4 hours of CPU time, 22 minutes on the clock with about 139 jobs running at a time. Rust did all 372 tasks in one job in 19 seconds of CPU time (14 s on the laptop), so the cluster's processors were about 1.4 times slower under these jobs.
- **Many small jobs.** With one task per job, the fast versions were limited by the scheduler, not the calculation: 372 Rust jobs took 191 seconds from submission to the last job's end (31 seconds from the first job's start) for 56 seconds of CPU time. Give each job many tasks.
- **More cores.** Rust on 8 cores ran 6.3 times faster than on 1 (6.9 s to 1.1 s for the replicates), with identical results.
- **Tests on a compute node.** The comparison tool's 28 tests passed, and the 35 stress inputs gave no violation.
- **Who checked what.** I compared the cluster files with the laptop's on the laptop after copying them (every arm against the cluster R code, and cluster Rust against laptop Rust). The independent verifier has not seen the latest cluster files; it checked an earlier cluster run's reports.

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
