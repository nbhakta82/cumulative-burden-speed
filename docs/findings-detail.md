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
