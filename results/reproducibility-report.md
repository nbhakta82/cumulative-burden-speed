# Cumulative burden: reproducibility report

Made by `bench/report.py` on 2026-12-17. The per-task numbers are in `results/reproducibility/`.

## What is compared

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

## 1. Each arm against the R base case (estimator = "baseline")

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

### Against the base case's reference engine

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

## 2. The fast arms against each other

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

## 3. The two estimators

`estimator = "baseline"` reproduces the R base case. `estimator = "aj"` is the Aalen-Johansen estimator with delayed entry. They differ where an event and a censoring fall at the same time: the base case still counts the subject with the event in the risk set of that censoring; Aalen-Johansen has already removed it. The table shows how far apart the two are on the test data. The difference is not bounded: it grows with the number of ties (0.15% in a made-up data set with half-year ages, 28% in a stress case built to be all ties).

| Workload | Tasks compared | Tasks where the curves differ | Largest difference, curve | Largest difference, 95% limits | Largest relative difference | As a percentage |
|---|---|---|---|---|---|---|
| Dummy data | 1 of 1 | 1 | 8.2e-05 | 7.6e-05 | 6.3e-05 | 0.0063% |
| SJLIFE (2017 cohort files) | 21 of 21 | 21 | 1.1e-04 | 1.2e-04 | 2.4e-04 | 0.0241% |
| Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 324 | 1.7e-04 | 1.4e-03 | 3.6e-04 | 0.0358% |

`estimator = "aj"` was checked against `survival::survfit` (which shares no code with the arms) on 101 tasks and 146,331 time points: largest difference 3.6e-15 (`results/reproducibility/aj_estimator_vs_survival_package.csv`).

### Near-tied times

With delayed entry the base case reads its times through `survival::survfit`, which treats two times as equal if they are closer than about 1.5e-8 times the mean of the times (at least 1.5e-8). The fast arms use the times as given, so the two can differ when times are close but not equal. Each fast arm counts pairs of distinct times within twice that tolerance and warns. This is a heuristic, not a proof: the base case applies the rule to shifted times and to every bootstrap resample, which can differ from the full data (the verification built inputs where the count was 0 and the results differed). In the 372 full tasks the count was above zero in 0: with ages computed from dates, two different dates are at least a day (0.0027 years) apart. Section 4 shows what happens on inputs that do contain near ties; `bench/spot_check.sh` runs the base case against a fast arm on a few tasks of any data set.

## 4. Inputs that break assumptions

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

## 5. What the checks cover, and what they do not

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

## 6. Findings about the base case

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

## 7. Defects found in this project by the independent verification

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
