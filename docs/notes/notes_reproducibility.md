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
