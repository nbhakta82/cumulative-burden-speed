# Builder's response to the independent verification

Three rounds. After the first report (`sol-verification.md`) the code was changed and the benchmarks rerun; the
verifier then checked the changes (`sol-reverification.md`); the code was changed again, and the benchmarks, tests and
reports were rerun a second time. The third report (`sol-reverification-2.md`) checked the second round's changes to four items; its findings and what was done are at the end of this page. This page says, for each finding, what was done and what was not.
"Not fixed" means the code still has the limitation; the documents say so.

## Round 1: nine ranked findings

| # | Finding | Action | After round 2 |
|---|---|---|---|
| 1 | Near-tied times give different results without notice | Pairs of near-tied times are counted and warned (`near_ties`) | Partly fixed: see round 2, finding 1 |
| 2 | Comparison tool passes bad results | `bench/compare.py` rewritten; `tests/test_compare.py` | Partly fixed: see round 2, finding 2 |
| 3 | Inconsistent failure handling, `Inf` not a failure | A replicate with any non-finite value fails as a whole in every arm; a non-finite curve is an error | Fixed for the cases tested; see round 2, finding 3 |
| 4 | Standalone Rust merges IDs that differ by spaces | Proper CSV reader | Fixed except multi-line quoted IDs (not supported; refused with a message) |
| 5 | R arms refuse a single subject | Allowed | Fixed |
| 6 | Python accepts malformed weights, casts causes first | Checked | Fixed |
| 7 | The base case rejects or cannot evaluate some inputs | The base-case file is unchanged (byte-identical). Where it stops, the fast arms now stop or are listed as "no reference" in `results/robustness-table.md` | Not changed in the base case; documented |
| 8 | Narrow index types, unchecked products | Guards for more than 2^31 rows or subjects in Python, Numba and Rust | Partly fixed: other static concerns remain (see below) |
| 9 | Timing: repeated point calculation, hybrid accounting | The repeat (3%) is excluded from the base case's analysis time; wording of absolute and relative differences corrected | Partly fixed: see below |

## Round 2: the verifier's re-check

| Verifier's finding | Action |
|---|---|
| **1. `near_ties = 0` does not prove equivalence.** Three inputs differed silently: a pair that is a near tie only in some bootstrap resamples (`bootstrap_only_tie`), a pair that becomes one only after `survival`'s own time shifts (`shifted_reverse_pair`), and an order whose only subject with a non-zero entry time is missing from some resamples (`order_loses_delayed`) | The guard now warns within **twice** `aeqSurv`'s tolerance, which catches the first two (both are now in the robustness test, flagged). The third was a different mechanism, a failure the base case has and the fast arms did not: `crprep` fails in a resample when an order with events has no subject with a non-zero entry time. All arms now apply the same rule (replicate fails; if it happens in the full data, an error). **The guard is still a heuristic, not a proof.** For new data, run `bash bench/spot_check.sh WORKLOAD` (base case against a fast arm on a few tasks) |
| **2. The comparison tool still passes some malformed results** (all-`Inf` row, no successful replicate, `Inf` or descending times in both runs, a trailing byte, a fifth column, a truncated run, `low > up`) | All now fail. A truncated run needs `--allow-prefix`. 23 tests, and a test that counts a crash of the tool as a failure of the test. **Not done:** the tool checks that two runs agree, not that a run's 95% limits are the percentiles of its replicates; the verifier checked that separately on the actual data |
| **3. Failure handling** (R direct dropped a later event with undefined weights and returned a result; point-only R returned `NaN`) | R direct stops when weights are undefined at an event time, and every R entry point checks that the curve is finite. `undefined_tail` is in the robustness test |
| **4. Rust CSV**: multi-line quoted IDs fail; blank and extra fields are treated differently by the languages | Multi-line IDs are refused with a message and documented as unsupported in the standalone Rust program (R+Rust and Python read them). Python's reader now requires exactly four fields |
| **5, 6.** Fixed | Also: Python no longer accepts missing IDs |
| **7. Baseline limitations** | Unchanged, documented |
| **8. Index widths** | Guards added at 2^31; the remaining concerns are about inputs far larger than any here (billions of rows) and are not tested |
| **9. Timing** | The hybrids' `prepare` stage (loading the other language once per job, plus per-task checks and grouping) is not in "analysis time" and is reported under start-up; documented in the efficiency report |
| **New: shared random-number generator in Python** (a forced thread interleaving gave 1,000 of 1,000 wrong draws) | Each call has its own generator. Not used concurrently by any benchmark |
| **New: the robustness test could pass malformed results** (partly-NaN rows, `Inf` rows, exit 0 without results, a panic counted as a refusal) | It now uses the comparison tool's checks, and counts a panic or an exit with no results as a failure |
| **New: invalid JSON from a task name with a quote** (Rust) | Escaped |
| **Wording** (summary, reproducibility report, notes) | Revised: "nothing else running" is "one scheduled job at a time"; the right-hand column of the summary table is CPU time; the 6e-15 comparison with the reference engine is on 22 tasks and 100 replicates; "found and fixed" now says what is only partly fixed; the near-time warning is described as a heuristic |

## What a reader should take from this

- The numerical results on the 372 tasks and 9 edge cases, the bootstrap draws, the `crprep` finding and the speed
  ratios were confirmed independently, and none of the later changes altered them (the maxima are unchanged).
- Where the fast arms and the base case can still differ silently is on inputs with close-but-unequal times that
  the warning misses. None of the test data has such times (dates give times at least a day apart). The check for new
  data is `bench/spot_check.sh`.
- The verifier is another AI model. It had the same tools and the same data, not an independent statistician's view
  of the method; the choice of the tie rule, in particular, is not something either of us can settle.


## Round 3: the verifier's check of four items (`sol-reverification-2.md`)

The verifier rated the near-time guard and the hazard check as partly fixed, the limit check of the comparison tool as
fixed for the limits (with new blind spots), and the extra timing column as fixed. What I did, and what remains. **These changes were
checked by my own tests and reruns only, not by the verifier.**

| # | Finding | Action | Status |
|---|---|---|---|
| 1 | With ages of about 2,048 or more (days), the base case's tie-breaking shift of 2e-13 is lost in rounding, so it handles exact ties differently and the fast arms differ silently (`days_shift_rounds_away`: 0.4976 against 0.4909) | All arms count such an age in `near_ties` and warn; the test input is now in `data/synthetic` and the robustness table lists it as "differs (flagged)" for every arm | Flagged, not reproduced. Convert ages to years |
| 1 | The docstring said the guard "cannot merge any times" | Reworded: it cannot merge two distinct ages of the data; the two shifted copies of one exact age are the exact-tie rule | Fixed |
| 1 | The warning is cautious on some inputs (`days_event_at_entry_conservative`) | Documented as such | Left |
| 2 | The comparison tool passed duplicate task names, a time log whose success count disagrees with the results, and burdens that are negative or decrease; `test_robustness.py` compared a count of numbers with a byte length | All four added to `bench/compare.py` and `tests/test_robustness.py`; 5 new tests (28 in all) | Fixed |
| 3 | A weight below about 5e-309 makes a reciprocal overflow in the fast arms (`reciprocal_overflow`: 0.5 against 0.25); the base case fails a replicate when its sums of weights overflow (`replicate_hazard`, `risk_sum_overflow`) | A weight below 1e-100 at a competing event now fails the replicate (refuses the task, if on the full data) in every arm. The three inputs, run with 100 replicates, are refused by every fast arm | Fixed in the safe direction. The base case's own overflow rule is not copied: where weights lie between 1e-100 and 1e-308 the base case returns a number and the fast arms refuse |
| 4 | The report's added timing column | Accepted | Fixed |
| - | Wording of the summary and README: old speed ratios, 23 tests, "about 100 jobs", "5 minutes", "2e-11" for an absolute difference, the `crprep` source check, and others | Corrected in the summary, README and reports; the latest cluster accuracy is reported as checked by me, not by the verifier | Fixed |

The robustness suite now holds 35 inputs (11 of them from this round, in `data/synthetic/`); no arm returned a wrong number
without a flag on any of them. The full test set (372 tasks) and the edge cases gave the same maxima as before on the laptop and
on the cluster, and no real task triggered a guard.
