# Independent re-verification of the cumulative-burden fixes

16 December 2026 · same laptop and software as the [first verification](sol-verification.md) · source inspection, fresh synthetic inputs, and independent reading of saved benchmark files.

**Bottom line:** The benchmark results and revised solo ratios reproduce. Several targeted fixes work, but **`near_ties = 0` does not establish equivalence**: all six fast arms silently differed on three new inputs. The new comparator and robustness test are useful regression checks, not sufficient validity or release gates.

## 1. Status of the nine original ranked findings

| # | Original finding | Status and evidence |
|---|---|---|
| 1 | Near-time statistical mismatch | **PARTLY FIXED.** The warning detects all three old near-time examples, but the calculations still use raw times. Two new fixtures produce unflagged numeric errors, including one in the full-data point estimate. |
| 2 | False passes in comparator/report | **PARTLY FIXED.** 13/13 builder tests and five of six original traps now reject as intended. The shared all-NaN trap still passes; additional malformed or incomplete runs pass below. |
| 3 | Zero weights, nonfinite output, inconsistent failure and empty grids | **PARTLY FIXED.** The old `entry_exit_cross` result now agrees, with whole failed rows in all six arms; old nonfinite/empty fast outputs become errors. New R direct cases expose a discarded undefined tail and a nonfinite point-only return. Failure-mask equivalence is still not guaranteed. |
| 4 | Rust CSV parsing changes subject IDs | **PARTLY FIXED.** Quoted comma, whitespace, quote escaping, CRLF and BOM succeeded; a valid quoted multiline ID still errors. Blank and extra-field treatment differs across languages. |
| 5 | Fast R arms reject one text subject | **FIXED.** All seven arms give identical point, replicate and interval values on `single_subject`. The unchanged R baseline's positive numeric singleton `sample()` behavior is a separate issue. |
| 6 | Python accepts malformed weights and casts causes before validation | **FIXED for the original defects.** Both kernels reject short/long/flat, negative, Inf and NaN weights and reject cause 1.9. Valid weights still compute. The RNG race and NaN ID acceptance are separate (below). |
| 7 | Unsupported inputs in the baseline and unvalidated histories | **NOT FIXED.** Downloaded baseline stays byte-identical; it still fails on event-bearing all-zero-entry orders within delayed data, disjoint support, and some collapsed intervals, and all arms still accept the tested post-death event history. |
| 8 | Index widths, unchecked dimensions/conversions | **NOT FIXED.** `kernel.rs:79–84,156–161,178,194`, `numba_kernel.py:101–102`, `cb_hybrid_rust.R:31–35`, `main.rs:85,115,128` retain narrow indices or unchecked conversions/products. Static scale/API concerns; no large allocation attempted. |
| 9 | Timing and numerical framing | **PARTLY FIXED.** The 3% extra point pass is excluded from analysis, edge absolute/relative wording is corrected, ratios independently reproduced. Hybrid `prepare` still excludes per-task validation and grouping alongside startup; the additional R point pass still runs and counts in actual job CPU/wall. |

## 2. Near-time guard: derivation, successful checks, and refutation

`survival:::aeqSurv` takes sorted unique finite start/stop times **of the supplied Surv object**, and joins adjacent gaps if `dy <= sqrt(eps)` **or** `dy / mean(abs(times)) <= sqrt(eps)`; adjacent marked gaps form chains. The code's `sqrt(eps)*max(1,mean(abs(tt)))` is the algebraic equivalent on **that same set of times** (up to rounding). The guard instead checks each unshifted, full-data order after the shared equal-entry adjustment (`core.py:88–109`, `kernel.rs:133–168`, `cb_direct.R:27–48`). In the patched package, the forward survival fit uses censor exits `x + prec`, and the reverse fit uses `(-x, -(a + 2*prec))`, where `prec = 1000*eps`. Those sets can differ in gaps **and in the unique-time mean**. The baseline recomputes those risk sets for each resample; fast arms count raw pairs only during preparation. This is a heuristic, not a faithful `timefix` preflight. The fast **baseline** remains exact-time; the AJ option also does not generally reproduce `survfit` canonicalization (first report's `close_entry`).

**Observed warnings:** All six fast CLI arms emitted a warning (or Rust stderr notice) and logged `near_ties=1` on `split_exit`, `close_entry`, and `tiny_interval`. The first two still differ numerically as expected; the last has no valid baseline. Every one of the **2,232** fast full `.time.json` records (6×372) explicitly logged zero and all recorded 1,000 successful replicates; likewise for the fast edge records. The baseline does not implement the guard; its full timing logs do not have this field. In point-only R calls all three return no `near_ties` attribute; plain R emits an R warning, R+Python emits Python stderr (not an R condition), and **R+Rust emits neither** (`cb_hybrid_rust.R:41,45–48`). In interval mode the R attributes were all 1 and R+Rust emitted a warning.

**Three successful attacks on the stated equivalence property:** On each case all six fast CLI arms returned with no warning and `near_ties=0`, and the builder's own `classify()` marked all six `differs`. The independent raw check required bitwise time grids, exact file sizes, finite point/limits, and complete NaN rows for failures.

| Synthetic input | Measured outcome and cause |
|---|---|
| `bootstrap_only_tie` | Full point matches. Raw pair near 5 is separated by **1.2000000e-7**; full cutoff **1.0960632e-7**. For b=2 and 7 the draw drops a low-age subject, increasing the mean of unique times and cutoff to **1.3411045e-7**. The actual forward Surv pair (shifted gap 1.2000022e-7) coalesces in both draws, not in the full input. All replicates are finite; maximum replicate discrepancy **0.012820512820512775** (2.56% of peak); limits happen to match. |
| `shifted_reverse_pair` | On the **full** data, raw gap **6.95388529e-8** is just over cutoff **6.95387521e-8**. Reverse shift `a + 2*prec` makes the actual gap **6.95384088e-8**, and `aeqSurv` changes one cell; forward fit does not coalesce it. All arms have the same failure mask ([20]); max point/replicate error **0.02777777777777779**, different from roundoff. Final burden **0.4375** baseline vs **0.4444444** fast. |
| `order_loses_delayed` | No near times are required. Full point matches; some draws contain a delayed **later** record while losing the only nonzero start selected for the event-bearing order. `crprep` omits that order's truncation-weight column, which the baseline requires. Baseline CLI fails b=4,11,13,14,18,19; fast arms claim 20/20. Maximum limit error **0.6**. |

A replicate can also *remove* a potential near tie by not selecting its subject. Multiplicity itself does not change the mean of unique times; it changes the support and which subjects or order-specific truncation are represented. A more conservative bound could use the largest possible mean across resamples and both shifted axes; it would still not guarantee identical behavior on unsupported risk sets, as the third fixture shows. For equivalence on arbitrary inputs, reproduce or explicitly check the time transformations and validity conditions per order and resample (or fall back/refuse); do not use the current count as a certificate.

## 3. Failure handling, CSV and API regression checks

Independent replay of the old fixtures, 20 replicates each:

| Fixture | Current result |
|---|---|
| `entry_exit_cross` | All seven CLI arms agree exactly, including whole failed rows b=4,11,14,18,19. Unchanged R API default still stops at first error, unlike the CLI's `on_error="skip"`. |
| `close_entry` | All six fast arms now consistently fail only b=20 (whole row); baseline fails b=1,8,9,15,16,20. Max finite replicate and point differences 0.0277778; all fast CLI arms flag it. |
| `split_exit` / `tiny_interval` | `split_exit` has matching masks but errors **0.00909091** point, **0.06666667** replicate, flagged by all. `tiny_interval`: baseline stops, six fast arms give finite results and flag. |
| `gaps_and_death` | All seven baseline-mode CLIs reject, rather than return NaN or empty data. All six fast **AJ** CLIs reject the empty grid; standalone Rust now exits 1 without panicking. |
| `infinite_time` / `nodelay_negatives` | All six fast arms reject both; baseline rejects Inf but **still computes** the negative-time case (finite, end 0.5). `negative_entry` is also deliberately unsupported by fast arms; see per-case log. |
| `quoted_id`, `whitespace_id`, `single_subject` | All seven now match exactly. |

**New R direct exception to the advertised validation:** `undefined_tail` has a valid early event and undefined later weighted hazards. The authoritative R baseline and five fast arms refuse. `cb_direct.R:85–90` indexes on `inc != 0`, then `sort()` drops the missing times. Its last grid position is 1.8, burden 0.5; it returns **20/20** with no flag and silently drops later event times rather than refusing. A two-order variant makes another order retain time 5; the point-only `MCC_direct()` returns **NaN** at 5 because it returns before the check in `cb_result` (`cb_direct.R:121–123`, `cb_common.R:33–37`); the bootstrap call correctly errors. Validate per-order increments before grid construction, and apply the same point check before both returns.

**CSV.** `rust/src/main.rs:21–58` implements parsing of one physical line, not a full CSV record stream. Quoted commas, doubled quotes, distinct whitespace, CRLF and UTF-8 BOM on the header work and agree with R. A valid embedded newline in a quoted ID is rejected by standalone Rust; the R and Python readers correctly accept it. The Rust reader skips blank lines and rejects five fields; standalone Python indexes an empty row and errors on blank lines, but silently drops an extra fifth field. The Rust numeric fields **are** trimmed (`:55–57`); ID whitespace is preserved, which is the meaningful fix. The standalone Python APIs also accept `np.nan` IDs, unlike R's missing-ID check; in the literal `NA` CSV case that becomes an actual R reader/validator difference, not a benchmark-data mismatch. An additional Rust CLI issue: task list name `name"quoted` exits zero but produces invalid timing JSON, because `main.rs:138–148` interpolates task name without JSON escaping.

**Weights and RNG.** Tested short and long 2-D arrays, flat arrays and negative, NaN and Inf weights, and cause 1.9 under both Python kernels; each rejected, and correctly shaped finite nonnegative arrays still work (`core.py:49–54,194–206`). A new forced scheduling test established the Python RNG race, rather than merely noting shared state: thread A pauses **after** setting generator state, thread B draws completely, then A continues, using B's state. The unmodified `r_sample_indices(2017,1000)` produced **1,000/1,000 positions different** from its serial stream; B matched its own serial stream. The tracing hook only schedules threads, it does not change RNG operations. `rrandom.py:21–42` needs a local generator or a lock around **state set plus all draws** if Python calls can be concurrent. The serial benchmark lanes are unaffected. Standalone Rust owns samplers per thread; this finding is about standalone Python, not Rust.

## 4. Comparison and robustness gates

### Exhaustive saved-output check (not `compare.py`)

I enumerated expected task CSVs, demanded all outputs, compared time grids using binary64 bits with round-trip decimal parsing, checked all values finite, and independently verified the nearest-rank limits. **All maxima and worst task IDs are unchanged** for all six fast arms; all six agree with each other bitwise on both suites. Fresh point binaries retained from the first audit continue to match the saved R baseline. Full fast and edge logs were regenerated; **full `r_baseline` is the earlier 09:24–10:22 run**, not freshly rerun in this round (no `near_ties` field and original timestamp). This is reasonable for a byte-identical baseline, but “full_* were rerun” is not literally true.

| Suite | Tasks / replicate values per arm | Max point | Max replicate | Max limits | Max relative |
|---|---:|---:|---:|---:|---:|
| Full | 372 / 17,772,000 | 7.006173419199513e-12 | 1.0517919868391346e-11 | 1.3866685577568205e-12 | 2.0144075857071806e-11 |
| Supplied edge | 9 / 66,600 | 2.220446049250313e-15 | 3.019806626980426e-14 | 4.440892098500626e-15 | 1.1589043311442847e-14 |

### Revised comparator

`python bench/test_compare.py` passed **13/13** (it is a script; `unittest discover` runs zero tests). I replayed all six previous fixtures: missing reference, NaN point/Inf cell, wrong limits, signed zero and short replicate width now fail. **Both runs with an entire task of all-NaN replicates still pass**; a valid producer cannot issue limits with zero successes. Adjacent positive doubles were correctly distinguished in the current pandas environment; signed-zero case also rejected.

Still reproducible `--fail-above 1e-9` false passes:

- **All-Inf row** accepted as a valid failed row, and **zero successful replicates** accepted. `compare.py:88–101` tests “no finite element”, not “all NaN” and not `>=2` valid rows.
- **Identical Inf time**, **identical descending grid**, and **a binary file with a trailing byte** all pass (`:46–54,81–86`). A malformed five-column curve CSV can be parsed as a pandas implicit index; two such files with the same extra column pass. With only one malformed file, arithmetic index alignment produced NaN differences and gated out, not an explicit format rejection.
- **Truncated replicate run with bad saved limits**, and **corrupted trailing replicate in a longer run** pass (`:62–63,79,84–96`). Prefix comparison is a valid deliberate mode for the reference-engine comparison, but not a full validation gate. The “fewer replicates” unit test changes the replicated simulation rather than preserving the prefix (`test_compare.py:23–33,78–79`), so its exit 1 does not test this case. Require equal lengths or an explicit prefix mode; validate the complete files before slicing.
- **Matching but impossible CI bounds** pass. Equality alone is not percentile validation; I verified limits separately on the actual data. An empty reference exits 1 with an `AttributeError` in `summarise`, not a clean refusal. `bench/report.py` inherits the comparison behavior; its time-log loader can still silently drop missing logs and its near-time paragraph uses one selected run and `fillna(0)` (`report.py:36–61,455–470`). For the supplied runs the independent checks find no actual discrepancy or omitted result.

### Robustness test and new inputs

Reran `bench/test_robustness.py` exactly as shipped, redirecting its table to verification storage. **Exit 0, “violations: none”; table byte-identical** to `results/robustness-table.md`. I ran **13 new synthetic datasets** plus 10 old fixtures via the same `run_arm()` and `classify()`, retaining actual stderr and independently reading results; the three unflagged counterexamples above account for **18** policy violations. The other new CSV/invalid cases and the `undefined_tail` exception are documented above and per-arm logs are retained. The expected-header order was used for the five-field test (extra field on every data row). Minor publication error: `data/build_test_data.py:54–55` and the table say `entry_exit_cross` has a subject entering after their own exit; actually one subject enters at the **same** time as other subjects exit, and every subject has a positive-length interval.

`bench/test_robustness.py:39–69,85–96` does not prove its stated property. Direct probes of `classify()` passed two partial-NaN rows with the **same failed mask but different finite values** as `matches`, accepted an **all-Inf failed row** in place of a NaN row, and returned `no reference` before checking such malformed replicates. Exit 0 with no output files is classified as acceptable `errors`; a panic is treated like a clean input refusal. There is no minimum number of good rows, checking of per-case expected successes, or validation that the flag is a positive integer and actually explains the disagreement. The relative tolerance is intentional (I verified a 0.025 absolute discrepancy at reference peak 5e7 passed), not proof against every meaningful absolute difference. Align the two comparators' strict validation and give each fixture expected outcomes, not simply a list of disallowed classes.

## 5. Timing and claims in the published text

`bench/report.py:53–59` now uses **only baseline `stage_bootstrap`** (the bootstrap already includes its own original point). I independently summed the 33 matched solo tasks × 100 replicates and checked that every saved job succeeded. Baseline **189.314 s** analysis (plus excluded separate point **6.572 s**), whole-job CPU **232.545 s**. The new section 6 figures follow from the raw logs:

| Arm | Saved solo analysis (s) | Ratio |
|---|---:|---:|
| R direct | 5.210 | 36.3367× |
| R + Python | 1.071 | 176.7638× |
| R + Rust | 0.949 | 199.4879× |
| NumPy | 0.835610 | 226.5578× |
| Numba | 0.459988 | 411.5627× |
| Rust | 0.276996 | 683.4529× |

### Fresh one-process timing sanity check

Three input files, arm commands from `bench/arms.py`, one process at a time. Analysis times exclude file I/O and the separate base-case point pass, like the updated report.

| Task | Fresh baseline 20: analysis s | Fresh baseline: s/rep | Saved baseline solo / full: s/rep | Fresh 100 analysis s: direct / Numba / Rust |
|---|---:|---:|---:|---:|
| `hl_i01_g15_c01` | 0.288 | 0.01440 | 0.00895 / 0.015268 | 0.092 / 0.005342 / 0.001738 |
| `sj_i01_c01` | 0.677 | 0.03385 | 0.02625 / 0.035929 | 0.175 / 0.018606 / 0.011158 |
| `dummy` | 15.155 | 0.75775 | 0.67222 / 1.20071 | 0.517 / 0.048116 / 0.039219 |

Fresh 20-vs-20 aggregate analysis times were **16.120 / 0.367 / 0.023679 / 0.012749 s** for base/direct/Numba/Rust, or approximately **44× / 681× / 1,264×** for the three fast arms. This is a sanity check on this particular task mix and load, not a rerun of the 33-task ratios. All timed replicates succeeded. Durations including startup and I/O, commands and seed policy are in `timing.log` and per-task logs.

Review of explicit wording:

| Location | Wording that needs qualification |
|---|---|
| `results/CB-optimization-summary.md:15,19–29` | “The same results … 36 to 683 times faster” is supported **on the tested inputs, for this analysis metric**, not end-to-end or in general. “Nothing else running” is not measured; one scheduled job at a time is. The right column is packed-job **CPU** times for the fast arms (e.g., R+Python 25.093 s CPU vs 27.809 s wall); baseline 3.3 hours is summed CPU from the array, not one packed run. Label the column accordingly. |
| `results/CB-optimization-summary.md:35–41` | Full/edge accuracy and exact fast-arm agreement are supported. The 6e-15 `survfit` reference-engine comparison was **22 tasks, first 100 replicates**, not all 372. “Exactly the same subjects” is supported for tested default serial draws, not concurrent calls into Python's shared RNG or arbitrary R RNG settings/ID types. |
| `results/CB-optimization-summary.md:49–55,59` | “Found, and fixed” and “every arm refuses” are too broad: unchanged base R computes negative-time data, fast arms compute some inputs R rejects, and R direct can return truncated/NaN output. “They now warn when the data contain such pairs” needs “heuristic, raw full-data order only.” The stated near-tie and AJ generalizations are refuted by the fixtures; the numerical **test-suite** bounds and the exact-tie explanation there are supported. |
| `results/reproducibility-report.md:11,102,106,171–179` | Equal replicate curves do **not logically imply** identical draws (e.g., subjects with identical histories); the direct RNG test is the evidence. Use “0/372 tasks flagged by the heuristic,” not proof about each Surv fit/resample. Limit the robustness claim to tested cases and actual gate behavior; three counterexamples and malformed-array probes refute a universal claim. AJ agreement at 3.6e-15 applies to **point curves on 381 inputs**, not arbitrary inputs or AJ bootstrap replicates. |
| `results/reproducibility-report.md:200–215` and `results/reproducibility/notes_reproducibility.md:70–85` | Replace “all of which were fixed”: gate/validation/CSV/near-time fixes are partial. “Proper CSV (nothing trimmed)” omits multiline and numeric trimming. “Negative, infinite or non-integer inputs” means non-finite/negative **times** and invalid **causes**, and the rejection applies to fast arms, not unchanged baseline. The warning field is for successful fast-arm task logs; not present in full R baseline and not returned by R point-only APIs. Explicitly keep the u32/int32/FFI scale caveats and add the Python RNG race. |
| `results/reproducibility/notes_reproducibility.md:37–49,59–63` | Exact/near tie distinction and tested effect sizes are accurate; no statistical bound or monotone relationship to tie count follows. “Counts such pairs and warns” still needs qualification. The caveat about input failures and baseline default `stop` vs CLI `skip` is correct and should remain. `undefined_tail` is a new case where a finite result is not a valid whole curve. |
| `results/efficiency-report.md:36,170–177` | Correctly describes the exclusion of the repeated base-case calculation. “Analysis time” still excludes the hybrids' whole `prepare` stage, which includes per-task validation and subject grouping (`r/cb_hybrid_python.R:24–30`, `r/cb_hybrid_rust.R:22–28`); distinguish necessary per-input work from warm-up. Saved scheduler counts verify concurrency, not host-wide idleness. |

## 6. Remaining risks, commands, and limits

1. **Statistical silent divergence:** `near_ties=0` misses both actual shifted-Surv coalescence and bootstrap-only coalescence, and says nothing about unmatched failure masks.
2. **Incomplete gate and validation:** reported equality and a passing robustness run can admit malformed outputs; validate actual benchmark/task data separately, including all rows, finite times and the percentile contract. Do not ship R direct with undefined increments dropped silently.
3. **Concurrent Python bootstraps:** the shared mutable RNG can silently corrupt the serial-equivalent subject draws. Keep the Python sampler serial until the seed/reset/draw scope is isolated.

Run from the project root. Files under `$D` and the earlier verifier directory are local verification evidence; **no new project files other than this report**, no edits to saved runs, and no installation/rebuild. The robustness script's temporary directory was directed under verification storage. The complete builder arm command lines are retained in `timing.log` and `cases/*.process.log`.

```bash
source bench/env.sh
D="$CB_LOCAL/verify/reverify"
export TMPDIR="$D/tmp" PYTHONPYCACHEPREFIX="$D/pycache" NUMBA_CACHE_DIR="$D/numba-cache"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cmp r/MCCfunctions_Revised.R "$HOME/Downloads/MCCfunctions_Revised.R"
python bench/test_compare.py
python "$D/comparator_audit.py"
python "$CB_LOCAL/verify/compare_saved.py" > "$D/exhaustive.log"
python bench/test_robustness.py --write "$D/robustness-table.md" > "$D/robustness.log" 2>&1
cmp results/robustness-table.md "$D/robustness-table.md"
python "$D/new_cases.py" bootstrap_only_tie shifted_reverse_pair order_loses_delayed undefined_tail
python "$D/new_cases.py" gaps_and_death infinite_time nodelay_negatives entry_exit_cross close_entry \
  split_exit tiny_interval single_subject quoted_id whitespace_id csv_crlf csv_double_quote \
  csv_multiline csv_bom csv_five_fields csv_blanks csv_literal_na fractional_status negative_entry
Rscript "$D/tie_diagnose.R"
Rscript "$D/r-api.R"
python "$D/probe_api.py"
python "$D/extra_cli.py"
python "$D/timing_recheck.py" saved
# Run after all other verification processes finish.
python "$D/timing_recheck.py" | tee "$D/timing.log"
```

I did not rerun the 372-task baseline, prove safety on arbitrary inputs, stress huge index allocations, verify Rust/library build history beyond the installed release artifacts and observed behavior, profile cluster performance, or reenact the original papers' analyses. The underlying AJ and installed-`crprep` reference checks are in the first report; the base-case file still has its original SHA-256.
