# Independent verification of cumulative-burden optimization

16 December 2026 · R 4.5.3, survival 3.8.12, mstate 0.3.3 · local runs only

## 1. Verdicts

| Claim | Verdict | Evidence |
|---|---|---|
| **A · Reproduction** | **NOT CONFIRMED as stated** | All 372 full tasks meet **1.1e-11 absolute**. All nine supplied edges have identical grids, but the maximum replicate difference is **3.019806626980426e-14 absolute**, not 1.2e-14. The builder's report labels 1.2e-14 **relative**. The six fast arms are bit-identical on all 381 saved tasks. New inputs show that this is not general equivalence. |
| **B · R bootstrap draws** | **CONFIRMED WITH CAVEATS** | Forty complete ordered streams matched R, Python and Rust, not just their counts. First-appearance order was verified. This applies to default Mersenne-Twister/Rejection and CLI text IDs; R's length-one positive **numeric** `sample()` has special semantics. Independently, the three fast R interfaces unnecessarily reject a single **text** subject when bootstrapping. |
| **C · Speed** | **CONFIRMED WITH CAVEATS** | Stored solo ratios round to **42, 194, 214, 245, 431, 675**. Fresh equal-count timed runs also showed large analysis gains. Fresh CPU profile: **90.95%** in the patched `crprep` path; stored profile 92.8%. These are analysis ratios, not end-to-end speedups or strictly identical work. |
| **D · Rule B / AJ** | **CONFIRMED WITH CAVEATS** | Censoring weights and CIFs support rule B on the dummy data. Fresh `survfit(id=...)` agrees with fast AJ to **3.553e-15** over 381 supplied point curves. The stated effect sizes reproduce there. The statement that differences occur **only** with exact event/censor ties is false: `survival` also coalesces *near* times, including entry times. There is no general 0.15% bound. |
| **E · Installed `crprep`** | **CONFIRMED** | Dummy first-event CIF **0.53600079925866584** installed, **0.64927937296898497** patched, **0.64929829620945478** AJ. Both ordering corrections are needed; the unpatched result changed to 0.49995678200423244 on permuting rows. |
| **F · Comparison and accounting** | **CONFIRMED WITH CAVEATS** | Main stored measurements and tables match independent calculations, including the distinction between absolute and relative edge error. But the comparator can pass incomplete, nonfinite, malformed, or wrong-limit results; `report.py` inherits the blind spots. Timing categorization has material caveats for the hybrids. |

### A · Independent point estimates and fresh bootstraps

Before opening the fast estimator sources, I read `SCI_fast`, `weighted_KM_fast`, the actual patched package function, and `survival`'s time normalization and summary definitions. I wrote `independent.R`, which calls none of those estimators. It selects the kth record (or the subject's last record, with the prescribed censoring substitution), computes forward and reverse risk-set products, retains subjects after competing events with independently calculated weight ratios, and sums each order's CIF on the union of its changing times. Without delayed entry it uses a separate ordinary competing-risks product. This version did not reconstruct the expanded weighted rows.

All 18 independently derived grids agreed bitwise with freshly run `MCC(..., km_engine="fast")`. Maximum point disagreement by workload: dummy **1.013e-13**; three SJLIFE **2.343e-14**; five HL **5.552e-16**; nine edges **3.109e-15**. The fresh R grids **and point values** were bit-identical to the saved baseline for all 18 when the CSV was parsed with round-trip binary64 conversion. R's default `read.csv()` of the *output* CSV produced some apparent last-bit discrepancies that disappeared when comparing the fresh binary doubles with the decimal CSV parsed by Python. This is separate from reading the task input in R.

I ran `MCC_boot_fast(nboot=20, grid="original", km_engine="fast", progress_every=0)` with its default failure policy. Each fresh replicate matrix exactly matched the stored baseline's first 20. Max absolute differences against stored Rust **and** Numba, separately, were identical:

| Task | Max absolute difference |
|---|---:|
| `dummy` (the only dummy task) | 6.841194277740215e-13 |
| `sj_i01_c01` | 5.551115123125783e-16 |
| `sj_i01_c19` | 8.193445921733655e-14 |
| `hl_i01_g15_c01` | 1.332267629550188e-15 |
| `hl_i01_g15_c04` | 1.332267629550188e-15 |
| `e01_example`, `e02_nodelay_ties`, `e03_ties_whole_years` | 1.110e-16, 0, 2.220e-15 |
| `e04_many_events`, `e05_no_competing`, `e06_all_die` | 5.329e-15, 8.882e-16, 6.661e-16 |
| `e07_no_events`, `e08_one_event`, `e09_rare` | 0, 0, 2.220e-16 |

The two HL tasks have 5 and 4 distinct first-order exact failure/censor overlap times, respectively. No second dummy input exists in `data/workloads/dummy/inputs`.

**Independent exhaustive check:** enumerated the task files rather than using a comparator manifest as the universe, required all three outputs for each task, checked lengths and finiteness explicitly, compared binary64 time bits including signed zero, and rederived nearest-rank limits from each arm's own replicate matrix. No nonfinite data, malformed output, incorrect rank limits, or grid discrepancy was found in the saved benchmark files. Every fast arm had these same maxima:

| Set (replicate values per arm) | Point | Replicates | Limits | Worst task |
|---|---:|---:|---:|---|
| Full, 372 (17,772,000) | 7.006173419199513e-12 | 1.0517919868391346e-11 | 1.3866685577568205e-12 | `sj_i01_c13` |
| Edge, 9 (66,600) | 2.220446049250313e-15 | 3.019806626980426e-14 | 4.440892098500626e-15 | `e04_many_events` |

Using the report's relative metric (maximum of point/replicate absolute error divided by that task's peak baseline), my independent maximum on the edges was **1.1589043311442847e-14** (`e08_one_event`), which rounds to the reported 1.2e-14.


Rerunning the exact worst seeds reproduced fresh baseline values bitwise: edge replicate **74**, full replicate **244**. Using the baseline's weighted `survfit` engine instead, discrepancies at those cells dropped to **5.329e-15** and **2.220e-16**. Across the 22 stored reference-engine tasks and their first 100 replicates, Rust's maximum difference was **5.995e-15** (point **1.221e-15**). This supports a numerical rather than estimator explanation for the largest errors found *in the supplied benchmark*: the fast R baseline forms risk by subtracting cumulative weighted starts and stops (`MCCfunctions_Revised.R:96–109`).

**Contamination audit:** `cmp` and SHA-256 confirm the baseline is the downloaded source byte for byte (`74f58cc30404175db351589b4f2574180d50a23c1537480cc5f1b5b4ece525fe`). `r/run_task.R:27–33,42–61` sources the original on the baseline branch and invokes its `MCC` and `MCC_boot_fast`; CLI bootstrap uses `on_error="skip"`. I checked every full/edge/solo manifest **and actual job TSV**: arms use the identical task CSV paths and distinct output prefixes. `bench/run_job.py:16–25`, the R wrappers, `python/run_task.py:23–60`, and `rust/src/main.rs:21–39,73–125` lead from the listed input to the result; no fast estimator path reads baseline or peer outputs. The R hybrids pass arrays and fresh R subject weights to their kernels. The harness produced new results with isolated prefixes. This is source and recorded-job provenance, not a historical syscall or binary attestation. The parsers are not semantically identical on arbitrary CSV (see below).

### B · Bootstrap streams

For `b = 1, 2, 20, 1000` and `n = 1, 2, 13, 670, 4311, 5522, 32768, 32769, 65536, 70000`, I compared `set.seed(b+2016); sample.int(n,n,replace=TRUE)-1L` with `r_sample_indices()` and with `RSampler::index()` linked from the existing release Rust library. All **40 ordered streams** matched, including the multiple 16-bit-piece cases. For a non-contiguous synthetic text ID sequence, mapping those positions through R `unique(id)` gave exactly the same labels at b=1 and b=1000. Python's prepared indices, Rust's first insertion into the ID map, and complete CLI replicate curves on `numeric_like_interleaved` checked order end to end. In R, `sample(unique(c(10,10)), replace=TRUE)` draws ten values from `1:10`, unlike `sample(unique(c("10","10")), replace=TRUE)`. The CLI consistently uses text for the benchmark.

### C · Timing, profiling, and fairness

I independently summed `point + draws + bootstrap + kernel + interval`, using only stages present. This is `bench/report.py:53–55`, not `stages.all` and not CPU. Baseline solo analysis total was **195.076 s** over 33 tasks × 100 replicates; scheduler CPU was **229.122 s** and wall **237.802 s**.

| Arm | Solo analysis s | Ratio | Whole-job CPU ratio |
|---|---:|---:|---:|
| R direct | 4.643 | 42.015 | 10.286 |
| R + Python | 1.007 | 193.720 | 4.189 |
| R + Rust | 0.913 | 213.665 | 12.342 |
| NumPy | 0.796409 | 244.944 | 48.471 |
| Numba | 0.452751 | 430.868 | 21.178 |
| Rust | 0.288974 | 675.063 | 157.472 |

Raw accounting also reproduced full baseline wall **3,444.029 s**, CPU **11,849.978 s**, and packed Rust wall **15.281 s** for all 372 × 1,000. Stored solo runs had one active scheduled job; full runs had four. `mock_hpc.py:30–48,55–59,73–108` schedules slots and uses `wait4` for user/system/peak RSS. It does not pin cores or enforce LSF memory/wall directives, and cannot show that no other users or processes were active. Peak is the OS-reported job RSS, not simultaneous process-tree or cluster-wide memory.

| Task | Baseline fresh 20: bootstrap stage s / rep | Saved solo 100: s / rep | Saved full 1000: s / rep | Fresh 100 analysis s: direct / Numba / Rust |
|---|---:|---:|---:|---:|
| `hl_i01_g15_c01` | 0.02645 | 0.00877 | 0.015268 | 0.260 / 0.00759 / 0.00261 |
| `sj_i01_c01` | 0.07015 | 0.02595 | 0.035929 | 0.308 / 0.02471 / 0.01462 |
| `dummy` | 1.44160 | 0.66544 | 1.20071 | 0.734 / 0.06569 / 0.07966 |

Fresh one-process-at-a-time **20 vs 20** aggregate analysis ratios over the three tasks were **49.4×, 1,259×, 1,549×** for direct, Numba, Rust. Using stored baseline solo and fresh fast timings at **100 vs 100**, the corresponding ratios were **55.1×, 731×, 740×** (not a concurrent paired experiment). Individual same-count measured ratios varied widely; Rust was not always faster than Numba in the fresh trial. First-call overhead and different host load matter, especially on small jobs. Fresh `Rprof(event="cpu", interval=.01)` on dummy bootstrap gave 12.87 out of 14.15 sampled seconds in `crprep_fun` (**90.95% inclusive**); the stored profile reports **92.8%**. This is the locally patched/optimized derivative, not a call to the currently installed unpatched exported function.

Same input, seeds, successful replicate count, grid, and output work in the saved comparison; disk input/output are excluded by all analysis timers. Fast kernels legitimately avoid expansion, reuse prepared indices and multiplicity weights, evaluate at the fixed output grid, and in some arms select quantiles without full sorting. There are nevertheless asymmetries:

- `r/run_task.R:53–57` times a **second, redundant full point calculation** in addition to the one inside `MCC_boot_fast` (`:234`); fast arms reuse preparation. Solo redundant point time was **6.500 s of 195.076 s**. Using the stored bootstrap stage alone would change 675× to about **653×**.
- `report.py:53–55` excludes the hybrid `prepare` stage (`r/cb_hybrid_python.R:24–30`, `r/cb_hybrid_rust.R:22–28`), which mixes warm-up or library load with per-task `cb_check` and subject grouping. The R+Python solo analysis ratio includes **1.007 s**, but the raw `all` stage totals **64.603 s** including preparation/first use. Whole-job CPU is more actionable for many small jobs. Numba warm-up is explicitly outside analysis as well.
- The baseline validates weighted intervals and hazards and catches failures. The fast implementations do not run those same checks or preserve the default stop contract. No saved benchmark replicate failed, so this did not exclude rows or gain speed by skipping replicates on the published suite; it is not fair to claim identical behavior outside it.

### D/E · Derivation and counterexamples

For an order, write entry/exit as `a,x`. At exact times, `N(c)=#{a<c<=x}`. The independently derived forward factor is `1-C(c)/N(c)` at each censor time, and reverse factor `1-E(v)/#{a<=v<x}` at each entry time. At event time `t`, `G(t-)` multiplies forward factors at `c<t`, `H(t-)` multiplies reverse factors at `v>=t`. Subjects with a prior death at `x<t` contribute the ratio `G(t-)H(t-)/[G(x-)H(x-)]` to the weighted risk. This yields the per-order weighted KM CIF. `crprep` adds about `2.22e-13` to censor exits; `survival::aeqSurv` generally absorbs that shift at a failure tied with censoring. The failure therefore still counts in the censor denominator (**B**). Subtracting tied failures from this denominator (**A**) recovers dummy AJ to **2.45e-15** across the first-order curve. There were **253** censoring times with different denominators (279 censor records); the independently normalized rule-B product weights agree with patched weights to **1.066e-14**. Rule-B CIF from my risk sums ended at **0.64927937296909022**; first-order patched-versus-AJ difference was **1.892324e-05**.

For the entire summed burden, I compared fresh native `survfit` point curves on the union of grids. The largest per-task max absolute difference divided by that task's peak baseline was **0.006259%** dummy, **0.024087%** SJLIFE, **0.035801%** HL, and **0.148195%** on supplied half-year `e04_many_events` (absolute **0.005860603**). Fresh R direct AJ agrees with native AJ within **3.553e-15** across all 381; stored Rust AJ full plus fresh Rust AJ on the supplied edges gives the same bound.

**Not just exact ties:** the near-time normalization acts on all entries/exits in the censoring and reverse fits; expanded fast KM then uses *raw* times. With no exact failure/censor tie, `split_exit` ends **0.49090909** in the patched baseline vs **0.50000000** in AJ and all fast baseline arms. My independent estimator with coalescing recovers the patched answer; without coalescing both exact-time weight rules give 0.5. `close_entry` has no exact failure/censor tie either: survival AJ coalesces an entry with an exit, and ends **0.5**, versus **0.44444444** for Rust AJ and **0.4375** for the patched baseline. Ignoring the small jump-time shift, the final levels still differ. In the new exact-ties stress case the baseline and AJ end at **0.47957560** and **0.61538462** (difference **28.32%** of peak baseline). The reported effect sizes are descriptive, not bounds.

**Installed weight bug:** I also removed each of the two re-indexings *separately* in local function copies. Fix censoring alone: **0.70382268262866499**; fix truncation alone: **0.45243792965171492**; fix both: **0.64927937296898497**. Installed `summary.survfit` looks up and returns values in requested order (`findInterval` on `times`); the package re-indexes them as if they were returned in sorted order. The base-case substitutions at `MCCfunctions_Revised.R:20–36` remove that extra permutation. On the same seeded row permutation, patched CIF moved only **1.14e-13** versus **0.03604** installed. This confirms the dummy failure and cause on the tested package versions; it does not establish which older `survival` releases behaved differently.

### New adversarial cases · all seven arms, 20 draws

“R CLI” below means the baseline wrapper with `on_error="skip"`; a separate fresh R call used default `stop`. Differences are absolute. All synthetic inputs and per-arm console logs are under `~/cb-optimization-local/verify/adversarial/`.

| New case | R baseline and fast-arm outcomes |
|---|---|
| `entry_event`, `entry_censor` | All exact. The equality-at-entry adjustment is applied to censoring too; these also exercise common nonzero integer entry. |
| `two_tied_events`, `two_first_ids` | All exact, including duplicate same-subject events and two distinct numeric-like text subjects. |
| `numeric_like_interleaved` | All matched; max replicate roundoff **3.331e-16**. |
| `single_subject` | Baseline, both standalone Python arms and Rust exact. R direct, R+Python, R+Rust error `nsub >= 2L`. |
| `post_death_event` | All exact (end 1.0833333); none rejects a cause-1 record after the same subject's death. |
| `entry_exit_cross` | Baseline default stops at b=4. R CLI 15/20, entire failed rows NA. R direct/hybrids/Numba/Rust 15/20 with correct failed-row IDs but partial finite values in b=4 and 14. NumPy 16/20, incorrectly keeps b=4 and partially fills b=14. Comparable finite points/reps/limits equal. |
| `split_exit` | All 20 successful, same grid; **all six** fast arms differ by **0.00909091** point and **0.06666667** replicate; limits happened to match at 20. |
| `close_entry` | Default stops at b=1; R CLI **14/20** (fail 1,8,9,15,16,20); R direct/hybrids/Numba/Rust **19/20** (only b=20, partially nonfinite); NumPy **20/20**. All six point/finite-replicate max difference **0.02777778**; limits happened to match. |
| `tiny_interval` | Baseline errors `aeqSurv ... effective length 0`; all fast arms return finite results. No defined base-case value to compare. |
| `pre_entry` | All seven reject a subject whose records are both before entry in a relevant order. |
| `zero_entry_selected_order` | Baseline errors `incorrect length for 'group'`: delayed input globally, but the event-bearing order has all-zero entries and no `weight.trunc` column. All fast arms finite, end 0.5. |
| `nodelay_negatives` | R baseline finite (end 0.5). R direct/R+Rust/NumPy/Rust write Inf with 39 nonfinite replicate cells, reporting 20 successes. R+Python/Numba error division by zero. |
| `grid_collisions` | All exact; omitted point times 4 and 5 both map to grid index for 6 and add correctly in replicates. Full grid `[2,6,8]`. |
| `gaps_and_death` | Baseline errors nonfinite weights. R direct/R+Python error on empty interval assembly. NumPy/Numba return **empty grids and 20/20 success**; Rust/R+Rust return NaN point values and **7/20** success. Separately, Rust **AJ** panics `chunk size must be non-zero`; the Python AJ API reported success on an equivalent empty grid. |
| `quoted_id` | Only standalone Rust errors on a valid quoted CSV ID containing a comma. Other arms exact. |
| `whitespace_id` | Only standalone Rust silently merges two text IDs. End **1 vs 2/3**; max point/replicate/limit differences **1/3, 1, 2/3**. |
| `missing_time` | All reject NaN time. |
| `infinite_time` | Baseline errors in `cuminc`; all fast arms return a nonfinite grid time and claim 20 successes. |
| `heavy_exact_ties` | All baseline arms match within **6.662e-16**; AJ contrast above. |

## 2. Defects and doubtful points, ranked by importance

1. **High — Valid delayed-entry near-times give different answers.** Fast kernels form exact grids and exact-time hazards (`core.py:80–88,103–118`, `numba_kernel.py:51–89`, `kernel.rs:139–151,199–245`, `cb_direct.R:32–42,52–76`). They do not model the baseline's `survival::aeqSurv` inside `crprep`, or the AJ engine's canonical event times. Verified by `split_exit`, `close_entry`, and `tiny_interval`, including the independently fused and unfused estimators. `core.py:15–17` and `bench/report.py:436–439` overstate the exact-tie explanation.
2. **High — Comparator false passes.** `bench/compare.py:29–30,39–43,53–67,74–82,108–110` takes the smaller replicate count, can omit a missing reference task, never verifies replicate columns against the grid, does ordinary numeric time equality, ignores nonfinite values improperly, drops whole NaN-containing rows, and gates on relative point/replicate error but **not CI error**. Tested isolated fixtures: nonfinite point/shared Inf, missing reference, 99.9 limit error, signed-zero difference, matched all-NaN replicates, and one-column replicate data broadcasting against two columns: **all exit 0** with `--fail-above 1e-9`. `report.py:36–56,366–373,410–416` can quietly sum incomplete logs or inherit omitted cases and label numeric zero “last bit.” None of these defects hid a discrepancy in the supplied saved tasks I independently checked.
3. **High — Zero denominators report inconsistent failure and may return plausible numbers.** `core.py:114–129` uses `w2/0 → Inf` then may yield zero hazard where Numba/R/Rust substitute NaN (`numba_kernel.py:81–89`, `cb_direct.R:69–74`, `kernel.rs:234–245`). `entry_exit_cross`, `close_entry` establish failure-policy and array mismatches beyond ordinary rounding. `gaps_and_death` demonstrates successful EMPTY Python results, Rust nonfinite point and a separate AJ panic (`kernel.rs:282–305,314`). The baseline explicitly validates the weighted intervals and aborts by default (`MCCfunctions_Revised.R:85–107,253–258`); the benchmark wrapper skips failed curves. NaN-only filtering in `core.py:158–166`, `kernel.rs:312–317`, `cb_common.R:31–42` leaves Inf undetected, as `nodelay_negatives` and `infinite_time` show.
4. **High — Rust reader can silently change the number of subjects.** `rust/src/main.rs:25–38` splits commas and trims spaces/quotes without CSV semantics. `quoted_id` fails loudly; `whitespace_id` changes the point estimate by 0.3333. R+Rust does not use this reader and passes both tests.
5. **Medium — Single-subject bootstrap is rejected in the three fast R frontends.** `r/cb_common.R:10–18`; reproducible on a text ID that authoritative R and the standalone fast arms handle. The special R numeric singleton issue is separate (`MCCfunctions_Revised.R:236–252`).
6. **Medium — Python direct API does not validate weight dimensions or integer causes before casting.** `api.py:50–56`, `core.py:41–49`, `numba_kernel.py:8,36–46`. Safe probes: a three-subject input with two weight columns raised in NumPy but silently computed in Numba, and cause `1.9` was treated as an event by both Python APIs. Excess columns could index outside prepared arrays in Numba; not exercised. R `cb_check` does validate allowed causes. Python's RNG uses a shared module generator (`rrandom.py:21–34`); a two-worker stress probe showed **0/120** ordered-stream mismatches, not a thread-safety proof.
7. **Medium — Baseline has its own unsupported inputs.** `MCCfunctions_Revised.R:126,155–162` chooses delayed entry at whole-input level, but package `crprep` omits reverse weights when an individual order has zero entries; `weighted_KM_fast:84,92` then errors (`zero_entry_selected_order`). Disjoint intervals and near-tie collapsed intervals can also make base-case weights undefined; a fast numeric result then is not a mismatch to a defined estimate. Neither baseline nor fast arms validate allowed event histories (`:130–154`, and corresponding preparation loops); `post_death_event` was accepted identically.
8. **Low / scale and public API limits — Unchecked indexes and products.** `kernel.rs:79–124` assumes dense subject groups in its public API; CLI/hybrid constructs dense groups, but gaps can underflow record indexing. `kernel.rs:142,159,172` uses `u32` indices, `numba_kernel.py:101–102` uses signed `int32`, and `cb_hybrid_rust.R:31–35` computes a buffer length with R integer multiplication. Rust CLI `main.rs:66,93` narrows seed offset or multiplies allocation dimensions without explicit range checks. These are static findings, not observed benchmark overflows. The observed empty-grid zero-chunk panic is separate. `w==0` and empty **orders with no events** worked on supplied and adversarial data; the failure is an empty **grid after preparing event-bearing orders**. Per-order positions/collisions worked in `grid_collisions`; no observed index error on conforming inputs.
9. **Low — Timing and framing.** Redundant baseline point work and hybrid timing classification above; `mock_hpc.py` is a scheduler stand-in, not isolation. The edge **absolute** tolerance in claim A was a relative column in `results/reproducibility-report.md:43–48`. The stated 93% is a measured profile on a particular input, not a universal decomposition.

**Rust thread safety:** `kernel.rs:283–308` uses independent sampler/scratch state and disjoint mutable output chunks; each seed depends on the global replicate index. Fresh `--threads 1,2,8` runs (`nboot=4`, so 8 clamps to at most 4 workers) produced byte-identical CSV and binary output for dummy, `sj_i01_c19`, and `grid_collisions`. The pre-existing genuine 1-, 2-, 4-, and 8-thread runs (dummy, **10,000** reps each) were also byte-identical for curve and replicate files. I did not start a fresh eight-worker run due to the four-core limit.

## 3. Repeat commands and scope limits

Run from the project root. Test scripts and detailed logs remain in the local verification folder; they were not added to the project. No software was installed. No stored benchmark run or existing project file was overwritten.

```bash
source bench/env.sh
V="$CB_LOCAL/verify"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONPYCACHEPREFIX="$V/pycache" NUMBA_CACHE_DIR="$V/numba-cache"
set -o pipefail

# Independent reconstruction was run before inspecting the fast kernels.
Rscript "$V/fresh.R" | tee "$V/fresh-point.log"
Rscript "$V/independent.R" | tee "$V/independent.log"
Rscript "$V/fresh.R" dummy sj_i01_c01 hl_i01_g15_c01 sj_i01_c19 hl_i01_g15_c04 \
  e01_example e02_nodelay_ties e03_ties_whole_years e04_many_events e05_no_competing \
  e06_all_die e07_no_events e08_one_event e09_rare | tee "$V/fresh-bootstrap.log"
python "$V/compare_saved.py" | tee "$V/saved.log"
python "$V/worst.py" | tee "$V/worst.log"
Rscript "$V/worst.R" | tee -a "$V/worst.log"
cmp r/MCCfunctions_Revised.R "$HOME/Downloads/MCCfunctions_Revised.R"
shasum -a 256 r/MCCfunctions_Revised.R "$HOME/Downloads/MCCfunctions_Revised.R"

mkdir -p "$V/draws"
Rscript "$V/draws.R"
rustc --edition=2021 -O --extern "cbkernel=$CARGO_TARGET_DIR/release/libcbkernel.rlib" \
  -L "dependency=$CARGO_TARGET_DIR/release/deps" "$V/draws.rs" -o "$V/draws/check"
"$V/draws/check" "$V/draws"
python "$V/draws.py" | tee "$V/draws.log"

# Run timings/profiling without other verification jobs running.
python "$V/timing.py" | tee "$V/timing.log"
Rscript "$V/profile.R" | tee "$V/profile.log"
python "$V/log_audit.py" | tee "$V/log-audit.log"
python "$V/comparator_trap.py" | tee "$V/comparator-trap.log"

# The harness prints/records exact commands from bench/arms.py, one TSV per run.
python "$V/adversarial.py" | tee "$V/adversarial.log"
Rscript "$V/adversarial-default.R" | tee "$V/adversarial-default.log"
python "$V/adversarial.py" threads | tee "$V/threads.log"
python "$V/api_audit.py" | tee "$V/api-audit.log"
python "$V/edge_summary.py" | tee "$V/edge-summary.log"

Rscript "$V/tie.R" | tee "$V/tie.log"
"$CB_RUST_BIN" --list "$V/edge-aj/tasks.tsv" --nboot 20 --estimator aj
"$CB_RUST_BIN" --list "$V/adversarial/rust_aj/tasks.tsv" --nboot 20 --estimator aj
Rscript "$V/tie-extra.R" | tee "$V/tie-extra.log"
Rscript "$V/direct-aj.R"
python "$V/aj_audit.py" | tee "$V/aj-audit.log"
```

**Not checked:** the full baseline was not rerun; only the listed fresh points and bootstraps and two exact worst-seed replays were run. There is only one supplied dummy task. I did not run fresh eight-worker Rust, rebuild the Rust release, attest historical executable hashes, assert system-wide idleness, exercise integer-limit allocations, reproduce the original papers, run on actual LSF, test old versions of the R packages, or verify unsupported `grid="union"` / `type="MCC"`. AJ verification was of point curves, not an independent AJ bootstrap of all 381 tasks. I did not execute `bench/report.py` against the project because it would overwrite the existing reports; I read its logic and independently recalculated the relevant figures from raw outputs/logs.
