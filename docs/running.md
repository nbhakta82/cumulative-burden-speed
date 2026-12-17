# Running the project

How to set up the tools, rerun the benchmark and tests, use the stand-in scheduler, and run on the St. Jude cluster.

## Set-up and rerun

```bash
bash bench/setup_env.sh                       # once: R 4.5.3, Python 3.12, Rust, in ~/cb-optimization-local
source bench/env.sh
python data/build_test_data.py                # the test tasks, from the dummy data and the cohort files
bash bench/run_benchmarks.sh edge check       # every arm on the edge cases, then pass or fail (1 minute)
python tests/test_compare.py                  # the comparison tool itself: must pass good runs and fail bad ones
python tests/test_robustness.py               # every arm on 35 inputs that break assumptions (2 minutes)
bash bench/spot_check.sh hl rust 10           # new data: the base case against a fast arm on 10 tasks
bash bench/run_benchmarks.sh base             # the R base case on all tasks (about an hour)
bash bench/run_benchmarks.sh fast packed aj solo threads engine scale report
python bench/build_documents.py               # summary, appendix and code file in docs/, as Markdown, Word and PDF
```

`bash bench/run_benchmarks.sh edge check` is the test to run after any change to the code.
`environment.yml` lists the software; `bench/setup_env.sh` builds it without a password and without installing anything system-wide.

Tools (R, Python, Rust) and the raw outputs of the runs (2.5 GB) are kept outside the project folder, in
`~/cb-optimization-local/`. The reports in `results/` can be rebuilt from the runs there (`bench/report.py`).

## Checks that are not tests

| Script | What it shows |
|---|---|
| `Rscript checks/check_tie_rule.R [input.csv]` | The R code's tie rule against Aalen-Johansen on one data set (default: the dummy data) |
| `Rscript checks/check_aj.R --list FILE --out results.csv` | Estimator `aj` against `survival::survfit` |
| `python checks/check_estimators.py > results/reproducibility/estimator_check.txt` | The sum of cumulative incidences against equation 3 of Dong et al. (2015) |

## Test data

`data/build_test_data.py` states the rules. In short: `dummy` is the dummy data supplied with the R code;
`edge` is nine small made-up data sets; `robust` is 35 small inputs that break assumptions (11 of them are files in
`data/synthetic/`); `hl` is the 670 Hodgkin lymphoma survivors of the 2016 paper (events from `hlcard15` and
`hlcard35`, donors from `finala1` to `finala10`); `sjlife` is the 5,522 survivors of the 2017 paper with the 21
conditions in `impute1`. Subject identifiers are replaced by 1, 2, 3, ... in the task files. The cohort-derived task files are
deidentified patient-level data, are written to `data/workloads/`, and are never committed to the repository.

## The stand-in scheduler, and the real cluster

`bench/make_jobs.py` writes an LSF array job (`jobs.lsf`, with `#BSUB` lines) for one arm and a set of tasks.
`bench/mock_hpc.py bsub jobs.lsf --slots N` runs that script on this computer as LSF would: one run per array
index, with `LSB_JOBINDEX` set, at most N at a time, the others waiting. It records for each job the time on the
clock, the CPU time and the most memory held, and ends each job's output file with a summary like LSF's.

On the cluster the same script is submitted with `bsub < jobs.lsf` from the run's folder, after:

1. copying this folder and running `bash bench/setup_env.sh` there (or loading the cluster's R and Python
   modules and building the Rust kernel with `cargo build --release`);
2. running `bash bench/run_benchmarks.sh edge check` on a compute node, because a compute node can differ from
   a laptop in its last digits;
3. choosing `--tasks-per-job` so that each job runs for minutes, not seconds.

### Run on the St. Jude cluster (16 December 2026)

LSF 10.1; login node RHEL 9, compute nodes RHEL 8. The project is in one folder (`project/` for the code, `local/`
for the tools), mode 700. The commands, from the folder that holds `project/` and with the SSH connection open:

```bash
bsub < project/bench/hpc/setup.lsf            # builds R, Python and Rust on a compute node (about 2 minutes)
bash project/bench/hpc/submit.sh full_rust --arm rust --workload dummy sjlife hl --nboot 1000   # a run as an array job
python project/bench/hpc/collect_acct.py full_rust   # LSF's job summaries into acct.csv, as the stand-in scheduler writes
bsub < project/bench/hpc/tests.lsf            # the comparison-tool tests and the robustness inputs, on a compute node
```

`CB_QUEUE` sets the queue (default `short`, which has a 30-minute limit per job: the slowest R task used 1,297 of
1,800 CPU seconds there; use `standard` for long jobs). The results are in `results/hpc/` and part E of the appendix.
All seven arms agree with the R code run on the cluster to a relative 1.5e-12; the Rust results are identical, number
for number, to those from the laptop; the robustness table is identical to the laptop's; no job failed.
