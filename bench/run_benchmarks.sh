#!/bin/bash
# The whole benchmark, step by step, through the mock scheduler.
#
#   bash bench/run_benchmarks.sh STEP [STEP ...]
#
#   edge     the edge cases, every arm, 200 replicates
#   check    compare every fast arm with the base case on the edge cases; stops if one differs by more
#            than 1e-9 (relative). Run after edge: a quick test after any change to the code
#   base     the R base case on dummy, sjlife and hl, 1,000 replicates, one task per job   (about 45 minutes)
#   fast     the six fast arms on the same tasks, one task per job
#   packed   the six fast arms, all tasks in one job on one core
#   aj       the Rust arm with estimator = "aj"
#   scale    the R base case and the R direct arm on the first 16 hl tasks, with 1, 2, 4 and 8 slots
#   solo     every arm on dummy, 16 sjlife and 16 hl tasks, 100 replicates, one job at a time with nothing
#            else running: the comparison without jobs slowing each other
#   threads  the Rust arm on the dummy data with 10,000 replicates, 1, 2, 4 and 8 cores in one job
#   engine   the base case's two engines (fast and survfit) on dummy and sjlife, 100 replicates
#   report   build the reports
#
# SLOTS (default 4) is the number of jobs the mock scheduler runs at a time in base, fast, aj and edge.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
SLOTS="${SLOTS:-4}"
FAST="r_direct r_python r_rust python_numpy python_numba rust"

submit() {            # submit RUN SLOTS make_jobs-arguments...
  local run="$1" slots="$2"; shift 2
  python "$CB_ROOT/bench/make_jobs.py" "$run" "$@"
  (cd "$CB_RUNS/$run" && python "$CB_ROOT/bench/mock_hpc.py" bsub jobs.lsf --slots "$slots")
}

for step in "$@"; do
  case "$step" in
    edge)    for arm in r_baseline $FAST; do submit "edge_$arm" "$SLOTS" --arm "$arm" --workload edge --nboot 200; done ;;
    check)   for arm in $FAST; do python "$CB_ROOT/bench/compare.py" "edge_$arm" edge_r_baseline --fail-above 1e-9; done ;;
    base)    submit full_r_baseline "$SLOTS" --arm r_baseline --workload dummy sjlife hl --nboot 1000 ;;
    fast)    for arm in $FAST; do submit "full_$arm" "$SLOTS" --arm "$arm" --workload dummy sjlife hl --nboot 1000; done ;;
    packed)  for arm in $FAST; do submit "packed_$arm" 1 --arm "$arm" --workload dummy sjlife hl --nboot 1000 --tasks-per-job 100000; done ;;
    aj)      submit aj_rust "$SLOTS" --arm rust --workload dummy sjlife hl --nboot 1000 --estimator aj ;;
    scale)   for arm in r_baseline r_direct; do for s in 1 2 4 8; do
               submit "scale_${arm}_s$s" "$s" --arm "$arm" --workload hl --first-tasks 16 --nboot 1000; done; done ;;
    solo)    for arm in r_baseline $FAST; do
               submit "solo_$arm" 1 --arm "$arm" --workload dummy sjlife hl --first-tasks 16 --nboot 100; done ;;
    threads) for c in 1 2 4 8; do submit "threads_rust_c$c" 8 --arm rust --workload dummy --nboot 10000 --cores "$c"; done ;;
    engine)  for arm in r_baseline r_survfit; do submit "engine_$arm" "$SLOTS" --arm "$arm" --workload dummy sjlife --nboot 100; done ;;
    report)  python "$CB_ROOT/bench/report.py" ;;
    *)       echo "unknown step: $step" >&2; exit 2 ;;
  esac
done
