#!/bin/bash
# Check a fast arm against the R base case on a few tasks of a data set, before trusting it on that data.
#
#   bash bench/spot_check.sh WORKLOAD [ARM] [TASKS] [REPLICATES]
#
#   WORKLOAD    a folder of tasks in data/workloads (for new data: write tasks.csv and inputs/ in the same shape)
#   ARM         rust (default), python_numba, python_numpy, r_direct, r_rust, r_python
#   TASKS       the first TASKS tasks are checked (default 10)
#   REPLICATES  bootstrap replicates (default 100: the base case takes about 0.03 to 1.2 s per replicate)
#
# Why this exists: the fast arms use the times as given, whereas the base case reads them through
# survival::survfit, which treats times that are close but not equal as equal, and the base case applies this
# to every bootstrap resample. The arms warn when the full data hold such times, but the warning is not a
# proof (see the appendix). A run of the base case on a few tasks is. The exit code is 1 unless every task
# agrees to a relative 1e-9 and the same replicates failed.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
WORKLOAD="${1:?usage: spot_check.sh WORKLOAD [ARM] [TASKS] [REPLICATES]}"
ARM="${2:-rust}"
TASKS="${3:-10}"
NBOOT="${4:-100}"
RUN="spot_$$"
for a in r_baseline "$ARM"; do
  python "$CB_ROOT/bench/make_jobs.py" "${RUN}_$a" --arm "$a" --workload "$WORKLOAD" --nboot "$NBOOT" --first-tasks "$TASKS" > /dev/null
  (cd "$CB_RUNS/${RUN}_$a" && python "$CB_ROOT/bench/mock_hpc.py" bsub jobs.lsf --slots 4 | tail -1)
done
status=0
python "$CB_ROOT/bench/compare.py" "${RUN}_$ARM" "${RUN}_r_baseline" --fail-above 1e-9 || status=$?
grep -h -o '"near_ties": *[0-9]*' "$CB_RUNS/${RUN}_$ARM"/out/*.time.json | sort | uniq -c | sed 's/^/  tasks by near_ties: /'
rm -rf "$CB_RUNS/${RUN}_r_baseline" "$CB_RUNS/${RUN}_$ARM"
exit $status
