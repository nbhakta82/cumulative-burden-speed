#!/bin/bash
# Prepare a run and submit it to LSF, on the cluster (not the mock scheduler):
#
#     bash bench/hpc/submit.sh RUN make_jobs.py-arguments...
#
# For example:  bash bench/hpc/submit.sh edge_rust --arm rust --workload edge --nboot 200
# The queue is $CB_QUEUE (default short, which has a 30-minute limit; use standard for long runs).
# The job's folder is $CB_RUNS/RUN (default: local/runs/RUN, under the folder that holds project/).
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../env.sh"
RUN="$1"; shift
python "$CB_ROOT/bench/make_jobs.py" "$RUN" --queue "${CB_QUEUE:-short}" "$@"
cd "$CB_RUNS/$RUN"
bsub < jobs.lsf
