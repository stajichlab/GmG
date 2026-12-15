#!/bin/bash
# Submit a GmG job script with the partition and run folder from env.sh instead of the script's own #SBATCH lines.
#
#   scripts/hpcc/submit.sh [sbatch options] scripts/hpcc/23_truth_run.sbatch
#   GMG_PARTITION=epyc GR=$HOME/projects/GmG/runs/test scripts/hpcc/submit.sh --array=0-3 scripts/hpcc/02_sketch.sbatch
#
# Options given on the sbatch command line override the script's #SBATCH lines, so this adds `-p "$GMG_PARTITION"` and,
# when GR is not the shared folder, `-o "$GR/logs/%x.%j.log"` (the scripts' #SBATCH -o lines name the shared logs folder).
# Options you pass come after these and win. The environment (GR, GMG_PARTITION, ...) is passed to the job by sbatch.
# GMG_SUBMIT_DRYRUN=1 prints the sbatch command instead of running it.
set -eu
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$here/env.sh"
args=(-p "$GMG_PARTITION")
if [ "$GR" != "$GMG_SHARED_RUNS" ]; then
    [ -n "${GMG_SUBMIT_DRYRUN:-}" ] || mkdir -p "$GR/logs"
    args+=(-o "$GR/logs/%x.%j.log")
fi
if [ -n "${GMG_SUBMIT_DRYRUN:-}" ]; then
    echo sbatch "${args[@]}" "$@"
else
    exec sbatch "${args[@]}" "$@"
fi
