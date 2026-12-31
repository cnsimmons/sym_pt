#!/bin/bash
set -uo pipefail
P=${PART:-cpu}
if squeue -u "${USER:-$(whoami)}" -h -o %j | grep -qx grid_lii3; then echo "STOP: grid_lii3 jobs already queued"; exit 1; fi
A=$(sbatch --parsable -p $P --array=0-0 --job-name=grid_lii3 --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=4G --time=06:00:00 --output=/user_data/csimmon2/git_repos/sym_pt/sandbox/rerun_grid_allcat_12-8_2026-12-31/logs/grid_%a.out --error=/user_data/csimmon2/git_repos/sym_pt/sandbox/rerun_grid_allcat_12-8_2026-12-31/logs/grid_%a.err /user_data/csimmon2/git_repos/sym_pt/sandbox/rerun_grid_allcat_12-8_2026-12-31/grid_task.sh) || exit 1
echo "partition $P: grid array ${A%%;*}, 1 run(s)"
