#!/bin/bash
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
set -euo pipefail
/home/csimmon2/anaconda3/envs/fmri/bin/python -u /user_data/csimmon2/git_repos/sym_pt/sandbox/grid_li_indep_v3_12-8_2026-12-28.py run $SLURM_ARRAY_TASK_ID
