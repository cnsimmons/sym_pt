#!/usr/bin/env python3
"""
grid_lx_12-8_2026-12-25.py - Tables 2 and 4 (V3's grid: does the group x category difference scale
with how lateralized each category is?) for the 11/8 and 12/8 cohorts on new20: without and with LX.

Imports sandbox/rerun_grid_v2.py UNCHANGED (md5 3d467cd817be091dabb1d42cca591365) and uses its own
run() and collect(). run() runs pipeline/4_analyses/04_marlene_grid.py unchanged (md5
ba18961fe533b3542d07b69fe99a35c9) with its defaults (age cap 23, roi-set primary_strict, 5000
permutations, seed 0) and its own cohort file (pipeline/4_analyses/grid_cohort.py: 017, 027, 084).
Set from outside:
  inputs   rerun_harmonize/new20 (11/8, without LX) and new20lx (12/8, with LX)
  cohort   the 11/8 patient exclusions (010 075 076 078 082) added to the grid's own, the way
           rerun_grid adds sub-010 for its A1 runs. The age cap removes 091 095 096.
  outputs  sandbox/rerun_grid_12-8_2026-12-25/. collect also reads the record run
           (rerun_grid/grid_P0_record__A0_record.csv, through a link) only to pick the
           specifications that reproduce V3, as it always does, and prints it as a column.
Jobs are written here, not by rerun_grid's submit(), which would run its own four runs.
plan also checks the grid's session rule (controls' first, patients' last session) against the
stats' EXCLUDE_SES, and the cohort counts after the age cap.

  python grid_lx_12-8_2026-12-25.py plan       checks; writes nothing
  python grid_lx_12-8_2026-12-25.py write      folder, link to the record run, job scripts
  PART=gpu bash rerun_grid_12-8_2026-12-25/submit_grid.sh     (PART=cpu if sinfo shows room)
  python grid_lx_12-8_2026-12-25.py collect    Tables 2 and 4: record (V3 check), 11/8, 12/8
  (python grid_lx_12-8_2026-12-25.py run INDEX   is what each job runs)
"""
import importlib.util
import sys
from pathlib import Path

sys.dont_write_bytecode = True
SB = Path('/user_data/csimmon2/git_repos/sym_pt/sandbox')
HZ = SB / 'rerun_harmonize'
OUT = SB / 'rerun_grid_12-8_2026-12-25'
REC_RUN = SB / 'rerun_grid' / 'grid_P0_record__A0_record.csv'
INFO = Path('/user_data/csimmon2/git_repos/sym_pt/pipeline/sub_info.csv')
PT_EXCL = {'sub-010', 'sub-075', 'sub-076', 'sub-078', 'sub-082'}
EXCLUDE_SES = [('sub-108', 2), ('sub-092', 2), ('sub-101', 2), ('sub-098', 2)]   # the stats' (notebook cell 2)
EXPECT = {'P2_11-8': (36, 11, 8), 'P2_12-8': (36, 12, 8)}                       # controls, LH-, RH-intact
COMMON = '--nodes=1 --ntasks=1 --cpus-per-task=1'


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


G = load(SB / 'rerun_grid_v2.py', 'rerun_grid_v2')
G.OUT = OUT
G.VERSIONS = {'P2_11-8': (HZ / 'new20' / 'univariate_v1_harmonized_sqrt.csv', HZ / 'new20' / 'rsa_v1_harmonized.csv'),
              'P2_12-8': (HZ / 'new20lx' / 'univariate_v1_harmonized_sqrt.csv', HZ / 'new20lx' / 'rsa_v1_harmonized.csv')}
G.EXTRA = {'A0_record': set(), 'pt_excl': PT_EXCL}
JOB_RUNS = [('P2_11-8', 'pt_excl'), ('P2_12-8', 'pt_excl')]
G.RUNS = list(JOB_RUNS)


def plan():
    import pandas as pd
    need = [G.GRID, G.GRID.parent / 'grid_cohort.py', REC_RUN, INFO] + [p for v in G.VERSIONS.values() for p in v]
    miss = [str(p) for p in need if not Path(p).exists()]
    print('inputs:', 'all present' if not miss else 'MISSING:\n  ' + '\n  '.join(miss))
    if miss:
        print('STOP'); return False
    excl = set(load(G.GRID.parent / 'grid_cohort.py', 'grid_cohort_plan').EXCLUDE) | PT_EXCL
    print(f'grid exclusions: {sorted(excl)} (+ age cap 23)')
    info = pd.read_csv(INFO)
    info['session'] = info['ses'].str.replace('ses-', '', regex=False).astype(int)
    age = info.set_index(['sub', 'session'])['age']
    bad = []
    for v, (uni, _) in G.VERSIONS.items():
        d = pd.read_csv(uni, usecols=['subject_id', 'session', 'group', 'intact_hemi']).drop_duplicates()
        d['session'] = d['session'].astype(int)
        d = d[~d['subject_id'].isin(excl)]
        pick = []
        for grp, rule in (('control', 'min'), ('OTC', 'max')):
            x = d[d['group'] == grp]
            s = x.groupby('subject_id')['session'].agg(rule)
            pick += [(sid, int(ses), grp, x[x.subject_id == sid]['intact_hemi'].iloc[0]) for sid, ses in s.items()]
            multi = sorted(x.groupby('subject_id')['session'].nunique().loc[lambda n: n > 1].index)
            if multi:
                print(f'  {v}: {grp} with more than one session (grid takes the {rule}): {multi}')
        clash = sorted((sid, ses) for sid, ses, _, _ in pick if (sid, ses) in EXCLUDE_SES)
        kept = [(sid, g, h) for sid, ses, g, h in pick if age.get((sid, ses), float('nan')) <= 23.0]
        n = (sum(g == 'control' for _, g, _ in kept), sum(g == 'OTC' and h == 'left' for _, g, h in kept),
             sum(g == 'OTC' and h == 'right' for _, g, h in kept))
        print(f'{v}: after exclusions and the age cap {n[0]} controls, {n[1]} LH-intact, {n[2]} RH-intact '
              f'(expected {EXPECT[v][0]}/{EXPECT[v][1]}/{EXPECT[v][2]}); sessions the stats drop: {clash or "none"}')
        if clash:
            bad.append(f'{v}: the grid would use sessions the stats drop: {clash}')
        if n != EXPECT[v]:
            bad.append(f'{v}: cohort {n}, expected {EXPECT[v]}')
    print(f'output folder: {OUT} ' + ('EXISTS (write will refuse)' if OUT.exists() else '(not made yet)'))
    print('PLAN OK, nothing written' if not bad else 'STOP:\n  ' + '\n  '.join(bad))
    return not bad


def write():
    if not plan():
        sys.exit('STOP: nothing written')
    if OUT.exists():
        sys.exit(f'STOP, would overwrite: {OUT} exists')
    (OUT / 'logs').mkdir(parents=True)
    (OUT / REC_RUN.name).symlink_to(REC_RUN)
    me = Path(__file__).resolve()
    sh = OUT / 'grid_task.sh'
    sh.write_text('#!/bin/bash\nexport OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1\nset -euo pipefail\n'
                  f'{sys.executable} -u {me} run $SLURM_ARRAY_TASK_ID\n')
    sub = OUT / 'submit_grid.sh'
    sub.write_text('#!/bin/bash\nset -uo pipefail\nP=${PART:-cpu}\n'
                   'if squeue -u "${USER:-$(whoami)}" -h -o %j | grep -qx grid_lx; then echo "STOP: grid_lx jobs already queued"; exit 1; fi\n'
                   f'A=$(sbatch --parsable -p $P --array=0-{len(JOB_RUNS) - 1} --job-name=grid_lx {COMMON} --mem=4G --time=06:00:00 '
                   f'--output={OUT}/logs/grid_%a.out --error={OUT}/logs/grid_%a.err {sh}) || exit 1\n'
                   f'echo "partition $P: grid array ${{A%%;*}}, {len(JOB_RUNS)} runs: {", ".join(f"{v} x {c}" for v, c in JOB_RUNS)}"\n')
    for p in (sh, sub):
        p.chmod(0o755)
    print(f'wrote {sub}, {sh.name}, and the link {REC_RUN.name} -> {REC_RUN}')


def run(i):
    v, c = JOB_RUNS[i]
    out = OUT / f'grid_{v}__{c}.csv'
    if out.exists():
        sys.exit(f'STOP: {out} exists; this run has already been done')
    G.run(i)                                   # rerun_grid's own run(): the grid script, unchanged


def collect():
    G.RUNS = [('P0_record', 'A0_record')] + JOB_RUNS
    G.collect()                                # rerun_grid's own collect(): V3 specs, signs, tables


if __name__ == '__main__':
    step = sys.argv[1] if len(sys.argv) > 1 else ''
    if step == 'plan':
        sys.exit(0 if plan() else 1)
    elif step == 'write':
        write()
    elif step == 'collect':
        collect()
    elif step == 'run' and len(sys.argv) > 2:
        run(int(sys.argv[2]))
    else:
        sys.exit(__doc__)
