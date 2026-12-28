#!/usr/bin/env python3
"""
rerun_prepare_lx_v2.py - the rerun's designs and job scripts for LX (sub-137 ses-01) only.

Imports rerun_prepare_v3.py and uses it UNCHANGED: the five design changes (smoothing 0,
MELODIC off, registration off, contrast 20 = Words - Face, output -> loc_rerun), its checks
on the record's designs (19 contrasts, smooth 4.0, 5 EVs with derivatives, 19-cope
HighLevel), its no-overwrite stops, the session script (copies the record registration in,
runs HighLevel, touches RERUN_DONE) and submit_all.sh. v3's __main__ is not used.

Set here instead of in v3:
  session  sub-137 ses-01 only (v3: every session in the record's harmonized files; no LX)
  NEW      /user_data/csimmon2/sym_pt_rerun, the existing rerun tree (v3: <root>/sym_pt_rerun)
  OUT      sandbox/rerun_lx/ (v3: sandbox/rerun/, which holds the full rerun's files)
  space    15 GB free at NEW (v3: 300 GB for all sessions; the rerun used ~344 GB for 70)
  jobs     --partition=gpu added to v3's request (v3: default partition cpu, full on 2026-12-18);
           memory, time and CPUs unchanged (16G, 1 day, 1 CPU). No GPU is requested.
Added: OUT must not exist yet (v3's write() would overwrite submit_*.sh and manifest.csv in
an existing OUT without jobs/), and each run's 4D input, EV files and confound file (if used)
must exist. submit_test.sh is written too but submits nothing (v3's test session is sub-008).

Usage (fmri env), from /user_data/csimmon2/git_repos/sym_pt/sandbox:
    python rerun_prepare_lx_v2.py          # 1. plan only, writes nothing
    python rerun_prepare_lx_v2.py write    # 2. .fsf files under NEW/sub-137, scripts in rerun_lx/
    bash rerun_lx/submit_all.sh            # 3. 4 first levels, then the session step (afterok)
"""
import argparse
import os
import re
import shutil
import sys
from pathlib import Path

sys.dont_write_bytecode = True       # importing v3 must not write __pycache__ into the repo
import rerun_prepare_v3 as rp        # noqa: E402  (same folder)

LX      = ('sub-137', 1)
NEW     = Path('/user_data/csimmon2/sym_pt_rerun')
OUT     = rp.REPO / 'sandbox' / 'rerun_lx'
NEED_GB = 15
JOBS    = '--partition=gpu ' + rp.SBATCH  # '--partition=gpu --nodes=1 ... --mem=16G --time=1-00:00:00'


def missing_inputs(text):
    """Files one first-level design makes FEAT read that are not there."""
    def found(p, ext=('',)):
        return bool(p) and any(os.path.exists(p + e) for e in ext)
    miss = []
    data = rp.feat_files(text).get(1)
    if not found(data, ('', '.nii.gz', '.nii')):
        miss.append(f'4D input {data}')
    for i in range(1, int(rp.get(text, 'evs_orig')) + 1):
        if rp.get(text, f'shape{i}') in ('2', '3') and not found(rp.get(text, f'custom{i}')):
            miss.append(f'EV {i} file {rp.get(text, f"custom{i}")}')
    if rp.get(text, 'confoundevs') == '1':
        m = re.search(r'^set confoundev_files\(1\) "([^"]*)"', text, re.M)
        if not found(m.group(1) if m else None):
            miss.append(f'confound file {m.group(1) if m else None}')
    return miss


def main(mode):
    if not NEW.is_dir() or not os.access(NEW, os.W_OK):
        sys.exit(f'STOP: {NEW} is not an existing folder you can write to')
    n, s = NEW.resolve(), rp.S.resolve()
    if n == s or s in n.parents:                  # not a string prefix: sym_pt_rerun is a sibling
        sys.exit(f'STOP: {NEW} is inside the record tree {rp.S}')
    free_gb = shutil.disk_usage(NEW).free / 1e9
    print(f'rerun tree: {NEW}   free there: {free_gb:,.0f} GB   need: ~{NEED_GB} GB')
    if free_gb < NEED_GB:
        sys.exit('STOP: not enough free space at the rerun tree')

    rp.NEW, rp.OUT, rp.SBATCH = NEW, OUT, JOBS
    rp.sessions_of_record = lambda: [LX]
    todo, problems = rp.plan()
    if OUT.exists():
        problems.append(f'{OUT} already exists')
    for t in todo:
        for r in t['runs']:
            problems += [f'{t["sub"]} ses-{t["ses"]:02d} {r["run"]}: missing {m}'
                         for m in missing_inputs(r['text'])]

    print(f'sessions ready: {len(todo)}   runs: {sum(len(t["runs"]) for t in todo)}   '
          f'problems: {len(problems)}')
    for p in problems:
        print('  PROBLEM', p)
    for t in todo:
        print(f'{t["sub"]} ses-{t["ses"]:02d} -> {t["dst"]}   anchor ses-{t["anchor"]:02d}, '
              f'links: {t["links"]}')
        for r in t['runs']:
            print(f'  {r["run"]}: registration from {r["reg_src"]}')
        rp.show_diff(t['runs'][0]['old_text'], t['runs'][0]['text'], f'{t["runs"][0]["run"]} first level')
        rp.show_diff(t['hl_old'], t['hl_text'], 'HighLevel')

    if mode == 'write':
        if problems or len(todo) != 1:
            sys.exit('STOP: fix the problems above first; nothing written')
        rp.write(todo)
    else:
        print('\nplan only; nothing written. Run with "write" to create the files.')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', nargs='?', default='plan', choices=['plan', 'write'])
    main(ap.parse_args().mode)
