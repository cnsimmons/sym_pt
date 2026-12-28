#!/usr/bin/env python3
"""
peaks_wta_lx_2026-12-24.py - peak location and WTA with LX (sub-137) on the new20 maps: the
inputs Fig 4 and the 12/8 peak-location / WTA stats rows need.

Imports sandbox/rerun_peaks_wta.py UNCHANGED (md5 b71faf051f7f2b7fa1fceb0131947555) and runs
its own stage functions:
  mni    stage_mni: MNI copies the rerun tree still lacks (expected none: LX's were made 12-21).
         Stops instead if any other subject would get new files.
  wta    run_wta on the rerun tree (D_liu/verified/03_wta_analyses.py unchanged, record masks)
  peaks  run_peaks on the 12-21 extraction that has LX, rerun_extract/uni_lx20
         (D_liu/calc_peak_coords_mni.py unchanged)
Swapped from outside: its output folder, rerun_more -> rerun_more_lx (same file names, so the
12/8 notebook only changes RERUN_MORE), and the extraction CSV for peaks. rerun_more/ is only
read. Not run: its record checks (passed in Nov) and its stats (the 12/8 notebook runs them).

Checks: every non-LX row equals rerun_more's (wta_nosmooth.csv, peaks_P2_nosmooth_c20.csv),
and LX has rows.

  python peaks_wta_lx_2026-12-24.py plan     inputs and MNI copies still needed; writes nothing
  python peaks_wta_lx_2026-12-24.py run      mni, wta, peaks, then the checks
  python peaks_wta_lx_2026-12-24.py check    the checks only
"""
import importlib.util
import sys
from pathlib import Path

sys.dont_write_bytecode = True
REPO = Path('/user_data/csimmon2/git_repos/sym_pt')
SB = REPO / 'sandbox'
OLD, NEWOUT = SB / 'rerun_more', SB / 'rerun_more_lx'
EXTRACT = SB / 'rerun_extract' / 'uni_lx20' / 'univariate_v1.csv'
LX = 'sub-137'
FILES = {'wta_nosmooth.csv': 'KEYS_WTA', 'peaks_P2_nosmooth_c20.csv': 'KEYS_PEAK'}


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


P = load(SB / 'rerun_peaks_wta.py', 'rerun_peaks_wta')
P.OUT = NEWOUT                                   # its only output location (wta, peaks, logs)


def lx_rows(df):
    col = next((c for c in df.columns if df[c].astype(str).eq(LX).any()), None)
    return 0 if col is None else int((df[col] == LX).sum())


def plan():
    import pandas as pd
    need = [P.WTA_SCRIPT, P.PEAK_SCRIPT, P.NEW, EXTRACT] + [OLD / f for f in FILES]
    miss = [str(p) for p in need if not p.exists()]
    print('inputs:', 'all present' if not miss else 'MISSING:\n  ' + '\n  '.join(miss))
    todo = P.mni_targets()
    subs = sorted({s for s, *_ in todo})
    print(f'MNI copies still needed: {len(todo)} files' + (f', subjects {subs}' if subs else ''))
    other = [s for s in subs if s != LX]
    noa = sorted({str(a) for *_, a in todo if not a.exists()})
    if other:
        print(f'  STOP: run would write MNI copies for subjects other than LX: {other}')
    if noa:
        print('  MISSING anat2stand.mat:', ', '.join(noa))
    if not miss:
        print(f'extraction for peaks ({EXTRACT.relative_to(SB)}): LX rows {lx_rows(pd.read_csv(EXTRACT))}')
    print(f'output folder: {NEWOUT} ' + ('EXISTS (run will refuse)' if NEWOUT.exists() else '(not made yet)'))
    ok = not (miss or other or noa)
    print('PLAN OK, nothing written' if ok else 'STOP')
    return ok


def check():
    import numpy as np
    import pandas as pd
    ok = True
    for f, keyname in FILES.items():
        keys = getattr(P, keyname)
        a = pd.read_csv(OLD / f, dtype={'session': str})
        b = pd.read_csv(NEWOUT / f, dtype={'session': str})
        b0, nlx = b[b['subject_id'] != LX], int((b['subject_id'] == LX).sum())
        val = [c for c in a.columns if c not in keys and a[c].dtype.kind in 'fiub']
        m = a.merge(b0, on=keys, how='outer', suffixes=('_old', '_new'), indicator=True)
        only = int((m['_merge'] != 'both').sum())
        both = m[m['_merge'] == 'both']
        diff, nan_mismatch = 0.0, 0
        for c in val:
            x, y = both[c + '_old'].astype(float), both[c + '_new'].astype(float)
            nan_mismatch += int((x.isna() != y.isna()).sum())
            d = (x - y).abs()
            diff = max(diff, float(np.nanmax(d)) if d.notna().any() else 0.0)
        same = only == 0 and nan_mismatch == 0 and diff <= 1e-9 and len(a) == len(b0)
        print(f'{f}: {len(a)} rows before; non-LX rows now {len(b0)} ({only} unmatched, '
              f'largest difference {diff:.3g}) -> {"identical" if same else "DIFFERENT"}; LX rows {nlx}')
        ok = ok and same and nlx > 0
    print('CHECK PASS' if ok else 'CHECK FAIL')
    return ok


def run():
    if not plan():
        sys.exit('STOP: nothing written')
    if NEWOUT.exists():
        sys.exit(f'STOP, would overwrite: {NEWOUT} exists')
    (NEWOUT / 'logs').mkdir(parents=True)
    print('== mni', flush=True)
    P.stage_mni()
    print('== wta (logs/wta_nosmooth.log)', flush=True)
    P.run_wta(P.NEW, NEWOUT / 'wta_nosmooth.csv')
    print('== peaks (logs/peaks_P2_nosmooth_c20.log)', flush=True)
    P.run_peaks(EXTRACT, NEWOUT / 'peaks_P2_nosmooth_c20.csv')
    return check()


if __name__ == '__main__':
    step = sys.argv[1] if len(sys.argv) > 1 else ''
    if step == 'plan':
        sys.exit(0 if plan() else 1)
    if step == 'run':
        sys.exit(0 if run() else 1)
    if step == 'check':
        sys.exit(0 if check() else 1)
    sys.exit(__doc__)
