#!/usr/bin/env python3
"""
wotc_ventral_lx_2026-12-24.py - whole OTC on the ventral parcel with LX (sub-137): the ventral
counterpart of rerun_extract's wotc_lx, which used the original mask.

Imports sandbox/extract_ventral.py UNCHANGED (md5 af45b9d7d7ff7487a2accb8889b3635d) and adds one
MASKS entry: a new job name with the masks of its wotc_ventral job (votc_ventral_{l,r}_mask.nii.gz).
Its run_job then runs otc_rsm_rosenke.py exactly as it did for wotc_ventral, on the same tree,
into a NEW folder, sandbox/ventral_otc/wotc_ventral_lx/. wotc_ventral/ is only read.
(Same pattern as extract_suploc_2026-11-24.py.)

Check after the run: every non-LX row of otc_rsm.csv and otc_rsm_persubject.csv equals
wotc_ventral's, and LX has rows.

  python wotc_ventral_lx_2026-12-24.py          run (whole OTC: under a minute), then the check
  python wotc_ventral_lx_2026-12-24.py check    the check only
"""
import importlib.util
import sys
from pathlib import Path

sys.dont_write_bytecode = True
REPO = Path('/user_data/csimmon2/git_repos/sym_pt')
NAME, LX = 'wotc_ventral_lx', 'sub-137'
FILES = ['otc_rsm.csv', 'otc_rsm_persubject.csv']


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


EV = load(REPO / 'sandbox' / 'extract_ventral.py', 'extract_ventral')
EV.MASKS[NAME] = EV.MASKS['wotc_ventral']          # the only addition: same masks, new name


def same_rows(a, b):
    """Same rows in any order: text columns exactly, numeric columns to 1e-9."""
    import numpy as np
    num = [c for c in a.columns if a[c].dtype.kind in 'fiub']

    def norm(d):
        k = d.copy()
        k[num] = k[num].astype(float).round(9)
        return d.loc[k.astype(str).sort_values(list(k.columns)).index].reset_index(drop=True)
    a, b = norm(a), norm(b)
    oth = [c for c in a.columns if c not in num]
    return (a[oth].astype(str).equals(b[oth].astype(str))
            and np.allclose(a[num].to_numpy(float), b[num].to_numpy(float), rtol=0, atol=1e-9, equal_nan=True))


def check():
    import pandas as pd
    old, new = EV.OUT / 'wotc_ventral', EV.OUT / NAME
    ok = True
    for f in FILES:
        a, b = pd.read_csv(old / f), pd.read_csv(new / f)
        col = next((c for c in b.columns if b[c].astype(str).eq(LX).any()), None)
        lx = b[b[col] == LX] if col else b.iloc[0:0]
        b0 = b[b[col] != LX] if col else b
        same = list(a.columns) == list(b.columns) and len(a) == len(b0) and same_rows(a, b0)
        print(f'{f}: wotc_ventral {len(a)} rows; non-LX rows now {len(b0)}, '
              f'{"identical" if same else "DIFFERENT"}; LX rows {len(lx)}')
        ok = ok and same and len(lx) > 0
    print('CHECK PASS' if ok else 'CHECK FAIL')
    return ok


if __name__ == '__main__':
    if sys.argv[1:] == ['check']:
        sys.exit(0 if check() else 1)
    if sys.argv[1:]:
        sys.exit(__doc__)
    out = EV.OUT / NAME
    if out.exists() and any(out.iterdir()):
        sys.exit(f'STOP, would overwrite: {out} has files')
    EV.run_job(NAME)
    sys.exit(0 if check() else 1)
