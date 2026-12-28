#!/usr/bin/env python3
"""
lx_harmonize_stats_2026-12-21.py - LX (sub-137) on the manuscript's track: check, harmonize and run
the paper's stats on the new20 extraction with LX, then list what changed against the talk's 11/8
results. Reuses rerun_harmonize.py and catall_harmonize_stats_2026-12-09.py UNCHANGED (loaded as
modules, the way catall reuses rerun_harmonize); only inputs, outputs and the fit set change.

  0a  extraction check: every non-LX row of rerun_extract/uni_lx20, rsa_lx20 equals uni_new20,
      rsa_new20 (today's extraction reproduces November's). Stops if not.
  0b  harmonization check: rerun_harmonize.run() on November's new20 inputs, as version
      'new20_recheck', must equal rerun_harmonize/new20/ exactly. Stops if not.
  1   harmonize version 'new20lx' (inputs uni_lx20, rsa_lx20): rerun_harmonize.run() unchanged,
      except that sub-137 joins the fit set (the record's harmonized subjects + LX).
  2   stats: catall's stats(), unchanged, on the new20lx files. EXCLUDE unchanged, so LX is in
      (36 / 12 / 8). Peak-location and WTA inputs (rerun_more/) have no LX, as in catall.
  3   compare: catall's compare() against the talk's stats_results_11-8.csv.
Writes only sandbox/rerun_harmonize/new20_recheck/, new20lx/ and sandbox/lx_12-8_2026-12-21/
(catall's stats log and change table keep their catall file names inside that folder).

Usage (fmri env, on a compute node, after rx_uni_lx20 and rx_rsa_lx20 have finished),
from /user_data/csimmon2/git_repos/sym_pt/sandbox:
    python -u lx_harmonize_stats_2026-12-21.py
"""
import importlib.util
import sys
from pathlib import Path

sys.dont_write_bytecode = True
import pandas as pd

ROOT  = Path('/user_data/csimmon2/git_repos/sym_pt')
SB    = ROOT / 'sandbox'
X, H  = SB / 'rerun_extract', SB / 'rerun_harmonize'
OUTD  = SB / 'lx_12-8_2026-12-21'
LX    = 'sub-137'
FILES = {'uni': 'univariate_v1.csv', 'rsa': 'rsa_v1.csv'}


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


rh  = load(SB / 'rerun_harmonize.py', 'rh')
cat = load(SB / 'catall_harmonize_stats_2026-12-09.py', 'cat')


def check_extraction():
    OUTD.mkdir(parents=True, exist_ok=True)
    ok_all = True
    for kind, f in FILES.items():
        new, old = X / f'{kind}_lx20' / f, X / f'{kind}_new20' / f
        if not new.exists():
            print(f'0a {kind}: {new} not found (extraction not finished?)')
            ok_all = False
            continue
        d = pd.read_csv(new, low_memory=False)
        n_lx = int((d['subject_id'] == LX).sum())
        rest = OUTD / f'{kind}_lx20_without_LX.csv'
        d[d['subject_id'] != LX].to_csv(rest, index=False)
        ok, msg = rh.compare(rest, old)
        print(f'0a {kind}: {n_lx} LX rows; the other rows vs {kind}_new20: {"PASS" if ok else "DIFFERS"}: {msg}')
        ok_all = ok_all and ok and n_lx > 0
    return ok_all


def check_harmonize():
    rh.INPUTS['new20_recheck'] = dict(rh.INPUTS['new20'])
    ok_all = True
    for kind in ('uni', 'rsa'):
        print(f'0b {kind}: {rh.run("new20_recheck", kind)}')
        out, ref = H / 'new20_recheck' / rh.NAMES[kind], H / 'new20' / rh.NAMES[kind]
        if not (out.exists() and ref.exists()):
            print(f'0b {kind}: missing {ref if out.exists() else out}')
            ok_all = False
            continue
        ok, msg = rh.compare(out, ref)
        print(f'0b {kind}: vs rerun_harmonize/new20: {"PASS" if ok else "DIFFERS"}: {msg}')
        ok_all = ok_all and ok
    return ok_all


def harmonize_lx():
    rh.INPUTS['new20lx'] = {k: X / f'{k}_lx20' / f for k, f in FILES.items()}
    orig = rh.load

    def load_with_lx(path, name):
        m = orig(path, name)
        main = m.main

        def main_with_lx():                      # run() has just set s.EXCLUDE = have - fit
            m.s.EXCLUDE = [s for s in m.s.EXCLUDE if s != LX]    # LX joins the fit set
            return main()
        m.main = main_with_lx
        return m

    rh.load = load_with_lx
    ok_all = True
    try:
        for kind in ('uni', 'rsa'):
            print(f'1  {kind}: {rh.run("new20lx", kind)}')
            out = H / 'new20lx' / rh.NAMES[kind]
            n = int((pd.read_csv(out, usecols=['subject_id'])['subject_id'] == LX).sum()) if out.exists() else 0
            print(f'1  {kind}: {n} LX rows in new20lx/{out.name}')
            ok_all = ok_all and n > 0
    finally:
        rh.load = orig
    return ok_all


def stats_and_compare():
    cat.UNI_H = H / 'new20lx' / rh.NAMES['uni']
    cat.RSA_H = H / 'new20lx' / rh.NAMES['rsa']
    cat.OUTD, cat.NEW_STATS = OUTD, OUTD / 'stats_results_lx_12-8.csv'
    cat.stats()
    print('3  vs the talk\'s 11/8 results:')
    cat.compare()


if __name__ == '__main__':
    if not check_extraction():
        sys.exit('STOP at 0a: extraction check failed; nothing harmonized')
    if not check_harmonize():
        sys.exit("STOP at 0b: today's harmonization does not reproduce new20; nothing else run")
    if not harmonize_lx():
        sys.exit('STOP at 1: LX missing from the harmonized files')
    stats_and_compare()
