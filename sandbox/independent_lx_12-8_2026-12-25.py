#!/usr/bin/env python3
"""
independent_lx_12-8_2026-12-25.py - the paper's stats with independent control left-vs-right tests
for the 12/8 cohort (LX added), and LX's effect on them.

Imports sandbox/independent_stats_2026-12-09.py UNCHANGED (md5 02447e6c00c9cf77185523526944dbf7) and
runs its own run_variant, merge and compare for one version, 'current' (new20), with these set from
outside:
  inputs   rerun_harmonize/new20lx (harmonized with LX) and rerun_more_lx (peaks and WTA with LX):
           the inputs of the 12/8 notebook's stats cell
  record   paper_talk_12-8_ventral_2026-12-25/stats_results_12-8.csv (that notebook's stats).
           merge keeps its non-control rows and stops if the variant run moved any of them
           (diff, d, n, omnibus chi2)
  outputs  sandbox/independent_12-8_2026-12-25/, file names tagged 12-8
EXCLUDE, EXCLUDE_SES, ages and the variant script (05_stats_harmony_independent_2026-12-09.py, md5
3cbb1e8a13f63255d0933f842de2a1db) are the script's own, unchanged. 'catall' is not run.
Then lx: catall_harmonize_stats_2026-12-09.py's compare() (md5 830e0334421b4ade2d5a62bba9a06397),
unchanged, from the 11/8 independent stats (independent_11-8_2026-12-09/
stats_results_current_independent_11-8.csv) to the 12/8 ones, every measure: LX's effect on the
stats as the paper reports them.

  python -u independent_lx_12-8_2026-12-25.py plan     checks inputs; writes nothing
  python -u independent_lx_12-8_2026-12-25.py run      run -> merge -> compare -> lx
"""
import importlib.util
import sys
from pathlib import Path

sys.dont_write_bytecode = True
SB = Path('/user_data/csimmon2/git_repos/sym_pt/sandbox')
H = SB / 'rerun_harmonize' / 'new20lx'
MORE = SB / 'rerun_more_lx'
REC12 = SB / 'paper_talk_12-8_ventral_2026-12-25' / 'stats_results_12-8.csv'
IND11 = SB / 'independent_11-8_2026-12-09' / 'stats_results_current_independent_11-8.csv'
CATALL = SB / 'catall_harmonize_stats_2026-12-09.py'
OUTD = SB / 'independent_12-8_2026-12-25'
V = 'current'


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


I = load(SB / 'independent_stats_2026-12-09.py', 'independent_stats')
I.VERSIONS = {V: (H / 'univariate_v1_harmonized_sqrt.csv', H / 'rsa_v1_harmonized.csv', REC12)}
I.RERUN_MORE = MORE
I.OUTD = OUTD
I.raw_path = lambda v: OUTD / f'variant_raw_{v}_12-8.csv'
I.merged_path = lambda v: OUTD / f'stats_results_{v}_independent_12-8.csv'


def plan():
    need = [I.VARIANT, *I.VERSIONS[V], MORE / 'peaks_P2_nosmooth_c20.csv', MORE / 'wta_nosmooth.csv',
            I.SUB_INFO, IND11, CATALL]
    miss = [str(p) for p in need if not Path(p).exists()]
    print('inputs:', 'all present' if not miss else 'MISSING:\n  ' + '\n  '.join(miss))
    print(f'output folder: {OUTD} ' + ('EXISTS (run will refuse)' if OUTD.exists() else '(not made yet)'))
    ok = not miss
    print('PLAN OK, nothing written' if ok else 'STOP')
    return ok


def lx():
    C = load(CATALL, 'catall')
    import pandas as pd
    C.OLD_STATS, C.NEW_STATS, C.OUTD = IND11, I.merged_path(V), OUTD
    C.MEASURES = sorted(pd.read_csv(C.NEW_STATS)['measure'].dropna().unique())
    print(f'\nLX: 11/8 -> 12/8, independent control tests\n  old {C.OLD_STATS}\n  new {C.NEW_STATS}')
    C.compare()
    src, dst = OUTD / 'changes_catall_vs_talk_11-8.csv', OUTD / 'changes_12-8_vs_11-8_independent.csv'
    src.rename(dst)
    print('renamed ->', dst.name)


def run():
    if not plan():
        sys.exit('STOP: nothing written')
    if OUTD.exists():
        sys.exit(f'STOP, would overwrite: {OUTD} exists')
    I.run_variant(V)
    I.merge(V)
    I.compare(V)
    lx()


if __name__ == '__main__':
    step = sys.argv[1] if len(sys.argv) > 1 else ''
    if step == 'plan':
        sys.exit(0 if plan() else 1)
    if step == 'run':
        run()
    else:
        sys.exit(__doc__)
