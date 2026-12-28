#!/usr/bin/env python3
"""
catall_harmonize_stats_2026-12-09.py - harmonize the category-vs-all extraction, run the paper's
stats on it for the 36/11/8 cohort, and list only what changed in significance or direction.

1. harmonize  rerun_harmonize.py's own run(), unchanged, with one added version 'catall'
              (inputs: rerun_extract/uni_catall, rsa_catall) -> sandbox/rerun_harmonize/catall/.
              Same ComBat scripts, batch, covariates, sqrt and fit set as new20. Skips what exists.
2. stats      the talk notebook's stats cell (sym_pt_paper_talk_11-8_ventral_v2, cell 10), unchanged
              except the two input files and the output folder: same stats script, EXCLUDE /
              EXCLUDE_SES, ages, peak-location and WTA inputs. Skips if its results file exists.
3. compare    against the talk's stats_results_11-8.csv, by the notebook's cell-11 rule (q for
              per-ROI families, p for mean-over-ROIs effects, omnibus p for omnibus rows). Prints only
              rows whose significance (< .05) or direction (sign of d) changed, for peak selectivity,
              selective voxels and between-category similarity. Peak location and WTA are left out:
              their inputs are not re-extracted here.
Writes only sandbox/rerun_harmonize/catall/ and sandbox/catall_11-8_2026-12-09/.

Usage (fmri env, on a compute node, after the rsa_catall extraction has finished),
from /user_data/csimmon2/git_repos/sym_pt/sandbox:
    python -u catall_harmonize_stats_2026-12-09.py run        # 1 -> 2 -> 3
    python -u catall_harmonize_stats_2026-12-09.py compare    # 3 only
"""
import contextlib
import hashlib
import importlib.util
import sys
from pathlib import Path

sys.dont_write_bytecode = True
import numpy as np
import pandas as pd

ROOT = Path('/user_data/csimmon2/git_repos/sym_pt')
X, H = ROOT / 'sandbox' / 'rerun_extract', ROOT / 'sandbox' / 'rerun_harmonize'
OUTD = ROOT / 'sandbox' / 'catall_11-8_2026-12-09'
NEW_STATS = OUTD / 'stats_results_catall_11-8.csv'
OLD_STATS = ROOT / 'sandbox' / 'paper_talk_11-8_ventral_2026-11-24' / 'stats_results_11-8.csv'
UNI_H, RSA_H = H / 'catall' / 'univariate_v1_harmonized_sqrt.csv', H / 'catall' / 'rsa_v1_harmonized.csv'
# --- as in the talk notebook (cells 2, 4, 6, 10) ---
BASE_EXCLUDE = ['sub-017', 'sub-091', 'sub-095', 'sub-096', 'sub-027', 'sub-084']
EXCLUDE_PATIENTS = ['sub-010', 'sub-075', 'sub-076', 'sub-078', 'sub-082']
EXCLUDE = BASE_EXCLUDE + EXCLUDE_PATIENTS
EXCLUDE_SES = [('sub-108', 2), ('sub-092', 2), ('sub-101', 2), ('sub-098', 2)]
RERUN_MORE, SUB_INFO = ROOT / 'sandbox' / 'rerun_more', ROOT / 'pipeline' / 'sub_info.csv'
STATS_PY = next((p for p in [ROOT / 'D_liu/verified/05_stats_harmony.py',
                             ROOT / 'pipeline/4_analyses/02_stats_harmony.py'] if p.exists()), None)
MEASURES = ['peak_selectivity', 'selective_voxels', 'geometry']
KEYS = ['measure', 'model', 'comparison', 'hemi', 'level']


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def harmonize():
    rh = load(ROOT / 'sandbox' / 'rerun_harmonize.py', 'rh')
    rh.INPUTS['catall'] = {'uni': X / 'uni_catall' / 'univariate_v1.csv',
                           'rsa': X / 'rsa_catall' / 'rsa_v1.csv'}
    for kind in ('uni', 'rsa'):
        print(f'harmonize catall {kind}: {rh.run("catall", kind)}')
    return UNI_H.exists() and RSA_H.exists()


def stats():
    if NEW_STATS.exists():
        print(f'stats: {NEW_STATS} exists, not rerun'); return
    if STATS_PY is None:
        sys.exit('STOP: stats script not found')
    OUTD.mkdir(parents=True, exist_ok=True)
    print('stats script:', STATS_PY, 'md5', hashlib.md5(STATS_PY.read_bytes()).hexdigest(),
          '(record run used dd4843b9257b15356dbcb3c9e6aed23f)')
    sys.path.insert(0, str(ROOT))
    S = load(STATS_PY, 'stats_catall')
    S.UNIVAR_CSV, S.RSA_CSV = UNI_H, RSA_H
    S.PEAK_MNI = RERUN_MORE / 'peaks_P2_nosmooth_c20.csv'
    S.WTA_CSV = RERUN_MORE / 'wta_nosmooth.csv'
    S.EXCLUDE, S.EXCLUDE_SES = list(EXCLUDE), list(EXCLUDE_SES)
    S.OUT_RESULTS, S.OUT_TFCE = NEW_STATS, OUTD / 'tfce_not_rerun.csv'
    S.tfce_clusters = lambda: pd.DataFrame()
    si = pd.read_csv(SUB_INFO)
    si['ses_num'] = pd.to_numeric(si['ses'].astype(str).str.extract(r'(\d+)', expand=False), errors='coerce')
    ages = (si[['sub', 'ses_num', 'age']].rename(columns={'sub': 'subject_id'})
            .dropna().drop_duplicates(['subject_id', 'ses_num']))
    ages['ses_num'] = ages['ses_num'].astype('Int64')
    S._age_table = lambda: ages
    if not Path(S.WTA_CSV).exists():
        S.wta_composition = lambda results, fdr_method='bh': None
    argv, sys.argv = sys.argv, [str(STATS_PY)]
    try:
        with open(OUTD / 'stats_log_catall_11-8.txt', 'w') as log, contextlib.redirect_stdout(log):
            S.main()
    finally:
        sys.argv = argv
    print(f'stats: {len(pd.read_csv(NEW_STATS))} rows -> {NEW_STATS}')


def crit(r):
    if r['comparison'] == 'omnibus':
        return r['omnibus_p']
    if str(r['level']).startswith('MEAN_OVER') or pd.isna(r['q_fdr']):
        return r['p_perm']
    return r['q_fdr']


def compare():
    for p in (OLD_STATS, NEW_STATS):
        if not p.exists():
            sys.exit(f'STOP: {p} not found')
    o, n = (pd.read_csv(p) for p in (OLD_STATS, NEW_STATS))
    o, n = (d[d['measure'].isin(MEASURES)].copy() for d in (o, n))
    for d in (o, n):
        d[KEYS] = d[KEYS].astype(str)
        d['v'] = d.apply(crit, axis=1)
        d['sig'] = d['v'] < .05
        d['dir'] = np.where(d['comparison'] == 'omnibus', 0, np.sign(d['cohens_d'].fillna(0)))
    m = o.merge(n, on=KEYS, how='outer', suffixes=('_old', '_new'), indicator=True)
    lone = m[m['_merge'] != 'both']; m = m[m['_merge'] == 'both'].copy()
    m['sig_change'] = m['sig_old'] != m['sig_new']
    m['dir_change'] = (m['dir_old'] != 0) & (m['dir_new'] != 0) & (m['dir_old'] != m['dir_new'])
    ch = m[m['sig_change'] | m['dir_change']].copy()
    ch['changed'] = np.select([ch['sig_change'] & ch['dir_change'], ch['sig_change']],
                              ['significance + direction', 'significance'], 'direction')
    f = lambda v: 'n/a' if pd.isna(v) else ('< .001' if v < .001 else f'{v:.3f}'.lstrip('0'))
    g = lambda v: 'n/a' if pd.isna(v) else f'{v:+.2f}'
    print(f'{len(m)} rows compared ({", ".join(MEASURES)}); {len(lone)} in only one file; '
          f'{int(m["sig_change"].sum())} changed significance, {int(m["dir_change"].sum())} changed direction')
    for r in ch.itertuples():
        print(f'  {r.measure:17s} {r.model:34s} {r.comparison:19s} {r.level:16s} '
              f'{f(r.v_old):>7s} -> {f(r.v_new):<7s} d {g(r.cohens_d_old)} -> {g(r.cohens_d_new)}   {r.changed}')
    OUTD.mkdir(parents=True, exist_ok=True)
    ch[KEYS + ['v_old', 'v_new', 'cohens_d_old', 'cohens_d_new', 'changed']].to_csv(
        OUTD / 'changes_catall_vs_talk_11-8.csv', index=False)
    print('saved', OUTD / 'changes_catall_vs_talk_11-8.csv')


if __name__ == '__main__':
    step = sys.argv[1] if len(sys.argv) > 1 else ''
    if step == 'run':
        if not harmonize():
            sys.exit('STOP: catall harmonized files incomplete (rsa_catall extraction not finished?)')
        stats(); compare()
    elif step == 'compare':
        compare()
    else:
        sys.exit('usage: catall_harmonize_stats_2026-12-09.py run | compare')
