#!/usr/bin/env python3
"""
independent_stats_2026-12-09.py - the paper's stats with every control left-vs-right test independent,
for the current and the category-vs-all extraction, at the 36/11/8 cohort.

1. run      05_stats_harmony_independent_2026-12-09.py (the record script with only the control
            tests changed) with the talk notebook's stats-cell settings, once per version.
2. merge    keeps every row of that version's record stats file and replaces only the control
            left-vs-right rows (models ending 'ctrl_LvsR': scalar measures, WTA model 4, geometry)
            with the independent ones. Stops if any non-control row of the variant run differs
            from the record (diff, d, n, omnibus chi2), i.e. if anything but the control tests moved.
3. compare  prints the control rows whose significance or direction changed, paired -> independent,
            for peak selectivity, selective voxels and between-category similarity (q for per-ROI
            families, p for mean-over effects, omnibus p for omnibus rows).
Writes only sandbox/independent_11-8_2026-12-09/; skips any step whose output exists.
Whole OTC and the Bayes evidence ratios are not in the stats script and are not covered here.

Usage (fmri env, compute node), from /user_data/csimmon2/git_repos/sym_pt/sandbox:
    python -u independent_stats_2026-12-09.py run       # 1 -> 2 -> 3, both versions
    python -u independent_stats_2026-12-09.py compare   # 3 only
"""
import contextlib, hashlib, importlib.util, sys
from pathlib import Path
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd

ROOT = Path('/user_data/csimmon2/git_repos/sym_pt'); SB = ROOT / 'sandbox'
VARIANT = SB / '05_stats_harmony_independent_2026-12-09.py'
OUTD = SB / 'independent_11-8_2026-12-09'
H = SB / 'rerun_harmonize'
VERSIONS = {  # name: (univariate input, RSA input, that version's record stats file)
    'current': (H / 'new20' / 'univariate_v1_harmonized_sqrt.csv', H / 'new20' / 'rsa_v1_harmonized.csv',
                SB / 'paper_talk_11-8_ventral_2026-11-24' / 'stats_results_11-8.csv'),
    'catall':  (H / 'catall' / 'univariate_v1_harmonized_sqrt.csv', H / 'catall' / 'rsa_v1_harmonized.csv',
                SB / 'catall_11-8_2026-12-09' / 'stats_results_catall_11-8.csv')}
# --- as in the talk notebook (cells 2, 4, 6, 10) ---
EXCLUDE = ['sub-017', 'sub-091', 'sub-095', 'sub-096', 'sub-027', 'sub-084',
           'sub-010', 'sub-075', 'sub-076', 'sub-078', 'sub-082']
EXCLUDE_SES = [('sub-108', 2), ('sub-092', 2), ('sub-101', 2), ('sub-098', 2)]
RERUN_MORE, SUB_INFO = SB / 'rerun_more', ROOT / 'pipeline' / 'sub_info.csv'
KEYS = ['measure', 'model', 'comparison', 'hemi', 'level']
DET = ['diff', 'cohens_d', 'omnibus_chi2', 'n_a', 'n_b']
MEASURES = ['peak_selectivity', 'selective_voxels', 'geometry']


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod); return mod


def raw_path(v): return OUTD / f'variant_raw_{v}_11-8.csv'
def merged_path(v): return OUTD / f'stats_results_{v}_independent_11-8.csv'
def is_ctrl(d): return d['model'].astype(str).str.endswith('ctrl_LvsR')


def run_variant(v):
    uni, rsa, _ = VERSIONS[v]
    if raw_path(v).exists():
        print(f'{v}: {raw_path(v).name} exists, not rerun'); return
    for p in (uni, rsa, VARIANT):
        if not p.exists():
            sys.exit(f'STOP: {p} not found')
    OUTD.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(ROOT))
    S = load(VARIANT, f'stats_indep_{v}')
    S.UNIVAR_CSV, S.RSA_CSV = uni, rsa
    S.PEAK_MNI = RERUN_MORE / 'peaks_P2_nosmooth_c20.csv'
    S.WTA_CSV = RERUN_MORE / 'wta_nosmooth.csv'
    S.EXCLUDE, S.EXCLUDE_SES = list(EXCLUDE), list(EXCLUDE_SES)
    S.OUT_RESULTS, S.OUT_TFCE = raw_path(v), OUTD / f'tfce_not_rerun_{v}.csv'
    S.tfce_clusters = lambda: pd.DataFrame()
    si = pd.read_csv(SUB_INFO)
    si['ses_num'] = pd.to_numeric(si['ses'].astype(str).str.extract(r'(\d+)', expand=False), errors='coerce')
    ages = (si[['sub', 'ses_num', 'age']].rename(columns={'sub': 'subject_id'})
            .dropna().drop_duplicates(['subject_id', 'ses_num']))
    ages['ses_num'] = ages['ses_num'].astype('Int64')
    S._age_table = lambda: ages
    if not Path(S.WTA_CSV).exists():
        S.wta_composition = lambda results, fdr_method='bh': None
    argv, sys.argv = sys.argv, [str(VARIANT)]
    try:
        with open(OUTD / f'stats_log_{v}.txt', 'w') as log, contextlib.redirect_stdout(log):
            S.main()
    finally:
        sys.argv = argv
    print(f'{v}: variant run -> {raw_path(v).name} ({len(pd.read_csv(raw_path(v)))} rows); '
          f'variant md5 {hashlib.md5(VARIANT.read_bytes()).hexdigest()}')


def merge(v):
    if merged_path(v).exists():
        print(f'{v}: {merged_path(v).name} exists, not rewritten'); return
    rec, var = pd.read_csv(VERSIONS[v][2]), pd.read_csv(raw_path(v))
    for d in (rec, var):
        d['_k'] = d[KEYS].fillna('').astype(str).agg('|'.join, axis=1)
    a, b = rec[~is_ctrl(rec)].set_index('_k'), var[~is_ctrl(var)].set_index('_k')
    if set(a.index) != set(b.index):
        sys.exit(f'STOP: {v}: non-control rows differ in which rows exist')
    worst = {c: float(np.nanmax((a[c] - b.loc[a.index, c]).abs().fillna(0).to_numpy())) for c in DET}
    if any(x > 1e-6 for x in worst.values()):
        sys.exit(f'STOP: {v}: a non-control value moved: {worst}')
    vc = var[is_ctrl(var)].set_index('_k')
    rc_keys = rec.loc[is_ctrl(rec), '_k']
    if set(rc_keys) != set(vc.index):
        sys.exit(f'STOP: {v}: control rows differ in which rows exist')
    out = rec.copy()
    cols = [c for c in rec.columns if c != '_k']
    out.loc[is_ctrl(rec), cols] = vc.loc[rc_keys, cols].to_numpy()
    out.drop(columns='_k').to_csv(merged_path(v), index=False)
    print(f'{v}: {int(is_ctrl(rec).sum())} control rows replaced, {int((~is_ctrl(rec)).sum())} other rows '
          f'kept from the record (unchanged in the variant run) -> {merged_path(v).name}')


def crit(r):
    if r['comparison'] == 'omnibus':
        return r['omnibus_p']
    if str(r['level']).startswith('MEAN_OVER') or pd.isna(r['q_fdr']):
        return r['p_perm']
    return r['q_fdr']


def compare(v):
    p, i = pd.read_csv(VERSIONS[v][2]), pd.read_csv(merged_path(v))
    d2 = []
    for d in (p, i):
        d = d[d['measure'].isin(MEASURES) & is_ctrl(d)].copy(); d[KEYS] = d[KEYS].fillna('').astype(str)
        d['v'] = d.apply(crit, axis=1); d2.append(d)
    m = d2[0].merge(d2[1], on=KEYS, suffixes=('_paired', '_indep'))
    m['sig_change'] = (m['v_paired'] < .05) != (m['v_indep'] < .05)
    m['dir_change'] = (m['comparison'] != 'omnibus') & (np.sign(m['cohens_d_paired']) != np.sign(m['cohens_d_indep']))
    ch = m[m['sig_change'] | m['dir_change']]
    f = lambda x: 'n/a' if pd.isna(x) else ('< .001' if x < .001 else f'{x:.3f}'.lstrip('0'))
    g = lambda x: 'n/a' if pd.isna(x) else f'{x:+.2f}'
    print(f'\n{v}: {len(m)} control rows; {int(m["sig_change"].sum())} change significance, '
          f'{int(m["dir_change"].sum())} change direction (paired -> independent)')
    for r in ch.sort_values(KEYS).itertuples():
        print(f'  {r.measure:17s} {r.model:28s} {r.comparison:18s} {r.level:16s} '
              f'{f(r.v_paired):>7s} -> {f(r.v_indep):<7s} d {g(r.cohens_d_paired)} -> {g(r.cohens_d_indep)}')
    ch[KEYS + ['v_paired', 'v_indep', 'cohens_d_paired', 'cohens_d_indep']].to_csv(
        OUTD / f'control_changes_{v}_paired_to_independent.csv', index=False)


if __name__ == '__main__':
    step = sys.argv[1] if len(sys.argv) > 1 else ''
    if step not in ('run', 'compare'):
        sys.exit('usage: independent_stats_2026-12-09.py run | compare')
    for v in VERSIONS:
        if step == 'run':
            run_variant(v); merge(v)
        compare(v)
