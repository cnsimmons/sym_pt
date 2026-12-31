"""
peaks_catall_12-8_2026-12-31.py - a look, not a change: peak location and peak selectivity on category vs all the
others (copes 6-9), at 12/8, LO inferior. Everything comes from voxels_catall_12-8_2026-12-29's category-vs-all
extraction and its ComBat fit; nothing is re-extracted. The RSA file stays the paper's, so between-category and
preferred-category similarity cannot move. Writes only sandbox/peaks_catall_12-8_2026-12-31/.

  peaks    rerun_peaks_wta's run_peaks() on that extraction (LO rows already LO inferior); WTA copied unchanged
  stats    catall's stats() on its harmonized univariate file and the paper's RSA file
  indep    independent_stats' run_variant / merge (independent control tests)
  compare  against the paper's current stats: every row except peak location and peak selectivity must keep its
           fixed values (diff, d, chi2, n); then each peak row, before -> after, and the significance changes

Usage (fmri env, compute node, FSL sourced), from /user_data/csimmon2/git_repos/sym_pt/sandbox:
  python -u peaks_catall_12-8_2026-12-31.py plan     checks only; writes nothing
  python -u peaks_catall_12-8_2026-12-31.py run      all stages
"""
import contextlib
import hashlib
import importlib.util
import io
import shutil
import subprocess
import sys
import warnings
from pathlib import Path

sys.dont_write_bytecode = True
warnings.filterwarnings('ignore', message='Pandas requires version')     # bottleneck notice, harmless
import pandas as pd

REPO = Path('/user_data/csimmon2/git_repos/sym_pt')
SB = REPO / 'sandbox'
LX = 'sub-137'
OUTD = SB / 'peaks_catall_12-8_2026-12-31'
LOG, MORE, ST = OUTD / 'logs', OUTD / 'more', OUTD / 'stats'
VOX = SB / 'voxels_catall_12-8_2026-12-29'
HCAT = VOX / 'harmonized/catall_lo_inf_lx/univariate_v1_harmonized_sqrt.csv'   # category vs all, harmonized
SWAPCAT = VOX / 'swapped/univariate_v1.csv'                                    # its extraction, LO inferior
HYB = VOX / 'hybrid/univariate_v1_harmonized_sqrt.csv'                         # the paper's univariate file
PAPER = VOX / 'stats/stats_results_current_independent_voxcat_12-8.csv'        # the paper's stats now
LOI = SB / 'lo_inf_lx_12-8_2026-12-29'
HRSA = LOI / 'harmonized/lo_inf_lx/rsa_v1_harmonized.csv'                      # the paper's RSA file
MORE_PW = LOI / 'more'                                                         # the paper's peaks and WTA
PAIRED = ST / 'stats_results_univcat_12-8.csv'
INDEP = ST / 'stats_results_current_independent_univcat_12-8.csv'
CHANGES = ST / 'changes_univcat_vs_paper_12-8.csv'
MAY_MOVE = {'peak_selectivity', 'peak_distance', 'sum_selectivity'}           # sum_selectivity: retired, not in the paper
PAPER_MEASURES = ['peak_distance', 'peak_selectivity', 'selective_voxels', 'distinctiveness', 'geometry']
KEYS = ['measure', 'model', 'comparison', 'hemi', 'level']
KEYS_U = ['subject_id', 'session', 'hemi', 'category']
DET = ['diff', 'cohens_d', 'omnibus_chi2', 'n_a', 'n_b']
SCRIPTS = {   # name: (path, md5 or its first 8 characters as printed on the cluster)
    'rerun_peaks_wta':   (SB / 'rerun_peaks_wta.py', 'b71faf051f7f2b7fa1fceb0131947555'),
    'calc_peak_coords':  (REPO / 'D_liu/calc_peak_coords_mni.py', 'dce6eb3c'),
    'catall':            (SB / 'catall_harmonize_stats_2026-12-09.py', '830e0334421b4ade2d5a62bba9a06397'),
    'independent_stats': (SB / 'independent_stats_2026-12-09.py', '02447e6c00c9cf77185523526944dbf7'),
    '05_independent':    (SB / '05_stats_harmony_independent_2026-12-09.py', '3cbb1e8a13f63255d0933f842de2a1db'),
    '05_stats':          (REPO / 'D_liu/verified/05_stats_harmony.py', 'dd4843b9257b15356dbcb3c9e6aed23f'),
    'params':            (REPO / 'params.py', '3b460c0887f2f8682a98a9104c2c35c2'),
}


def load(name):
    spec = importlib.util.spec_from_file_location(name, str(SCRIPTS[name][0]))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def fresh(*paths):
    for p in paths:
        if Path(p).exists():
            sys.exit(f'STOP, would overwrite: {p} exists')


def crit(r):
    if r['comparison'] == 'omnibus':
        return r['omnibus_p']
    if str(r['level']).startswith('MEAN') or pd.isna(r['q_fdr']):
        return r['p_perm']
    return r['q_fdr']


def plan():
    bad = []
    for n, (p, want) in SCRIPTS.items():
        if not p.exists():
            bad.append(f'{n} missing: {p}')
        elif not md5(p).startswith(want):
            bad.append(f'{n} md5 {md5(p)[:8]}, recorded {want[:8]}')
    print(f'scripts: {len(SCRIPTS) - len(bad)} of {len(SCRIPTS)} match their recorded md5')
    for b in bad:
        print('  STOP:', b)
    need = [HCAT, SWAPCAT, HYB, PAPER, HRSA, MORE_PW / 'peaks_P2_nosmooth_c20.csv', MORE_PW / 'wta_nosmooth.csv']
    miss = [str(p) for p in need if not p.exists()]
    print('inputs:', 'all present' if not miss else 'MISSING ' + ', '.join(miss))
    ok = not bad and not miss
    if ok:
        c, h = pd.read_csv(HCAT), pd.read_csv(HYB)
        m = c.merge(h, on=KEYS_U, how='outer', suffixes=('', '_h'), indicator=True)
        same_rows = bool((m['_merge'] == 'both').all())
        same_vol = same_rows and bool(((m['volume'] - m['volume_h']).abs().fillna(0) < 1e-12).all())
        moved = int(((m['peak_z'] - m['peak_z_h']).abs() > 1e-9).sum()) if same_rows else -1
        print(f'category-vs-all file: {len(c)} rows, LX {int((c.subject_id == LX).sum())}; same rows as the paper file: {same_rows}; '
              f'volume identical (voxel counts unchanged): {same_vol}; peak_z different in {moved} rows')
        ok = same_rows and same_vol
    print(f'output: {OUTD} ' + ('EXISTS (run will refuse)' if OUTD.exists() else '(not made yet)'))
    print('PLAN OK, nothing written' if ok else 'STOP')
    return ok


def stage_peaks():
    fresh(MORE)
    (MORE / 'logs').mkdir(parents=True)
    P = load('rerun_peaks_wta')
    P.OUT = MORE
    P.run_peaks(SWAPCAT, MORE / 'peaks_P2_nosmooth_c20.csv')
    shutil.copyfile(MORE_PW / 'wta_nosmooth.csv', MORE / 'wta_nosmooth.csv')
    a = pd.read_csv(MORE_PW / 'peaks_P2_nosmooth_c20.csv', dtype={'session': str})
    b = pd.read_csv(MORE / 'peaks_P2_nosmooth_c20.csv', dtype={'session': str})
    keys = list(P.KEYS_PEAK)
    m = a.merge(b, on=keys, how='outer', suffixes=('_pw', '_ca'), indicator=True)
    lone, m = int((m['_merge'] != 'both').sum()), m[m['_merge'] == 'both']
    xyz = [c for c in ('peak_x_mni', 'peak_y_mni', 'peak_z_mni') if c + '_pw' in m]
    moved = pd.Series(False, index=m.index)
    for c in xyz:
        moved |= (m[c + '_pw'] - m[c + '_ca']).abs() > 1e-9
    paper = m['category'].isin(['word_VWFA', 'face_FFA', 'house_PPA_strict', 'object_LOC'])
    same_wta = md5(MORE / 'wta_nosmooth.csv') == md5(MORE_PW / 'wta_nosmooth.csv')
    print(f'peaks: {len(b)} rows, {lone} unmatched vs the paper\'s; in the four paper parcels, peaks moved in '
          f'{int((moved & paper).sum())} of {int(paper.sum())}; LX rows {int((b.subject_id == LX).sum())}; WTA copy identical: {same_wta}')
    if lone or not same_wta:
        sys.exit('STOP: peaks check failed')


def stage_stats():
    fresh(ST)
    C = load('catall')
    C.UNI_H, C.RSA_H = HCAT, HRSA
    C.RERUN_MORE, C.OUTD, C.NEW_STATS = MORE, ST, PAIRED
    C.stats()


def stage_indep():
    I = load('independent_stats')
    I.VERSIONS = {'current': (HCAT, HRSA, PAIRED)}
    I.RERUN_MORE, I.OUTD = MORE, ST
    I.raw_path = lambda v: ST / f'variant_raw_{v}_univcat_12-8.csv'
    I.merged_path = lambda v: INDEP
    fresh(I.raw_path('current'), INDEP)
    I.run_variant('current')
    I.merge('current')


def stage_compare():
    fresh(CHANGES, ST / 'changes_catall_vs_talk_11-8.csv')
    o, n = pd.read_csv(PAPER), pd.read_csv(INDEP)
    for d in (o, n):
        d[KEYS] = d[KEYS].astype(str)
    m = o.merge(n, on=KEYS, how='outer', suffixes=('_o', '_n'), indicator=True)
    lone, m = int((m['_merge'] != 'both').sum()), m[m['_merge'] == 'both'].copy()
    moved = pd.Series(False, index=m.index)
    for c in DET:
        moved |= ((m[c + '_o'] - m[c + '_n']).abs() > 1e-9) | (m[c + '_o'].isna() != m[c + '_n'].isna())
    may = m['measure'].isin(MAY_MOVE)
    print(f'fixed values: other measures moved in {int((moved & ~may).sum())} of {int((~may).sum())} rows (must be 0); '
          f'{lone} unmatched')
    if (moved & ~may).any() or lone:
        sys.exit('STOP: something other than peak location / peak selectivity changed')
    f = lambda v: 'n/a' if pd.isna(v) else ('< .001' if v < .001 else f'{v:.3f}'.lstrip('0'))
    g = lambda v: '  n/a' if pd.isna(v) else f'{v:+.2f}'
    for measure in ('peak_distance', 'peak_selectivity'):
        print(f'{measure}: pairwise -> category vs all  (d; q for parcels, p for means and interactions)')
        sub = m[m['measure'] == measure]
        for _, r in sub.iterrows():
            vo = crit({k[:-2]: r[k] for k in r.index if k.endswith('_o')} | {k: r[k] for k in KEYS})
            vn = crit({k[:-2]: r[k] for k in r.index if k.endswith('_n')} | {k: r[k] for k in KEYS})
            flag = ' <- significance' if (vo < .05) != (vn < .05) else ''
            print(f'  {r["model"][:22]:22s} {r["comparison"][:12]:12s} {r["level"][:16]:16s} d {g(r["cohens_d_o"])} -> {g(r["cohens_d_n"])}'
                  f'   {f(vo):>6s} -> {f(vn):<6s}{flag}')
    C = load('catall')
    C.OLD_STATS, C.NEW_STATS, C.OUTD = PAPER, INDEP, ST
    C.MEASURES = list(PAPER_MEASURES)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        C.compare()
    (ST / 'changes_catall_vs_talk_11-8.csv').rename(CHANGES)
    LOG.mkdir(parents=True, exist_ok=True)
    (LOG / 'compare_vs_paper.log').write_text(buf.getvalue())
    print('summary:', [ln for ln in buf.getvalue().splitlines() if ln.strip()][0])
    print('saved', CHANGES)


STAGES = {'peaks': stage_peaks, 'stats': stage_stats, 'indep': stage_indep, 'compare': stage_compare}


def run():
    if not plan():
        sys.exit('STOP: nothing written')
    fresh(OUTD)
    LOG.mkdir(parents=True)
    me = str(Path(__file__).resolve())
    for name in STAGES:
        print(f'== {name}', flush=True)
        if subprocess.run([sys.executable, '-u', me, name]).returncode:
            sys.exit(f'STOP at {name}; later stages not run. To redo from scratch: rm -r {OUTD}')
    print('DONE. Nothing in the paper changes until you decide.')


if __name__ == '__main__':
    step = sys.argv[1] if len(sys.argv) > 1 else ''
    if step == 'plan':
        sys.exit(0 if plan() else 1)
    elif step == 'run':
        run()
    elif step in STAGES:
        STAGES[step]()
    else:
        sys.exit(__doc__)
