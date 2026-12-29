"""
lo_inf_lx_12-8_2026-12-29.py - the LO-inferior version (no superior LOC) at 12/8: LX added to the
Nov 18 LO-inferior chain, then everything the paper reads from it.

Joins two finished pieces and reruns neither:
  Nov 18     LO inferior for 11/8, made before LX: extract_ventral.py's uni_lo / rsa_lo jobs
             (ventral_otc/uni_lo, rsa_lo) and harmonize_lo_inf.py (version lo_inf, never read downstream)
  Dec 21-26  LX on the paper's track, LO with both divisions: rerun_extract uni_lx20 / rsa_lx20,
             new20lx (LX in the ComBat fit), rerun_more_lx, the notebook's stats cell, independent controls
Every script is imported UNCHANGED (md5s checked in plan); only inputs, LX's session set and output
paths are set from outside. Each stage runs in its own python process, so no module state carries
over between stages (the extraction sets params.skip_subs to ['017'], for example).

Stages (run does them in order and stops at the first failure):
  extract    extract_ventral's uni_lo and rsa_lo jobs, LX's session only (her LO-inferior mask:
             build_ventral_masks_v4.py --write-lo --sub 137, 2026-12-29)
  harmonize  Nov 18 LO rows + LX's -> harmonize_lo_inf's build(): every object_LOC row of uni_lx20 /
             rsa_lx20 takes its object_LOC_inf values (label kept). build() stops unless the old-LO rows,
             LX's included, equal uni_lx20's. Then rerun_harmonize's run(), LX in the fit (as
             lx_harmonize_stats_2026-12-21.py).
  peaks      rerun_peaks_wta's run_peaks() on the swapped extraction: LO's peak coordinates from the
             LO-inferior mask. WTA does not use LO: copied from rerun_more_lx.
  stats      catall_harmonize_stats_2026-12-09's stats(): the notebook's stats cell (paired controls)
  indep      independent_stats_2026-12-09's run_variant / merge / compare (as independent_lx_12-8)
  compare    catall's compare(): the paper's current stats -> these, for the measures the paper reports
Writes only sandbox/lo_inf_lx_12-8_2026-12-29/ (each script's own printout goes to its logs/).

Usage (fmri env, compute node, FSL sourced), from /user_data/csimmon2/git_repos/sym_pt/sandbox:
  python -u lo_inf_lx_12-8_2026-12-29.py plan     checks only; writes nothing
  python -u lo_inf_lx_12-8_2026-12-29.py run      all stages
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
NEW = Path('/user_data/csimmon2/sym_pt_rerun')
LX, VERSION = 'sub-137', 'lo_inf_lx'
OUTD = SB / 'lo_inf_lx_12-8_2026-12-29'
LOG = OUTD / 'logs'
KINDS = ('uni', 'rsa')
BASE = {'uni': SB / 'rerun_extract/uni_lx20/univariate_v1.csv',     # Dec 21 extraction (both-division LO)
        'rsa': SB / 'rerun_extract/rsa_lx20/rsa_v1.csv'}
NOV = {'uni': SB / 'ventral_otc/uni_lo/uni_lo.csv',                  # Nov 18 LO-inferior rows (no LX)
       'rsa': SB / 'ventral_otc/rsa_lo/rsa_lo.csv'}
EXT = {'uni': OUTD / 'extract/uni_lo/uni_lo.csv', 'rsa': OUTD / 'extract/rsa_lo/rsa_lo.csv'}
LOF = {'uni': OUTD / 'lo_files/uni_lo.csv', 'rsa': OUTD / 'lo_files/rsa_lo.csv'}
SWAP = {'uni': OUTD / 'swapped/univariate_v1.csv', 'rsa': OUTD / 'swapped/rsa_v1.csv'}
HZ = OUTD / 'harmonized'                                            # run() writes HZ/lo_inf_lx/
HFILE = {'uni': HZ / VERSION / 'univariate_v1_harmonized_sqrt.csv', 'rsa': HZ / VERSION / 'rsa_v1_harmonized.csv'}
H20LX = SB / 'rerun_harmonize/new20lx'
MORE, MORE_LX = OUTD / 'more', SB / 'rerun_more_lx'
ST = OUTD / 'stats'
PAIRED = ST / 'stats_results_lo_inf_12-8.csv'
INDEP = ST / 'stats_results_current_independent_lo_inf_12-8.csv'
CHANGES = ST / 'changes_lo_inf_vs_12-8_independent.csv'
PAPER = SB / 'independent_12-8_2026-12-25/stats_results_current_independent_12-8.csv'   # v5 notebook's INDEP_CSV
PAPER_MEASURES = ['peak_distance', 'peak_selectivity', 'selective_voxels', 'distinctiveness', 'geometry']
SCRIPTS = {   # name: (path, md5 from the runbook or the cluster on 2026-12-29; None = printed for the record)
    'extract_ventral':   (SB / 'extract_ventral.py', 'af45b9d7d7ff7487a2accb8889b3635d'),
    'rerun_extract':     (SB / 'rerun_extract.py', '90725a641ca0262fb70090cd2582da2a'),
    '01_univariate':     (REPO / 'D_liu/verified/01_univariate_analyses.py', 'dbb153754282d8f17b359326889e0de0'),
    '04_multivariate':   (REPO / 'D_liu/verified/04_multivariate_analyses.py', 'a7946af10fc51205bbd64d2907d1c5f7'),
    'harmonize_lo_inf':  (SB / 'ventral_otc/harmonize_lo_inf.py', 'c8a0ab0091445ed895336e29ad684a35'),
    'rerun_harmonize':   (SB / 'rerun_harmonize.py', '37f0f3901fbd1d283be11636a27ec95f'),
    'rerun_peaks_wta':   (SB / 'rerun_peaks_wta.py', 'b71faf051f7f2b7fa1fceb0131947555'),
    'catall':            (SB / 'catall_harmonize_stats_2026-12-09.py', '830e0334421b4ade2d5a62bba9a06397'),
    'independent_stats': (SB / 'independent_stats_2026-12-09.py', '02447e6c00c9cf77185523526944dbf7'),
    '05_independent':    (SB / '05_stats_harmony_independent_2026-12-09.py', '3cbb1e8a13f63255d0933f842de2a1db'),
    '05_stats':          (REPO / 'D_liu/verified/05_stats_harmony.py', 'dd4843b9257b15356dbcb3c9e6aed23f'),
    'params':            (REPO / 'params.py', '3b460c0887f2f8682a98a9104c2c35c2'),
    'calc_peak_coords':  (REPO / 'D_liu/calc_peak_coords_mni.py', None),
    'combat_uni':        (REPO / 'F_harmonization/combat_05b_harmonize_univariate_sqrt.py', None),
    'combat_rsa':        (REPO / 'F_harmonization/combat_06_harmonize_rsa.py', None),
}


def load(name):
    path = SCRIPTS[name][0]
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def quiet(log, fn, *args):
    """fn's own printout -> logs/<log>."""
    LOG.mkdir(parents=True, exist_ok=True)
    with open(LOG / log, 'w') as f, contextlib.redirect_stdout(f):
        return fn(*args)


def fresh(*paths):
    for p in paths:
        if Path(p).exists():
            sys.exit(f'STOP, would overwrite: {p} exists')


def first_line(p):
    with open(p) as f:
        return f.readline()


def rows(p):
    d = pd.read_csv(p, usecols=['subject_id'])
    return len(d), int((d['subject_id'] == LX).sum())


# ── plan ────────────────────────────────────────────────────────────────────
def plan():
    bad, rec = [], []
    for n, (p, want) in SCRIPTS.items():
        if not p.exists():
            bad.append(f'{n} missing: {p}')
        elif want is None:
            rec.append(f'{n} {md5(p)[:8]}')
        elif md5(p) != want:
            bad.append(f'{n} md5 {md5(p)[:8]}, recorded {want[:8]}')
    print(f'scripts: {len(SCRIPTS) - len(bad) - len(rec)} match their recorded md5; not recorded before: '
          + ', '.join(rec))
    for b in bad:
        print('  STOP:', b)
    need = [*BASE.values(), *NOV.values(), H20LX / 'univariate_v1_harmonized_sqrt.csv',
            H20LX / 'rsa_v1_harmonized.csv', MORE_LX / 'peaks_P2_nosmooth_c20.csv', MORE_LX / 'wta_nosmooth.csv', PAPER]
    miss = [str(p) for p in need if not p.exists()]
    print('inputs:', 'all present' if not miss else 'MISSING ' + ', '.join(miss))
    ok = not bad and not miss
    if ok:
        RX = load('rerun_extract')
        sess = [s for s in RX.rerun_sessions(NEW) if s[0] == LX]
        anc = RX.anchors().get(LX)
        mask = {h: anc is not None and (NEW / LX / f'ses-{anc:02d}' / 'ROIs' /
                                        f'{h}_object_LOC_inf_searchmask.nii.gz').exists() for h in 'lr'}
        print(f'LX: rerun sessions {sess}; LO-inferior mask seen through the rerun link: '
              + ', '.join(f'{h} {"yes" if v else "NO"}' for h, v in mask.items()))
        n = {k: (rows(NOV[k]), rows(BASE[k])) for k in KINDS}
        print('rows (LX): Nov 18 uni_lo {} ({}), rsa_lo {} ({}); Dec 21 uni_lx20 {} ({}), rsa_lx20 {} ({})'.format(
            *n['uni'][0], *n['rsa'][0], *n['uni'][1], *n['rsa'][1]))
        hdr = {k: first_line(NOV[k]) == first_line(BASE[k]) for k in KINDS}
        print('column headers, Nov 18 = Dec 21:', ', '.join(f'{k} {"yes" if v else "NO"}' for k, v in hdr.items()))
        ok = (len(sess) == 1 and all(mask.values()) and all(hdr.values())
              and all(n[k][0][1] == 0 and n[k][1][1] > 0 for k in KINDS))
    print(f'output: {OUTD} ' + ('EXISTS (run will refuse)' if OUTD.exists() else '(not made yet)'))
    print('PLAN OK, nothing written' if ok else 'STOP')
    return ok


# ── stages ──────────────────────────────────────────────────────────────────
def stage_extract():
    fresh(OUTD / 'extract')
    EV = load('extract_ventral')
    EV.OUT = OUTD / 'extract'                                   # its jobs write OUT/<job>/<job>.csv
    every = EV.RX.rerun_sessions
    EV.RX.rerun_sessions = lambda new: [s for s in every(new) if s[0] == LX]     # LX's session only
    for job in ('uni_lo', 'rsa_lo'):
        quiet(f'extract_{job}.log', EV.run_job, job)
    for k, n in (('uni', 2), ('rsa', 12)):                      # 2 ROIs, her intact hemisphere (x 6 pairs)
        d = pd.read_csv(EXT[k])
        subs, rois = sorted(d['subject_id'].unique()), sorted(d['category'].unique())
        ok = subs == [LX] and rois == ['object_LOC', 'object_LOC_inf'] and len(d) == n
        print(f'extract {k}: {len(d)} rows, {subs}, {rois}, hemi {sorted(d["hemi"].unique())}'
              + ('' if ok else f'   STOP: expected {n} rows, LX only, both ROIs'))
        if not ok:
            sys.exit(1)


def stage_harmonize():
    fresh(LOF['uni'].parent, SWAP['uni'].parent, HZ)
    LOF['uni'].parent.mkdir(parents=True)
    for k in KINDS:                                             # Nov 18 lines byte for byte, then LX's
        a, b = NOV[k].read_text().splitlines(), EXT[k].read_text().splitlines()
        if a[0] != b[0]:
            sys.exit(f'STOP ({k}): the LX extraction header differs from Nov 18')
        LOF[k].write_text('\n'.join(a + b[1:]) + '\n')
    HL = load('harmonize_lo_inf')
    HL.LO = dict(LOF)
    built = {k: HL.build(k, BASE[k]) for k in KINDS}            # all of build()'s checks before any write
    SWAP['uni'].parent.mkdir(parents=True)
    for k, (text, msg) in built.items():
        SWAP[k].write_text(text)
        print('swap', msg.replace('identical to new20', f'identical to {BASE[k].parent.name}'))
    rh = load('rerun_harmonize')
    rh.H, rh.INPUTS[VERSION] = HZ, dict(SWAP)
    plain = rh.load

    def load_with_lx(path, name):                               # as lx_harmonize_stats_2026-12-21.py
        m = plain(path, name)
        main = m.main

        def main_with_lx():                                     # run() has just set s.EXCLUDE = have - fit
            m.s.EXCLUDE = [s for s in m.s.EXCLUDE if s != LX]   # LX joins the fit set
            return main()
        m.main = main_with_lx
        return m
    rh.load = load_with_lx
    for k in KINDS:
        line = rh.run(VERSION, k)
        n_lx = rows(HFILE[k])[1] if HFILE[k].exists() else 0
        print(f'harmonize {k}: {line}; LX rows {n_lx}')
        if not n_lx:
            sys.exit('STOP: LX missing from the harmonized file')
    for k in KINDS:                                             # ComBat pools over parcels: non-LO values move too
        a, b = pd.read_csv(HFILE[k]), pd.read_csv(H20LX / HFILE[k].name)
        keys = [c for c in rh.KEYS if c in a.columns and c in b.columns]
        m = a.merge(b, on=keys, how='outer', suffixes=('', '_20lx'), indicator=True)
        lone, m = int((m['_merge'] != 'both').sum()), m[m['_merge'] == 'both']
        lo = (m['category'] == 'object_LOC').to_numpy()
        num = [c for c in b.columns if c not in keys and c in a.columns and pd.api.types.is_numeric_dtype(b[c])]
        dif = pd.DataFrame({c: (pd.to_numeric(m[c], errors='coerce') - pd.to_numeric(m[c + '_20lx'], errors='coerce'))
                            .abs() for c in num})
        worst = dif[~lo].max().sort_values(ascending=False)
        print(f'vs new20lx {k}: {len(m)} rows matched, {lone} unmatched; LO rows changed {int((dif[lo] > 1e-9).any(axis=1).sum())}'
              f' of {int(lo.sum())}; other rows: largest change {worst.iloc[0]:.3g} ({worst.index[0]})')


def stage_peaks():
    fresh(MORE)
    (MORE / 'logs').mkdir(parents=True)
    P = load('rerun_peaks_wta')
    P.OUT = MORE                                                # its peaks log goes to MORE/logs
    P.run_peaks(SWAP['uni'], MORE / 'peaks_P2_nosmooth_c20.csv')
    shutil.copyfile(MORE_LX / 'wta_nosmooth.csv', MORE / 'wta_nosmooth.csv')
    same_wta = md5(MORE / 'wta_nosmooth.csv') == md5(MORE_LX / 'wta_nosmooth.csv')
    a = pd.read_csv(MORE_LX / 'peaks_P2_nosmooth_c20.csv', dtype={'session': str})
    b = pd.read_csv(MORE / 'peaks_P2_nosmooth_c20.csv', dtype={'session': str})
    keys = list(P.KEYS_PEAK)
    m = a.merge(b, on=keys, how='outer', suffixes=('_old', '_new'), indicator=True)
    lone, m = int((m['_merge'] != 'both').sum()), m[m['_merge'] == 'both']
    val = [c for c in a.columns if c not in keys and c in b.columns and a[c].dtype.kind in 'fiub']
    ch = pd.Series(False, index=m.index)
    for c in val:
        x, y = m[c + '_old'].astype(float), m[c + '_new'].astype(float)
        ch |= ((x - y).abs() > 1e-9) | (x.isna() != y.isna())
    lo = m['category'] == 'object_LOC'
    lx_lo = int(((b['subject_id'] == LX) & (b['category'] == 'object_LOC')).sum())
    ok = lone == 0 and not (ch & ~lo).any() and lx_lo > 0 and same_wta
    print(f'peaks: {len(b)} rows, {lone} unmatched vs rerun_more_lx; other ROIs changed {int((ch & ~lo).sum())} '
          f'(must be 0); LO peaks moved {int((ch & lo).sum())} of {int(lo.sum())}; LX LO rows {lx_lo}; '
          f'WTA copy identical: {same_wta}' + ('' if ok else '   STOP'))
    if not ok:
        sys.exit(1)


def stage_stats():
    fresh(ST)
    C = load('catall')
    C.UNI_H, C.RSA_H = HFILE['uni'], HFILE['rsa']
    C.RERUN_MORE, C.OUTD, C.NEW_STATS = MORE, ST, PAIRED
    C.stats()                                                   # its log: stats/stats_log_catall_11-8.txt


def stage_indep():
    I = load('independent_stats')
    I.VERSIONS = {'current': (HFILE['uni'], HFILE['rsa'], PAIRED)}
    I.RERUN_MORE, I.OUTD = MORE, ST
    I.raw_path = lambda v: ST / f'variant_raw_{v}_lo_inf_12-8.csv'
    I.merged_path = lambda v: INDEP
    fresh(I.raw_path('current'), INDEP)
    I.run_variant('current')
    I.merge('current')
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        I.compare('current')
    (LOG / 'indep_paired_to_independent.log').write_text(buf.getvalue())
    print([ln for ln in buf.getvalue().splitlines() if ln.strip()][0], '(rows: logs/indep_paired_to_independent.log)')


def stage_compare():
    fresh(CHANGES, ST / 'changes_catall_vs_talk_11-8.csv')
    C = load('catall')
    C.OLD_STATS, C.NEW_STATS, C.OUTD = PAPER, INDEP, ST
    C.MEASURES = list(PAPER_MEASURES)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        C.compare()
    (ST / 'changes_catall_vs_talk_11-8.csv').rename(CHANGES)
    (LOG / 'compare_vs_12-8.log').write_text(buf.getvalue())
    lines = [ln for ln in buf.getvalue().splitlines() if ln.strip() and not ln.startswith('saved')]
    print('vs the paper now (12/8, both-division LO):', lines[0])
    for ln in lines[1:26]:
        print(ln)
    if len(lines) > 26:
        print(f'... {len(lines) - 26} more rows in {CHANGES.name}')
    print('saved', CHANGES)


STAGES = {'extract': stage_extract, 'harmonize': stage_harmonize, 'peaks': stage_peaks,
          'stats': stage_stats, 'indep': stage_indep, 'compare': stage_compare}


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
    print('DONE. Notebook v6 reads:', ', '.join(str(p.relative_to(SB)) for p in (HFILE['uni'], HFILE['rsa'], MORE, INDEP)))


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
