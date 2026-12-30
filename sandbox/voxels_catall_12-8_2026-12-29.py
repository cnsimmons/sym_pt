"""
voxels_catall_12-8_2026-12-29.py - the number of category-selective voxels on category vs all the others
(copes 6-9, the contrasts TFCE uses), at 12/8, LO inferior only. Every other measure stays as it is.

How (every script imported UNCHANGED, md5s checked in plan; each stage in its own python process):
  extract    rerun_extract.py's own univariate job for every rerun session (LX included), with the
             extractor's contrast table set to category vs all as on Dec 9 (rerun_extract_catall:
             face 6, house 7, object 8, word 9, evc 19) plus object_LOC_inf on cope 8.
             Check: every non-LX row equals Dec 9's uni_catall (same code, same data).
  harmonize  harmonize_lo_inf's build(): object_LOC rows take their object_LOC_inf values, as today;
             rerun_harmonize's run(), LX in the fit. Then the paper's univariate file
             (lo_inf_lx_12-8_2026-12-29) with ONLY its volume column replaced by this volume.
  stats      catall's stats() (the notebook's stats cell) on that file and the paper's RSA file
  indep      independent_stats' run_variant / merge / compare (independent control tests)
  compare    against lo_inf_lx_12-8_2026-12-29's independent stats. Fixed values (diff, d, chi2, n) of
             every row other than selective voxels must be identical; then what changed in significance.
Writes only sandbox/voxels_catall_12-8_2026-12-29/.

Usage (fmri env, compute node), from /user_data/csimmon2/git_repos/sym_pt/sandbox:
  python -u voxels_catall_12-8_2026-12-29.py plan     checks only; writes nothing
  python -u voxels_catall_12-8_2026-12-29.py run      all stages (extraction about 20 min)
"""
import contextlib
import hashlib
import importlib.util
import io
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
LX = 'sub-137'
OUTD = SB / 'voxels_catall_12-8_2026-12-29'
LOG = OUTD / 'logs'
JOB = 'uni_catall_lo_inf'                                   # starts 'uni', no '_rec', no '20': plain uni job
EXT = OUTD / 'extract' / JOB / 'univariate_v1.csv'
DEC9 = SB / 'rerun_extract/uni_catall/univariate_v1.csv'    # Dec 9 category-vs-all extraction (no LX)
LOI = SB / 'lo_inf_lx_12-8_2026-12-29'                      # today's LO-inferior version (the paper's)
HUNI_PW = LOI / 'harmonized/lo_inf_lx/univariate_v1_harmonized_sqrt.csv'
HRSA = LOI / 'harmonized/lo_inf_lx/rsa_v1_harmonized.csv'
MORE = LOI / 'more'
INDEP_PW = LOI / 'stats/stats_results_current_independent_lo_inf_12-8.csv'
BASEF, LOF = OUTD / 'lo_split/univariate_v1.csv', OUTD / 'lo_split/uni_lo.csv'
SWAP = OUTD / 'swapped/univariate_v1.csv'
HZ, VERSION = OUTD / 'harmonized', 'catall_lo_inf_lx'
HCAT = HZ / VERSION / 'univariate_v1_harmonized_sqrt.csv'
HYB = OUTD / 'hybrid/univariate_v1_harmonized_sqrt.csv'    # the paper's file, volume on category vs all
ST = OUTD / 'stats'
PAIRED = ST / 'stats_results_voxcat_12-8.csv'
INDEP = ST / 'stats_results_current_independent_voxcat_12-8.csv'
CHANGES = ST / 'changes_voxcat_vs_lo_inf_12-8.csv'
KEYS_U = ['subject_id', 'session', 'hemi', 'category']
CATALL = {'face_': 6, 'house_': 7, 'object_': 8, 'word_': 9}  # Dec 9 rerun_extract_catall mapping; evc stays 19
PAPER_MEASURES = ['peak_distance', 'peak_selectivity', 'selective_voxels', 'distinctiveness', 'geometry']
DET = ['diff', 'cohens_d', 'omnibus_chi2', 'n_a', 'n_b']
SCRIPTS = {   # name: (path, md5 from the runbook / cluster / branch; None = printed for the record)
    'rerun_extract':     (SB / 'rerun_extract.py', '90725a641ca0262fb70090cd2582da2a'),
    '01_univariate':     (REPO / 'D_liu/verified/01_univariate_analyses.py', 'dbb153754282d8f17b359326889e0de0'),
    'harmonize_lo_inf':  (SB / 'ventral_otc/harmonize_lo_inf.py', 'c8a0ab0091445ed895336e29ad684a35'),
    'rerun_harmonize':   (SB / 'rerun_harmonize.py', '37f0f3901fbd1d283be11636a27ec95f'),
    'catall':            (SB / 'catall_harmonize_stats_2026-12-09.py', '830e0334421b4ade2d5a62bba9a06397'),
    'independent_stats': (SB / 'independent_stats_2026-12-09.py', '02447e6c00c9cf77185523526944dbf7'),
    '05_independent':    (SB / '05_stats_harmony_independent_2026-12-09.py', '3cbb1e8a13f63255d0933f842de2a1db'),
    '05_stats':          (REPO / 'D_liu/verified/05_stats_harmony.py', 'dd4843b9257b15356dbcb3c9e6aed23f'),
    'params':            (REPO / 'params.py', '3b460c0887f2f8682a98a9104c2c35c2'),
    'combat_uni':        (REPO / 'F_harmonization/combat_05b_harmonize_univariate_sqrt.py', None),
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


def to_catall(table):
    """The Dec 9 mapping, applied to an extractor contrast table in place, plus object_LOC_inf."""
    for k in list(table):
        for prefix, cope in CATALL.items():
            if k.startswith(prefix):
                table[k] = (cope, False)
    table['object_LOC_inf'] = (CATALL['object_'], False)
    return table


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
          + (', '.join(rec) or 'none'))
    for b in bad:
        print('  STOP:', b)
    miss = [str(p) for p in (DEC9, HUNI_PW, HRSA, MORE / 'peaks_P2_nosmooth_c20.csv', MORE / 'wta_nosmooth.csv',
                             INDEP_PW) if not p.exists()]
    print('inputs:', 'all present' if not miss else 'MISSING ' + ', '.join(miss))
    ok = not bad and not miss
    if ok:
        RX = load('rerun_extract')
        sess = sorted(RX.rerun_sessions(NEW))
        anc = RX.anchors()
        need = []
        for s, n in sess:
            hl = NEW / s / f'ses-{n:02d}' / 'derivatives/fsl/loc/HighLevel.gfeat'
            need += [hl / f'cope{c}.feat/stats/zstat1.nii.gz' for c in (6, 7, 8, 9)]
        gone = [p for p in need if not p.exists()]
        lx_mask = all((NEW / LX / f'ses-{anc[LX]:02d}' / 'ROIs' / f'{h}_object_LOC_inf_searchmask.nii.gz').exists()
                      for h in 'lr') if LX in anc else False
        m = to_catall(dict(load('01_univariate').CONTRASTS))
        print(f'sessions: {len(sess)} rerun sessions, LX in: {any(s == LX for s, _ in sess)}; '
              f'category-vs-all zstats missing: {len(gone)}; LX LO-inferior mask: {"yes" if lx_mask else "NO"}')
        print('contrast table for this job:', ', '.join(f'{k} {v[0]}' for k, v in m.items()))
        d9 = pd.read_csv(DEC9, usecols=['subject_id'])
        print(f'Dec 9 uni_catall: {len(d9)} rows, LX rows {int((d9.subject_id == LX).sum())}')
        ok = not gone and lx_mask and any(s == LX for s, _ in sess)
    print(f'output: {OUTD} ' + ('EXISTS (run will refuse)' if OUTD.exists() else '(not made yet)'))
    print('PLAN OK, nothing written' if ok else 'STOP')
    return ok


# ── stages ──────────────────────────────────────────────────────────────────
def stage_extract():
    fresh(OUTD / 'extract')
    RX = load('rerun_extract')
    RX.OUTX = OUTD / 'extract'                              # run_job writes OUTX/<job>/
    plain = RX.load

    def load_catall(path, name):                            # the extractor, its table set before main()
        m = plain(path, name)
        if name == JOB:
            to_catall(m.CONTRASTS)
            m.CONTROL_HEMIS = {c: ['l', 'r'] for c in m.CONTRASTS}
        return m
    RX.load = load_catall
    (LOG).mkdir(parents=True, exist_ok=True)
    with open(LOG / f'extract_{JOB}.log', 'w') as f, contextlib.redirect_stdout(f):
        RX.run_job(JOB, NEW)
    e = pd.read_csv(EXT)
    d9 = pd.read_csv(DEC9)
    cats = sorted(e['category'].unique())
    a = e[(e['subject_id'] != LX) & (e['category'] != 'object_LOC_inf')]
    m = a.merge(d9, on=KEYS_U, how='outer', suffixes=('', '_d9'), indicator=True)
    lone = int((m['_merge'] != 'both').sum())
    m = m[m['_merge'] == 'both']
    val = [c for c in d9.columns if c not in KEYS_U and c in e.columns and pd.api.types.is_numeric_dtype(d9[c])]
    diff = sum(int(((m[c] - m[c + '_d9']).abs() > 1e-9).sum() + (m[c].isna() != m[c + '_d9'].isna()).sum()) for c in val)
    print(f'extract: {len(e)} rows, LX {int((e.subject_id == LX).sum())}, object_LOC_inf {int((e.category == "object_LOC_inf").sum())}; '
          f'categories {cats}')
    print(f'  vs Dec 9 uni_catall: {len(m)} rows matched, {lone} unmatched, values differing {diff} (must be 0)')
    if lone or diff or not (e.subject_id == LX).any():
        sys.exit('STOP: the extraction does not reproduce Dec 9 or lacks LX')


def stage_harmonize():
    fresh(BASEF.parent, SWAP.parent, HZ, HYB.parent)
    lines = EXT.read_text().splitlines()
    head = lines[0].split(',')
    if any('"' in ln for ln in lines):
        sys.exit('STOP: quoted fields in the extraction; split by hand')
    ci = head.index('category')
    cat = [ln.split(',')[ci] for ln in lines[1:]]
    BASEF.parent.mkdir(parents=True)
    BASEF.write_text('\n'.join([lines[0]] + [ln for ln, c in zip(lines[1:], cat) if c != 'object_LOC_inf']) + '\n')
    LOF.write_text('\n'.join([lines[0]] + [ln for ln, c in zip(lines[1:], cat) if c in ('object_LOC', 'object_LOC_inf')]) + '\n')
    HL = load('harmonize_lo_inf')
    HL.LO = {'uni': LOF}
    text, msg = HL.build('uni', BASEF)                      # its checks, before any write
    SWAP.parent.mkdir(parents=True)
    SWAP.write_text(text)
    print('swap', msg.replace('identical to new20', 'identical to the extraction'))
    rh = load('rerun_harmonize')
    rh.H, rh.INPUTS[VERSION] = HZ, {'uni': SWAP}
    plain = rh.load

    def load_with_lx(path, name):                           # as lx_harmonize_stats_2026-12-21.py
        m = plain(path, name)
        main = m.main

        def main_with_lx():
            m.s.EXCLUDE = [s for s in m.s.EXCLUDE if s != LX]
            return main()
        m.main = main_with_lx
        return m
    rh.load = load_with_lx
    print(f'harmonize uni: {rh.run(VERSION, "uni")}')
    pw, ca = pd.read_csv(HUNI_PW), pd.read_csv(HCAT)
    for name, d in (('paper file', pw), ('category-vs-all file', ca)):
        if d.duplicated(KEYS_U).any():
            sys.exit(f'STOP: duplicate keys in the {name}')
    kp, kc = set(map(tuple, pw[KEYS_U].values)), set(map(tuple, ca[KEYS_U].values))
    if kp != kc:
        sys.exit(f'STOP: row sets differ (paper only {len(kp - kc)}, category-vs-all only {len(kc - kp)})')
    m = pw.merge(ca[KEYS_U + ['volume']], on=KEYS_U, how='left', suffixes=('', '_catall'), validate='one_to_one')
    hyb = pw.copy()
    hyb['volume'] = m['volume_catall'].to_numpy()
    HYB.parent.mkdir(parents=True)
    hyb.to_csv(HYB, index=False)
    back = pd.read_csv(HYB)
    other = [c for c in pw.columns if c != 'volume']
    same_other = back[other].equals(pw[other]) or all(
        ((back[c] - pw[c]).abs().max() < 1e-12) if pd.api.types.is_numeric_dtype(pw[c]) else back[c].equals(pw[c])
        for c in other)
    r = pd.concat([pw['volume'], back['volume']], axis=1).corr().iloc[0, 1]
    print(f'hybrid: {len(back)} rows; volume replaced in {int((back.volume != pw.volume).sum())} rows '
          f'(r = {r:.2f} with the pairwise volume); every other column identical: {same_other}')
    if not same_other:
        sys.exit('STOP: the hybrid file changed a column other than volume')


def stage_stats():
    fresh(ST)
    C = load('catall')
    C.UNI_H, C.RSA_H = HYB, HRSA
    C.RERUN_MORE, C.OUTD, C.NEW_STATS = MORE, ST, PAIRED
    C.stats()                                               # its log: stats/stats_log_catall_11-8.txt


def stage_indep():
    I = load('independent_stats')
    I.VERSIONS = {'current': (HYB, HRSA, PAIRED)}
    I.RERUN_MORE, I.OUTD = MORE, ST
    I.raw_path = lambda v: ST / f'variant_raw_{v}_voxcat_12-8.csv'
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
    keys = ['measure', 'model', 'comparison', 'hemi', 'level']
    o, n = pd.read_csv(INDEP_PW), pd.read_csv(INDEP)
    for d in (o, n):
        d[keys] = d[keys].astype(str)
    m = o.merge(n, on=keys, how='outer', suffixes=('_o', '_n'), indicator=True)
    lone = int((m['_merge'] != 'both').sum())
    m = m[m['_merge'] == 'both']
    moved = pd.Series(False, index=m.index)
    for c in DET:
        moved |= ((m[c + '_o'] - m[c + '_n']).abs() > 1e-9) | (m[c + '_o'].isna() != m[c + '_n'].isna())
    vox = m['measure'] == 'selective_voxels'
    print(f'fixed values (diff, d, chi2, n): {int((moved & vox).sum())} of {int(vox.sum())} voxel rows moved; '
          f'other rows moved: {int((moved & ~vox).sum())} of {int((~vox).sum())} (must be 0); {lone} unmatched')
    if (moved & ~vox).any() or lone:
        sys.exit('STOP: something other than the voxel counts changed')
    C = load('catall')
    C.OLD_STATS, C.NEW_STATS, C.OUTD = INDEP_PW, INDEP, ST
    C.MEASURES = list(PAPER_MEASURES)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        C.compare()
    (ST / 'changes_catall_vs_talk_11-8.csv').rename(CHANGES)
    (LOG / 'compare_vs_lo_inf.log').write_text(buf.getvalue())
    ch = pd.read_csv(CHANGES)
    lines = [ln for ln in buf.getvalue().splitlines() if ln.strip() and not ln.startswith('saved')]
    print('vs the paper now (LO inferior, voxel counts pairwise):', lines[0])
    for ln in lines[1:]:
        tag = '' if 'selective_voxels' in ln else '   (p from a new random draw; fixed values identical)'
        print(ln + tag)
    print(f'saved {CHANGES} ({len(ch)} rows)')


STAGES = {'extract': stage_extract, 'harmonize': stage_harmonize, 'stats': stage_stats,
          'indep': stage_indep, 'compare': stage_compare}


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
    print(f'DONE. Notebook v7 reads {HYB.relative_to(SB)} and {INDEP.relative_to(SB)}')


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
