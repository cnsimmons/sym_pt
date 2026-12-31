"""
rsa_catall_12-8_2026-12-31.py - between-category and preferred-category similarity with every RSA sphere centred on
the category-vs-all peak (copes 6-9), at 12/8, LO inferior; with the category-vs-all univariate file (voxels_catall)
and peaks (peaks_catall), every parcel measure is then on category vs all. C.S. decision 2026-12-31.

How (every script imported UNCHANGED, md5s checked in plan; each stage in its own python process):
  extract    rerun_extract.py's own RSA job for every rerun session (LX included), with the
             extractor's ROI table set to category vs all as on Dec 9 (rerun_extract_catall_v2 --measure rsa:
             face 6, house 7, object 8, word 9, evc 19) plus object_LOC_inf on cope 8.
             Check: every non-LX row equals Dec 9's rsa_catall (same code, same data).
  harmonize  harmonize_lo_inf's build() for RSA: object_LOC rows take their object_LOC_inf values;
             rerun_harmonize's run(), LX in the fit.
  stats      catall's stats() on voxels_catall's category-vs-all univariate file, this RSA file and
             peaks_catall's peaks
  indep      independent_stats' run_variant / merge (independent control tests)
  compare    against the paper's current stats: voxel-count rows must keep their fixed values, and peak rows
             must equal peaks_catall's; then every change in significance.
Writes only sandbox/rsa_catall_12-8_2026-12-31/.

Usage (fmri env, compute node), from /user_data/csimmon2/git_repos/sym_pt/sandbox:
  python -u rsa_catall_12-8_2026-12-31.py plan     checks only; writes nothing
  python -u rsa_catall_12-8_2026-12-31.py run      all stages (the RSA extraction takes the longest)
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
OUTD = SB / 'rsa_catall_12-8_2026-12-31'
LOG = OUTD / 'logs'
JOB = 'rsa_catall_lo_inf'                                   # starts 'rsa', no '_rec', no '20': plain RSA job
EXT = OUTD / 'extract' / JOB / 'rsa_v1.csv'
DEC9 = SB / 'rerun_extract/rsa_catall/rsa_v1.csv'           # Dec 9 category-vs-all RSA extraction (no LX)
VOX = SB / 'voxels_catall_12-8_2026-12-29'                  # category-vs-all univariate (12-29)
PKS = SB / 'peaks_catall_12-8_2026-12-31'                   # category-vs-all peaks and the peak look (12-31)
HUNI_CA = VOX / 'harmonized/catall_lo_inf_lx/univariate_v1_harmonized_sqrt.csv'
HYB = VOX / 'hybrid/univariate_v1_harmonized_sqrt.csv'      # the paper's univariate file now
MORE = PKS / 'more'                                         # category-vs-all peaks; WTA unchanged
PAPER = VOX / 'stats/stats_results_current_independent_voxcat_12-8.csv'          # the paper's stats now
PEAKLOOK = PKS / 'stats/stats_results_current_independent_univcat_12-8.csv'      # 12-31 peak look
BASEF, LOF = OUTD / 'lo_split/rsa_v1.csv', OUTD / 'lo_split/rsa_lo.csv'
SWAP = OUTD / 'swapped/rsa_v1.csv'
HZ, VERSION = OUTD / 'harmonized', 'rsa_catall_lo_inf_lx'
HRSA_CA = HZ / VERSION / 'rsa_v1_harmonized.csv'
ST = OUTD / 'stats'
PAIRED = ST / 'stats_results_allcat_12-8.csv'
INDEP = ST / 'stats_results_current_independent_allcat_12-8.csv'
CHANGES = ST / 'changes_allcat_vs_paper_12-8.csv'
KEYS_R = ['subject_id', 'session', 'hemi', 'category', 'pair']
CATALL = {'face_': 6, 'house_': 7, 'object_': 8, 'word_': 9}  # Dec 9 rerun_extract_catall mapping; evc stays 19
PAPER_MEASURES = ['peak_distance', 'peak_selectivity', 'selective_voxels', 'distinctiveness', 'geometry']
KEYS = ['measure', 'model', 'comparison', 'hemi', 'level']
DET = ['diff', 'cohens_d', 'omnibus_chi2', 'n_a', 'n_b']
SCRIPTS = {   # name: (path, md5 or its first 8 characters as printed on the cluster)
    'rerun_extract':     (SB / 'rerun_extract.py', '90725a641ca0262fb70090cd2582da2a'),
    '04_multivariate':   (REPO / 'D_liu/verified/04_multivariate_analyses.py', 'a7946af10fc51205bbd64d2907d1c5f7'),
    'harmonize_lo_inf':  (SB / 'ventral_otc/harmonize_lo_inf.py', 'c8a0ab0091445ed895336e29ad684a35'),
    'rerun_harmonize':   (SB / 'rerun_harmonize.py', '37f0f3901fbd1d283be11636a27ec95f'),
    'combat_rsa':        (REPO / 'F_harmonization/combat_06_harmonize_rsa.py', 'c08695c5'),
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


def to_catall(table):
    """The Dec 9 mapping, applied to an extractor ROI table in place, plus object_LOC_inf."""
    for k in list(table):
        for prefix, cope in CATALL.items():
            if k.startswith(prefix):
                table[k] = (cope, False)
    table['object_LOC_inf'] = (CATALL['object_'], False)
    return table


def same_fixed(a, b, measures):
    """Rows of these measures: fixed values (diff, d, chi2, n) identical? -> (n rows, n moved, n unmatched)."""
    a, b = a[a['measure'].isin(measures)].copy(), b[b['measure'].isin(measures)].copy()
    for d in (a, b):
        d[KEYS] = d[KEYS].astype(str)
    m = a.merge(b, on=KEYS, how='outer', suffixes=('_a', '_b'), indicator=True)
    lone, m = int((m['_merge'] != 'both').sum()), m[m['_merge'] == 'both']
    mv = pd.Series(False, index=m.index)
    for c in DET:
        mv |= ((m[c + '_a'] - m[c + '_b']).abs() > 1e-9) | (m[c + '_a'].isna() != m[c + '_b'].isna())
    return len(m), int(mv.sum()), lone


# ── plan ────────────────────────────────────────────────────────────────────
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
    need = [DEC9, HUNI_CA, HYB, MORE / 'peaks_P2_nosmooth_c20.csv', MORE / 'wta_nosmooth.csv', PAPER, PEAKLOOK]
    miss = [str(p) for p in need if not p.exists()]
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
            need += [hl / f'cope{c}.feat/stats/cope1.nii.gz' for c in (15, 16, 17, 18)]
        gone = [p for p in need if not p.exists()]
        lx_mask = all((NEW / LX / f'ses-{anc[LX]:02d}' / 'ROIs' / f'{h}_object_LOC_inf_searchmask.nii.gz').exists()
                      for h in 'lr') if LX in anc else False
        m = to_catall(dict(load('04_multivariate').ROIS))
        print(f'sessions: {len(sess)} rerun sessions, LX in: {any(s == LX for s, _ in sess)}; peak zstats (6-9) and '
              f'pattern copes (15-18) missing: {len(gone)}; LX LO-inferior mask: {"yes" if lx_mask else "NO"}')
        print('ROI table for this job:', ', '.join(f'{k} {v[0]}' for k, v in m.items()))
        d9 = pd.read_csv(DEC9, usecols=['subject_id'])
        print(f'Dec 9 rsa_catall: {len(d9)} rows, LX rows {int((d9.subject_id == LX).sum())}')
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

    def load_catall(path, name):                            # the extractor, its ROI table set before main()
        m = plain(path, name)
        if name == JOB:
            to_catall(m.ROIS)
        return m
    RX.load = load_catall
    LOG.mkdir(parents=True, exist_ok=True)
    with open(LOG / f'extract_{JOB}.log', 'w') as f, contextlib.redirect_stdout(f):
        RX.run_job(JOB, NEW)
    e, d9 = pd.read_csv(EXT), pd.read_csv(DEC9)
    a = e[(e['subject_id'] != LX) & (e['category'] != 'object_LOC_inf')]
    m = a.merge(d9, on=KEYS_R, how='outer', suffixes=('', '_d9'), indicator=True)
    lone, m = int((m['_merge'] != 'both').sum()), m[m['_merge'] == 'both']
    val = [c for c in d9.columns if c not in KEYS_R and c in e.columns and pd.api.types.is_numeric_dtype(d9[c])]
    diff = sum(int(((m[c] - m[c + '_d9']).abs() > 1e-9).sum() + (m[c].isna() != m[c + '_d9'].isna()).sum()) for c in val)
    print(f'extract: {len(e)} rows, LX {int((e.subject_id == LX).sum())}, object_LOC_inf {int((e.category == "object_LOC_inf").sum())}')
    print(f'  vs Dec 9 rsa_catall: {len(m)} rows matched, {lone} unmatched, values differing {diff} (must be 0)')
    if lone or diff or not (e.subject_id == LX).any():
        sys.exit('STOP: the extraction does not reproduce Dec 9 or lacks LX')


def stage_harmonize():
    fresh(BASEF.parent, SWAP.parent, HZ)
    lines = EXT.read_text().splitlines()
    if any('"' in ln for ln in lines):
        sys.exit('STOP: quoted fields in the extraction; split by hand')
    ci = lines[0].split(',').index('category')
    cat = [ln.split(',')[ci] for ln in lines[1:]]
    BASEF.parent.mkdir(parents=True)
    BASEF.write_text('\n'.join([lines[0]] + [ln for ln, c in zip(lines[1:], cat) if c != 'object_LOC_inf']) + '\n')
    LOF.write_text('\n'.join([lines[0]] + [ln for ln, c in zip(lines[1:], cat) if c in ('object_LOC', 'object_LOC_inf')]) + '\n')
    HL = load('harmonize_lo_inf')
    HL.LO = {'rsa': LOF}
    text, msg = HL.build('rsa', BASEF)                      # its checks, before any write
    SWAP.parent.mkdir(parents=True)
    SWAP.write_text(text)
    print('swap', msg.replace('identical to new20', 'identical to the extraction'))
    rh = load('rerun_harmonize')
    rh.H, rh.INPUTS[VERSION] = HZ, {'rsa': SWAP}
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
    print(f'harmonize rsa: {rh.run(VERSION, "rsa")}')
    h = pd.read_csv(HRSA_CA, usecols=['subject_id'])
    print(f'harmonized RSA: {len(h)} rows, LX {int((h.subject_id == LX).sum())}')
    if not (h.subject_id == LX).any():
        sys.exit('STOP: LX missing from the harmonized RSA file')


def stage_stats():
    fresh(ST)
    C = load('catall')
    C.UNI_H, C.RSA_H = HUNI_CA, HRSA_CA
    C.RERUN_MORE, C.OUTD, C.NEW_STATS = MORE, ST, PAIRED
    C.stats()


def stage_indep():
    I = load('independent_stats')
    I.VERSIONS = {'current': (HUNI_CA, HRSA_CA, PAIRED)}
    I.RERUN_MORE, I.OUTD = MORE, ST
    I.raw_path = lambda v: ST / f'variant_raw_{v}_allcat_12-8.csv'
    I.merged_path = lambda v: INDEP
    fresh(I.raw_path('current'), INDEP)
    I.run_variant('current')
    I.merge('current')


def stage_compare():
    fresh(CHANGES, ST / 'changes_catall_vs_talk_11-8.csv')
    new, paper, look = pd.read_csv(INDEP), pd.read_csv(PAPER), pd.read_csv(PEAKLOOK)
    n1, mv1, l1 = same_fixed(paper, new, ['selective_voxels'])
    n2, mv2, l2 = same_fixed(look, new, ['peak_selectivity', 'peak_distance'])
    print(f'checks: voxel-count rows unchanged from the paper: {n1 - mv1} of {n1} ({l1} unmatched); '
          f'peak rows identical to the 12-31 peak look: {n2 - mv2} of {n2} ({l2} unmatched)')
    if mv1 or l1 or mv2 or l2:
        sys.exit('STOP: voxel counts or peaks differ from what they must be')
    C = load('catall')
    C.OLD_STATS, C.NEW_STATS, C.OUTD = PAPER, INDEP, ST
    C.MEASURES = list(PAPER_MEASURES)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        C.compare()
    (ST / 'changes_catall_vs_talk_11-8.csv').rename(CHANGES)
    LOG.mkdir(parents=True, exist_ok=True)
    (LOG / 'compare_vs_paper.log').write_text(buf.getvalue())
    lines = [ln for ln in buf.getvalue().splitlines() if ln.strip() and not ln.startswith('saved')]
    print('vs the paper now (pairwise peaks and spheres):', lines[0])
    for ln in lines[1:]:
        print(ln)
    print('saved', CHANGES)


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
    print(f'DONE. Every parcel measure is now on category vs all: {HUNI_CA.relative_to(SB)}, '
          f'{HRSA_CA.relative_to(SB)}, {MORE.relative_to(SB)}, {INDEP.relative_to(SB)}')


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
