"""
finish_12-8_2026-12-29.py - the three cluster runs left for the paper at 12/8. Each is its December wrapper
or script imported UNCHANGED (md5s checked); only inputs, masks and output folders are set from outside.

  tfce  tfce_lx_12-8_2026-12-24.py on the ventral parcel (no superior LOC). Every copy of lib_tfce that 02
        and 03 load builds its two masks by copying votc_ventral_{l,r}_mask.nii.gz (build_ventral_masks_v4.py
        --write-otc: the paper's whole-OTC parcel) to where the 8-label masks went. Cohort, ComBat, design,
        10,000 permutations and seed as on Dec 24. 05's cluster table gets the ventral voxel counts.
        -> sandbox/tfce_ventral_12-8_2026-12-29/
  grid  grid_li_indep_v3_12-8_2026-12-28.py (Tables 2/4: rerun |LI| codes, controls independent) on the
        LO-inferior files (lo_inf_lx_12-8_2026-12-29) -> sandbox/rerun_grid_lo_inf_12-8_2026-12-29/
  lmm   marlene_lmm.py on the same files, 12/8 cohort (its EXCLUDE + the 11/8 patient exclusions), LX
        added to its surgery table as Hemi -> sandbox/lmm_lo_inf_12-8_2026-12-29/
Each part runs in its own python process, as in December, so no module state carries over.

Usage (fmri env, compute node, FSL sourced), from /user_data/csimmon2/git_repos/sym_pt/sandbox:
  python -u finish_12-8_2026-12-29.py plan      every check; writes nothing
  python -u finish_12-8_2026-12-29.py submit    writes the TFCE and grid job scripts, submits both
                                                (PART=gpu python ... submit if cpu is full)
  python -u finish_12-8_2026-12-29.py lmm       marlene_lmm, interactive (minutes)
  python -u finish_12-8_2026-12-29.py collect   after both arrays: cluster table, Tables 2/4, and what
                                                changed against the paper's current ones
  (job harm | job tfce N | run N are what the array tasks call)
"""
import contextlib
import hashlib
import importlib.util
import os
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
LO = SB / 'lo_inf_lx_12-8_2026-12-29'                                     # today's LO-inferior version
HUNI = LO / 'harmonized/lo_inf_lx/univariate_v1_harmonized_sqrt.csv'
HRSA = LO / 'harmonized/lo_inf_lx/rsa_v1_harmonized.csv'
VENTRAL = {h: SB / 'ventral_otc' / f'votc_ventral_{h}_mask.nii.gz' for h in 'lr'}
TF_OUT, TF_OLD = SB / 'tfce_ventral_12-8_2026-12-29', SB / 'tfce_lx_12-8'
GR_OUT, GR_OLD = SB / 'rerun_grid_lo_inf_12-8_2026-12-29', SB / 'rerun_grid_li_indep_v3_12-8_2026-12-28'
LMM_OUT = SB / 'lmm_lo_inf_12-8_2026-12-29'
VERSION = 'P2_12-8_lo_inf_indep3'
OLD_VERSION = 'P2_12-8_LIrerun_indep3 | pt_excl'                          # the paper's Tables 2/4 now
PT_EXCL = {'sub-010', 'sub-075', 'sub-076', 'sub-078', 'sub-082'}        # 11/8 patient exclusions
LX = 'sub-137'
SCRIPTS = {   # name: (path, md5 from the runbook / handoff / branch outputs-12-28; None = printed for the record)
    'tfce_lx':          (SB / 'tfce_lx_12-8_2026-12-24.py', 'd981851951a81d8503d62181b83706bd'),
    'lib_tfce':         (REPO / 'pipeline/2_extraction/lib_tfce.py', '08c6e13706f5b761e3ebbafacd942157'),
    '02_harmonize':     (REPO / 'pipeline/3_harmonization/02_harmonize.py', 'c58a6d392d0d7e368c77d8dea3e8377d'),
    '03_tfce':          (REPO / 'pipeline/3_harmonization/03_tfce.py', '76356be6f0a71290eaeeb8aeea925737'),
    '05_stats':         (REPO / 'D_liu/verified/05_stats_harmony.py', 'dd4843b9257b15356dbcb3c9e6aed23f'),
    'grid_li_indep_v3': (SB / 'grid_li_indep_v3_12-8_2026-12-28.py', 'c047b1d824b535e21dd20c769e8c7848'),
    'rerun_grid_v2':    (SB / 'rerun_grid_v2.py', '3d467cd817be091dabb1d42cca591365'),
    '04_marlene_grid':  (REPO / 'pipeline/4_analyses/04_marlene_grid.py', 'ba18961fe533b3542d07b69fe99a35c9'),
    'grid_cohort':      (REPO / 'pipeline/4_analyses/grid_cohort.py', '230e50c11437213101fa2894268a9df2'),
    'marlene_lmm':      (REPO / 'marlene_lmm.py', 'ca566b7d682cb8b6f31ac01f2423fb55'),
    'lmm_cohort':       (REPO / 'D_liu/verified/grid_cohort.py', None),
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


def me():
    return str(Path(__file__).resolve())


def sub(*args, env=None):
    """This file again, in a new python process."""
    return subprocess.run([sys.executable, '-u', me(), *args], env=env).returncode


# ── TFCE on the ventral parcel ────────────────────────────────────────────────
def ventral_builder(v):
    """lib_tfce's build_votc_masks_and_save, for the copy v: the ventral masks, copied to v.OUT_DIR."""
    def build():
        out = {}
        for h in ('l', 'r'):
            dst = Path(v.OUT_DIR) / f'votc_{h}_mask.nii.gz'
            shutil.copyfile(VENTRAL[h], dst)
            out[h] = dst
        return out
    v.build_votc_masks_and_save = build


def ventral_counts():
    import nibabel as nib
    return {h: int((nib.load(str(VENTRAL[h])).get_fdata() > 0).sum()) for h in 'lr'}


def tfce_wrapper():
    TL = load('tfce_lx')
    TL.OUT = TF_OUT
    TL.STATS_COHORT = HUNI                                  # its cohort check: today's stats files
    TL.__file__ = me()                                      # its write() puts this file in the job scripts
    plain = TL.load

    def load_ventral(path, name):                           # every module tfce_lx loads, patched on the way
        m = plain(path, name)
        p = Path(path).resolve()
        if p == Path(TL.LIB).resolve():                     # lib_tfce copies tfce_lx loads itself
            ventral_builder(m)
        elif p == Path(TL.H02).resolve():                   # 02 loads its own lib_tfce inside tfce()
            inner = m._load

            def _load(lname, lpath):
                x = inner(lname, lpath)
                if lname == 'lib_tfce':
                    ventral_builder(x)
                return x
            m._load = _load
        elif p == Path(TL.T03).resolve():                   # 03 loads lib_tfce at import, as v
            ventral_builder(m.v)
        elif p == Path(TL.STATS).resolve():                 # cluster table: % of the ventral parcel
            m.OTC_VOXELS = ventral_counts()
        return m
    TL.load = load_ventral
    return TL


def plan_tfce():
    import nibabel as nib
    import numpy as np
    TL = tfce_wrapper()
    ok, _ = TL.plan()
    old = {h: TF_OLD / 'tfce_votc_harmonized' / f'votc_{h}_mask.nii.gz' for h in 'lr'}
    miss = [str(p) for p in [*VENTRAL.values(), *old.values()] if not p.exists()]
    if miss:
        print('STOP: masks missing:', ', '.join(miss))
        return False
    same = {}
    for h in 'lr':
        a, b = nib.load(str(VENTRAL[h])), nib.load(str(old[h]))
        same[h] = a.shape == b.shape and np.allclose(a.affine, b.affine)
    n, n8 = ventral_counts(), {h: int((nib.load(str(old[h])).get_fdata() > 0).sum()) for h in 'lr'}
    print(f'ventral masks: L {n["l"]:,} / R {n["r"]:,} voxels (Dec 24 8-label: L {n8["l"]:,} / R {n8["r"]:,}); '
          f'same grid as Dec 24: ' + ', '.join(f'{h} {"yes" if v else "NO"}' for h, v in same.items()))
    return ok and all(same.values())


def write_tfce():
    TL = tfce_wrapper()
    TL.write()                                              # plan + job scripts (calling this file)


def job_tfce(args):
    TL = tfce_wrapper()
    if args[0] == 'harm':
        TL.job_harm()
    elif args[0] == 'tfce' and len(args) > 1:
        TL.job_tfce(args[1])
    else:
        sys.exit('usage: job harm | job tfce <1-8>')


def collect_tfce():
    TL = tfce_wrapper()
    log = TF_OUT / 'collect.log'
    with open(log, 'w') as f, contextlib.redirect_stdout(f):
        TL.collect()                                        # 05's own cluster table, -> tfce_clusters_12-8.csv
    new = pd.read_csv(TF_OUT / 'tfce_clusters_12-8.csv')
    old = pd.read_csv(TF_OLD / 'tfce_clusters_12-8.csv')
    def by_test(d):
        d = d[d['n_voxels'].notna()] if 'n_voxels' in d else d.iloc[0:0]
        return d.groupby(['category', 'hemi', 'direction'])['n_voxels'].agg(['count', 'sum', 'max'])
    t = by_test(old).join(by_test(new), how='outer', lsuffix='_8label', rsuffix='_ventral').fillna(0).astype(int)
    missing = int(new['note'].notna().sum()) if 'note' in new else 0
    print(f'TFCE clusters (corrp > .95), by test: count / total voxels / largest; maps missing: {missing}')
    for (c, h, d), r in t.iterrows():
        print(f'  {c:6s} {h} {d:7s}  8-label {r.count_8label:2d} / {r.sum_8label:4d} / {r.max_8label:4d}   '
              f'ventral {r.count_ventral:2d} / {r.sum_ventral:4d} / {r.max_ventral:4d}')
    print(f'  full table: {TF_OUT / "tfce_clusters_12-8.csv"} (Table S1 and Fig 7 come from notebook v6)')


# ── Tables 2/4 on the LO-inferior files ───────────────────────────────────────
def grid_wrapper():
    GL = load('grid_li_indep_v3')                          # at import it loads rerun_grid_v2 as GL.G
    GL.OUT, GL.COPY = GR_OUT, GR_OUT / '04_marlene_grid_li-rerun_indep_v3.py'
    GL.G.OUT = GR_OUT
    GL.G.VERSIONS = {VERSION: (HUNI, HRSA)}
    GL.JOB_RUNS = [(VERSION, 'pt_excl')]
    GL.G.RUNS = list(GL.JOB_RUNS)
    GL.__file__ = me()                                      # its write() puts this file in the job script
    return GL


def plan_grid():
    return grid_wrapper().plan()


def write_grid():
    grid_wrapper().write()


def run_grid(i):
    grid_wrapper().run(int(i))


def collect_grid():
    GL = grid_wrapper()
    GL.G.RUNS = [('P0_record', 'A0_record')] + GL.JOB_RUNS
    with open(GR_OUT / 'collect.log', 'w') as f, contextlib.redirect_stdout(f):
        GL.G.collect()                                      # rerun_grid's own collect (V3 specs and signs)
    keys = ['table', 'comparison', 'column']
    new = pd.read_csv(GR_OUT / 'tables_2_4_by_version.csv')
    old = pd.read_csv(GR_OLD / 'tables_2_4_by_version.csv')
    rec = new[new['version'].str.startswith('P0_record')].merge(
        old[old['version'].str.startswith('P0_record')], on=keys, suffixes=('', '_old'))
    same_rec = bool(len(rec) and ((rec['beta'] - rec['beta_old']).abs() < 1e-9).all())
    m = new[new['version'] == f'{VERSION} | pt_excl'].merge(old[old['version'] == OLD_VERSION], on=keys,
                                                           suffixes=('', '_old'))
    print(f'Tables 2/4: {len(m)} cells (both-division LO -> LO inferior); record column reproduced: {same_rec}')
    for r in m.itertuples():
        flag = ' <- significance' if (r.p < .05) != (r.p_old < .05) else ''
        flag += ' <- sign' if (r.beta > 0) != (r.beta_old > 0) else ''
        print(f'  T{r.table} {r.comparison:28s} {r.column:6s}  {r.beta_old:+.2f} p {r.p_old:.3f} -> '
              f'{r.beta:+.2f} p {r.p:.3f}{flag}')


# ── marlene_lmm at 12/8 ───────────────────────────────────────────────────────
def plan_lmm():
    ok = all(p.exists() for p in (HUNI, HRSA))
    c = importlib.util.spec_from_file_location('lmm_cohort_plan', str(SCRIPTS['lmm_cohort'][0]))
    cm = importlib.util.module_from_spec(c)
    c.loader.exec_module(cm)
    excl = sorted(set(cm.EXCLUDE) | PT_EXCL)
    print(f'lmm: inputs {"present" if ok else "MISSING"}; EXCLUDE = its {sorted(cm.EXCLUDE)} + the 11/8 patients '
          f'-> {len(excl)} subjects; LX added to the surgery table as Hemi; age cap 23')
    if ok:
        ok = surg_covered(lmm_module())
    fresh_ok = not LMM_OUT.exists()
    print(f'lmm output: {LMM_OUT} ' + ('(not made yet)' if fresh_ok else 'EXISTS (lmm will refuse)'))
    return ok


def lmm_module():
    M = load('marlene_lmm')
    M.UNI, M.RSA = HUNI, HRSA
    M.EXCLUDE = sorted(set(M.EXCLUDE) | PT_EXCL)
    M.SURG = {**M.SURG, LX: 'Hemi'}                         # LX: hemispherotomy, coded with the hemispherectomies
    return M


def surg_covered(M):
    """Comparison 3 adds resection type only for patients in SURG: every 12/8 patient must be there."""
    with contextlib.redirect_stdout(open(os.devnull, 'w')):
        _, pat = M.load_measure('peak_z')
    pts = sorted(pat['subject_id'].unique())
    out = sorted(set(pts) - set(M.SURG))
    kinds = pd.Series([M.SURG[s] for s in pts if s in M.SURG]).value_counts().to_dict()
    print(f'lmm surgery table: {len(pts)} patients in the cohort, {kinds}; missing: {out or "none"}')
    return not out


def run_lmm():
    fresh(LMM_OUT)
    import numpy as np
    M = lmm_module()
    if not surg_covered(M):
        sys.exit('STOP: patients missing from the surgery table')
    LMM_OUT.mkdir(parents=True)
    csv = LMM_OUT / 'lmm_12-8_lo_inf.csv'
    argv, sys.argv = sys.argv, [str(SCRIPTS['marlene_lmm'][0]), '--csv', str(csv)]
    try:
        with open(LMM_OUT / 'lmm_log.txt', 'w') as f, contextlib.redirect_stdout(f):
            M.main()
    finally:
        sys.argv = argv
    d = pd.read_csv(csv)
    d = d[d['model'] == 'primary']
    print(f'lmm: {len(d)} models -> {csv}  (full printout: lmm_log.txt)')
    for r in d.itertuples():
        surg = f'  surg {r.surg_beta:+.2f} p {r.surg_p:.3f}' if r.comparison == 3 and not np.isnan(r.surg_beta) else ''
        conv = '' if r.converged else '  NOT CONVERGED'
        print(f'  {r.measure:15s} {r.comparison} n {r.n_a}/{r.n_b}  chi2({r.df:.0f}) {r.chi2:6.2f} p {r.p:.3f}  '
              f'age {r.age_beta:+.3f} p {r.age_p:.3f}{surg}{conv}')


# ── top level ────────────────────────────────────────────────────────────────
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
    if bad:
        return False
    ok = True
    for part in ('tfce', 'grid', 'lmm'):
        print(f'-- {part}', flush=True)
        ok = (sub('_plan', part) == 0) and ok
    print('PLAN OK, nothing written' if ok else 'STOP')
    return ok


def submit():
    if not plan():
        sys.exit('STOP: nothing written')
    fresh(TF_OUT, GR_OUT)
    for part in ('tfce', 'grid'):
        if sub('_write', part):
            sys.exit(f'STOP: writing the {part} jobs failed')
    env = dict(os.environ, PART=os.environ.get('PART', 'cpu'))
    for sh in (TF_OUT / 'submit_tfce.sh', GR_OUT / 'submit_grid.sh'):
        if subprocess.run(['bash', str(sh)], env=env).returncode:
            sys.exit(f'STOP: {sh} failed')
    print('submitted. When squeue shows no tf_ or grid_lii3 jobs: python -u finish_12-8_2026-12-29.py collect')


def collect():
    maps = [TF_OUT / 'tfce_votc_harmonized' / f'{c}_{h}_pt_vs_ctrl' / f'rand_tfce_corrp_tstat{t}.nii.gz'
            for c in ('face', 'house', 'object', 'word') for h in 'lr' for t in (1, 2)]
    gone = [p for p in maps + [GR_OUT / f'grid_{VERSION}__pt_excl.csv'] if not p.exists()]
    if gone:                                                # nothing is written until every job has finished
        sys.exit(f'STOP: {len(gone)} array outputs not there yet (jobs still running?), e.g. {gone[0]}')
    for part in ('tfce', 'grid'):
        if sub('_collect', part):
            sys.exit(f'STOP: {part} collect failed')


INTERNAL = {('_plan', 'tfce'): plan_tfce, ('_plan', 'grid'): plan_grid, ('_plan', 'lmm'): plan_lmm,
            ('_write', 'tfce'): write_tfce, ('_write', 'grid'): write_grid,
            ('_collect', 'tfce'): collect_tfce, ('_collect', 'grid'): collect_grid}

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['plan']:
        sys.exit(0 if plan() else 1)
    elif a == ['submit']:
        submit()
    elif a == ['lmm']:
        run_lmm()
    elif a == ['collect']:
        collect()
    elif a[:1] == ['job']:
        job_tfce(a[1:])
    elif a[:1] == ['run'] and len(a) == 2:
        run_grid(a[1])
    elif tuple(a) in INTERNAL:
        r = INTERNAL[tuple(a)]()
        sys.exit(0 if r in (None, True) else 1)
    else:
        sys.exit(__doc__)
