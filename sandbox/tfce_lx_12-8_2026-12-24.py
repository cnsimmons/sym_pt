#!/usr/bin/env python3
"""
tfce_lx_12-8_2026-12-24.py - TFCE (Fig 7, Table S1) for the 12/8 cohort on the new20 maps,
running the pipeline's own TFCE code UNCHANGED:
  pipeline/3_harmonization/02_harmonize.py   its TFCE block, tfce()  (ComBat on the VOTC maps)
  pipeline/3_harmonization/03_tfce.py        randomise on the harmonized maps
  pipeline/2_extraction/lib_tfce.py          subjects, masks, design, randomise call (both use it)
  D_liu/verified/05_stats_harmony.py         tfce_clusters(), the cluster table (collect)

Replaced from outside, the way rerun_extract.py and rerun_harmonize.py do it:
  maps     params.processed_dir -> /user_data/csimmon2/sym_pt_rerun (0 mm FEAT + cope 20 tree;
           TFCE reads the zstat1_mni maps of copes 6-9)
  cohort   params.skip_subs += the 11/8 exclusions (010 075 076 078 082). lib_tfce's own
           TFCE_EXCLUDE (027 084 091 095 096) and rules (first post-op session, nonOTC out)
           are unchanged, and the ComBat fit uses this cohort: the scripts' own TFCE rule.
  outputs  sandbox/tfce_lx_12-8/ only. pipeline/outputs and the record's group_results are
           never written.
Unchanged: masks, ComBat setup (scanner batch; age, sex, group kept; one fit per hemisphere),
threshold 0, design, 10,000 permutations, seed 42, TFCE.
One difference in how 03 runs: its 8 tests run as 8 array tasks instead of one loop. The two
VOTC masks 03 writes are built once, by 03's own function, in the harmonize job, so the tasks
do not all rewrite the same two files at the same moment.

Usage (fmri env), from /user_data/csimmon2/git_repos/sym_pt/sandbox:
  python tfce_lx_12-8_2026-12-24.py plan       checks only; writes nothing
  python tfce_lx_12-8_2026-12-24.py write      output folder, job scripts, submit_tfce.sh
  PART=cpu bash tfce_lx_12-8/submit_tfce.sh    harmonize job, then the 8 tests (PART=gpu if
                                               sinfo shows cpu full)
  python tfce_lx_12-8_2026-12-24.py collect    after the 8 tests: tfce_clusters_12-8.csv
"""
import argparse
import importlib.util
import sys
from pathlib import Path

sys.dont_write_bytecode = True     # importing the record's scripts must not write __pycache__

REPO  = Path('/user_data/csimmon2/git_repos/sym_pt')
PIPE  = REPO / 'pipeline'
NEW   = Path('/user_data/csimmon2/sym_pt_rerun')
OUT   = REPO / 'sandbox' / 'tfce_lx_12-8'
LIB   = PIPE / '2_extraction' / 'lib_tfce.py'
H02   = PIPE / '3_harmonization' / '02_harmonize.py'
T03   = PIPE / '3_harmonization' / '03_tfce.py'
STATS = REPO / 'D_liu' / 'verified' / '05_stats_harmony.py'
STATS_COHORT = REPO / 'sandbox' / 'rerun_harmonize' / 'new20lx' / 'univariate_v1_harmonized_sqrt.csv'
SCANNER_ROI  = REPO / 'F_harmonization' / 'sub_info_scanner.csv'   # compared, not used
EXCLUDE_PATIENTS = ['sub-010', 'sub-075', 'sub-076', 'sub-078', 'sub-082']        # 11/8
STATS_EXCLUDE = ['sub-017', 'sub-091', 'sub-095', 'sub-096', 'sub-027', 'sub-084'] + EXCLUDE_PATIENTS
EXPECT = {'control': 36, 'l': 12, 'r': 8}      # controls, LH-intact, RH-intact (12/8)
LX = 'sub-137'
FSL_ENV = 'export FSLDIR=/opt/fsl/6.0.3; . $FSLDIR/etc/fslconf/fsl.sh; export PATH=$FSLDIR/bin:$PATH'
COMMON = '--nodes=1 --ntasks=1 --cpus-per-task=1'


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def swap_params():
    """pipeline/params.py, which every script below imports: new tree, 11/8 exclusions added."""
    sys.path.insert(0, str(PIPE))
    import params
    if Path(params.__file__).resolve() != (PIPE / 'params.py').resolve():
        sys.exit(f'STOP: params came from {params.__file__}, not {PIPE / "params.py"}')
    params.processed_dir = str(NEW)
    params.skip_subs = list(params.skip_subs) + [s[4:] for s in EXCLUDE_PATIENTS]
    return params


def tests(v):
    return [(c, h) for c in v.CATEGORIES for h in v.HEMIS]      # 03's own loop order


def key(info):
    return 'control' if info['group'] == 'control' else (info['hemi'] if info['group'] == 'OTC' else '?')


def t03():
    """03_tfce.py with its three locations swapped (it loads lib_tfce itself)."""
    t = load(T03, 't03')
    t.HARM = OUT / 'combat_harmonized'
    t.OUT_DIR = OUT / 'tfce_votc_harmonized'
    t.HARM_MAPS = t.OUT_DIR / 'harmonized_subject_maps'
    return t


# ── plan ─────────────────────────────────────────────────────────────────────
def plan():
    import pandas as pd
    swap_params()
    v = load(LIB, 'lib_tfce_plan')
    h = load(H02, 'h02_plan')
    subs = v.load_subjects()
    bad, say = [], print

    n = {k: sum(key(i) == k for i in subs.values()) for k in EXPECT}
    odd = sorted(s for s, i in subs.items() if key(i) not in EXPECT)
    say(f'maps: {NEW}  (params from {PIPE / "params.py"})')
    say(f'cohort: {len(subs)} subjects: controls {n["control"]}, LH-intact {n["l"]}, RH-intact {n["r"]}'
        f'  (expected {EXPECT["control"]}/{EXPECT["l"]}/{EXPECT["r"]})')
    if n != EXPECT or odd:
        bad.append(f'cohort counts {n}, unexpected groups {odd}')
    lx = subs.get(LX)
    say(f'LX ({LX}): ' + (f'in, intact hemisphere {lx["hemi"]}, ses-{lx["session"]}' if lx else 'NOT in the cohort'))
    if not lx or lx['group'] != 'OTC' or lx['hemi'] != 'l':
        bad.append(f'LX: {lx}')
    gone = sorted(set(subs) & set(STATS_EXCLUDE))
    say(f'excluded subjects in the cohort: {gone or "none"}')
    if gone:
        bad.append(f'excluded subjects present: {gone}')

    stats = set(pd.read_csv(STATS_COHORT, usecols=['subject_id'])['subject_id']) - set(STATS_EXCLUDE)
    a, b = sorted(set(subs) - stats), sorted(stats - set(subs))
    say(f'same subjects as the 12/8 stats ({STATS_COHORT.parent.name} minus EXCLUDE, {len(stats)}): '
        + ('yes' if not (a or b) else f'NO: only here {a}; only in the stats {b}'))
    if a or b:
        bad.append('cohort differs from the 12/8 stats cohort')

    copes = v.COPES_BY_MODE[h.TFCE_MODE]
    miss = [str(v.get_zstat_path(s, i['session'], i['first_session'], c))
            for s, i in subs.items() for c in copes.values()
            if not v.get_zstat_path(s, i['session'], i['first_session'], c).exists()]
    say(f'input maps: {len(subs) * len(copes)} expected (copes {sorted(copes.values())}), '
        f'{len(miss)} missing' + (': ' + '; '.join(miss[:5]) if miss else ''))
    if miss:
        bad.append(f'{len(miss)} input maps missing')

    scan = pd.read_csv(h.SCANNER)
    rows = {}
    for s, i in subs.items():
        r = scan[(scan['sub'] == s) & (scan['ses'] == f'ses-{i["session"]}')]
        if len(r) and not r.iloc[0][['scanner', 'age', 'sex']].isna().any():
            rows[s] = r.iloc[0][['scanner', 'age', 'sex']]
    nocov = sorted(set(subs) - set(rows))
    sites = pd.Series([str(r['scanner']) for r in rows.values()]).value_counts().to_dict()
    say(f'covariates ({Path(h.SCANNER).relative_to(REPO)}): {len(rows)} of {len(subs)} complete {sites}'
        + (f'; missing {nocov}' if nocov else ''))
    if nocov:
        bad.append(f'covariates missing for {nocov}')
    if SCANNER_ROI.exists() and SCANNER_ROI.resolve() != h.SCANNER.resolve():
        roi = pd.read_csv(SCANNER_ROI)
        diff = []
        for s, r in rows.items():
            q = roi[(roi['sub'] == s) & (roi['ses'] == f'ses-{subs[s]["session"]}')]
            if not len(q) or str(q.iloc[0]['scanner']).strip() != str(r['scanner']).strip() \
                    or str(q.iloc[0]['sex']).strip() != str(r['sex']).strip() \
                    or abs(float(q.iloc[0]['age']) - float(r['age'])) > 1e-6:
                diff.append(s)
        say(f'same covariates as {SCANNER_ROI.relative_to(REPO)}: ' + ('yes' if not diff else f'NO for {diff}'))
        if diff:
            bad.append(f'covariate files disagree for {diff}')

    for cat, hemi in tests(v):
        npt = sum(1 for i in subs.values() if i['group'] == 'OTC' and i['hemi'] == hemi)
        if cat == v.CATEGORIES[0]:
            say(f'tests, {hemi.upper()}H: {n["control"]} controls vs {npt} patients '
                f'({", ".join(c for c in v.CATEGORIES)}); 10,000 permutations, seed 42, TFCE')
    say(f'output folder: {OUT} ' + ('EXISTS (write will refuse)' if OUT.exists() else '(not made yet)'))
    say('PLAN OK, nothing written' if not bad else 'STOP:\n  ' + '\n  '.join(bad))
    return not bad, v


# ── write ────────────────────────────────────────────────────────────────────
def write():
    ok, v = plan()
    if not ok:
        sys.exit('STOP: nothing written')
    if OUT.exists():
        sys.exit(f'STOP, would overwrite: {OUT} exists')
    J, L = OUT / 'jobs', OUT / 'logs'
    J.mkdir(parents=True)
    L.mkdir()
    me = Path(__file__).resolve()
    job = lambda a: f'#!/bin/bash\n{FSL_ENV}\nset -euo pipefail\n{sys.executable} -u {me} job {a}\n'
    (J / 'harm.sh').write_text(job('harm'))
    (J / 'tfce_task.sh').write_text(job('tfce $SLURM_ARRAY_TASK_ID'))
    k = len(tests(v))
    sub = ['#!/bin/bash',
           f'# TFCE 12/8: the harmonize job, then the {k} tests once it has succeeded. Outputs: {OUT}',
           'set -uo pipefail', f'P=${{PART:-cpu}}; L={L}',
           'if squeue -u "${USER:-$(whoami)}" -h -o %j | grep -qE "^tf_(harm|rand)$"; then '
           'echo "STOP: tf_ jobs already queued"; exit 1; fi',
           f'H=$(sbatch --parsable -p $P --job-name=tf_harm {COMMON} --mem=8G --time=02:00:00 '
           f'--output=$L/tf_harm_%j.out --error=$L/tf_harm_%j.err {J}/harm.sh) || exit 1; H=${{H%%;*}}',
           f'A=$(sbatch --parsable -p $P --dependency=afterok:$H --array=1-{k} --job-name=tf_rand {COMMON} '
           f'--mem=4G --time=1-00:00:00 --output=$L/tf_rand_%A_%a.out --error=$L/tf_rand_%A_%a.err '
           f'{J}/tfce_task.sh) || exit 1',
           f'echo "partition $P: harmonize job $H; then {k} tests (array ${{A%%;*}}), which start when $H succeeds"']
    (OUT / 'submit_tfce.sh').write_text('\n'.join(sub) + '\n')
    for p in [J / 'harm.sh', J / 'tfce_task.sh', OUT / 'submit_tfce.sh']:
        p.chmod(0o755)
    print(f'wrote {OUT}/submit_tfce.sh and jobs/harm.sh, jobs/tfce_task.sh ({k} tasks)')


# ── jobs ─────────────────────────────────────────────────────────────────────
def job_harm():
    import numpy as np
    import nibabel as nib
    swap_params()
    h = load(H02, 'h02')
    h.TFCE_IN, h.TFCE_OUT, h.FITS = OUT / 'combat_inputs', OUT / 'combat_harmonized', OUT / 'fits'
    found = h.existing_models(['tfce'])
    if found:
        sys.exit('STOP: TFCE models already exist:\n  ' + '\n  '.join(found))
    want = load(LIB, 'lib_tfce_check').load_subjects()
    h.tfce()                                              # 02's own TFCE block, unchanged
    t = t03()
    t.OUT_DIR.mkdir(parents=True, exist_ok=True)
    t.v.OUT_DIR = t.OUT_DIR
    masks = t.v.build_votc_masks_and_save()               # 03's masks, by 03's own function
    for hemi in t.v.HEMIS:
        z = np.load(h.TFCE_OUT / f'harmonized_{hemi}.npz', allow_pickle=True)
        got = list(z['subs'])
        if sorted(got) != sorted(want):
            sys.exit(f'STOP: harmonized_{hemi} has {len(got)} subjects, the cohort {len(want)}; '
                     f'missing {sorted(set(want) - set(got))}')
        if not np.array_equal(nib.load(str(masks[hemi])).get_fdata() > 0, z['mask'].astype(bool)):
            sys.exit(f'STOP: 03 mask {hemi} differs from the harmonized mask')
    import pandas as pd
    pd.DataFrame([{'subject_id': s, **i} for s, i in sorted(want.items())]).to_csv(OUT / 'cohort.csv', index=False)
    print(f'harmonize job OK: {len(want)} subjects in both fits; masks for 03 in {t.OUT_DIR}')


def job_tfce(n):
    swap_params()
    t = t03()
    cat, hemi = tests(t.v)[int(n) - 1]
    masks = {hh: t.OUT_DIR / f'votc_{hh}_mask.nii.gz' for hh in t.v.HEMIS}
    gone = [str(p) for p in masks.values() if not p.exists()]
    if gone:
        sys.exit(f'STOP: masks from the harmonize job missing: {gone}')
    done = t.OUT_DIR / f'{cat}_{hemi}_pt_vs_ctrl' / 'rand_tfce_corrp_tstat1.nii.gz'
    if done.exists():
        sys.exit(f'STOP: {done} exists; this test has already run')
    t.v.build_votc_masks_and_save = lambda: masks         # the same files, built once
    t.CATEGORIES, t.HEMIS = [cat], [hemi]
    print(f'task {n}: {cat}_{hemi}')
    t.main()                                              # 03's own main, one test
    if not done.exists():
        sys.exit(f'STOP: {done} was not written')


# ── collect ──────────────────────────────────────────────────────────────────
def collect():
    S = load(STATS, 's05')
    S.TFCE_DIR = OUT / 'tfce_votc_harmonized'
    out = OUT / 'tfce_clusters_12-8.csv'
    if out.exists():
        sys.exit(f'STOP, would overwrite: {out}')
    df = S.tfce_clusters()                                # 05's own harvest, all 16 maps
    miss = int(df['note'].notna().sum()) if 'note' in df else 0
    df.to_csv(out, index=False)
    print(df.drop(columns=[c for c in ['note'] if c in df and not miss]).to_string(index=False))
    print(f'\n{out.name}: {len(df) - miss} clusters; maps missing: {miss}')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('step', choices=['plan', 'write', 'job', 'collect'])
    ap.add_argument('name', nargs='?', choices=['harm', 'tfce'])
    ap.add_argument('task', nargs='?')
    a = ap.parse_args()
    if a.step == 'plan':
        sys.exit(0 if plan()[0] else 1)
    if a.step == 'write':
        write()
    elif a.step == 'collect':
        collect()
    elif a.name == 'harm':
        job_harm()
    elif a.name == 'tfce' and a.task:
        job_tfce(a.task)
    else:
        sys.exit('usage: plan | write | job harm | job tfce <1-8> | collect')
