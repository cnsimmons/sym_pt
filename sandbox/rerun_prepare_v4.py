#!/usr/bin/env python3
"""
rerun_prepare_v4.py - the unsmoothed + cope-20 FEAT for the longitudinal sessions that
the cross-sectional rerun (rerun_prepare_v3.py + rerun_arrays.py) did not cover.

Each run gets exactly v3's five design changes, made by v3's own functions (get, put,
feat_files, first_level, high_level, session_script: logic unchanged):
    smoothing 4 mm -> 0; MELODIC exploration off; registration off (the record's
    registration is copied in before HighLevel, so it is held constant); contrast 20
    added: Words - Face; output folder moved to the corrected tree.

What differs from v3:
  - Sessions: the fixed list SESSIONS (19: OTC patients and controls whose session the
    record has and the corrected tree lacks; nonOTC and sub-137/LX are not in this
    paper), not the record's harmonized files.
  - Output: straight into the existing corrected tree given with --new
    (/user_data/csimmon2/sym_pt_rerun), as sub-XXX/ses-NN/derivatives/fsl/<--tree>,
    the folder its other sessions use (default loc). Stops if any target exists;
    nothing is ever overwritten.
  - Scripts, logs and manifest: sandbox/rerun_longi/, which must not exist yet
    (v3's sandbox/rerun/ is not touched).
  - Submission: rerun_arrays.py's capped arrays (3 GB/30 min first levels, 4 GB/60 min
    HighLevels, at most 20 running at once) are written here too; job names rl1/rl2,
    test jobs rlt1/rlt2. submit_capped.sh refuses to start while any of them is queued.
  - CLEANUP on: once a session's HighLevel has cope 20, its new first levels lose
    filtered_func_data and stats/res4d, which nothing downstream reads.
  - More plan checks: each session's group in sub_info; SESSIONS against what the two
    trees say is missing; the corrected tree has HighLevels under --tree at all;
    each later session's anchor in the corrected tree (note); registration folders
    besides reg (note); the record's *_sesNN link names (note).
  - Test session: sub-090 ses-03 (KT): a later session (links) whose 5 runs are
    numbered 01, 03, 04, 06, 07.

The record is only read, from /user_data/csimmon2/sym_pt.

Usage (fmri env), from /user_data/csimmon2/git_repos/sym_pt/sandbox:
    python rerun_prepare_v4.py --new /user_data/csimmon2/sym_pt_rerun          # 1. plan, writes nothing
    python rerun_prepare_v4.py --new /user_data/csimmon2/sym_pt_rerun write    # 2. writes
    bash rerun_longi/submit_test.sh     # 3. sub-090 ses-03 through FEAT and HighLevel
    bash rerun_longi/submit_capped.sh   # 4. after the test is done: everything, capped;
                                        #    finished work is skipped
"""
import argparse
import os
import re
import shutil
import sys
from pathlib import Path

import pandas as pd

S        = Path('/user_data/csimmon2/sym_pt')         # the record: read only
NEW      = None                                       # the corrected tree, set from --new
TREE     = None                                       # its folder under derivatives/fsl, from --tree
NEED_GB  = 150                                        # ~70 runs x ~1.7 GB each (v3 rerun), plus margin
REPO     = Path('/user_data/csimmon2/git_repos/sym_pt')
OUT      = REPO / 'sandbox' / 'rerun_longi'
SUB_INFO = REPO / 'sub_info.csv'
GROUPS   = {'OTC', 'control'}                         # nonOTC is not in this paper
NOT_IN_PAPER = {'sub-137'}                            # LX
SESSIONS = [('sub-004', 2), ('sub-004', 3), ('sub-004', 5), ('sub-021', 1),
            ('sub-066', 3), ('sub-090', 3), ('sub-092', 2), ('sub-098', 2),
            ('sub-101', 2), ('sub-108', 2),
            ('sub-018', 3), ('sub-022', 2), ('sub-025', 2), ('sub-025', 3),
            ('sub-052', 2), ('sub-058', 2), ('sub-062', 2), ('sub-064', 2),
            ('sub-068', 3)]
CORRECTED_REG = {}                                    # (sub, ses): reg folder to copy; none known here
TEST_SESSION  = ('sub-090', 3)
CLEANUP = True    # after a session's HighLevel succeeds, delete each new first level's
                  # filtered_func_data and stats/res4d. Nothing downstream reads them:
                  # extraction reads HighLevel files.
EVS = ['Face', 'House', 'Object', 'Words', 'Scramble']
FSL_ENV = ('export FSLDIR=/opt/fsl/6.0.3; . $FSLDIR/etc/fslconf/fsl.sh; '
           'export PATH=$FSLDIR/bin:$PATH')
FSL_ENV_WRAP = FSL_ENV.replace('$', '\\$')     # escaped: expands inside the job, not at submission
COMMON  = '--nodes=1 --ntasks=1 --cpus-per-task=1'
FL_MEM, FL_TIME = '3G', '00:30:00'            # rerun_arrays.py, from v3's test session (sacct)
HL_MEM, HL_TIME = '4G', '01:00:00'
MAXRUN  = 20                                  # jobs running at once, per array


# ── fsf helpers (v3) ─────────────────────────────────────────────────────────
def get(text, key):
    m = re.findall(r'^set fmri\(' + re.escape(key) + r'\) (.*)$', text, re.M)
    return m[-1].strip().strip('"') if m else None


def put(text, key, value):
    """Replace every assignment of fmri(key); the key must already exist."""
    pat = re.compile(r'^(set fmri\(' + re.escape(key) + r'\) ).*$', re.M)
    new, n = pat.subn(lambda m: m.group(1) + str(value), text)
    if n == 0:
        raise ValueError(f'fmri({key}) not found')
    return new


def feat_files(text):
    return {int(i): p for i, p in re.findall(r'^set feat_files\((\d+)\) "([^"]*)"', text, re.M)}


def first_level(text, outdir):
    """The five changes to one run's design. Everything else stays as FEAT ran it."""
    checks = {'level': '1', 'evs_orig': '5', 'evs_real': '10', 'ncon_real': '19',
              'ncon_orig': '19', 'smooth': '4.0', 'nftests_real': '0'}
    for k, v in checks.items():
        if get(text, k) != v:
            raise ValueError(f'fmri({k}) is {get(text, k)!r}, expected {v!r}')
    for i, ev in enumerate(EVS, 1):
        if get(text, f'evtitle{i}') != ev or get(text, f'deriv_yn{i}') != '1':
            raise ValueError(f'EV {i} is not {ev} with a temporal derivative')
    t = put(text, 'outputdir', f'"{outdir}"')
    t = put(t, 'smooth', '0')
    t = put(t, 'melodic_yn', '0')
    t = put(t, 'reghighres_yn', '0')
    t = put(t, 'regstandard_yn', '0')
    t = put(t, 'ncon_real', '20')
    t = put(t, 'ncon_orig', '20')
    real = {1: -1.0, 7: 1.0}                      # columns: Face 1, Face' 2, ..., Words 7
    orig = {1: -1.0, 4: 1.0}                      # EVs: Face 1, ..., Words 4
    add = ['', '# Contrast 20, added for the rerun: Words - Face',
           'set fmri(conpic_real.20) 1', 'set fmri(conname_real.20) "Word-Face"']
    add += [f'set fmri(con_real20.{k}) {real.get(k, 0)}' for k in range(1, 11)]
    add += ['set fmri(conpic_orig.20) 1', 'set fmri(conname_orig.20) "Word-Face"']
    add += [f'set fmri(con_orig20.{k}) {orig.get(k, 0)}' for k in range(1, 6)]
    add += [f'set fmri(conmask{i}_20) 0' for i in range(1, 20)]
    add += [f'set fmri(conmask20_{j}) 0' for j in range(1, 20)]
    return t.rstrip('\n') + '\n' + '\n'.join(add) + '\n'


def high_level(text, outdir, new_inputs):
    if get(text, 'level') != '2' or get(text, 'ncopeinputs') != '19':
        raise ValueError('not a 19-cope HighLevel design')
    t = put(text, 'outputdir', f'"{outdir}"')
    t = put(t, 'ncopeinputs', '20')
    for i, p in new_inputs.items():
        t, n = re.subn(r'^set feat_files\(' + str(i) + r'\) ".*"$',
                       f'set feat_files({i}) "{p}"', t, flags=re.M)
        if n == 0:
            raise ValueError(f'feat_files({i}) not found')
    return t.rstrip('\n') + '\n\n# cope 20 added for the rerun\nset fmri(copeinput.20) 1\n'


# ── plan ─────────────────────────────────────────────────────────────────────
def read_sub_info():
    si = pd.read_csv(SUB_INFO)
    si['n'] = si['ses'].astype(str).str.extract(r'(\d+)', expand=False).astype(int)
    return si


def highlevel(root, sub, ses, tree):
    return root / sub / f'ses-{ses:02d}' / 'derivatives' / 'fsl' / tree / 'HighLevel.gfeat'


def completeness(si):
    """This paper's sessions in sub_info: which the record has and the corrected tree
    lacks (gaps), which neither tree has, and how many the corrected tree has."""
    paper = si[si['group'].isin(GROUPS) & ~si['sub'].isin(NOT_IN_PAPER)]
    pairs = sorted({(s, int(n)) for s, n in zip(paper['sub'], paper['n'])})
    gaps, neither, n_cor = [], [], 0
    for sub, n in pairs:
        rec = highlevel(S, sub, n, 'loc').exists()
        cor = highlevel(NEW, sub, n, TREE).exists()
        n_cor += cor
        if rec and not cor:
            gaps.append((sub, n))
        elif not rec and not cor:
            neither.append((sub, n))
    return pairs, gaps, neither, n_cor


def plan():
    si = read_sub_info()
    anchor = si.groupby('sub')['n'].min().to_dict()      # params.get_sessions(...)[0]
    listed = set(SESSIONS)
    todo, problems, notes = [], [], []
    pairs, gaps, neither, n_cor = completeness(si)
    if n_cor == 0:
        problems.append(f'no corrected HighLevel under derivatives/fsl/{TREE} in {NEW} '
                        f'for any of this paper\'s sessions: wrong --new or --tree?')
    for sub, ses in gaps:
        if (sub, ses) not in listed:
            problems.append(f'{sub} ses-{ses:02d}: the record has it, the corrected tree does '
                            f'not, and it is not in SESSIONS')
    for sub, ses in SESSIONS:
        src = S / sub / f'ses-{ses:02d}' / 'derivatives' / 'fsl' / 'loc'
        dst = NEW / sub / f'ses-{ses:02d}' / 'derivatives' / 'fsl' / TREE
        hl = src / 'HighLevel.gfeat' / 'design.fsf'
        try:
            row = si[(si['sub'] == sub) & (si['n'] == ses)]
            if row.empty:
                raise ValueError('not in sub_info.csv')
            group = row['group'].iloc[0]
            if group not in GROUPS or sub in NOT_IN_PAPER:
                raise ValueError(f'group {group!r}, {sub}: not in this paper')
            a = int(anchor[sub])
            links = ses != a
            if dst.exists():
                raise ValueError(f'{dst} already exists')
            if not hl.exists():
                raise ValueError(f'missing {hl}')
            hl_text = hl.read_text()
            runs, new_inputs = [], {}
            for i, feat in sorted(feat_files(hl_text).items()):
                feat = Path(feat)
                rname = feat.parent.name                       # run-0N
                design = feat / 'design.fsf'
                regdir = feat / CORRECTED_REG.get((sub, ses), 'reg')
                if not design.exists():
                    raise ValueError(f'missing {design}')
                if not (regdir / 'example_func2standard.mat').exists():
                    raise ValueError(f'missing {regdir}/example_func2standard.mat')
                others = sorted(p.name for p in feat.iterdir()
                                if p.is_dir() and p.name.startswith('reg')
                                and p.name not in (regdir.name, 'reg_standard'))
                if others:
                    notes.append(f'{sub} ses-{ses:02d} {rname}: copies {regdir.name}; '
                                 f'also there: {", ".join(others)}')
                old_text = design.read_text()
                fsf = dst / rname / '1stLevel.fsf'
                runs.append({'run': rname, 'fsf': fsf, 'reg_src': regdir, 'old_text': old_text,
                             'text': first_level(old_text, dst / rname / '1stLevel')})
                new_inputs[i] = str(dst / rname / '1stLevel.feat')
            if links:
                if (sub, a) not in listed and not highlevel(NEW, sub, a, TREE).exists():
                    notes.append(f'{sub} ses-{ses:02d}: its anchor ses-{a:02d} has no corrected '
                                 f'HighLevel; extraction will need it')
                st = src / 'HighLevel.gfeat' / 'cope1.feat' / 'stats'
                have = sorted(p.name for p in st.glob('*_ses*.nii.gz'))
                want = [f'cope1_ses{a:02d}.nii.gz', f'zstat1_ses{a:02d}.nii.gz']
                if have != want:
                    notes.append(f'{sub} ses-{ses:02d}: record links {have or "none"}; '
                                 f'v4 makes {want}')
            todo.append({'sub': sub, 'ses': ses, 'group': group, 'dst': dst, 'runs': runs,
                         'hl_fsf': dst / 'HighLevel.fsf', 'hl_old': hl_text,
                         'hl_text': high_level(hl_text, dst / 'HighLevel', new_inputs),
                         'anchor': a, 'links': links})
        except ValueError as e:
            problems.append(f'{sub} ses-{ses:02d}: {e}')
    return todo, problems, notes, pairs, gaps, neither, n_cor


def show_diff(old, new, label):
    import difflib
    d = [l for l in difflib.unified_diff(old.splitlines(), new.splitlines(), lineterm='', n=0)
         if l[:1] in '+-' and l[:3] not in ('+++', '---')]
    print(f'\n  {label}: {len(d)} changed lines')
    for l in d[:12]:
        print('    ' + l)
    if len(d) > 12:
        print(f'    ... {len(d) - 12} more lines: contrast 20 and its conmask entries')


# ── write ────────────────────────────────────────────────────────────────────
def session_script(t):
    D = t['dst']
    lines = ['#!/bin/bash', '# HighLevel step for one session; runs after its first levels.',
             FSL_ENV, 'set -euo pipefail', f'D={D}', '']
    lines.append('# 1. copy the record registration into each new first level (no overwrite)')
    for r in t['runs']:
        f = f'$D/{r["run"]}/1stLevel.feat'
        lines += [f'[ -f {f}/stats/cope20.nii.gz ] || {{ echo "first level incomplete: {r["run"]}"; exit 1; }}',
                  f'if [ -e {f}/reg ]; then rmdir {f}/reg || {{ echo "reg exists: {r["run"]}"; exit 1; }}; fi',
                  f'cp -a {r["reg_src"]} {f}/reg']
    lines += ['', '# 2. HighLevel (20 copes)',
              '[ ! -e $D/HighLevel.gfeat ] || { echo "HighLevel.gfeat exists"; exit 1; }',
              'feat $D/HighLevel.fsf', '']
    if t['links']:
        a = f'{t["anchor"]:02d}'
        lines += [f'# 3. later session: the extractors read *_ses{a} files; link them (no overwrite)',
                  'for c in $D/HighLevel.gfeat/cope*.feat/stats; do',
                  f'  ln -s zstat1.nii.gz $c/zstat1_ses{a}.nii.gz',
                  f'  ln -s cope1.nii.gz $c/cope1_ses{a}.nii.gz',
                  'done', '']
    if CLEANUP:
        lines += ['# 4. free space: intermediates no later step reads (new first levels only)',
                  '[ -f $D/HighLevel.gfeat/cope20.feat/stats/zstat1.nii.gz ] || { echo "HighLevel incomplete"; exit 1; }',
                  'rm -f $D/run-*/1stLevel.feat/filtered_func_data.nii.gz $D/run-*/1stLevel.feat/stats/res4d.nii.gz', '']
    lines += ['touch $D/RERUN_DONE', f'echo "{t["sub"]} ses-{t["ses"]:02d} done"']
    return '\n'.join(lines) + '\n'


def submit_script(todo, name, logs, job):
    """v3's per-session submission, with rerun_arrays.py's measured resources."""
    L = ['#!/bin/bash', f'# {name}: submits first levels, then each session\'s HighLevel step',
         '# after all its runs finish. Skips any session whose outputs exist.',
         'set -uo pipefail', f'L={logs}', 'mkdir -p $L', 'n=0', '']
    for t in todo:
        tag = f'{t["sub"][4:]}_{t["ses"]:02d}'
        L.append(f'# {t["sub"]} ses-{t["ses"]:02d}')
        L.append(f'if [ -e {t["dst"]}/HighLevel.gfeat ] || ls -d {t["dst"]}/run-*/1stLevel*.feat >/dev/null 2>&1; then')
        L.append(f'  echo "skip {t["sub"]} ses-{t["ses"]:02d}: outputs exist"')
        L.append('else')
        L.append('  ids=""')
        for r in t['runs']:
            L.append(f'  j=$(sbatch --parsable --job-name={job}1 --output=$L/{job}1_{tag}_%j.out '
                     f'--error=$L/{job}1_{tag}_%j.err {COMMON} --mem={FL_MEM} --time={FL_TIME} '
                     f'--wrap="{FSL_ENV_WRAP}; feat {r["fsf"]}") '
                     f'|| exit 1; j=${{j%%;*}}; ids="$ids:$j"')
        L.append(f'  sbatch --parsable --dependency=afterok$ids --job-name={job}2 '
                 f'--output=$L/{job}2_{tag}_%j.out --error=$L/{job}2_{tag}_%j.err {COMMON} '
                 f'--mem={HL_MEM} --time={HL_TIME} '
                 f'{OUT / "jobs" / (tag + "_session.sh")} || exit 1')
        L.append('  n=$((n+1))')
        L.append('fi')
    L += ['', 'echo "$n sessions submitted"']
    return '\n'.join(L) + '\n'


def array_files(todo, logs):
    """rerun_arrays.py's five files, for this set (paths under OUT, job names rl1/rl2)."""
    fsfs = [r['fsf'] for t in todo for r in t['runs']]
    sess = [OUT / 'jobs' / f'{t["sub"][4:]}_{t["ses"]:02d}_session.sh' for t in todo]
    f = {'first_levels.txt': ''.join(f'{p}\n' for p in fsfs),
         'sessions.txt': ''.join(f'{p}\n' for p in sess)}
    f['first_level_task.sh'] = f"""#!/bin/bash
# One first-level FEAT run: line $SLURM_ARRAY_TASK_ID of first_levels.txt.
{FSL_ENV}
set -euo pipefail
fsf=$(sed -n "${{SLURM_ARRAY_TASK_ID}}p" {OUT / 'first_levels.txt'})
if [ -e "${{fsf%.fsf}}.feat" ]; then echo "skip, already run: ${{fsf%.fsf}}.feat"; exit 0; fi
feat "$fsf"
"""
    f['session_task.sh'] = f"""#!/bin/bash
# One session's HighLevel step: line $SLURM_ARRAY_TASK_ID of sessions.txt.
set -euo pipefail
s=$(sed -n "${{SLURM_ARRAY_TASK_ID}}p" {OUT / 'sessions.txt'})
d=$(grep -m1 '^D=' "$s" | cut -d= -f2)
if [ -e "$d/RERUN_DONE" ]; then echo "skip, already done: $d"; exit 0; fi
bash "$s"
"""
    f['submit_capped.sh'] = f"""#!/bin/bash
# Submits the longitudinal rerun as two capped arrays. Finished work is skipped by the tasks.
set -uo pipefail
L={logs}; mkdir -p $L
if squeue -u "${{USER:-$(whoami)}}" -h -o %j | grep -qE '^rlt?[12]$'; then
  echo "STOP: longitudinal rerun jobs (rl1/rl2/rlt1/rlt2) are still queued or running (squeue)"; exit 1
fi
A=$(sbatch --parsable --array=1-{len(fsfs)}%{MAXRUN} --job-name=rl1 {COMMON} \\
      --mem={FL_MEM} --time={FL_TIME} --output=$L/rl1_%A_%a.out --error=$L/rl1_%A_%a.err \\
      {OUT / 'first_level_task.sh'}) || exit 1
A=${{A%%;*}}
B=$(sbatch --parsable --array=1-{len(sess)}%{MAXRUN} --dependency=afterany:$A --job-name=rl2 {COMMON} \\
      --mem={HL_MEM} --time={HL_TIME} --output=$L/rl2_%A_%a.out --error=$L/rl2_%A_%a.err \\
      {OUT / 'session_task.sh'}) || exit 1
echo "first levels: array $A, {len(fsfs)} tasks, at most {MAXRUN} running at once"
echo "HighLevels:   array ${{B%%;*}}, {len(sess)} tasks, starts when every first level has ended"
"""
    return f


def write(todo):
    if OUT.exists():
        sys.exit(f'STOP: {OUT} already exists; nothing written')
    targets = [t['hl_fsf'] for t in todo] + [r['fsf'] for t in todo for r in t['runs']]
    clash = [p for p in targets if p.exists()]
    if clash:
        sys.exit(f'STOP, would overwrite: {clash[:5]}')
    for t in todo:
        for r in t['runs']:
            r['fsf'].parent.mkdir(parents=True)          # fails if it exists
            r['fsf'].write_text(r['text'])
        t['hl_fsf'].write_text(t['hl_text'])
    jobs, logs = OUT / 'jobs', OUT / 'logs'
    jobs.mkdir(parents=True)
    for t in todo:
        p = jobs / f'{t["sub"][4:]}_{t["ses"]:02d}_session.sh'
        p.write_text(session_script(t))
        p.chmod(0o755)
    test = [t for t in todo if (t['sub'], t['ses']) == TEST_SESSION]
    files = {'submit_test.sh': submit_script(test, 'submit_test.sh', logs, 'rlt')}
    files.update(array_files(todo, logs))
    for name, text in files.items():
        p = OUT / name
        p.write_text(text)
        if name.endswith('.sh'):
            p.chmod(0o755)
    rows = [{'sub': t['sub'], 'ses': t['ses'], 'group': t['group'], 'run': r['run'],
             'fsf': r['fsf'], 'reg_source': r['reg_src'], 'anchor': t['anchor'],
             'links': t['links']}
            for t in todo for r in t['runs']]
    pd.DataFrame(rows).to_csv(OUT / 'manifest.csv', index=False)
    print(f'wrote {len(targets)} .fsf files under {NEW}, and {len(todo)} session scripts, '
          f'submit_test.sh, submit_capped.sh, the array task files and manifest.csv under {OUT}')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', nargs='?', default='plan', choices=['plan', 'write'])
    ap.add_argument('--new', required=True, help='the existing corrected tree')
    ap.add_argument('--tree', default='loc', help='its folder under derivatives/fsl (default: loc)')
    args = ap.parse_args()
    new = Path(args.new)
    if not new.is_dir() or not os.access(new, os.W_OK):
        sys.exit(f'STOP: {new} is not an existing folder you can write to')
    rec, cor = S.resolve(), new.resolve()
    if cor == rec or rec in cor.parents or cor in rec.parents:
        sys.exit(f'STOP: --new must not be, sit inside, or contain the record tree {S}')
    free_gb = shutil.disk_usage(new).free / 1e9
    print(f'corrected tree: {new}   folder: derivatives/fsl/{args.tree}   '
          f'free there: {free_gb:,.0f} GB   need: ~{NEED_GB} GB')
    if free_gb < NEED_GB:
        sys.exit('STOP: not enough free space at --new')
    NEW, TREE = new, args.tree
    todo, problems, notes, pairs, gaps, neither, n_cor = plan()
    nrun = sum(len(t['runs']) for t in todo)
    print(f'sub_info, this paper: {len(pairs)} sessions; corrected tree has {n_cor}; '
          f'record only: {len(gaps)}; neither tree: {len(neither)}')
    if neither:
        print('  neither tree: ' + ', '.join(f'{s} ses-{n:02d}' for s, n in neither))
    print(f'sessions ready: {len(todo)} of {len(SESSIONS)}   runs: {nrun}   '
          f'problems: {len(problems)}   notes: {len(notes)}')
    for t in todo:
        print(f'  {t["sub"]} ses-{t["ses"]:02d}  {t["group"]:<7}  {len(t["runs"])} runs '
              f'({", ".join(r["run"][4:] for r in t["runs"])})  anchor ses-{t["anchor"]:02d}'
              f'{"  links" if t["links"] else ""}')
    for p in problems:
        print('  PROBLEM', p)
    for n in notes:
        print('  NOTE', n)
    if todo:
        t = next((x for x in todo if (x['sub'], x['ses']) == TEST_SESSION), todo[0])
        show_diff(t['runs'][0]['old_text'], t['runs'][0]['text'],
                  f'{t["sub"]} ses-{t["ses"]:02d} {t["runs"][0]["run"]} first level')
        show_diff(t['hl_old'], t['hl_text'], f'{t["sub"]} ses-{t["ses"]:02d} HighLevel')
    if args.mode == 'write':
        if problems:
            sys.exit('STOP: fix the problems above first; nothing written')
        write(todo)
    else:
        print('\nplan only; nothing written. Run with "write" to create the files.')
