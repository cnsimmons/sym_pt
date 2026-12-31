"""
final_12-8_2026-12-31.py - Tables 2/4 (grid) and marlene_lmm on the final files, every parcel measure on category
vs all: finish_12-8_2026-12-29.py's own grid and lmm code, imported UNCHANGED (md5 checked), with only its input
and output paths swapped. TFCE is not touched (already final).
  inputs   voxels_catall_12-8_2026-12-29 category-vs-all univariate file; rsa_catall_12-8_2026-12-31 RSA file
  writes   sandbox/rerun_grid_allcat_12-8_2026-12-31/ and sandbox/lmm_allcat_12-8_2026-12-31/ only
Usage (fmri env), from /user_data/csimmon2/git_repos/sym_pt/sandbox:
  python -u final_12-8_2026-12-31.py plan       checks only; writes nothing
  python -u final_12-8_2026-12-31.py submit     the grid array jobs (PART=gpu if cpu is full)
  python -u final_12-8_2026-12-31.py collect    after squeue shows no grid jobs: Tables 2/4, old -> new
  python -u final_12-8_2026-12-31.py lmm        marlene_lmm (runs directly, a few minutes)
"""
import hashlib
import importlib.util
import os
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
SB = Path('/user_data/csimmon2/git_repos/sym_pt/sandbox')
FIN, FIN_MD5 = SB / 'finish_12-8_2026-12-29.py', '9be3a5111242ebef66bc5da6ef484c0d'
HUNI = SB / 'voxels_catall_12-8_2026-12-29/harmonized/catall_lo_inf_lx/univariate_v1_harmonized_sqrt.csv'
HRSA = SB / 'rsa_catall_12-8_2026-12-31/harmonized/rsa_catall_lo_inf_lx/rsa_v1_harmonized.csv'
GR_OUT, GR_OLD = SB / 'rerun_grid_allcat_12-8_2026-12-31', SB / 'rerun_grid_lo_inf_12-8_2026-12-29'
LMM_OUT = SB / 'lmm_allcat_12-8_2026-12-31'

got = hashlib.md5(FIN.read_bytes()).hexdigest() if FIN.exists() else 'missing'
if got != FIN_MD5:
    sys.exit(f'STOP: {FIN.name} md5 {got[:8]}, expected {FIN_MD5[:8]}')
_s = importlib.util.spec_from_file_location('finish', str(FIN))
F = importlib.util.module_from_spec(_s)
_s.loader.exec_module(F)
F.OLD_VERSION = f'{F.VERSION} | pt_excl'          # the paper's current Tables 2/4 (LO inferior, pairwise peaks/spheres)
F.VERSION = 'allcat'
F.HUNI, F.HRSA, F.GR_OUT, F.GR_OLD, F.LMM_OUT = HUNI, HRSA, GR_OUT, GR_OLD, LMM_OUT
F.me = lambda: str(Path(__file__).resolve())    # its job scripts and helper calls come back to this file


def plan():
    miss = [str(p) for p in (HUNI, HRSA, GR_OLD / 'tables_2_4_by_version.csv') if not p.exists()]
    print(f'{FIN.name} md5 OK; inputs:', 'all present' if not miss else 'MISSING ' + ', '.join(miss))
    print(f'  univariate {HUNI.relative_to(SB)}\n  RSA        {HRSA.relative_to(SB)}')
    ok = not miss and F.sub('_plan', 'grid') == 0 and F.sub('_plan', 'lmm') == 0
    for p in (GR_OUT, LMM_OUT):
        print(f'output: {p.name} ' + ('EXISTS (will refuse)' if p.exists() else '(not made yet)'))
    print('PLAN OK, nothing written' if ok else 'STOP')
    return ok


def submit():
    if not plan():
        sys.exit('STOP: nothing written')
    F.fresh(GR_OUT)
    if F.sub('_write', 'grid'):
        sys.exit('STOP: writing the grid jobs failed')
    env = dict(os.environ, PART=os.environ.get('PART', 'cpu'))
    if subprocess.run(['bash', str(GR_OUT / 'submit_grid.sh')], env=env).returncode:
        sys.exit('STOP: submit_grid.sh failed')
    print('submitted. When squeue shows no grid jobs: python -u final_12-8_2026-12-31.py collect')


def collect():
    out = GR_OUT / f'grid_{F.VERSION}__pt_excl.csv'
    if not out.exists():
        sys.exit(f'STOP: {out.name} not there yet (grid jobs still running?)')
    if F.sub('_collect', 'grid'):
        sys.exit('STOP: grid collect failed')


if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['plan']:
        sys.exit(0 if plan() else 1)
    elif a == ['submit']:
        submit()
    elif a == ['collect']:
        collect()
    elif a == ['lmm']:
        F.run_lmm()
    elif a[:1] == ['run'] and len(a) == 2:           # the grid array job
        F.run_grid(a[1])
    elif tuple(a) in F.INTERNAL:
        r = F.INTERNAL[tuple(a)]()
        sys.exit(0 if r in (None, True) else 1)
    else:
        sys.exit(__doc__)
