"""
build_v8_2026-12-31.py - writes sym_pt_paper_talk_12-8_ventral_v8_2026-12-31.ipynb from v7 as run (md5 checked).
v8: every parcel measure on category vs all the others (copes 6-9): the univariate file, the RSA file (spheres on the
category-vs-all peaks), the peaks, the independent stats and Tables 2/4 are the final ones. Each change is an exact
replacement that must match once (otherwise STOP, nothing written); every other line is v7's. Outputs are cleared.
Usage (from /user_data/csimmon2/git_repos/sym_pt/sandbox): python build_v8_2026-12-31.py
"""
import hashlib
import json
import sys
from pathlib import Path

SB = Path('/user_data/csimmon2/git_repos/sym_pt/sandbox')
V6 = SB / 'sym_pt_paper_talk_12-8_ventral_v7_2026-12-29.ipynb'
V7 = SB / 'sym_pt_paper_talk_12-8_ventral_v8_2026-12-31.ipynb'
V6_MD5 = '1375ed68c7e78fd9ecb1b9cfa2caaa11'          # v7 as run on 2026-12-29 (branch outputs-12-29b)
VOX, RSA, PKS, GRD = ('sandbox/voxels_catall_12-8_2026-12-29', 'sandbox/rsa_catall_12-8_2026-12-31',
                      'sandbox/peaks_catall_12-8_2026-12-31', 'sandbox/rerun_grid_allcat_12-8_2026-12-31')

EDITS = [   # (v7 cell index, exact old text, new text)
    (0, "- **Writes only to** `sandbox/paper_talk_12-8_ventral_v7_2026-12-29/`.",
     "- **v8 (2026-12-31):** every parcel measure on category vs all the others (copes 6-9): peak location, peak "
     "selectivity, voxel counts and the RSA sphere centres. Inputs from `voxels_catall_12-8_2026-12-29` (univariate), "
     "`rsa_catall_12-8_2026-12-31` (RSA, stats), `peaks_catall_12-8_2026-12-31` (peaks) and "
     "`rerun_grid_allcat_12-8_2026-12-31` (Tables 2/4). Every other line as in v7.\n"
     "- **Writes only to** `sandbox/paper_talk_12-8_ventral_v8_2026-12-31/`."),
    (2, "#   v7 (2026-12-29): selective-voxel counts on category vs all",
     "#   v8 (2026-12-31): every parcel measure on category vs all (copes 6-9): univariate, RSA (spheres on the\n"
     "#     category-vs-all peaks), peaks, independent stats and Tables 2/4 are the final files.\n"
     "#   v7 (2026-12-29): selective-voxel counts on category vs all"),
    (2, "ROOT / 'sandbox/voxels_catall_12-8_2026-12-29/hybrid/univariate_v1_harmonized_sqrt.csv'   # LO inferior, with LX; volume category vs all",
     f"ROOT / '{VOX}/harmonized/catall_lo_inf_lx/univariate_v1_harmonized_sqrt.csv'   # LO inferior, with LX; all category vs all"),
    (2, "ROOT / 'sandbox/lo_inf_lx_12-8_2026-12-29/harmonized/lo_inf_lx/rsa_v1_harmonized.csv'",
     f"ROOT / '{RSA}/harmonized/rsa_catall_lo_inf_lx/rsa_v1_harmonized.csv'"),
    (2, "ROOT / 'sandbox/lo_inf_lx_12-8_2026-12-29/more'   # peak coordinates (LO from the LO-inferior mask) and WTA (copied), with LX",
     f"ROOT / '{PKS}/more'   # category-vs-all peak coordinates (LO inferior) and WTA (copied), with LX"),
    (2, "ROOT / 'sandbox/voxels_catall_12-8_2026-12-29/stats/stats_results_current_independent_voxcat_12-8.csv'  # control tests independent",
     f"ROOT / '{RSA}/stats/stats_results_current_independent_allcat_12-8.csv'  # control tests independent"),
    (2, "ROOT / 'sandbox/rerun_grid_lo_inf_12-8_2026-12-29/tables_2_4_by_version.csv'", f"ROOT / '{GRD}/tables_2_4_by_version.csv'"),
    (2, "ROOT / 'sandbox/paper_talk_12-8_ventral_v7_2026-12-29'", "ROOT / 'sandbox/paper_talk_12-8_ventral_v8_2026-12-31'"),
    (11, "the paired run in voxels_catall_12-8_2026-12-29 (same script, same inputs)",
     "the paired run in rsa_catall_12-8_2026-12-31 (same script, same inputs)"),
    (11, "ROOT / 'sandbox/voxels_catall_12-8_2026-12-29/stats/stats_results_voxcat_12-8.csv'", f"ROOT / '{RSA}/stats/stats_results_allcat_12-8.csv'"),
    (11, "print('stats identical to the voxels_catall_12-8 paired run:', _same)", "print('stats identical to the rsa_catall_12-8 paired run:', _same)"),
]


def main():
    if V7.exists():
        sys.exit(f'STOP, would overwrite: {V7}')
    got = hashlib.md5(V6.read_bytes()).hexdigest() if V6.exists() else 'missing'
    if got != V6_MD5:
        sys.exit(f'STOP: v6 md5 {got}, expected {V6_MD5}')
    nb = json.loads(V6.read_text(encoding='utf-8'))
    for i, old, new in EDITS:
        s = ''.join(nb['cells'][i]['source'])
        n = s.count(old)
        if n != 1:
            sys.exit(f'STOP: cell {i}: text found {n} times: {repr(old[:70])}')
        nb['cells'][i]['source'] = s.replace(old, new).splitlines(True)
    for c in nb['cells']:                                  # outputs cleared; nbconvert fills them
        c['metadata'].pop('execution', None)
        if c['cell_type'] == 'code':
            c['outputs'], c['execution_count'] = [], None
    cfg = ''.join(nb['cells'][2]['source'])
    left = [t for t in ('voxels_catall_12-8_2026-12-29/hybrid', 'lo_inf_lx_12-8_2026-12-29/harmonized', 'lo_inf_lx_12-8_2026-12-29/more',
                        'independent_voxcat', 'rerun_grid_lo_inf', 'paper_talk_12-8_ventral_v7') if t in cfg]
    if left:
        sys.exit(f'STOP: config still names {left}')
    text = json.dumps(nb, indent=1, sort_keys=True, ensure_ascii=False) + '\n'
    V7.write_text(text, encoding='utf-8')
    print(f'v7 md5 OK; {len(EDITS)} edits, outputs cleared; config names only the v8 inputs')
    print(f'wrote {V7.name} ({len(nb["cells"])} cells), md5 {hashlib.md5(text.encode()).hexdigest()}')


if __name__ == '__main__':
    main()
