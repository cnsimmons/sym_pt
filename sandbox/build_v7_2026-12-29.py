"""
build_v7_2026-12-29.py - writes sym_pt_paper_talk_12-8_ventral_v7_2026-12-29.ipynb from v6 as run (md5 checked).
Changes, each an exact replacement that must match once (otherwise STOP, nothing written):
  voxels  the univariate file is voxels_catall_12-8_2026-12-29's hybrid: the paper's file with only the
          volume column on category vs all (copes 6-9, as TFCE); the independent stats are that run's
  floor   MIN_VOX_RENDER 30 -> 1: Figure 7 draws every surviving cluster, whatever its size
  check   the stats-identity cell compares against voxels_catall_12-8_2026-12-29's paired run
  notes   the header and the Figure 7 caption line say so
Every other line is v6's. Outputs are cleared; nbconvert fills them. Writes only the v7 notebook.
Usage (from /user_data/csimmon2/git_repos/sym_pt/sandbox): python build_v7_2026-12-29.py
"""
import hashlib
import json
import sys
from pathlib import Path

SB = Path('/user_data/csimmon2/git_repos/sym_pt/sandbox')
V6 = SB / 'sym_pt_paper_talk_12-8_ventral_v6_2026-12-29.ipynb'
V7 = SB / 'sym_pt_paper_talk_12-8_ventral_v7_2026-12-29.ipynb'
V6_MD5 = 'caec7cf5aa908ada76541fc9eb3c636e'          # v6 as run on 2026-12-29 (branch outputs-12-29)
VOX = 'sandbox/voxels_catall_12-8_2026-12-29'

EDITS = [   # (v6 cell index, exact old text, new text)
    (0, "- **Writes only to** `sandbox/paper_talk_12-8_ventral_v6_2026-12-29/`.",
     "- **v7 (2026-12-29):** the number of category-selective voxels on category vs all the others (copes 6-9, "
     "as TFCE), from `voxels_catall_12-8_2026-12-29`; Figure 7 draws every surviving cluster (no size floor). "
     "Every other line as in v6.\n"
     "- **Writes only to** `sandbox/paper_talk_12-8_ventral_v7_2026-12-29/`."),
    (2, "#   v6 (2026-12-29): one mask for the whole paper, no superior LOC.",
     "#   v7 (2026-12-29): selective-voxel counts on category vs all (copes 6-9, as TFCE): the univariate file\n"
     "#     is voxels_catall_12-8_2026-12-29.py's hybrid (only its volume column changes); Figure 7 has no\n"
     "#     size floor. Every other line is v6's.\n"
     "#   v6 (2026-12-29): one mask for the whole paper, no superior LOC."),
    (2, "ROOT / 'sandbox/lo_inf_lx_12-8_2026-12-29/harmonized/lo_inf_lx/univariate_v1_harmonized_sqrt.csv'   # LO inferior, with LX",
     f"ROOT / '{VOX}/hybrid/univariate_v1_harmonized_sqrt.csv'   # LO inferior, with LX; volume category vs all"),
    (2, "ROOT / 'sandbox/lo_inf_lx_12-8_2026-12-29/stats/stats_results_current_independent_lo_inf_12-8.csv'  # control tests independent",
     f"ROOT / '{VOX}/stats/stats_results_current_independent_voxcat_12-8.csv'  # control tests independent"),
    (2, "ROOT / 'sandbox/paper_talk_12-8_ventral_v6_2026-12-29'", "ROOT / 'sandbox/paper_talk_12-8_ventral_v7_2026-12-29'"),
    (11, "the paired run in lo_inf_lx_12-8_2026-12-29 (same script, same inputs)",
     "the paired run in voxels_catall_12-8_2026-12-29 (same script, same inputs)"),
    (11, "ROOT / 'sandbox/lo_inf_lx_12-8_2026-12-29/stats/stats_results_lo_inf_12-8.csv'",
     f"ROOT / '{VOX}/stats/stats_results_voxcat_12-8.csv'"),
    (11, "print('stats identical to the lo_inf_lx_12-8 paired run:', _same)",
     "print('stats identical to the voxels_catall_12-8 paired run:', _same)"),
    (23, "MIN_VOX_RENDER = 30", "MIN_VOX_RENDER = 1   # v7: no size floor, every surviving cluster is drawn"),
    (29, "print(f'caption: components below {MIN_VOX_RENDER} voxels are not drawn; Table S1 lists every cluster')",
     "print('caption: every surviving cluster is drawn' if MIN_VOX_RENDER <= 1 else\n"
     "      f'caption: components below {MIN_VOX_RENDER} voxels are not drawn; Table S1 lists every cluster')"),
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
    left = [t for t in ('lo_inf_lx/univariate_v1_harmonized_sqrt.csv', 'stats_results_current_independent_lo_inf',
                        'paper_talk_12-8_ventral_v6') if t in cfg]
    if left:
        sys.exit(f'STOP: config still names {left}')
    text = json.dumps(nb, indent=1, sort_keys=True, ensure_ascii=False) + '\n'
    V7.write_text(text, encoding='utf-8')
    print(f'v6 md5 OK; {len(EDITS)} edits, outputs cleared; config names only the v7 inputs')
    print(f'wrote {V7.name} ({len(nb["cells"])} cells), md5 {hashlib.md5(text.encode()).hexdigest()}')


if __name__ == '__main__':
    main()
