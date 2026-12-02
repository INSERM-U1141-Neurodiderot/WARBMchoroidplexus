"""Additional file 15 - Supplementary Figure 9a: 53 energy / lipid genes changed in patient cells
with control lines in agreement.

Article (manuscript 261128): source heatmap of Fig. 10a (29 lipid genes) and Additional file 14 -
Fig. S9 (24 energy genes). In earlier drafts the 53 genes formed one heatmap (Additional file 15 -
Fig. S9a); the split into two figures was done outside this repository.

Heatmap of per-culture z-scores (log2 Eoulsan-normalised counts) of the 53 'kept' metabolic genes
(control-stable and changed vs both controls), grouped by category (Energy / Lipid) and pathway
module, with the patient mean log2FC vs both controls as bars. 170 mm wide (journal width).

Inputs : data/derived/metabolic_control_stable_results.xlsx, sheet 'kept_metabolic_genes'
           (produced by analysis item A3, session 07c51fcf cell 26; gene order and module labels
           are taken from it as is)
         data/rnaseq/...normalisedCountMatrix.xlsx (Eoulsan/DESeq2 normalised counts)
Outputs: results/figures/Additional_file_15_FigureS9_energy_lipid_genes.{png,pdf,svg,tif}
Source : scripts/recovered/B6_FigS9a_53_energy_lipid_genes_heatmap.py, session 8039902e,
         cells 501 (inputs), 502 (figure), 503 (pdf/svg/tif export; TARGET). Both artifact
         versions (09cb8077 metabolic_control_stable_results.xlsx, 6eefad22 normalised count
         matrix) are byte-identical to the copies in data/.
Deviations from the verbatim code:
  - the older 29/10 version of the same heatmap (session 07c51fcf cell 27,
    fig_control_stable_heatmap.svg) is superseded by cell 502/503 and not reproduced;
  - manuscript .docx editing (cells 497, 503 after the savefig lines) dropped;
  - 'Arial' is requested as in the original; matplotlib falls back to another sans-serif
    font if Arial is not installed.
The published panel (data/figure_panels/Additional_file_15_-_Supplementary_Figure_9_261116-corrected.ai)
was edited afterwards in Illustrator: group labels read CTR1/CTR2 instead of Ctrl1/Ctrl2.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import DERIVED, NORM_COUNTS, out

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

# ------------------------------------------------------------------ inputs (cell 501)
xf = pd.ExcelFile(DERIVED / 'metabolic_control_stable_results.xlsx')
kept = xf.parse('kept_metabolic_genes')
nc = pd.read_excel(NORM_COUNTS)
samples = [c for c in nc.columns if str(c).startswith(('Control', 'Patient'))]
nc['mean'] = nc[samples].mean(axis=1)
ncs = nc.sort_values('mean', ascending=False).drop_duplicates('Gene name').set_index('Gene name')
missing = [g for g in kept.gene if g not in ncs.index]
assert not missing, missing

# ------------------------------------------------------------------ figure (cell 502)
mpl.rcParams.update({'font.family': 'Arial', 'pdf.fonttype': 42, 'svg.fonttype': 'none', 'font.size': 7,
                     'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
                     'xtick.labelsize': 7, 'ytick.labelsize': 7, 'xtick.major.size': 2, 'ytick.major.size': 0})
import logging
logging.getLogger('matplotlib.font_manager').setLevel(logging.ERROR)  # silence 'Arial not found'
MM = 1 / 25.4
genes = kept.gene.tolist(); cats = kept.category.tolist(); modl = kept.module.tolist()
X = np.log2(ncs.loc[genes, samples].astype(float) + 1)
Z = ((X.T - X.mean(axis=1)) / X.std(axis=1, ddof=1)).T.values
lab_samples = ['328', '331', '332', '338', '341', '342', '335', '336', '337']
nE = cats.count('Energy'); gap = 0.8
ypos = np.array([i if c == 'Energy' else i + gap for i, c in enumerate(cats)])
rowh = 3.15; top = 10; Hrows = (len(genes) + gap) * rowh
FW, FH = 170, top + Hrows + 22
fig = plt.figure(figsize=(FW * MM, FH * MM))


def ax_mm(x, y, w, h):
    return fig.add_axes([x / FW, 1 - (y + h) / FH, w / FW, h / FH])


hx, hw = 27, 63
axh = ax_mm(hx, top, hw, Hrows)
norm = TwoSlopeNorm(vmin=-2, vcenter=0, vmax=2)
for yi, zrow in zip(ypos, Z):
    for j, v in enumerate(zrow):
        axh.add_patch(plt.Rectangle((j, yi), 1, 1, color=plt.cm.RdBu_r(norm(np.clip(v, -2, 2))), lw=0))
axh.set_xlim(0, 9); axh.set_ylim(ypos.max() + 1, 0)
for xv in (3, 6):
    axh.axvline(xv, color='white', lw=1.5)
axh.axhline(nE + gap / 2, color='black', lw=0.8, xmin=-0.0)
axh.set_yticks(ypos + 0.5); axh.set_yticklabels(genes, style='italic'); axh.tick_params(axis='y', pad=1.5)
axh.set_xticks(np.arange(9) + 0.5); axh.set_xticklabels(lab_samples, rotation=90)
for s in axh.spines.values():
    s.set_visible(False)
for k, g in enumerate(['Ctrl1', 'Ctrl2', 'Patient']):
    axh.text(1.5 + 3 * k, -0.6, g, ha='center', va='bottom', fontsize=8, fontweight='bold')
# category labels (rotated)
fig.text(3 / FW, 1 - (top + nE * rowh / 2) / FH, 'Energy', rotation=90, ha='center', va='center',
         fontsize=8, fontweight='bold')
fig.text(3 / FW, 1 - (top + (nE + gap + (len(genes) - nE) / 2) * rowh) / FH, 'Lipid', rotation=90,
         ha='center', va='center', fontsize=8, fontweight='bold')
# bars
axb = ax_mm(hx + hw + 4, top, 24, Hrows)
mfc = kept.patient_mean_log2FC.values
axb.barh(ypos + 0.5, mfc, height=0.72, color=['#b2182b' if v > 0 else '#2166ac' for v in mfc])
axb.axvline(0, color='black', lw=0.6); axb.set_ylim(ypos.max() + 1, 0); axb.set_xlim(-3.3, 2.6); axb.set_yticks([])
axb.set_xticks([-2, 0, 2])
for s in ('top', 'right', 'left'):
    axb.spines[s].set_visible(False)
axb.set_xlabel('Patient mean log2 fold change\nvs both controls', fontsize=7)
# module labels and separators
start = 0
blocks = []
for i in range(1, len(genes) + 1):
    if i == len(genes) or modl[i] != modl[start]:
        blocks.append((start, i - 1, modl[start])); start = i
for a_, b_, m in blocks:
    y0 = ypos[a_]; y1 = ypos[b_] + 1
    axb.text(2.75, (y0 + y1) / 2, m, ha='left', va='center', fontsize=7, clip_on=False)
    if b_ < len(genes) - 1 and not (cats[b_] == 'Energy' and cats[b_ + 1] == 'Lipid'):
        axb.plot([-3.3, 9.0], [y1, y1], color='#bbbbbb', lw=0.4, clip_on=False)
        axh.axhline(y1, color='white', lw=0.6)
axb.plot([-3.3, 9.0], [nE + gap / 2] * 2, color='black', lw=0.8, clip_on=False)
# colorbar
cax = ax_mm(hx + 6, top + Hrows + 12, hw - 12, 2.6)
cb = mpl.colorbar.ColorbarBase(cax, cmap=plt.cm.RdBu_r, norm=mpl.colors.Normalize(-2, 2),
                               orientation='horizontal', ticks=[-2, -1, 0, 1, 2])
cb.outline.set_linewidth(0.5); cax.tick_params(labelsize=7, length=2)
cax.set_xlabel('z-score of log2 normalized counts', fontsize=7, labelpad=2)

# ------------------------------------------------------------------ export (cells 502-503)
kw = dict(bbox_inches='tight', pad_inches=0.03)
base = out('Additional_file_15_FigureS9_energy_lipid_genes')
fig.savefig(str(base) + '.png', dpi=300, **kw)
fig.savefig(str(base) + '.pdf', **kw)
fig.savefig(str(base) + '.svg', **kw)
fig.savefig(str(base) + '.tif', dpi=300, pil_kwargs={'compression': 'tiff_lzw'}, **kw)
print(len(genes), 'genes;', nE, 'Energy,', len(genes) - nE, 'Lipid;', len(blocks), 'modules')
