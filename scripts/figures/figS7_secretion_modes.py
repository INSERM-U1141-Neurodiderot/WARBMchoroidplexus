"""Additional file 14 - Supplementary Figure 8: secretion pathways classified by secretion mode.

Article (manuscript 261128): Additional file 12 - Fig. S7 (Additional file 14 - Fig. S8 in
earlier drafts).

Source: script-470be226.
FIX vs original export: the original script looked for the GSEA table in the wrong workbook
and crashed; it now reads data/derived/secretion_modes_gsea.csv (found in the session inputs).
That GSEA table and the 'Secretion modes' gene sets (Table S3) are produced by scripts/analysis/A3_module_gsea.py and A2.
Output: results/figures/Additional_file_14_SuppFig8_secretion_noIL18-CASP1.{svg,png}
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (DESEQ, RAW_COUNTS, NORM_COUNTS, DE_SYMBOL, DERIVED, EXTERNAL, PANELS,
                     apply_figure_style, panel_letter, font_file, out)

import pandas as pd
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# figure style: see _common.apply_figure_style

apply_figure_style(sizes=(8, 8, 8))
mpl.rcParams.update({'font.family': 'Arial', 'font.sans-serif': ['Arial'], 'svg.fonttype': 'none',
                     'font.size': 8, 'axes.labelsize': 9, 'axes.titlesize': 9,
                     'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 8})

# Load DESeq2 results
def ld(path):
    d = pd.read_csv(path)
    return d.sort_values('baseMean', ascending=False).drop_duplicates('gene_name').set_index('gene_name')

T = {}
T['A'] = ld(DESEQ['PvsC1'])
T['B'] = ld(DESEQ['PvsC2'])
T['C'] = ld(DESEQ['C1vsC2'])

D = {k: T[k] for k in 'ABC'}

def classify(g):
    a, b, c = D['A'].loc[g], D['B'].loc[g], D['C'].loc[g]
    sig = lambda r: pd.notna(r.padj) and r.padj < 0.05
    both = sig(a) and sig(b) and np.sign(a.log2FoldChange) == np.sign(b.log2FoldChange)
    ok = (not sig(c)) and abs(c.log2FoldChange) < 0.5
    return 'KEEP' if both and ok else ('grey' if both else 'ns')

# Load secretion modes data
x = pd.ExcelFile(DERIVED / 'Additional_file_2_-_Table_S2__v2_.xlsx')
sm = pd.read_excel(x, 'Secretion modes')

# Secretion-mode GSEA results (3 contrasts + control-stable), produced by scripts/analysis/A3_module_gsea.py
sg = pd.read_csv(DERIVED / 'secretion_modes_gsea.csv')

order = ['ER export (COPII, TANGO1)', 'ER–Golgi recycling (COPI, KDEL receptors)',
         'Golgi organisation & glycosylation tethers', 'TGN sorting & constitutive carriers',
         'Constitutive exocytosis (exocyst, PM SNAREs)',
         'Regulated secretory Rabs & effectors (RAB3/RAB27)',
         'Ca2+-triggered fusion machinery', 'Dense-core / secretory granule biogenesis & cargo',
         'Secretory autophagy & GRASP/Golgi bypass (UPS type III–IV)',
         'Exosome / MVB-derived vesicle release', 'Lysosomal exocytosis',
         'Leaderless cargo & direct translocation (UPS type I)']

short = {
    'Secretory autophagy & GRASP/Golgi bypass (UPS type III–IV)': 'Secretory autophagy / GRASP bypass',
    'Leaderless cargo & direct translocation (UPS type I)': 'Leaderless cargo & direct translocation',
    'Ca2+-triggered fusion machinery': 'Ca$^{2+}$-triggered fusion machinery'
}

s2 = {
    'ER export (COPII, TANGO1)': 'ER export',
    'ER–Golgi recycling (COPI, KDEL receptors)': 'ER–Golgi recycling',
    'Golgi organisation & glycosylation tethers': 'Golgi tethers',
    'TGN sorting & constitutive carriers': 'TGN carriers',
    'Constitutive exocytosis (exocyst, PM SNAREs)': 'Constitutive exocytosis',
    'Regulated secretory Rabs & effectors (RAB3/RAB27)': 'Regulated Rabs & effectors',
    'Ca2+-triggered fusion machinery': 'Ca$^{2+}$-triggered fusion',
    'Dense-core / secretory granule biogenesis & cargo': 'Dense-core granules',
    'Secretory autophagy & GRASP/Golgi bypass (UPS type III–IV)': 'Secretory autophagy',
    'Exosome / MVB-derived vesicle release': 'Exosome release',
    'Lysosomal exocytosis': 'Lysosomal exocytosis',
    'Leaderless cargo & direct translocation (UPS type I)': 'Leaderless cargo'
}

EXCL = {'IL18', 'CASP1', 'IL1B', 'IL1A', 'GSDMD'}
rows = []
for m in order:
    genes = [g.strip() for g in sm.loc[sm.module == m, 'genes'].iloc[0].split(',')]
    for g in genes:
        if g in EXCL or g not in D['A'].index or g not in D['B'].index:
            continue
        a, b = D['A'].loc[g], D['B'].loc[g]
        if a.padj < 0.05 and b.padj < 0.05 and np.sign(a.log2FoldChange) == np.sign(b.log2FoldChange):
            c = D['C'].loc[g] if g in D['C'].index else None
            sim = c is None or ((pd.isna(c.padj) or c.padj >= 0.05) and abs(c.log2FoldChange) < 0.5)
            rows.append(dict(module=m, gene=g, lfc=(a.log2FoldChange + b.log2FoldChange) / 2,
                             sim=sim, low=a.baseMean < 100))

R = pd.DataFrame(rows)

cons = ['PvsC1', 'PvsC2', 'C1vsC2', 'patient, control-stable genes']

norm = mpl.colors.Normalize(-2.5, 2.5)
cm = plt.get_cmap('RdBu_r')

hl = [Line2D([], [], marker='o', ls='', markerfacecolor='#cccccc', markeredgecolor=e,
             markersize=ms, label=l)
      for l, ms, e in [('FDR 0.5', 4.5, 'none'), ('FDR 0.05', 7, 'k'), ('FDR ≤ 0.001', 9, 'k')]]



plt.close('all')
fig = plt.figure(figsize=(6.7, 8.6))
gs = fig.add_gridspec(1, 2, width_ratios=[0.62, 1], wspace=0.62, left=0.36, right=0.78, top=0.95, bottom=0.19)
ax = fig.add_subplot(gs[0])
for i, m in enumerate(order):
    for j, cn in enumerate(cons):
        r = sg[(sg.Term == m) & (sg.contrast == cn)].iloc[0]
        s = 18 + 70 * min(-np.log10(max(r.FDR, 1e-3)), 3) / 3
        ax.scatter(j, i, s=s, color=cm(norm(r.NES)), edgecolor='k' if r.FDR < 0.05 else 'none', lw=1.1, zorder=3)
ax.set_yticks(range(12))
ax.set_yticklabels([short.get(m, m) for m in order])
ax.set_ylim(11.6, -1.2)
ax.set_xticks(range(4))
ax.set_xticklabels(['Patient vs Ctrl1', 'Patient vs Ctrl2', 'Ctrl1 vs Ctrl2', 'Patient, control-stable'],
                   rotation=45, ha='right')
ax.set_xlim(-0.6, 3.6)
for xv in (1.5, 2.5):
    ax.axvline(xv, color='#bbbbbb', lw=0.6)
for yv in (4.5, 7.5):
    ax.axhline(yv, color='#777777', lw=0.6, ls='--')
for yv, lab in [(-0.55, 'Constitutive'), (4.42, 'Regulated'), (7.42, 'Unconventional')]:
    ax.text(3.58, yv, lab, ha='right', va='bottom', fontsize=8, fontweight='bold', color='#444444')
for sp in ['top', 'right']:
    ax.spines[sp].set_visible(False)
ax.text(-1.55, 1.0, 'a', transform=ax.transAxes, fontsize=10, fontweight='bold')
cax = fig.add_axes([0.06, 0.055, 0.2, 0.011])
cb = fig.colorbar(mpl.cm.ScalarMappable(norm, cm), cax=cax, orientation='horizontal')
cb.set_label('GSEA NES', fontsize=8)
cb.ax.tick_params(labelsize=8)
fig.legend(handles=hl, loc='lower left', bbox_to_anchor=(0.30, 0.03), ncol=3, frameon=False,
           handletextpad=0.2, columnspacing=0.8, fontsize=8)

bx = fig.add_subplot(gs[1])
y = 0
yt = []
ylab = []
bounds = []
for m in order:
    sub = R[R.module == m]
    y0 = y
    for _, r in sub.iterrows():
        col = '#b2182b' if r.lfc > 0 else '#2166ac'
        bx.plot([0, r.lfc], [y, y], color='#bbbbbb', lw=0.7, zorder=1)
        bx.scatter(r.lfc, y, s=20, facecolor=col if r.sim else 'white', edgecolor=col, lw=1, zorder=3)
        yt.append(y)
        ylab.append(r.gene + ('*' if r.low else ''))
        y += 1
    bounds.append((m, y0, y - 1))
    y += 0.8
bx.set_yticks(yt)
bx.set_yticklabels(ylab, style='italic', fontsize=8)
bx.axvline(0, color='#777777', lw=0.6)
tr = mpl.transforms.blended_transform_factory(bx.transAxes, bx.transData)
for m, a0, a1 in bounds:
    bx.plot([1.02, 1.02], [a0 - 0.3, a1 + 0.3], color='#888888', lw=0.8, transform=tr, clip_on=False)
    bx.text(1.05, (a0 + a1) / 2, s2[m], transform=tr, va='center', fontsize=8, color='#333333')
for m, a0, a1 in bounds[:-1]:
    bx.axhline(a1 + 0.9, color='#e5e5e5', lw=0.5, zorder=0)
bx.set_xlabel('Patient mean log$_2$FC vs both controls')
bx.set_ylim(y - 0.5, -1.0)
bx.set_xlim(-4.5, 3.2)
for sp in ['top', 'right']:
    bx.spines[sp].set_visible(False)
bx.text(-0.45, 1.0, 'b', transform=bx.transAxes, fontsize=10, fontweight='bold')
fig.legend(handles=[Line2D([], [], marker='o', ls='', markerfacecolor='#444444', markeredgecolor='#444444',
                           label='control lines similar'),
                    Line2D([], [], marker='o', ls='', markerfacecolor='white', markeredgecolor='#444444',
                           label='Ctrl1 ≠ Ctrl2')],
           loc='lower left', bbox_to_anchor=(0.30, 0.0), ncol=2, frameon=False, fontsize=8, handletextpad=0.1)
fig.text(0.72, 0.012, '* baseMean < 100', fontsize=8, color='#555555')

fn = str(out('Additional_file_14_SuppFig8_secretion_noIL18-CASP1'))
fig.savefig(fn + '.svg')
fig.savefig(fn + '.png', dpi=300)
