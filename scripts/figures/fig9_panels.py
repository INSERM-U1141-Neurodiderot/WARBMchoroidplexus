"""Figure 8 a-b: trafficking / lipid module GSEA (control-stable genes) and gene log2FC grid.

Article (manuscript 261128): Fig. 9 (Fig. 8 in earlier drafts).

Produces
  results/figures/Figure8_lysosome_trafficking_secretion_lipid_Arial.{svg,png}
    a  NES of the 17 trafficking/autophagy modules (primary cilium excluded) and 6 lipid
       modules, GSEA on control-stable genes (patient vs both controls); bar shade by FDR
       (< 0.05, < 0.25, >= 0.25), FDR printed at the bar end; "(n)" = number of
       control-stable genes of the module
    b  log2 fold change (Patient vs Ctrl1, Patient vs Ctrl2, Ctrl1 vs Ctrl2) of 40 genes in
       9 groups, all changed in the same direction vs both controls (padj < 0.05) and
       control-stable; '*' = baseMean < 100
  This SVG was then edited in Illustrator -> data/figure_panels/Figure8_v2.ai
  -> Main/Figure 8-corrected.ai (re-typeset by fig9_layout.py).

Inputs
  data/rnaseq/deseq2_Patient_vs_Controle1.csv, deseq2_Patient_vs_Controle2.csv,
       deseq2_Controle1_vs_Controle2.csv
  data/derived/Additional_file_2_-_Table_S2__v2_.xlsx  (= session artifact d929708b
       'Additional file 2 - Table S2 (v2).xlsx', identical md5; sheets 'GSEA results',
       'Intracellular trafficking and a', 'Energy and lipid metabolism').
       Module NES/FDR come from the module GSEA of scripts/recovered/A3_* (now scripts/analysis/A3_module_gsea.py),
       assembled into this workbook by A2_* cell 199.

Source: scripts/recovered/B3_Figure8_module_NES_and_log2FC_grid.py,
        session 8039902e cells 383-388 (target #388, the latest version). The earlier draft
        of session 07c51fcf #202-204 (fig8_trafficking_lipid_control_stable.svg: 21 genes incl.
        'controls differ' genes, NES from trafficking_results.xlsx / metabolic_control_stable_
        results.xlsx) was superseded by #388 and is not reproduced.

Deviations from the verbatim cells
  * Font: 'Arial' requested; falls back to Liberation Sans / DejaVu Sans if Arial is absent.
  * #388 wrapped apply_figure_style() in try/except NameError; the stroke widths of the
    published file (axes 0.6 pt, legend patches 0.6 pt) show that it was active, so it is
    called (the _common version, same rcParams for this figure).
  * Output folder out9/ -> results/figures/.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import DESEQ, DERIVED, apply_figure_style, out

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

TABLE_S2 = DERIVED / 'Additional_file_2_-_Table_S2__v2_.xlsx'

# --------------------------------------------------------------------------- data (cells 383-387)
D = {}
for k, key in (('A', 'PvsC1'), ('B', 'PvsC2'), ('C', 'C1vsC2')):
    t = pd.read_csv(DESEQ[key], sep=None, engine='python')
    D[k] = t.sort_values('baseMean', ascending=False).drop_duplicates('gene_name').set_index('gene_name')
x = pd.ExcelFile(TABLE_S2)
gr = pd.read_excel(x, 'GSEA results')
tr = pd.read_excel(x, 'Intracellular trafficking and a'); lp = pd.read_excel(x, 'Energy and lipid metabolism')
A, B_, C = D['A'], D['B'], D['C']

# control-stable genes: C1vsC2 padj >= 0.05 (or NA / absent) and |log2FC| < 0.5, Wald stat in both patient contrasts
common = A.index.intersection(B_.index)
cs = [g for g in common if (g not in C.index) or ((pd.isna(C.loc[g, 'padj']) or C.loc[g, 'padj'] >= 0.05)
                                                 and abs(C.loc[g, 'log2FoldChange']) < 0.5)]
cs = [g for g in cs if pd.notna(A.loc[g, 'stat']) and pd.notna(B_.loc[g, 'stat'])]
css = set(cs)
print('control-stable genes', len(cs))
def ncs(genes): return sum(1 for g in genes if g in css)

ntr = {r.module: ncs([g.strip() for g in r.genes.split(',')]) for _, r in tr.iterrows()}
nfig = {**ntr, 'Microtubule motors & adaptors': 8}        # hard-coded in cell 387
lip = ['Phospholipid synthesis', 'Sphingolipid/ceramide', 'TG synthesis', 'Lipid TFs/sensors (PPAR)',
       'Peroxisomal beta-oxidation', 'Mito FA beta-oxidation']
nlp = {r.module: ncs([g.strip() for g in r.genes.split(',')]) for _, r in lp.iterrows()}
g2 = gr.set_index('module')
trm = [m for m in ntr if m != 'Primary cilium / IFT']
NES, FDR = 'NES | Patient, control-stable genes', 'FDR | Patient, control-stable genes'
ta = g2.loc[trm, [NES, FDR]].sort_values(NES, ascending=False)
la = g2.loc[lip, [NES, FDR]].sort_values(NES, ascending=False)


def agree(g):
    a, b, c = A.loc[g], B_.loc[g], (C.loc[g] if g in C.index else None)
    ok = a.padj < 0.05 and b.padj < 0.05 and np.sign(a.log2FoldChange) == np.sign(b.log2FoldChange)
    sim = c is None or ((pd.isna(c.padj) or c.padj >= 0.05) and abs(c.log2FoldChange) < 0.5)
    return ok, sim


# --------------------------------------------------------------------------- figure (cell 388)
apply_figure_style(sizes=(8, 8, 8))
mpl.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans'],
                     'svg.fonttype': 'none', 'font.size': 8, 'axes.labelsize': 9, 'axes.titlesize': 9,
                     'xtick.labelsize': 8, 'ytick.labelsize': 8})
groups = [('Lysosome / TFEB', ['TFEB', 'HEXA', 'ATP6V1A', 'LAMP1', 'CTSD', 'MCOLN1']),
          ('Autophagy receptors', ['SQSTM1', 'RETREG1', 'CCPG1']),
          ('Caveolae endocytosis', ['CAV1', 'CAV2', 'CAVIN1']),
          ('Recycling endosome', ['RAB11FIP1', 'RAB4B', 'SNX2', 'SNX3']),
          ('ER–Golgi export', ['SEC23A', 'KDELR3', 'PRKD1', 'RAB6B']),
          ('Regulated secretion', ['EXPH5', 'RPH3AL', 'PTPRN', 'RAB27B', 'RAB3IP']),
          ('Unconventional secretion', ['SYT7', 'MYO1C', 'TRIM16', 'CD63', 'HMGB1', 'LGALS3']),
          ('Lipid handling', ['LPIN1', 'NPC2', 'PLIN2', 'PLIN4']),
          ('Lipid GO leading edge', ['GPAT2', 'AGPAT4', 'ST6GALNAC5', 'AKR1C3', 'INSIG2'])]
for _, gl in groups:
    for g in gl:
        ok, sim = agree(g); assert ok and sim, g

plt.close('all')
fig = plt.figure(figsize=(6.7, 8.4))
axa = fig.add_axes([0.33, 0.08, 0.20, 0.84]); axb = fig.add_axes([0.66, 0.08, 0.16, 0.84])
# panel a
rows = list(ta.itertuples()) + [None] + list(la.itertuples())
ylab = []; y = 0; ys = []
for r in rows:
    if r is None: y += 0.6; continue
    nes, fdr = r[1], r[2]; m = r[0]; n = nfig.get(m, nlp.get(m))
    colr = '#333333' if fdr < 0.05 else ('#8c8c8c' if fdr < 0.25 else '#d0d0d0')
    axa.barh(y, nes, color=colr, height=0.72)
    axa.text(nes + (0.06 if nes > 0 else -0.06), y, f'{fdr:.3f}' if fdr < 0.01 else f'{fdr:.2f}',
             va='center', ha='left' if nes > 0 else 'right', fontsize=8)
    ys.append(y); ylab.append(f'{m} ({n})'); y += 1
axa.axhline(len(ta) - 0.2, color='#999999', lw=0.6, ls=':')
axa.set_yticks(ys); axa.set_yticklabels(ylab); axa.set_ylim(y - 0.4, -0.6); axa.axvline(0, color='k', lw=0.8)
axa.set_xlim(-2.4, 2.6); axa.set_xlabel('NES, patient vs both controls\n(control-stable genes)')
for sp in ['top', 'right']: axa.spines[sp].set_visible(False)
axa.legend(handles=[Patch(color='#333333', label='FDR < 0.05'), Patch(color='#8c8c8c', label='FDR < 0.25'),
                    Patch(color='#d0d0d0', label='FDR ≥ 0.25')], loc='lower right', frameon=False, fontsize=8, handlelength=1.2)
fig.text(0.01, 0.955, 'a', fontsize=10, fontweight='bold')
# panel b
genes = [g for _, gl in groups for g in gl]
M = np.array([[A.loc[g, 'log2FoldChange'], B_.loc[g, 'log2FoldChange'], C.loc[g, 'log2FoldChange']] for g in genes])
yy = []; y = 0; bounds = []
for name, gl in groups:
    y0 = y
    for g in gl: yy.append(y); y += 1
    bounds.append((name, y0, y - 1))
cm = plt.get_cmap('RdBu_r'); norm = mpl.colors.TwoSlopeNorm(0, -2.5, 2.5)
for i, (g, yv) in enumerate(zip(genes, yy)):
    for j in range(3):
        v = M[i, j]; axb.add_patch(mpl.patches.Rectangle((j - 0.5, yv - 0.5), 1, 1, color=cm(norm(v)), lw=0))
        axb.text(j, yv, f'{v:.1f}', ha='center', va='center', fontsize=8, color='white' if abs(v) > 1.4 else 'black')
for name, a0, a1 in bounds[1:]: axb.axhline(a0 - 0.5, color='k', lw=0.8)
axb.set_xlim(-0.5, 2.5); axb.set_ylim(y - 0.5, -0.5)
axb.set_yticks(yy); axb.set_yticklabels([g + ('*' if A.loc[g, 'baseMean'] < 100 else '') for g in genes], style='italic')
axb.xaxis.tick_top(); axb.set_xticks(range(3)); axb.set_xticklabels(['Patient\nvs Ctrl1', 'Patient\nvs Ctrl2', 'Ctrl1\nvs Ctrl2'])
axb.tick_params(length=0)
for sp in axb.spines.values(): sp.set_visible(False)
for name, a0, a1 in bounds: axb.text(2.65, (a0 + a1) / 2, name, va='center', ha='left', fontsize=8, color='#333333')
cax = fig.add_axes([0.66, 0.035, 0.16, 0.011])
cb = fig.colorbar(mpl.cm.ScalarMappable(norm, cm), cax=cax, orientation='horizontal')
cb.set_label('log$_2$ fold change', fontsize=8); cb.ax.tick_params(labelsize=8)
fig.text(0.55, 0.955, 'b', fontsize=10, fontweight='bold')
fig.text(0.84, 0.012, '* baseMean < 100', fontsize=8, color='#555555')
f8 = out('Figure8_lysosome_trafficking_secretion_lipid_Arial')
fig.savefig(f'{f8}.svg'); fig.savefig(f'{f8}.png', dpi=300)

# source values (not written by the original cell; printed for checking)
print(pd.concat([ta.assign(group='trafficking'), la.assign(group='lipid')]).round(3).to_string())
print(len(genes), 'genes in panel b')
