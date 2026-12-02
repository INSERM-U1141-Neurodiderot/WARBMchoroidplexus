"""Additional file 6 - Supplementary Figure 1, panels d-g (+ a-c pasted as an image).

Article (manuscript 261128): Additional file 10 - Fig. S5d-f (Additional file 6 - Fig. S1 in
earlier drafts; panel g, SREBP targets, is now Fig. 10b).

Source: script-57a21317.
  a-c  raster of the composite written by figS5_panels_a-c.py (PCA, comparison design,
       trafficking scatter); run that script first (run_all.sh does)
  d    proliferation markers + HHIP (log2 normalised counts)
  e    GSEA NES of the curated cell-cycle module in the 3 comparisons
  f    log2FC of the leading edge of GO 'DNA replication' in the 3 comparisons
  g    log2FC heatmap of 10 SREBP targets (in the 261122 version this panel moved to
       Fig. S9b, see figS9_assembly.py)
FIX vs original export: the original script could not find the GO leading-edge table and
plotted only 5 genes in panel f; this version reads the 81 leading-edge genes from
data/derived/GO_BP_GSEA_control_stable.xlsx, as stated in the legend.
Output: results/figures/SuppFig1_complete.{svg,png}
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (DESEQ, RAW_COUNTS, NORM_COUNTS, DE_SYMBOL, DERIVED, EXTERNAL, PANELS,
                     apply_figure_style, panel_letter, font_file, out)

import pandas as pd
import numpy as np
import re
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.patches import Patch
from PIL import Image
import pymupdf

# figure style: see _common.apply_figure_style

apply_figure_style(sizes=(8, 7, 6))
mpl.rcParams['svg.fonttype'] = 'none'

# Load DESeq2 results
c1 = pd.read_csv(DESEQ['PvsC1'])
c2 = pd.read_csv(DESEQ['PvsC2'])
cc = pd.read_csv(DESEQ['C1vsC2'])

def tab(df):
    return df.dropna(subset=['gene_name']).sort_values('baseMean', ascending=False).drop_duplicates('gene_name').set_index('gene_name')

T1, T2, TC = tab(c1), tab(c2), tab(cc)

# Load count matrix
raw = pd.read_excel(RAW_COUNTS, engine='openpyxl')
cul = ['2025-328', '2025-331', '2025-332', '2025-338', '2025-341', '2025-342', '2025-335', '2025-336', '2025-337']
R = pd.DataFrame({c: raw[c + 'a'] + raw[c + 'b'] for c in cul}); R.index = raw['Id']
lg = np.log(R.replace(0, np.nan)); ok = lg.notna().all(1)
gm = lg[ok].mean(1); sf = np.exp((lg[ok].sub(gm, axis=0)).median())
N = R / sf; N['gene'] = raw['Gene name'].values
Ng = N.copy(); Ng['mean'] = Ng[cul].mean(1); Ng = Ng.sort_values('mean', ascending=False).drop_duplicates('gene').set_index('gene')[cul]
LN = np.log2(Ng + 1)

grp = {'Ctrl1': cul[:3], 'Ctrl2': cul[3:6], 'Patient': cul[6:]}
col = {'Ctrl1': '#56B4E9', 'Ctrl2': '#0072B2', 'Patient': '#D55E00'}

# Load development results
dev = pd.ExcelFile(DERIVED / 'development_results.xlsx')
G3 = dev.parse('GSEA_modules_3_contrasts')

# Control-stable universe
def bygene(d):
    d = d.dropna(subset=['gene_name']); d = d.loc[d.groupby('gene_name')['baseMean'].idxmax()]
    return d.set_index('gene_name')
g1, g2, g3 = bygene(c1), bygene(c2), bygene(cc)
m_df = g1[['baseMean', 'log2FoldChange', 'stat', 'padj']].join(g2[['log2FoldChange', 'stat', 'padj']], lsuffix='_PvsC1', rsuffix='_PvsC2').join(g3[['log2FoldChange', 'stat', 'padj']].rename(columns=lambda c: c + '_C1vsC2'))
stab = ((m_df.padj_C1vsC2 >= 0.05) | m_df.padj_C1vsC2.isna()) & (m_df.log2FoldChange_C1vsC2.abs() < 0.5)
U = m_df[stab & m_df.stat_PvsC1.notna() & m_df.stat_PvsC2.notna()].copy()
U['rank'] = (U.stat_PvsC1 + U.stat_PvsC2) / 2

# Load GO GSEA results (control-stable)
go_gsea = pd.ExcelFile(DERIVED / 'development_results.xlsx')
# Use development_results for GSEA_control_stable
dm = dev.parse('GSEA_control_stable')

# Panels a-c: composite produced by figS5_panels_a-c.py (results/figures/SuppFig1_composite.png);
# falls back to the stored copy data/figure_panels/SuppFig1_composite.png if not generated yet.
_s1 = out('SuppFig1_composite.png')
s1 = Image.open(_s1 if _s1.exists() else PANELS / 'SuppFig1_composite.png').convert('RGB')
# (the original export also rasterised Figure_rab3gap1.ai here; that image was never placed in S1, removed)

# Split s1 into upper (a-b) and lower (c) parts
s1a = np.asarray(s1)[:930]
s1c = np.asarray(s1)[930:]

# DNA replication leading edge data
# Need to reconstruct L (leading-edge log2FC table)
# Load GO BP GSEA results
# We need go_bp_gsea results - reconstruct from U
# The leading edge genes for DNA replication were computed in the trace
# We need to re-run GSEA to get them, or use the saved file
# The trace saved 'go_bp_gsea_control_stable.csv' - reconstruct from artifacts
# Since we don't have that file directly, reconstruct the needed data

# Reconstruct lab5 and L from U
# lab5 = ['PCLAF','CDC45','POLE2','GINS1','CDC7'] - cited in trace as leading edge
lab5 = ['PCLAF', 'CDC45', 'POLE2', 'GINS1', 'CDC7']
_go = pd.read_excel(DERIVED / 'GO_BP_GSEA_control_stable.xlsx', sheet_name='all_terms')
L_genes = [g.strip() for g in _go.loc[_go.term == 'DNA replication', 'le_genes'].iloc[0].split(',')]
assert len(L_genes) == 81, len(L_genes)
L = pd.DataFrame({
    'PvsC1': T1.log2FoldChange.reindex(L_genes),
    'PvsC2': T2.log2FoldChange.reindex(L_genes),
    'C1vsC2': TC.log2FoldChange.reindex(L_genes)
}).dropna()

# Cell-cycle module data
m_cc = G3[G3.module == 'Proliferation / cell cycle'].set_index('contrast')
rowsb = [('Patient vs Controle1', 'Patient vs Ctrl1'),
         ('Patient vs Controle2', 'Patient vs Ctrl2'),
         ('Controle1 vs Controle2', 'Ctrl1 vs Ctrl2')]
bc = ['#555555', '#555555', col['Ctrl2']]
cols3 = ['PvsC1', 'PvsC2', 'C1vsC2']
labs3 = ['Patient\nvs Ctrl1', 'Patient\nvs Ctrl2', 'Ctrl1\nvs Ctrl2']

# SREBP genes
sg = ['HMGCS1', 'HMGCR', 'INSIG1', 'DHCR24', 'EBP', 'TM7SF2', 'HSD17B7', 'FASN', 'SCD', 'ACSS2']

# Genes differing between control lines
dg = ['MKI67', 'TOP2A', 'CDK1', 'CCNB1', 'HHIP']

# lfc_heat colormap
cm = plt.get_cmap('RdBu_r')
norm = mcolors.Normalize(-2.5, 2.5)


def fmt1(v):
    s = f'{v:.1f}'; return '0.0' if s == '-0.0' else s


def lfc_heat(ax, genes_, blocks=None, title=None, cbar_ax=None, label_x=2.62):
    M = np.array([[T1.log2FoldChange[g], T2.log2FoldChange[g], TC.log2FoldChange[g]] for g in genes_])
    ax.imshow(M, cmap=cm, norm=norm, aspect='auto')
    for i in range(M.shape[0]):
        for j in range(3):
            v = M[i, j]; ax.text(j, i, fmt1(v), ha='center', va='center', fontsize=6, color='white' if abs(v) > 1.4 else 'black')
    ax.set_yticks(range(len(genes_))); ax.set_yticklabels(genes_, style='italic')
    ax.set_xticks(range(3)); ax.set_xticklabels(['Patient\nvs Ctrl1', 'Patient\nvs Ctrl2', 'Ctrl1\nvs Ctrl2']); ax.xaxis.tick_top(); ax.tick_params(length=0)
    for s in ax.spines.values(): s.set_visible(False)
    if blocks:
        start = 0
        for name, n in blocks:
            if start > 0: ax.axhline(start - 0.5, color='k', lw=0.8)
            ax.text(label_x, start + (n - 1) / 2, name, va='center', ha='left', fontsize=6, color='#444444'); start += n
    if title: ax.set_title(title, loc='left', pad=24)
    if cbar_ax is not None:
        cb = plt.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cm), cax=cbar_ax, orientation='horizontal'); cb.set_label('log₂ fold change'); cb.set_ticks([-2, -1, 0, 1, 2])


def add_ax(fig, x, y, w, h):
    W, H = fig.get_size_inches(); return fig.add_axes([x / W, y / H, w / W, h / H])


def img_ax(fig, im, x, y, h):
    ar = im.shape[1] / im.shape[0]; ax = add_ax(fig, x, y, h * ar, h); ax.imshow(im, interpolation='lanczos'); ax.axis('off'); return ax, h * ar


def letter(fig, ch, x, y):
    W, H = fig.get_size_inches(); fig.text(x / W, y / H, ch, fontsize=10, fontweight='bold', va='top', ha='left')


def strip(ax, genes_, shade_from=None, ylim=None, title=None, legend=True):
    rng_s = np.random.default_rng(3)
    for gi, g in enumerate(genes_):
        for k, (gname, cs) in enumerate(grp.items()):
            x0 = gi + (k - 1) * 0.25; v = LN.loc[g, cs].values
            ax.scatter(x0 + rng_s.uniform(-0.05, 0.05, 3), v, s=14, color=col[gname], edgecolor='k', lw=0.4, zorder=3, label=gname if gi == 0 else None)
            ax.hlines(np.median(v), x0 - 0.09, x0 + 0.09, color='k', lw=0.9, zorder=4)
    if shade_from is not None:
        ax.axvspan(shade_from - 0.5, len(genes_) - 0.5, color='#ebebeb', zorder=0, lw=0)
    ax.set_xticks(range(len(genes_))); ax.set_xticklabels(genes_, style='italic', rotation=40, ha='right')
    ax.set_xlim(-0.5, len(genes_) - 0.5); ax.set_ylabel('log₂ normalized counts')
    if ylim: ax.set_ylim(*ylim)
    if title: ax.set_title(title, loc='left')


# Build SuppFig1_complete
rng = np.random.default_rng(1)
fig = plt.figure(figsize=(7.4, 10.2))
img_ax(fig, s1a, 0.05, 7.55, 2.6); _, wc = img_ax(fig, s1c, 0.05, 3.55, 3.9)
axd = add_ax(fig, wc + 0.75, 4.05, 7.3 - wc - 0.75, 3.0)
strip(axd, dg, ylim=(-0.3, 13.5), title='Genes changed vs both controls\nbut differing between control lines')
axd.legend(frameon=False, loc='lower left', handletextpad=0.1, bbox_to_anchor=(0.0, 0.0)); letter(fig, 'd', wc + 0.1, 7.4)
axe = add_ax(fig, 1.05, 0.6, 1.35, 2.35)
for i, (k, lab) in enumerate(rowsb):
    axe.barh(i, m_cc.loc[k, 'NES'], color=bc[i], height=0.6)
    axe.text(m_cc.loc[k, 'NES'] + 0.08, i, f'FDR {m_cc.loc[k, "FDR"]:.3f}', ha='left', va='center', fontsize=6, color='white')
axe.set_yticks(range(3)); axe.set_yticklabels([l for _, l in rowsb]); axe.invert_yaxis(); axe.axvline(0, color='k', lw=0.8)
axe.set_xlim(-2.6, 0.2); axe.set_xticks([-2, -1, 0]); axe.set_xlabel('NES, curated cell-cycle\nmodule (18 genes)')
axe.set_title('Cell-cycle module:\ncontrols differ as much\nas patient vs controls', loc='left'); letter(fig, 'e', 0.05, 3.35)
axf = add_ax(fig, 3.2, 0.6, 1.65, 2.35)
for i, cname in enumerate(cols3):
    v = L[cname].values
    axf.boxplot(v, positions=[i], widths=0.5, showfliers=False, medianprops=dict(color='k', lw=1.2), boxprops=dict(lw=0.7), whiskerprops=dict(lw=0.7), capprops=dict(lw=0.7))
    axf.scatter(i + rng.uniform(-0.17, 0.17, len(v)), v, s=5, color=bc[i], alpha=0.5, lw=0, zorder=3)
    axf.scatter([i] * 5, L.loc[lab5, cname], s=12, facecolor='none', edgecolor='k', lw=0.6, zorder=4)
    axf.text(i, 0.45, f'median\n{np.median(v):.2f}', ha='center', va='bottom', fontsize=6)
order = L.loc[lab5, 'C1vsC2'].sort_values(ascending=False).index
for k_, g_ in enumerate(order):
    axf.annotate(g_, (2.05, L.loc[g_, 'C1vsC2']), xytext=(2.5, -0.2 - k_ * 0.35), fontsize=5.5, style='italic', va='center', arrowprops=dict(arrowstyle='-', lw=0.4, color='#555555'))
axf.axhline(0, color='k', lw=0.6, ls=':'); axf.set_xticks(range(3)); axf.set_xticklabels(labs3); axf.set_ylim(-4.0, 0.95); axf.set_xlim(-0.55, 3.3)
axf.set_ylabel('log₂ fold change'); axf.set_title('DNA replication leading\nedge (81 genes): also\nlower in Ctrl1 than Ctrl2', loc='left')
letter(fig, 'f', 2.65, 3.35)
axg = add_ax(fig, 5.8, 0.75, 1.3, 2.0); caxg = add_ax(fig, 5.8, 0.3, 1.3, 0.08)
lfc_heat(axg, sg, title='SREBP targets: up in patient,\nbut lower in Ctrl1 than Ctrl2', cbar_ax=caxg); letter(fig, 'g', 5.1, 3.35)
fig.savefig(out('SuppFig1_complete.svg')); fig.savefig(out('SuppFig1_complete.png'), dpi=300); plt.close(fig)
