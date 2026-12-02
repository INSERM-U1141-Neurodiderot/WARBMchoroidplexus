"""Additional file 6 - Supplementary Figure 1, panels a-c.

Article (manuscript 261128): Additional file 10 - Fig. S5a-c (Additional file 6 - Fig. S1 in
earlier drafts).

  a  PCA of the 9 fibroblast cultures (pyDESeq2 VST, 500 most variable genes)
  b  comparison-design schematic with the number of genes at padj < 0.05 in each DESeq2
     comparison and the control-agreement rule
  c  trafficking genes: control difference (log2FC Ctrl1 vs Ctrl2) vs patient change
     (mean log2FC vs both controls); 'kept' genes coloured and labelled when |mean log2FC| > 0.7

Inputs : raw HTSeq count matrix (data/rnaseq), DESeq2 tables (data/rnaseq) for the gene
         counts of panel b, data/derived/trafficking_results.xlsx sheet 'all_genes_flags'
         (produced by analysis item A3, session 07c51fcf cells 52-58) for panel c.
Outputs: results/figures/pca_9cultures_vst_top500.csv           (cell 31)
         results/figures/SuppFig1_ab_PCA_strategy.{svg,png}      (cell 41)
         results/figures/SuppFig1c_trafficking_control_vs_patient_scatter.{svg,png}
         results/figures/SuppFig1_composite.png                  (a, b on top, c below; cell 41)
Source : scripts/recovered/B4_B5_SuppFig1_PCA_design_scatter_CDH2.py, session 8039902e,
         cells 31 (PCA; TARGET) and 41 (panels a-b and composite; TARGET; latest version of
         cell 40). Panel c: in cell 41 it was NOT drawn but pasted as a raster taken from an
         older manuscript draft (Draft1_v10 .docx, image of paragraph 63 = 'sf1_current.png').
         That raster is fig_trafficking_control_vs_patient_scatter.png, drawn by fig_scatter()
         of scripts/recovered/A3_module_GSEA_metabolism_trafficking_development_secretion.py,
         session 07c51fcf cell 56 (latest definition; called with noun='trafficking',
         lab_thr=0.7, big_thr=3; helper stack() from cell 41 of the same session). It is redrawn here with that
         code from the saved per-gene flags instead of being pasted.
Deviations from the verbatim code:
  - panel c is redrawn (see above) rather than pasted from the .docx;
    T_tr['Gu'] is rebuilt as all_genes_flags.drop_duplicates('gene') (the gene-level
    columns are identical across the modules a gene belongs to; empty 'patient_specific'
    strings come back from Excel as NaN and are restored to '');
  - the gene counts written in panel b were typed by hand in cell 41; here they are
    recomputed from the DESeq2 tables and checked against the typed values (assert);
  - figure style: _common.apply_figure_style(sizes=(8,7,6), font='DejaVu Sans') reproduces the
    'figure-style' skill helper used in the session (default sans-serif = DejaVu Sans).
"""
import sys
import re
import warnings
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import DESEQ, RAW_COUNTS, DERIVED, apply_figure_style, panel_letter, out

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib.patches import FancyBboxPatch

warnings.filterwarnings('ignore')

# ============================================================== cell 31: PCA (pyDESeq2 VST)
from pydeseq2.dds import DeseqDataSet

df = pd.read_excel(RAW_COUNTS, engine='openpyxl')
libs = [c for c in df.columns if re.match(r'2025-\d+[ab]$', str(c))]
X = df[libs].apply(pd.to_numeric, errors='coerce').fillna(0).astype(int)
X.index = df.iloc[:, 0].astype(str)
cult = X.T.groupby(lambda s: s[:-1]).sum()
cult = cult.loc[:, cult.sum(0) >= 10]
cond = {'2025-328': 'Ctrl1', '2025-331': 'Ctrl1', '2025-332': 'Ctrl1',
        '2025-338': 'Ctrl2', '2025-341': 'Ctrl2', '2025-342': 'Ctrl2',
        '2025-335': 'Patient', '2025-336': 'Patient', '2025-337': 'Patient'}
meta = pd.DataFrame({'condition': [cond[s] for s in cult.index]}, index=cult.index)
dds = DeseqDataSet(counts=cult, metadata=meta, design='~condition', quiet=True)
dds.vst(use_design=False)
V = pd.DataFrame(dds.layers['vst_counts'], index=cult.index, columns=cult.columns)


def pcs(V, ntop):
    v = V.var(0).sort_values(ascending=False).index[:ntop]
    Z = V[v] - V[v].mean(0)
    U, S, Vt = np.linalg.svd(Z.values, full_matrices=False)
    ev = S ** 2 / (S ** 2).sum()
    return pd.DataFrame(U[:, :3] * S[:3], index=V.index, columns=['PC1', 'PC2', 'PC3']), ev


for nt in [500, 1000, len(V.columns)]:
    _, ev_ = pcs(V, nt)
    print('PCA top', nt, 'genes: % variance PC1-3 =', np.round(ev_[:3] * 100, 1))
sc, ev = pcs(V, 500)
sc['condition'] = meta.condition
sc.to_csv(out('pca_9cultures_vst_top500.csv'))
print(sc.round(1))

# ============================================================== panel b gene counts (check)
r = {k: pd.read_csv(DESEQ[k]) for k in ('PvsC1', 'PvsC2', 'C1vsC2')}
sig = {k: int((d.padj < 0.05).sum()) for k, d in r.items()}
a_, b_ = r['PvsC1'].set_index('Id'), r['PvsC2'].set_index('Id')
both = (a_.padj < 0.05) & (b_.padj.reindex(a_.index) < 0.05)
conc = both & (np.sign(a_.log2FoldChange) == np.sign(b_.log2FoldChange.reindex(a_.index)))
n_conc, n_up, n_dn = int(conc.sum()), int((conc & (a_.log2FoldChange > 0)).sum()), int((conc & (a_.log2FoldChange < 0)).sum())
print('padj<0.05:', sig, '| both, same direction:', n_conc, 'up', n_up, 'down', n_dn)
assert (sig['PvsC1'], sig['PvsC2'], sig['C1vsC2'], n_conc, n_up, n_dn) == (7958, 8052, 6005, 4938, 2345, 2593)
assert f"{100 * ev[0]:.1f}" == '80.2' and f"{100 * ev[1]:.1f}" == '18.6', ev[:2]

# ============================================================== cell 41: panels a-b
apply_figure_style(sizes=(8, 7, 6), font='DejaVu Sans')
mpl.rcParams['svg.fonttype'] = 'none'
COL = {'Ctrl1': '#56B4E9', 'Ctrl2': '#0072B2', 'Patient': '#D55E00'}
LAB = {'Ctrl1': 'Control line 1', 'Ctrl2': 'Control line 2', 'Patient': 'WARBM patient'}


def draw_ab(fig, gsrow):
    g = gsrow.subgridspec(1, 2, width_ratios=[1, 1.45], wspace=0.22)
    ax = fig.add_subplot(g[0])
    for c in ['Ctrl1', 'Ctrl2', 'Patient']:
        s = sc[sc.condition == c]
        ax.scatter(s.PC1, s.PC2, s=36, color=COL[c], edgecolor='k', lw=0.4, zorder=3)
        x0, y0 = s.PC1.mean(), s.PC2.mean()
        if c == 'Patient':
            ax.text(x0, y0 + 4, LAB[c], color=COL[c], ha='center', va='bottom', fontsize=7)
        else:
            ax.text(x0 + 4, y0, LAB[c], color=COL[c], ha='left', va='center', fontsize=7)
    ax.set_xlabel('PC1 (80.2% of variance)'); ax.set_ylabel('PC2 (18.6% of variance)')
    ax.set_xticks([]); ax.set_yticks([]); ax.set_xlim(-28, 42); ax.set_ylim(-22, 23)
    ax.text(0.98, 0.03, 'n = 3 cultures per line', transform=ax.transAxes, ha='right', va='bottom',
            fontsize=6, color='0.35')
    ax.set_title('Patient cells separate\nfrom both control lines', loc='left')
    bx = fig.add_subplot(g[1]); bx.set_xlim(0, 10.2); bx.set_ylim(0, 10); bx.axis('off')

    def box(x, y, w, h, txt, fc='white', ec='0.3'):
        bx.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.1', fc=fc, ec=ec, lw=0.8))
        bx.text(x + w / 2, y + h / 2, txt, ha='center', va='center', fontsize=6)

    def arr(x1, y1, x2, y2):
        bx.annotate('', xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle='-|>', lw=0.8, color='0.3'))

    box(0.1, 7.4, 3.1, 1.7, f"Patient vs\ncontrol line 1\n{sig['PvsC1']:,} genes")
    box(3.55, 7.4, 3.1, 1.7, f"Patient vs\ncontrol line 2\n{sig['PvsC2']:,} genes")
    box(7.0, 7.4, 3.1, 1.7, f"Control line 1 vs\ncontrol line 2\n{sig['C1vsC2']:,} genes")
    arr(1.65, 7.3, 3.0, 5.85); arr(5.1, 7.3, 4.2, 5.85); arr(8.55, 7.3, 8.3, 5.85)
    box(0.6, 3.9, 5.3, 1.8, f'Changed vs both controls,\nsame direction: {n_conc:,} genes\n({n_up:,} up, {n_dn:,} down)',
        fc='#FBE3D6', ec=COL['Patient'])
    box(6.5, 3.9, 3.6, 1.8, 'Controls similar:\npadj ≥ 0.05 and\n|log2FC| < 0.5', fc='#E8F1F8', ec=COL['Ctrl2'])
    arr(3.25, 3.8, 4.6, 2.45); arr(8.3, 3.8, 6.6, 2.45)
    box(2.2, 0.6, 6.6, 1.7, 'Interpreted as patient-specific:\nchanged vs both controls AND controls similar')
    bx.text(0.1, 9.95, 'Genes with padj < 0.05 in each DESeq2 comparison', fontsize=6, va='top', color='0.35')
    bx.set_title('Comparison strategy and\ncontrol-agreement rule', loc='left')
    return ax, bx


fig = plt.figure(figsize=(7.2, 3.3))
ax, bx = draw_ab(fig, fig.add_gridspec(1, 1)[0])
panel_letter(ax, 'a'); panel_letter(bx, 'b')
fig.savefig(out('SuppFig1_ab_PCA_strategy.svg')); fig.savefig(out('SuppFig1_ab_PCA_strategy.png'), dpi=300)
plt.close(fig)

# ============================================================== panel c (A3 cell 56 fig_scatter)
Gu = pd.read_excel(DERIVED / 'trafficking_results.xlsx', sheet_name='all_genes_flags').drop_duplicates('gene').copy()
Gu['patient_specific'] = Gu['patient_specific'].fillna('')
Gu['keep'] = Gu['keep'].astype(bool)
CU, CD = '#b2182b', '#2166ac'


def stack(vals, gap):
    ys = list(vals)
    for i in range(1, len(ys)):
        if ys[i - 1] - ys[i] < gap:
            ys[i] = ys[i - 1] - gap
    return ys


def fig_scatter(Gu, noun, lab_thr=1.0, big_thr=3.0):
    d_ = Gu.dropna(subset=['log2FC_C1vsC2', 'patient_mean_log2FC'])
    o = d_[~d_.keep]; p_ = o[o.patient_specific != '']; k = d_[d_.keep]
    ylo = min(-2.5, np.floor(d_.patient_mean_log2FC.min()) - 0.9); yhi = max(2.5, np.ceil(d_.patient_mean_log2FC.max()) + 1.2)
    xlo = min(-2.5, np.floor(d_.log2FC_C1vsC2.min()) - 0.3); xhi = max(2.5, np.ceil(d_.log2FC_C1vsC2.max()) + 0.3)
    f, ax = plt.subplots(figsize=(5.8, 4.8)); ax.axvspan(-0.5, 0.5, color='0.92', zorder=0)
    ax.scatter(o.log2FC_C1vsC2, o.patient_mean_log2FC, s=8, c='0.75', lw=0, label=f'other {noun} genes', zorder=1)
    ax.scatter(p_.log2FC_C1vsC2, p_.patient_mean_log2FC, s=10, facecolors='none', edgecolors='0.45', lw=0.5,
               label='patient-specific, but controls differ', zorder=2)
    ax.scatter(k.log2FC_C1vsC2, k.patient_mean_log2FC, s=16, c=np.where(k.patient_mean_log2FC > 0, CU, CD), lw=0.3,
               edgecolors='k', label='kept: controls similar, patient changed (red up, blue down)', zorder=3)
    ax.axhline(0, color='0.5', lw=0.5); ax.axvline(0, color='0.5', lw=0.5)
    gapy = (yhi - ylo) / 34
    lb = k[k.patient_mean_log2FC.abs() > lab_thr].sort_values('patient_mean_log2FC', ascending=False)
    for y_, (_, r_) in zip(stack(lb.patient_mean_log2FC, gapy), lb.iterrows()):
        ax.annotate(r_.gene, (r_.log2FC_C1vsC2, r_.patient_mean_log2FC), xytext=(xhi * 0.36, y_), fontsize=6,
                    style='italic', ha='left', va='center',
                    arrowprops=dict(arrowstyle='-', lw=0.4, color='0.4', shrinkA=0, shrinkB=2))
    nr = p_[(p_.patient_mean_log2FC.abs() > big_thr) & (p_.log2FC_C1vsC2.abs() < 1)].sort_values('patient_mean_log2FC', ascending=False)
    for y_, (_, r_) in zip(stack(nr.patient_mean_log2FC, gapy), nr.iterrows()):
        ax.annotate(r_.gene, (r_.log2FC_C1vsC2, r_.patient_mean_log2FC), xytext=(xlo * 0.36, y_), fontsize=6,
                    style='italic', ha='right', va='center', color='0.3',
                    arrowprops=dict(arrowstyle='-', lw=0.4, color='0.55', shrinkA=0, shrinkB=2))
    ax.set_xlim(xlo, xhi); ax.set_ylim(ylo, yhi)
    ax.set_xlabel('control difference, log2FC Ctrl1 vs Ctrl2'); ax.set_ylabel('patient change, mean log2FC vs both controls')
    ax.set_title(f'{len(k)} of {(d_.patient_specific != "").sum()} patient-specific {noun} genes have similar controls', loc='left')
    ax.text(0, ylo + 0.1, 'controls similar\n|log2FC| < 0.5, padj ≥ 0.05', ha='center', va='bottom', fontsize=6, color='0.35')
    if len(nr):
        ax.text(xhi - 0.1, ylo + 0.1, f'grey labels: patient change > {2 ** big_thr:.0f}-fold,\ncontrol difference < 2-fold but excluded',
                fontsize=6, color='0.35', va='bottom', ha='right')
    ax.legend(loc='upper left', frameon=False, fontsize=6)
    print(f'panel c: {len(k)} kept of {(d_.patient_specific != "").sum()} patient-specific {noun} genes; labelled:',
          list(lb.gene))
    return f


fc_ = fig_scatter(Gu, 'trafficking', lab_thr=0.7, big_thr=3)
c_png = out('SuppFig1c_trafficking_control_vs_patient_scatter.png')
fc_.savefig(c_png, dpi=300, bbox_inches='tight')
fc_.savefig(out('SuppFig1c_trafficking_control_vs_patient_scatter.svg'), bbox_inches='tight')
plt.close(fc_)

# ============================================================== cell 41: composite a, b + c
img = mpimg.imread(c_png)
F = plt.figure(figsize=(7.2, 9.8))
G = F.add_gridspec(2, 1, height_ratios=[3.3, 6.3], hspace=0.12)
a2, b2 = draw_ab(F, G[0]); panel_letter(a2, 'a'); panel_letter(b2, 'b')
cx = F.add_subplot(G[1]); cx.imshow(img); cx.axis('off')
F.text(0.02, cx.get_position().y1 + 0.005, 'c', fontweight='bold', fontsize=10, va='bottom')
F.savefig(out('SuppFig1_composite.png'), dpi=300)
plt.close(F)
