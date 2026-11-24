"""Additional file 10 - Supplementary Figure 4c: CDH2 (N-cadherin) mRNA per culture.

Per-culture log2 normalised counts of CDH2 (3 cultures per line; bar = median), with brackets
giving the DESeq2 log2FC and BH-adjusted p value of the three comparisons
(Ctrl1 vs Ctrl2 +0.60, padj 4e-9; Patient vs Ctrl2 -0.30, padj 0.005;
Patient vs Ctrl1 -0.89, padj 4e-21). At the time this was panel c of 'Supplementary Figure 2'.

Inputs : raw HTSeq count matrix (data/rnaseq; DESeq2 median-of-ratios normalisation of the
         lane-summed counts = _common.log2_normalized_counts(), identical to cells 121 + 153),
         DESeq2 tables (data/rnaseq) for the bracket values.
Outputs: results/figures/FigS4c_CDH2_per_culture.{svg,png}
Source : scripts/recovered/B4_B5_SuppFig1_PCA_design_scatter_CDH2.py, session 8039902e,
         cells 121 (normalisation, groups), 122 (colours), 153 (LN), 157 (add_ax / letter),
         180 (bracket), 181 (TARGET: SuppFig2_complete.svg, latest version of cell 180).
Deviations from the verbatim code:
  - in cell 181 the panel sat to the right of a raster of the immunofluorescence panels a-b
    (image8.png of the manuscript draft Truchon-Noel-Dufour-et-al_261104.docx, not part of
    this repository). Only panel c is drawn here: the figure is the right-hand part of the
    original 7.0 x 4.0 in canvas (width 7.0 - w8 with w8 = 3.85 in x 579/633, the raster's
    aspect ratio), so the axes keep their original size (2.23 x 2.75 in) and position;
  - the bracket texts were typed by hand in cell 181; here the values are recomputed from
    the DESeq2 tables and checked against the typed text (assert);
  - the Supplementary Figure 1 re-render and the .docx editing of cell 181 are dropped
    (Fig. S1 d-g: figS1_panels_d-g.py).
The published panel (Additional file 10 .ai) was edited afterwards in Illustrator: group labels
CTR1 / CTR2, shorter bracket labels ('+0.60, padj 4.10-9', '-0.30, padj 0.005',
'-0.89, padj 4.10-21'), title removed, y axis ticks 11.25-13.00.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import DESEQ, apply_figure_style, log2_normalized_counts, out

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt

# ------------------------------------------------------------------ data
cul = ['2025-328', '2025-331', '2025-332', '2025-338', '2025-341', '2025-342', '2025-335', '2025-336', '2025-337']
grp = {'Ctrl1': cul[:3], 'Ctrl2': cul[3:6], 'Patient': cul[6:]}
col = {'Ctrl1': '#56B4E9', 'Ctrl2': '#0072B2', 'Patient': '#D55E00'}
LN = log2_normalized_counts()


def tab(df):
    return (df.dropna(subset=['gene_name']).sort_values('baseMean', ascending=False)
            .drop_duplicates('gene_name').set_index('gene_name'))


T1, T2, TC = (tab(pd.read_csv(DESEQ[k])) for k in ('PvsC1', 'PvsC2', 'C1vsC2'))
st = {k: (T.loc['CDH2', 'log2FoldChange'], T.loc['CDH2', 'padj']) for k, T in
      [('PvsC1', T1), ('PvsC2', T2), ('C1vsC2', TC)]}
print('CDH2 log2 normalised counts:', LN.loc['CDH2', cul].round(2).to_dict())
print('CDH2 DESeq2:', {k: (round(l, 3), f'{p:.2g}') for k, (l, p) in st.items()})
fmt = lambda k: (f"{st[k][0]:+.2f}".replace('-', '−'), f"{st[k][1]:.0e}" if st[k][1] < 1e-3 else f"{st[k][1]:.3f}")
assert fmt('C1vsC2') == ('+0.60', '4e-09') and fmt('PvsC2') == ('−0.30', '0.005') and fmt('PvsC1') == ('−0.89', '4e-21'), \
    [fmt(k) for k in st]

# ------------------------------------------------------------------ figure (cells 157, 180, 181)
apply_figure_style(sizes=(8, 7, 6), font='DejaVu Sans')
mpl.rcParams['svg.fonttype'] = 'none'
w8 = 3.85 * 579 / 633          # width of the pasted a-b raster in the original canvas


def add_ax(fig, x, y, w, h):  # inches from bottom-left
    W, H = fig.get_size_inches(); return fig.add_axes([x / W, y / H, w / W, h / H])


def letter(fig, ch, x, y):
    W, H = fig.get_size_inches(); fig.text(x / W, y / H, ch, fontsize=10, fontweight='bold', va='top', ha='left')


def bracket(ax, x1, x2, y, txt):
    ax.plot([x1, x1, x2, x2], [y - 0.04, y, y, y - 0.04], color='k', lw=0.7)
    ax.text((x1 + x2) / 2, y + 0.02, txt, ha='center', va='bottom', fontsize=6)


fig = plt.figure(figsize=(7.0 - w8, 4.0))
axc = add_ax(fig, 1.05, 0.55, 7.0 - w8 - 1.25, 2.75)
rng = np.random.default_rng(5)
for k, (gname, cs) in enumerate(grp.items()):
    v = LN.loc['CDH2', cs].values
    axc.scatter(k + rng.uniform(-0.08, 0.08, 3), v, s=24, color=col[gname], edgecolor='k', lw=0.5, zorder=3)
    axc.hlines(np.median(v), k - 0.18, k + 0.18, color='k', lw=1.0, zorder=4)
axc.set_xticks(range(3)); axc.set_xticklabels(['Ctrl1', 'Ctrl2', 'Patient']); axc.set_xlim(-0.5, 2.5)
axc.set_ylabel('CDH2, log₂ normalized counts'); axc.set_ylim(11.1, 13.05)
bracket(axc, 0, 1, 12.55, 'Ctrl1 vs Ctrl2: +0.60\npadj 4×10⁻⁹')
bracket(axc, 1, 2, 12.12, 'Patient vs Ctrl2: −0.30\npadj 0.005')
bracket(axc, 0, 2, 12.85, 'Patient vs Ctrl1: −0.89, padj 4×10⁻²¹')
axc.set_title('CDH2 (N-cadherin) mRNA is not increased\nin patient fibroblasts; control lines differ', loc='left', pad=8)
letter(fig, 'c', 0.35, 3.95)
fig.savefig(out('FigS4c_CDH2_per_culture.svg')); fig.savefig(out('FigS4c_CDH2_per_culture.png'), dpi=300)
plt.close(fig)
