"""Figure 2e (final) - Hedgehog pathway readout vs cilium machinery in patient fibroblasts.

Produces the final Fig. 2e heatmap (published as Main/fig2e_hedgehog_readout.ai):
  8 Hedgehog readout genes (PTCH1, PTCH2, HHIP, GLI1, GLI2, FOXF1, SMO, GLI3) and
  7 cilium-machinery reference genes (ARL13B, IFT88, KIF3A, INPP5E, CEP164, TTBK2, BBS1):
  z-scores of log2 normalised counts per culture, a 'status' column
  (padj<0.05 vs both controls with concordant sign; controls agree = C1vsC2 padj>=0.05
  and |log2FC|<0.5) and the patient mean log2FC vs both controls. '*' = baseMean < 100.

Inputs : data/rnaseq/deseq2_*.csv (3 comparisons), raw HTSeq count matrix (lane-summed).
Outputs: results/figures/fig2e_hedgehog_readout.{svg,png}
         results/figures/fig2e_hedgehog_readout_status.csv (status / mean log2FC / baseMean)
Source : scripts/recovered/B2_Fig2e_hedgehog_cilium_readout.py, session 07c51fcf,
         cells 87 (DESeq2 tables, gene-level collapse), 94 (normalisation), 95 (figure; TARGET).
Deviations from the verbatim code:
  - the output was called fig3e_hedgehog_readout.svg at the time (figure numbering changed);
    renamed fig2e_hedgehog_readout.*;
  - manuscript .docx reading (cells 83, 92) and the exploratory gene-value table (cell 87)
    were dropped; only the objects used by cell 95 (G, norm, idmap, order) are rebuilt.
  - Normalisation is the cell-94 one (genes with >=10 reads, geometric reference over
    non-zero values), NOT _common.log2_normalized_counts(); kept identical to the original.
"""
import sys
import re
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import DESEQ, RAW_COUNTS, out

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Patch

# ------------------------------------------------------------------ DESeq2 tables (cell 87)
r = {k: pd.read_csv(DESEQ[k]) for k in ('PvsC1', 'PvsC2', 'C1vsC2')}


def bg(d):
    d = d.dropna(subset=['gene_name'])
    return d.loc[d.groupby('gene_name')['baseMean'].idxmax()].set_index('gene_name')


G = {k: bg(d) for k, d in r.items()}

# ------------------------------------------------------------------ normalised counts (cell 94)
xl = pd.ExcelFile(RAW_COUNTS)
raw = xl.parse(xl.sheet_names[0])
samples = [c for c in raw.columns if re.match(r'2025-\d+[ab]$', str(c))]
cnt = raw.set_index('Id')[samples]
bio = sorted(set(s[:-1] for s in samples))
cnt = pd.DataFrame({b: cnt[b + 'a'] + cnt[b + 'b'] for b in bio})
cnt = cnt[cnt.sum(1) >= 10]
lg = np.log(cnt.replace(0, np.nan))
ref = lg.mean(1).dropna()
sf = np.exp(lg.loc[ref.index].sub(ref, axis=0).median())
norm = cnt / sf
order = ['2025-328', '2025-331', '2025-332', '2025-338', '2025-341', '2025-342',
         '2025-335', '2025-336', '2025-337']
idmap = (r['PvsC1'].dropna(subset=['gene_name']).sort_values('baseMean', ascending=False)
         .drop_duplicates('gene_name').set_index('gene_name')['Id'])

# ------------------------------------------------------------------ figure (cell 95)
mpl.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7, 'axes.titlesize': 8,
                     'axes.labelsize': 7, 'xtick.labelsize': 6, 'ytick.labelsize': 6,
                     'svg.fonttype': 'none', 'axes.spines.top': False, 'axes.spines.right': False})
CU, CD = '#b2182b', '#2166ac'
groups = [('Hedgehog pathway readout', ['PTCH1', 'PTCH2', 'HHIP', 'GLI1', 'GLI2', 'FOXF1', 'SMO', 'GLI3']),
          ('Cilium machinery (reference)', ['ARL13B', 'IFT88', 'KIF3A', 'INPP5E', 'CEP164', 'TTBK2', 'BBS1'])]
gl = [g for _, v in groups for g in v]
Lg = np.log2(norm.loc[idmap[gl].values, order] + 1)
Lg.index = gl
Zg = Lg.sub(Lg.mean(1), axis=0).div(Lg.std(1), axis=0)


def stat(g):
    a, b, c = G['PvsC1'].loc[g], G['PvsC2'].loc[g], G['C1vsC2'].loc[g]
    ps = (a.padj < 0.05) & (b.padj < 0.05) & (np.sign(a.log2FoldChange) == np.sign(b.log2FoldChange))
    cs = ((c.padj >= 0.05) or np.isnan(c.padj)) & (abs(c.log2FoldChange) < 0.5)
    return (('kept' if ps and cs else 'ctrl_differ' if ps else 'ns'),
            (a.log2FoldChange + b.log2FoldChange) / 2, a.baseMean)


S_ = pd.DataFrame([stat(g) for g in gl], index=gl, columns=['status', 'mfc', 'bm'])
n = len(gl)
f = plt.figure(figsize=(4.6, 0.19 * n + 1.3))
gs_ = f.add_gridspec(1, 3, width_ratios=[9, 0.6, 2.6], wspace=0.05)
aH = f.add_subplot(gs_[0]); aS = f.add_subplot(gs_[1], sharey=aH); aB = f.add_subplot(gs_[2], sharey=aH)
im = aH.imshow(Zg.values, aspect='auto', cmap='RdBu_r', norm=TwoSlopeNorm(0, -2, 2),
               extent=(-0.5, 8.5, n - 0.5, -0.5))
aH.set_yticks(range(n))
aH.set_yticklabels([g + ('*' if bm < 100 else '') for g, bm in zip(gl, S_.bm)], fontstyle='italic')
aH.set_xticks(range(9)); aH.set_xticklabels([s[-3:] for s in order], rotation=90)
for xb in (2.5, 5.5):
    aH.axvline(xb, color='k', lw=0.8)
for i, g in enumerate(['Ctrl1', 'Ctrl2', 'Patient']):
    aH.text(1 + 3 * i, -0.8, g, ha='center', va='bottom', fontsize=7)
ng = len(groups[0][1])
for a in (aH, aS, aB):
    a.axhline(ng - 0.5, color='k' if a is aH else '0.5', lw=1.2 if a is aH else 0.6)
sc = {'kept': '#333333', 'ctrl_differ': '#bdbdbd', 'ns': 'white'}
for i, s_ in enumerate(S_.status):
    aS.add_patch(mpl.patches.Rectangle((0, i - 0.5), 1, 1, fc=sc[s_], ec='0.6', lw=0.3,
                                       hatch='////' if s_ == 'ctrl_differ' else None))
aS.set_xlim(0, 1); aS.set_xticks([0.5]); aS.set_xticklabels(['status'], rotation=90)
aS.tick_params(axis='y', left=False, labelleft=False)
for sp in aS.spines.values():
    sp.set_visible(False)
v = S_.mfc.values
aB.barh(range(n), v, color=np.where(S_.status == 'ns', '0.75', np.where(v > 0, CU, CD)), height=0.7)
aB.axvline(0, color='0.4', lw=0.5)
aB.set_xlim(-9.5, 2.5); aB.tick_params(axis='y', left=False, labelleft=False)
aB.set_xlabel('patient mean log2FC\nvs both controls')
aB.text(2.7, (ng - 1) / 2, 'Hedgehog\nreadout', fontsize=6, va='center', color='0.3')
aB.text(2.7, ng + (n - ng - 1) / 2, 'cilium\nmachinery', fontsize=6, va='center', color='0.3')
aH.set_title('Hedgehog targets fall in patient fibroblasts;\ncilium machinery genes are unchanged',
             loc='left', pad=14)
f.legend(handles=[Patch(fc='#333333', ec='0.6', label='padj<0.05 vs both controls, controls agree'),
                  Patch(fc='#bdbdbd', ec='0.6', hatch='////', label='padj<0.05 vs both controls, Ctrl1 ≠ Ctrl2'),
                  Patch(fc='white', ec='0.6', label='not significant vs both controls')],
         loc='upper left', bbox_to_anchor=(0.02, 0.0), frameon=False, fontsize=5.8)
cax = f.add_axes([0.62, -0.06, 0.28, 0.012])
cb = f.colorbar(im, cax=cax, orientation='horizontal')
cb.set_label('z-score (log2 normalised counts)', fontsize=6); cb.set_ticks([-2, 0, 2])
f.text(0.62, -0.16, '* baseMean < 100', fontsize=5.5, color='0.35')
f.savefig(out('fig2e_hedgehog_readout.png'), dpi=300, bbox_inches='tight')
f.savefig(out('fig2e_hedgehog_readout.svg'), bbox_inches='tight')
S_.to_csv(out('fig2e_hedgehog_readout_status.csv'))
print(S_.round(2).to_string())
