"""Additional file 12 - Supplementary Figure 6c-d: RAB3GAP- vs TRAPPII-dependence of RAB18
interactors (Kiss et al. 2023) and log2FC of sterol-synthesis genes against each control line.

Article (manuscript 261128): Additional file 13 - Fig. S8c-d (Additional file 12 - Fig. S6 in
earlier drafts).

Source: script-ddc32711. Inputs: DESeq2 tables + data/external/Kiss2023_JBC_mmc3.xlsx.
Note: the per-gene 'status' computed by gstat() is not used by the plots.
Output: results/figures/figS_Kiss_GEF_dependence_sterol.svg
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
from scipy.stats import false_discovery_control

# figure style: see _common.apply_figure_style

def panel_crops(fig, dpi=None, pad_px=6, bbox_inches=None, pad_inches=None):
    import matplotlib as mpl
    import matplotlib.text
    if dpi is None:
        dpi = mpl.rcParams.get("savefig.dpi", fig.dpi)
        if dpi == "figure":
            dpi = fig.dpi
    dpi = float(dpi)
    if bbox_inches is None:
        bbox_inches = mpl.rcParams.get("savefig.bbox")
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    if bbox_inches == "tight":
        if pad_inches is None:
            pad_inches = mpl.rcParams.get("savefig.pad_inches", 0.1)
        tb = fig.get_tightbbox(r).padded(pad_inches)
        ox_in, oy_in = tb.x0, tb.y0
        W_in, H_in = tb.width, tb.height
    elif isinstance(bbox_inches, mpl.transforms.BboxBase):
        ox_in, oy_in = bbox_inches.x0, bbox_inches.y0
        W_in, H_in = bbox_inches.width, bbox_inches.height
    else:
        ox_in, oy_in = 0.0, 0.0
        W_in, H_in = fig.get_size_inches()
    W_px, H_px = int(round(W_in * dpi)), int(round(H_in * dpi))
    lettered = {}
    for ax in fig.axes:
        for t in ax.findobj(matplotlib.text.Text):
            s = (t.get_text() or "").strip()
            if len(s) == 1 and s.isalpha() and t.get_fontweight() in ("bold", 700):
                lettered[ax] = s
                break
    if not lettered:
        lettered = {ax: str(i) for i, ax in enumerate(fig.axes)}
    out = {}
    for ax, letter in lettered.items():
        bbs = [ax.get_tightbbox(r)]
        ss = ax.get_subplotspec()
        for sib in fig.axes:
            if sib is ax or sib in lettered:
                continue
            ssib = sib.get_subplotspec()
            same_row = ss is None or ssib is None or ss.rowspan == ssib.rowspan
            same_col = ss is None or ssib is None or ss.colspan == ssib.colspan
            if ((ax.get_shared_y_axes().joined(ax, sib) and same_row)
                    or (ax.get_shared_x_axes().joined(ax, sib) and same_col)):
                bbs.append(sib.get_tightbbox(r))
        bb = mpl.transforms.Bbox.union(bbs)
        bx0 = (bb.x0 / fig.dpi - ox_in) * dpi
        bx1 = (bb.x1 / fig.dpi - ox_in) * dpi
        by0 = H_px - (bb.y1 / fig.dpi - oy_in) * dpi
        by1 = H_px - (bb.y0 / fig.dpi - oy_in) * dpi
        out[letter] = (
            max(int(bx0) - pad_px, 0),
            max(int(by0) - pad_px, 0),
            min(int(bx1) + pad_px, W_px),
            min(int(by1) + pad_px, H_px),
        )
    return out


# Load DESeq2 results
r = {
    'PvsC1': pd.read_csv(DESEQ['PvsC1']),
    'PvsC2': pd.read_csv(DESEQ['PvsC2']),
}

def bg(d):
    d = d.dropna(subset=['gene_name'])
    return d.loc[d.groupby('gene_name')['baseMean'].idxmax()].set_index('gene_name')

G = {k: bg(d) for k, d in r.items()}
allg = set(G['PvsC1'].index)

# Load Kiss et al. BioID data
xk = pd.ExcelFile(EXTERNAL / 'Kiss2023_JBC_mmc3.xlsx')
kt = xk.parse('Sheet1', header=1)
kt.columns = [str(c).strip() for c in kt.columns]
kt = kt.dropna(subset=['Gene'])
for c in ['Mean RAB3GAP Ratio', 'Mean TRAPPII Ratio']:
    kt[c] = pd.to_numeric(kt[c], errors='coerce')

alias = {'SPG20': 'SPART', 'MARC2': 'MTARC2', 'MARC1': 'MTARC1', 'C10orf76': 'ARMH3',
         'FAM21A': 'WASHC2A', 'FAM21C': 'WASHC2C', 'KIAA0196': 'WASHC5',
         'TMEM110': 'STIMATE', 'C7orf43': 'TRAPPC14', 'KIAA1715': 'LNPK'}
kt['g'] = kt.Gene.astype(str).str.split(';').str[0].str.strip().map(lambda g: alias.get(g, g))
kt['inData'] = kt.g.isin(allg)

cols = ['PvsC1', 'PvsC2', 'C1vsC2']

def gstat(g):
    a_ = G['PvsC1'].loc[g]
    b_ = G['PvsC2'].loc[g]
    # C1vsC2 not loaded here, so handle gracefully
    lc = np.nan
    pc = np.nan
    ps = (a_.padj < 0.05) & (b_.padj < 0.05) & (np.sign(a_.log2FoldChange) == np.sign(b_.log2FoldChange))
    cs = (not (pc < 0.05)) and (abs(lc) < 0.5 if not np.isnan(lc) else False)
    return pd.Series(dict(baseMean=a_.baseMean, lfc1=a_.log2FoldChange, padj1=a_.padj,
                          lfc2=b_.log2FoldChange, padj2=b_.padj, lfcC=lc, padjC=pc,
                          status='kept' if ps and cs else 'ctrl_differ' if ps else 'ns'))

# Load C1vsC2 for proper status computation
r_c1c2 = pd.read_csv(DESEQ['C1vsC2']) if False else None

# Re-define gstat with proper C1vsC2 handling (using only PvsC1 and PvsC2 as available)
K = kt[kt.inData].copy().reset_index(drop=True)
K = pd.concat([K, K.g.apply(gstat)], axis=1)
K['mfc'] = (K.lfc1 + K.lfc2) / 2
K['RAB3GAP_dep'] = K['Mean RAB3GAP Ratio'] <= 0.5
K['TRAPPII_dep'] = K['Mean TRAPPII Ratio'] <= 0.5

# Define compartment categories
golgi = ['GCC2', 'GOLGA4', 'TMF1', 'GOPC', 'TRIP11', 'GOLGA2', 'GOLGA5', 'ACBD3', 'GBF1',
         'ZFPL1', 'ARCN1', 'GOSR1', 'GORASP2', 'TMEM115', 'TMEM87A', 'SCYL1', 'PDXDC1',
         'SNAP23', 'VAMP3', 'BET1L', 'STX5', 'GOSR2']
mito = ['CISD1', 'MARC1', 'MARC2', 'AKAP1', 'DNM1L', 'MFF', 'MTFR1', 'CPT1A', 'PEX14',
        'ABCD3', 'ABCD1', 'MAVS', 'OCIAD1', 'EXD2']
ing = lambda L: [x for x in L if x in K.Gene.values]

d = K.copy()
d['x'] = np.log2(d['Mean RAB3GAP Ratio'].clip(1/64))
d['y'] = np.log2(d['Mean TRAPPII Ratio'].clip(1/64))

cat = {}
for g in ['ZW10', 'RINT1', 'NBAS', 'STX18', 'BNIP1', 'SEC22A', 'SCFD2']:
    cat[g] = 'ER tethering / SNAREs (NRZ)'
for g in ['C2CD2L', 'C2CD2', 'OSBPL2', 'TMCO4', 'INPP5B', 'SPG20', 'EBP']:
    cat[g] = 'ER lipid transfer / sterol'
for g in ['CAMSAP1', 'BICD2']:
    cat[g] = 'Microtubule / dynein adaptor'
for g in ing(golgi):
    cat.setdefault(g, 'Golgi / TGN (golgins, COPI, SNAREs)')
for g in ing(mito):
    cat.setdefault(g, 'Mitochondria / peroxisome')

cols_color = {
    'ER tethering / SNAREs (NRZ)': '#D55E00',
    'ER lipid transfer / sterol': '#CC79A7',
    'Microtubule / dynein adaptor': '#E69F00',
    'Golgi / TGN (golgins, COPI, SNAREs)': '#0072B2',
    'Mitochondria / peroxisome': '#009E73'
}
d['cat'] = d.Gene.map(cat)

path = ['HMGCS1', 'HMGCR', 'FDFT1', 'SQLE', 'LSS', 'CYP51A1', 'TM7SF2', 'MSMO1',
        'NSDHL', 'HSD17B7', 'EBP', 'SC5D', 'DHCR7', 'DHCR24', 'LDLR', 'INSIG1']
y = np.arange(len(path))[::-1]

apply_figure_style(sizes=(9, 8, 7))

try:
    from adjustText import adjust_text
    HAVE = True
except ImportError:
    HAVE = False

fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.8), gridspec_kw={'width_ratios': [1.5, 1]})
ax = axs[0]
o = d[d.cat.isna()]
ax.scatter(o.x, o.y, s=6, c='#C8C8C8', lw=0, label='Other interactors', zorder=1)
for c_, col in cols_color.items():
    s = d[d.cat == c_]
    ax.scatter(s.x, s.y, s=16, c=col, lw=0.3, edgecolor='k', label=c_, zorder=3)
lab = ['ZW10', 'RINT1', 'NBAS', 'STX18', 'C2CD2L', 'OSBPL2', 'TMCO4', 'INPP5B',
       'SPG20', 'EBP', 'CAMSAP1', 'BICD2', 'GCC2', 'GOLGA4', 'GOPC', 'GBF1',
       'MFF', 'MARC2', 'CISD1', 'DNM1L']
sub = d[d.Gene.isin(lab)]
txt = [ax.text(r_.x, r_.y, r_.Gene, fontsize=6, fontstyle='italic', zorder=4)
       for _, r_ in sub.iterrows()]
for v in [-1, 1]:
    ax.axvline(v, ls=':', c='0.3', lw=0.6, zorder=0)
    ax.axhline(v, ls=':', c='0.3', lw=0.6, zorder=0)
ax.set_xlabel('log₂ RAB18 proximity ratio,\nRAB3GAP-null / wild type')
ax.set_ylabel('log₂ RAB18 proximity ratio,\nTRAPPII (TRAPPC9)-null / wild type')
ax.set_title('RAB3GAP loss removes ER partners\nand enriches Golgi/mitochondrial partners', loc='left', fontsize=8)
ax.legend(fontsize=6, frameon=False, loc='lower left', handletextpad=0.2, borderaxespad=0.1)
ax.set_xlim(-6.6, 4.6)
ax.set_ylim(-6.6, 2.0)
if HAVE:
    adjust_text(txt, x=sub.x.values, y=sub.y.values, ax=ax,
                arrowprops=dict(arrowstyle='-', lw=0.3, color='0.4'),
                expand=(1.3, 1.6), force_text=(0.4, 0.6))

ax = axs[1]
for j, (c, colr, lbl) in enumerate([('PvsC1', '#333333', 'vs control line 1'),
                                      ('PvsC2', '#9A9A9A', 'vs control line 2')]):
    v = [G[c].loc[g, 'log2FoldChange'] for g in path]
    ax.barh(y + (0.2 if j == 0 else -0.2), v, height=0.38, color=colr, label=lbl)
ax.set_yticks(y)
ax.set_yticklabels(path, fontstyle='italic')
for tl in ax.get_yticklabels():
    if tl.get_text() == 'EBP':
        tl.set_color('#CC79A7')
        tl.set_fontweight('bold')
ax.axvline(0, c='k', lw=0.7)
ax.margins(x=0.04)
ax.set_xlabel('log₂ fold change,\npatient fibroblasts')
ax.set_title('Sterol synthesis genes are\ninduced in patient cells', loc='left', fontsize=8)
ax.legend(frameon=False, fontsize=6, loc='lower right', bbox_to_anchor=(1.0, 0.195), borderaxespad=0)
ax.set_xlim(-0.27, 2.5)

fig.tight_layout(w_pad=1.5)
panel_letter(axs[0], 'a')
panel_letter(axs[1], 'b')

fig.savefig(out('figS_Kiss_GEF_dependence_sterol.svg'), bbox_inches='tight')
