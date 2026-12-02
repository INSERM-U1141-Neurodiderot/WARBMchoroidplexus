"""Additional file 9 - Supplementary Figure 3: primary-cilium genes in patient fibroblasts.

Article (manuscript 261128): Additional file 11 - Fig. S6 (Additional file 9 - Fig. S3 in
earlier drafts).

Source: script-c214a7e8. Self-contained: DESeq2 tables + raw count matrix.
Computes 12 curated cilium modules (Table S3), per-sample module scores, the
control-stable GSEA (20,000 random gene sets) and the gene heatmap.
Output: results/figures/fig_primary_cilia_heatmap.svg
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (DESEQ, RAW_COUNTS, NORM_COUNTS, DE_SYMBOL, DERIVED, EXTERNAL, PANELS,
                     apply_figure_style, panel_letter, font_file, out)

import pandas as pd
import numpy as np
import re
import os
from scipy.stats import false_discovery_control
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Patch

# Global state
mpl.rcParams.update({'font.size':7,'axes.titlesize':8,'axes.labelsize':7,'xtick.labelsize':6,'ytick.labelsize':6,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})

# Load DESeq2 results
r = {k: pd.read_csv(v) for k, v in {
    'PvsC1': DESEQ['PvsC1'],
    'PvsC2': DESEQ['PvsC2'],
    'C1vsC2': DESEQ['C1vsC2']
}.items()}

def bygene(d):
    d = d.dropna(subset=['gene_name'])
    return d.loc[d.groupby('gene_name')['baseMean'].idxmax()].set_index('gene_name')

G = {k: bygene(d) for k, d in r.items()}
allg = set(G['PvsC1'].index)

# Load count matrix and normalize
xl = pd.ExcelFile(RAW_COUNTS)
raw = xl.parse(xl.sheet_names[0])
samples = [c for c in raw.columns if re.match(r'2025-\d+[ab]$', str(c))]
cnt = raw.set_index('Id')[samples]
bio = sorted(set(s[:-1] for s in samples))
cnt = pd.DataFrame({b: cnt[b+'a']+cnt[b+'b'] for b in bio})
cnt = cnt[cnt.sum(1) >= 10]
lg = np.log(cnt.replace(0, np.nan))
ref = lg.mean(1).dropna()
sf = np.exp(lg.loc[ref.index].sub(ref, axis=0).median())
norm = cnt / sf

order = ['2025-328','2025-331','2025-332','2025-338','2025-341','2025-342','2025-335','2025-336','2025-337']
grp = {'2025-328':'Controle1','2025-331':'Controle1','2025-332':'Controle1',
       '2025-335':'Patient','2025-336':'Patient','2025-337':'Patient',
       '2025-338':'Controle2','2025-341':'Controle2','2025-342':'Controle2'}

idmap = r['PvsC1'].dropna(subset=['gene_name']).sort_values('baseMean', ascending=False).drop_duplicates('gene_name').set_index('gene_name')['Id']
L = np.log2(norm.loc[norm.index.intersection(idmap.values), order] + 1)
L.index = pd.Index(idmap.reset_index().set_index('Id').loc[L.index, 'gene_name'])
Z = L.sub(L.mean(1), axis=0).div(L.std(1) + 1e-9, axis=0)

# RNG
rng = np.random.default_rng(1)

def es_from_pos(pos, w, N):
    n = pos.shape[1]
    cw = np.cumsum(w, 1); W = cw[:, -1:]
    j = np.arange(1, n+1)
    miss = (pos - j + 1) / (N - n)
    after = cw / W - miss
    before = (cw - w) / W - miss
    mx = after.max(1); mn = before.min(1)
    return np.where(np.abs(mx) >= np.abs(mn), mx, mn)

def gsea(rk, sets, B=20000):
    rk = rk.sort_values(ascending=False); N = len(rk); a = np.abs(rk.values)
    gidx = pd.Series(np.arange(N), index=rk.index); out = []; cache = {}
    for k, v in sets.items():
        v = [g for g in v if g in gidx.index]; n = len(v)
        if n < 4: continue
        pos = np.sort(gidx[v].values)[None, :]; es = es_from_pos(pos, a[pos], N)[0]
        if n not in cache:
            P = rng.integers(0, N, (int(B*1.1), n)); P.sort(1)
            P = P[(np.diff(P, 1) > 0).all(1)][:B]; cache[n] = es_from_pos(P, a[P], N)
        nu = cache[n]
        if es >= 0: p = (np.sum(nu >= es)+1)/(np.sum(nu >= 0)+1); nes = es/nu[nu >= 0].mean()
        else: p = (np.sum(nu <= es)+1)/(np.sum(nu < 0)+1); nes = -es/nu[nu < 0].mean()
        out.append(dict(Term=k, size=n, NES=nes, pval=p))
    o = pd.DataFrame(out); o['FDR'] = false_discovery_control(o.pval.values); return o

rank = lambda d: d.dropna(subset=['stat'])['stat']

# Control-stable universe
m = G['PvsC1'][['stat']].join(G['PvsC2'][['stat']], lsuffix='1', rsuffix='2').join(G['C1vsC2'][['log2FoldChange','padj']])
U = m[((m.padj >= 0.05)|m.padj.isna()) & (m.log2FoldChange.abs() < 0.5) & m.stat1.notna() & m.stat2.notna()]

# Cilia gene sets
CI_raw = {
'Ciliogenesis initiation (distal appendages, CP110 removal)':['CEP164','CEP83','SCLT1','FBF1','CEP89','ANKRD26','TTBK2','KIF24','CCP110','CEP97','MPHOSPH9','OFD1','PCM1','CEP290','TALPID3','KIAA0586','C2CD3','CEP120','CENATAC'],
'Ciliary vesicle & membrane trafficking (Rab cascade)':['RAB3IP','RAB8A','RAB8B','RAB11A','RAB11FIP3','RAB10','RAB23','RAB34','RAB17','EHD1','EHD3','MICAL1','EXOC4','EXOC5','ARL3','ARL13B','ARL6','RP2','UNC119B','PDE6D','INPP5E','TULP3','CEP19','RABL2A','RABL2B'],
'Transition zone (MKS / NPHP)':['TMEM67','TMEM216','TMEM231','TMEM17','TMEM107','TMEM237','MKS1','B9D1','B9D2','CC2D2A','TCTN1','TCTN2','TCTN3','AHI1','RPGRIP1L','NPHP1','NPHP4','INVS','NPHP3','CEP290','IQCB1','NEK8','ANKS6'],
'IFT-B (anterograde)':['IFT88','IFT81','IFT74','IFT70','TTC30A','TTC30B','IFT57','IFT52','IFT46','IFT27','IFT22','IFT20','IFT80','IFT172','TRAF3IP1','CLUAP1','TTC26','IFT25','HSPB11','KIF3A','KIF3B','KIFAP3','KIF17'],
'IFT-A & retrograde dynein-2':['IFT140','IFT144','WDR19','IFT122','IFT121','WDR35','IFT43','IFT139','TTC21B','DYNC2H1','DYNC2LI1','WDR34','DYNC2I2','WDR60','DYNC2I1','TCTEX1D2','DYNLT2B'],
'BBSome & GPCR exit':['BBS1','BBS2','BBS4','BBS5','BBS7','BBS9','BBS10','BBS12','TTC8','BBIP1','LZTFL1','MKKS','ARL6','CCDC28B'],
'Axoneme & tubulin modification':['ARL13B','TUBA1A','TUBB4B','ATAT1','TTLL1','TTLL5','TTLL6','TTLL3','TTLL8','CCP110','CEP131','CEP41','ODF2','CNTRL','CSPP1','KIF7','CEP104'],
'Ciliary GPCRs & ion channels':['SSTR3','HTR6','MCHR1','NPY2R','GPR161','GPR175','PKD1','PKD2','PKD1L1','FFAR4','PTGER4','DRD1','ADCY3','ADCY6'],
'Hedgehog readout (cilia-dependent)':['GLI1','GLI2','GLI3','PTCH1','PTCH2','HHIP','SMO','SUFU','KIF7','GPR161','SPOP','FOXF1','FOXF2','BOC','CDON','GAS1'],
'Ciliary PDGFRα / receptor signalling (fibroblasts)':['PDGFRA','PDGFA','PDGFC','TGFBR1','TGFBR2','SMAD2','SMAD3','IGF1R','EGFR','NOTCH3','LRP6','FZD3','VANGL2','PRICKLE1','INVS'],
'Cilium disassembly (cell-cycle re-entry)':['AURKA','HEF1','NEDD9','PLK1','NEK2','KIF2A','KIF24','HDAC6','TCHP','PIFO','PITCHFORK','INPP5E','CDC20','TCTEX1D1'],
'Motile cilia (negative control, expected off)':['FOXJ1','RFX2','DNAH5','DNAH9','DNAI1','DNAI2','DNAAF1','RSPH1','RSPH4A','CCDC39','CCDC40','SPAG6','HYDIN','TEKT1'],
'Ciliogenesis TFs':['RFX1','RFX2','RFX3','RFX4','RFX5','RFX7','FOXJ1','MYB','GMNC','MCIDAS','E2F4','TP73'],
}
CI = {k: list(dict.fromkeys(g for g in v if g in allg)) for k, v in CI_raw.items()}
catC = {k: ('Assembly' if i < 4 else 'Trafficking & structure' if i < 7 else 'Signalling' if i < 10 else 'Controls & regulators') for i, k in enumerate(CI)}

cols = ['PvsC1', 'PvsC2', 'C1vsC2']
rows = []
for k, v in CI.items():
    for g in v:
        rw = dict(module=k, category=catC[k], gene=g, baseMean=G['PvsC1'].baseMean[g])
        for c in cols:
            rw[f'log2FC_{c}'] = G[c].log2FoldChange.get(g, np.nan)
            rw[f'padj_{c}'] = G[c].padj.get(g, np.nan)
        rows.append(rw)
TC = pd.DataFrame(rows)
s = lambda c: TC[f'padj_{c}'] < 0.05
TC['patient_specific'] = np.where(s('PvsC1') & s('PvsC2') & (np.sign(TC.log2FC_PvsC1) == np.sign(TC.log2FC_PvsC2)),
                                   np.where(TC.log2FC_PvsC1 > 0, 'up_in_patient', 'down_in_patient'), '')
TC['controls_similar'] = ((TC.padj_C1vsC2 >= 0.05) | TC.padj_C1vsC2.isna()) & (TC.log2FC_C1vsC2.abs() < 0.5)
TC['keep'] = TC.controls_similar & (TC.patient_specific != '')
TC['patient_mean_log2FC'] = (TC.log2FC_PvsC1 + TC.log2FC_PvsC2) / 2
TCu = TC.drop_duplicates('gene')

# Control-stable GSEA
gsrC = gsea((U.stat1 + U.stat2) / 2, {k: [g for g in v if g in U.index] for k, v in CI.items()})

CU, CD = '#b2182b', '#2166ac'
cm = plt.get_cmap('RdBu_r')
nrm = TwoSlopeNorm(0, -2.5, 2.5)



# Build heatmap figure
mods = [m for m in CI if not m.startswith('Motile')]
ref_markers = ['ARL13B','IFT88','IFT140','KIF3A','INPP5E','CEP164','TTBK2','CEP290','BBS1','TULP3','ADCY3','PCM1']
sel = TCu[(TCu.patient_specific != '') & TCu.module.isin(mods)].copy()
refr = TCu[TCu.gene.isin(ref_markers) & (TCu.patient_specific == '')].copy()
H = pd.concat([sel, refr]).drop_duplicates('gene')
H['status'] = np.where(H.keep, 'kept', np.where(H.patient_specific != '', 'ctrl_differ', 'unchanged'))
H['o'] = H.module.map({m: i for i, m in enumerate(mods)})
H['so'] = H.status.map({'kept': 0, 'ctrl_differ': 1, 'unchanged': 2})
H = H.sort_values(['o', 'so', 'patient_mean_log2FC']).reset_index(drop=True)
n = len(H)

MSm = pd.DataFrame({m: Z.loc[[g for g in CI[m] if g in Z.index]].mean() for m in mods}).T
shortm = {m: m.replace(' (distal appendages, CP110 removal)', '').replace(' (Rab cascade)', '').replace(' (MKS / NPHP)', '').replace(' (cilia-dependent)', '').replace(' / receptor signalling (fibroblasts)', ' / receptors').replace(' (cell-cycle re-entry)', '') for m in mods}
nm = len(mods)
rowh = 0.105

f = plt.figure(figsize=(6.6, 1.6 + rowh*(n + nm) + 0.6))
gs_ = f.add_gridspec(2, 3, height_ratios=[nm, n], width_ratios=[9, 0.5, 2.2], hspace=0.06, wspace=0.04)
aM = f.add_subplot(gs_[0, 0]); aH = f.add_subplot(gs_[1, 0])
aS = f.add_subplot(gs_[1, 1], sharey=aH); aB = f.add_subplot(gs_[1, 2], sharey=aH)
f.add_subplot(gs_[0, 1]).set_axis_off(); f.add_subplot(gs_[0, 2]).set_axis_off()

# module scores
imM = aM.imshow(MSm.values, aspect='auto', cmap='RdBu_r', norm=TwoSlopeNorm(0, -1.5, 1.5), extent=(-0.5, 8.5, nm-0.5, -0.5))
aM.set_yticks(range(nm)); aM.set_yticklabels([shortm[m] for m in mods], fontsize=5.8); aM.set_xticks([])
for xb in (2.5, 5.5): aM.axvline(xb, color='k', lw=0.8)
for i, g in enumerate(['Controle1', 'Controle2', 'Patient']): aM.text(1+3*i, -0.8, g, ha='center', va='bottom', fontsize=7)
aM.set_title('Cilia gene programmes and genes changed in patient fibroblasts', loc='left', pad=16)
aM.text(-0.5, nm-0.4, 'module score (mean gene z)', fontsize=5.5, color='0.35', va='top')

# gene heatmap
im = aH.imshow(Z.loc[H.gene, order].values, aspect='auto', cmap='RdBu_r', norm=TwoSlopeNorm(0, -2, 2), extent=(-0.5, 8.5, n-0.5, -0.5))
aH.set_yticks(range(n)); aH.set_yticklabels([g+('*' if bm < 100 else '') for g, bm in zip(H.gene, H.baseMean)], fontstyle='italic', fontsize=5.6)
aH.set_xticks(range(9)); aH.set_xticklabels([s[-3:] for s in order], rotation=90)
for xb in (2.5, 5.5): aH.axvline(xb, color='k', lw=0.8)
prev = None
for i, m_ in enumerate(H.module):
    if m_ != prev and i > 0:
        for a in (aH, aS, aB): a.axhline(i-0.5, color='w' if a is aH else '0.8', lw=1.2 if a is aH else 0.5)
    prev = m_

# status strip
sc = {'kept': '#333333', 'ctrl_differ': '#bdbdbd', 'unchanged': 'white'}
for i, s_ in enumerate(H.status):
    aS.add_patch(mpl.patches.Rectangle((0, i-0.5), 1, 1, fc=sc[s_], ec='0.6', lw=0.3, hatch='////' if s_ == 'ctrl_differ' else None))
aS.set_xlim(0, 1); aS.set_xticks([0.5]); aS.set_xticklabels(['status'], rotation=90)
aS.tick_params(axis='y', left=False, labelleft=False)
for sp in aS.spines.values(): sp.set_visible(False)

# bars
v = H.patient_mean_log2FC.values
aB.barh(range(n), v, color=np.where(H.status == 'unchanged', '0.75', np.where(v > 0, CU, CD)), height=0.7)
aB.axvline(0, color='0.4', lw=0.5); aB.set_xlim(-9.5, 3)
aB.tick_params(axis='y', left=False, labelleft=False)
aB.set_xlabel('patient mean\nlog2FC vs both controls')
mid = H.groupby('module', sort=False).apply(lambda x: x.index.values.mean(), include_groups=False)
for m_, yc in mid.items(): aB.text(3.3, yc, shortm[m_], fontsize=5.3, color='0.3', va='center')

# legends
handles = [Patch(fc='#333333', ec='0.6', label='changed vs both controls, controls agree'),
           Patch(fc='#bdbdbd', ec='0.6', hatch='////', label='changed vs both controls, but Ctrl1 ≠ Ctrl2'),
           Patch(fc='white', ec='0.6', label='core cilium marker, not significant vs both controls (reference)')]
f.legend(handles=handles, loc='lower left', bbox_to_anchor=(0.08, -0.035), frameon=False, fontsize=5.8, ncol=1)
cax = f.add_axes([0.58, 0.0, 0.22, 0.008])
cb = f.colorbar(im, cax=cax, orientation='horizontal')
cb.set_label('z-score of log2 normalised counts', fontsize=6); cb.set_ticks([-2, 0, 2])
f.text(0.58, -0.045, '* baseMean < 100 (on/off-level expression)', fontsize=5.5, color='0.35')

f.savefig(out('fig_primary_cilia_heatmap.svg'), bbox_inches='tight')
