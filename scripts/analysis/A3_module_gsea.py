"""A3 - Hand-curated module GSEA (energy/lipid metabolism, intracellular trafficking,
development, secretion modes) on the patient fibroblast DESeq2 results.

Article: Additional file 3 - Table S3 (module definitions + sheet 'GSEA results');
the workbooks are also read by Fig. 1e / S1e (development), Fig. 8 (trafficking, lipid),
Fig. S8 (secretion modes) and Fig. S9 (energy/lipid).

Outputs (results/analysis/):
  metabolic_modules_results.xlsx         (cell 20)  31 energy/lipid modules, GSEA in the 3 comparisons
  metabolic_control_stable_results.xlsx  (cell 29)  same modules, GSEA on the 10,180 control-stable genes
  trafficking_results.xlsx               (cell 58)  18 trafficking modules
  development_results.xlsx               (cell 65)  19 development modules (+ sheet expressed_fraction)
  secretion_modes_gsea.csv, secretion_modes_genes.csv  (cell 116)  12 secretion-mode modules

Inputs: data/rnaseq/deseq2_*.csv (3 PyDESeq2 comparisons) and the raw count matrix
(diffanaresultsannotation_deseq2_Experiment1-normalisation_rawCountMatrix.xlsx).

Source: scripts/recovered/A3_module_GSEA_metabolism_trafficking_development_secretion.py,
session 07c51fcf, kernel daacadc6 cells 3-6, 13, 15, 16, 20, 22, 23, 26, 29, 37, 52, 54, 56, 58,
60, 65 and kernel 137b8d8b cells 87, 112, 114, 116. Gene modules, thresholds, ranking, GSEA
(B = 20,000 random gene sets of matched size, numpy default_rng(1)) and table layouts are verbatim.

GSEA random numbers. Both original kernels create ONE generator, np.random.default_rng(1), and
every gsea() call draws its null sets from it (one draw per new set size, cached only within the
call). The NES/p/FDR of a module therefore depend on every gsea() call made before it in the same
process. To reproduce the published numbers this script replays the calls in the original order:
  kernel 1: metabolic (3 comparisons) -> metabolic control-stable -> inflammation modules
            (3 comparisons + control-stable; cell 37, results not written here) -> trafficking
            (3 + 1) -> development (3 + 1);
  kernel 2 (fresh generator): secretion modes (3 comparisons + control-stable).
The inflammation call only advances the generator. Its module definitions (cell 36) are not in the
recovered slice; INFLAMMATION_BURNIN below is copied from the sheet 'gene_set_definitions' of the
inflammation_results.xlsx written by that session (script-ca0267d7.zip member
inputs/3cf56cb7-c47-inflammation_results.xlsx).

Deviations from the verbatim cells: figures, manuscript (.docx) editing, prints and the
gseapy attempt (cell 11, cancelled, no output) are dropped; the unused leading-edge line of gsea()
is dropped; to_excel() gets sheet_name= as a keyword; output paths point to results/analysis/.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "figures"))
from _common import DESEQ, RAW_COUNTS, ROOT  # noqa: E402

OUT = ROOT / "results" / "analysis"
OUT.mkdir(parents=True, exist_ok=True)


# =========================================================================== GSEA engine
def es_from_pos(pos, w, N):
    # pos: (B,n) sorted 0-based positions, w: |r| at those positions
    n = pos.shape[1]
    cw = np.cumsum(w, 1); W = cw[:, -1:]
    j = np.arange(1, n + 1)
    miss = (pos - j + 1) / (N - n)
    after = cw / W - miss
    before = (cw - w) / W - miss
    mx = after.max(1); mn = before.min(1)
    return np.where(np.abs(mx) >= np.abs(mn), mx, mn)


def gsea(r, sets, rng, B=20000, with_es=True):
    """Preranked GSEA, null = B random gene sets of the same size (kernel 1 cell 13 /
    kernel 2 cell 112; the kernel-2 version only omits the ES column)."""
    r = r.sort_values(ascending=False); genes = r.index; N = len(r); a = np.abs(r.values)
    gidx = pd.Series(np.arange(N), index=genes)
    out = []; nullcache = {}
    for k, v in sets.items():
        v = [g for g in v if g in gidx.index]; n = len(v)
        if n < 4: continue
        pos = np.sort(gidx[v].values)[None, :]
        es = es_from_pos(pos, a[pos], N)[0]
        if n not in nullcache:
            P = rng.integers(0, N, (int(B * 1.1), n)); P.sort(1)
            ok = (np.diff(P, 1) > 0).all(1); P = P[ok][:B]
            nullcache[n] = es_from_pos(P, a[P], N)
        nu = nullcache[n]
        if es >= 0: p = (np.sum(nu >= es) + 1) / (np.sum(nu >= 0) + 1); nes = es / nu[nu >= 0].mean()
        else: p = (np.sum(nu <= es) + 1) / (np.sum(nu < 0) + 1); nes = -es / nu[nu < 0].mean()
        out.append(dict(Term=k, size=n, ES=es, NES=nes, pval=p) if with_es
                   else dict(Term=k, size=n, NES=nes, pval=p))
    o = pd.DataFrame(out)
    o['FDR'] = false_discovery_control(o.pval.values); return o


# =========================================================================== KERNEL 1
rng = None  # created just before the first gsea() call, as in cell 13

# ---- cell 3: inputs
p1 = pd.read_csv(DESEQ['PvsC1'])
p2 = pd.read_csv(DESEQ['PvsC2'])
cc = pd.read_csv(DESEQ['C1vsC2'])
xl = pd.ExcelFile(RAW_COUNTS)

# ---- cell 4: lane-summed counts, median-of-ratios normalisation, gene-level log2 counts
raw = xl.parse(xl.sheet_names[0])
samples = [c for c in raw.columns if re.match(r'2025-\d+[ab]$', str(c))]
cnt = raw.set_index('Id')[samples]
bio = sorted(set(s[:-1] for s in samples))
cnt = pd.DataFrame({b: cnt[b + 'a'] + cnt[b + 'b'] for b in bio})
grp = {'2025-328': 'Controle1', '2025-331': 'Controle1', '2025-332': 'Controle1',
       '2025-335': 'Patient', '2025-336': 'Patient', '2025-337': 'Patient',
       '2025-338': 'Controle2', '2025-341': 'Controle2', '2025-342': 'Controle2'}
order = ['2025-328', '2025-331', '2025-332', '2025-338', '2025-341', '2025-342', '2025-335', '2025-336', '2025-337']
cnt = cnt[order]; cnt = cnt[cnt.sum(1) >= 10]
lg = np.log(cnt.replace(0, np.nan)); ref = lg.mean(1).dropna()
sf = np.exp((lg.loc[ref.index].sub(ref, axis=0)).median())
norm = cnt / sf; logn = np.log2(norm + 1)
name = raw.set_index('Id')['Gene name'].reindex(logn.index)
name2 = p1.set_index('Id')['gene_name']
name = name.fillna(name2.reindex(logn.index))
logn_g = logn[name.notna()].copy(); logn_g.index = name[name.notna()]
logn_g = logn_g.groupby(level=0).mean()
allg = set(logn_g.index)
# pattern sets
CI = sorted(g for g in allg if re.match(r'^NDUF(A|B|S|V|C)\d+$', g) and g not in ('NDUFA4L2', 'NDUFA4'))
CIII = sorted(g for g in allg if re.match(r'^UQCR', g)) + ['CYC1']
CIV = sorted(g for g in allg if re.match(r'^COX(4I1|5A|5B|6A1|6B1|6C|7A2|7B|7C|8A)$', g))
CV = sorted(g for g in allg if re.match(r'^ATP5', g) and g != 'ATP5IF1')
mt = sorted(g for g in allg if g.startswith('MT-') and not re.match(r'MT-(T|R)', g))

# ---- cell 5: drop pseudogene-like names
pseudo = lambda g: re.search(r'P\d+$', g) or '-' in g or g.endswith('L')
CI = [g for g in CI if not pseudo(g)]; CIII = [g for g in CIII if not pseudo(g)]; CV = [g for g in CV if not pseudo(g)]

# ---- cell 6: energy / lipid metabolism modules (verbatim)
S = {
# ---- Energy metabolism
'Glucose uptake (GLUT)': ['SLC2A1','SLC2A3','SLC2A10','SLC2A12'],
'Glycolysis': ['HK1','HK2','GPI','PFKL','PFKM','PFKP','ALDOA','ALDOC','TPI1','GAPDH','PGK1','PGAM1','ENO1','ENO2','PKM'],
'Glycolytic regulators (PFKFB)': ['PFKFB2','PFKFB3','PFKFB4','TIGAR'],
'Lactate production/export': ['LDHA','LDHB','SLC16A1','SLC16A3','SLC16A4','BSG'],
'PDH complex': ['PDHA1','PDHB','DLAT','DLD','PDHX','PDP1','PDP2'],
'PDH kinases (PDK)': ['PDK1','PDK2','PDK3','PDK4'],
'Pentose phosphate pathway': ['G6PD','PGLS','PGD','RPIA','RPE','TKT','TALDO1'],
'TCA cycle': ['CS','ACO2','IDH2','IDH3A','IDH3B','IDH3G','OGDH','DLST','SUCLG1','SUCLG2','SUCLA2','FH','MDH2'],
'Glutaminolysis/anaplerosis': ['GLS','GLUD1','GOT2','GPT2','PC','SLC1A5','SLC38A2','PCK2'],
'OXPHOS CI (NDUF)': CI,
'OXPHOS CII (SDH)': ['SDHA','SDHB','SDHC','SDHD'],
'OXPHOS CIII (UQCR)': CIII,
'OXPHOS CIV (COX)': CIV,
'OXPHOS CV (ATP synthase)': CV,
'mtDNA-encoded OXPHOS': mt,
'Mito biogenesis (PGC1/TFAM)': ['PPARGC1A','PPARGC1B','NRF1','TFAM','ESRRA','TFB2M','POLG','POLRMT','TFB1M'],
'Creatine/ATP buffering': ['CKB','CKMT2','CKMT1A','AK1','AK2','AK4'],
# ---- Lipid metabolism
'FA uptake/transport': ['CD36','LPL','FABP3','FABP4','FABP5','SLC27A1','SLC27A3','SLC27A4'],
'De novo lipogenesis': ['ACLY','ACACA','FASN','ACSS2','ME1','MLXIPL','SREBF1'],
'FA elongation/desaturation': ['SCD','SCD5','FADS1','FADS2','ELOVL1','ELOVL5','ELOVL6','ELOVL7'],
'Mito FA beta-oxidation': ['CPT1A','CPT1C','CPT2','SLC25A20','ACADVL','ACADL','ACADM','ACADS','HADHA','HADHB','HADH','ECHS1','ETFA','ETFB','ETFDH','ACAA2','DECR1'],
'Peroxisomal beta-oxidation': ['ACOX1','ACOX3','EHHADH','HSD17B4','ACAA1','ABCD1','ABCD3','SCP2'],
'Cholesterol biosynthesis': ['HMGCS1','HMGCR','MVK','PMVK','MVD','IDI1','FDPS','FDFT1','SQLE','LSS','CYP51A1','MSMO1','NSDHL','HSD17B7','EBP','SC5D','DHCR7','DHCR24','TM7SF2'],
'Cholesterol uptake (SREBP2)': ['LDLR','SREBF2','INSIG1','PCSK9','NPC1','NPC2','STARD4','LRP1'],
'Cholesterol efflux (LXR)': ['ABCA1','ABCG1','NR1H2','NR1H3','APOE','MYLIP','SOAT1'],
'TG synthesis': ['GPAM','GPAT3','GPAT4','AGPAT1','AGPAT2','AGPAT3','LPIN1','LPIN2','DGAT1','DGAT2','MOGAT2'],
'Lipid droplets': ['PLIN2','PLIN3','PLIN4','PLIN5','CIDEC','CIDEA'],
'Lipolysis': ['PNPLA2','LIPE','MGLL','ABHD5'],
'Phospholipid synthesis': ['CHKA','CHKB','PCYT1A','PCYT1B','CHPT1','CEPT1','ETNK1','PCYT2','PTDSS1','PTDSS2','PISD','PEMT','LPCAT1','LPCAT3','CDS1','CDS2','CDIPT'],
'Sphingolipid/ceramide': ['SPTLC1','SPTLC2','KDSR','CERS2','CERS5','CERS6','DEGS1','UGCG','SGMS1','SGMS2','ASAH1','SMPD1','SPHK1','SPHK2','SGPL1'],
'Eicosanoids/prostaglandins': ['PLA2G4A','PTGS1','PTGS2','PTGES','PTGES2','PTGIS','PTGDS','HPGD','ALOX5AP'],
'Lipid TFs/sensors (PPAR)': ['PPARA','PPARD','PPARG','RXRA','NR1H3'],
}
cat = {k: ('Energy' if i < 17 else 'Lipid') for i, k in enumerate(S)}
for k, v in S.items():
    S[k] = [g for g in v if g in allg]

# ---- cell 11 (definitions only) / cell 13: ranking and GSEA in the 3 comparisons
def rnk(df):
    d = df.dropna(subset=['stat', 'gene_name'])
    d = d.loc[d.groupby('gene_name')['stat'].apply(lambda s: s.abs().idxmax())]
    return d.set_index('gene_name')['stat'].sort_values(ascending=False)
contr = {'Patient vs Controle1': p1, 'Patient vs Controle2': p2, 'Controle1 vs Controle2': cc}
rng = np.random.default_rng(1)
res = {}
for k, d in contr.items():
    t = gsea(rnk(d), S, rng); t['contrast'] = k; res[k] = t
gs = pd.concat(res.values())
cols = ['Patient vs Controle1', 'Patient vs Controle2', 'Controle1 vs Controle2']

# ---- cell 15: gene table
def bygene(d):
    d = d.dropna(subset=['gene_name']); d = d.loc[d.groupby('gene_name')['baseMean'].idxmax()]
    return d.set_index('gene_name')
g1, g2, g3 = bygene(p1), bygene(p2), bygene(cc)
rows = []
for k, v in S.items():
    for g in v:
        r = dict(module=k, category=cat[k], gene=g)
        for lab, d in [('PvsC1', g1), ('PvsC2', g2), ('C1vsC2', g3)]:
            r[f'log2FC_{lab}'] = d.log2FoldChange.get(g, np.nan); r[f'padj_{lab}'] = d.padj.get(g, np.nan)
        r['baseMean'] = g1.baseMean.get(g, np.nan)
        rows.append(r)
GT = pd.DataFrame(rows)
sig = lambda c: GT[f'padj_{c}'] < 0.05
GT['patient_specific'] = np.where(sig('PvsC1') & sig('PvsC2') & (np.sign(GT.log2FC_PvsC1) == np.sign(GT.log2FC_PvsC2)),
                                  np.where(GT.log2FC_PvsC1 > 0, 'up_in_patient', 'down_in_patient'), '')

# ---- cell 16: per-sample module scores (mean gene z-score)
terms = list(S)
Z = logn_g.sub(logn_g.mean(1), axis=0).div(logn_g.std(1) + 1e-9, axis=0)
MS = pd.DataFrame({k: Z.loc[v].mean() for k, v in S.items()}).T  # modules x samples

# ---- cell 20: metabolic_modules_results.xlsx
out = GT.copy()
gsx = gs[['contrast', 'Term', 'size', 'ES', 'NES', 'pval', 'FDR']].rename(columns={'Term': 'module'})
gsx['category'] = gsx.module.map(cat)
with pd.ExcelWriter(OUT / 'metabolic_modules_results.xlsx') as w:
    gsx.sort_values(['contrast', 'FDR']).to_excel(w, sheet_name='GSEA_modules', index=False)
    out.to_excel(w, sheet_name='genes_by_module', index=False)
    MS.loc[terms].round(3).to_excel(w, sheet_name='module_scores_per_sample')
    pd.DataFrame([(k, cat[k], ', '.join(v)) for k, v in S.items()], columns=['module', 'category', 'genes']).to_excel(w, sheet_name='gene_set_definitions', index=False)

# ---- cell 22: control-agreement flags
GTu = GT.drop_duplicates('gene').copy()
ctrl = [s for s in order if grp[s] != 'Patient']; pat = [s for s in order if grp[s] == 'Patient']
L = logn_g.reindex(GTu.gene)
up_sep = (L[pat].min(1) > L[ctrl].max(1)).values; dn_sep = (L[pat].max(1) < L[ctrl].min(1)).values
GTu['patient_outside_control_range'] = np.where(up_sep, 'above', np.where(dn_sep, 'below', ''))
GTu['ctrl_range_log2'] = (L[ctrl].max(1) - L[ctrl].min(1)).values
def classify(df, fc_ctrl=0.5):
    stable = ((df.padj_C1vsC2 >= 0.05) | df.padj_C1vsC2.isna()) & (df.log2FC_C1vsC2.abs() < fc_ctrl)
    spec = df.patient_specific != ''
    pmin = np.minimum(df.log2FC_PvsC1.abs(), df.log2FC_PvsC2.abs())
    return stable, spec, pmin
st, sp, pm = classify(GTu, 0.5)
GTu['controls_similar'] = st
GTu['keep'] = st & sp
GTu['patient_min_abs_log2FC'] = pm
GTu['ratio_patient_vs_ctrl_diff'] = pm / (GTu.log2FC_C1vsC2.abs() + 0.05)

# ---- cell 23: genome-wide control-stable universe and GSEA restricted to it
m = g1[['baseMean', 'log2FoldChange', 'stat', 'padj']].join(g2[['log2FoldChange', 'stat', 'padj']], lsuffix='_PvsC1', rsuffix='_PvsC2').join(g3[['log2FoldChange', 'stat', 'padj']].rename(columns=lambda c: c + '_C1vsC2'))
stab = ((m.padj_C1vsC2 >= 0.05) | m.padj_C1vsC2.isna()) & (m.log2FoldChange_C1vsC2.abs() < 0.5)
U = m[stab & m.stat_PvsC1.notna() & m.stat_PvsC2.notna()].copy()
U['rank'] = (U.stat_PvsC1 + U.stat_PvsC2) / 2
Ss = {k: [g for g in v if g in U.index] for k, v in S.items()}
gsr = gsea(U['rank'], {k: v for k, v in Ss.items() if len(v) >= 4}, rng)
gsr['category'] = gsr.Term.map(cat)
gsr['n_genes_total'] = gsr.Term.map(lambda t: len(S[t]))
sigb = (U.padj_PvsC1 < 0.05) & (U.padj_PvsC2 < 0.05) & (np.sign(U.log2FoldChange_PvsC1) == np.sign(U.log2FoldChange_PvsC2))

# ---- cell 24 / 26: kept metabolic genes, ordered as in the heatmap
GTu['patient_mean_log2FC'] = (GTu.log2FC_PvsC1 + GTu.log2FC_PvsC2) / 2
kk2 = GTu[GTu.keep].copy()
kk2['cat_o'] = kk2.category.map({'Energy': 0, 'Lipid': 1}); kk2['mod_o'] = kk2.module.map({k: i for i, k in enumerate(S)})
kk2 = kk2.sort_values(['cat_o', 'mod_o', 'patient_mean_log2FC'], ascending=[True, True, False])

# ---- cell 29: metabolic_control_stable_results.xlsx
colsK = ['category', 'module', 'gene', 'baseMean', 'log2FC_PvsC1', 'padj_PvsC1', 'log2FC_PvsC2', 'padj_PvsC2', 'log2FC_C1vsC2', 'padj_C1vsC2', 'patient_mean_log2FC', 'patient_specific', 'controls_similar', 'keep', 'patient_outside_control_range']
gw = U[sigb].copy(); gw['patient_mean_log2FC'] = (gw.log2FoldChange_PvsC1 + gw.log2FoldChange_PvsC2) / 2
gw['direction'] = np.where(gw.patient_mean_log2FC > 0, 'up_in_patient', 'down_in_patient')
gw = gw.drop(columns='rank').sort_values('patient_mean_log2FC', key=abs, ascending=False)
crit = pd.DataFrame({'criterion': ['Controls similar', 'Patient changed', 'Kept gene', 'Module test', 'Sample check'],
 'definition': ['Controle1 vs Controle2: padj >= 0.05 (or NA) AND |log2FC| < 0.5',
                'padj < 0.05 in Patient vs Controle1 AND Patient vs Controle2, same direction (no FC cutoff)',
                'Controls similar AND patient changed',
                'Preranked GSEA restricted to the 10,180 control-stable genes; rank = mean of the two patient Wald stats; modules with <4 stable genes not tested',
                'patient_outside_control_range: all 3 patient samples above (or below) all 6 control samples']})
with pd.ExcelWriter(OUT / 'metabolic_control_stable_results.xlsx') as w:
    crit.to_excel(w, sheet_name='criteria', index=False)
    kk2[colsK].to_excel(w, sheet_name='kept_metabolic_genes', index=False)
    GTu.sort_values(['category', 'module'])[colsK].to_excel(w, sheet_name='all_metabolic_genes_flags', index=False)
    gsr[['category', 'Term', 'size', 'n_genes_total', 'NES', 'pval', 'FDR']].rename(columns={'Term': 'module', 'size': 'n_control_stable_genes'}).sort_values('pval').to_excel(w, sheet_name='module_GSEA_control_stable', index=False)
    gw.reset_index().rename(columns={'gene_name': 'gene'}).to_excel(w, sheet_name='genomewide_kept_genes', index=False)

# ---- cell 37: inflammation-module GSEA -- replayed ONLY to advance the random generator
# (see docstring; nothing from it is written by this script)
INFLAMMATION_BURNIN = {
    'IL-1 / IL-18 axis': ['IL1A', 'IL1B', 'IL1R1', 'IL1RAP', 'IL1R2', 'IL1RN', 'IL18', 'IL18R1', 'IL18BP'],
    'Inflammasome / pyroptosis': ['NLRP3', 'NLRP1', 'PYCARD', 'CASP1', 'CASP4', 'CASP5', 'GSDMD', 'AIM2', 'NEK7'],
    'TLR / MyD88 signalling': ['TLR1', 'TLR2', 'TLR3', 'TLR4', 'TLR5', 'TLR6', 'MYD88', 'IRAK1', 'IRAK4', 'TRAF6', 'TICAM1', 'CD14', 'LY96'],
    'NF-kB core': ['NFKB1', 'NFKB2', 'RELA', 'RELB', 'REL', 'NFKBIA', 'NFKBIZ', 'NFKBIE', 'IKBKB', 'CHUK', 'IKBKG', 'BCL3', 'TNIP1'],
    'TNF axis': ['TNFRSF1A', 'TNFRSF1B', 'TRAF2', 'TRADD', 'RIPK1', 'TNFAIP3', 'TNFAIP2', 'TNFAIP8', 'TNFSF10', 'TNFRSF10B'],
    'IL-6 family / JAK-STAT3': ['IL6', 'IL11', 'LIF', 'IL6R', 'IL6ST', 'OSMR', 'LIFR', 'JAK1', 'JAK2', 'STAT3', 'SOCS3', 'CEBPB', 'CEBPD'],
    'Nucleic-acid sensing (cGAS-STING / RLR)': ['CGAS', 'STING1', 'TBK1', 'IRF3', 'IFIH1', 'DDX58', 'DHX58', 'MAVS'],
    'Type I IFN response (ISG)': ['IFNAR1', 'IFNAR2', 'STAT1', 'STAT2', 'IRF9', 'IRF7', 'ISG15', 'MX1', 'MX2', 'OAS1', 'OAS2', 'OAS3', 'OASL', 'RSAD2', 'IFIT1', 'IFIT2', 'IFIT3', 'IFI6', 'IFI27', 'IFI44', 'IFI44L', 'BST2', 'XAF1'],
    'IFN-gamma response / MHC': ['IFNGR1', 'IFNGR2', 'IRF1', 'GBP1', 'GBP2', 'GBP4', 'GBP5', 'CIITA', 'CD74', 'HLA-DRA', 'HLA-DRB1', 'HLA-DPA1', 'HLA-DPB1', 'IDO1', 'TAP1', 'PSMB8', 'PSMB9', 'B2M', 'HLA-A', 'HLA-B', 'HLA-C'],
    'CXC chemokines': ['CXCL1', 'CXCL2', 'CXCL3', 'CXCL5', 'CXCL6', 'CXCL8', 'CXCL12', 'CXCL14', 'CXCL16'],
    'CC chemokines': ['CCL2', 'CCL7', 'CCL8', 'CCL26'],
    'Complement': ['C1R', 'C1S', 'C2', 'C3', 'C4A', 'C4B', 'C5', 'CFB', 'CFD', 'CFH', 'CFI', 'C3AR1', 'C5AR1', 'C5AR2', 'CD55', 'CD46', 'CD59', 'SERPING1'],
    'Prostanoid signalling': ['PLA2G4A', 'PTGS1', 'PTGS2', 'PTGES', 'PTGIS', 'PTGER2', 'PTGER4', 'PTGIR', 'HPGD'],
    'Alarmins / DAMPs': ['IL33', 'IL1RL1', 'HMGB1', 'S100A4', 'SAA1', 'SAA2', 'LCN2', 'SPP1', 'F2RL1'],
    'SASP / matrix remodelling': ['MMP1', 'MMP3', 'MMP10', 'MMP12', 'SERPINE1', 'TIMP1', 'IGFBP3', 'IGFBP7', 'PLAU', 'PLAUR', 'CDKN1A', 'GDF15'],
    'TGF-beta / fibro-inflammatory': ['TGFB1', 'TGFB2', 'TGFB3', 'TGFBR1', 'TGFBR2', 'SMAD3', 'SMAD7', 'CCN2', 'ACTA2', 'POSTN', 'THBS1'],
    'Resolution / anti-inflammatory': ['ANXA1', 'ZFP36', 'DUSP1', 'SOCS1', 'TNFAIP6', 'HMOX1', 'NR4A1', 'IL1RN', 'TNFAIP3', 'PTGDS'],
    'Prior RAB3GAP1 inflammation list (your xlsx)': ['IL18', 'IL33', 'GBP5', 'F2RL1', 'C5AR2', 'SPP1', 'CD4', 'IRF4', 'EREG', 'GGT5', 'CYTL1', 'MCOLN2', 'ABCG1', 'BIRC7'],
}
for k, dd in contr.items():
    gsea(rnk(dd), INFLAMMATION_BURNIN, rng)
Is = {k: [g for g in v if g in U.index] for k, v in INFLAMMATION_BURNIN.items()}
gsea(U['rank'], {k: v for k, v in Is.items() if len(v) >= 4}, rng)

# ---- cell 52: generic theme builder
def clean_sets(sets):
    out = {}
    for k, v in sets.items():
        out[k] = list(dict.fromkeys(g for g in v if g in allg))
    return out
def build_theme(sets, catmap):
    res = {k: gsea(rnk(dd), {a: b for a, b in sets.items() if len(b) >= 4}, rng).assign(contrast=k) for k, dd in contr.items()}
    gs_ = pd.concat(res.values())
    rows = []
    for k, v in sets.items():
        for g in v:
            r = dict(module=k, category=catmap[k], gene=g, baseMean=g1.baseMean.get(g, np.nan))
            for lab_, dd in [('PvsC1', g1), ('PvsC2', g2), ('C1vsC2', g3)]:
                r[f'log2FC_{lab_}'] = dd.log2FoldChange.get(g, np.nan); r[f'padj_{lab_}'] = dd.padj.get(g, np.nan)
            rows.append(r)
    G = pd.DataFrame(rows)
    sg = lambda c: G[f'padj_{c}'] < 0.05
    G['patient_specific'] = np.where(sg('PvsC1') & sg('PvsC2') & (np.sign(G.log2FC_PvsC1) == np.sign(G.log2FC_PvsC2)), np.where(G.log2FC_PvsC1 > 0, 'up_in_patient', 'down_in_patient'), '')
    a_, b_, _ = classify(G, 0.5); G['controls_similar'] = a_; G['keep'] = a_ & b_
    G['patient_mean_log2FC'] = (G.log2FC_PvsC1 + G.log2FC_PvsC2) / 2
    L_ = logn_g.reindex(G.gene)
    G['patient_outside_control_range'] = np.where((L_[pat].min(1) > L_[ctrl].max(1)).values, 'above', np.where((L_[pat].max(1) < L_[ctrl].min(1)).values, 'below', ''))
    pmn = np.minimum(G.log2FC_PvsC1.abs(), G.log2FC_PvsC2.abs())
    G['alt_rule_patient_3x_ctrl'] = (G.patient_specific != '') & (G.log2FC_C1vsC2.abs() < 1) & (pmn >= 3 * G.log2FC_C1vsC2.abs())
    Gu = G.drop_duplicates('gene').copy()
    ss = {k: [g for g in v if g in U.index] for k, v in sets.items()}
    gsr_ = gsea(U['rank'], {k: v for k, v in ss.items() if len(v) >= 4}, rng); gsr_['n_genes_total'] = gsr_.Term.map(lambda t: len(sets[t]))
    MS_ = pd.DataFrame({k: Z.loc[v].mean() for k, v in sets.items() if len(v) > 0}).T
    return dict(sets=sets, cat=catmap, gs=gs_, G=G, Gu=Gu, gsr=gsr_, MS=MS_)

# ---- cell 54: workbook writer
def write_book(T, fname, extra_crit):
    colsX = ['category', 'module', 'gene', 'baseMean', 'log2FC_PvsC1', 'padj_PvsC1', 'log2FC_PvsC2', 'padj_PvsC2', 'log2FC_C1vsC2', 'padj_C1vsC2', 'patient_mean_log2FC', 'patient_specific', 'controls_similar', 'keep', 'patient_outside_control_range', 'alt_rule_patient_3x_ctrl']
    cr = crit.copy(); cr.loc[len(cr)] = ['Alternative rule (column alt_rule_patient_3x_ctrl, information only)', 'patient-specific AND |log2FC Ctrl1 vs Ctrl2| < 1 AND smaller patient |log2FC| >= 3 x |Ctrl1 vs Ctrl2 log2FC|']
    for a, b in extra_crit: cr.loc[len(cr)] = [a, b]
    gsx = T['gs'][['contrast', 'Term', 'size', 'NES', 'pval', 'FDR']].rename(columns={'Term': 'module'}); gsx['category'] = gsx.module.map(T['cat'])
    with pd.ExcelWriter(fname) as w:
        cr.to_excel(w, sheet_name='criteria', index=False)
        T['Gu'][T['Gu'].keep].sort_values(['category', 'module', 'patient_mean_log2FC'])[colsX].to_excel(w, sheet_name='kept_genes', index=False)
        T['G'].sort_values(['category', 'module'])[colsX].to_excel(w, sheet_name='all_genes_flags', index=False)
        gsx.sort_values(['contrast', 'FDR']).to_excel(w, sheet_name='GSEA_modules_3_contrasts', index=False)
        T['gsr'][['Term', 'size', 'n_genes_total', 'NES', 'pval', 'FDR']].rename(columns={'Term': 'module', 'size': 'n_control_stable_genes'}).sort_values('pval').to_excel(w, sheet_name='GSEA_control_stable', index=False)
        T['MS'].round(3).to_excel(w, sheet_name='module_scores_per_sample')
        pd.DataFrame([(k, T['cat'][k], len(v), ', '.join(v)) for k, v in T['sets'].items()], columns=['module', 'category', 'n_genes', 'genes']).to_excel(w, sheet_name='gene_set_definitions', index=False)

# ---- cell 52: intracellular-trafficking modules (verbatim)
TR = {
'Warburg Micro / RAB3GAP-RAB18 complex':['RAB3GAP1','RAB3GAP2','RAB18','TBC1D20','ZW10','NBAS','RINT1','STX18','USE1','BNIP1','RAB3A','RAB3B','RAB3D','RAB3IP'],
'ER exit / COPII':['SEC23A','SEC23B','SEC24A','SEC24B','SEC24C','SEC24D','SEC13','SEC31A','SAR1A','SAR1B','PREB','SEC16A','MIA3','MIA2','LMAN1','LMAN2','SURF4','TFG'],
'COPI / retrograde Golgi-ER':['COPA','COPB1','COPB2','COPG1','COPG2','COPE','COPZ1','COPZ2','ARCN1','ARF1','ARF4','GBF1','KDELR1','KDELR2','KDELR3'],
'Golgi tethers (TRAPP / COG / golgins)':['TRAPPC1','TRAPPC2','TRAPPC3','TRAPPC4','TRAPPC5','TRAPPC6A','TRAPPC8','TRAPPC9','TRAPPC10','TRAPPC11','TRAPPC12','COG1','COG2','COG3','COG4','COG5','COG6','COG7','COG8','GOLGA2','GOLGA5','GORASP1','GORASP2','USO1','GOLGB1','TRIP11'],
'Secretory Rabs':['RAB1A','RAB1B','RAB2A','RAB6A','RAB6B','RAB8A','RAB8B','RAB10','RAB27A','RAB27B','RAB26','RAB37','RAB13'],
'Exocytosis / SNAREs / exocyst':['STX3','STX4','STX6','STX7','STX12','SNAP23','SNAP29','VAMP3','VAMP4','VAMP7','VAMP8','STXBP2','STXBP3','EXOC1','EXOC2','EXOC3','EXOC4','EXOC5','EXOC6','EXOC7','EXOC8'],
'Endocytosis (clathrin / caveolae)':['CLTC','CLTA','CLTB','AP2A1','AP2A2','AP2B1','AP2M1','AP2S1','DNM1','DNM2','EPN1','PICALM','FCHO2','CAV1','CAV2','CAVIN1','CAVIN2','CAVIN3'],
'Early / recycling endosome':['RAB5A','RAB5B','RAB5C','EEA1','RABEP1','RABGEF1','RAB4A','RAB4B','RAB11A','RAB11B','RAB11FIP1','RAB11FIP5','RAB35','ARF6','SNX1','SNX2','SNX3','SNX27'],
'Retromer / retriever / WASH':['VPS26A','VPS26B','VPS29','VPS35','VPS26C','VPS35L','CCDC93','CCDC22','COMMD1','COMMD3','WASHC1','WASHC2C','WASHC3','WASHC4','WASHC5'],
'ESCRT / multivesicular body':['TSG101','VPS28','VPS37A','VPS37B','HGS','STAM','CHMP1A','CHMP1B','CHMP2A','CHMP2B','CHMP3','CHMP4B','CHMP5','CHMP6','VPS4A','VPS4B','PDCD6IP'],
'Late endosome / HOPS':['RAB7A','RAB9A','RILP','VPS11','VPS16','VPS18','VPS33A','VPS39','VPS41','PLEKHM1','ARL8B','NPC1','NPC2'],
'Lysosome / V-ATPase / TFEB':['LAMP1','LAMP2','CD63','CTSB','CTSD','CTSL','GBA','HEXA','HEXB','ATP6V1A','ATP6V1B2','ATP6V0A1','ATP6V0D1','ATP6AP1','ATP6AP2','TFEB','TFE3','MCOLN1'],
'Autophagy core':['ULK1','ATG13','RB1CC1','ATG101','BECN1','PIK3C3','PIK3R4','ATG14','UVRAG','WIPI1','WIPI2','ATG2A','ATG9A','ATG5','ATG12','ATG16L1','ATG7','ATG3','ATG4B','MAP1LC3A','MAP1LC3B','GABARAP','GABARAPL1','GABARAPL2'],
'Selective autophagy receptors':['SQSTM1','NBR1','OPTN','CALCOCO2','TAX1BP1','FUNDC1','BNIP3','BNIP3L','PINK1','PRKN','FAM134B','RETREG1','TEX264','CCPG1'],
'ER-lipid droplet contacts (RAB18-linked)':['RAB18','PLIN2','PLIN3','BSCL2','FITM2','ZFYVE1','SPART','FAF2','AUP1','LDAH','PNPLA2','ACSL3'],
'ER shaping & membrane contact sites':['RTN1','RTN3','RTN4','REEP1','REEP5','ATL1','ATL2','ATL3','LNPK','CKAP4','VAPA','VAPB','OSBP','OSBPL5','OSBPL8','STARD3','PDZD8','MFN2','ESYT1','ESYT2'],
'Microtubule motors & adaptors':['KIF5A','KIF5B','KIF5C','KIF1A','KIF1B','KIF1C','KIF3A','KIF13A','DYNC1H1','DYNC1I2','DYNLL1','DCTN1','DCTN2','BICD1','BICD2','HOOK1','HOOK3','MAPRE1'],
'Primary cilium / IFT':['IFT88','IFT80','IFT57','IFT20','IFT140','IFT172','BBS1','BBS2','BBS4','BBS5','BBS7','ARL13B','RAB23','RAB8A','TTC21B','KIF3B'],
}
TR = clean_sets(TR)
catTR = {k: ('RAB3GAP' if i == 0 else 'Secretory' if i < 6 else 'Endo-lysosomal' if i < 12 else 'Autophagy' if i < 14 else 'Organelle contacts & transport') for i, k in enumerate(TR)}
T_tr = build_theme(TR, catTR)
# ---- cell 56: category renaming
ren = {'Organelle contacts & transport': 'Contacts & motors', 'Endo-lysosomal': 'Endo-lysosome'}
for k in catTR: catTR[k] = ren.get(catTR[k], catTR[k])
T_tr['cat'] = catTR
for key in ('G', 'Gu'): T_tr[key]['category'] = T_tr[key].module.map(catTR)
# ---- cell 58: trafficking_results.xlsx
write_book(T_tr, OUT / 'trafficking_results.xlsx', [('Gene sets', 'Hand-curated intracellular-trafficking modules (sheet gene_set_definitions), including the Warburg Micro genes RAB3GAP1, RAB3GAP2, RAB18, TBC1D20 and RAB18 effectors')])

# ---- cell 60: development modules (verbatim)
hox = sorted(g for g in allg if re.match(r'^HOX[ABCD]\d+$', g))
DV_raw = {
# ---- global development
'WNT signalling':['WNT2','WNT2B','WNT5A','WNT5B','WNT7B','WNT11','FZD1','FZD2','FZD4','FZD6','FZD7','FZD8','LRP5','LRP6','CTNNB1','AXIN2','LEF1','TCF7L1','TCF7L2','DKK1','DKK2','DKK3','SFRP1','SFRP2','SFRP4','RSPO3','LGR4','LGR5','NKD1','NOTUM'],
'Hedgehog signalling':['SHH','IHH','DHH','PTCH1','PTCH2','SMO','GLI1','GLI2','GLI3','HHIP','SUFU','KIF7','BOC','CDON','GAS1'],
'NOTCH signalling':['NOTCH1','NOTCH2','NOTCH3','NOTCH4','JAG1','JAG2','DLL1','DLL4','HES1','HEY1','HEY2','HEYL','RBPJ','MAML2','NRARP','DLK1'],
'BMP signalling':['BMP2','BMP4','BMP5','BMP6','BMP7','BMPR1A','BMPR1B','BMPR2','ACVR1','SMAD1','SMAD5','SMAD9','ID1','ID2','ID3','ID4','NOG','GREM1','GREM2','CHRDL1','BAMBI'],
'FGF signalling':['FGF1','FGF2','FGF5','FGF7','FGF9','FGF18','FGFR1','FGFR2','FGFR3','FGFR4','SPRY1','SPRY2','SPRY4','ETV4','ETV5','DUSP6','FLRT2','FLRT3'],
'Retinoic acid':['ALDH1A1','ALDH1A2','ALDH1A3','CYP26A1','CYP26B1','RARA','RARB','RARG','CRABP1','CRABP2','RBP1','STRA6','DHRS3','RDH10'],
'Hippo / YAP-TAZ':['YAP1','WWTR1','TEAD1','TEAD2','TEAD4','CCN2','CCN1','ANKRD1','AMOTL2','LATS1','LATS2','NF2','SAV1','STK3','STK4'],
'IGF / growth axis':['IGF1','IGF2','IGF1R','IGF2R','IGFBP2','IGFBP3','IGFBP4','IGFBP5','IGFBP6','PAPPA','PAPPA2','GHR','INSR','H19'],
'Proliferation / cell cycle':['MKI67','TOP2A','CCNB1','CCNB2','CDK1','CCNA2','CCNE1','E2F1','MCM2','MCM3','MCM6','PCNA','AURKA','AURKB','PLK1','BUB1','CDC20','CENPF'],
'Positional identity (HOX) - confound':hox+['HOTAIR','PITX1','TBX5','TBX15','SHOX2','HAND2','PAX3','ALX1','LHX2','EMX2','TBX4','EN1'],
# ---- brain development
'Primary microcephaly (MCPH) genes':['MCPH1','WDR62','CDK5RAP2','KNL1','ASPM','CENPJ','STIL','CEP135','CEP152','ZNF335','PHC1','CDK6','CENPE','SASS6','MFSD2A','ANKLE2','CIT','WDFY3','KIF14','NCAPD2','NCAPD3','NCAPH','NUP37','MAP11','COPB2','PDCD6IP'],
'Warburg Micro / Martsolf genes':['RAB3GAP1','RAB3GAP2','RAB18','TBC1D20'],
'Neural progenitor / neurogenesis TFs':['SOX2','PAX6','NES','HES5','FOXG1','EMX1','OTX2','NEUROD1','NEUROG2','EOMES','TBR1','ASCL1','SOX11','SOX4','POU3F2','DLX2','NR2F1'],
'Neuronal migration / lissencephaly':['PAFAH1B1','DCX','RELN','VLDLR','LRP8','DAB1','CDK5','CDK5R1','TUBA1A','TUBB2B','TUBB3','KIF2A','NDE1','NDEL1','ARX','FLNA','ADGRG1','LAMB1','LAMC3'],
'Axon guidance':['SEMA3A','SEMA3C','SEMA3D','SEMA3E','SEMA5A','SEMA6A','PLXNA1','PLXNA2','PLXNA4','PLXND1','NRP1','NRP2','EFNB1','EFNB2','EPHA2','EPHA4','EPHB2','EPHB4','NTN1','NTN4','UNC5B','UNC5C','DCC','ROBO1','ROBO2','SLIT2','SLIT3'],
'Neurotrophins & receptors':['BDNF','NGF','NTF3','NTF4','NTRK1','NTRK2','NTRK3','NGFR','GDNF','GFRA1','RET','CNTF','CNTFR','ARTN','PSPN'],
'Synapse / synaptic vesicle':['RAB3A','RAB3B','RAB3C','SYN1','SYP','SYT1','SNAP25','STX1A','VAMP2','CPLX1','RIMS1','UNC13A','NRXN1','NRXN3','NLGN1','NLGN2','NLGN3','SHANK2','DLG4','GRIA1','GRIN1'],
'Glia / myelination':['MBP','PLP1','MPZ','PMP22','SOX10','OLIG1','OLIG2','GFAP','S100B','AQP4','SLC1A3','NFIA','NFIB','MAG','EGR2'],
'Eye / lens development':['PAX6','SIX3','SIX6','OTX2','RAX','VSX2','MAF','MAFB','CRYAB','CRYAA','FOXE3','PITX2','PITX3','FOXC1','PROX1','SOX1','BMP4','LCTL'],
}
DV = clean_sets(DV_raw)
nglob = 10
catDV = {k: ('Global development' if i < nglob else 'Brain & eye development') for i, k in enumerate(DV)}
det = pd.DataFrame({k: (len(DV[k]), len(DV_raw[k])) for k in DV_raw}, index=['expressed', 'total']).T
T_dv = build_theme(DV, catDV)
# ---- cell 65: development_results.xlsx
write_book(T_dv, OUT / 'development_results.xlsx', [('Gene sets', 'Hand-curated development modules: 10 global (signalling pathways, growth, proliferation, HOX positional identity) and 9 brain/eye modules. Positional identity (HOX) is a known biopsy-site confound, not a disease signal.'),
   ('Expressed fraction', 'Brain-specific genes are often not expressed in fibroblasts; see sheet gene_set_definitions (expressed genes only) vs the full lists in this sheet below')])
with pd.ExcelWriter(OUT / 'development_results.xlsx', mode='a', engine='openpyxl') as w:
    det.rename(columns={'expressed': 'n_expressed_in_fibroblasts', 'total': 'n_genes_in_list'}).to_excel(w, sheet_name='expressed_fraction')


# =========================================================================== KERNEL 2 (secretion modes)
# ---- cell 87: DESeq2 tables, one row per gene symbol (highest baseMean)
r = {k: pd.read_csv(DESEQ[k]) for k in ('PvsC1', 'PvsC2', 'C1vsC2')}
def bg(d): d = d.dropna(subset=['gene_name']); return d.loc[d.groupby('gene_name')['baseMean'].idxmax()].set_index('gene_name')
G = {k: bg(d) for k, d in r.items()}

# ---- cell 112: fresh generator, secretion-mode modules, GSEA
rng = np.random.default_rng(1)
rank = lambda d: d.dropna(subset=['stat'])['stat']
m = G['PvsC1'][['stat']].join(G['PvsC2'][['stat']], lsuffix='1', rsuffix='2').join(G['C1vsC2'][['log2FoldChange', 'padj']])
U = m[((m.padj >= 0.05) | m.padj.isna()) & (m.log2FoldChange.abs() < 0.5) & m.stat1.notna() & m.stat2.notna()]
allg = set(G['PvsC1'].index)
SEC_raw={
# constitutive
'ER export (COPII, TANGO1)':['SAR1A','SAR1B','SEC23A','SEC23B','SEC24A','SEC24B','SEC24C','SEC24D','SEC13','SEC31A','SEC16A','PREB','MIA3','MIA2','TFG','LMAN1','LMAN2','SURF4','ERGIC1','ERGIC2','ERGIC3'],
'ER–Golgi recycling (COPI, KDEL receptors)':['COPA','COPB1','COPB2','COPG1','COPE','COPZ1','ARCN1','ARF1','ARF4','GBF1','KDELR1','KDELR2','KDELR3','TMED2','TMED9','TMED10'],
'Golgi organisation & glycosylation tethers':['COG1','COG2','COG3','COG4','COG5','COG6','COG7','COG8','GOLGA2','GOLGB1','GOLGA5','USO1','TRIP11','GOLPH3','TRAPPC3','TRAPPC8','TRAPPC9','TRAPPC11','TRAPPC12'],
'TGN sorting & constitutive carriers':['TGOLN2','PI4KB','PRKD1','PRKD2','ARFGEF1','ARFGEF2','AP1G1','AP1B1','AP1M1','GGA1','GGA2','GGA3','RAB6A','RAB6B','RAB8A','RAB8B','RAB10','RAB13','KIF13A','KIF5B'],
'Constitutive exocytosis (exocyst, PM SNAREs)':['EXOC1','EXOC2','EXOC3','EXOC4','EXOC5','EXOC6','EXOC7','EXOC8','RALA','RALB','STX4','SNAP23','VAMP3','STXBP3','RAB11A','RAB11B'],
# regulated
'Regulated secretory Rabs & effectors (RAB3/RAB27)':['RAB3A','RAB3B','RAB3C','RAB3D','RAB27A','RAB27B','RAB37','RAB26','RIMS1','RIMS2','RPH3A','RPH3AL','MYRIP','MLPH','SYTL1','SYTL2','SYTL3','SYTL4','SYTL5','EXPH5','RAB3GAP1','RAB3GAP2','RAB3IP','DENND4C','MADD'],
'Ca2+-triggered fusion machinery':['SYT1','SYT4','SYT7','SYT11','DOC2A','DOC2B','CPLX1','CPLX2','UNC13A','UNC13B','UNC13D','STXBP1','STXBP2','CADPS','CADPS2','SNAP25','STX1A','STX3','VAMP2','VAMP8'],
'Dense-core / secretory granule biogenesis & cargo':['CHGA','CHGB','SCG2','SCG3','SCG5','PCSK1','PCSK2','CPE','PTPRN','PTPRN2','SCGN','BAIAP3','HID1','VGF','SYP'],
# unconventional
'Secretory autophagy & GRASP/Golgi bypass (UPS type III–IV)':['GORASP1','GORASP2','SEC22B','TRIM16','TMED10','ATG5','ATG16L1','MAP1LC3B','RAB8A','HSP90AA1','HSPA8','LAMP2'],
'Exosome / MVB-derived vesicle release':['CD63','CD81','CD9','TSG101','PDCD6IP','SDCBP','SMPD3','RAB27A','RAB27B','RAB35','RAB7A','VPS4A','VPS4B','HGS','FLOT1','FLOT2','CHMP4B','STAM'],
'Lysosomal exocytosis':['SYT7','VAMP7','MCOLN1','TFEB','LAMP1','STX4','SNAP23','ASAH1','HEXB','PPT1','RAB10','MYO1C'],
'Leaderless cargo & direct translocation (UPS type I)':['FGF2','FGF1','IL1B','IL1A','IL18','HMGB1','MIF','LGALS1','LGALS3','ANXA1','ANXA2','TXN','GSDMD','CASP1','EN2','ATP1A1'],
}
SEC = {k: list(dict.fromkeys(g for g in v if g in allg)) for k, v in SEC_raw.items()}
catS = {k: ('Constitutive' if i < 5 else 'Regulated' if i < 8 else 'Unconventional') for i, k in enumerate(SEC)}
cols = ['PvsC1', 'PvsC2', 'C1vsC2']
gsS = pd.concat([gsea(rank(G[c]), SEC, rng, with_es=False).assign(contrast=c) for c in cols])
gsrS = gsea((U.stat1 + U.stat2) / 2, {k: [g for g in v if g in U.index] for k, v in SEC.items()}, rng, with_es=False)

# ---- cell 114: gene table
rows = []
for k, v in SEC.items():
    for g in v:
        a_, b_ = G['PvsC1'].loc[g], G['PvsC2'].loc[g]
        lc = G['C1vsC2'].log2FoldChange.get(g, np.nan); pc = G['C1vsC2'].padj.get(g, np.nan)
        ps = (a_.padj < 0.05) & (b_.padj < 0.05) & (np.sign(a_.log2FoldChange) == np.sign(b_.log2FoldChange))
        cs = (not (pc < 0.05)) and (abs(lc) < 0.5 if not np.isnan(lc) else False)
        rows.append(dict(mode=catS[k], module=k, gene=g, baseMean=a_.baseMean, lfc1=a_.log2FoldChange, padj1=a_.padj, lfc2=b_.log2FoldChange, padj2=b_.padj, lfcC=lc, padjC=pc,
                         status='kept' if ps and cs else 'ctrl_differ' if ps else 'ns'))
TS = pd.DataFrame(rows); TS['mfc'] = (TS.lfc1 + TS.lfc2) / 2

# ---- cell 116: secretion_modes_genes.csv, secretion_modes_gsea.csv
TS.to_csv(OUT / 'secretion_modes_genes.csv', index=False)
pd.concat([gsS.assign(set='3 contrasts'), gsrS.assign(contrast='patient, control-stable genes', set='control-stable')]).to_csv(OUT / 'secretion_modes_gsea.csv', index=False)

print(f'control-stable genes: {len(U)}; outputs written to {OUT}:', 'metabolic_modules_results.xlsx', 'metabolic_control_stable_results.xlsx',
      'trafficking_results.xlsx', 'development_results.xlsx', 'secretion_modes_gsea.csv', 'secretion_modes_genes.csv', sep='\n  ')
