# A1: PyDESeq2: Patient vs Ctrl1, Patient vs Ctrl2, Ctrl1 vs Ctrl2 (lanes summed per culture) -> deseq2_*.csv
# Recovered verbatim from the Claude Science execution log (project proj_4f2940a7e739).
# Target cell(s): session 290d9b4d cell 20
# Automatic backward slice: only the cells that define names or write files needed by the targets are kept, in execution order.
# Each KERNEL block started from a fresh Python process; run the blocks in order.
# host.artifact_path('<version_id>') works only inside Claude Science; elsewhere replace it with the path to the file listed below.
# Artifact versions referenced:
#   8b077e07-172e-438b-b42f-a36d6a84f77c  ->  diffanaresultsannotation_deseq2_Experiment1-normalisation_rawCountMatrix.xlsx
#   da8c0173-0199-4930-b314-4637a70ec47e  ->  diffanaresultsannotation_deseq2_Experiment1-normalisation_rawCountMatrix.xlsx

# ============================================================================
# KERNEL 030564d7 (session 290d9b4d, conda env 'python') -- the cells below ran in one Python process
# ============================================================================

# ---- cell 1 | session 290d9b4d | 2026-10-27 11:16:56 | env python | status ok
import pandas as pd, host
p = host.artifact_path("da8c0173-0199-4930-b314-4637a70ec47e")
xl = pd.ExcelFile(p)
print(xl.sheet_names)
for s in xl.sheet_names:
    d = xl.parse(s, nrows=4)
    print("---", s, d.shape)
    print(list(d.columns))

# ---- cell 2 | session 290d9b4d | 2026-10-27 11:17:29 | env python | status ok
df = xl.parse('new sheet')
print(df.shape)
samples = [c for c in df.columns if c.startswith('2025-')]
print(samples)
print(df[samples].dtypes.unique())
print(df[['Id','EnsemblID','Gene name','Gene stable ID','Transcript type']].head(3).to_string())
print("dup Id:", df['Id'].duplicated().sum(), "| null Id:", df['Id'].isna().sum())
print("missing per col:\n", df.isna().sum()[df.isna().sum()>0])
print("lib sizes:\n", df[samples].sum())

# ---- cell 3 | session 290d9b4d | 2026-10-27 11:17:43 | env python | status ok
import numpy as np
cnt = df.set_index('Id')[samples]
lib = cnt.sum()
# detection
det = (cnt>0).sum()
print("genes detected (>0 counts):\n", det)
print("\ngenes with >=10 counts in >=3 samples:", int(((cnt>=10).sum(axis=1)>=3).sum()))
# top gene share
frac_top = cnt.apply(lambda c: c.sort_values(ascending=False).head(20).sum()/c.sum())
print("\ntop-20 gene share of library:\n", frac_top.round(3))
# CPM / logCPM on filtered
keep = (cnt>=10).sum(axis=1)>=3
cpm = cnt.loc[keep]/lib*1e6
lcpm = np.log2(cpm+1)
print("\nfiltered matrix:", lcpm.shape)
# sample correlation (spearman on logcpm)
corr = lcpm.corr(method='spearman')
print("\nspearman corr, min/max offdiag: %.3f / %.3f" % (corr.values[~np.eye(12,dtype=bool)].min(), corr.values[~np.eye(12,dtype=bool)].max()))
# for each sample, best match
for s in samples:
    o = corr[s].drop(s).sort_values(ascending=False)
    print(f"{s}: best={o.index[0]} ({o.iloc[0]:.4f})  2nd={o.index[1]} ({o.iloc[1]:.4f})")

# ---- cell 5 | session 290d9b4d | 2026-10-27 11:18:38 | env python | status ok
name = df.set_index('Id')['Gene name']
# top expressed genes (mean CPM)
cpm_all = cnt/lib*1e6
top = cpm_all.mean(axis=1).sort_values(ascending=False).head(15)
print("TOP EXPRESSED (mean CPM):")
for g,val in top.items(): print(f"  {name.get(g,'?')!s:12s} {val:9.0f}")

gA = [s for s in samples if s.split('-')[1][:3] in ('328','331','332')]
gB = [s for s in samples if s.split('-')[1][:3] in ('338','341','342')]
print("\nGroup A:", gA, "\nGroup B:", gB)
# collapse technical pairs -> 6 pseudo-samples
pairs = sorted({s[:-1] for s in samples})
coll = pd.DataFrame({p: cnt[[p+'a',p+'b']].sum(axis=1) for p in pairs})
clib = coll.sum(); ccpm = coll/clib*1e6
keep2 = (coll>=10).sum(axis=1)>=3
L = np.log2(ccpm.loc[keep2]+1)
pA=[p for p in pairs if p.split('-')[1] in ('328','331','332')]; pB=[p for p in pairs if p.split('-')[1] in ('338','341','342')]
lfc = L[pB].mean(1)-L[pA].mean(1)
from scipy import stats
t,pv = stats.ttest_ind(L[pB],L[pA],axis=1,equal_var=False)
res = pd.DataFrame({'gene':[name.get(g,'') for g in L.index],'lfc':lfc,'p':pv,
                    'meanA':L[pA].mean(1),'meanB':L[pB].mean(1)})
from statsmodels.stats.multitest import multipletests
res['padj']=multipletests(res['p'],method='fdr_bh')[1]
print(f"\nfiltered genes tested: {len(res)}")
print("padj<0.05:", (res.padj<0.05).sum(), "| padj<0.05 & |lfc|>1:", ((res.padj<0.05)&(res.lfc.abs()>1)).sum())
print("\nTOP 15 up in B:"); print(res[res.padj<0.05].sort_values('lfc',ascending=False).head(15)[['gene','lfc','padj']].to_string())
print("\nTOP 15 up in A:"); print(res[res.padj<0.05].sort_values('lfc').head(15)[['gene','lfc','padj']].to_string())
# within-pair technical sd vs between-group
tech = np.log2(cpm.loc[keep]+1)
wp = np.mean([ (tech[p+'a']-tech[p+'b']).abs().mean() for p in pairs])
print(f"\nmean |logCPM diff| within a/b pair: {wp:.3f}")
print(f"mean |logCPM diff| between groups:  {lfc.abs().mean():.3f}")

# ---- cell 6 | session 290d9b4d | 2026-10-27 11:19:25 | env python | status error
# NOTE: this cell stopped with an error; only the lines before the failing statement ran (they define names used later).
import os, json
os.makedirs('handoff', exist_ok=True)
design = {'2025-328':'Controle1','2025-331':'Controle1','2025-332':'Controle1',
          '2025-338':'Controle2','2025-341':'Controle2','2025-342':'Controle2'}
coll.to_parquet('handoff/collapsed_counts.parquet')
name.to_frame('gene_name').to_parquet('handoff/gene_names.parquet')
json.dump(design, open('handoff/design.json','w'))
print(coll.shape, coll.columns.tolist())
print(coll.sum().to_dict())

# ---- cell 17 | session 290d9b4d | 2026-10-27 11:29:16 | env python | status ok
p2 = host.artifact_path("8b077e07-172e-438b-b42f-a36d6a84f77c")
xl2 = pd.ExcelFile(p2); print(xl2.sheet_names)
df2 = xl2.parse(xl2.sheet_names[0])
s2 = [c for c in df2.columns if str(c).startswith('2025-')]
print(df2.shape); print(s2)
print("dup Id:", df2['Id'].duplicated().sum(), "| null:", df2['Id'].isna().sum())
print("lib sizes:\n", df2[s2].sum().to_string())

# ---- cell 18 | session 290d9b4d | 2026-10-27 11:29:32 | env python | status ok
cnt2 = df2.set_index('Id')[s2]
name2 = df2.set_index('Id')['Gene name']
assert (cnt2[samples] == cnt).all().all(), "control columns differ between files"
lib2 = cnt2.sum(); det2 = (cnt2>0).sum()
cond_of = {'328':'Controle1','331':'Controle1','332':'Controle1',
           '335':'Patient','336':'Patient','337':'Patient',
           '338':'Controle2','341':'Controle2','342':'Controle2'}
cond2 = {s: cond_of[s[5:8]] for s in s2}
mt2 = [g for g in cnt2.index if isinstance(name2.get(g),str) and str(name2.get(g)).startswith('MT-')]
frac2 = cnt2.apply(lambda c: c.sort_values(ascending=False).head(20).sum()/c.sum())
pairs2 = sorted({s[:-1] for s in s2})
coll2 = pd.DataFrame({p: cnt2[[p+'a',p+'b']].sum(axis=1) for p in pairs2})
keep18 = (cnt2>=10).sum(axis=1)>=3
cpm2 = cnt2.loc[keep18]/lib2*1e6; lcpm2 = np.log2(cpm2+1)
corr2 = lcpm2.corr(method='spearman')
qc2 = pd.DataFrame({'library':s2,'condition':[cond2[s] for s in s2],
    'lane':['L001' if s.endswith('a') else 'L002' for s in s2],
    'total_counts':[int(lib2[s]) for s in s2],'genes_detected':[int(det2[s]) for s in s2],
    'top20_gene_share':[round(float(frac2[s]),3) for s in s2],
    'pct_mito':[round(float(cnt2.loc[mt2,s].sum()/lib2[s]*100),2) for s in s2],
    'spearman_to_lane_partner':[round(float(corr2.loc[s,s[:-1]+('b' if s.endswith('a') else 'a')]),4) for s in s2]})
print(qc2[qc2.condition=='Patient'].to_string(index=False))
print("\nall-18 ranges: counts %.1f-%.1fM | detected %d-%d | mito %.2f-%.2f%% | lane r %.4f-%.4f" % (
  lib2.min()/1e6, lib2.max()/1e6, det2.min(), det2.max(), qc2.pct_mito.min(), qc2.pct_mito.max(),
  qc2.spearman_to_lane_partner.min(), qc2.spearman_to_lane_partner.max()))
for s in [x for x in s2 if cond2[x]=='Patient']:
    o = corr2[s].drop(s).sort_values(ascending=False)
    print(f"{s}: best={o.index[0]} ({o.iloc[0]:.4f}) 2nd={o.index[1]} ({o.iloc[1]:.4f})")

# ---- cell 19 | session 290d9b4d | 2026-10-27 11:29:42 | env python | status ok
v2 = lcpm2.var(axis=1).sort_values(ascending=False)
X2 = lcpm2.loc[v2.index[:2000]].T; X2c = X2 - X2.mean(0)
U2,S2,V2t = np.linalg.svd(X2c, full_matrices=False); pcs2 = U2*S2; ev2 = S2**2/(S2**2).sum()
print("var explained PC1-4:", np.round(ev2[:4],3))
for i,s in enumerate(s2): print(f"{s} {cond2[s]:10s} PC1={pcs2[i,0]:+7.2f} PC2={pcs2[i,1]:+7.2f} PC3={pcs2[i,2]:+7.2f}")
for g,n in [('ENSG00000229807','XIST'),('ENSG00000129824','RPS4Y1'),('ENSG00000012817','KDM5D')]:
    if g in cnt2.index:
        c = (cnt2.loc[g]/lib2*1e6).round(1)
        print(n, {k:c[k] for k in ['2025-328a','2025-335a','2025-336a','2025-337a','2025-338a']})
coll2.to_csv('handoff/collapsed_counts18.csv')
name2.to_frame('gene_name').to_csv('handoff/gene_names18.csv')
json.dump({p: cond_of[p[5:8]] for p in pairs2}, open('handoff/design18.json','w'))
print("\ncollapsed:", coll2.shape, list(coll2.columns))

# ============================================================================
# KERNEL 0f302604 (session 290d9b4d, conda env 'rnaseq') -- the cells below ran in one Python process
# ============================================================================

# ---- cell 20 | session 290d9b4d | 2026-10-27 11:30:21 | env rnaseq | status ok <-- TARGET
import pandas as pd, numpy as np, json
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
counts18 = pd.read_csv('handoff/collapsed_counts18.csv', index_col=0)
gn18 = pd.read_csv('handoff/gene_names18.csv', index_col=0)['gene_name']
dsn18 = json.load(open('handoff/design18.json'))
meta18 = pd.DataFrame({'condition':[dsn18[s] for s in counts18.columns]}, index=counts18.columns)
keep18 = counts18.sum(axis=1) >= 10
cts18 = counts18.loc[keep18].T
print("genes:", cts18.shape[1], "samples:", cts18.shape[0]); print(meta18.T.to_string())
dds18 = DeseqDataSet(counts=cts18, metadata=meta18, design="~condition", refit_cooks=True, quiet=True)
dds18.deseq2()
print("size factors:\n", dds18.obs['size_factors'].round(3).to_string())
out = {}
for ref in ['Controle1','Controle2']:
    st = DeseqStats(dds18, contrast=["condition","Patient",ref], quiet=True); st.summary()
    r = st.results_df.copy(); r.insert(0,'gene_name', gn18.reindex(r.index).values)
    r.to_csv(f'deseq2_Patient_vs_{ref}.csv'); out[ref]=r
    s = r[r.padj<0.05]
    print(f"\nPatient vs {ref}: tested {int(r.padj.notna().sum())}, FDR<0.05 {len(s)} "
          f"(up {int((s.log2FoldChange>0).sum())}, down {int((s.log2FoldChange<0).sum())}), "
          f"|LFC|>1 {int((s.log2FoldChange.abs()>1).sum())}")
