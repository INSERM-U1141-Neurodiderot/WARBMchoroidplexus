# A2: Merge of the 3 contrasts + changed/controls-similar flags -> DE_all_genes_symbol_level.csv; Table S2/S3 workbook assembly
# Recovered verbatim from the Claude Science execution log (project proj_4f2940a7e739).
# Target cell(s): session 8039902e cell 751, session 8039902e cell 199
# Automatic backward slice: only the cells that define names or write files needed by the targets are kept, in execution order.
# Each KERNEL block started from a fresh Python process; run the blocks in order.
# host.artifact_path('<version_id>') works only inside Claude Science; elsewhere replace it with the path to the file listed below.
# Artifact versions referenced:
#   f7b980ab-5494-40fd-b97e-0b34df501cbf  ->  diffanaresultsannotation_deseq2_Experiment1-normalisation_rawPooledCountMatrix.xlsx

# ============================================================================
# KERNEL e58ea8e7 (session 8039902e, conda env 'python') -- the cells below ran in one Python process
# ============================================================================

# ---- cell 196 | session 8039902e | 2026-11-05 09:59:11 | env python | status ok

import pandas as pd
arts=host.artifacts()['artifacts']; vid={}
for a in arts: vid.setdefault(a['filename'],a['latest_version_id'])
g=pd.read_csv(host.artifact_path(vid['secretion_modes_gsea.csv'])); print(g.columns.tolist())
print(g[g.astype(str).apply(lambda c:c.str.contains('xocyst')).any(axis=1)].to_string())
s=pd.read_csv(host.artifact_path(vid['secretion_modes_genes.csv']))
print(s[s.module.str.contains('xocyst')][['gene','baseMean','lfc1','padj1','lfc2','padj2','lfcC','padjC','status']].round(3).to_string())

# ---- cell 198 | session 8039902e | 2026-11-05 10:13:40 | env python | status ok

import os, numpy as np
def X(fn): return pd.ExcelFile(host.artifact_path(vid[fn]))
cmap={'Patient vs Controle1':'Patient vs Ctrl1','Patient vs Controle2':'Patient vs Ctrl2','Controle1 vs Controle2':'Ctrl1 vs Ctrl2',
      'PvsC1':'Patient vs Ctrl1','PvsC2':'Patient vs Ctrl2','C1vsC2':'Ctrl1 vs Ctrl2'}
rows=[]
def add3(df,theme,modcol='module',concol='contrast'):
    for r in df.itertuples():
        rows.append(dict(theme=theme,module=getattr(r,modcol),comparison=cmap.get(getattr(r,concol),getattr(r,concol)),n_genes=getattr(r,'size',np.nan),NES=r.NES,FDR=r.FDR))
def addcs(df,theme,ncol):
    for r in df.itertuples():
        rows.append(dict(theme=theme,module=r.module,comparison='Patient, control-stable genes',n_genes=getattr(r,ncol),NES=r.NES,FDR=r.FDR))
for fn,theme,s3,scs,ncol in [('development_results.xlsx','Proliferation and development','GSEA_modules_3_contrasts','GSEA_control_stable','n_control_stable_genes'),
                              ('trafficking_results.xlsx','Intracellular trafficking and autophagy','GSEA_modules_3_contrasts','GSEA_control_stable','n_control_stable_genes'),
                              ('primary_cilia_results.xlsx','Primary cilium','GSEA_3_contrasts','GSEA_control_stable',None)]:
    xf=X(fn); a=xf.parse(s3); b=xf.parse(scs)
    print(fn, a.columns.tolist(), b.columns.tolist())
    add3(a,theme); addcs(b,theme,ncol or [c for c in b.columns if 'n_' in c][0])
mm=X('metabolic_modules_results.xlsx').parse('GSEA_modules'); print(mm.columns.tolist())

# ---- cell 199 | session 8039902e | 2026-11-05 10:14:00 | env python | status ok <-- TARGET

print(mm.contrast.unique())
add3(mm,'Energy and lipid metabolism')
mcs=X('metabolic_control_stable_results.xlsx').parse('module_GSEA_control_stable'); addcs(mcs,'Energy and lipid metabolism','n_control_stable_genes')
sg=pd.read_csv(host.artifact_path(vid['secretion_modes_gsea.csv'])); print(sg.contrast.unique())
for r in sg.itertuples():
    rows.append(dict(theme='Secretion modes',module=r.Term,comparison=cmap.get(r.contrast,r.contrast) if r.contrast!='patient, control-stable genes' else 'Patient, control-stable genes',n_genes=r.size,NES=r.NES,FDR=r.FDR))
R=pd.DataFrame(rows)
R['comparison']=R.comparison.replace({'Patient vs Controle1':'Patient vs Ctrl1'})
print(R.comparison.value_counts().to_dict())
W=R.pivot_table(index=['theme','module'],columns='comparison',values=['NES','FDR'],aggfunc='first')
order=['Patient vs Ctrl1','Patient vs Ctrl2','Ctrl1 vs Ctrl2','Patient, control-stable genes']
W=W.reindex(columns=pd.MultiIndex.from_product([['NES','FDR'],order]))
W.columns=[f'{a} | {b}' for a,b in W.columns]; W=W.reset_index().round(4)
print(W[W.module.str.contains('NOTCH')].T)
# write v2 of Table S2
src=host.artifact_path([a['latest_version_id'] for a in arts if a['filename']=='revised-nov-4th.zip'][0])
import zipfile
z=zipfile.ZipFile(src); name=[n for n in z.namelist() if 'Table S2' in n][0]; open('t2_old.xlsx','wb').write(z.read(name))
old=pd.ExcelFile('t2_old.xlsx'); out='Additional file 9 - Table S2 (v2).xlsx'
with pd.ExcelWriter(out) as w:
    for s in old.sheet_names:
        df=old.parse(s)
        if s=='README':
            df=pd.concat([df,pd.DataFrame({'item':['GSEA results'],'definition':['Sheet "GSEA results": NES and Benjamini–Hochberg FDR of each module in each DESeq2 comparison (Patient vs Ctrl1, Patient vs Ctrl2, Ctrl1 vs Ctrl2) and restricted to the 10,180 control-stable genes. FDR was computed across the modules of each theme.']})])
        df.to_excel(w,sheet_name=s,index=False)
    W.to_excel(w,sheet_name='GSEA results',index=False)
print(old.sheet_names, W.shape)

# ============================================================================
# KERNEL ffb25c6a (session 8039902e, conda env 'rnaseq') -- the cells below ran in one Python process
# ============================================================================

# ---- cell 737 | session 8039902e | 2026-11-21 13:25:39 | env rnaseq | status ok
import pandas as pd, numpy as np, pydeseq2, os
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
print(pydeseq2.__version__)
raw=pd.read_excel(host.artifact_path('f7b980ab-5494-40fd-b97e-0b34df501cbf'))
print(raw.shape, raw.columns.tolist()[:16])

# ---- cell 738 | session 8039902e | 2026-11-21 13:28:41 | env rnaseq | status ok
S=['Control-cell-line1_1','Control-cell-line1_4','Control-cell-line1_5','Control-cell-line2_1','Control-cell-line2_4','Control-cell-line2_5','Patient-cells_3','Patient-cells_4','Patient-cells_5']
cnt=raw.set_index('Id')[S].round().astype(int); cnt=cnt[cnt.sum(axis=1)>=10]
meta=pd.DataFrame({'condition':['C1']*3+['C2']*3+['P']*3},index=S)
dds=DeseqDataSet(counts=cnt.T,metadata=meta,design='~condition',quiet=True); dds.deseq2()
res={}
for name,(a,b) in {'PvsC1':('P','C1'),'PvsC2':('P','C2'),'C1vsC2':('C1','C2')}.items():
    st=DeseqStats(dds,contrast=['condition',a,b],quiet=True); st.summary(); res[name]=st.results_df
ann=raw.set_index('Id')[['Gene name','EnsemblID']]
de=pd.concat({k:v[['baseMean','log2FoldChange','stat','padj']] for k,v in res.items()},axis=1)
de.columns=[f'{b}_{a}' for a,b in de.columns]; de=de.join(ann)
for g_,(e1,e2) in {'IL33':(-6.462,-6.922),'CD14':(3.126,3.552),'NFKB1':(0.400,0.495),'HAS1':(-4.680,-4.360)}.items():
    r_=de[de['Gene name']==g_].iloc[0]; print(g_, round(r_['log2FoldChange_PvsC1'],3), round(r_['log2FoldChange_PvsC2'],3),'expected',e1,e2)
print(len(cnt))

# ---- cell 739 | session 8039902e | 2026-11-21 13:29:03 | env rnaseq | status error
# NOTE: this cell stopped with an error; only the lines before the failing statement ran (they define names used later).
g=de.dropna(subset=['Gene name']).copy(); g=g.sort_values('baseMean_PvsC1',ascending=False).drop_duplicates('Gene name').set_index('Gene name')
g['changed']=(g.padj_PvsC1<0.05)&(g.padj_PvsC2<0.05)&(np.sign(g.log2FoldChange_PvsC1)==np.sign(g.log2FoldChange_PvsC2))
g['controls_similar']=((g.padj_C1vsC2>=0.05)|g.padj_C1vsC2.isna())&(g.log2FoldChange_C1vsC2.abs()<0.5)
g['keep']=g.changed&g.controls_similar
g['mean_stat']=(g.stat_PvsC1+g.stat_PvsC2)/2
g['mean_lfc']=(g.log2FoldChange_PvsC1+g.log2FoldChange_PvsC2)/2
cs=g[g.controls_similar&g.stat_PvsC1.notna()&g.stat_PvsC2.notna()]
print(len(g), g.changed.sum(), g.keep.sum(), len(cs))
os.makedirs('h',exist_ok=True); g.to_parquet('h/de_gene_level.parquet')

# ---- cell 741 | session 8039902e | 2026-11-21 13:29:43 | env rnaseq | status ok
g.to_csv('h/de_gene_level.csv')
import requests
base='https://panelapp.genomicsengland.co.uk/api/v1/panels/'
try:
    r=requests.get(base,params={'page':1},timeout=30); print(r.status_code, r.json().get('count'))
except Exception as ex: print('fail',ex)

# ---- cell 743 | session 8039902e | 2026-11-21 13:30:30 | env rnaseq | status ok
sel={398:'Inborn errors of immunity (PID/IEI)',1075:'Autoinflammatory disorders',474:'Neurodegenerative disorders, adult onset',568:'Hereditary spastic paraplegia, childhood onset',
     85:'Hereditary neuropathy',488:'Hereditary ataxia, childhood onset',263:'ALS / motor neuron disease',265:'Early-onset dementia (FTD, prion)',39:'Parkinson disease & complex parkinsonism',
     526:'Neuronal ceroid lipofuscinosis',529:'Lysosomal storage disorder',579:'Leukodystrophy, adult onset'}
PG={}; PV={}
for pid,nm in sel.items():
    j=requests.get(f'{base}{pid}/',timeout=60).json()
    PG[nm]=sorted({x['gene_data']['gene_symbol'] for x in j['genes'] if str(x.get('confidence_level'))=='3'}); PV[nm]=(pid,j['version'])
for nm,gl in PG.items(): print(nm, PV[nm], len(gl))
import json; json.dump({'genes':PG,'versions':PV},open('h/panelapp_green.json','w'))

# ---- cell 746 | session 8039902e | 2026-11-21 13:34:06 | env rnaseq | status ok
def bh(p):
    p=np.asarray(p,float); out=np.full_like(p,np.nan); m=~np.isnan(p); pv=p[m]; n_=len(pv)
    if n_: o=np.argsort(pv); r=pv[o]*n_/np.arange(1,n_+1); r=np.minimum.accumulate(r[::-1])[::-1]; q=np.empty(n_); q[o]=np.minimum(r,1); out[m]=q
    return out
src=_ih[-2] if '_ih' in globals() else None
exec(src.replace('from statsmodels.stats.multitest import multipletests\n','')) if src else print('no history')

# ---- cell 747 | session 8039902e | 2026-11-21 13:34:41 | env rnaseq | status ok
import json
from scipy.stats import hypergeom
PGj=json.load(open('h/panelapp_green.json')); PG=PGj['genes']; MS=json.load(open('h/msigdb_sets.json'))
for gname in ['RAB3GAP1','RAB3GAP2','RAB18','TBC1D20']: print(gname,[k for k,v in PG.items() if gname in v])
neuro_panels=[k for k in PG if k not in ('Inborn errors of immunity (PID/IEI)','Autoinflammatory disorders')]
NEURO=set().union(*[set(PG[k]) for k in neuro_panels]); IEI=set(PG['Inborn errors of immunity (PID/IEI)'])|set(PG['Autoinflammatory disorders'])
INTER=sorted(IEI&NEURO); print('IEI∩neuro',len(INTER), INTER)
cur_neuro={
 'ER shaping (HSP / RAB18–RAB3GAP axis)':['ATL1','ATL2','ATL3','REEP1','REEP2','REEP5','RTN1','RTN2','RTN3','RTN4','SPAST','ZFYVE27','ARL6IP1','LNPK','TMEM33','CKAP4','RAB10','RAB18','RAB3GAP1','RAB3GAP2','TBC1D20'],
 'Mitophagy':['PINK1','PRKN','OPTN','TBK1','SQSTM1','CALCOCO2','NBR1','FUNDC1','BNIP3','BNIP3L','PHB2','FKBP8','TAX1BP1','ULK1','MFN2','VPS13D'],
 'Autophagy core':['ATG2A','ATG2B','ATG3','ATG4B','ATG5','ATG7','ATG9A','ATG12','ATG13','ATG14','ATG16L1','BECN1','PIK3C3','ULK1','WIPI2','WDR45','EPG5','TECPR2','SNX14','RB1CC1'],
 'Axonal transport & neurofilaments':['KIF1A','KIF1B','KIF1C','KIF5A','KIF5B','KIF5C','DYNC1H1','DCTN1','BICD2','HAP1','HTT','NEFL','NEFM','NEFH','PRPH','MAPT','TUBA4A','SPG11','ZFYVE26','AP4B1','AP4E1','AP4M1','AP4S1'],
 'Lipid metabolism HSP genes':['DDHD1','DDHD2','PNPLA6','CYP7B1','CYP2U1','B4GALNT1','FA2H','ERLIN1','ERLIN2','BSCL2','SPART','GBA2','PLA2G6','ELOVL4','ELOVL1','ABHD16A','ACER3'],
}
cur_inter={
 'cGAS–STING–TBK1 axis':['CGAS','STING1','TBK1','IRF3','IRF7','OPTN','SQSTM1','TREX1','DNASE2','C9orf72','IFNAR1','IFNAR2','ISG15','MX1','IFIT1','IFIT3','OAS1','IFI44L','RSAD2'],
 'Complement – synapse elimination':['C1QA','C1QB','C1QC','C1R','C1S','C3','C4A','C4B','CFH','CFD','CFB','C5AR1','C3AR1','ITGAM','ITGB2','CD55','CD59','SERPING1','CR1'],
 'Microglial AD-risk / TREM2–APOE axis':['TREM2','TYROBP','APOE','CLU','ABCA7','PLCG2','INPP5D','SORL1','BIN1','PICALM','CD33','MS4A6A','SPI1','ABI3','CD2AP','PTK2B','ADAM10','ACE','GRN','TMEM106B'],
 'Inflammasome – neurodegeneration':['NLRP3','PYCARD','CASP1','CASP4','IL1B','IL18','GSDMD','NEK7','P2RX7','TXNIP','NLRP1','AIM2'],
 'Alarmins & glial activation cues':['IL33','IL1RL1','HMGB1','S100A8','S100A9','IL1A','TNF','IL6','CXCL10','CCL2','LCN2','C3','SERPINA3','CHI3L1'],
 'Antigen presentation (MHC-II, CIITA)':['CIITA','HLA-DRA','HLA-DRB1','HLA-DPA1','HLA-DPB1','HLA-DQA1','HLA-DQB1','HLA-DMA','HLA-DMB','CD74','CTSS'],
}
uni=g.index[g.stat_PvsC1.notna()&g.stat_PvsC2.notna()]
cs_rank=cs['mean_stat'].sort_values(ascending=False)
names=cs_rank.index.values; w_=np.abs(cs_rank.values); N=len(names); pos={x:i for i,x in enumerate(names)}
rng=np.random.default_rng(7)
def es(idx):
    hit=np.zeros(N,bool); hit[idx]=True
    wh=np.where(hit,w_,0); ph=np.cumsum(wh)/wh.sum(); pm=np.cumsum(~hit)/(N-len(idx)); d=ph-pm
    return d[np.argmax(np.abs(d))]
nullcache={}
def gsea(genes,B=5000,minsize=5):
    idx=np.array([pos[x] for x in set(genes) if x in pos],int)
    if len(idx)<minsize: return dict(size=len(idx),NES=np.nan,pval=np.nan)
    e=es(idx); k=len(idx)
    if k not in nullcache: nullcache[k]=np.array([es(rng.choice(N,k,replace=False)) for _ in range(B)])
    nl=nullcache[k]; pnl=nl[nl>=0]; nnl=nl[nl<0]
    if e>=0: nes=e/pnl.mean(); p=(np.sum(pnl>=e)+1)/(len(pnl)+1)
    else: nes=-e/nnl.mean(); p=(np.sum(nnl<=e)+1)/(len(nnl)+1)
    return dict(size=k,NES=nes,pval=p)
U=set(uni); Npop=len(U); nk=int(g.loc[uni,'keep'].sum())
def ora(genes):
    gs=sorted(set(genes)&U); K=len(gs); kk=g.loc[gs,'keep']; x=int(kk.sum()); up=int((kk&(g.loc[gs,'mean_lfc']>0)).sum())
    return dict(n_panel=len(set(genes)),n_tested=K,n_changed=x,n_up=up,n_down=x-up,expected=round(K*nk/Npop,1),ORA_p=hypergeom.sf(x-1,Npop,K,nk) if K else np.nan)
print(Npop,nk,N)

# ---- cell 748 | session 8039902e | 2026-11-21 13:37:21 | env rnaseq | status ok
import time; t0=time.time()
ms_neuro=[k for k in MS if any(s in k for s in ['ALZHEIMER','PARKINSON','HUNTINGTON','AMYOTROPHIC','PRION','LYSOSOME','AUTOPHAGY','OXIDATIVE_PHOSPHORYLATION','NEURON_APOPTOTIC','AXO_DENDRITIC','NEURON_PROJECTION_MAINTENANCE','MITOPHAGY','AGGREPHAGY','ENDOPLASMIC_RETICULUM','PROTEASOME','OXIDATIVE_STRESS','AMYLOID'])]
ms_imm=[k for k in MS if k not in ms_neuro]
print(len(ms_neuro),len(ms_imm),ms_imm)
def run(family,sets,src):
    rows=[]
    for nm,gl in sets.items():
        d1=gsea(gl); d2=ora(gl); rows.append(dict(family=family,source=src.get(nm,'') if isinstance(src,dict) else src,gene_set=nm,**d2,GSEA_size=d1['size'],NES=d1['NES'],GSEA_p=d1['pval']))
    df=pd.DataFrame(rows); df['ORA_FDR']=bh(df.ORA_p); df['GSEA_FDR']=bh(df.GSEA_p); return df
panelsets={**{k:PG[k] for k in neuro_panels}}
immpanels={'Inborn errors of immunity (PID/IEI)':PG['Inborn errors of immunity (PID/IEI)'],'Autoinflammatory disorders':PG['Autoinflammatory disorders'],'IEI genes that also cause neurodegeneration':INTER}
src_p={k:f'PanelApp {PGj["versions"][k][0]} v{PGj["versions"][k][1]} (green)' for k in PG}; src_p['IEI genes that also cause neurodegeneration']='PanelApp IEI ∩ neurodegeneration panels'
T_neuro_p=run('Neurodegeneration disease-gene panels',panelsets,src_p)
T_neuro_m=pd.concat([run('Neurodegeneration mechanisms (curated)',cur_neuro,'curated'),run('Neurodegeneration mechanisms (MSigDB)',{k:MS[k] for k in ms_neuro},'MSigDB 2026.1 (msigdbr 26.1.1)')])
T_imm_p=run('Immune disease-gene panels',immpanels,src_p)
T_imm_m=pd.concat([run('Immune–neurodegeneration interface (curated)',cur_inter,'curated'),run('Immune–neurodegeneration interface (MSigDB)',{k:MS[k] for k in ms_imm},'MSigDB 2026.1 (msigdbr 26.1.1)')])
print(round(time.time()-t0))
pd.set_option('display.width',250); pd.set_option('display.max_colwidth',48)
for T in (T_neuro_p,T_imm_p,T_neuro_m,T_imm_m): print(T[['gene_set','n_tested','n_changed','n_up','n_down','expected','ORA_FDR','GSEA_size','NES','GSEA_FDR']].round(3).to_string(index=False)); print()

# ---- cell 749 | session 8039902e | 2026-11-21 13:37:56 | env rnaseq | status ok
phen={}
for pid,nm in [(398,'IEI'),(1075,'Autoinflammatory'),(474,'Neurodeg adult'),(39,'Parkinson'),(529,'LSD'),(526,'NCL'),(265,'Dementia'),(568,'HSP'),(85,'Neuropathy'),(488,'Ataxia'),(263,'ALS'),(579,'Leukodystrophy')]:
    j=requests.get(f'{base}{pid}/',timeout=60).json()
    for x in j['genes']:
        if str(x.get('confidence_level'))=='3':
            phen.setdefault(x['gene_data']['gene_symbol'],{}).setdefault(nm,'; '.join(p for p in x.get('phenotypes',[])[:2]))
cols=['baseMean_PvsC1','log2FoldChange_PvsC1','padj_PvsC1','log2FoldChange_PvsC2','padj_PvsC2','log2FoldChange_C1vsC2','padj_C1vsC2','changed','controls_similar','keep','mean_lfc']
def genetab(gl,label):
    gs=sorted(set(gl)&U); t=g.loc[gs,cols].copy(); t.insert(0,'gene',t.index); t.insert(1,'set',label); return t
iei_ch=genetab(PG['Inborn errors of immunity (PID/IEI)'],'IEI'); iei_ch=iei_ch[iei_ch.keep].copy()
iei_ch['IEI_phenotype']=[phen.get(x,{}).get('IEI','') for x in iei_ch.gene]
iei_ch['also_neuro_panel']=[', '.join(k for k in phen.get(x,{}) if k not in ('IEI','Autoinflammatory')) for x in iei_ch.gene]
print(len(iei_ch)); print(iei_ch.sort_values('mean_lfc')[['gene','mean_lfc','log2FoldChange_C1vsC2','IEI_phenotype','also_neuro_panel']].round(2).to_string(index=False)[:6000])
os.makedirs('h',exist_ok=True); json.dump(phen,open('h/phen.json','w'))

# ---- cell 750 | session 8039902e | 2026-11-21 13:38:23 | env rnaseq | status ok
neu_rows=[]
for k in neuro_panels:
    t=genetab(PG[k],k); t=t[t.keep]; neu_rows.append(t)
NT=pd.concat(neu_rows)
agg=NT.groupby('gene').agg(panels=('set',lambda s:'; '.join(s)),mean_lfc=('mean_lfc','first'),C1vC2=('log2FoldChange_C1vsC2','first'),base=('baseMean_PvsC1','first')).sort_values('mean_lfc')
print(len(agg)); print(agg.round(2).to_string()[:7000])
print('IEI changed |lfc|>=0.5:',(iei_ch.mean_lfc.abs()>=0.5).sum())

# ---- cell 751 | session 8039902e | 2026-11-21 13:38:53 | env rnaseq | status ok <-- TARGET
od='h/out'; os.makedirs(od,exist_ok=True)
ren={'baseMean_PvsC1':'baseMean','log2FoldChange_PvsC1':'log2FC_Patient_vs_Ctrl1','padj_PvsC1':'padj_Patient_vs_Ctrl1','log2FoldChange_PvsC2':'log2FC_Patient_vs_Ctrl2','padj_PvsC2':'padj_Patient_vs_Ctrl2','log2FoldChange_C1vsC2':'log2FC_Ctrl1_vs_Ctrl2','padj_C1vsC2':'padj_Ctrl1_vs_Ctrl2','changed':'changed_vs_both_controls','controls_similar':'control_lines_similar','keep':'changed_and_controls_similar','mean_lfc':'patient_mean_log2FC'}
def modgenes(sets):
    return pd.concat([genetab(v,k) for k,v in sets.items()]).rename(columns=ren)
def defs(d,src): return pd.DataFrame([dict(gene_set=k,source=src.get(k,'') if isinstance(src,dict) else src,n_genes=len(set(v)),genes=', '.join(sorted(set(v)))) for k,v in d.items()])
colsT=['family','source','gene_set','n_panel','n_tested','n_changed','n_up','n_down','expected','ORA_p','ORA_FDR','GSEA_size','NES','GSEA_p','GSEA_FDR']
fa=os.path.join(od,'Collab_A_immune-neurodegeneration_261121.xlsx')
with pd.ExcelWriter(fa) as w:
    T_imm_p[colsT].to_excel(w,'Panel_enrichment',index=False); T_imm_m[colsT].to_excel(w,'Module_GSEA',index=False)
    iei_ch.rename(columns=ren).sort_values('patient_mean_log2FC').to_excel(w,'IEI_genes_changed',index=False)
    genetab(INTER,'IEI ∩ neurodegeneration').rename(columns=ren).to_excel(w,'IEI_neurodeg_overlap_genes',index=False)
    modgenes(cur_inter).to_excel(w,'Interface_module_genes',index=False)
    pd.concat([defs(immpanels,src_p),defs(cur_inter,'curated'),defs({k:MS[k] for k in ms_imm},'MSigDB 2026.1')]).to_excel(w,'Gene_set_definitions',index=False)
fb=os.path.join(od,'Collab_B_neurodegeneration_261121.xlsx')
NTo=NT.rename(columns=ren).merge(agg[['panels']],left_on='gene',right_index=True).drop(columns='set').drop_duplicates('gene').sort_values('patient_mean_log2FC')
with pd.ExcelWriter(fb) as w:
    T_neuro_p[colsT].to_excel(w,'Panel_enrichment',index=False); T_neuro_m[colsT].to_excel(w,'Module_GSEA',index=False)
    NTo.to_excel(w,'Panel_genes_changed',index=False)
    modgenes(cur_neuro).to_excel(w,'Mechanism_module_genes',index=False)
    pd.concat([defs(panelsets,src_p),defs(cur_neuro,'curated'),defs({k:MS[k] for k in ms_neuro},'MSigDB 2026.1')]).to_excel(w,'Gene_set_definitions',index=False)
g.rename(columns=ren).to_csv(os.path.join(od,'DE_all_genes_symbol_level.csv'))
print(os.listdir(od), len(NTo))
