"""Additional file 12 - Supplementary Figure 6a-b: RAB18 BioID interactors (Kiss et al. 2023,
J Biol Chem, Supplementary Table mmc3) versus the patient transcriptome.

Article (manuscript 261128): Additional file 13 - Fig. S8a-b (Additional file 12 - Fig. S6 in
earlier drafts).

Source: script-ca0267d7. Inputs: DESeq2 tables + data/external/Kiss2023_JBC_mmc3.xlsx.
Output: results/figures/figS_RAB18_interactors_vs_transcriptome.svg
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
from matplotlib.colors import TwoSlopeNorm
from scipy.stats import false_discovery_control

mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':7,'axes.titlesize':8,'axes.labelsize':7,'xtick.labelsize':6,'ytick.labelsize':6,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})

CU,CD='#b2182b','#2166ac'

r={k:pd.read_csv(v) for k,v in {'PvsC1':DESEQ['PvsC1'],'PvsC2':DESEQ['PvsC2'],'C1vsC2':DESEQ['C1vsC2']}.items()}

def bg(d):
    d=d.dropna(subset=['gene_name'])
    return d.loc[d.groupby('gene_name')['baseMean'].idxmax()].set_index('gene_name')

G={k:bg(d) for k,d in r.items()}
allg=set(G['PvsC1'].index)
cols=['PvsC1','PvsC2','C1vsC2']

m=G['PvsC1'][['stat']].join(G['PvsC2'][['stat']],lsuffix='1',rsuffix='2').join(G['C1vsC2'][['log2FoldChange','padj']])
U=m[((m.padj>=0.05)|m.padj.isna())&(m.log2FoldChange.abs()<0.5)&m.stat1.notna()&m.stat2.notna()]

xk=pd.ExcelFile(EXTERNAL / 'Kiss2023_JBC_mmc3.xlsx')
kt=xk.parse('Sheet1',header=1)
kt.columns=[str(c).strip() for c in kt.columns]
kt=kt.dropna(subset=['Gene'])
for c in ['Mean RAB3GAP Ratio','Mean TRAPPII Ratio']:
    kt[c]=pd.to_numeric(kt[c],errors='coerce')

alias={'SPG20':'SPART','MARC2':'MTARC2','MARC1':'MTARC1','C10orf76':'ARMH3','FAM21A':'WASHC2A','FAM21C':'WASHC2C','KIAA0196':'WASHC5','TMEM110':'STIMATE','C7orf43':'TRAPPC14','KIAA1715':'LNPK'}
kt['g']=kt.Gene.astype(str).str.split(';').str[0].str.strip().map(lambda g: alias.get(g,g))
kt['inData']=kt.g.isin(allg)

def gstat(g):
    a_,b_=G['PvsC1'].loc[g],G['PvsC2'].loc[g]
    lc=G['C1vsC2'].log2FoldChange.get(g,np.nan)
    pc=G['C1vsC2'].padj.get(g,np.nan)
    ps=(a_.padj<0.05)&(b_.padj<0.05)&(np.sign(a_.log2FoldChange)==np.sign(b_.log2FoldChange))
    cs=(not (pc<0.05)) and (abs(lc)<0.5 if not np.isnan(lc) else False)
    return pd.Series(dict(baseMean=a_.baseMean,lfc1=a_.log2FoldChange,padj1=a_.padj,lfc2=b_.log2FoldChange,padj2=b_.padj,lfcC=lc,padjC=pc,
                          status='kept' if ps and cs else 'ctrl_differ' if ps else 'ns'))

K=kt[kt.inData].copy().reset_index(drop=True)
K=pd.concat([K,K.g.apply(gstat)],axis=1)
K['mfc']=(K.lfc1+K.lfc2)/2
K['RAB3GAP_dep']=K['Mean RAB3GAP Ratio']<=0.5
K['TRAPPII_dep']=K['Mean TRAPPII Ratio']<=0.5
K['class']=np.select([K.RAB3GAP_dep&~K.TRAPPII_dep,K.RAB3GAP_dep&K.TRAPPII_dep,~K.RAB3GAP_dep&K.TRAPPII_dep],['RAB3GAP-dependent','both GEFs','TRAPPII-dependent'],'GEF-independent')

K['x']=np.log2(K['Mean RAB3GAP Ratio'].clip(lower=0.004))
f,(ax,ab)=plt.subplots(1,2,figsize=(7.4,4.2),gridspec_kw=dict(width_ratios=[1.35,1],wspace=0.45))
ax.axvspan(-8.2,-1,color='0.93',zorder=0)
for st,sz,z in (('ns',9,1),('ctrl_differ',12,2),('kept',15,3)):
    s_=K[K.status==st]
    c=np.where(s_.mfc>0,CU,CD) if st=='kept' else ('#9e9e9e' if st=='ctrl_differ' else '#d0d0d0')
    ax.scatter(s_.x,s_.mfc.clip(-3.2,3.2),s=sz,c=c,edgecolors='k' if st=='kept' else 'none',lw=0.3,zorder=z,
               label={'kept':'changed vs both controls, controls agree','ctrl_differ':'changed vs both controls, Ctrl1 ≠ Ctrl2','ns':'not changed vs both controls'}[st])
ax.axhline(0,color='0.5',lw=0.5); ax.axvline(-1,color='0.5',lw=0.6,ls='--')
ax.set_xlim(-8.6,4.2); ax.set_ylim(-3.4,3.4)
ax.set_xticks([-8,-6,-4,-2,-1,0,2,4]); ax.set_xticklabels(['≤1/256','1/64','1/16','1/4','1/2','1','4','16'])
ax.set_xlabel('RAB18 proximity, RAB3GAP-null / wild type\n(BioID ratio, Kiss et al. 2023)')
ax.set_ylabel('patient mRNA, mean log2FC vs both controls')
ax.set_title('527 RAB18 interactors',loc='left')
ax.text(-8.4,3.2,'RAB3GAP-dependent\n(ratio ≤ 0.5)',fontsize=6,color='0.35',va='top')
ax.legend(loc='lower right',frameon=False,fontsize=5.5)
dep=K[K.RAB3GAP_dep].sort_values('Mean RAB3GAP Ratio').reset_index(drop=True)
yb=np.arange(len(dep))[::-1]
for i,rw in dep.iterrows():
    c=(CU if rw.mfc>0 else CD) if rw.status!='ns' else '0.6'
    ab.plot([0,rw.mfc],[yb[i],yb[i]],color='0.75',lw=0.8); ab.scatter(rw.mfc,yb[i],s=20,facecolors=c if rw.status=='kept' else ('white' if rw.status=='ctrl_differ' else '0.75'),edgecolors=c,lw=0.8,zorder=3)
ab.axvline(0,color='0.4',lw=0.6); ab.set_xlim(-1.6,1.6)
ab.set_yticks(yb); ab.set_yticklabels([f'{g}' for g in dep.g],fontstyle='italic',fontsize=5.8)
for i,rw in dep.iterrows(): ab.text(1.62,yb[i],f"{rw['Mean RAB3GAP Ratio']:.2f}",fontsize=5.3,va='center',color='0.35')
ab.text(1.62,len(dep)-0.2,'BioID\nratio',fontsize=5.5,va='bottom',color='0.35')
ab.set_xlabel('patient mRNA, mean log2FC')
ab.set_title(f'RAB3GAP-dependent interactors: {(dep.status=="kept").sum()} of {len(dep)} changed',loc='left')
for a,l in ((ax,'a'),(ab,'b')): a.text(-0.02,1.02,l,transform=a.transAxes,ha='right',va='bottom',fontsize=10,weight='bold')

for t in ab.texts:
    if t.get_text().startswith('BioID'): t.set_position((1.62,-1.0)); t.set_va('top'); t.set_text('BioID ratio')
ab.set_title('RAB3GAP-dependent interactors:\n5 of 27 changed in patient',loc='left')

f.savefig(out('figS_RAB18_interactors_vs_transcriptome.svg'),bbox_inches='tight')
