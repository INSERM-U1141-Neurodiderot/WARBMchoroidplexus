# B2: Fig. 2e final gene set: 8 Hedgehog + 7 cilium-machinery genes with status column -> fig3e_hedgehog_readout.svg
# Recovered verbatim from the Claude Science execution log (project proj_4f2940a7e739).
# Target cell(s): session 07c51fcf cell 95
# Automatic backward slice: only the cells that define names or write files needed by the targets are kept, in execution order.
# Each KERNEL block started from a fresh Python process; run the blocks in order.
# host.artifact_path('<version_id>') works only inside Claude Science; elsewhere replace it with the path to the file listed below.
# Artifact versions referenced:
#   405cc89d-b981-4995-91a0-7ad6a110ab31  ->  Truchon-et-al_261029.docx
#   47636919-2186-465c-9c6a-227e1de92e1f  ->  deseq2_Patient_vs_Controle2.csv
#   87fb0f11-91e9-417a-95cc-a9fcdf4f49a4  ->  deseq2_Patient_vs_Controle1.csv
#   8b077e07-172e-438b-b42f-a36d6a84f77c  ->  diffanaresultsannotation_deseq2_Experiment1-normalisation_rawCountMatrix.xlsx
#   ebcf23e8-39b7-47dd-b6dd-1033c63f427a  ->  deseq2_Controle1_vs_Controle2.csv

# ============================================================================
# KERNEL 137b8d8b (session 07c51fcf, conda env 'rnaseq') -- the cells below ran in one Python process
# ============================================================================

# ---- cell 83 | session 07c51fcf | 2026-11-01 20:44:16 | env rnaseq | status ok
import docx, os, re, json
p=host.artifact_path('405cc89d-b981-4995-91a0-7ad6a110ab31')
D=docx.Document(p)
os.makedirs('ms',exist_ok=True)
lines=[]
for i,para in enumerate(D.paragraphs):
    t=para.text.strip()
    if t: lines.append(f"[{i}|{para.style.name}] {t}")
open('ms/truchon_paras.txt','w',encoding='utf8').write('\n'.join(lines))
print(len(D.paragraphs), len(lines), len(D.tables), len(D.inline_shapes), sum(len(l) for l in lines))
print('\n'.join(l[:160] for l in lines[:60]))

# ---- cell 87 | session 07c51fcf | 2026-11-01 20:46:13 | env rnaseq | status ok
import pandas as pd, numpy as np
r={k:pd.read_csv(host.artifact_path(v)) for k,v in {'PvsC1':'87fb0f11-91e9-417a-95cc-a9fcdf4f49a4','PvsC2':'47636919-2186-465c-9c6a-227e1de92e1f','C1vsC2':'ebcf23e8-39b7-47dd-b6dd-1033c63f427a'}.items()}
def bg(d): d=d.dropna(subset=['gene_name']); return d.loc[d.groupby('gene_name')['baseMean'].idxmax()].set_index('gene_name')
G={k:bg(d) for k,d in r.items()}
cols=['PvsC1','PvsC2','C1vsC2']
sig={c:(r[c].padj<0.05).sum() for c in cols}; tested={c:r[c].padj.notna().sum() for c in cols}
a,b=r['PvsC1'].set_index('Id'),r['PvsC2'].set_index('Id')
both=(a.padj<0.05)&(b.padj.reindex(a.index)<0.05); conc=both&(np.sign(a.log2FoldChange)==np.sign(b.log2FoldChange.reindex(a.index)))
print(sig,tested,both.sum(),conc.sum(),(conc&(a.log2FoldChange>0)).sum(),(conc&(a.log2FoldChange<0)).sum())
genes=['RAB3GAP1','RAB3GAP2','RAB18','TBC1D20','RAB3IP','CDH2','CTNNB1','TGOLN2','BRINP1','MKI67','TOP2A','CCNB1','PCNA','CDK1','PTCH1','PTCH2','GLI1','GLI2','GLI3','HHIP','FOXF1','SMO','ARL13B','IFT88','CCP110','CEP97',
 'TFEB','LAMP1','LAMP2','CTSD','HEXA','ATP6V1A','MCOLN1','SQSTM1','RETREG1','CCPG1','MAP1LC3A','MAP1LC3B','GABARAPL1','ATG3','ATG16L1',
 'SEC23A','SEC24A','KDELR3','CAV1','CAV2','CAVIN1','RAB27B','RAB6B','RAB8A','RAB11FIP1','STX6','COG5','COG6','OSBPL8','BSCL2',
 'HMGCR','HMGCS1','LDLR','SREBF2','SREBF1','INSIG1','FASN','SCD','DHCR7','DHCR24','PLIN2','PLIN4','LPIN1','ACSS2','GLS','PPARGC1A','ABCA1','ABCG1','NPC1','NPC2','APOE','LRP1','JAG1','BMP4','CHRDL1','ADGRG1','SEMA3A','SHANK2','CIT','RELN','SOX11','NES','FOXG1','ZIC1','ZIC4','LHX2','PAX3','PITX1','TBX5','HOTAIR','HOXC10','HOXA13','OTX2','TTR','KL','CLIC6','IGF2','BMP7','SHH','WNT5A','FGF2']
rows=[]
for g in genes:
    if g not in G['PvsC1'].index: rows.append(dict(gene=g,note='not expressed/filtered')); continue
    d=dict(gene=g,baseMean=round(G['PvsC1'].baseMean[g],1))
    for c in cols: d[f'lfc_{c}']=round(G[c].log2FoldChange.get(g,np.nan),2); d[f'padj_{c}']=G[c].padj.get(g,np.nan)
    rows.append(d)
GV=pd.DataFrame(rows).set_index('gene'); GV.to_csv('ms/gene_values.csv')
pd.set_option('display.width',250); pd.set_option('display.max_rows',200)
f=lambda x: f'{x:.1e}' if isinstance(x,float) and x<0.001 else (f'{x:.3f}' if isinstance(x,float) else x)
print(GV.map(f).to_string())

# ---- cell 92 | session 07c51fcf | 2026-11-01 20:49:31 | env rnaseq | status ok
from docx.oxml.ns import qn
P=D.paragraphs
img=[i for i,p in enumerate(P) if p._element.findall('.//'+qn('w:drawing'))]
print('img paras',img)
for i in img: 
    # nearest following legend
    j=i+1
    while j<len(P) and not P[j].text.strip(): j+=1
    print(i,'->',j,P[j].text[:60])
p9=P[9]; print([(r.text[:25],r.font.superscript, r.style.name if r.style else None) for r in p9.runs][:12])
print(len(P[9].runs))
# fields? check for w:fldSimple or instrText (Zotero/EndNote)
x=P[9]._element.xml; print('fld' in x, 'instrText' in x, x.count('w:r>'))
print(D.sections[0].page_width, D.styles['Normal'].font.name, D.styles['Normal'].font.size)

# ---- cell 94 | session 07c51fcf | 2026-11-01 20:52:28 | env rnaseq | status ok
import re, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
xl=pd.ExcelFile(host.artifact_path('8b077e07-172e-438b-b42f-a36d6a84f77c')); raw=xl.parse(xl.sheet_names[0])
samples=[c for c in raw.columns if re.match(r'2025-\d+[ab]$',str(c))]
cnt=raw.set_index('Id')[samples]; bio=sorted(set(s[:-1] for s in samples))
cnt=pd.DataFrame({b:cnt[b+'a']+cnt[b+'b'] for b in bio}); cnt=cnt[cnt.sum(1)>=10]
lg=np.log(cnt.replace(0,np.nan)); ref=lg.mean(1).dropna(); sf=np.exp(lg.loc[ref.index].sub(ref,axis=0).median()); norm=cnt/sf
order=['2025-328','2025-331','2025-332','2025-338','2025-341','2025-342','2025-335','2025-336','2025-337']
idmap=r['PvsC1'].dropna(subset=['gene_name']).sort_values('baseMean',ascending=False).drop_duplicates('gene_name').set_index('gene_name')['Id']
assert {'norm','idmap'}<=globals().keys()

# ---- cell 95 | session 07c51fcf | 2026-11-01 20:53:01 | env rnaseq | status ok <-- TARGET
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':7,'axes.titlesize':8,'axes.labelsize':7,'xtick.labelsize':6,'ytick.labelsize':6,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
CU,CD='#b2182b','#2166ac'
groups=[('Hedgehog pathway readout',['PTCH1','PTCH2','HHIP','GLI1','GLI2','FOXF1','SMO','GLI3']),
        ('Cilium machinery (reference)',['ARL13B','IFT88','KIF3A','INPP5E','CEP164','TTBK2','BBS1'])]
gl=[g for _,v in groups for g in v]
Lg=np.log2(norm.loc[idmap[gl].values,order]+1); Lg.index=gl
Zg=Lg.sub(Lg.mean(1),axis=0).div(Lg.std(1),axis=0)
def stat(g):
    a,b,c=G['PvsC1'].loc[g],G['PvsC2'].loc[g],G['C1vsC2'].loc[g]
    ps=(a.padj<0.05)&(b.padj<0.05)&(np.sign(a.log2FoldChange)==np.sign(b.log2FoldChange))
    cs=((c.padj>=0.05) or np.isnan(c.padj))&(abs(c.log2FoldChange)<0.5)
    return ('kept' if ps and cs else 'ctrl_differ' if ps else 'ns'), (a.log2FoldChange+b.log2FoldChange)/2, a.baseMean
S_=pd.DataFrame([stat(g) for g in gl],index=gl,columns=['status','mfc','bm'])
n=len(gl)
f=plt.figure(figsize=(4.6,0.19*n+1.3))
gs_=f.add_gridspec(1,3,width_ratios=[9,0.6,2.6],wspace=0.05)
aH=f.add_subplot(gs_[0]); aS=f.add_subplot(gs_[1],sharey=aH); aB=f.add_subplot(gs_[2],sharey=aH)
im=aH.imshow(Zg.values,aspect='auto',cmap='RdBu_r',norm=TwoSlopeNorm(0,-2,2),extent=(-0.5,8.5,n-0.5,-0.5))
aH.set_yticks(range(n)); aH.set_yticklabels([g+('*' if bm<100 else '') for g,bm in zip(gl,S_.bm)],fontstyle='italic')
aH.set_xticks(range(9)); aH.set_xticklabels([s[-3:] for s in order],rotation=90)
for xb in (2.5,5.5): aH.axvline(xb,color='k',lw=0.8)
for i,g in enumerate(['Ctrl1','Ctrl2','Patient']): aH.text(1+3*i,-0.8,g,ha='center',va='bottom',fontsize=7)
ng=len(groups[0][1])
for a in (aH,aS,aB): a.axhline(ng-0.5,color='k' if a is aH else '0.5',lw=1.2 if a is aH else 0.6)
sc={'kept':'#333333','ctrl_differ':'#bdbdbd','ns':'white'}
for i,s_ in enumerate(S_.status): aS.add_patch(mpl.patches.Rectangle((0,i-0.5),1,1,fc=sc[s_],ec='0.6',lw=0.3,hatch='////' if s_=='ctrl_differ' else None))
aS.set_xlim(0,1); aS.set_xticks([0.5]); aS.set_xticklabels(['status'],rotation=90); aS.tick_params(axis='y',left=False,labelleft=False)
for sp in aS.spines.values(): sp.set_visible(False)
v=S_.mfc.values
aB.barh(range(n),v,color=np.where(S_.status=='ns','0.75',np.where(v>0,CU,CD)),height=0.7); aB.axvline(0,color='0.4',lw=0.5)
aB.set_xlim(-9.5,2.5); aB.tick_params(axis='y',left=False,labelleft=False); aB.set_xlabel('patient mean log2FC\nvs both controls')
aB.text(2.7,(ng-1)/2,'Hedgehog\nreadout',fontsize=6,va='center',color='0.3'); aB.text(2.7,ng+(n-ng-1)/2,'cilium\nmachinery',fontsize=6,va='center',color='0.3')
aH.set_title('Hedgehog targets fall in patient fibroblasts;\ncilium machinery genes are unchanged',loc='left',pad=14)
from matplotlib.patches import Patch
f.legend(handles=[Patch(fc='#333333',ec='0.6',label='padj<0.05 vs both controls, controls agree'),Patch(fc='#bdbdbd',ec='0.6',hatch='////',label='padj<0.05 vs both controls, Ctrl1 ≠ Ctrl2'),Patch(fc='white',ec='0.6',label='not significant vs both controls')],
         loc='upper left',bbox_to_anchor=(0.02,0.0),frameon=False,fontsize=5.8)
cax=f.add_axes([0.62,-0.06,0.28,0.012]); cb=f.colorbar(im,cax=cax,orientation='horizontal'); cb.set_label('z-score (log2 normalised counts)',fontsize=6); cb.set_ticks([-2,0,2])
f.text(0.62,-0.16,'* baseMean < 100',fontsize=5.5,color='0.35')
os.makedirs('ms/fig',exist_ok=True)
f.savefig('ms/fig/fig3e_hedgehog_readout.png',dpi=300,bbox_inches='tight'); f.savefig('ms/fig/fig3e_hedgehog_readout.svg',bbox_inches='tight')
print(S_.round(2).to_string())
