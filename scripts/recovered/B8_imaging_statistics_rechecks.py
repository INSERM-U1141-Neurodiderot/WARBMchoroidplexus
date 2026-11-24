# B8: Imaging quantification statistics re-run in Python (Welch / Student / Mann-Whitney) from the Analysis-Resume xlsx and densitometry values
# Recovered verbatim from the Claude Science execution log (project proj_4f2940a7e739).
# Target cell(s): session 8039902e cell 565, session 8039902e cell 826, session 8039902e cell 929
# Automatic backward slice: only the cells that define names or write files needed by the targets are kept, in execution order.
# Each KERNEL block started from a fresh Python process; run the blocks in order.
# host.artifact_path('<version_id>') works only inside Claude Science; elsewhere replace it with the path to the file listed below.
# Artifact versions referenced:
#   01aa8506-c62c-420b-9d12-d0f6487e23b1  ->  BRINP1-WB-foetus.pptx
#   0bdc797e-54b2-4365-ad5a-2e1057c42fb0  ->  Additional file 3 - Table S3.xlsx
#   10b77e34-98ad-4777-be90-211ffa0660af  ->  Truchon-Dufour-Noël-et-al_FBCNS_261122.docx
#   26549eab-8891-4c8d-883f-e5bfe515efd5  ->  DE_all_genes_symbol_level.csv
#   296087b3-a863-4bd8-adf2-49e3fa005a52  ->  Analysis-Resume_Truchon-Dufour-Noel-et-al.xlsx
#   2e756320-d9a8-47b5-af14-fde1438175b6  ->  Truchon-Dufour-Noël-et-al_FBCNS_261116.docx
#   304dd41a-e1a7-4c36-9835-5e33e5563874  ->  Additional file 4 - Table S4.xlsx
#   50e392c7-fd5f-4da6-ab52-b3ab1384adb0  ->  20251205-fibros-actine-0.2sec_1(Chemiluminescence).tif
#   532debee-c90b-45de-a058-39710a446c42  ->  Additional file 2 - Table S2.xlsx
#   5a7703eb-e747-4521-923d-bd88deda1a08  ->  Additional file 6 - Supplementary Figure 1_261122.ai
#   6eefad22-4ba1-4a18-82cc-10b93f00b27f  ->  diffanaresultsannotation_deseq2_Experiment1-normalisation_normalisedCountMatrix.xlsx
#   7e4339b2-bf61-4522-9008-d3422c54fb6b  ->  Additional file 15 - Supplementary Figure 9_261116-corrected.ai
#   87ada7ec-6c9a-49b3-8074-13eb1b0d3ec4  ->  20251208-fibros-brinp1-2_2(Chemiluminescence).tif
#   9065cf32-c5d5-4f10-a4c3-33e595a49fc0  ->  Analysis-Resume_2601023.xlsx
#   b95f79a0-bfde-46da-a51a-de4e3cb06bd7  ->  Additional file 6 - Supplementary Figure 1-261116.ai
#   ba5aeb68-328d-4db6-8093-5d63c0d30584  ->  Additional file 5 - Table S5.xlsx

# ============================================================================
# KERNEL 3902c7af (session 8039902e, conda env 'python') -- the cells below ran in one Python process
# ============================================================================

# ---- cell 548 | session 8039902e | 2026-11-16 18:11:21 | env python | status ok
import docx, os, re, json, copy, collections
from docx.oxml.ns import qn
from lxml import etree
os.makedirs('r16',exist_ok=True)
src=host.artifact_path('2e756320-d9a8-47b5-af14-fde1438175b6')
import shutil; shutil.copy(src,'r16/orig.docx')
D=docx.Document('r16/orig.docx'); P=D.paragraphs
def vis(p):
    out=[]
    for r in p._p.iter(qn('w:r')):
        rp=r.find(qn('w:rPr'))
        if rp is not None and rp.find(qn('w:strike')) is not None: continue
        for t in r.findall(qn('w:t')): out.append(t.text or '')
    return ''.join(out)
with open('r16/paras.txt','w',encoding='utf8') as f:
    for i,p in enumerate(P):
        f.write(f'[{i}] ({p.style.name}) {vis(p)}\n')
body=D.element.body
nstrike=sum(1 for r in body.iter(qn('w:r')) if r.find(qn('w:rPr')) is not None and r.find(qn('w:rPr')).find(qn('w:strike')) is not None)
nred=sum(1 for c in body.iter(qn('w:color')) if c.get(qn('w:val'))=='FF0000')
ins_=len(list(body.iter(qn('w:ins')))); dl=len(list(body.iter(qn('w:del'))))
print(len(P), 'strike runs',nstrike,'red',nred,'tracked ins/del',ins_,dl, 'tables',len(D.tables),'drawings',len(list(body.iter(qn('w:drawing')))))
words=0
for i,p in enumerate(P):
    if p.style.name.startswith('Heading') and vis(p).strip() in ('Abbreviations','Declarations','References'): print('stop at',i,vis(p));

# ---- cell 553 | session 8039902e | 2026-11-16 18:17:22 | env python | status ok
import pandas as pd
X={'S2':'532debee-c90b-45de-a058-39710a446c42','S3':'0bdc797e-54b2-4365-ad5a-2e1057c42fb0','S4':'304dd41a-e1a7-4c36-9835-5e33e5563874','S5':'ba5aeb68-328d-4db6-8093-5d63c0d30584','Resume':'296087b3-a863-4bd8-adf2-49e3fa005a52'}
XL={}
for k,v in X.items():
    xl=pd.ExcelFile(host.artifact_path(v)); XL[k]={}
    for sh in xl.sheet_names:
        df=xl.parse(sh,header=None); XL[k][sh]=df
        print(k,'|',sh,df.shape,'|',' ; '.join(str(x)[:30] for x in df.iloc[:3].fillna('').values.ravel()[:12]))

# ---- cell 562 | session 8039902e | 2026-11-16 18:21:30 | env python | status ok
R_=XL['Resume']
with open('r16/resume_heads.txt','w',encoding='utf8') as f:
    for sh,df in R_.items():
        f.write(f'=== {sh} {df.shape}\n')
        f.write(df.head(6).fillna('').astype(str).apply(lambda r:' | '.join(x[:22] for x in r),axis=1).str.cat(sep='\n')+'\n')
print(open('r16/resume_heads.txt',encoding='utf8').read()[:6000])

# ---- cell 563 | session 8039902e | 2026-11-16 18:22:06 | env python | status ok
from scipy import stats
def col(df,c,start):
    v=pd.to_numeric(df.iloc[start:,c],errors='coerce').dropna().values; return v
def summ(name,a,b):
    mw=stats.mannwhitneyu(a,b,alternative='two-sided'); tw=stats.ttest_ind(a,b,equal_var=False)
    sw=(stats.shapiro(a).pvalue if len(a)>=3 else np.nan, stats.shapiro(b).pvalue if len(b)>=3 else np.nan)
    print(f"{name}: CTR n={len(a)} {a.mean():.3f}±{stats.sem(a):.3f} (median {np.median(a):.3f}) | W n={len(b)} {b.mean():.3f}±{stats.sem(b):.3f} (median {np.median(b):.3f}) | change {100*(b.mean()/a.mean()-1):+.0f}% | MW p={mw.pvalue:.2g} | Welch p={tw.pvalue:.2g} | Shapiro {sw[0]:.2g},{sw[1]:.2g}")
import numpy as np
d=R_['Primary_cilia_density']; summ('Cilia',col(d,1,2),col(d,2,2))
d=R_['N-Cadherin-Mean-Fluo-intensity']; summ('Ncad GZ',col(d,1,2),col(d,2,2)); summ('Ncad VW',col(d,4,2),col(d,5,2))
d=R_['TGN46+_Particles']
for nm,(a,b) in {'TGN n total':(2,9),'TGN area total':(3,10),'TGN n VW':(4,11),'TGN area VW':(5,12),'TGN % at VW':(6,13)}.items(): summ(nm,col(d,a,4),col(d,b,4))
d=R_['Lobe-Frontal-RAB18']
for nm,(a,b) in {'RAB18 SVZ':(2,3),'RAB18 VW':(5,6),'RAB18 CP':(8,9)}.items(): summ(nm,col(d,a,3),col(d,b,3))
d=R_['ChP-TGN46-RAB18-Mean-Fluo']; summ('ChP TGN46',col(d,2,2),col(d,3,2)); summ('ChP RAB18',col(d,5,2),col(d,6,2))
d=R_['RAB18-3D-ChP-Summary']
for nm,(a,b) in {'3D N particles':(1,2),'3D dist nucleus':(4,5),'3D sphericity':(7,8),'3D volume':(10,11),'3D intensity':(13,14)}.items(): summ(nm,col(d,a,2),col(d,b,2))

# ---- cell 564 | session 8039902e | 2026-11-16 18:22:28 | env python | status ok
def col(df,c,start):
    out=[]
    for x in df.iloc[start:,c].tolist():
        v=pd.to_numeric(x,errors='coerce')
        if pd.isna(v):
            if out: break
            else: continue
        out.append(float(v))
    return np.array(out)
d=R_['Primary_cilia_density']; summ('Cilia',col(d,1,2),col(d,2,2))
d=R_['N-Cadherin-Mean-Fluo-intensity']; summ('Ncad GZ',col(d,1,2),col(d,2,2)); summ('Ncad VW',col(d,4,2),col(d,5,2))
d=R_['TGN46+_Particles']
for nm,(a,b) in {'TGN n total':(2,9),'TGN area total':(3,10),'TGN n VW':(4,11),'TGN area VW':(5,12),'TGN % at VW':(6,13)}.items(): summ(nm,col(d,a,4),col(d,b,4))
d=R_['Lobe-Frontal-RAB18']
for nm,(a,b) in {'RAB18 SVZ':(2,3),'RAB18 VW':(5,6),'RAB18 CP':(8,9)}.items(): summ(nm,col(d,a,3),col(d,b,3))
d=R_['ChP-TGN46-RAB18-Mean-Fluo']; summ('ChP TGN46',col(d,2,2),col(d,3,2)); summ('ChP RAB18',col(d,5,2),col(d,6,2))
d=R_['RAB18-3D-ChP-Summary']
for nm,(a,b) in {'3D N particles':(1,2),'3D dist nucleus':(4,5),'3D sphericity':(7,8),'3D volume':(10,11),'3D intensity':(13,14)}.items(): summ(nm,col(d,a,2),col(d,b,2))

# ---- cell 565 | session 8039902e | 2026-11-16 18:23:04 | env python | status ok <-- TARGET
d=R_['TGN46+_Particles']; a,b=col(d,6,4),col(d,13,4)
print('4d Student',stats.ttest_ind(a,b).pvalue,'Levene',stats.levene(a,b).pvalue)
d=R_['RAB18-3D-ChP-Summary']; a,b=col(d,7,2),col(d,8,2); print('7d Student',stats.ttest_ind(a,b).pvalue,'Levene',stats.levene(a,b).pvalue)
def wc(i0,i1): return sum(len(vis(P[i]).split()) for i in range(i0,i1) if not vis(P[i]).startswith(('Figure ','Additional file')))
print('abstract',sum(len(vis(P[i]).split()) for i in range(13,17)))
print('main (Background..Conclusions, excl legends)',wc(18,117))
print('legend words',{vis(P[i])[:9]:len(vis(P[i]).split()) for i in range(18,117) if vis(P[i]).startswith('Figure ')})
print('titles',[ (vis(P[i]).split('.')[0][:10], len(vis(P[i]).split('. ')[1].split()) if False else len(re.split(r'(?<=\.)\s',vis(P[i]))[1].split())) for i in range(18,117) if vis(P[i]).startswith('Figure ')])

# ============================================================================
# KERNEL 0ccc9834 (session 8039902e, conda env 'python') -- the cells below ran in one Python process
# ============================================================================

# ---- cell 780 | session 8039902e | 2026-11-22 10:13:50 | env python | status ok
import pandas as pd, numpy as np
de=pd.read_csv(host.artifact_path('26549eab-8891-4c8d-883f-e5bfe515efd5')).set_index('Gene name')
nc=pd.read_excel(host.artifact_path('6eefad22-4ba1-4a18-82cc-10b93f00b27f'))
nc=nc.drop_duplicates('Gene name').set_index('Gene name')
C1=['Control-cell-line1_1','Control-cell-line1_4','Control-cell-line1_5']; C2=['Control-cell-line2_1','Control-cell-line2_4','Control-cell-line2_5']; PP=['Patient-cells_3','Patient-cells_4','Patient-cells_5']
srebp2=['SREBF2','HMGCS1','HMGCR','MVK','PMVK','MVD','IDI1','FDPS','FDFT1','SQLE','LSS','CYP51A1','TM7SF2','MSMO1','NSDHL','HSD17B7','EBP','SC5D','DHCR7','DHCR24','LDLR','INSIG1','STARD4','PCSK9']
srebp1=['SREBF1','FASN','ACACA','ACLY','SCD','ELOVL6','ACSS2','ME1','GPAM','FADS1','FADS2']
def tab(gl):
    rows=[]
    for g_ in gl:
        if g_ not in de.index: rows.append(dict(gene=g_,note='absent')); continue
        r=de.loc[g_]; v=nc.loc[g_]
        pmin,pmax=v[PP].min(),v[PP].max(); cmax,cmin=v[C1+C2].max(),v[C1+C2].min()
        rows.append(dict(gene=g_,base=round(r.baseMean,0),P_C1=round(r.log2FC_Patient_vs_Ctrl1,2),padj1=r.padj_Patient_vs_Ctrl1,P_C2=round(r.log2FC_Patient_vs_Ctrl2,2),padj2=r.padj_Patient_vs_Ctrl2,C1_C2=round(r.log2FC_Ctrl1_vs_Ctrl2,2),padjc=r.padj_Ctrl1_vs_Ctrl2,
                         changed=r.changed_vs_both_controls,ctrl_sim=r.control_lines_similar,all_P_above_all_ctrl=bool(pmin>cmax),all_P_below=bool(pmax<cmin)))
    return pd.DataFrame(rows)
T2=tab(srebp2); T1=tab(srebp1)
pd.set_option('display.width',220)
print(T2.to_string(index=False)); print(T1.to_string(index=False))
print(de.columns.tolist()[:20])

# ---- cell 788 | session 8039902e | 2026-11-22 10:16:36 | env python | status error
# NOTE: this cell stopped with an error; only the lines before the failing statement ran (they define names used later).
import requests, json
dois=['10.1016/j.cmet.2005.01.001','10.1016/j.cell.2011.06.034','10.1016/j.cell.2016.08.003','10.7554/eLife.20304','10.1073/pnas.94.20.10693']
qs=['DeBose-Boyd 2008 Feedback regulation of cholesterol synthesis sterol-accelerated ubiquitination degradation HMG CoA reductase Cell Research',
    'Fernandez-Ulibarri 2007 Diacylglycerol is required for the formation of COPI vesicles Golgi-to-ER transport',
    'Causeret 2005 N-cadherin association with lipid rafts regulates its dynamic assembly at cell-cell junctions C2C12',
    'Xu 2005 Post-translational regulation of adipose differentiation-related protein by the ubiquitin/proteasome pathway',
    'lathosterol HMG-CoA reductase degradation Insig']
def show(m):
    a=m.get('author',[{}]); print(m['DOI'],'|',(a[0].get('family') if a else ''),m.get('issued',{}).get('date-parts',[[None]])[0][0],'|',m.get('title',[''])[0][:110],'|',m.get('container-title',[''])[0][:40],m.get('volume'),m.get('page'))
for d in dois:
    r=requests.get('https://api.crossref.org/works/'+d,timeout=30); show(r.json()['message']) if r.ok else print(d,r.status_code)
for q in qs:
    r=requests.get('https://api.crossref.org/works',params={'query.bibliographic':q,'rows':3},timeout=30)
    print('Q:',q[:50]); [show(m) for m in r.json()['message']['items']]

# ---- cell 826 | session 8039902e | 2026-11-22 10:48:57 | env python | status ok <-- TARGET
from scipy import stats
cd=[0.011018383,0.024641281,0.01162268]; wd=[0.029844947,0.023842244,0.017062987]
cb=[0.00821003,0.073949811,0.050283306]; wbf=[0.023221444,0.04069357,0.022392915]
e1c=[0.486649261,0.988037456,0.159760795]; e1w=[0.693757266,0.682885766,0.430955698]
for nm,a,b in [('DMSO',cd,wd),('BAF',cb,wbf),('exp1 all',e1c,e1w),('exp1 no ctrl2',[e1c[0],e1c[2]],e1w)]:
    t_=stats.ttest_ind(b,a,equal_var=False); print(nm, round(np.mean(b)/np.mean(a),2), 'Welch p=%.3f'%t_.pvalue, 'MW p=%.2f'%stats.mannwhitneyu(b,a).pvalue)
fc=[19.86284658,8.272578939]; fw=34.79504397; m=np.mean(fc); print('fetal rel', [round(v/m,2) for v in fc], round(fw/m,2), round(fw/max(fc),2))
r=requests.get('https://api.crossref.org/works',params={'query.bibliographic':'Berkowicz Giousoh Bird Neurodevelopmental MACPFs vertebrate astrotactins and BRINPs','rows':2},timeout=30)
[show(m_) for m_ in r.json()['message']['items']]

# ============================================================================
# KERNEL 43bc6f21 (session 8039902e, conda env 'python') -- the cells below ran in one Python process
# ============================================================================

# ---- cell 840 | session 8039902e | 2026-11-22 12:30:40 | env python | status ok
import zipfile, re, os, io, numpy as np
from PIL import Image
from lxml import etree
os.makedirs('wb2',exist_ok=True)
z=zipfile.ZipFile(host.artifact_path('01aa8506-c62c-420b-9d12-d0f6487e23b1'))
slides=sorted([n for n in z.namelist() if re.match(r'ppt/slides/slide\d+\.xml$',n)],key=lambda s:int(re.findall(r'\d+',s)[0]))
for s in slides:
    x_=z.read(s).decode('utf8'); txt=re.findall(r'<a:t>([^<]*)</a:t>',x_)
    rels=z.read(s.replace('slides/','slides/_rels/')+'.rels').decode('utf8')
    print(s.split('/')[-1],'|',' / '.join(txt)[:700],'| media',re.findall(r'Target="\.\./(?:media|embeddings)/([^"]+)"',rels))
for n in z.namelist():
    if n.startswith('ppt/media') or n.startswith('ppt/embeddings'):
        fn_='wb2/'+os.path.basename(n); open(fn_,'wb').write(z.read(n))
        try: im=Image.open(fn_); print(fn_, im.size, im.mode)
        except Exception: print(fn_, open(fn_,'rb').read(8).hex())
for vid,nm in [('87ada7ec-6c9a-49b3-8074-13eb1b0d3ec4','brinp1'),('50e392c7-fd5f-4da6-ab52-b3ab1384adb0','actin')]:
    im=Image.open(host.artifact_path(vid)); print(nm, im.size, im.mode, getattr(im,'n_frames',1))
    a=np.asarray(im); print(' dtype',a.dtype, a.min(), a.max(), np.median(a))
    im.convert('L').resize((915,732)).save(f'wb2/prev_{nm}.png')

# ---- cell 844 | session 8039902e | 2026-11-22 12:32:07 | env python | status ok
def L(p): return np.asarray(Image.open(p).convert('L')).astype(float)
FB=L(host.artifact_path('87ada7ec-6c9a-49b3-8074-13eb1b0d3ec4')); FA=L(host.artifact_path('50e392c7-fd5f-4da6-ab52-b3ab1384adb0'))
E1=L('wb2/image1.tif'); E3=L('wb2/image3.tif'); E4=L('wb2/image4.tif'); EA=L('wb2/image2.png')
def runs(mask,minw=15):
    out=[];inr=False
    for i,v in enumerate(mask):
        if v and not inr: s0=i;inr=True
        if not v and inr:
            if i-s0>=minw: out.append((s0,i))
            inr=False
    return out
# fibro BRINP1: row profile in lane region
cols=slice(340,760)
rp=FB[:,cols].mean(1); bg=np.median(FB[300:1000,900:1200])
print('fibro BRINP1 bg',bg); 
dips=[(y,round(bg-rp[y],1)) for y in range(330,700) if rp[y]==rp[max(0,y-12):y+12].min() and bg-rp[y]>8]; print('row dips',dips)
# fibro actin
print('actin min',FA.min()); rp=FA[:,450:950].mean(1); y0=int(np.argmin(rp)); print('actin band row',y0, rp[y0], np.median(FA))
print('actin lanes',runs((FA[y0-6:y0+6,:]<60).mean(0)>0.5))
print('frac sat actin band', ((FA[y0-10:y0+10,450:950])<=8).mean().round(4))
# fetal actin saturation
print('fetal actin band frac px <=2:', (EA[670:715,430:1100]<=2).mean().round(3), 'min',EA[670:715,430:1100].min())

# ---- cell 846 | session 8039902e | 2026-11-22 12:32:44 | env python | status ok
def crop_px(sr,W=1830,H=1464): return int(sr['l']*W),int(sr['t']*H),int(W*(1-sr['r'])),int(H*(1-sr['b']))
C={'E1':crop_px({'l':.51082,'t':.34744,'r':.37719,'b':.59823}),'E3':crop_px({'l':.53247,'t':.30233,'r':.35449,'b':.65968}),
   'E4':crop_px({'l':.47753,'t':.34777,'r':.41103,'b':.61362}),'EA':crop_px({'l':.48148,'t':.44509,'r':.40023,'b':.49685})}
print(C)
tiles=[]
for nm,im in [('E1',E1),('E3',E3),('E4',E4),('EA',EA)]:
    x0,y0,x1,y1=C[nm]; sub=im[max(0,y0-80):y1+80, x0-60:x1+60]
    t=Image.fromarray(sub.astype(np.uint8)).resize(((sub.shape[1])*2,(sub.shape[0])*2),Image.NEAREST); tiles.append(t)
Wt=max(t.size[0] for t in tiles); Ht=sum(t.size[1] for t in tiles)+30
can=Image.new('L',(Wt,Ht),255); y=0
for t in tiles: can.paste(t,(0,y)); y+=t.size[1]+10
can.save('wb2/prev_fetal_crops.png'); print(can.size)

# ---- cell 847 | session 8039902e | 2026-11-22 12:33:06 | env python | status ok
from scipy.ndimage import uniform_filter1d
def band_row(im,x0,x1,y0,y1):
    rp=im[y0:y1,x0:x1].mean(1); return y0+int(np.argmin(uniform_filter1d(rp,5)))
def lanes_at(im,yb,x0,x1,n,half=4,thr_frac=0.35):
    prof=255-im[yb-half:yb+half+1,x0:x1].mean(0); prof=uniform_filter1d(prof,9)
    base=np.percentile(prof,10); m=prof-base; r=runs(m>thr_frac*m.max(),minw=12)
    r=sorted(r,key=lambda t:-(m[t[0]:t[1]].sum()))[:n]; return sorted([(a+x0,b+x0) for a,b in r])
def quant(im,yb,lanes,hh=12,gap=6,bh=8,pad=4):
    out=[]
    for a,b in lanes:
        a-=pad;b+=pad
        band=255-im[yb-hh:yb+hh+1,a:b]
        above=255-im[yb-hh-gap-bh:yb-hh-gap,a:b]; below=255-im[yb+hh+gap:yb+hh+gap+bh,a:b]
        bgv=np.median(np.r_[above.ravel(),below.ravel()])
        out.append(float(np.clip(band-bgv,0,None).sum()))
    return np.array(out)
res={}
for nm,im in [('E1',E1),('E3',E3),('E4',E4)]:
    x0,y0,x1,y1=C[nm]; yb=band_row(im,x0+40,x1,y0,y1); ln=lanes_at(im,yb,x0+40,x1,3)
    res[nm]=dict(yb=yb,lanes=ln,val=quant(im,yb,ln))
    print(nm,yb,ln,res[nm]['val'].round(0), 'sat px', int((im[yb-12:yb+13,ln[0][0]:ln[-1][1]]<=2).sum()))
x0,y0,x1,y1=C['EA']; yb=band_row(EA,x0,x1,y0,y1); ln=lanes_at(EA,yb,x0,x1,3)
res['EA']=dict(yb=yb,lanes=ln,val=quant(EA,yb,ln,hh=14))
print('EA',yb,ln,res['EA']['val'].round(0),'sat frac',(EA[yb-8:yb+9,ln[0][0]:ln[-1][1]]<=2).mean().round(2))

# ---- cell 849 | session 8039902e | 2026-11-22 12:33:51 | env python | status ok
centers={'E1':[981,1052,1118],'E3':[1005,1094,1162],'E4':[905,992,1060],'EA':[918,983,1056]}
def quant_crop(im,nm,hw=26):
    x0,y0,x1,y1=C[nm]; sub=255-im[y0:y1,x0:x1]
    rp=sub.mean(1); yb=int(np.argmax(uniform_filter1d(rp,5)))
    # band rows: where row profile above half max between bg and peak
    bgr=np.percentile(rp,10); thr=bgr+0.5*(rp[yb]-bgr)
    t0=yb; 
    while t0>0 and rp[t0-1]>thr: t0-=1
    t1=yb
    while t1<len(rp)-1 and rp[t1+1]>thr: t1+=1
    t0=max(0,t0-3); t1=min(len(rp)-1,t1+3)
    vals=[];bgs=[]
    for c in centers[nm]:
        a,b=c-x0-hw,c-x0+hw
        lane=sub[:,a:b]; outside=np.r_[lane[:max(1,t0-2)].ravel(),lane[t1+3:].ravel()]
        bgv=np.median(outside) if outside.size else 0
        vals.append(float(np.clip(lane[t0:t1+1]-bgv,0,None).sum())); bgs.append(bgv)
    sat=float((im[y0:y1,x0:x1][t0:t1+1]<=2).mean())
    return np.array(vals),(t0+y0,t1+y0),sat
Q={}
for nm,im in [('E1',E1),('E3',E3),('E4',E4),('EA',EA)]:
    v,rows,sat=quant_crop(im,nm); Q[nm]=v; print(nm,v.round(0),rows,'saturated frac',round(sat,3))
import pandas as pd
rows=[]
for nm,lab in [('E1','Hyb 1 (1:1000, overnight)'),('E3','Hyb 3 (1:5000, 1 h RT)'),('E4','Hyb 4 (1:2000, 1 h RT)')]:
    r=Q[nm]/Q['EA']; rel=r/r[:2].mean(); raw=Q[nm]/Q[nm][:2].mean()
    rows.append(dict(blot=lab,BRINP1_C1=Q[nm][0],BRINP1_C2=Q[nm][1],BRINP1_W=Q[nm][2],ratio_C1=r[0],ratio_C2=r[1],ratio_W=r[2],rel_C1=rel[0],rel_C2=rel[1],rel_W=rel[2],rawrel_W=raw[2]))
df=pd.DataFrame(rows); pd.set_option('display.width',250); print(df.round(3).to_string(index=False))
print('actin rel', (Q['EA']/Q['EA'].mean()).round(3))

# ---- cell 850 | session 8039902e | 2026-11-22 12:34:40 | env python | status ok
import matplotlib as mpl, matplotlib.pyplot as plt
mpl.rcParams.update({'font.family':'Arial','svg.fonttype':'none','font.size':7,'axes.linewidth':0.6,'mathtext.fontset':'custom','mathtext.rm':'Arial'})
mm=1/25.4; W,H=120,62
fig=plt.figure(figsize=(W*mm,H*mm))
strips=[('E1',E1,'BRINP1, 1:1000 o/n'),('E3',E3,'BRINP1, 1:5000'),('E4',E4,'BRINP1, 1:2000'),('EA',EA,'Actin')]
bx,bw,sh,gap=24,30,7.2,1.6; ytop=H-12
for i,(nm,im,lab) in enumerate(strips):
    x0,y0,x1,y1=C[nm]; y=ytop-(i+1)*sh-i*gap
    ax=fig.add_axes([bx/W,y/H,bw/W,sh/H]); ax.imshow(im[y0:y1,x0:x1],cmap='gray',vmin=0,vmax=255,aspect='auto',interpolation='none')
    ax.set_xticks([]);ax.set_yticks([]); [s_.set_linewidth(0.5) for s_ in ax.spines.values()]
    fig.text((bx-1)/W,(y+sh/2)/H,lab,ha='right',va='center',fontsize=7)
fig.text((bx+bw+0.8)/W,(ytop-sh/2)/H,'88 kDa',ha='left',va='center',fontsize=7)
for k,lab in enumerate(['FControl 1','FControl 2','FWARBM']):
    fig.text((bx+bw*(k+.5)/3-1.2)/W,(ytop+0.8)/H,lab,ha='left',va='bottom',fontsize=7,rotation=45,rotation_mode='anchor')
fig.text(0.5/W,(H-0.5)/H,'a',fontsize=10,fontweight='bold',va='top'); fig.text(70/W,(H-0.5)/H,'b',fontsize=10,fontweight='bold',va='top')
ax=fig.add_axes([82/W,14/H,34/W,42/H])
R=np.array([df[['rel_C1','rel_C2','rel_W']].iloc[i].values for i in range(3)])
cols=['#bdbdbd','#bdbdbd','#E07B39']; mk=['o','s','^']; labs=['1:1000 o/n','1:5000','1:2000']
for j in range(3): ax.bar(j,R[:,j].mean(),width=0.62,color=cols[j],edgecolor='black',lw=0.6)
for i in range(3): ax.scatter(np.arange(3)+(i-1)*0.14,R[i],marker=mk[i],s=14,facecolor='white',edgecolor='black',lw=0.6,zorder=3,label=labs[i])
ax.axhline(1,color='black',lw=0.5,ls=':')
ax.set_xticks(range(3)); ax.set_xticklabels(['FControl 1','FControl 2','FWARBM'],rotation=45,ha='right',rotation_mode='anchor')
ax.set_ylabel('BRINP1/actin\n(relative to control mean)',linespacing=1.0); ax.set_ylim(0,3); ax.tick_params(width=0.6,length=2,labelsize=7)
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.legend(frameon=False,fontsize=7,loc='upper left',handletextpad=0.2,borderaxespad=0.1,title='Probing',title_fontsize=7)
fn='out/BRINP1_WB_fetal_brain_quantification.svg'; os.makedirs('out',exist_ok=True); fig.savefig(fn); fig.savefig('wb2/prev_q.png',dpi=250); plt.close(fig)
df.round(4).to_csv('out/BRINP1_WB_fetal_brain_densitometry.csv',index=False)
print(R.round(2), R.mean(0).round(2))

# ---- cell 895 | session 8039902e | 2026-11-22 15:17:01 | env python | status ok
import pymupdf
info={}
for vid,nm in [('7e4339b2-bf61-4522-9008-d3422c54fb6b','S9'),('b95f79a0-bfde-46da-a51a-de4e3cb06bd7','S1_261116'),('5a7703eb-e747-4521-923d-bd88deda1a08','S1_261122')]:
    d=pymupdf.open(host.artifact_path(vid),filetype='pdf'); pg=d[0]
    pg.get_pixmap(dpi=110).save(f'wb2/ai_{nm}.png')
    sp=[(round(s['size'],1),s['font']) for b in pg.get_text('dict')['blocks'] for l in b.get('lines',[]) for s in l['spans'] if s['text'].strip()]
    from collections import Counter
    info[nm]=(d.page_count, [round(v/72*25.4,1) for v in (pg.rect.width,pg.rect.height)], Counter(sp).most_common(8), len(pg.get_images()))
for k,v in info.items(): print(k,v)

# ---- cell 898 | session 8039902e | 2026-11-22 15:18:12 | env python | status ok
srcs={'S9':'7e4339b2-bf61-4522-9008-d3422c54fb6b','S1':'5a7703eb-e747-4521-923d-bd88deda1a08'}
docs={k:pymupdf.open(host.artifact_path(v),filetype='pdf') for k,v in srcs.items()}
for k,d in docs.items():
    pg=d[0]; print('==',k,pg.rect, 'cropbox',pg.cropbox)
    for b in pg.get_text('dict')['blocks']:
        for l in b.get('lines',[]):
            for s in l['spans']:
                if 'Supplementary' in s['text'] or s['size']<7 or 'Myriad' in s['font'] or 'DejaVu' in s['font']:
                    print('  span',[round(x) for x in s['bbox']],repr(s['text'][:30]),round(s['size'],1),s['font'])
    dr=pg.get_drawings(); ws=[x.get('width') or 0 for x in dr if x.get('color') is not None]
    print('  n drawings',len(dr),'stroke widths<0.25:',sum(1 for w in ws if 0<w<0.25), 'min',min([w for w in ws if w>0],default=None))
    reds=[x for x in dr if x.get('color') and x['color'][0]>0.8 and x['color'][1]<0.3 and x['color'][2]<0.3]
    print('  red strokes',[ [round(v) for v in x['rect']] for x in reds][:5])
    print('  fonts',[(f[3],f[1]) for f in pg.get_fonts()])
    for im in pg.get_image_info(xrefs=True):
        bb=im['bbox']; wmm=(bb[2]-bb[0])/72*25.4; print('  image',im['width'],im['height'],'placed mm',round(wmm,1),'dpi',round(im['width']/(wmm/25.4)))

# ---- cell 911 | session 8039902e | 2026-11-22 17:21:04 | env python | status ok
import docx, sys, importlib, re
sys.path.insert(0,'.'); import greenedit as ge; importlib.reload(ge)
from lxml import etree
U=docx.Document(host.artifact_path('10b77e34-98ad-4777-be90-211ffa0660af')); body=U.element.body
print(ge.setup_cit(body), ge.validate(body))
ps=list(body.iter(ge.q('p')))
def vis(p): return ''.join(''.join(t.text or '' for t in r_.findall(ge.q('t'))) for r_ in p.iter(ge.q('r')) if r_.find(ge.q('rPr')+'/'+ge.q('strike')) is None)
cols={}
for r_ in body.iter(ge.q('r')):
    c=r_.find(ge.q('rPr')+'/'+ge.q('color'))
    if c is not None: cols[c.get(ge.q('val'))]=cols.get(c.get(ge.q('val')),0)+1
print(cols, 'strike runs', sum(1 for _ in body.iter(ge.q('strike'))))
for i,p in enumerate(ps):
    v=vis(p)
    if v.strip()=='Limitations' or 'PLIN2' in v or v.startswith('This study relies on a single'): print(i, v[:1600]); print()

# ---- cell 927 | session 8039902e | 2026-11-22 18:42:52 | env python | status ok
import pandas as pd
xl=pd.ExcelFile(host.artifact_path('9065cf32-c5d5-4f10-a4c3-33e595a49fc0'))
print(xl.sheet_names)
for s in xl.sheet_names:
    if re.search(r'(?i)chp|plex|cp ', s) or 'IBA' in s.upper():
        df=xl.parse(s,header=None); print('==',s,df.shape); print(df.iloc[:12,:14].to_string())

# ---- cell 928 | session 8039902e | 2026-11-22 18:43:03 | env python | status ok
df=xl.parse('ChP-IBA1-cell-density',header=None); print(df.shape)
print(df.iloc[:4,:].to_string(max_colwidth=22))

# ---- cell 929 | session 8039902e | 2026-11-22 18:43:23 | env python | status ok <-- TARGET
from scipy import stats
def grab(c0):
    d=df.iloc[2:,c0:c0+5].apply(pd.to_numeric,errors='coerce').dropna(how='all'); d.columns=['DAPI','IBA1','Strom','Epi','Circ']; return d.dropna(subset=['DAPI'])
C=grab(18); Wd=grab(23); print(len(C),len(Wd))
def summ(name,a,b):
    a=a.dropna(); b=b.dropna(); p=stats.mannwhitneyu(a,b).pvalue
    print(f'{name:28s} C {a.mean():.2f}±{a.sem():.2f}  W {b.mean():.2f}±{b.sem():.2f}  ratio {b.mean()/a.mean():.2f}  MW p={p:.2g}')
summ('DAPI per ROI',C.DAPI,Wd.DAPI); summ('IBA1 count per ROI',C.IBA1,Wd.IBA1)
summ('IBA1/DAPI %',100*C.IBA1/C.DAPI,100*Wd.IBA1/Wd.DAPI)
for k in ['Strom','Epi','Circ']:
    summ(k+' prop % of IBA1',100*C[k]/C.IBA1,100*Wd[k]/Wd.IBA1)
    summ(k+' /DAPI %',100*C[k]/C.DAPI,100*Wd[k]/Wd.DAPI)
    summ(k+' count',C[k],Wd[k])
print('totals C',C.sum().to_dict(),'W',Wd.sum().to_dict())
lostI=C.IBA1.mean()-Wd.IBA1.mean(); print('per-ROI loss share strom', (C.Strom.mean()-Wd.Strom.mean())/lostI, 'circ',(C.Circ.mean()-Wd.Circ.mean())/lostI,'epi',(C.Epi.mean()-Wd.Epi.mean())/lostI)
lostD=(C.IBA1/C.DAPI).mean()-(Wd.IBA1/Wd.DAPI).mean()
print('per-DAPI loss share strom',((C.Strom/C.DAPI).mean()-(Wd.Strom/Wd.DAPI).mean())/lostD,'circ',((C.Circ/C.DAPI).mean()-(Wd.Circ/Wd.DAPI).mean())/lostD)
