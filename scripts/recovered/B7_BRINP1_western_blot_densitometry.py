# B7: BRINP1 WB densitometry and statistics -> BRINP1_WB_fetal_brain_densitometry.xlsx, BRINP1_WB_fibroblasts_densitometry.xlsx
# Recovered verbatim from the Claude Science execution log (project proj_4f2940a7e739).
# Target cell(s): session 8039902e cell 852, session 8039902e cell 862
# Automatic backward slice: only the cells that define names or write files needed by the targets are kept, in execution order.
# Each KERNEL block started from a fresh Python process; run the blocks in order.
# host.artifact_path('<version_id>') works only inside Claude Science; elsewhere replace it with the path to the file listed below.
# Artifact versions referenced:
#   01aa8506-c62c-420b-9d12-d0f6487e23b1  ->  BRINP1-WB-foetus.pptx
#   2a97f395-8884-4ee4-bca3-fbf783b05091  ->  20251208-fibros-brinp1-2_2(Chemiluminescence).tif
#   3d7286a0-8559-481d-9cb3-80b756a9965f  ->  20251205-fibros-actine-0.2sec_1(Chemiluminescence).tif
#   50e392c7-fd5f-4da6-ab52-b3ab1384adb0  ->  20251205-fibros-actine-0.2sec_1(Chemiluminescence).tif
#   87ada7ec-6c9a-49b3-8074-13eb1b0d3ec4  ->  20251208-fibros-brinp1-2_2(Chemiluminescence).tif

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

# ---- cell 852 | session 8039902e | 2026-11-22 12:36:07 | env python | status ok <-- TARGET
labs=['1:1000 overnight','1:5000 1h RT','1:2000 1h RT']; keys=['E1','E3','E4']; samp=['FControl 1','FControl 2','FWARBM']
raw=pd.DataFrame([[l,s,Q[k][j],Q['EA'][j],Q[k][j]/Q['EA'][j]] for l,k in zip(labs,keys) for j,s in enumerate(samp)],
                 columns=['Probing','Sample','BRINP1 (integrated density, background-subtracted)','Actin (integrated density, background-subtracted)','BRINP1/actin'])
raw['BRINP1/actin relative to control mean']=raw.groupby('Probing')['BRINP1/actin'].transform(lambda v: v/v.iloc[:2].mean())
prism=raw.pivot(index='Probing',columns='Sample',values='BRINP1/actin relative to control mean').loc[labs,samp].reset_index()
prism2=raw.pivot(index='Probing',columns='Sample',values='BRINP1/actin').loc[labs,samp].reset_index()
fx='out/BRINP1_WB_fetal_brain_densitometry.xlsx'
with pd.ExcelWriter(fx) as w:
    prism.to_excel(w,sheet_name='Relative_to_control_mean',index=False)
    prism2.to_excel(w,sheet_name='BRINP1_actin_ratio',index=False)
    raw.to_excel(w,sheet_name='Raw_densitometry',index=False)
print(prism.round(3).to_string(index=False))

# ---- cell 859 | session 8039902e | 2026-11-22 12:49:18 | env python | status ok
from scipy.signal import find_peaks
FB=L(host.artifact_path('2a97f395-8884-4ee4-bca3-fbf783b05091')); FA=L(host.artifact_path('3d7286a0-8559-481d-9cb3-80b756a9965f'))
def peaks(im,yb,x0,x1,n,half=3,dist=45):
    prof=uniform_filter1d(255-im[yb-half:yb+half+1,x0:x1].mean(0),11); pk,pr=find_peaks(prof,prominence=2,distance=dist)
    pk=sorted(sorted(pk,key=lambda p:-pr['prominences'][list(pk).index(p)])[:n]); return [int(p+x0) for p in pk]
cB=peaks(FB,477,340,740,6); cA=peaks(FA,595,490,900,6)
print('BRINP1 lanes',cB,'actin lanes',cA)
def q(im,yb,cents,hh,hw,gap=3,bh=6):
    out=[];sat=[]
    for c in cents:
        lane=255-im[:,c-hw:c+hw]; band=lane[yb-hh:yb+hh+1]
        bgv=np.median(np.r_[lane[yb-hh-gap-bh:yb-hh-gap].ravel(),lane[yb+hh+gap:yb+hh+gap+bh].ravel()])
        out.append(float(np.clip(band-bgv,0,None).sum())); sat.append(float((im[yb-hh:yb+hh+1,c-hw:c+hw]<=2).mean()))
    return np.array(out),np.array(sat)
# band half-heights from row profiles
for nm,im,yb,cs in [('BRINP1',FB,477,cB),('actin',FA,595,cA)]:
    rp=(255-im[yb-30:yb+31,cs[0]-20:cs[-1]+20]).mean(1); print(nm,'row profile',np.round(rp[::3]-rp.min(),1))
vB,sB=q(FB,477,cB,hh=8,hw=24); vA,sA=q(FA,595,cA,hh=10,hw=26)
print('BRINP1',vB.round(0),'sat',sB.round(3)); print('actin',vA.round(0),'sat',sA.round(3))
r=vB/vA; print('ratio',r.round(4)); prism_c=[0.486649261,0.988037456,0.159760795]; prism_w=[0.693757266,0.682885766,0.430955698]
print('rel to ctrl mean', (r/r[:3].mean()).round(2)); print('Prism rel', (np.r_[prism_c,prism_w]/np.mean(prism_c)).round(2))

# ---- cell 861 | session 8039902e | 2026-11-22 12:49:46 | env python | status ok
cB=[377,441,500,566,631,697]; cA=[533,598,662,726,792,861]
vB,sB=q(FB,477,cB,hh=8,hw=25); vA,sA=q(FA,595,cA,hh=10,hw=27)
r=vB/vA; rel=r/r[:3].mean()
print('BRINP1',vB.round(0),'sat',sB.max()); print('actin',vA.round(0),'sat',sA.max()); print('ratio',r.round(4)); print('rel',rel.round(3))
print('ratio means C,W', r[:3].mean().round(4), r[3:].mean().round(4), 'fold', (r[3:].mean()/r[:3].mean()).round(2))
from scipy import stats
print('Welch', stats.ttest_ind(r[3:],r[:3],equal_var=False).pvalue.round(3), 'MW', stats.mannwhitneyu(r[3:],r[:3]).pvalue.round(2))
print('BRINP1 only fold', (vB[3:].mean()/vB[:3].mean()).round(2), 'actin rel', (vA/vA.mean()).round(2))
# robustness: different band/background windows
for hh,hw in [(6,22),(10,28),(12,25)]:
    a_,_=q(FB,477,cB,hh=hh,hw=hw); b_,_=q(FA,595,cA,hh=hh+2,hw=hw); rr=a_/b_; print(hh,hw,(rr/rr[:3].mean()).round(2), (rr[3:].mean()/rr[:3].mean()).round(2))

# ---- cell 862 | session 8039902e | 2026-11-22 12:50:17 | env python | status ok <-- TARGET
W,H=110,58
fig=plt.figure(figsize=(W*mm,H*mm))
bx,bw=16,46
for i,(im,box,lab,kda) in enumerate([(FB,(344,450,735,502),'BRINP1','88 kDa'),(FA,(499,561,896,623),'Actin','42 kDa')]):
    x0,y0,x1,y1=box; hgt=bw*(y1-y0)/(x1-x0); y=H-14-(i+1)*hgt-i*1.5
    ax=fig.add_axes([bx/W,y/H,bw/W,hgt/H]); ax.imshow(im[y0:y1,x0:x1],cmap='gray',vmin=0,vmax=255,aspect='auto',interpolation='none')
    ax.set_xticks([]);ax.set_yticks([]); [s_.set_linewidth(0.5) for s_ in ax.spines.values()]
    fig.text((bx-1)/W,(y+hgt/2)/H,lab,ha='right',va='center'); fig.text((bx+bw+0.8)/W,(y+hgt/2)/H,kda,ha='left',va='center')
for k,lab in enumerate(['Control','WARBM']):
    fig.text((bx+bw*(k*0.5+0.25))/W,(H-11.5)/H,lab,ha='center',va='bottom',fontsize=7.5,fontweight='bold')
    fig.lines.append(plt.Line2D([(bx+bw*k*0.5+2)/W,(bx+bw*(k+1)*0.5-2)/W],[(H-12)/H]*2,transform=fig.transFigure,color='black',lw=0.6))
fig.text(0.5/W,(H-0.5)/H,'a',fontsize=10,fontweight='bold',va='top'); fig.text(72/W,(H-0.5)/H,'b',fontsize=10,fontweight='bold',va='top')
ax=fig.add_axes([86/W,12/H,20/W,40/H])
for j,(v,c_) in enumerate([(rel[:3],'#bdbdbd'),(rel[3:],'#E07B39')]):
    ax.bar(j,v.mean(),width=0.6,color=c_,edgecolor='black',lw=0.6); ax.errorbar(j,v.mean(),yerr=v.std(ddof=1),color='black',lw=0.6,capsize=2)
    ax.scatter(j+np.array([-0.12,0,0.12]),v,s=12,facecolor='white',edgecolor='black',lw=0.6,zorder=3)
ax.plot([0,0,1,1],[2.12,2.2,2.2,2.12],color='black',lw=0.6); ax.text(0.5,2.24,'p = 0.84',ha='center',va='bottom',fontsize=7)
ax.set_xticks([0,1]); ax.set_xticklabels(['Control','WARBM']); ax.set_ylim(0,2.5)
ax.set_ylabel('BRINP1/actin\n(relative to control mean)',linespacing=1.0); ax.tick_params(width=0.6,length=2,labelsize=7)
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
fn='out/BRINP1_WB_fibroblasts_quantification.svg'; fig.savefig(fn); fig.savefig('wb2/prev_fib.png',dpi=250); plt.close(fig)
lab6=['Control 1','Control 2','Control 3','WARBM 1','WARBM 2','WARBM 3']
rawf=pd.DataFrame({'Lane':range(1,7),'Sample':lab6,'BRINP1 88 kDa (integrated density, background-subtracted)':vB.round(0),'Actin (integrated density, background-subtracted)':vA.round(0),'BRINP1/actin':r.round(4),'BRINP1/actin relative to control mean':rel.round(3),'Previous Prism value (BRINP1/actin)':np.r_[prism_c,prism_w].round(4)})
pr=pd.DataFrame({'Control':rel[:3].round(3),'WARBM':rel[3:].round(3)}); pr2=pd.DataFrame({'Control':r[:3].round(4),'WARBM':r[3:].round(4)})
fx='out/BRINP1_WB_fibroblasts_densitometry.xlsx'
with pd.ExcelWriter(fx) as w:
    pr.to_excel(w,sheet_name='Relative_to_control_mean',index=False); pr2.to_excel(w,sheet_name='BRINP1_actin_ratio',index=False); rawf.to_excel(w,sheet_name='Raw_densitometry',index=False)
print('ok')
