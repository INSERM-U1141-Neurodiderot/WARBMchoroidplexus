# A6_A7: BAM parsing (bamnostic): per-position base counts at c.68 (chr2:135,052,479), splice junctions and per-base depth over RAB3GAP1 (chr2:135,052,289-135,176,667)
# Recovered verbatim from the Claude Science execution log (project proj_4f2940a7e739).
# Target cell(s): session 8039902e cell 543, session 8039902e cell 545
# Automatic backward slice: only the cells that define names or write files needed by the targets are kept, in execution order.
# Each KERNEL block started from a fresh Python process; run the blocks in order.
# host.artifact_path('<version_id>') works only inside Claude Science; elsewhere replace it with the path to the file listed below.
# Artifact versions referenced:
#   0dc7ff42-6d96-4fe7-8149-012bcb88d551  ->  filtered_mapper_results_Control-cell-line11.bai
#   4525ccd8-5d26-41b5-b8f4-61d392d463e4  ->  filtered_mapper_results_Control-cell-line14.bam
#   4b5fe3e6-1312-4601-90f5-952cb3d6f652  ->  filtered_mapper_results_Control-cell-line15.bai
#   7157f24c-e11c-4e18-80a2-f9c5feb69662  ->  filtered_mapper_results_Control-cell-line24.bam
#   7afefd97-8bc5-4b82-a770-7fd12e4d9cee  ->  filtered_mapper_results_Control-cell-line15.bam
#   7db6f6d6-b046-4a33-a6bb-3a0cf44cfc47  ->  filtered_mapper_results_Control-cell-line11.bam
#   886995f1-c38f-442c-9f33-66b6589b1b38  ->  filtered_mapper_results_Control-cell-line25.bai
#   9365de61-1dde-42de-9db1-3f2776ce7ee3  ->  filtered_mapper_results_Control-cell-line24.bai
#   a4b05e2f-50de-4895-b85b-3d03353c5f3c  ->  filtered_mapper_results_Patient-cells3.bam
#   a51c6c03-2820-4f12-8d40-bf8d685c91cf  ->  filtered_mapper_results_Control-cell-line25.bam
#   a733089e-8cf6-47ed-8c12-81e4a1a37052  ->  filtered_mapper_results_Patient-cells5.bam
#   a86f78ad-98bc-47cd-9061-742b997a49f1  ->  filtered_mapper_results_Patient-cells4.bai
#   ac7c2e00-a2f1-4574-bf70-44c7df579a87  ->  filtered_mapper_results_Patient-cells3.bai
#   af0b0449-1e4c-49b2-bb2b-b59bd297542c  ->  filtered_mapper_results_Control-cell-line14.bai
#   daf98677-a8d1-4690-ada9-cbb8cb8ae1d2  ->  filtered_mapper_results_Control-cell-line21.bam
#   eb0c4bcb-9ec3-4d82-835a-f9e358b90e3a  ->  filtered_mapper_results_Patient-cells4.bam
#   ef395eb6-2612-4bcd-b47e-0cb91ef60c0f  ->  filtered_mapper_results_Control-cell-line21.bai
#   fa7a81a4-f8e1-46a6-970f-e70b9930bdee  ->  filtered_mapper_results_Patient-cells5.bai

# ============================================================================
# KERNEL 1a459a56 (session 8039902e, conda env 'python') -- the cells below ran in one Python process
# ============================================================================

# ---- cell 536 | session 8039902e | 2026-11-16 14:43:22 | env python | status ok
import bamnostic as bs, os, collections, itertools
V={'Ctrl-11':('daf98677-a8d1-4690-ada9-cbb8cb8ae1d2','ef395eb6-2612-4bcd-b47e-0cb91ef60c0f')}
bams={'CL1_1':'7db6f6d6-b046-4a33-a6bb-3a0cf44cfc47','CL1_4':'4525ccd8-5d26-41b5-b8f4-61d392d463e4','CL1_5':'7afefd97-8bc5-4b82-a770-7fd12e4d9cee',
      'CL2_1':'daf98677-a8d1-4690-ada9-cbb8cb8ae1d2','CL2_4':'7157f24c-e11c-4e18-80a2-f9c5feb69662','CL2_5':'a51c6c03-2820-4f12-8d40-bf8d685c91cf',
      'P_3':'a4b05e2f-50de-4895-b85b-3d03353c5f3c','P_4':'eb0c4bcb-9ec3-4d82-835a-f9e358b90e3a','P_5':'a733089e-8cf6-47ed-8c12-81e4a1a37052'}
bais={'CL1_1':'0dc7ff42-6d96-4fe7-8149-012bcb88d551','CL1_4':'af0b0449-1e4c-49b2-bb2b-b59bd297542c','CL1_5':'4b5fe3e6-1312-4601-90f5-952cb3d6f652',
      'CL2_1':'ef395eb6-2612-4bcd-b47e-0cb91ef60c0f','CL2_4':'9365de61-1dde-42de-9db1-3f2776ce7ee3','CL2_5':'886995f1-c38f-442c-9f33-66b6589b1b38',
      'P_3':'ac7c2e00-a2f1-4574-bf70-44c7df579a87','P_4':'a86f78ad-98bc-47cd-9061-742b997a49f1','P_5':'fa7a81a4-f8e1-46a6-970f-e70b9930bdee'}
p=host.artifact_path(bams['P_3']); print(p, os.path.exists(p), os.path.exists(host.artifact_path(bais['P_3'])))
b=bs.AlignmentFile(p,'rb',index_filename=host.artifact_path(bais['P_3']))
h=b.header
print(type(h)); 
txt=b.text if hasattr(b,'text') else ''
print(str(txt)[:1500])
reads=list(itertools.islice(b,20000))
fl=collections.Counter((r.flag & 1, r.flag&64, r.flag&128) for r in reads); ln=collections.Counter(r.query_length for r in reads)
print(fl.most_common(5), ln.most_common(5))
print(reads[0])

# ---- cell 539 | session 8039902e | 2026-11-16 14:44:28 | env python | status ok
import re, numpy as np, pandas as pd
REG=('2',135052289,135176667)
res={}
for s in bams:
    b=bs.AlignmentFile(host.artifact_path(bams[s]),'rb',index_filename=host.artifact_path(bais[s]))
    sid=re.findall(r'reads_(\d+[a-z]?)_file',b.text.decode() if isinstance(b.text,bytes) else b.text)
    junc=collections.Counter(); base=collections.defaultdict(collections.Counter); strand=collections.Counter(); n=0
    for r in b.fetch(*REG):
        if r.flag & 0x904: continue
        n+=1; strand['-' if r.flag&16 else '+']+=1
        pos=r.reference_start; q=0; seq=r.query_sequence
        for op,l in r.cigartuples:
            if op in (0,7,8):
                for k in range(l): base[pos+k+1][seq[q+k]]+=1
                pos+=l; q+=l
            elif op==1 or op==4: q+=l
            elif op==2: pos+=l
            elif op==3: junc[(pos, pos+l+1)]+=1; pos+=l   # (last exonic base, first exonic base) 1-based
    res[s]=dict(sid=sid[:1],n=n,strand=strand,junc=junc,base=base)
    print(s,sid[:1],n,dict(strand))

# ---- cell 540 | session 8039902e | 2026-11-16 14:44:42 | env python | status ok
J=collections.Counter()
for s in res: J.update(res[s]['junc'])
main=sorted([k for k,v in J.items() if v>=50])
# canonical chain: greedy from donors
print(len(main))
for k in main: print(k, k[1]-k[0], J[k], 'P:',sum(res[s]['junc'][k] for s in res if s.startswith('P')))

# ---- cell 541 | session 8039902e | 2026-11-16 14:45:12 | env python | status ok
ex=[(135052289,main[0][0])]+[(main[i][1], main[i+1][0]) for i in range(len(main)-1)]+[(main[-1][1],135176667)]
for i,e in enumerate(ex,1): print(i,e,e[1]-e[0]+1)
don={k[0]:i for i,k in enumerate(main,1)}; acc={k[1]:i+1 for i,k in enumerate(main,1)}
rows=[]
for k,v in J.items():
    if k in main: continue
    per={s:res[s]['junc'][k] for s in res}
    if v>=3: rows.append((k,don.get(k[0]),acc.get(k[1]),v,per))
for r in sorted(rows,key=lambda x:-x[3])[:15]: print(r[0],'exon',r[1],'->',r[2],r[3],{s:c for s,c in r[4].items() if c})

# ---- cell 543 | session 8039902e | 2026-11-16 14:46:27 | env python | status ok <-- TARGET
C_all=collections.defaultdict(collections.Counter)
for s in res:
    if not s.startswith('P'):
        for pos,c in res[s]['base'].items(): C_all[pos].update(c)
def cons(a,b): return ''.join((C_all[p].most_common(1)[0][0] if C_all[p] else 'N') for p in range(a,b+1))
exons=ex[:-1]+[(135168545,135168749)]
mrna=''; gmap=[]
for a,b in exons: mrna+=cons(a,b); gmap+=list(range(a,b+1))
st=gmap.index(135052479)-67
code={'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L','ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V','TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P','ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A','TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E','TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R','AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G'}
def tr(s): return ''.join(code.get(s[i:i+3],'X') for i in range(0,len(s)-2,3))
cds=mrna[st:]; prot=tr(cds); stop=prot.find('*')
print('start codon',cds[:3],'codon23',cds[66:69], 'protein len',stop, prot[:30], 'N in cds',cds[:stop*3].count('N'))
print('stop genomic', gmap[st+stop*3], 'exon of stop', next(i for i,(a,b) in enumerate(exons,1) if a<=gmap[st+stop*3]<=b))
# frame effect of deleting exons 11-16 (my numbering)
L={i:b-a+1 for i,(a,b) in enumerate(exons,1)}
print('del 11-16 nt',sum(L[i] for i in range(11,17)), sum(L[i] for i in range(11,17))%3)
cds_del=''.join(cons(a,b) for i,(a,b) in enumerate(exons,1) if not 11<=i<=16)
gm_del=[p for i,(a,b) in enumerate(exons,1) if not 11<=i<=16 for p in range(a,b+1)]
st2=gm_del.index(135052479)-67; pd_=tr(cds_del[st2:]); s2=pd_.find('*')
print('deleted protein len',s2,'stop exon', next(i for i,(a,b) in enumerate(exons,1) if a<=gm_del[st2+s2*3]<=b), 'new aa after junction', pd_[ (sum(L[i] for i in range(1,11))-st)//3 : s2])

# ---- cell 544 | session 8039902e | 2026-11-16 14:47:01 | env python | status ok
import requests
g=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',params=dict(db='nuccore',id='NM_012233.3',rettype='gb',retmode='text'),timeout=30).text
exf=re.findall(r'\n     exon\s+(\d+)\.\.(\d+)\s*\n\s+/gene="RAB3GAP1"(?:\s*\n\s+/gene_synonym="[^"]*")?\s*\n\s+/inference="[^"]*"\s*\n\s+/number=(\d+)',g)
if not exf: exf=re.findall(r'\n     exon\s+(\d+)\.\.(\d+)[\s\S]*?/number=(\d+)',g)
cdsm=re.search(r'\n     CDS\s+(\d+)\.\.(\d+)',g); print('CDS',cdsm.groups(), 'n exons',len(exf))
seq=''.join(re.findall(r'[acgt]+',g.split('ORIGIN')[1])).upper()
print([ (n,int(b)-int(a)+1) for a,b,n in exf])
print(seq[int(cdsm.group(1))-1:int(cdsm.group(1))+80])

# ---- cell 545 | session 8039902e | 2026-11-16 14:47:15 | env python | status ok <-- TARGET
ft=g.split('ORIGIN')[0]
ex_ref=[(int(a),int(b)) for a,b in re.findall(r'\n     exon\s+(\d+)\.\.(\d+)',ft)]
print(len(ex_ref), [b-a+1 for a,b in ex_ref])
print([L[i] for i in range(1,24)])
# locate each of my consensus exons (2..22) in RefSeq mRNA
for i in range(2,23):
    a,b=exons[i-1]; s_=cons(a,b); k=seq.find(s_[5:-5])
    rn=next((n for n,(x,y) in enumerate(ex_ref,1) if x<=k+6<=y),None)
    print(i,'->RefSeq exon',rn, end='; ')
