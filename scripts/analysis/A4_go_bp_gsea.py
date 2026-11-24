"""A4 - GSEA of GO biological processes restricted to the control-stable genes.

Produces
  results/analysis/GO_BP_GSEA_control_stable.xlsx
      sheets: criteria | FDR<0.05 | all_terms | figure_terms
  results/analysis/Additional_file_4_Table_S4_GO_BP_GSEA.xlsx
      identical copy, = Additional file 4 - Table S4 of the article
      (named "Additional_file_13_Table_S5_GO_BP_GSEA.xlsx" in the draft at the time).
  The 'figure_terms' sheet holds the 14 terms drawn in Fig. 1a.

Inputs
  data/rnaseq/deseq2_Patient_vs_Controle1.csv, deseq2_Patient_vs_Controle2.csv,
  deseq2_Controle1_vs_Controle2.csv            (A1 outputs)
  data/external/go_bp_msigdb.tsv.gz            (MSigDB 2026.1.Hs C5 GO:BP, exported by
                                                scripts/analysis/A4_go_bp_msigdb_export.R, msigdbr 26.1.1)

Method (unchanged from the original)
  Universe: one row per gene symbol (Ensembl id with the highest baseMean), Ctrl1 vs Ctrl2
  padj >= 0.05 (or NA) and |log2FC| < 0.5, Wald statistic present in both patient comparisons
  (10,180 genes). Rank = mean Wald statistic of Patient vs Ctrl1 and Patient vs Ctrl2.
  Weighted (p = 1) preranked GSEA; null = 10,000 random gene sets of matched size
  (numpy default_rng(7)); sets with 15-500 universe genes; BH FDR over all tested terms.

Source
  scripts/recovered/A4_GO_BP_GSEA_control_stable.py, session 8039902e:
  cell 54 (universe), cell 55 (GSEA), cell 62 (pretty term names), cell 64 (workbook),
  cell 71 (copy to the Additional-file workbook).

Deviations from the verbatim code
  * The cell that built the Fig. 1a term table `S` is not in the recovered slice. It is
    re-implemented from the rule written in the 'criteria' sheet (FDR < 0.05, size >= 50,
    ranked by FDR then |NES|, a term is dropped when its Jaccard overlap of universe genes
    with an already selected term of the same direction is >= 0.25, 7 up and 7 down) and
    checked against the reference 'figure_terms' sheet (data/derived/GO_BP_GSEA_control_stable.xlsx).
  * Paths, file names; the docx editing, figure drafts and prints are dropped (Fig. 1a itself
    is drawn by the figure scripts).
Runtime: about 1-2 min, ~2 GB RAM (10,000 x 10,180 permutation matrix).
"""
import sys
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'figures'))
from _common import DESEQ, EXTERNAL, ROOT  # noqa: E402

RES = ROOT / 'results' / 'analysis'
RES.mkdir(parents=True, exist_ok=True)
GO_SETS = EXTERNAL / 'go_bp_msigdb.tsv.gz'

# ---------------------------------------------------------------- universe (cell 54)
p1 = pd.read_csv(DESEQ['PvsC1'])
p2 = pd.read_csv(DESEQ['PvsC2'])
cc = pd.read_csv(DESEQ['C1vsC2'])


def bygene(d):
    d = d.dropna(subset=['gene_name'])
    d = d.loc[d.groupby('gene_name')['baseMean'].idxmax()]
    return d.set_index('gene_name')


g1, g2, g3 = bygene(p1), bygene(p2), bygene(cc)
m = (g1[['baseMean', 'log2FoldChange', 'stat', 'padj']]
     .join(g2[['log2FoldChange', 'stat', 'padj']], lsuffix='_PvsC1', rsuffix='_PvsC2')
     .join(g3[['log2FoldChange', 'stat', 'padj']].rename(columns=lambda c: c + '_C1vsC2')))
stab = ((m.padj_C1vsC2 >= 0.05) | m.padj_C1vsC2.isna()) & (m.log2FoldChange_C1vsC2.abs() < 0.5)
U = m[stab & m.stat_PvsC1.notna() & m.stat_PvsC2.notna()].copy()
U['rank'] = (U.stat_PvsC1 + U.stat_PvsC2) / 2
print('genes with symbol', len(m), '| control-stable', int(stab.sum()), '| universe', len(U))

# ---------------------------------------------------------------- GSEA (cell 55)
go = pd.read_csv(GO_SETS, sep='\t')
r = U['rank'].sort_values(ascending=False)
genes = r.index.values
a = np.abs(r.values)
N = len(r)
gidx = pd.Series(np.arange(N), index=genes)
sets = {}
srcid = {}
for (nm, src), gr in go.groupby(['gs_name', 'gs_exact_source']):
    v = np.unique(gidx.reindex(gr.gene_symbol.unique()).dropna().astype(int).values)
    if 15 <= len(v) <= 500:
        sets[nm] = v
        srcid[nm] = src
print('GO BP sets in file', go.gs_name.nunique(), '| tested', len(sets), '| universe', N)


def es_mat(P):  # P: (B, n) sorted positions
    w = a[P]
    cw = np.cumsum(w, 1) / w.sum(1, keepdims=True)
    n = P.shape[1]
    k = np.arange(n)[None, :]
    after = cw - (P - k) / (N - n)
    before = after - w / w.sum(1, keepdims=True)
    mx = after.max(1)
    mn = before.min(1)
    return np.where(mx >= -mn, mx, mn)


rng = np.random.default_rng(7)
B = 10000
perm = np.argsort(rng.random((B, N)), axis=1).astype(np.int16)
null = {}
for n in sorted({len(v) for v in sets.values()}):
    P = np.sort(perm[:, :n], axis=1).astype(np.int64)
    null[n] = es_mat(P)
del perm

rows = []
for k, v in sets.items():
    es = es_mat(v[None, :])[0]
    nu = null[len(v)]
    if es >= 0:
        p = (np.sum(nu >= es) + 1) / (np.sum(nu >= 0) + 1)
        nes = es / nu[nu >= 0].mean()
    else:
        p = (np.sum(nu <= es) + 1) / (np.sum(nu < 0) + 1)
        nes = -es / nu[nu < 0].mean()
    # leading edge
    pos = v
    w = a[pos]
    cw = np.cumsum(w) / w.sum()
    kk = np.arange(len(v))
    after = cw - (pos - kk) / (N - len(v))
    if es >= 0:
        le = genes[pos[:np.argmax(after) + 1]]
    else:
        before = after - w / w.sum()
        le = genes[pos[np.argmin(before):]]
    rows.append(dict(term=k, GO=srcid[k], size=len(v), ES=es, NES=nes, pval=p,
                     leading_edge=len(le), le_genes=','.join(le)))
res = pd.DataFrame(rows)
res['FDR'] = false_discovery_control(res.pval.values)
res = res.sort_values('pval')
sig = res.FDR < 0.05
print('FDR<0.05:', int(sig.sum()), 'up', int((sig & (res.NES > 0)).sum()),
      'down', int((sig & (res.NES < 0)).sum()))


# ---------------------------------------------------------------- Fig. 1a terms (rule of the criteria sheet)
def select_terms(res, n_per_dir=7, min_size=50, max_jaccard=0.25):
    cand = res[(res.FDR < 0.05) & (res['size'] >= min_size)].copy()
    cand['absNES'] = cand.NES.abs()
    picked = []
    for up in (True, False):
        c = cand[(cand.NES > 0) == up].sort_values(['FDR', 'absNES'], ascending=[True, False])
        kept = []
        for t in c.term:
            s = set(sets[t])
            if all(len(s & set(sets[u])) / len(s | set(sets[u])) < max_jaccard for u in kept):
                kept.append(t)
            if len(kept) == n_per_dir:
                break
        picked += kept
    return res[res.term.isin(picked)]


S = select_terms(res).sort_values('NES')


# ---------------------------------------------------------------- workbook (cells 62, 64, 71)
def pretty(t):
    s = t[5:].replace('_', ' ').lower()
    for a_, b_ in [('dna ', 'DNA '), ('rho ', 'Rho ')]:
        s = s.replace(a_, b_)
    return s[0].upper() + s[1:]


crit = pd.DataFrame({'item': ['Gene sets', 'Universe', 'Ranking', 'Test', 'Set size', 'Figure selection', 'Note on FDR'],
 'definition': ['MSigDB 2026.1.Hs, C5 GO Biological Process (7,538 sets; msigdbr 26.1.1)',
  '10,180 control-stable genes: genes with a gene symbol (19,987), Ctrl1 vs Ctrl2 padj >= 0.05 (or NA) and |log2FC| < 0.5, Wald statistic available in both patient comparisons',
  'mean of the DESeq2 Wald statistics of Patient vs Ctrl1 and Patient vs Ctrl2',
  'preranked GSEA, weighted (p = 1) enrichment score, 10,000 random gene sets of matched size, BH correction across all tested GO terms',
  '15–500 genes within the universe (2,551 GO terms tested)',
  'FDR < 0.05, size >= 50, ranked by FDR then |NES|, redundancy removed (Jaccard gene overlap < 0.25); 7 up and 7 down',
  'with 10,000 permutations the smallest attainable FDR here is 0.0067; reported as < 0.01']})
out = res.copy()
out['term'] = out.term.map(pretty)
xlsx = RES / 'GO_BP_GSEA_control_stable.xlsx'
with pd.ExcelWriter(xlsx) as w:
    crit.to_excel(w, sheet_name='criteria', index=False)
    out[out.FDR < 0.05].sort_values(['NES']).to_excel(w, sheet_name='FDR<0.05', index=False)
    out.to_excel(w, sheet_name='all_terms', index=False)
    S.assign(term=S.term.map(pretty)).to_excel(w, sheet_name='figure_terms', index=False)
shutil.copy(xlsx, RES / 'Additional_file_4_Table_S4_GO_BP_GSEA.xlsx')
print(len(out), 'terms tested;', int((out.FDR < 0.05).sum()), 'with FDR < 0.05')
print(S.assign(term=S.term.map(pretty))[['term', 'size', 'NES', 'FDR']].to_string(index=False))
print('written', xlsx)
