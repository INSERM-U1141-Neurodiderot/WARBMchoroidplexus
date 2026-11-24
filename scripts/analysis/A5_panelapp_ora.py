"""A5 - Over-representation of PanelApp neurodevelopmental panel genes among patient-changed genes.

Produces
  results/analysis/neurodevelopmental_panelapp_genes_patient.xlsx
      sheets: criteria | panel_enrichment | altered_NDD_genes
  results/analysis/Additional_file_5_Table_S5_PanelApp_NDD_genes.xlsx
      identical copy, = Additional file 5 - Table S5 of the article
      (68 changed diagnostic-grade genes; Fisher test per panel).

Inputs
  data/rnaseq/deseq2_Patient_vs_Controle1.csv, deseq2_Patient_vs_Controle2.csv,
  deseq2_Controle1_vs_Controle2.csv  (A1 outputs; one row per Ensembl id)
  data/external/panelapp/panel_<id>_v<version>.tsv  (cache of the 7 Genomics England PanelApp
      panels, all genes with their confidence level). If a file is missing it is downloaded
      from the PanelApp API at the exact version used in the article
      (https://panelapp.genomicsengland.co.uk/api/v1/panels/<id>/?version=<v>) and cached.

Method (unchanged from the original)
  Green genes (confidence level 3) of 7 panels. Changed gene: padj < 0.05 vs Ctrl1 and vs Ctrl2,
  same direction, |log2FC| >= 0.58 in both, control-stable (Ctrl1 vs Ctrl2 padj >= 0.05 or NA and
  |log2FC| < 0.5), baseMean >= 50. Background: expressed (baseMean >= 50) control-stable Ensembl
  genes. Fisher exact test (two-sided) per panel; FDR = p * n / rank(p) (as in the original, without
  the BH monotonicity step).

Source
  scripts/recovered/A5_PanelApp_overrepresentation.py, session 07c51fcf:
  cell 171 (DESeq2 table M), cell 194 (panel download), cell 195 (Fisher tests),
  cell 196 (panel abbreviations), cell 197 (workbook).

Deviations from the verbatim code
  * Cell 194 downloaded the then-current version of each panel on 2026-11-02; here the panel
    versions written in the article's Table S5 are requested explicitly and cached in
    data/external/panelapp/ so that the script runs offline afterwards.
  * Paths and file names; the manuscript editing, figure drafts and prints are dropped.
Runtime: a few seconds with the cache (about 30 s to download the 7 panels once).
"""
import sys
import json
import shutil
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'figures'))
from _common import DESEQ, EXTERNAL, ROOT  # noqa: E402

RES = ROOT / 'results' / 'analysis'
RES.mkdir(parents=True, exist_ok=True)
CACHE = EXTERNAL / 'panelapp'
API = 'https://panelapp.genomicsengland.co.uk/api/v1/panels/{pid}/?version={ver}'

# panel id -> (name, version used in the article, Table S5 'criteria' sheet)
PANELS = {285: ('Intellectual disability', '11.72'),
          162: ('Severe microcephaly', '9.58'),
          96: ('Malformations of cortical development', '8.11'),
          491: ('Cerebral malformation', '16.18'),
          179: ('Hydrocephalus', '5.18'),
          402: ('Early onset or syndromic epilepsy', '9.94'),
          230: ('Congenital cataracts', '8.15')}


def load_panel(pid, name, ver):
    """Gene table of one panel version, from the cache or the PanelApp API."""
    f = CACHE / f'panel_{pid}_v{ver}.tsv'
    if not f.exists():
        req = urllib.request.Request(API.format(pid=pid, ver=ver),
                                     headers={'Accept': 'application/json', 'User-Agent': 'Mozilla/5.0'})
        with urllib.request.urlopen(req, timeout=120) as resp:
            j = json.load(resp)
        assert str(j['version']) == ver, (pid, j['version'], ver)
        CACHE.mkdir(parents=True, exist_ok=True)
        pd.DataFrame({'panel_id': pid, 'panel_name': j['name'], 'version': j['version'],
                      'version_created': j.get('version_created'),
                      'gene_symbol': [g['gene_data']['gene_symbol'] for g in j['genes']],
                      'hgnc_id': [g['gene_data'].get('hgnc_id') for g in j['genes']],
                      'confidence_level': [str(g['confidence_level']) for g in j['genes']],
                      }).to_csv(f, sep='\t', index=False)
        print('downloaded', f.name)
    t = pd.read_csv(f, sep='\t', dtype=str)
    return t


# ---------------------------------------------------------------- panels (cell 194)
PG = {}
for pid, (nm, ver) in PANELS.items():
    t = load_panel(pid, nm, ver)
    PG[nm] = {'version': ver,
              'green': sorted({s for s, c in zip(t.gene_symbol, t.confidence_level) if str(c) == '3'})}
    print(f'{nm} v{ver}: {len(t)} genes, {len(PG[nm]["green"])} green')

# ---------------------------------------------------------------- DESeq2 table (cell 171)
R = {k: pd.read_csv(DESEQ[v]) for k, v in [('P1', 'PvsC1'), ('P2', 'PvsC2'), ('C', 'C1vsC2')]}
M = (R['P1'].set_index('Id')[['gene_name', 'baseMean', 'log2FoldChange', 'lfcSE', 'padj']]
     .join(R['P2'].set_index('Id')[['log2FoldChange', 'lfcSE', 'padj']], rsuffix='_2')
     .join(R['C'].set_index('Id')[['log2FoldChange', 'padj']], rsuffix='_C'))
M.columns = ['gene', 'baseMean', 'l1', 'se1', 'q1', 'l2', 'se2', 'q2', 'lC', 'qC']

# ---------------------------------------------------------------- Fisher tests (cell 195)
D = M.copy()
D['stable'] = ((D.qC >= 0.05) | D.qC.isna()) & (D.lC.abs() < 0.5)
D['chg'] = (D.q1 < 0.05) & (D.q2 < 0.05) & (np.sign(D.l1) == np.sign(D.l2))
D['big'] = D.chg & D.stable & (D[['l1', 'l2']].abs().min(axis=1) >= 0.58) & (D.baseMean >= 50)
expr = D[(D.baseMean >= 50) & D.stable]   # testable background: expressed, control-stable
rows = []
hits = {}
for nm, v in PG.items():
    s = set(v['green'])
    inn = expr.gene.isin(s)
    a = int((inn & expr.big).sum()); b = int((inn & ~expr.big).sum())
    c = int((~inn & expr.big).sum()); d = int((~inn & ~expr.big).sum())
    OR, p = fisher_exact([[a, b], [c, d]])
    rows.append([nm, len(s), int(D.gene.isin(s).sum()), int(inn.sum()), a, round(a / (a + b) * 100, 1),
                 round(c / (c + d) * 100, 1), round(OR, 2), p])
    hits[nm] = expr[inn & expr.big]
T = pd.DataFrame(rows, columns=['panel', 'green_genes', 'in_data', 'expressed_control_stable', 'changed_>=1.5x',
                                '%changed', '%background', 'OR', 'p'])
T['FDR'] = np.minimum(1, T.p * len(T) / T.p.rank())
U = (pd.concat([h.assign(panel=nm) for nm, h in hits.items()])
     .groupby('gene').agg(panels=('panel', lambda s: '; '.join(sorted(set(s)))), baseMean=('baseMean', 'first'),
                          l1=('l1', 'first'), l2=('l2', 'first'), lC=('lC', 'first')))
U['mean_lfc'] = (U.l1 + U.l2) / 2
U = U.sort_values('mean_lfc')

# ---------------------------------------------------------------- abbreviations (cell 196)
short = {'Intellectual disability': 'ID', 'Severe microcephaly': 'MIC', 'Malformations of cortical development': 'MCD',
         'Cerebral malformation': 'CM', 'Hydrocephalus': 'HYD', 'Early onset or syndromic epilepsy': 'EPI',
         'Congenital cataracts': 'CAT'}
U['panels'] = U.panels.apply(lambda s: ','.join(short[x.strip()] for x in s.split(';')))

# ---------------------------------------------------------------- workbook (cell 197)
out_x = RES / 'neurodevelopmental_panelapp_genes_patient.xlsx'
with pd.ExcelWriter(out_x) as w:
    pd.DataFrame({'item': ['Source', 'Panels (version)', 'Gene class', 'Patient change', 'Control agreement',
                           'Expression filter', 'Enrichment test'],
                  'definition': ['Genomics England PanelApp, downloaded 2026-11-02',
                                 '; '.join(f"{k} (v{v['version']})" for k, v in PG.items()),
                                 'Green (diagnostic-grade) genes only',
                                 'padj<0.05 vs Ctrl1 and vs Ctrl2, same direction, |log2FC| >= 0.58 (1.5-fold) in both',
                                 'Ctrl1 vs Ctrl2 padj >= 0.05 (or NA) and |log2FC| < 0.5', 'baseMean >= 50',
                                 'Fisher exact test vs all expressed control-stable genes']}
                 ).to_excel(w, sheet_name='criteria', index=False)
    T.to_excel(w, sheet_name='panel_enrichment', index=False)
    (U.rename(columns={'l1': 'log2FC_vs_Ctrl1', 'l2': 'log2FC_vs_Ctrl2', 'lC': 'log2FC_Ctrl1_vs_Ctrl2'})
      .reset_index().to_excel(w, sheet_name='altered_NDD_genes', index=False))
shutil.copy(out_x, RES / 'Additional_file_5_Table_S5_PanelApp_NDD_genes.xlsx')
print(T.round(4).to_string(index=False))
print(len(U), 'unique genes; up', int((U.mean_lfc > 0).sum()), 'down', int((U.mean_lfc < 0).sum()))
print('written', out_x)
