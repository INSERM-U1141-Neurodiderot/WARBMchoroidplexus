"""A2 - Symbol-level merge of the 3 DESeq2 contrasts with control-agreement flags,
Table S2 (genes changed vs both control lines) and Table S3 (curated modules + module GSEA).

Produces (results/analysis/):
    DE_all_genes_symbol_level.csv      reference copy: data/rnaseq/DE_all_genes_symbol_level.csv
                                       (read by Fig. S9b; one row per gene symbol)
    Additional_file_2_-_Table_S2.xlsx  Additional file 2 - Table S2 (4,938 genes changed vs both
                                       control lines, same direction; controls_similar flag)
    Additional_file_3_-_Table_S3.xlsx  Additional file 3 - Table S3 (curated modules per theme +
                                       "GSEA results" sheet: NES / FDR per module and comparison)

Inputs:
    data/rnaseq/diffanaresultsannotation_deseq2_Experiment1-normalisation_rawCountMatrix.xlsx
        (lanes summed per culture = the Eoulsan rawPooledCountMatrix, artifact f7b980ab, which
        is exactly the lane sum of this matrix and is therefore not stored)
    data/rnaseq/deseq2_*.csv                      (A1 outputs, reference copies) -> Table S2
    data/derived/development_results.xlsx, trafficking_results.xlsx, primary_cilia_results.xlsx,
        metabolic_modules_results.xlsx, metabolic_control_stable_results.xlsx,
        secretion_modes_gsea.csv                  (A3 / module-GSEA outputs, reference copies) -> Table S3
    data/derived/Table_S2_curated_modules_revised-nov-4th.xlsx
        (module-definition workbook, member "Additional files/Additional file 9 - Table S2.xlsx"
        of revised-nov-4th.zip, artifact ea4ab0da; identical to session input eb1fe38b)

Source: scripts/recovered/A2_merge_flags_DE_all_genes_and_TableS2.py
    - DE_all_genes_symbol_level.csv: session 8039902e cells 737, 738, 739 (merge + flags) and
      751 (TARGET; column renaming and write). PyDESeq2 0.5.4, 9 cultures, rowSum >= 10,
      design ~condition, default settings; one row per gene symbol = Ensembl id with the
      highest baseMean.
    - Table S3: session 8039902e cells 198-199 (TARGET). Cell 199 wrote
      "Additional file 9 - Table S2 (v2).xlsx" (= data/derived/Additional_file_2_-_Table_S2__v2_.xlsx);
      the article renumbered it Additional file 3 - Table S3.
    - Table S2 (4,938 genes): NO cell in the recovered history writes it (it was "Additional
      file 10 - Table S3" in revised-nov-4th.zip and was renamed later). It is REBUILT here from
      the definition in its own README sheet; the rebuild is checked cell by cell against the
      published file.

Deviations from the verbatim code:
    - host.artifacts()/artifact_path lookups replaced by the repository files above.
    - Cells 739-750 also downloaded PanelApp panels and ran ORA/GSEA for the collaborator
      workbooks (Collab_A/Collab_B_*.xlsx) written by cell 751; that part is not about this item
      and is dropped. Only the DE table written by cell 751 is kept.
    - Table S3: README label "Additional file 9: Table S2" -> "Additional file 3: Table S3" (the
      only difference between the cell-199 output and the published file); the module
      definitions are read from the revised-nov-4th workbook directly instead of extracting it
      from the zip to t2_old.xlsx.
    - Table S2: reconstructed (see above). Sort = controls_similar (TRUE first), direction
      (down, up), then padj Patient vs Ctrl1 (stable sort, ties kept in Ensembl-id order), which
      is the row order of the published file.

Run:  python scripts/analysis/A2_merge_flags_tableS2.py      (about 30 s)
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "figures"))
from _common import DESEQ, DERIVED, RNASEQ, ROOT, RAW_COUNTS, CULTURES  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from pydeseq2.dds import DeseqDataSet  # noqa: E402
from pydeseq2.ds import DeseqStats  # noqa: E402

OUT = ROOT / "results" / "analysis"
OUT.mkdir(parents=True, exist_ok=True)
POOLED_NAMES = ['Control-cell-line1_1', 'Control-cell-line1_4', 'Control-cell-line1_5',
                'Control-cell-line2_1', 'Control-cell-line2_4', 'Control-cell-line2_5',
                'Patient-cells_3', 'Patient-cells_4', 'Patient-cells_5']


def read_pooled_counts():
    """Equivalent of the Eoulsan rawPooledCountMatrix.xlsx read in cell 737 (artifact f7b980ab):
    its counts are exactly the lane sums (a + b) of the rawCountMatrix, so it is rebuilt here
    instead of storing an 8 MB duplicate. Cultures 2025-328..342 map, in order, to POOLED_NAMES."""
    r = pd.read_excel(RAW_COUNTS, engine="openpyxl")
    out = r[["Id", "Gene name", "EnsemblID"]].copy()
    for c, n in zip(CULTURES, POOLED_NAMES):
        out[n] = r[c + "a"] + r[c + "b"]
    return out
OLD_MODULES = DERIVED / "Table_S2_curated_modules_revised-nov-4th.xlsx"


# =============================================================================
# 1. DE_all_genes_symbol_level.csv  (cells 737-739, 751)
# =============================================================================
def de_symbol_level():
    raw = read_pooled_counts()                                                     # cell 737
    S = ['Control-cell-line1_1', 'Control-cell-line1_4', 'Control-cell-line1_5',   # cell 738
         'Control-cell-line2_1', 'Control-cell-line2_4', 'Control-cell-line2_5',
         'Patient-cells_3', 'Patient-cells_4', 'Patient-cells_5']
    cnt = raw.set_index('Id')[S].round().astype(int)
    cnt = cnt[cnt.sum(axis=1) >= 10]
    meta = pd.DataFrame({'condition': ['C1'] * 3 + ['C2'] * 3 + ['P'] * 3}, index=S)
    dds = DeseqDataSet(counts=cnt.T, metadata=meta, design='~condition', quiet=True)
    dds.deseq2()
    res = {}
    for name, (a, b) in {'PvsC1': ('P', 'C1'), 'PvsC2': ('P', 'C2'), 'C1vsC2': ('C1', 'C2')}.items():
        st = DeseqStats(dds, contrast=['condition', a, b], quiet=True)
        st.summary()
        res[name] = st.results_df
    ann = raw.set_index('Id')[['Gene name', 'EnsemblID']]
    de = pd.concat({k: v[['baseMean', 'log2FoldChange', 'stat', 'padj']] for k, v in res.items()}, axis=1)
    de.columns = [f'{b}_{a}' for a, b in de.columns]
    de = de.join(ann)
    print('genes tested:', len(cnt))

    # cell 739: one row per symbol (highest baseMean) + flags
    g = de.dropna(subset=['Gene name']).copy()
    g = g.sort_values('baseMean_PvsC1', ascending=False).drop_duplicates('Gene name').set_index('Gene name')
    g['changed'] = ((g.padj_PvsC1 < 0.05) & (g.padj_PvsC2 < 0.05)
                    & (np.sign(g.log2FoldChange_PvsC1) == np.sign(g.log2FoldChange_PvsC2)))
    g['controls_similar'] = ((g.padj_C1vsC2 >= 0.05) | g.padj_C1vsC2.isna()) & (g.log2FoldChange_C1vsC2.abs() < 0.5)
    g['keep'] = g.changed & g.controls_similar
    g['mean_stat'] = (g.stat_PvsC1 + g.stat_PvsC2) / 2
    g['mean_lfc'] = (g.log2FoldChange_PvsC1 + g.log2FoldChange_PvsC2) / 2
    cs = g[g.controls_similar & g.stat_PvsC1.notna() & g.stat_PvsC2.notna()]
    print('symbols:', len(g), '| changed:', int(g.changed.sum()), '| changed & controls similar:',
          int(g.keep.sum()), '| control-stable universe:', len(cs))

    # cell 751
    ren = {'baseMean_PvsC1': 'baseMean', 'log2FoldChange_PvsC1': 'log2FC_Patient_vs_Ctrl1',
           'padj_PvsC1': 'padj_Patient_vs_Ctrl1', 'log2FoldChange_PvsC2': 'log2FC_Patient_vs_Ctrl2',
           'padj_PvsC2': 'padj_Patient_vs_Ctrl2', 'log2FoldChange_C1vsC2': 'log2FC_Ctrl1_vs_Ctrl2',
           'padj_C1vsC2': 'padj_Ctrl1_vs_Ctrl2', 'changed': 'changed_vs_both_controls',
           'controls_similar': 'control_lines_similar', 'keep': 'changed_and_controls_similar',
           'mean_lfc': 'patient_mean_log2FC'}
    g.rename(columns=ren).to_csv(OUT / 'DE_all_genes_symbol_level.csv')


# =============================================================================
# 2. Table S2: genes changed vs both control lines (rebuilt, see docstring)
# =============================================================================
def table_s2():
    d = {k: pd.read_csv(v, index_col=0) for k, v in DESEQ.items()}
    p1, p2, cc = d['PvsC1'], d['PvsC2'].reindex(d['PvsC1'].index), d['C1vsC2'].reindex(d['PvsC1'].index)
    sel = (p1.padj < 0.05) & (p2.padj < 0.05) & (np.sign(p1.log2FoldChange) == np.sign(p2.log2FoldChange))
    T = pd.DataFrame({'Ensembl_ID': p1.index, 'gene_name': p1.gene_name, 'baseMean': p1.baseMean})
    for k, r in [('PvsC1', p1), ('PvsC2', p2)]:
        for c in ['log2FoldChange', 'lfcSE', 'stat', 'pvalue', 'padj']:
            T[f'{c}_{k}'] = r[c]
    T['log2FoldChange_C1vsC2'] = cc.log2FoldChange
    T['padj_C1vsC2'] = cc.padj
    T = T[sel].copy()
    T['direction'] = np.where(T.log2FoldChange_PvsC1 > 0, 'up', 'down')
    T['controls_similar'] = ((T.padj_C1vsC2 >= 0.05) | T.padj_C1vsC2.isna()) & (T.log2FoldChange_C1vsC2.abs() < 0.5)
    # published order: controls_similar first, then down / up, then padj Patient vs Ctrl1
    T['_o'] = ~T.controls_similar
    T = T.sort_values(['_o', 'direction', 'padj_PvsC1'], kind='stable').drop(columns='_o').reset_index(drop=True)

    n, up = len(T), int((T.direction == 'up').sum())
    cs = T[T.controls_similar]
    cs_up = int((cs.direction == 'up').sum())
    readme = pd.DataFrame({
        'item': ['Genes', 'Criterion', 'Control-stable', 'Columns'],
        'definition': [
            f'{n:,} genes changed in patient fibroblasts against both control lines in the same direction '
            f'({up:,} up, {n - up:,} down).',
            'DESeq2 Wald test, padj < 0.05 in Patient vs control line 1 and in Patient vs control line 2, '
            'same sign; no fold-change threshold.',
            f'controls_similar = TRUE for {len(cs):,} genes ({cs_up:,} up, {len(cs) - cs_up:,} down) for which '
            'the two control lines did not differ (padj ≥ 0.05 or not tested, and |log2FC| < 0.5); '
            'only these were interpreted.',
            'log2 fold changes and adjusted p values for each comparison; C1vsC2 = control line 1 vs control line 2.']})
    with pd.ExcelWriter(OUT / 'Additional_file_2_-_Table_S2.xlsx') as w:
        readme.to_excel(w, sheet_name='README', index=False)
        T.to_excel(w, sheet_name='Table S2', index=False)
    print(f'Table S2: {n} genes ({up} up, {n - up} down); controls_similar {len(cs)} '
          f'({cs_up} up, {len(cs) - cs_up} down)')


# =============================================================================
# 3. Table S3: curated modules + module GSEA results  (cells 198-199)
# =============================================================================
def table_s3():
    def X(fn):
        return pd.ExcelFile(DERIVED / fn)
    cmap = {'Patient vs Controle1': 'Patient vs Ctrl1', 'Patient vs Controle2': 'Patient vs Ctrl2',
            'Controle1 vs Controle2': 'Ctrl1 vs Ctrl2',
            'PvsC1': 'Patient vs Ctrl1', 'PvsC2': 'Patient vs Ctrl2', 'C1vsC2': 'Ctrl1 vs Ctrl2'}
    rows = []

    def add3(df, theme, modcol='module', concol='contrast'):
        for r in df.itertuples():
            rows.append(dict(theme=theme, module=getattr(r, modcol),
                             comparison=cmap.get(getattr(r, concol), getattr(r, concol)),
                             n_genes=getattr(r, 'size', np.nan), NES=r.NES, FDR=r.FDR))

    def addcs(df, theme, ncol):
        for r in df.itertuples():
            rows.append(dict(theme=theme, module=r.module, comparison='Patient, control-stable genes',
                             n_genes=getattr(r, ncol), NES=r.NES, FDR=r.FDR))

    for fn, theme, s3, scs, ncol in [
            ('development_results.xlsx', 'Proliferation and development', 'GSEA_modules_3_contrasts',
             'GSEA_control_stable', 'n_control_stable_genes'),
            ('trafficking_results.xlsx', 'Intracellular trafficking and autophagy', 'GSEA_modules_3_contrasts',
             'GSEA_control_stable', 'n_control_stable_genes'),
            ('primary_cilia_results.xlsx', 'Primary cilium', 'GSEA_3_contrasts', 'GSEA_control_stable', None)]:
        xf = X(fn)
        a = xf.parse(s3)
        b = xf.parse(scs)
        add3(a, theme)
        addcs(b, theme, ncol or [c for c in b.columns if 'n_' in c][0])
    mm = X('metabolic_modules_results.xlsx').parse('GSEA_modules')
    add3(mm, 'Energy and lipid metabolism')
    mcs = X('metabolic_control_stable_results.xlsx').parse('module_GSEA_control_stable')
    addcs(mcs, 'Energy and lipid metabolism', 'n_control_stable_genes')
    sg = pd.read_csv(DERIVED / 'secretion_modes_gsea.csv')
    for r in sg.itertuples():
        rows.append(dict(theme='Secretion modes', module=r.Term,
                         comparison=(cmap.get(r.contrast, r.contrast) if r.contrast != 'patient, control-stable genes'
                                     else 'Patient, control-stable genes'),
                         n_genes=r.size, NES=r.NES, FDR=r.FDR))
    R = pd.DataFrame(rows)
    R['comparison'] = R.comparison.replace({'Patient vs Controle1': 'Patient vs Ctrl1'})
    W = R.pivot_table(index=['theme', 'module'], columns='comparison', values=['NES', 'FDR'], aggfunc='first')
    order = ['Patient vs Ctrl1', 'Patient vs Ctrl2', 'Ctrl1 vs Ctrl2', 'Patient, control-stable genes']
    W = W.reindex(columns=pd.MultiIndex.from_product([['NES', 'FDR'], order]))
    W.columns = [f'{a} | {b}' for a, b in W.columns]
    W = W.reset_index().round(4)

    old = pd.ExcelFile(OLD_MODULES)
    with pd.ExcelWriter(OUT / 'Additional_file_3_-_Table_S3.xlsx') as w:
        for s in old.sheet_names:
            df = old.parse(s)
            if s == 'README':
                df = pd.concat([df, pd.DataFrame({
                    'item': ['GSEA results'],
                    'definition': ['Sheet "GSEA results": NES and Benjamini–Hochberg FDR of each module in each '
                                   'DESeq2 comparison (Patient vs Ctrl1, Patient vs Ctrl2, Ctrl1 vs Ctrl2) and '
                                   'restricted to the 10,180 control-stable genes. FDR was computed across the '
                                   'modules of each theme.']})])
                # published numbering (deviation: label only)
                df['definition'] = df['definition'].str.replace('Additional file 9: Table S2',
                                                                'Additional file 3: Table S3', regex=False)
            df.to_excel(w, sheet_name=s, index=False)
        W.to_excel(w, sheet_name='GSEA results', index=False)
    print('Table S3: sheets', old.sheet_names + ['GSEA results'], '| GSEA results', W.shape)


if __name__ == '__main__':
    de_symbol_level()
    table_s2()
    table_s3()
    print('written to', OUT)
