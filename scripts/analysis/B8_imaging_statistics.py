"""B8 - Re-check in Python of the statistics of the imaging quantifications (Prism 10.3.1).

Re-runs, for every imaging panel of the article, the two-group tests on the source values of
data/imaging/Analysis-Resume_Truchon-Dufour-Noel-et-al.xlsx and compares them with
  (1) the GraphPad Prism results pasted in the same workbook (test, P value, U / t), and
  (2) the test, p-value statement and n (ROIs / images / cells, fetuses) given in the figure
      legends of the submitted manuscript (Truchon-Dufour-Noel-et-al_FBCNS_261122; panel labels
      follow the numbering of version 261128, legends n unchanged).
Panels: Fig. 2b-c, 3b-f, 4b-f, 5b-d, 6d, 7b-c and S4b (Additional file 9); plus the BRINP1 western
blot statistics re-checked in cell 826 (Additional file 2 - Fig. S1b).
Numbering in versions up to 261122: 2d -> 6d, 3b-c -> 7b-c, 6b-c -> 2b-c, 7b-f -> 3b-f,
S4b in Additional file 10 -> Additional file 9; BRINP1 blot Fig. 1g / Additional file 7e ->
Additional file 2 - Fig. S1.

Outputs (results/analysis/imaging_statistics_recheck.xlsx)
  tests          one row per comparison: n, mean +/- SEM, % change, Mann-Whitney (two-sided),
                 Welch, Student, Levene, F test of variances, Shapiro-Wilk; test used by Prism and
                 its P value; test and p statement of the legend; agreement flags
  n_fetuses      per sheet / group: n, images, sections, fetuses in the workbook vs the legend
  prism_tables   every Prism result block found in the workbook (parsed)
  western_blot   cell 826 (team Prism values hard-coded in the original cell) + one-way ANOVA
                 with Sidak multiple comparisons (formerly Additional file 7e)
  iba1_chp       cell 929, only with --iba1-workbook (older Analysis-Resume_2601023.xlsx, sheet
                 ChP-IBA1-cell-density; IBA1 is not part of this article, file not in data/).
                 The verbatim cell read the control block one column to the right of its
                 'DAPI+ cells' header (col 18 instead of 17); both versions are written.

Source: scripts/recovered/B8_imaging_statistics_rechecks.py, session 8039902e cells 563-564
(col(), summ(): Mann-Whitney two-sided + Welch + Shapiro on every sheet), 565 (TARGET: Student
t-test and Levene for Fig. 4d and 3d, formerly 7d), 826 (TARGET: BRINP1 WB Welch / Mann-Whitney on team
values) and 927-929 (TARGET: ChP IBA1 density, Mann-Whitney).
Column indices and first data rows are those of cells 563-565.

Deviations from the verbatim cells
  * results are collected in tables instead of printed lines; the manuscript word counts of
    cell 565, the docx reading (cell 548) and the Crossref queries (cells 788, 826) are dropped;
  * added (requested for the re-check): Student t-test, Levene and F tests for every panel,
    parsing of the Prism blocks, legend comparison, S4b within-group GZ vs VW tests, one-way
    ANOVA + Sidak on the cell-826 fibroblast values, fetus counts.
"""
import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
WORKBOOK = ROOT / "data" / "imaging" / "Analysis-Resume_Truchon-Dufour-Noel-et-al.xlsx"
RES = ROOT / "results" / "analysis"


def col(df, c, start):
    """Cell 564: numeric values of column c from row `start`, stopping at the first gap."""
    out = []
    for x in df.iloc[start:, c].tolist():
        v = pd.to_numeric(x, errors='coerce')
        if pd.isna(v):
            if out:
                break
            else:
                continue
        out.append(float(v))
    return np.array(out)


def ftest(a, b):
    """Prism 'F test to compare variances' (two-sided, larger variance on top)."""
    va, vb = np.var(a, ddof=1), np.var(b, ddof=1)
    if va >= vb:
        F, d1, d2 = va / vb, len(a) - 1, len(b) - 1
    else:
        F, d1, d2 = vb / va, len(b) - 1, len(a) - 1
    return min(1.0, 2 * stats.f.sf(F, d1, d2))


def compare(a, b):
    """Cell 563 summ() (Mann-Whitney two-sided, Welch, Shapiro) + Student, Levene, F (cell 565)."""
    mw = stats.mannwhitneyu(a, b, alternative='two-sided')
    return dict(n_A=len(a), mean_A=a.mean(), sem_A=stats.sem(a), median_A=np.median(a),
                n_B=len(b), mean_B=b.mean(), sem_B=stats.sem(b), median_B=np.median(b),
                change_pct=100 * (b.mean() / a.mean() - 1),
                U_A=mw.statistic, U_min=min(mw.statistic, len(a) * len(b) - mw.statistic),
                p_MannWhitney=mw.pvalue,
                p_Welch=stats.ttest_ind(a, b, equal_var=False).pvalue,
                p_Student=stats.ttest_ind(a, b).pvalue,
                p_Levene=stats.levene(a, b).pvalue, p_Ftest=ftest(a, b),
                p_Shapiro_A=stats.shapiro(a).pvalue if len(a) >= 3 else np.nan,
                p_Shapiro_B=stats.shapiro(b).pvalue if len(b) >= 3 else np.nan)


# --------------------------------------------------------------------------- Prism blocks
def parse_prism(xl):
    """Every 'Table Analyzed' block: table name, test, P value, U or t, medians/n."""
    rows = []
    for sh in xl.sheet_names:
        df = xl.parse(sh, header=None)
        lab = df.astype(str)
        for r, c in zip(*np.where(lab.values == 'Table Analyzed')):
            rec = {'sheet': sh, 'table': df.iat[r, c + 1], 'cell': f'{r + 1},{c + 1}'}
            for rr in range(r + 1, min(r + 45, df.shape[0])):
                k = str(df.iat[rr, c]).strip()
                v = df.iat[rr, c + 1] if c + 1 < df.shape[1] else None
                if k == 'Table Analyzed':
                    break
                if k in ('Mann Whitney test', "Unpaired t test with Welch's correction", 'Unpaired t test') \
                        and 'test' not in rec:
                    rec['test'] = k
                elif k == 'P value' and 'P value' not in rec:
                    rec['P value'] = v
                elif k in ('Column A', 'Column B', 'Mann-Whitney U', 'Welch-corrected t, df',
                           'Median of column A', 'Median of column B', 'Mean of column A', 'Mean of column B',
                           'Sample size, column A', 'Sample size, column B'):
                    rec.setdefault(k, v)
                elif k == 'F test to compare variances':
                    rec['F test P value'] = df.iat[rr + 2, c + 1]
            rows.append(rec)
    return pd.DataFrame(rows)


def prism_p(s):
    s = str(s).strip().replace(',', '.')
    if s.startswith('<'):
        return float(s[1:]), '<'
    try:
        return float(s), '='
    except ValueError:
        return np.nan, ''


# --------------------------------------------------------------------------- panels
# (panel, sheet, measure, column A (FControl), column B (FWARBM), first row, Prism table,
#  legend test, legend p statement)  -- columns / rows as in cells 563-565
MW, WE = 'Mann-Whitney', 'Welch'
PANELS = [
    ('6d', 'Primary_cilia_density', 'cilia per um2 ventricular surface', 1, 2, 2, 'Cilia-density_All', MW, '****p < 0.0001'),
    ('7b', 'N-Cadherin-Mean-Fluo-intensity', 'N-cadherin MFI, germinal zone', 1, 2, 2, 'GZ-CTRLvsWARBM', MW, '****p < 0.0001'),
    ('7c', 'N-Cadherin-Mean-Fluo-intensity', 'N-cadherin MFI, ventricular wall', 4, 5, 2, 'VW_CTRlvsWARBM', MW, '****p < 0.0001'),
    ('4b', 'TGN46+_Particles', 'TGN46 structures, total number', 2, 9, 4, 'Number-Parenchyma', WE, '****p < 0.0001'),
    ('4c', 'TGN46+_Particles', 'TGN46 structures, number at VW', 4, 11, 4, 'Number Ventricle Wall', WE, '****p < 0.0001'),
    ('4d', 'TGN46+_Particles', 'TGN46 structures, % at VW', 6, 13, 4, 'Proportion in VWall', MW, '****p < 0.0001'),
    ('4e', 'TGN46+_Particles', 'TGN46 structures, mean area (image)', 3, 10, 4, 'Area-parenchyma', MW, '****p < 0.0001'),
    ('4f', 'TGN46+_Particles', 'TGN46 structures, mean area at VW', 5, 12, 4, 'Area-Ventricle Wall', MW, '****p < 0.0001'),
    ('5b GZ', 'Lobe-Frontal-RAB18', 'RAB18 MFI, germinal zone (SVZ)', 2, 3, 3, 'Mean-RAB18-SVZ', MW, '****p < 0.0001'),
    ('5b VW', 'Lobe-Frontal-RAB18', 'RAB18 MFI, ventricular wall', 5, 6, 3, 'Mean-fluo-RAB18-VW', MW, '****p < 0.0001'),
    ('5d', 'Lobe-Frontal-RAB18', 'RAB18 MFI, cortical plate', 8, 9, 3, 'Mean-fluo-RAB18-CP', MW, '****p < 0.0001'),
    ('2b', 'ChP-TGN46-RAB18-Mean-Fluo', 'RAB18 MFI, ChP', 5, 6, 2, 'RAB18_-Mean-fluorescence', MW, 'p = 0.9'),
    ('2c', 'ChP-TGN46-RAB18-Mean-Fluo', 'TGN46 MFI, ChP', 2, 3, 2, 'TGN46-Mean-fluorescence', MW, 'p = 0.9'),
    ('3b', 'RAB18-3D-ChP-Summary', 'RAB18 particles per cell', 1, 2, 2, 'Nb-particles', MW, '***p < 0.001 (text: p = 0.0001)'),
    ('3c', 'RAB18-3D-ChP-Summary', 'particle volume (um3, per cell)', 10, 11, 2, 'Mean volume (per cell ; um^3)', MW, 'ns (no star)'),
    ('3d', 'RAB18-3D-ChP-Summary', 'particle sphericity (per cell)', 7, 8, 2, 'Mean sphericity ratio (per cell)', WE, 'ns (no star)'),
    ('3e', 'RAB18-3D-ChP-Summary', 'particle fluorescence intensity (per cell)', 13, 14, 2, 'Mean fluorescence intensity (per cell)', MW, '*p < 0.05 (text: p = 0.013)'),
    ('3f', 'RAB18-3D-ChP-Summary', 'distance to nucleus (um, per cell)', 4, 5, 2, 'Mean-distances-to-nucleus', MW, '****p < 0.0001'),
    # Additional file 9 (Fig. S4b): GZ vs VW within each group (no Prism block in the workbook)
    ('S4b FControl', 'N-Cadherin-Mean-Fluo-intensity', 'N-cadherin MFI, FControl GZ (A) vs VW (B)', 1, 4, 2, None, MW, '****p < 0.0001'),
    ('S4b FWARBM', 'N-Cadherin-Mean-Fluo-intensity', 'N-cadherin MFI, FWARBM GZ (A) vs VW (B)', 2, 5, 2, None, MW, '****p < 0.0001'),
]

# Legends (manuscript 261122): n per group and number of fetuses
LEGEND_N = {
    '6d': ('48 images, 3 fetuses', '35 images, 1 fetus'),
    '7b': ('325 ROIs, 27 images, 3 fetuses', '187 ROIs, 18 images, 1 fetus'),
    '7c': ('135 ROIs, 27 images, 3 fetuses', '80 ROIs, 18 images, 1 fetus'),
    'S4b': ('GZ 325 / VW 135 ROIs, 3 fetuses', 'GZ 187 / VW 80 ROIs, 1 fetus'),
    '4b-f': ('23 images, 4 fetuses', '20 images, 1 fetus'),
    '5b GZ': ('108 ROIs, 4 fetuses', '90 ROIs, 1 fetus'),
    '5b VW': ('117 ROIs, 4 fetuses', '66 ROIs, 1 fetus'),
    '5d': ('96 ROIs, 4 fetuses', '72 ROIs, 1 fetus'),
    '2b-c': ('57 ROIs, 2 fetuses', '40 ROIs, 1 fetus'),
    '3b-f': ('49 cells, 2 fetuses', '40 cells, 1 fetus'),
}
# Workbook summary blocks: (legend key, sheet, label column, {row label: field}, [(group, column)])
SUMMARY = [
    ('6d', 'Primary_cilia_density', 0, [('FControl', 1), ('FWARBM', 2)]),
    ('7b', 'N-Cadherin-Mean-Fluo-intensity', 7, [('FControl', 8), ('FWARBM', 9)]),
    ('7c', 'N-Cadherin-Mean-Fluo-intensity', 7, [('FControl', 11), ('FWARBM', 12)]),
    ('4b-f', 'TGN46+_Particles', 1, [('FControl', 2)]),
    ('4b-f', 'TGN46+_Particles', 8, [('FWARBM', 9)]),
    ('5b GZ', 'Lobe-Frontal-RAB18', 0, [('FControl', 1), ('FWARBM', 2)]),
    ('5b VW', 'Lobe-Frontal-RAB18', 0, [('FControl', 4), ('FWARBM', 5)]),
    ('5d', 'Lobe-Frontal-RAB18', 0, [('FControl', 7), ('FWARBM', 8)]),
    ('2b-c', 'ChP-TGN46-RAB18-Mean-Fluo', 1, [('FControl', 2), ('FWARBM', 3)]),
    ('3b-f', 'RAB18-3D-ChP-Summary', 0, [('FControl', 1), ('FWARBM', 2)]),
]
FIELDS = {'n images': 'images', 'n': 'n', 'n rois': 'ROIs', 'n cells': 'cells',
          'n sections': 'sections', 'n sections/ fetus': 'sections per fetus', 'n fetus': 'fetuses'}


def n_fetus_table(xl):
    rows = []
    for key, sh, lc, groups in SUMMARY:
        df = xl.parse(sh, header=None)
        for g, c in groups:
            rec = {'legend_panel': key, 'sheet': sh, 'group': g}
            for r in range(df.shape[0]):
                k = ' '.join(str(df.iat[r, lc]).lower().replace(',', ' ').split())
                f = FIELDS.get(k)
                if f and pd.notna(df.iat[r, c]) and f not in rec:
                    rec[f] = df.iat[r, c]
            rec['legend'] = LEGEND_N[key][0 if g == 'FControl' else 1]
            rows.append(rec)
    t = pd.DataFrame(rows)
    cols = ['legend_panel', 'sheet', 'group', 'n', 'ROIs', 'cells', 'images', 'sections',
            'sections per fetus', 'fetuses', 'legend']
    t = t.reindex(columns=[c for c in cols if c in t.columns])

    def fet(s):
        m = re.search(r'(\d+) fetus', s)
        return int(m.group(1)) if m else np.nan
    t['legend_fetuses'] = t['legend'].map(fet)
    t['fetuses_match'] = t['fetuses'].isna() | (t['fetuses'] == t['legend_fetuses'])
    return t


# --------------------------------------------------------------------------- western blot (cell 826)
def western_blot():
    cd = [0.011018383, 0.024641281, 0.01162268]
    wd = [0.029844947, 0.023842244, 0.017062987]
    cb = [0.00821003, 0.073949811, 0.050283306]
    wbf = [0.023221444, 0.04069357, 0.022392915]
    e1c = [0.486649261, 0.988037456, 0.159760795]
    e1w = [0.693757266, 0.682885766, 0.430955698]
    rows = []
    for nm, a, b in [('fibroblasts DMSO (CTRL vs WARBM)', cd, wd), ('fibroblasts bafilomycin (CTRL vs WARBM)', cb, wbf),
                     ('fibroblasts exp1, all lanes', e1c, e1w), ('fibroblasts exp1 without control 2', [e1c[0], e1c[2]], e1w)]:
        t_ = stats.ttest_ind(b, a, equal_var=False)
        rows.append({'comparison': nm, 'test': 'Welch / Mann-Whitney (cell 826)',
                     'fold WARBM/CTRL': np.mean(b) / np.mean(a), 'p_Welch': t_.pvalue,
                     'p_MannWhitney': stats.mannwhitneyu(b, a).pvalue})
    # one-way ANOVA over the 4 DMSO/BAF groups + Sidak (formerly Additional file 7e: p = 0.34)
    groups = {'CTRL DMSO': cd, 'WARBM DMSO': wd, 'CTRL BAF': cb, 'WARBM BAF': wbf}
    an = stats.f_oneway(*groups.values())
    rows.append({'comparison': 'one-way ANOVA, 4 groups (CTRL/WARBM x DMSO/BAF)', 'test': 'one-way ANOVA',
                 'p_ANOVA': an.pvalue, 'F': an.statistic})
    k = len(groups)
    N = sum(len(v) for v in groups.values())
    mse = sum(((np.array(v) - np.mean(v)) ** 2).sum() for v in groups.values()) / (N - k)
    names = list(groups)
    pairs = [(names[i], names[j]) for i in range(k) for j in range(i + 1, k)]
    for fam, sel in [('all 6 pairs', pairs), ('2 planned pairs', [('CTRL DMSO', 'WARBM DMSO'), ('CTRL BAF', 'WARBM BAF')])]:
        for a, b in sel:
            ga, gb = groups[a], groups[b]
            t = (np.mean(gb) - np.mean(ga)) / np.sqrt(mse * (1 / len(ga) + 1 / len(gb)))
            p = 2 * stats.t.sf(abs(t), N - k)
            rows.append({'comparison': f'{a} vs {b}', 'test': f'Sidak ({fam}, pooled MSE)',
                         'p_unadjusted': p, 'p_Sidak': 1 - (1 - p) ** len(sel)})
    # ANOVA / Student on the 6-lane fibroblast blot (B7 densitometry and earlier team values)
    rows.append({'comparison': 'fibroblasts exp1 (team values), CTRL vs WARBM', 'test': 'one-way ANOVA (2 groups)',
                 'p_ANOVA': stats.f_oneway(e1c, e1w).pvalue})
    fc = [19.86284658, 8.272578939]
    fw = 34.79504397
    m = np.mean(fc)
    rows.append({'comparison': 'fetal brain (team values): FControl 1, FControl 2, FWARBM relative to control mean',
                 'test': 'none (n = 1 affected fetus)',
                 'relative values': ', '.join(f'{v:.2f}' for v in [fc[0] / m, fc[1] / m, fw / m]),
                 'fold WARBM/CTRL': fw / m})
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- IBA1 (cell 929)
def iba1(path):
    df = pd.read_excel(path, sheet_name='ChP-IBA1-cell-density', header=None)

    def grab(c0):
        d = df.iloc[2:, c0:c0 + 5].apply(pd.to_numeric, errors='coerce').dropna(how='all')
        d.columns = ['DAPI', 'IBA1', 'Strom', 'Epi', 'Circ']
        return d.dropna(subset=['DAPI'])
    rows = []

    def summ(name, a, b):
        a = a.dropna()
        b = b.dropna()
        rows.append({'version': version, 'measure': name, 'n_C': len(a), 'mean_C': a.mean(), 'sem_C': a.sem(),
                     'n_W': len(b), 'mean_W': b.mean(), 'sem_W': b.sem(),
                     'ratio': b.mean() / a.mean() if len(a) else np.nan,
                     'p_MannWhitney': stats.mannwhitneyu(a, b).pvalue if len(a) and len(b) else np.nan})
    # cell 929 read the control block from column 18; the header row shows that the control
    # 'DAPI+ cells' column is 17 (column 18 = IBA1+), so the verbatim control values are shifted
    # by one column. Both versions are written.
    for version, c_ctrl in [('verbatim cell 929 (control cols 18-22)', 18), ('corrected (control cols 17-21)', 17)]:
        C = grab(c_ctrl)
        Wd = grab(23)
        summ('DAPI per ROI', C.DAPI, Wd.DAPI)
        summ('IBA1 count per ROI', C.IBA1, Wd.IBA1)
        summ('IBA1/DAPI %', 100 * C.IBA1 / C.DAPI, 100 * Wd.IBA1 / Wd.DAPI)
        for k in ['Strom', 'Epi', 'Circ']:
            summ(k + ' prop % of IBA1', 100 * C[k] / C.IBA1, 100 * Wd[k] / Wd.IBA1)
            summ(k + ' /DAPI %', 100 * C[k] / C.DAPI, 100 * Wd[k] / Wd.DAPI)
            summ(k + ' count', C[k], Wd[k])
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--iba1-workbook', help='older Analysis-Resume_2601023.xlsx (cell 929, optional)')
    args = ap.parse_args()

    xl = pd.ExcelFile(WORKBOOK)
    prism = parse_prism(xl)
    sheets = {s: xl.parse(s, header=None) for s in xl.sheet_names}
    rows = []
    for panel, sh, meas, ca, cb, start, ptab, ltest, lp in PANELS:
        d = sheets[sh]
        a, b = col(d, ca, start), col(d, cb, start)
        rec = {'panel': panel, 'sheet': sh, 'measure': meas, **compare(a, b)}
        rec['legend_test'] = ltest
        rec['legend_p'] = lp
        rec['p_legend_test'] = rec['p_MannWhitney'] if ltest == MW else rec['p_Welch']
        if ptab is not None:
            pr = prism[(prism.sheet == sh) & (prism.table.astype(str).str.strip() == ptab)].iloc[0]
            ptest = {'Mann Whitney test': MW, "Unpaired t test with Welch's correction": WE}.get(pr.get('test'), pr.get('test'))
            pv, op = prism_p(pr['P value'])
            rec.update({'prism_table': ptab, 'prism_test': ptest, 'prism_P': pr['P value'],
                        'prism_U_or_t': pr.get('Mann-Whitney U') if ptest == MW else pr.get('Welch-corrected t, df'),
                        'prism_F_test_P': pr.get('F test P value')})
            rec['p_prism_test'] = rec['p_MannWhitney'] if ptest == MW else rec['p_Welch']
            rec['prism_test_matches_legend'] = ptest == ltest
            if op == '<':
                rec['python_agrees_with_prism'] = rec['p_prism_test'] < pv
            else:
                rec['python_agrees_with_prism'] = bool(np.isclose(rec['p_prism_test'], pv, rtol=0.05, atol=5e-5))
        rows.append(rec)
    T = pd.DataFrame(rows)
    # cell 565 targets, kept explicitly
    d = sheets['TGN46+_Particles']
    a, b = col(d, 6, 4), col(d, 13, 4)
    print('4d Student', stats.ttest_ind(a, b).pvalue, 'Levene', stats.levene(a, b).pvalue)
    d = sheets['RAB18-3D-ChP-Summary']
    a, b = col(d, 7, 2), col(d, 8, 2)
    print('3d Student', stats.ttest_ind(a, b).pvalue, 'Levene', stats.levene(a, b).pvalue)

    NF = n_fetus_table(xl)
    WBt = western_blot()
    RES.mkdir(parents=True, exist_ok=True)
    fx = RES / 'imaging_statistics_recheck.xlsx'
    with pd.ExcelWriter(fx) as w:
        T.to_excel(w, sheet_name='tests', index=False)
        NF.to_excel(w, sheet_name='n_fetuses', index=False)
        prism.to_excel(w, sheet_name='prism_tables', index=False)
        WBt.to_excel(w, sheet_name='western_blot', index=False)
        if args.iba1_workbook:
            iba1(args.iba1_workbook).to_excel(w, sheet_name='iba1_chp', index=False)

    pd.set_option('display.width', 250)
    pd.set_option('display.max_columns', 30)
    show = T[['panel', 'n_A', 'n_B', 'change_pct', 'p_MannWhitney', 'p_Welch', 'p_Student', 'p_Ftest',
              'legend_test', 'prism_test', 'prism_P', 'prism_U_or_t', 'U_min', 'python_agrees_with_prism']]
    print(show.to_string(index=False, float_format=lambda x: f'{x:.3g}'))
    print(NF.to_string(index=False))
    print(WBt.to_string(index=False, float_format=lambda x: f'{x:.3g}'))
    print('wrote', fx)


if __name__ == '__main__':
    main()
