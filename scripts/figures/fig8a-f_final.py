"""Figure 1 (final Python assembly, before the last Illustrator touch-up).

Article (manuscript 261128): Fig. 8a-f. In earlier drafts this was Fig. 1 a-g; panel g (BRINP1
western blot) moved to Additional file 2 - Fig. S1 and was replaced by the Hedgehog / CDH2
panels drawn by fig8gh_hedgehog_cdh2.py, which also assembles the final Figure 8.

Produces
  results/figures/Fig1c_RAB3GAP1_RAB3GAP2_RAB18_TBC1D20_Arial.{svg,png}
        stand-alone 4-gene panel (RAB3GAP1, RAB3GAP2, RAB18, TBC1D20; log2 normalised
        counts per culture) = final Fig. 1a                     [cell 8039902e #355]
  results/figures/Figure1_FBCNS.{pdf,svg,png,tif}
        170 x 192 mm assembly of Fig. 1 a-g                     [cell 8039902e #483]
  results/figures/Figure1_FBCNS_rev.{pdf,png}
        same, with the two significance brackets/asterisks of panel b removed
        (they were redrawn as "✱" in Illustrator -> Main/Figure 1-corrected.ai)
                                                                [cell 8039902e #567]
Panels
  a  log2(normalised count + 1) of RAB3GAP1/RAB3GAP2/RAB18/TBC1D20 per culture
  b  % paternal allele at c.68G>A (values 0/0/100 entered by hand, as in the original cell)
  c  RNA-seq coverage over RAB3GAP1: raster of the sequencing-team panel taken from
     data/figure_panels/Figure_1_261110.ai, text removed and re-typed
  d  GO-BP GSEA on control-stable genes (14 'figure_terms'; labels taken from the .ai)
  e  development-module GSEA on control-stable genes (labels taken from the .ai)
  f  BRINP1, JAG1, BMP4, CIT, ADGRG1, SEMA3A log2 normalised counts
  g  BRINP1 western blot: raster taken from Figure_1_261110.ai, labels re-typed

Inputs
  data/rnaseq/diffanaresultsannotation_..._normalisedCountMatrix.xlsx  (Eoulsan normalised counts)
  data/derived/GO_BP_GSEA_control_stable.xlsx, sheet 'figure_terms'
        (the cell read 'Additional file 4 - Table S4.xlsx'; sheet identical, checked)
        -> produced by scripts/recovered/A4_*  (now scripts/analysis/A4_go_bp_gsea.py)
  data/derived/Additional_file_2_-_Table_S2__v2_.xlsx, sheet 'GSEA results'
        (the cell read 'Additional file 3 - Table S3.xlsx'; sheet identical, checked)
        -> produced by scripts/recovered/A2_* / A3_*  (now scripts/analysis/A2_*, A3_*)
  data/figure_panels/Figure_1_261110.ai  (team figure of 10 Nov; zip member
        script-36c498a2.zip:inputs/1946ad78-f42-Figure_1_261110.ai)

Source: scripts/recovered/B1_Figure1_panels.py, session 8039902e cells 340 + 355 (panel a),
        474-483 (assembly, latest = #483), 566-567 (rev).

Deviations from the verbatim cells
  * Panel-a source table: the cells read 'Fig1c_source_data_log2_normalized_counts.csv', a CSV
    exported earlier in the session from the normalised count matrix (cell 340 logic:
    log2(x+1), Ensembl id with highest mean kept, rounded to 3 decimals). It is recomputed here
    the same way (identical to the CSV, checked).
  * Cell 355 used a colour dict `col` that is not defined in the recovered slice; the group
    colours of cell 482 (COL, = _common.GROUP_COLORS) are used.
  * Font: 'Arial' requested; falls back to Liberation Sans / DejaVu Sans if Arial is absent.
  * The assembly starts from matplotlib defaults (rcdefaults) + the rcParams of cell 482, plus
    savefig.bbox='tight', savefig.pad_inches=0.03 set explicitly. These reproduce the session
    PDF exactly (page 477.7 x 534.6 pt, rasters embedded at 100 dpi); they came from the session
    environment, not from the logged cells. The panel-b redaction box of #567 is given in those
    PDF coordinates.
  * The session PDF that #567 edited (Figure1_FBCNS.pdf, artifact dcd43619, from which the
    published figure was finished) contains two layout tweaks absent from the logged #483,
    made in a cell the slicer did not keep: panel d xlim (-3.5, 2.9) instead of (-3.1, 2.9), and
    the panel-c 'RAB3GAP1  chr2:...' label at x=380 instead of its .ai position. They are applied
    by default, so the #567 output is reproduced (all text spans and drawings at identical
    positions); `--verbatim-483` draws the logged #483 layout instead.
  * The .ai rasters for c and g are kept in memory instead of being written to fig_fb/*.png.
  * #567 re-opened the uploaded copy of Figure1_FBCNS.pdf; here it opens the PDF just written.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import NORM_COUNTS, DERIVED, PANELS, apply_figure_style, out  # noqa: F401

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import pymupdf

TEAM_FIG1 = PANELS / "Figure_1_261110.ai"
ARIAL = ["Arial", "Liberation Sans", "DejaVu Sans"]
COL = {'Ctrl1': '#56b4e9', 'Ctrl2': '#0072b2', 'Patient': '#d55e00'}
groups = ['Ctrl1', 'Ctrl2', 'Patient']
# Two layout tweaks are present in the session PDF that cell #567 edited (Figure1_FBCNS.pdf,
# artifact dcd43619, from which the published figure was finished) but not in the recovered
# cell #483 (they were made in a cell the slicer did not keep). They were measured on that PDF:
#   panel d x-limits (-3.5, 2.9) instead of (-3.1, 2.9);
#   panel c 'RAB3GAP1  chr2:...' label at x = 380 (team-figure pt) instead of its .ai position.
# Default = session PDF layout. Option --verbatim-483 uses the logged cell values.
VERBATIM = dict(xlim_d=(-3.1, 2.9), x_rab3gap1_label=None)
SESSION_PDF = dict(xlim_d=(-3.5, 2.9), x_rab3gap1_label=380)

# --------------------------------------------------------------------------- data
nc = pd.read_excel(NORM_COUNTS)
samples = [c for c in nc.columns if c.startswith(('Control', 'Patient'))]

# panel a (cell 340): log2(x+1) of normalised counts, one row per symbol (highest mean)
grp = {'Ctrl1': [c for c in nc.columns if c.startswith('Control-cell-line1')],
       'Ctrl2': [c for c in nc.columns if c.startswith('Control-cell-line2')],
       'Patient': [c for c in nc.columns if c.startswith('Patient')]}
cul = sum(grp.values(), [])
Ng = nc.rename(columns={'Gene name': 'gene'}).copy(); Ng['mean'] = Ng[cul].mean(1)
Ng = Ng.sort_values('mean', ascending=False).drop_duplicates('gene').set_index('gene')[cul]
genes4 = ['RAB3GAP1', 'RAB3GAP2', 'RAB18', 'TBC1D20']
LN = np.log2(Ng.loc[genes4] + 1)
# = Fig1c_source_data_log2_normalized_counts.csv (3 decimals) read by cells 477/482
A = LN.T.round(3)
A['group'] = [g for g, cs in grp.items() for _ in cs]

# panel f (cell 478): log2 (no +1) of normalised counts
sub = nc[nc['Gene name'].isin(['RAB3GAP1', 'BRINP1', 'JAG1', 'BMP4', 'CIT', 'ADGRG1', 'SEMA3A'])].copy()
sub['mean'] = sub[samples].mean(axis=1)
sub = sub.sort_values('mean', ascending=False).drop_duplicates('Gene name')
NC = sub.set_index('Gene name')[samples].T; NC = np.log2(NC)
NC['group'] = ['Ctrl1'] * 3 + ['Ctrl2'] * 3 + ['Patient'] * 3

# panels d, e (cell 477)
ft = pd.read_excel(DERIVED / 'GO_BP_GSEA_control_stable.xlsx', sheet_name='figure_terms')
g = pd.read_excel(DERIVED / 'Additional_file_2_-_Table_S2__v2_.xlsx', sheet_name='GSEA results')
dev = g[g.theme.str.contains('Proliferation|development', case=False, na=False)][
    ['module', 'NES | Patient, control-stable genes', 'FDR | Patient, control-stable genes']]


# --------------------------------------------------------------------------- panel a alone (cell 355)
def panel_a_standalone():
    apply_figure_style(sizes=(8, 8, 8))
    mpl.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ARIAL, 'svg.fonttype': 'none',
                         'font.size': 8, 'axes.labelsize': 9, 'axes.titlesize': 9, 'xtick.labelsize': 8,
                         'ytick.labelsize': 8, 'legend.fontsize': 8})
    plt.close('all')
    fig, ax = plt.subplots(figsize=(2.6, 3.0)); rng = np.random.default_rng(3)
    for gi, gn in enumerate(genes4):
        for k, (gname, cs) in enumerate(grp.items()):
            x0 = gi + (k - 1) * 0.25; v = LN.loc[gn, cs].values
            ax.scatter(x0 + rng.uniform(-0.04, 0.04, 3), v, s=16, color=COL[gname], edgecolor='k', lw=0.4,
                       zorder=3, label=gname if gi == 0 else None)
            ax.hlines(np.median(v), x0 - 0.09, x0 + 0.09, color='k', lw=0.9, zorder=4)
    ax.set_xticks(range(4)); ax.set_xticklabels(genes4, style='italic', fontweight='bold', rotation=35, ha='right', fontsize=8)
    ax.set_xlim(-0.5, 3.5); ax.set_ylim(10.4, 12.75); ax.tick_params(labelsize=8)
    ax.set_ylabel('log$_2$ normalized counts', fontweight='bold', fontsize=9)
    ax.legend(frameon=False, loc='lower right', handletextpad=0.1, borderaxespad=0.2, fontsize=8)
    for sp in ['top', 'right']: ax.spines[sp].set_visible(False)
    fig.tight_layout(); f1 = out('Fig1c_RAB3GAP1_RAB3GAP2_RAB18_TBC1D20_Arial')
    fig.savefig(f'{f1}.svg'); fig.savefig(f'{f1}.png', dpi=300)
    plt.close(fig)


# --------------------------------------------------------------------------- team figure (cells 474-481)
def team_figure_parts():
    doc1 = pymupdf.open(TEAM_FIG1, filetype='pdf'); pg = doc1[0]
    td = pg.get_text('dict')
    spans = [(s['text'], [round(x) for x in s['bbox']], round(s['size'], 1))
             for b in td['blocks'] for l in b.get('lines', []) for s in l['spans'] if s['text'].strip()]

    def region_spans(x0, y0, x1, y1):
        res = []
        for b in td['blocks']:
            for l in b.get('lines', []):
                for s in l['spans']:
                    bb = s['bbox']
                    if s['text'].strip() and bb[0] >= x0 and bb[1] >= y0 and bb[2] <= x1 + 2 and bb[3] <= y1:
                        res.append(dict(t=s['text'], bb=[round(v, 1) for v in bb], size=round(s['size'], 1),
                                        dir=tuple(round(v, 2) for v in l['dir'])))
        return res
    C = region_spans(356, 24, 570, 282); G = region_spans(316, 464, 570, 700)

    # rasters of panels c and g without their text (cell 481)
    src = pymupdf.open(TEAM_FIG1, filetype='pdf'); p0 = src[0]
    for s in C + G:
        if s['t'] in ('c', 'g'): continue
        p0.add_redact_annot(pymupdf.Rect(s['bb']))
    p0.apply_redactions(images=pymupdf.PDF_REDACT_IMAGE_NONE, graphics=pymupdf.PDF_REDACT_LINE_ART_NONE,
                        text=pymupdf.PDF_REDACT_TEXT_REMOVE)

    def raster(clip):
        pix = p0.get_pixmap(dpi=900, clip=clip)
        return np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n) / 255.0
    imC = raster(pymupdf.Rect(378, 56, 532, 280)); imG = raster(pymupdf.Rect(372, 494, 506, 583))
    return spans, C, imC, imG


# --------------------------------------------------------------------------- assembly (cells 482-483)
def assemble(layout=SESSION_PDF):
    spans, C, imC, imG = team_figure_parts()
    mpl.rcdefaults()
    mpl.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ARIAL, 'pdf.fonttype': 42, 'ps.fonttype': 42,
                         'svg.fonttype': 'none', 'font.size': 7,
                         'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
                         'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
                         'xtick.labelsize': 7, 'ytick.labelsize': 7, 'axes.labelsize': 8, 'legend.fontsize': 7,
                         'lines.linewidth': 0.8, 'savefig.bbox': 'tight', 'savefig.pad_inches': 0.03})
    MM = 1 / 25.4; FW, FH = 170, 192

    def strip(ax, df, genes, legend=True):
        for gi, gn in enumerate(genes):
            for k, grp_ in enumerate(groups):
                v = df.loc[df.group == grp_, gn].values; x0 = gi + (k - 1) * 0.25
                xs = x0 + np.array([-0.05, 0, 0.05])[:len(v)]
                ax.scatter(xs, v, s=12, color=COL[grp_], edgecolor='black', linewidth=0.3, zorder=3)
                ax.plot([x0 - 0.08, x0 + 0.08], [np.median(v)] * 2, color='black', lw=0.8, zorder=4)
        ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes, rotation=35, ha='right', style='italic', fontweight='bold')
        ax.set_xlim(-0.5, len(genes) - 0.5); ax.set_ylabel('log$_2$ normalized counts')
        for s in ('top', 'right'): ax.spines[s].set_visible(False)
        if legend:
            h = [Line2D([], [], marker='o', ls='', markersize=4, markerfacecolor=COL[g_], markeredgecolor='black',
                        markeredgewidth=0.3, label=g_) for g_ in groups]
            ax.legend(handles=h, frameon=False, loc='lower right', handletextpad=0.2, borderaxespad=0.2, labelspacing=0.3)

    def bracket(ax, x1, x2, y, txt):
        ax.plot([x1, x1, x2, x2], [y - 3, y, y, y - 3], color='black', lw=0.6)
        ax.text((x1 + x2) / 2, y + 0.5, txt, ha='center', va='bottom', fontsize=8)

    vals = {'Ctrl1': [0, 0, 0], 'Ctrl2': [0, 0, 0], 'Patient': [100, 100, 100]}
    # panel d/e labels and order are read from the team figure (cell 482)
    lab_d = [s[0] for s in spans if 290 < s[1][1] < 450 and s[1][0] < 150 and s[2] == 8.0]
    order_d = [l.rsplit(' (', 1)[0] for l in lab_d]
    full = {'Reg. of lipid metabolic process': 'Regulation of lipid metabolic process',
            'Positive reg. of locomotion': 'Positive regulation of locomotion',
            'Reg. of body fluid levels': 'Regulation of body fluid levels',
            'Reg. of response to wounding': 'Regulation of response to wounding'}
    FTi = ft.set_index('term')
    yy = np.arange(len(order_d))[::-1]
    lab_e = [s[0] for s in spans if 290 < s[1][1] < 450 and 280 < s[1][0] < 435 and s[2] == 8.0]
    devi = dev.set_index('module')
    name_map = {'WARBM / Martsolf genes': 'Warburg Micro / Martsolf genes'}

    plt.close('all')
    fig = plt.figure(figsize=(FW * MM, FH * MM))
    def ax_mm(x, y, w, h): return fig.add_axes([x / FW, 1 - (y + h) / FH, w / FW, h / FH])
    def letter(x, y, t): fig.text(x / FW, 1 - y / FH, t, fontsize=10, fontweight='bold', va='top', ha='left')
    # a
    axa = ax_mm(14, 7, 38, 46); strip(axa, A, genes4); letter(1, 2, 'a')
    # b
    axb = ax_mm(66, 13, 36, 40); letter(55, 2, 'b')
    for k, grp_ in enumerate(groups):
        xs = k + np.array([-0.07, 0, 0.07]); axb.scatter(xs, vals[grp_], s=12, color=COL[grp_], edgecolor='black', linewidth=0.3, zorder=3)
        axb.plot([k - 0.12, k + 0.12], [np.median(vals[grp_])] * 2, color='black', lw=0.8, zorder=4)
    for yv in (50, 100): axb.axhline(yv, color='#999999', lw=0.5, ls=':', zorder=1)
    axb.set_xticks(range(3)); axb.set_xticklabels(groups, fontweight='bold'); axb.set_xlim(-0.5, 2.5); axb.set_ylim(-6, 140)
    axb.set_yticks([0, 25, 50, 75, 100]); axb.set_ylabel('Paternal allele reads (%)')
    axb.spines['left'].set_bounds(-6, 100)
    for s in ('top', 'right'): axb.spines[s].set_visible(False)
    bracket(axb, 0, 2, 108, '*'); bracket(axb, 1, 2, 126, '*')
    fig.text((66 + 18) / FW, 1 - 4 / FH, 'Allele-specific expression\n(paternal c.68G>A)', ha='center', va='top', fontsize=7)
    # c
    axc = ax_mm(114, 6, 54, 64); axc.imshow(imC, extent=(378, 532, 280, 56), aspect='auto', interpolation='lanczos')
    axc.set_xlim(378, 532); axc.set_ylim(280, 56); axc.axis('off')
    letter(103, 2, 'c')
    for s in C:
        t = s['t']; x0, y0, x1, y1 = s['bb']; yc = (y0 + y1) / 2
        if t == 'c': continue
        if s['dir'] == (0.0, -1.0): axc.text(366, yc, t, rotation=90, ha='center', va='center', fontweight='bold', fontsize=7, clip_on=False)
        elif t.startswith('RAB3GAP1'): axc.text(layout['x_rab3gap1_label'] or x0, yc + 1.5, t, ha='left', va='center', fontsize=7, clip_on=False)
        elif t.startswith('Exons'): axc.text(x0, yc + 2, t, ha='left', va='center', fontsize=7, clip_on=False)
        else: axc.text(x1 - 1, yc, t, ha='right', va='center', fontsize=7, clip_on=False)
    # d
    axd = ax_mm(47, 76, 40, 47); letter(1, 72, 'd')
    for yi, sh in zip(yy, order_d):
        r = FTi.loc[full.get(sh, sh)]; nes = r.NES; fdr = r.FDR
        axd.barh(yi, nes, height=0.75, color='#b2182b' if nes > 0 else '#2166ac')
        axd.text(nes + (0.08 if nes > 0 else -0.08), yi, '<0.01' if fdr < 0.01 else f'{fdr:.2f}',
                 ha='left' if nes > 0 else 'right', va='center', fontsize=7)
    axd.set_yticks(yy); axd.set_yticklabels(lab_d); axd.axvline(0, color='black', lw=0.6)
    axd.set_xlim(*layout['xlim_d']); axd.set_ylim(-0.6, len(order_d) - 0.4); axd.set_xticks([-3, -2, -1, 0, 1, 2])
    axd.set_xlabel('NES, patient vs. both controls')
    for s in ('top', 'right', 'left'): axd.spines[s].set_visible(False)
    axd.tick_params(axis='y', length=0, pad=1)
    axd.text(1.0, 1.01, 'Numbers: FDR', transform=axd.transAxes, ha='right', va='bottom', fontsize=7)
    # e
    axe = ax_mm(137, 76, 31, 47); letter(91, 72, 'e')
    for yi, l in zip(yy, lab_e):
        sh = l.rsplit(' (', 1)[0]; r = devi.loc[name_map.get(sh, sh)]
        nes = r['NES | Patient, control-stable genes']; fdr = r['FDR | Patient, control-stable genes']
        axe.barh(yi, nes, height=0.75, color='#333333' if fdr < 0.25 else '#bdbdbd')
        axe.text(nes + (0.08 if nes > 0 else -0.08), yi, f'{fdr:.2f}', ha='left' if nes > 0 else 'right', va='center', fontsize=7)
    axe.set_yticks(yy); axe.set_yticklabels(lab_e); axe.axvline(0, color='black', lw=0.6)
    axe.set_xlim(-2.9, 2.3); axe.set_ylim(-0.6, len(lab_e) - 0.4); axe.set_xticks([-2, -1, 0, 1, 2])
    axe.set_xlabel('NES, patient vs. both controls', ha='right', x=1.0)
    for s in ('top', 'right', 'left'): axe.spines[s].set_visible(False)
    axe.tick_params(axis='y', length=0, pad=1)
    fig.legend(handles=[Patch(color='#333333', label='FDR < 0.25'), Patch(color='#bdbdbd', label='FDR ≥ 0.25')],
               frameon=False, loc='upper left', bbox_to_anchor=(97 / FW, 1 - 71.5 / FH), ncol=2, handlelength=1,
               handletextpad=0.4, columnspacing=1, borderaxespad=0)
    axe.text(1.0, 1.01, 'Numbers: FDR', transform=axe.transAxes, ha='right', va='bottom', fontsize=7)
    # f
    axf = ax_mm(14, 141, 80, 38); strip(axf, NC, ['BRINP1', 'JAG1', 'BMP4', 'CIT', 'ADGRG1', 'SEMA3A']); letter(1, 137, 'f')
    axf.set_ylim(4.8, 13.2)
    # g
    axg = ax_mm(117, 146, 38, 25.2); axg.imshow(imG, extent=(372, 506, 583, 494), aspect='auto', interpolation='lanczos')
    axg.set_xlim(372, 506); axg.set_ylim(583, 494); axg.axis('off')
    letter(100, 137, 'g')
    axg.text(370, 532.3, 'BRINP1', ha='right', va='center', fontweight='bold', fontsize=8, clip_on=False)
    axg.text(370, 565, 'ACTIN', ha='right', va='center', fontweight='bold', fontsize=8, clip_on=False)
    axg.text(508, 532.3, '88 kDa', ha='left', va='center', fontweight='bold', fontsize=8, clip_on=False)
    axg.text(508, 565, '55 kDa', ha='left', va='center', fontweight='bold', fontsize=8, clip_on=False)
    for xc, lab in ((408, 'Control'), (468, 'WARBM')):
        axg.text(xc - 1, 504, 'F', ha='right', va='bottom', fontweight='bold', fontsize=9, clip_on=False)
        axg.text(xc - 1, 506.5, lab, ha='left', va='bottom', fontweight='bold', fontsize=7, clip_on=False)
    base = out('Figure1_FBCNS')
    for ext in ('pdf', 'svg'): fig.savefig(f'{base}.{ext}')
    fig.savefig(f'{base}.png', dpi=300); fig.savefig(f'{base}.tif', dpi=300, pil_kwargs={'compression': 'tiff_lzw'})
    plt.close(fig)
    return Path(f'{base}.pdf')


# --------------------------------------------------------------------------- rev (cells 566-567)
def remove_panel_b_brackets(pdf):
    """Redact the two brackets + asterisks of panel b (redrawn in Illustrator afterwards)."""
    f1 = pymupdf.open(pdf); pg = f1[0]
    box = pymupdf.Rect(200, 33, 276, 61.2)
    removed = [s['text'] for b in pg.get_text('dict')['blocks'] for l in b.get('lines', []) for s in l['spans']
               if pymupdf.Rect(s['bbox']).intersects(box)]
    print('panel b: removed text', removed)
    pg.add_redact_annot(box, fill=False)
    pg.apply_redactions(images=pymupdf.PDF_REDACT_IMAGE_NONE, graphics=pymupdf.PDF_REDACT_LINE_ART_REMOVE_IF_TOUCHED,
                        text=pymupdf.PDF_REDACT_TEXT_REMOVE)
    rev = out('Figure1_FBCNS_rev')
    f1.save(f'{rev}.pdf', garbage=3, deflate=True)
    pymupdf.open(f'{rev}.pdf')[0].get_pixmap(dpi=300).save(f'{rev}.png')


if __name__ == '__main__':
    panel_a_standalone()
    pdf = assemble(VERBATIM if '--verbatim-483' in sys.argv else SESSION_PDF)
    remove_panel_b_brackets(pdf)
    print('written:', out('Figure1_FBCNS_rev.pdf'))
