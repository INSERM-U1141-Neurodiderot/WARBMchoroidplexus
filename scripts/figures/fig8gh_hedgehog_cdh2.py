"""Figure 8 g-h (manuscript 261128) and final assembly of Figure 8 a-h (version 261126-FBCNS).

Panels (drawn natively with matplotlib; text stays live text in the SVG and PDF)
  g  Hedgehog readout genes PTCH1, PTCH2, FOXF1, SMO, GLI3: z-scores of log2(normalised
     count + 1) in each culture, with the patient mean log2 fold change against both control
     lines (bars); '*' = baseMean < 100
  h  CDH2 expression in each culture (log2 normalised counts; line = median)
These two panels replace the former Fig. 2e (Hedgehog / cilium readout) and Additional file 10
Fig. S4c (CDH2), and take the place of the BRINP1 western blot (former Fig. 1g, now Additional
file 2 - Fig. S1).

Assembly
  1) panels g/h are drawn on a 78 x 58 mm canvas (Arial 7 pt, svg.fonttype='none');
  2) the old western-blot panel g (axes_10, line2d_84/85, text_127-131) is deleted from the
     panels a-f SVG data/figure_panels/Figure 1_261124-FBCNS.svg (matplotlib SVG, revision
     'RAB18+revised-261124' of the assembly made by fig8a-f_final.py);
  3) the g/h group (ids prefixed gh_) is inserted at x = 92 mm, y = 137 mm; canvas 170 x 195 mm;
  4) PDF via svglib/reportlab with Arial TrueType fonts embedded (text stays text).

Inputs
  data/rnaseq/diffanaresultsannotation_..._normalisedCountMatrix.xlsx  (Eoulsan normalised counts;
      session artifact 6eefad22, 'normalized_counts.xlsx')
  data/rnaseq/DE_all_genes_symbol_level.csv                           (session artifact 26549eab)
  data/figure_panels/Figure 1_261124-FBCNS.svg                        (panels a-f + old blot g)
Outputs (results/figures/)
  Figure 8_panels_g_h.{svg,pdf}      panels g-h alone
  Figure 8_261126-FBCNS.{svg,pdf}    full Figure 8 (only if the panels a-f SVG is present)

Source: make_figure8_261126.py (session script, 26 Nov 2026).
Deviations from the original script
  * paths: repository data/ and results/figures/ instead of the working directory and
    C:\\Users\\...\\RAB18+revised-261124\\;
  * fonts for the PDF: _common.font_file() (Arial, else Liberation Sans / DejaVu Sans; override
    with ARIAL_TTF, ARIAL_BOLD_TTF, ARIAL_ITALIC_TTF, ARIAL_BOLD_ITALIC_TTF) instead of
    C:\\Windows\\Fonts\\arial*.ttf;
  * if the panels a-f SVG is absent, only panels g-h are written;
  * the temporary SVG for svglib is written to results/figures/_tmp_forpdf.svg.
"""
import os
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import NORM_COUNTS, DE_SYMBOL, PANELS, font_file, out  # noqa: E402

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import Normalize
from lxml import etree

FIG_AF_SVG = PANELS / 'Figure 1_261124-FBCNS.svg'
OUT = out('Figure 8_261126-FBCNS')
GH = out('Figure 8_panels_g_h')
X0_MM, Y0_MM, H_MM = 92, 137, 195                # position of g/h block; final canvas height

# ---------- 1. data ----------
nc = pd.read_excel(NORM_COUNTS).drop_duplicates('Gene name').set_index('Gene name')
deg = pd.read_csv(DE_SYMBOL).set_index('Gene name')
grp = {'Ctrl1': ['Control-cell-line1_1', 'Control-cell-line1_4', 'Control-cell-line1_5'],
       'Ctrl2': ['Control-cell-line2_1', 'Control-cell-line2_4', 'Control-cell-line2_5'],
       'Patient': ['Patient-cells_3', 'Patient-cells_4', 'Patient-cells_5']}
C9 = sum(grp.values(), []); lab9 = ['328', '331', '332', '338', '341', '342', '335', '336', '337']
HH = ['PTCH1', 'PTCH2', 'FOXF1', 'SMO', 'GLI3']
lg = np.log2(nc.loc[HH + ['CDH2'], C9].astype(float) + 1)

# ---------- 2. panels g/h (78 x 58 mm) ----------
mpl.rcParams.update({'font.family': 'Arial', 'svg.fonttype': 'none', 'pdf.fonttype': 42, 'font.size': 7,
    'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.major.size': 2.5,
    'ytick.major.size': 2.5, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'axes.labelsize': 7,
    'lines.linewidth': 0.8, 'axes.spines.top': False, 'axes.spines.right': False})
mm = 1 / 25.4; PW, PH = 78, 58
COL = {'Ctrl1': '#56B4E9', 'Ctrl2': '#0072B2', 'Patient': '#D55E00'}
cmh = plt.get_cmap('RdBu_r'); nz = Normalize(-2, 2)
Z = lg.loc[HH]; Z = Z.sub(Z.mean(1), axis=0).div(Z.std(1, ddof=1), axis=0)
vals = deg.loc[HH, 'patient_mean_log2FC'].values
fig = plt.figure(figsize=(PW * mm, PH * mm))
def AXm(x, y, w, h): return fig.add_axes([x / PW, 1 - (y + h) / PH, w / PW, h / PH])
def T(x, y, s, **kw): fig.text(x / PW, 1 - y / PH, s, **kw)
x0, y0, CW, RH, GAP = 11, 9, 2.5, 4.2, 0.5
for gi, g in enumerate(HH):
    for j in range(9):
        xx = x0 + j * CW + GAP * (j // 3); yy = y0 + gi * RH
        fig.patches.append(Rectangle((xx / PW, 1 - (yy + RH) / PH), CW / PW, RH / PH, transform=fig.transFigure,
                                     fc=cmh(nz(np.clip(Z.loc[g].iloc[j], -2, 2))), ec='none'))
    T(x0 - 0.8, y0 + gi * RH + RH / 2, g + ('*' if deg.loc[g, 'baseMean'] < 100 else ''), ha='right', va='center', style='italic')
for k, lab in enumerate(['Ctrl1', 'Ctrl2', 'Patient']):
    T(x0 + k * (3 * CW + GAP) + 1.5 * CW, y0 - 0.8, lab, ha='center', va='bottom', fontweight='bold')
for j, l in enumerate(lab9):
    T(x0 + j * CW + GAP * (j // 3) + CW / 2, y0 + 5 * RH + 0.6, l, ha='center', va='top', rotation=90, fontsize=6.5)
axb = AXm(x0 + 9 * CW + 2 * GAP + 2, y0, 8, 5 * RH)
axb.barh(np.arange(5)[::-1], vals, color=['#B2182B' if v > 0 else '#2166AC' for v in vals], height=0.7, lw=0)
axb.set_ylim(-0.5, 4.5); axb.set_yticks([]); axb.spines['left'].set_visible(False); axb.axvline(0, color='k', lw=0.6)
axb.set_xlim(-5.2, 1.2); axb.set_xticks([-4, 0]); axb.set_xticklabels(['\u22124', '0'], fontsize=6.5)
axb.set_xlabel('Mean\nlog2 FC', fontsize=6.5, labelpad=1, linespacing=1.0)
cax = AXm(x0, y0 + 5 * RH + 9, 20, 1.6)
cb = mpl.colorbar.ColorbarBase(cax, cmap=cmh, norm=nz, orientation='horizontal', ticks=[-2, 0, 2]); cb.outline.set_linewidth(0.4)
cax.set_xticklabels(['\u22122', '0', '2'], fontsize=6.5); cax.tick_params(length=1.5, pad=1)
T(x0 + 10, y0 + 5 * RH + 13.8, 'z-score', ha='center', va='top', fontsize=6.5)
T(1, 1.5, 'g', fontsize=10, fontweight='bold', va='top', ha='left')
axh = AXm(61, 6, 16, 36); v = lg.loc['CDH2']
for i, (gname, cs) in enumerate(grp.items()):
    vv = v[cs].values
    axh.scatter(i + np.array([-0.12, 0, 0.12]), vv, s=12, color=COL[gname], edgecolor='k', lw=0.35, zorder=3)
    axh.hlines(np.median(vv), i - 0.25, i + 0.25, color='k', lw=0.8, zorder=4)
axh.set_xticks(range(3)); axh.set_xticklabels(['Ctrl1', 'Ctrl2', 'Patient'], rotation=40, ha='right', fontweight='bold')
axh.set_xlim(-0.6, 2.6); axh.set_ylim(11.2, 12.6); axh.set_yticks([11.5, 12.0, 12.5])
axh.set_ylabel('log2 normalized counts', labelpad=1); axh.set_title('CDH2', style='italic', fontweight='bold', pad=2)
T(50, 1.5, 'h', fontsize=10, fontweight='bold', va='top', ha='left')
fig.savefig(f'{GH}.svg'); fig.savefig(f'{GH}.pdf'); plt.close(fig)
print('written:', f'{GH}.svg', f'{GH}.pdf')

if not FIG_AF_SVG.exists():
    print(f'>> {FIG_AF_SVG} not found: panels a-f not merged (only g-h written)')
    sys.exit(0)

# ---------- 3. merge into the panels a-f SVG ----------
NS = {'s': 'http://www.w3.org/2000/svg'}; XL = '{http://www.w3.org/1999/xlink}'
base = etree.parse(str(FIG_AF_SVG)); broot = base.getroot(); bfig = broot.find('.//s:g[@id="figure_1"]', NS)
for k in list(bfig):   # old western-blot panel g
    if k.get('id') in {'axes_10', 'line2d_84', 'line2d_85', 'text_127', 'text_128', 'text_129', 'text_130', 'text_131'}:
        bfig.remove(k)
groot = etree.parse(f'{GH}.svg').getroot(); idmap = {}
for el in groot.iter():
    if el.get('id'): idmap[el.get('id')] = 'gh_' + el.get('id'); el.set('id', idmap[el.get('id')])
for el in groot.iter():
    for a in list(el.attrib):
        val = el.get(a)
        if 'url(#' in val or (a == XL + 'href' and val.startswith('#')):
            el.set(a, re.sub(r'#([A-Za-z0-9_\-]+)', lambda m: '#' + idmap.get(m.group(1), m.group(1)), val))
gfig = groot.find('.//s:g[@id="gh_figure_1"]', NS); gfig.remove(gfig.find('s:g[@id="gh_patch_1"]', NS))
gfig.set('id', 'panels_g_h'); gfig.set('transform', 'translate(%.4f %.4f)' % (X0_MM * 72 / 25.4, Y0_MM * 72 / 25.4))
bfig.append(gfig)
for d in groot.findall('s:defs', NS): broot.append(d)
Hpt = H_MM * 72 / 25.4
broot.set('height', '%.6fpt' % Hpt); broot.set('viewBox', '0 0 481.889764 %.6f' % Hpt)
bp = bfig.find('s:g[@id="patch_1"]/s:path', NS); bp.set('d', bp.get('d').replace('538.582677', '%.6f' % Hpt))
base.write(f'{OUT}.svg', xml_declaration=True, encoding='utf-8', standalone=False)

# ---------- 4. PDF with embedded Arial (svglib/reportlab) ----------
from svglib import svglib as SL                     # noqa: E402
from svglib.fonts import register_font              # noqa: E402
from reportlab.graphics import renderPDF            # noqa: E402
for st, wt in [('normal', 'normal'), ('normal', 'bold'), ('italic', 'normal'), ('italic', 'bold')]:
    register_font('Arial', font_file(bold=wt == 'bold', italic=st == 'italic'), weight=wt, style=st)
s = open(f'{OUT}.svg', encoding='utf-8').read().replace('font-weight: 700', 'font-weight: bold').replace("font-family: 'Arial'", 'font-family: Arial')
tmp = out('_tmp_forpdf.svg')
open(tmp, 'w', encoding='utf-8').write(s)
renderPDF.drawToFile(SL.svg2rlg(str(tmp)), f'{OUT}.pdf'); os.remove(tmp)
print('written:', f'{OUT}.svg', f'{OUT}.pdf')
