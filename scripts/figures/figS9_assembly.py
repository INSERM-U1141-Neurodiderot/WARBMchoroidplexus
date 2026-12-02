"""Additional file 15 - Supplementary Figure 9 (version 261122-FBCNS).

Article (manuscript 261128): panel b (SREBP2 / SREBP1c targets) is Fig. 10b; panel a was split
into Fig. 10a (lipid genes) and Additional file 14 - Fig. S9 (energy genes) outside this
repository. This script reproduces the earlier combined Additional file 15 - Fig. S9.

Source: script-1f352c0f.
  a  copied from data/figure_panels/Additional_file_15_-_Supplementary_Figure_9_261116-corrected.ai
     (53 energy/lipid genes heatmap, produced by figS9a_energy_lipid_heatmap.py then edited). Its embedded
     colour bar is redrawn and CTR1/CTR2 labels are renamed Ctrl1/Ctrl2.
  b  SREBP2 / SREBP1c target heatmap drawn here from DE_all_genes_symbol_level.csv
     and the normalised count matrix.
Output: results/figures/Additional file 15 - Supplementary Figure 9_261122-FBCNS.{pdf,svg}
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (DESEQ, RAW_COUNTS, NORM_COUNTS, DE_SYMBOL, DERIVED, EXTERNAL, PANELS,
                     apply_figure_style, panel_letter, font_file, out)

import os
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from scipy.ndimage import uniform_filter1d
import pymupdf

mpl.rcParams.update({'font.family': 'Arial', 'svg.fonttype': 'none', 'font.size': 7, 'axes.linewidth': 0.6,
                     'mathtext.fontset': 'custom', 'mathtext.rm': 'Arial'})
mpl.rcParams['pdf.fonttype'] = 42

mm = 1 / 25.4

ARIAL = font_file()
ARIALB = font_file(bold=True)

de = pd.read_csv(DE_SYMBOL).set_index('Gene name')
nc = pd.read_excel(NORM_COUNTS).drop_duplicates('Gene name').set_index('Gene name')

C1 = ['Control-cell-line1_1', 'Control-cell-line1_4', 'Control-cell-line1_5']
C2 = ['Control-cell-line2_1', 'Control-cell-line2_4', 'Control-cell-line2_5']
PP = ['Patient-cells_3', 'Patient-cells_4', 'Patient-cells_5']
cols9 = C1 + C2 + PP
lab9 = ['328', '331', '332', '338', '341', '342', '335', '336', '337']

G2 = ['HMGCS1', 'HMGCR', 'MVK', 'PMVK', 'MVD', 'IDI1', 'FDPS', 'FDFT1', 'SQLE', 'LSS', 'CYP51A1', 'TM7SF2',
      'MSMO1', 'NSDHL', 'HSD17B7', 'EBP', 'SC5D', 'DHCR7', 'DHCR24', 'LDLR', 'PCSK9', 'STARD4', 'INSIG1', 'SREBF2']
G1 = ['SREBF1', 'ACLY', 'ACACA', 'FASN', 'ELOVL6', 'SCD', 'FADS1', 'FADS2', 'ACSS2', 'ME1', 'GPAM']
genes = G2 + G1

lg = np.log2(nc.loc[genes, cols9].astype(float) + 1)
Z = lg.sub(lg.mean(1), axis=0).div(lg.std(1, ddof=1), axis=0)
mfc = (de.loc[genes, 'log2FC_Patient_vs_Ctrl1'] + de.loc[genes, 'log2FC_Patient_vs_Ctrl2']) / 2
c12 = de.loc[genes, 'log2FC_Ctrl1_vs_Ctrl2']
stab = de.loc[genes, 'changed_and_controls_similar'].astype(bool)

W, Hh = 120, 150
top = Hh - 12
rowh = (top - 22) / (len(genes) + 1)
hx, hw = 22, 40

y_of = {}
y = top
for k, g_ in enumerate(genes):
    if g_ == 'SREBF1':
        y -= rowh
    y -= rowh
    y_of[g_] = y

cm = plt.get_cmap('RdBu_r')
nm_ = mpl.colors.Normalize(-2, 2)


def draw_s9b(path):
    fig = plt.figure(figsize=(W * mm, Hh * mm))
    for g_ in genes:
        for j in range(9):
            xx = hx + j * hw / 9 + (0.6 if j >= 3 else 0) + (0.6 if j >= 6 else 0)
            fig.patches.append(plt.Rectangle((xx / W, y_of[g_] / Hh), (hw / 9) / W, rowh / Hh,
                                             transform=fig.transFigure,
                                             fc=cm(nm_(np.clip(Z.loc[g_].iloc[j], -2, 2))), ec='none'))
        fig.text((hx - 0.8) / W, (y_of[g_] + rowh / 2) / Hh, g_, ha='right', va='center', style='italic', fontsize=7)
        if stab[g_]:
            fig.text((hx - 11.5) / W, (y_of[g_] + rowh / 2) / Hh, '\u2020', ha='right', va='center', fontsize=7)
    for k, (lab, a, b) in enumerate([('Ctrl1', 0, 3), ('Ctrl2', 3, 6), ('Patient', 6, 9)]):
        x0 = hx + a * hw / 9 + 0.6 * k
        fig.text((x0 + 1.5 * hw / 9) / W, (top + 0.8) / Hh, lab, ha='center', va='bottom', fontsize=8,
                 fontweight='bold')
    for j, l_ in enumerate(lab9):
        xx = hx + j * hw / 9 + (0.6 if j >= 3 else 0) + (0.6 if j >= 6 else 0) + hw / 18
        fig.text(xx / W, (y_of[genes[-1]] - 1) / Hh, l_, ha='center', va='top', rotation=90, fontsize=7)
    for lab, gs in [('SREBP2 targets', G2), ('SREBP1c targets', G1)]:
        yc = (y_of[gs[0]] + rowh + y_of[gs[-1]]) / 2
        fig.text(4 / W, yc / Hh, lab, rotation=90, ha='center', va='center', fontsize=8, fontweight='bold')

    def bars_(x0, w, vals, title, xmax=2.5):
        ax = fig.add_axes([x0 / W, y_of[genes[-1]] / Hh, w / W, (top - y_of[genes[-1]]) / Hh])
        ax.set_ylim(y_of[genes[-1]], top)
        ax.set_xlim(-xmax, xmax)
        for g_ in genes:
            v = vals[g_]
            ax.barh(y_of[g_] + rowh / 2, v, height=rowh * 0.7, color='#B2182B' if v > 0 else '#2166AC')
        ax.axvline(0, color='black', lw=0.6)
        ax.set_yticks([])
        [ax.spines[s].set_visible(False) for s in ['left', 'right', 'top']]
        ax.tick_params(labelsize=7, width=0.6, length=2)
        ax.set_xticks([-2, 0, 2])
        ax.set_xticklabels(['\u22122', '0', '2'])
        ax.set_xlabel(title, fontsize=7.5, linespacing=1.0)

    bars_(hx + hw + 6, 22, mfc, 'Patient mean log$_2$FC\nvs. both controls')
    bars_(hx + hw + 33, 22, c12, 'Ctrl1 vs. Ctrl2\nlog$_2$FC')
    cax = fig.add_axes([hx / W, 8 / Hh, hw / W, 1.8 / Hh])
    cb = mpl.colorbar.ColorbarBase(cax, cmap=cm, norm=nm_, orientation='horizontal', ticks=[-2, -1, 0, 1, 2])
    cb.ax.set_xticklabels(['\u22122', '\u22121', '0', '1', '2'])
    cb.ax.tick_params(labelsize=7, width=0.5, length=2)
    cb.outline.set_linewidth(0.5)
    fig.text((hx + hw / 2) / W, 2.5 / Hh, 'z-score of log$_2$ normalized counts', ha='center', va='center',
             fontsize=7.5)
    fig.text((hx + hw + 6) / W, 5 / Hh, '\u2020 control-stable change (also in panel a)', ha='left', va='center',
             fontsize=7)
    fig.text(0.5 / W, (Hh - 0.5) / Hh, 'b', fontsize=10, fontweight='bold', va='top')
    fig.savefig(path)
    plt.close(fig)


draw_s9b(out('_tmp_S9b.pdf'))

db = pymupdf.open(str(out('_tmp_S9b.pdf')))
pb = db[0]
bbb = pymupdf.Rect()
for dr in pb.get_drawings():
    bbb |= dr['rect']
for b in pb.get_text('dict')['blocks']:
    bbb |= pymupdf.Rect(b['bbox'])
bbb = bbb & pb.rect
cbx = pymupdf.Rect(bbb.x0 - 1, bbb.y0 - 1, bbb.x1 + 1, bbb.y1 + 1)

d9 = pymupdf.open(str(PANELS / 'Additional_file_15_-_Supplementary_Figure_9_261116-corrected.ai'), filetype='pdf')
p9 = d9[0]

fA = pymupdf.Font(fontfile=ARIAL)

frame = pymupdf.Rect(95, 63, 577, 630)

img = p9.get_image_info(xrefs=True)[0]
ib = pymupdf.Rect(img['bbox'])
pix = pymupdf.Pixmap(d9, img['xref'])

p9.add_redact_annot(ib, fill=False)
p9.apply_redactions(images=pymupdf.PDF_REDACT_IMAGE_REMOVE, graphics=pymupdf.PDF_REDACT_LINE_ART_NONE,
                    text=pymupdf.PDF_REDACT_TEXT_NONE)

n = 200
for i in range(n):
    x0_cb = ib.x0 + ib.width * i / n
    x1_cb = ib.x0 + ib.width * (i + 1) / n + 0.05
    c = cm(i / (n - 1))[:3]
    p9.draw_rect(pymupdf.Rect(x0_cb, ib.y0, x1_cb, ib.y1), color=None, fill=c, width=0)
p9.draw_rect(ib, color=(0, 0, 0), width=0.4)

fB = pymupdf.Font(fontfile=ARIALB)
plan_ctr = []
for b in p9.get_text('dict')['blocks']:
    for l in b.get('lines', []):
        for s in l['spans']:
            t = s['text'].strip()
            if t in ('CTR1', 'CTR2'):
                new = 'Ctrl1' if t == 'CTR1' else 'Ctrl2'
                x0, y0, x1, y1 = s['bbox']
                w = fB.text_length(new, fontsize=s['size'])
                plan_ctr.append((new, (x0 + x1) / 2 - w / 2, s['origin'][1], s['size']))
                p9.add_redact_annot(pymupdf.Rect(x0, y0 + 1, x1, y1 - 1), fill=False)
            if 'Supplementary' in s['text']:
                p9.add_redact_annot(pymupdf.Rect(s['bbox']), fill=False)

p9.apply_redactions(images=pymupdf.PDF_REDACT_IMAGE_NONE, graphics=pymupdf.PDF_REDACT_LINE_ART_NONE,
                    text=pymupdf.PDF_REDACT_TEXT_REMOVE)

p9.insert_font(fontname='ArialB', fontfile=ARIALB)
for new, x, y, sz in plan_ctr:
    p9.insert_text((x, y), new, fontsize=sz, fontname='ArialB')

bb9 = pymupdf.Rect()
for dr in p9.get_drawings():
    r_ = dr['rect']
    if r_.width >= frame.width - 2 and r_.height >= frame.height - 2:
        continue
    if frame.contains(r_):
        bb9 |= r_
for b in p9.get_text('dict')['blocks']:
    r_ = pymupdf.Rect(b['bbox'])
    if frame.contains(r_):
        bb9 |= r_

ca = pymupdf.Rect(bb9.x0 - 2, bb9.y0 - 2, bb9.x1 + 2, 628.5)

gap = 14
lettw = 14
Wt = lettw + ca.width + gap + cbx.width
Ht = max(ca.height, cbx.height) + 2

out9 = pymupdf.open()
q = out9.new_page(width=Wt, height=Ht)
q.insert_font(fontname='LetterBd', fontfile=ARIALB)
q.insert_text((2, 12), 'a', fontsize=10, fontname='LetterBd')
q.show_pdf_page(pymupdf.Rect(lettw, 1, lettw + ca.width, 1 + ca.height), d9, 0, clip=ca)
q.show_pdf_page(pymupdf.Rect(lettw + ca.width + gap, 1, lettw + ca.width + gap + cbx.width, 1 + cbx.height), db, 0,
                clip=cbx)

fS9 = str(out('Additional file 15 - Supplementary Figure 9_261122-FBCNS.pdf'))
out9.save(fS9, garbage=4, deflate=True)
open(fS9.replace('.pdf', '.svg'), 'w', encoding='utf8').write(q.get_svg_image(text_as_path=False))
