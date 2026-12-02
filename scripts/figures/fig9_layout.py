"""Figure 8 - final layout (journal format) of data/figure_panels/Figure8_v2.ai.

Article (manuscript 261128): Fig. 9 (Fig. 8 in earlier drafts).

Source: script-36c498a2.
This script does NOT compute the panels: it re-typesets small text in Arial 7 pt,
rescales the figure to 170 mm width and exports PDF/PNG/TIFF.
The script that generated Figure8_v2.ai (GSEA of trafficking/autophagy/lipid modules,
log2FC grid) is scripts/figures/fig9_panels.py; Figure8_v2.ai is its output after Illustrator edits.
Output: results/figures/Figure8_FBCNS.{pdf,png,tif}
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (DESEQ, RAW_COUNTS, NORM_COUNTS, DE_SYMBOL, DERIVED, EXTERNAL, PANELS,
                     apply_figure_style, panel_letter, font_file, out)

import pymupdf
from _common import out as _out  # 'out' is used below for the PDF document
import collections
import os
from PIL import Image

# Load the Figure 8 PDF
F_Fig8 = str(PANELS / 'Figure8_v2.ai')

src8 = pymupdf.open(F_Fig8, filetype='pdf')
q = src8[0]

# Get content bbox
cb8 = pymupdf.Rect()
td8 = q.get_text('dict')
for b in td8['blocks']:
    cb8 |= pymupdf.Rect(b['bbox'])
for d_ in q.get_drawings():
    cb8 |= d_['rect']
for im in q.get_image_info():
    cb8 |= pymupdf.Rect(im['bbox'])

arial = font_file()
fA = pymupdf.Font(fontfile=arial)

retype = []
for b in q.get_text('dict')['blocks']:
    for l in b.get('lines', []):
        for s in l['spans']:
            t = s['text']
            if t.strip() and (s['size'] < 7.9 or (t in ('log', ' fold change'))):
                retype.append(s)
                q.add_redact_annot(pymupdf.Rect(s['bbox']))

q.apply_redactions(images=pymupdf.PDF_REDACT_IMAGE_NONE,
                   graphics=pymupdf.PDF_REDACT_LINE_ART_NONE,
                   text=pymupdf.PDF_REDACT_TEXT_REMOVE)

clip = pymupdf.Rect(cb8.x0 - 1, cb8.y0 - 1, cb8.x1 + 1, cb8.y1 + 2)
W = 170 / 25.4 * 72
s_ = W / clip.width
H = clip.height * s_

out = pymupdf.open()
np_ = out.new_page(width=W, height=H)
np_.show_pdf_page(np_.rect, src8, 0, clip=clip)

def tx(x, y):
    return ((x - clip.x0) * s_, (y - clip.y0) * s_)

for s in retype:
    t = s['text']
    if s['size'] < 7.9 and t != '2':
        t = t.replace('vs. ', 'vs ')
        cx = (s['bbox'][0] + s['bbox'][2]) / 2
        X, Y = tx(cx, s['origin'][1])
        w = fA.text_length(t, 7)
        np_.insert_text((X - w / 2, Y), t, fontsize=7, fontname='ArialMT', fontfile=arial)

lab = 'log2 fold change'
X, Y = tx((337.3 + 401.3) / 2, 581.2)
w = fA.text_length(lab, 8.5)
np_.insert_text((X - w / 2, Y), lab, fontsize=8.5, fontname='ArialMT', fontfile=arial)

out.save(str(_out('Figure8_FBCNS.pdf')), garbage=4, deflate=True)
out.close()

cd = pymupdf.open(str(_out('Figure8_FBCNS.pdf')))
chk = cd[0]
chk.get_pixmap(dpi=300).save(str(_out('Figure8_FBCNS.png')))
cd.close()

Image.open(_out('Figure8_FBCNS.png')).save(_out('Figure8_FBCNS.tif'), dpi=(300, 300), compression='tiff_lzw')
