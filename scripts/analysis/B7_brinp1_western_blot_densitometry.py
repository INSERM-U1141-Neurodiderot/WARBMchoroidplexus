"""B7 - BRINP1 western blot densitometry (fetal brain, Fig. 1g; fibroblasts, Additional file 7).

Article (manuscript 261128): Additional file 2 - Fig. S1 (uncropped blots and BRINP1/actin
ratio in fibroblasts and fetal brain); in earlier drafts Fig. 1g and Additional file 7.

Integrated band density (inverted 8-bit grey levels, local background subtracted) of BRINP1
(88 kDa) and actin, computed in Python from the chemiluminescence images (not ImageJ).

Outputs (results/analysis/)
  BRINP1_WB_fetal_brain_densitometry.xlsx   (cell 852) sheets Relative_to_control_mean,
      BRINP1_actin_ratio, Raw_densitometry: FControl 1, FControl 2, FWARBM, three BRINP1
      probings of the same membrane (1:1000 overnight, 1:5000 1 h RT, 1:2000 1 h RT), one actin.
  BRINP1_WB_fibroblasts_densitometry.xlsx   (cell 862) sheets Relative_to_control_mean,
      BRINP1_actin_ratio, Raw_densitometry: 3 control + 3 WARBM fibroblast lysates.
  The Welch / Mann-Whitney tests of cell 861 are printed.

Inputs (data/western_blot/)
  BRINP1-WB-foetus.pptx  (export member inputs/01aa8506-c62-BRINP1-WB-foetus.pptx; its embedded
      media image1.tif / image3.tif / image4.tif = BRINP1 probings 1, 3, 4 and image2.png = actin;
      the crop rectangles below are those of the PowerPoint slide, 1830 x 1464 px images)
  20251208-fibros-brinp1-2_2_Chemiluminescence_.tif  (export member 87ada7ec-6c9-..., identical
      md5 to 2a97f395-888-...)
  20251205-fibros-actine-0.2sec_1_Chemiluminescence_.tif (export member 50e392c7-fd5-..., identical
      md5 to 3d7286a0-855-...)

Source: scripts/recovered/B7_BRINP1_western_blot_densitometry.py, session 8039902e cells 840
(media extraction), 844 (image loading), 846 (crop rectangles), 849 (quant_crop, lane centres),
852 (fetal xlsx, TARGET), 859/861 (fibroblast lane centres, q(), ratios, tests) and 862
(fibroblast xlsx, TARGET).

Deviations from the verbatim cells
  * the pptx media are read in memory instead of being written to wb2/;
  * exploratory cells 847 (automatic lane detection, unused by the targets) and the
    automatic peak search of cell 859 (overridden by the hand-set lane centres of cell 861)
    are dropped;
  * the preview PNGs and the two SVG quantification panels drawn in cells 850 and 862
    (BRINP1_WB_*_quantification.svg) are not produced: they were not used in the article
    (Fig. 1g and Additional file 7e were assembled from Prism by the team).
"""
import io
import re
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from scipy import stats
from scipy.ndimage import uniform_filter1d

ROOT = Path(__file__).resolve().parents[2]
WB = ROOT / "data" / "western_blot"
RES = ROOT / "results" / "analysis"
RES.mkdir(parents=True, exist_ok=True)

PPTX = WB / "BRINP1-WB-foetus.pptx"
FIB_BRINP1 = WB / "20251208-fibros-brinp1-2_2_Chemiluminescence_.tif"
FIB_ACTIN = WB / "20251205-fibros-actine-0.2sec_1_Chemiluminescence_.tif"


def L(p):
    return np.asarray(Image.open(p).convert('L')).astype(float)


# ----------------------------------------------------------------------------- fetal brain
z = zipfile.ZipFile(PPTX)
media = {Path(n).name: z.read(n) for n in z.namelist() if re.match(r'ppt/media/', n)}
E1 = L(io.BytesIO(media['image1.tif']))
E3 = L(io.BytesIO(media['image3.tif']))
E4 = L(io.BytesIO(media['image4.tif']))
EA = L(io.BytesIO(media['image2.png']))


def crop_px(sr, W=1830, H=1464):
    return int(sr['l'] * W), int(sr['t'] * H), int(W * (1 - sr['r'])), int(H * (1 - sr['b']))


C = {'E1': crop_px({'l': .51082, 't': .34744, 'r': .37719, 'b': .59823}),
     'E3': crop_px({'l': .53247, 't': .30233, 'r': .35449, 'b': .65968}),
     'E4': crop_px({'l': .47753, 't': .34777, 'r': .41103, 'b': .61362}),
     'EA': crop_px({'l': .48148, 't': .44509, 'r': .40023, 'b': .49685})}
centers = {'E1': [981, 1052, 1118], 'E3': [1005, 1094, 1162], 'E4': [905, 992, 1060], 'EA': [918, 983, 1056]}


def quant_crop(im, nm, hw=26):
    x0, y0, x1, y1 = C[nm]
    sub = 255 - im[y0:y1, x0:x1]
    rp = sub.mean(1)
    yb = int(np.argmax(uniform_filter1d(rp, 5)))
    # band rows: where row profile above half max between bg and peak
    bgr = np.percentile(rp, 10)
    thr = bgr + 0.5 * (rp[yb] - bgr)
    t0 = yb
    while t0 > 0 and rp[t0 - 1] > thr:
        t0 -= 1
    t1 = yb
    while t1 < len(rp) - 1 and rp[t1 + 1] > thr:
        t1 += 1
    t0 = max(0, t0 - 3)
    t1 = min(len(rp) - 1, t1 + 3)
    vals = []
    for c in centers[nm]:
        a, b = c - x0 - hw, c - x0 + hw
        lane = sub[:, a:b]
        outside = np.r_[lane[:max(1, t0 - 2)].ravel(), lane[t1 + 3:].ravel()]
        bgv = np.median(outside) if outside.size else 0
        vals.append(float(np.clip(lane[t0:t1 + 1] - bgv, 0, None).sum()))
    sat = float((im[y0:y1, x0:x1][t0:t1 + 1] <= 2).mean())
    return np.array(vals), (t0 + y0, t1 + y0), sat


Q = {}
for nm, im in [('E1', E1), ('E3', E3), ('E4', E4), ('EA', EA)]:
    v, rows, sat = quant_crop(im, nm)
    Q[nm] = v
    print(nm, v.round(0), rows, 'saturated frac', round(sat, 3))

labs = ['1:1000 overnight', '1:5000 1h RT', '1:2000 1h RT']
keys = ['E1', 'E3', 'E4']
samp = ['FControl 1', 'FControl 2', 'FWARBM']
raw = pd.DataFrame([[l, s, Q[k][j], Q['EA'][j], Q[k][j] / Q['EA'][j]]
                    for l, k in zip(labs, keys) for j, s in enumerate(samp)],
                   columns=['Probing', 'Sample', 'BRINP1 (integrated density, background-subtracted)',
                            'Actin (integrated density, background-subtracted)', 'BRINP1/actin'])
raw['BRINP1/actin relative to control mean'] = raw.groupby('Probing')['BRINP1/actin'].transform(lambda v: v / v.iloc[:2].mean())
prism = raw.pivot(index='Probing', columns='Sample', values='BRINP1/actin relative to control mean').loc[labs, samp].reset_index()
prism2 = raw.pivot(index='Probing', columns='Sample', values='BRINP1/actin').loc[labs, samp].reset_index()
fx = RES / 'BRINP1_WB_fetal_brain_densitometry.xlsx'
with pd.ExcelWriter(fx) as w:
    prism.to_excel(w, sheet_name='Relative_to_control_mean', index=False)
    prism2.to_excel(w, sheet_name='BRINP1_actin_ratio', index=False)
    raw.to_excel(w, sheet_name='Raw_densitometry', index=False)
print(prism.round(3).to_string(index=False))
print('mean over probings (FWARBM relative to control mean):', round(prism['FWARBM'].mean(), 2))

# ----------------------------------------------------------------------------- fibroblasts
FB = L(FIB_BRINP1)
FA = L(FIB_ACTIN)


def q(im, yb, cents, hh, hw, gap=3, bh=6):
    out = []
    sat = []
    for c in cents:
        lane = 255 - im[:, c - hw:c + hw]
        band = lane[yb - hh:yb + hh + 1]
        bgv = np.median(np.r_[lane[yb - hh - gap - bh:yb - hh - gap].ravel(), lane[yb + hh + gap:yb + hh + gap + bh].ravel()])
        out.append(float(np.clip(band - bgv, 0, None).sum()))
        sat.append(float((im[yb - hh:yb + hh + 1, c - hw:c + hw] <= 2).mean()))
    return np.array(out), np.array(sat)


prism_c = [0.486649261, 0.988037456, 0.159760795]   # earlier team (Prism) BRINP1/actin values, cell 859
prism_w = [0.693757266, 0.682885766, 0.430955698]
cB = [377, 441, 500, 566, 631, 697]                 # cell 861: lane centres (BRINP1 row 477, actin row 595)
cA = [533, 598, 662, 726, 792, 861]
vB, sB = q(FB, 477, cB, hh=8, hw=25)
vA, sA = q(FA, 595, cA, hh=10, hw=27)
r = vB / vA
rel = r / r[:3].mean()
print('BRINP1', vB.round(0), 'sat', sB.max())
print('actin', vA.round(0), 'sat', sA.max())
print('ratio', r.round(4))
print('rel', rel.round(3))
print('ratio means C,W', r[:3].mean().round(4), r[3:].mean().round(4), 'fold', (r[3:].mean() / r[:3].mean()).round(2))
print('Welch', stats.ttest_ind(r[3:], r[:3], equal_var=False).pvalue.round(3),
      'MW', stats.mannwhitneyu(r[3:], r[:3]).pvalue.round(2))
print('BRINP1 only fold', (vB[3:].mean() / vB[:3].mean()).round(2), 'actin rel', (vA / vA.mean()).round(2))
for hh, hw in [(6, 22), (10, 28), (12, 25)]:      # robustness (cell 861)
    a_, _ = q(FB, 477, cB, hh=hh, hw=hw)
    b_, _ = q(FA, 595, cA, hh=hh + 2, hw=hw)
    rr = a_ / b_
    print(' window', hh, hw, (rr / rr[:3].mean()).round(2), (rr[3:].mean() / rr[:3].mean()).round(2))

lab6 = ['Control 1', 'Control 2', 'Control 3', 'WARBM 1', 'WARBM 2', 'WARBM 3']
rawf = pd.DataFrame({'Lane': range(1, 7), 'Sample': lab6,
                     'BRINP1 88 kDa (integrated density, background-subtracted)': vB.round(0),
                     'Actin (integrated density, background-subtracted)': vA.round(0),
                     'BRINP1/actin': r.round(4), 'BRINP1/actin relative to control mean': rel.round(3),
                     'Previous Prism value (BRINP1/actin)': np.r_[prism_c, prism_w].round(4)})
pr = pd.DataFrame({'Control': rel[:3].round(3), 'WARBM': rel[3:].round(3)})
pr2 = pd.DataFrame({'Control': r[:3].round(4), 'WARBM': r[3:].round(4)})
fx = RES / 'BRINP1_WB_fibroblasts_densitometry.xlsx'
with pd.ExcelWriter(fx) as w:
    pr.to_excel(w, sheet_name='Relative_to_control_mean', index=False)
    pr2.to_excel(w, sheet_name='BRINP1_actin_ratio', index=False)
    rawf.to_excel(w, sheet_name='Raw_densitometry', index=False)
print('wrote', RES / 'BRINP1_WB_fetal_brain_densitometry.xlsx', 'and', fx)
