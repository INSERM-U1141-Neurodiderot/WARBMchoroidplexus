# B4_B5: Fig. S1 a-c: PCA of 9 cultures, design schematic, control-difference scatter; CDH2 per culture -> pca_9cultures_vst_top500.csv, SuppFig1_ab_PCA_strategy.svg, SuppFig1_complete.svg
# Recovered verbatim from the Claude Science execution log (project proj_4f2940a7e739).
# Target cell(s): session 8039902e cell 31, session 8039902e cell 41, session 8039902e cell 181
# Automatic backward slice: only the cells that define names or write files needed by the targets are kept, in execution order.
# Each KERNEL block started from a fresh Python process; run the blocks in order.
# host.artifact_path('<version_id>') works only inside Claude Science; elsewhere replace it with the path to the file listed below.
# Artifact versions referenced:
#   0d80ece6-aaca-421d-9fad-95322f837e22  ->  Truchon-Noel-Dufour-et-al_261104_SuppFig1def.docx
#   47636919-2186-465c-9c6a-227e1de92e1f  ->  deseq2_Patient_vs_Controle2.csv
#   741c158b-956a-4d2b-876f-f8560a5071c9  ->  Truchon-Noel-Dufour-et-al_261104.docx
#   81c05c57-5c18-4371-891c-369ec911e1f6  ->  Draft1_v10_BrainCSF_genotype.docx
#   87fb0f11-91e9-417a-95cc-a9fcdf4f49a4  ->  deseq2_Patient_vs_Controle1.csv
#   8b077e07-172e-438b-b42f-a36d6a84f77c  ->  diffanaresultsannotation_deseq2_Experiment1-normalisation_rawCountMatrix.xlsx
#   da8c0173-0199-4930-b314-4637a70ec47e  ->  diffanaresultsannotation_deseq2_Experiment1-normalisation_rawCountMatrix.xlsx
#   db26bf4b-00a2-4619-84f9-d680182b268b  ->  SuppFig1_composite.png
#   ebcf23e8-39b7-47dd-b6dd-1033c63f427a  ->  deseq2_Controle1_vs_Controle2.csv

# ============================================================================
# KERNEL a44ed807 (session 8039902e, conda env 'python') -- the cells below ran in one Python process
# ============================================================================

# ---- cell 26 | session 8039902e | 2026-11-03 19:39:46 | env python | status ok

from docx import Document
import re, hashlib
d=Document(host.artifact_path('81c05c57-5c18-4371-891c-369ec911e1f6'))
ns='{http://schemas.openxmlformats.org/drawingml/2006/main}'
rid_attr='{http://schemas.openxmlformats.org/officeDocument/2006/relationships}embed'
for i,p in enumerate(d.paragraphs):
    blips=p._p.findall('.//'+ns+'blip')
    if blips or re.match(r'(?i)(Supplementary Figure|Additional file|Figure \d)',p.text):
        imgs=[]
        for b in blips:
            part=d.part.related_parts[b.get(rid_attr)]
            imgs.append((part.partname, hashlib.md5(part.blob).hexdigest()[:8], len(part.blob)))
        print(i,p.style.name,'|',p.text[:150],'|',imgs)
arts=host.artifacts()['artifacts']
print([ (a['filename'],a['latest_version_id']) for a in arts if re.search(r'(?i)pca|suppfig1|supp_fig|figS1',a['filename'])])

# ---- cell 27 | session 8039902e | 2026-11-03 19:39:56 | env python | status ok

b=d.paragraphs[63]._p.findall('.//'+ns+'blip')[0]
open('sf1_current.png','wb').write(d.part.related_parts[b.get(rid_attr)].blob)
print(d.paragraphs[64].text)
host.view_image('sf1_current.png')

# ---- cell 28 | session 8039902e | 2026-11-03 19:40:05 | figure-style skill helper (auto-injected) | status ok
# skill:figure-style kernel.py (auto-injected on skill load)
META_GREY = "#888888"


def apply_figure_style(*, frame="open", font=None, sizes=(8, 7, 6), grid=False):
    """Set matplotlib rcParams for publication-grade output. Call once before plotting.

    This sets mechanics (role-mapped font-size ladder, outward ticks, frameless
    legends, 300-dpi save, Type-42 embedded fonts) — not a house aesthetic.
    Frame, font and the size ladder are parameters.

    frame : 'open' (bottom+left spines, default) | 'boxed' (all four) | 'none'
    font  : sans-serif family name; None = system default sans-serif
    sizes : (base, secondary, tick) — titles/axis-labels, legend/annotation, ticks
    grid  : whether to draw axes.grid (default False)
    """
    import matplotlib as mpl
    if frame not in ("open", "boxed", "none"):
        raise ValueError(f"frame must be 'open'|'boxed'|'none', got {frame!r}")

    try:
        import os, sys, glob, matplotlib.font_manager as fm
        fdir = os.path.join(os.environ.get("CONDA_PREFIX") or sys.prefix, "fonts")
        if os.path.isdir(fdir):
            known = {f.fname for f in fm.fontManager.ttflist}
            for f in glob.glob(os.path.join(fdir, "*.ttf")):
                if f not in known:
                    fm.fontManager.addfont(f)
    except Exception:
        pass
    base, secondary, tick = sizes
    boxed = (frame == "boxed")
    rc = {
        "font.family": "sans-serif",
        "font.size": base,
        "axes.labelsize": base,
        "axes.titlesize": base,
        "legend.fontsize": secondary,
        "xtick.labelsize": tick,
        "ytick.labelsize": tick,
        "axes.linewidth": 0.6,
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 3, "ytick.major.size": 3,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "axes.spines.top": boxed, "axes.spines.right": boxed,
        "axes.spines.left": frame != "none", "axes.spines.bottom": frame != "none",
        "axes.grid": bool(grid),
        "legend.frameon": False,
        "figure.dpi": 200,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "axes.titleweight": "normal",
        "axes.titlelocation": "left",
        "axes.labelweight": "normal",
        "lines.linewidth": 1.2,
        "patch.linewidth": 0.6,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    }
    if font:
        rc["font.sans-serif"] = [font, "DejaVu Sans"]
    mpl.rcParams.update(rc)


def set_frame(ax, style="open"):
    """§3: set spine visibility on an existing axes. style ∈ {'open','boxed','none'}."""
    show = {"open": (False, False, True, True),
            "boxed": (True, True, True, True),
            "none": (False, False, False, False)}[style]
    for side, vis in zip(("top", "right", "bottom", "left"), show):
        ax.spines[side].set_visible(vis)
        if vis:
            ax.spines[side].set_linewidth(0.6)
    ax.tick_params(direction="out", length=0 if style == "none" else 3, width=0.6)


def panel_letter(ax, letter, dx=-0.18, dy=1.02, case="lower", fontsize=None):
    """§5.7: bold panel letter outside top-left of axes. case ∈ {'lower','upper'}."""
    import matplotlib.pyplot as plt
    if fontsize is None:
        fontsize = plt.rcParams.get("font.size", 8) + 1
    s = letter.lower() if case == "lower" else letter.upper()
    ax.text(dx, dy, s, transform=ax.transAxes,
            fontweight="bold", fontsize=fontsize, va="bottom", ha="left")


def focal_palette(labels, focal, focal_color, other="muted", base_colors=None):
    """§4.2: map labels → colors with the focal series visually dominant.

    other='muted'   — desaturate base_colors (or a default cycle) toward gray
    other='grey'    — uniform light gray for all non-focal
    other='ordinal' — non-focal on a single light→dark gray ramp (input order)
    """
    import matplotlib.colors as mcolors
    import matplotlib.pyplot as plt
    focal_set = {focal} if isinstance(focal, str) else set(focal)
    n = len(labels)
    if not focal_set & set(labels):
        raise ValueError(f"focal {focal!r} not found in labels")
    if base_colors is None:
        base_colors = plt.rcParams["axes.prop_cycle"].by_key().get("color", ["#444444"])
    base_colors = [base_colors[i % len(base_colors)] for i in range(n)]
    if other == "grey":
        rest = ["#BCBCBC"] * n
    elif other == "ordinal":
        nf = max(1, n - len(focal_set))
        ramp = [mcolors.to_hex((v, v, v)) for v in
                ([0.55] if nf == 1 else [0.80 - 0.35 * i / (nf - 1) for i in range(nf)])]
        rest, k = [], 0
        for l in labels:
            rest.append(ramp[min(k, nf - 1)]); k += (l not in focal_set)
    else:
        def mute(c):
            r, g, b = mcolors.to_rgb(c)
            m = (r + g + b) / 3
            return mcolors.to_hex((0.3 * r + 0.7 * m, 0.3 * g + 0.7 * m, 0.3 * b + 0.7 * m))
        rest = [mute(c) for c in base_colors]
    return [focal_color if l in focal_set else rest[i] for i, l in enumerate(labels)]


def bar_with_points(ax, x, ymat, labels, colors, jitter=0.08, show_points=True,
                    errorbar=None, point_alpha=0.5, point_size=8):
    """§6.1: bar = mean; optionally overlay raw points or draw an interval.

    colors   : per-label color list (e.g. from focal_palette)
    errorbar : None | 'sd' | 'ci95' — drawn only when show_points is False.
               'ci95' is the t-distribution 95% CI of the mean
               (half-width t_{0.975,n-1} · s/√n); correct at small n where the
               z-approximation (1.96·s/√n) is markedly too narrow.
    """
    import numpy as np
    means = np.array([np.mean(y) for y in ymat], float)
    err = None
    if errorbar and not show_points:
        if errorbar == "sd":
            err = np.array([np.std(y, ddof=1) if np.asarray(y).size > 1 else 0 for y in ymat])
        elif errorbar == "ci95":
            from scipy.stats import t
            def _hw(y):
                n = np.asarray(y).size
                return t.ppf(0.975, n - 1) * np.std(y, ddof=1) / np.sqrt(n) if n > 1 else 0
            err = np.array([_hw(y) for y in ymat])
    ax.bar(x, means, color=colors, width=0.7, edgecolor="none",
           yerr=err, error_kw={"elinewidth": 0.8, "capsize": 0})
    if show_points:
        for xi, ys in zip(x, ymat):
            ys = np.asarray(ys)
            if ys.ndim and ys.size > 1:
                jit = (np.random.rand(ys.size) - 0.5) * 2 * jitter
                ax.scatter(np.full(ys.size, xi) + jit, ys, s=point_size, color="black",
                           alpha=point_alpha, zorder=3, linewidths=0)
    ax.set_xticks(x); ax.set_xticklabels(labels)
    return ax


def strip_with_median(ax, groups, values, colors=None, jitter=0.12):
    """§6.1: jittered points + bold horizontal median tick per group."""
    import numpy as np
    labs = list(groups)
    if colors is None:
        colors = ["#444444"] * len(labs)
    for i, (ys, c) in enumerate(zip(values, colors)):
        ys = np.asarray(ys)
        jit = (np.random.rand(ys.size) - 0.5) * 2 * jitter
        ax.scatter(np.full(ys.size, i) + jit, ys, s=10, color=c, alpha=0.6, linewidths=0, zorder=2)
        m = np.median(ys)
        ax.plot([i - 0.22, i + 0.22], [m, m], color="black", lw=1.6, zorder=3)
    ax.set_xticks(range(len(labs))); ax.set_xticklabels(labs)
    return ax


def goodness_arrow(ax, text="higher = better", loc="upper left", axis="y", fontsize=None):
    """§3.6: small upright direction-of-goodness cue in the margin."""
    import matplotlib.pyplot as plt
    if fontsize is None:
        fontsize = plt.rcParams["legend.fontsize"]
    pos = {"upper left": (0.02, 0.98), "upper right": (0.98, 0.98),
           "lower left": (0.02, 0.02), "lower right": (0.98, 0.02)}[loc]
    ha = "left" if "left" in loc else "right"
    va = "top" if "upper" in loc else "bottom"
    arrow = "↑ " if axis == "y" else "→ "
    ax.text(pos[0], pos[1], arrow + text, transform=ax.transAxes,
            fontsize=fontsize, color=META_GREY, ha=ha, va=va)


def two_tier_label(name, meta):
    """§5: two-line label string (name / metadata). Meta line styled separately by caller."""
    return f"{name}\n{meta}"


def end_of_line_labels(ax, xs, ys, labels, colors=None, dx=0.01, fontsize=None):
    """§6.3 / §7.3: label each line series at its right end instead of a legend box."""
    import matplotlib.pyplot as plt
    if fontsize is None:
        fontsize = plt.rcParams["font.size"]
    if colors is None:
        colors = [None] * len(labels)
    span = ax.get_xlim()[1] - ax.get_xlim()[0]
    for x, y, lab, c in zip(xs, ys, labels, colors):
        ax.text(x[-1] + dx * span, y[-1], lab, color=c, va="center", ha="left", fontsize=fontsize)


def panel_crops(fig, dpi=None, pad_px=6, bbox_inches=None, pad_inches=None):
    """§9.2: pixel-space crop boxes for each lettered panel in the SAVED PNG.

    Returns ``{letter: (x0, y0, x1, y1)}`` in image-space pixels (origin
    top-left, matching ``host.view_image(path, crop=...)`` and PIL's
    ``Image.crop``). Panels are detected as bold single-character ``Text``
    objects placed by :func:`panel_letter`; each panel's crop is its axes'
    tightbbox mapped into the saved file's pixel space, padded by ``pad_px``.
    For §3.4 composites (abutting subplots sharing an axis, letter on the
    leftmost only) the crop unions in letterless ``sharex``/``sharey`` siblings
    on the same grid row/col so the whole composite is covered. When no axes
    carries a panel letter (standalone plot, or a figure-composer sub-agent),
    falls back to one crop per axes keyed by index.

    ``bbox_inches`` mirrors ``Figure.savefig`` semantics: ``None`` means
    *consult rcParams* (so under :func:`apply_figure_style` it resolves to
    ``'tight'``); pass an explicit ``Bbox`` only if you saved with one. The
    boxes are clamped to the saved image extent regardless.

        >>> fig.savefig("fig.png")            # bbox_inches='tight' via rcParams
        >>> for letter, box in panel_crops(fig).items():
        ...     host.view_image("fig.png", crop=box)
    """
    import matplotlib as mpl
    import matplotlib.text
    if dpi is None:
        dpi = mpl.rcParams.get("savefig.dpi", fig.dpi)
        if dpi == "figure":
            dpi = fig.dpi
    dpi = float(dpi)
    if bbox_inches is None:
        bbox_inches = mpl.rcParams.get("savefig.bbox")
    fig.canvas.draw()
    r = fig.canvas.get_renderer()

    if bbox_inches == "tight":
        if pad_inches is None:
            pad_inches = mpl.rcParams.get("savefig.pad_inches", 0.1)
        tb = fig.get_tightbbox(r).padded(pad_inches)
        ox_in, oy_in = tb.x0, tb.y0
        W_in, H_in = tb.width, tb.height
    elif isinstance(bbox_inches, mpl.transforms.BboxBase):
        ox_in, oy_in = bbox_inches.x0, bbox_inches.y0
        W_in, H_in = bbox_inches.width, bbox_inches.height
    else:
        ox_in, oy_in = 0.0, 0.0
        W_in, H_in = fig.get_size_inches()
    W_px, H_px = int(round(W_in * dpi)), int(round(H_in * dpi))
    lettered = {}
    for ax in fig.axes:
        for t in ax.findobj(matplotlib.text.Text):
            s = (t.get_text() or "").strip()
            if len(s) == 1 and s.isalpha() and t.get_fontweight() in ("bold", 700):
                lettered[ax] = s
                break



    if not lettered:
        lettered = {ax: str(i) for i, ax in enumerate(fig.axes)}
    out = {}
    for ax, letter in lettered.items():
        bbs = [ax.get_tightbbox(r)]




        ss = ax.get_subplotspec()
        for sib in fig.axes:
            if sib is ax or sib in lettered:
                continue
            ssib = sib.get_subplotspec()
            same_row = ss is None or ssib is None or ss.rowspan == ssib.rowspan
            same_col = ss is None or ssib is None or ss.colspan == ssib.colspan
            if ((ax.get_shared_y_axes().joined(ax, sib) and same_row)
                    or (ax.get_shared_x_axes().joined(ax, sib) and same_col)):
                bbs.append(sib.get_tightbbox(r))
        bb = mpl.transforms.Bbox.union(bbs)

        bx0 = (bb.x0 / fig.dpi - ox_in) * dpi
        bx1 = (bb.x1 / fig.dpi - ox_in) * dpi
        by0 = H_px - (bb.y1 / fig.dpi - oy_in) * dpi
        by1 = H_px - (bb.y0 / fig.dpi - oy_in) * dpi
        out[letter] = (
            max(int(bx0) - pad_px, 0),
            max(int(by0) - pad_px, 0),
            min(int(bx1) + pad_px, W_px),
            min(int(by1) + pad_px, H_px),
        )
    return out

# ---- cell 29 | session 8039902e | 2026-11-03 19:43:34 | env python | status ok

import pandas as pd, numpy as np
cols={}
for vid in ['8b077e07-172e-438b-b42f-a36d6a84f77c','da8c0173-0199-4930-b314-4637a70ec47e']:
    df=pd.read_excel(host.artifact_path(vid), engine='openpyxl')
    cols[vid]=df
    print(vid[:8], df.shape, [c for c in df.columns if re.match(r'2025',str(c))][:20])

# ---- cell 30 | session 8039902e | 2026-11-03 19:43:52 | env python | status ok

df=cols['8b077e07-172e-438b-b42f-a36d6a84f77c']
libs=[c for c in df.columns if re.match(r'2025-\d+[ab]$',str(c))]
X=df[libs].apply(pd.to_numeric,errors='coerce').fillna(0)
X.index=df['Gene name'].astype(str)+'|'+df.index.astype(str)
cult=X.T.groupby(lambda s:s[:-1]).sum().T   # 9 cultures
cond={'2025-328':'Ctrl1','2025-331':'Ctrl1','2025-332':'Ctrl1','2025-338':'Ctrl2','2025-341':'Ctrl2','2025-342':'Ctrl2','2025-335':'Patient','2025-336':'Patient','2025-337':'Patient'}
def mor(M):
    M=M[M.sum(1)>=10]
    pos=M[(M>0).all(1)]
    lg=np.log(pos); sf=np.exp((lg.sub(lg.mean(1),axis=0)).median())
    return M/sf, sf
def pca(M, ntop=500, vst=True):
    N,_=mor(M)
    try:
        if not vst: raise ImportError
        from pydeseq2.dds import DeseqDataSet
        raise ImportError
    except ImportError:
        L=np.log2(N+1)
    v=L.var(1).sort_values(ascending=False).index[:ntop]
    Z=L.loc[v]; Z=Z.sub(Z.mean(1),axis=0).T
    U,S,Vt=np.linalg.svd(Z.values,full_matrices=False)
    ev=S**2/np.sum(S**2)
    return pd.DataFrame(U[:,:2]*S[:2],index=Z.index,columns=['PC1','PC2']), ev
for name,M in [('9 cultures',cult),('18 libraries',X)]:
    for nt in [500, None]:
        sc,ev=pca(M, ntop=nt if nt else len(M))
        print(name, 'top',nt, np.round(ev[:3]*100,1))
import importlib.util; print('pydeseq2', importlib.util.find_spec('pydeseq2') is not None)

# ============================================================================
# KERNEL f42ff1da (session 8039902e, conda env 'rnaseq') -- the cells below ran in one Python process
# ============================================================================

# ---- cell 31 | session 8039902e | 2026-11-03 19:47:41 | env rnaseq | status ok <-- TARGET

import pandas as pd, numpy as np, re, warnings; warnings.filterwarnings('ignore')
import pydeseq2; from pydeseq2.dds import DeseqDataSet
print(pydeseq2.__version__)
df=pd.read_excel(host.artifact_path('8b077e07-172e-438b-b42f-a36d6a84f77c'), engine='openpyxl')
libs=[c for c in df.columns if re.match(r'2025-\d+[ab]$',str(c))]
X=df[libs].apply(pd.to_numeric,errors='coerce').fillna(0).astype(int)
X.index=df.iloc[:,0].astype(str)
cult=X.T.groupby(lambda s:s[:-1]).sum()
cult=cult.loc[:,cult.sum(0)>=10]
cond={'2025-328':'Ctrl1','2025-331':'Ctrl1','2025-332':'Ctrl1','2025-338':'Ctrl2','2025-341':'Ctrl2','2025-342':'Ctrl2','2025-335':'Patient','2025-336':'Patient','2025-337':'Patient'}
meta=pd.DataFrame({'condition':[cond[s] for s in cult.index]},index=cult.index)
dds=DeseqDataSet(counts=cult, metadata=meta, design='~condition', quiet=True)
dds.vst(use_design=False)
V=pd.DataFrame(dds.layers['vst_counts'],index=cult.index,columns=cult.columns)
def pcs(V,ntop):
    v=V.var(0).sort_values(ascending=False).index[:ntop]; Z=V[v]-V[v].mean(0)
    U,S,Vt=np.linalg.svd(Z.values,full_matrices=False); ev=S**2/(S**2).sum()
    return pd.DataFrame(U[:,:3]*S[:3],index=V.index,columns=['PC1','PC2','PC3']),ev
for nt in [500,1000,len(V.columns)]:
    sc,ev=pcs(V,nt); print(nt, np.round(ev[:3]*100,1))
sc,ev=pcs(V,500); sc['condition']=meta.condition
sc.to_csv('pca_9cultures_vst_top500.csv'); print(sc.round(1))
print(cult.shape)

# ============================================================================
# KERNEL a44ed807 (session 8039902e, conda env 'python') -- the cells below ran in one Python process
# ============================================================================

# ---- cell 40 | session 8039902e | 2026-11-03 19:51:40 | env python | status ok

import matplotlib as mpl, matplotlib.pyplot as plt, pandas as pd, numpy as np
from matplotlib.patches import FancyBboxPatch
apply_figure_style(sizes=(8,7,6))
mpl.rcParams['svg.fonttype']='none'
sc=pd.read_csv('pca_9cultures_vst_top500.csv',index_col=0)
COL={'Ctrl1':'#56B4E9','Ctrl2':'#0072B2','Patient':'#D55E00'}
LAB={'Ctrl1':'Control line 1','Ctrl2':'Control line 2','Patient':'WARBM patient'}
fig=plt.figure(figsize=(7.2,3.1))
gs=fig.add_gridspec(1,2,width_ratios=[1,1.35],wspace=0.25)
ax=fig.add_subplot(gs[0])
for c in ['Ctrl1','Ctrl2','Patient']:
    s=sc[sc.condition==c]
    ax.scatter(s.PC1,s.PC2,s=36,color=COL[c],edgecolor='k',lw=0.4,zorder=3)
    ax.text(s.PC1.mean(), s.PC2.mean()+(4.5 if c!='Ctrl1' else -5.5), LAB[c], color=COL[c], ha='center',
            va='bottom' if c!='Ctrl1' else 'top', fontsize=7)
ax.set_xlabel('PC1 (80.2% of variance)'); ax.set_ylabel('PC2 (18.6% of variance)')
ax.set_xticks([]); ax.set_yticks([])
ax.set_xlim(-28,42); ax.set_ylim(-22,23)
ax.set_title('Patient cells separate from both control lines', loc='left')
# panel b schematic
bx=fig.add_subplot(gs[1]); bx.set_xlim(0,10); bx.set_ylim(0,10); bx.axis('off')
def box(x,y,w,h,txt,fc='white',ec='0.3',tc='k'):
    bx.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.12',fc=fc,ec=ec,lw=0.8))
    bx.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=7,color=tc)
def arr(x1,y1,x2,y2): bx.annotate('',xy=(x2,y2),xytext=(x1,y1),arrowprops=dict(arrowstyle='-|>',lw=0.8,color='0.3'))
box(0.1,7.6,3.0,1.6,'Patient vs\ncontrol line 1\n7,958 genes')
box(3.5,7.6,3.0,1.6,'Patient vs\ncontrol line 2\n8,052 genes')
box(6.9,7.6,3.0,1.6,'Control line 1 vs\ncontrol line 2\n6,005 genes')
arr(1.6,7.5,3.3,5.75); arr(5.0,7.5,4.0,5.75)
box(1.4,4.0,4.2,1.6,'Changed vs both controls,\nsame direction: 4,938 genes\n(2,345 up, 2,593 down)',fc='#FBE3D6',ec=COL['Patient'])
arr(8.4,7.5,7.8,5.75)
box(6.2,4.0,3.7,1.6,'Controls similar:\npadj ≥ 0.05 and\n|log2FC| < 0.5',fc='#E8F1F8',ec=COL['Ctrl2'])
arr(3.5,3.9,4.9,2.35); arr(8.05,3.9,6.6,2.35)
box(2.6,0.6,6.0,1.6,'Interpreted: changed vs both controls\nAND controls similar',fc='white',ec='k')
bx.text(0.1,9.85,'Genes with padj < 0.05 in each DESeq2 comparison',fontsize=7,va='top',color='0.3')
bx.set_title('Comparison strategy and control-agreement rule',loc='left')
panel_letter(ax,'a'); panel_letter(bx,'b')
fig.savefig('SuppFig1_ab_PCA_strategy.svg'); fig.savefig('SuppFig1_ab_PCA_strategy.png',dpi=300)
r=fig.canvas.get_renderer()
T=[(t,t.get_window_extent(r)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
ov=[(a.get_text()[:25],b.get_text()[:25]) for i,(a,ba) in enumerate(T) for b,bb in T[i+1:] if ba.overlaps(bb)]
print(ov)
host.view_image('SuppFig1_ab_PCA_strategy.png')

# ---- cell 41 | session 8039902e | 2026-11-03 19:52:17 | env python | status ok <-- TARGET

import matplotlib.image as mpimg
def draw_ab(fig, gsrow):
    g=gsrow.subgridspec(1,2,width_ratios=[1,1.45],wspace=0.22)
    ax=fig.add_subplot(g[0])
    for c in ['Ctrl1','Ctrl2','Patient']:
        s=sc[sc.condition==c]
        ax.scatter(s.PC1,s.PC2,s=36,color=COL[c],edgecolor='k',lw=0.4,zorder=3)
        x0,y0=s.PC1.mean(),s.PC2.mean()
        if c=='Patient': ax.text(x0,y0+4,LAB[c],color=COL[c],ha='center',va='bottom',fontsize=7)
        else: ax.text(x0+4,y0,LAB[c],color=COL[c],ha='left',va='center',fontsize=7)
    ax.set_xlabel('PC1 (80.2% of variance)'); ax.set_ylabel('PC2 (18.6% of variance)')
    ax.set_xticks([]); ax.set_yticks([]); ax.set_xlim(-28,42); ax.set_ylim(-22,23)
    ax.text(0.98,0.03,'n = 3 cultures per line',transform=ax.transAxes,ha='right',va='bottom',fontsize=6,color='0.35')
    ax.set_title('Patient cells separate\nfrom both control lines',loc='left')
    bx=fig.add_subplot(g[1]); bx.set_xlim(0,10.2); bx.set_ylim(0,10); bx.axis('off')
    def box(x,y,w,h,txt,fc='white',ec='0.3'):
        bx.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.1',fc=fc,ec=ec,lw=0.8))
        bx.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=6.5 if False else 6)
    def arr(x1,y1,x2,y2): bx.annotate('',xy=(x2,y2),xytext=(x1,y1),arrowprops=dict(arrowstyle='-|>',lw=0.8,color='0.3'))
    box(0.1,7.4,3.1,1.7,'Patient vs\ncontrol line 1\n7,958 genes')
    box(3.55,7.4,3.1,1.7,'Patient vs\ncontrol line 2\n8,052 genes')
    box(7.0,7.4,3.1,1.7,'Control line 1 vs\ncontrol line 2\n6,005 genes')
    arr(1.65,7.3,3.0,5.85); arr(5.1,7.3,4.2,5.85); arr(8.55,7.3,8.3,5.85)
    box(0.6,3.9,5.3,1.8,'Changed vs both controls,\nsame direction: 4,938 genes\n(2,345 up, 2,593 down)',fc='#FBE3D6',ec=COL['Patient'])
    box(6.5,3.9,3.6,1.8,'Controls similar:\npadj ≥ 0.05 and\n|log2FC| < 0.5',fc='#E8F1F8',ec=COL['Ctrl2'])
    arr(3.25,3.8,4.6,2.45); arr(8.3,3.8,6.6,2.45)
    box(2.2,0.6,6.6,1.7,'Interpreted as patient-specific:\nchanged vs both controls AND controls similar')
    bx.text(0.1,9.95,'Genes with padj < 0.05 in each DESeq2 comparison',fontsize=6,va='top',color='0.35')
    bx.set_title('Comparison strategy and\ncontrol-agreement rule',loc='left')
    return ax,bx
fig=plt.figure(figsize=(7.2,3.3))
ax,bx=draw_ab(fig, fig.add_gridspec(1,1)[0])
panel_letter(ax,'a'); panel_letter(bx,'b')
fig.savefig('SuppFig1_ab_PCA_strategy.svg'); fig.savefig('SuppFig1_ab_PCA_strategy.png',dpi=300)
r=fig.canvas.get_renderer()
T=[(t,t.get_window_extent(r)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
print([(a.get_text()[:25],b.get_text()[:25]) for i,(a,ba) in enumerate(T) for b,bb in T[i+1:] if ba.overlaps(bb)])
# composite for the docx: a,b on top, existing panel c below
img=mpimg.imread('sf1_current.png')
F=plt.figure(figsize=(7.2,9.8))
G=F.add_gridspec(2,1,height_ratios=[3.3,6.3],hspace=0.12)
a2,b2=draw_ab(F,G[0]); panel_letter(a2,'a'); panel_letter(b2,'b')
cx=F.add_subplot(G[1]); cx.imshow(img); cx.axis('off'); 
F.text(0.02, cx.get_position().y1+0.005,'c',fontweight='bold',fontsize=10,va='bottom')
F.savefig('SuppFig1_composite.png',dpi=300)
host.view_image('SuppFig1_composite.png')

# ---- cell 44 | session 8039902e | 2026-11-03 19:53:15 | env python | status ok

import shutil, os
dst=r'C:\Users\adeli\Documents\Warburg-project\Transcriptomique\Manuscrits_drafts_2026'
done=[]
for f in ['Draft1_v11_BrainCSF_SuppFig1_PCA.docx','SuppFig1_ab_PCA_strategy.svg','SuppFig1_ab_PCA_strategy.png','SuppFig1_composite.png']:
    t=os.path.join(dst,f)
    if not os.path.exists(t): shutil.copy(f,t); done.append(f)
print(done)

# ---- cell 54 | session 8039902e | 2026-11-03 21:38:24 | env python | status ok

import pandas as pd, numpy as np
p1=pd.read_csv(host.artifact_path('87fb0f11-91e9-417a-95cc-a9fcdf4f49a4'))
p2=pd.read_csv(host.artifact_path('47636919-2186-465c-9c6a-227e1de92e1f'))
cc=pd.read_csv(host.artifact_path('ebcf23e8-39b7-47dd-b6dd-1033c63f427a'))
def bygene(d):
    d=d.dropna(subset=['gene_name']); d=d.loc[d.groupby('gene_name')['baseMean'].idxmax()]
    return d.set_index('gene_name')
g1,g2,g3=bygene(p1),bygene(p2),bygene(cc)
m=g1[['baseMean','log2FoldChange','stat','padj']].join(g2[['log2FoldChange','stat','padj']],lsuffix='_PvsC1',rsuffix='_PvsC2').join(g3[['log2FoldChange','stat','padj']].rename(columns=lambda c:c+'_C1vsC2'))
stab=((m.padj_C1vsC2>=0.05)|m.padj_C1vsC2.isna())&(m.log2FoldChange_C1vsC2.abs()<0.5)
U=m[stab&m.stat_PvsC1.notna()&m.stat_PvsC2.notna()].copy()
U['rank']=(U.stat_PvsC1+U.stat_PvsC2)/2
print(len(m), stab.sum(), len(U))
print('NA Ensembl gene_name rows dropped:', p1.gene_name.isna().sum(), ' duplicates collapsed:', p1.gene_name.notna().sum()-len(g1))

# ---- cell 55 | session 8039902e | 2026-11-03 21:49:15 | env python | status ok

import time
from scipy.stats import false_discovery_control
go=pd.read_csv('C:/Users/adeli/.claude-science/orgs/53b2e10d-73b4-461d-95fc-8f9e67115543/workspaces/8039902e-c132-411c-a1ad-3a89fbd3d41e/go_bp_msigdb.tsv',sep='\t') if os.path.exists('go_bp_msigdb.tsv')==False else pd.read_csv('go_bp_msigdb.tsv',sep='\t')
r=U['rank'].sort_values(ascending=False)
genes=r.index.values; a=np.abs(r.values); N=len(r)
gidx=pd.Series(np.arange(N),index=genes)
sets={}; srcid={}
for (nm,src),gr in go.groupby(['gs_name','gs_exact_source']):
    v=np.unique(gidx.reindex(gr.gene_symbol.unique()).dropna().astype(int).values)
    if 15<=len(v)<=500: sets[nm]=v; srcid[nm]=src
print('GO BP sets tested:',len(sets), 'universe',N)
def es_mat(P):  # P: (B,n) sorted positions
    w=a[P]; cw=np.cumsum(w,1)/w.sum(1,keepdims=True)
    n=P.shape[1]; k=np.arange(n)[None,:]
    after=cw-(P-k)/(N-n); before=after-w/w.sum(1,keepdims=True)
    mx=after.max(1); mn=before.min(1)
    return np.where(mx>=-mn, mx, mn)
rng=np.random.default_rng(7); B=10000
t0=time.time()
perm=np.argsort(rng.random((B,N)),axis=1).astype(np.int16)
print('perm',round(time.time()-t0,1))
null={}
for n in sorted({len(v) for v in sets.values()}):
    P=np.sort(perm[:,:n],axis=1).astype(np.int64); null[n]=es_mat(P)
print('null done',round(time.time()-t0,1))
rows=[]
for k,v in sets.items():
    es=es_mat(v[None,:])[0]; nu=null[len(v)]
    if es>=0: p=(np.sum(nu>=es)+1)/(np.sum(nu>=0)+1); nes=es/nu[nu>=0].mean()
    else: p=(np.sum(nu<=es)+1)/(np.sum(nu<0)+1); nes=-es/nu[nu<0].mean()
    # leading edge
    pos=v; w=a[pos]; cw=np.cumsum(w)/w.sum(); kk=np.arange(len(v)); after=cw-(pos-kk)/(N-len(v))
    if es>=0: le=genes[pos[:np.argmax(after)+1]]
    else: before=after-w/w.sum(); le=genes[pos[np.argmin(before):]]
    rows.append(dict(term=k,GO=srcid[k],size=len(v),ES=es,NES=nes,pval=p,leading_edge=len(le),le_genes=','.join(le)))
res=pd.DataFrame(rows); res['FDR']=false_discovery_control(res.pval.values)
res=res.sort_values('pval')
print('time',round(time.time()-t0,1), 'FDR<0.05:',(res.FDR<0.05).sum(),'up',((res.FDR<0.05)&(res.NES>0)).sum(),'down',((res.FDR<0.05)&(res.NES<0)).sum())
res.to_csv('go_bp_gsea_control_stable.csv',index=False)
print(res.head(25)[['term','size','NES','FDR']].to_string(index=False))

# ---- cell 62 | session 8039902e | 2026-11-03 21:51:23 | env python | status ok

apply_figure_style(sizes=(8,7,6)); mpl.rcParams['svg.fonttype']='none'
def pretty(t):
    s=t[5:].replace('_',' ').lower()
    for a_,b_ in [('dna ','DNA '),('rho ','Rho ')]: s=s.replace(a_,b_)
    return s[0].upper()+s[1:]
S=S.sort_values('NES')
fig,ax=plt.subplots(figsize=(3.9,3.9))
y=np.arange(len(S))
col=np.where(S.NES>0,'#B2182B','#2166AC')
ax.barh(y,S.NES,color=col,height=0.7)
ax.set_yticks(y); ax.set_yticklabels([f"{pretty(t)} ({n})" for t,n in zip(S.term,S['size'])])
for yy,(nes,q) in enumerate(zip(S.NES,S.FDR)):
    lab='<0.01' if q<0.01 else f"{q:.2f}"
    ax.text(nes+(0.06 if nes>0 else -0.06),yy,lab,va='center',ha='left' if nes>0 else 'right',fontsize=6,color='0.3')
ax.axvline(0,c='k',lw=0.7); ax.set_xlim(-2.7,2.5); ax.set_ylim(-0.7,len(S)-0.3)
ax.set_xlabel('NES, patient vs both controls\n(control-stable genes only)')
ax.set_title('GO biological processes changed\nwhen controls must agree',loc='left')
ax.text(0.98,0.02,'up in patient',transform=ax.transAxes,ha='right',va='bottom',fontsize=6,color='#B2182B')
ax.text(0.02,0.98,'down in patient',transform=ax.transAxes,ha='left',va='top',fontsize=6,color='#2166AC')
fig.savefig('fig1_GO_BP_control_stable.svg',bbox_inches='tight'); fig.savefig('fig1_GO_BP_control_stable.png',dpi=300,bbox_inches='tight')
r_=fig.canvas.get_renderer()
T=[(t,t.get_window_extent(r_)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
print([(a.get_text()[:25],b.get_text()[:25]) for i,(a,ba) in enumerate(T) for b,bb in T[i+1:] if ba.overlaps(bb)])
host.view_image('fig1_GO_BP_control_stable.png')

# ---- cell 64 | session 8039902e | 2026-11-03 21:52:00 | env python | status ok

crit=pd.DataFrame({'item':['Gene sets','Universe','Ranking','Test','Set size','Figure selection','Note on FDR'],
 'definition':['MSigDB 2026.1.Hs, C5 GO Biological Process (7,538 sets; msigdbr 26.1.1)',
  '10,180 control-stable genes: genes with a gene symbol (19,987), Ctrl1 vs Ctrl2 padj >= 0.05 (or NA) and |log2FC| < 0.5, Wald statistic available in both patient comparisons',
  'mean of the DESeq2 Wald statistics of Patient vs Ctrl1 and Patient vs Ctrl2',
  'preranked GSEA, weighted (p = 1) enrichment score, 10,000 random gene sets of matched size, BH correction across all tested GO terms',
  '15–500 genes within the universe (2,551 GO terms tested)',
  'FDR < 0.05, size >= 50, ranked by FDR then |NES|, redundancy removed (Jaccard gene overlap < 0.25); 7 up and 7 down',
  'with 10,000 permutations the smallest attainable FDR here is 0.0067; reported as < 0.01']})
out=res.copy(); out['term']=out.term.map(pretty)
with pd.ExcelWriter('GO_BP_GSEA_control_stable.xlsx') as w:
    crit.to_excel(w,sheet_name='criteria',index=False)
    out[out.FDR<0.05].sort_values(['NES']).to_excel(w,sheet_name='FDR<0.05',index=False)
    out.to_excel(w,sheet_name='all_terms',index=False)
    S.assign(term=S.term.map(pretty)).to_excel(w,sheet_name='figure_terms',index=False)
print(len(out),(out.FDR<0.05).sum())

# ============================================================================
# KERNEL 9aa9aa49 (session 8039902e, conda env 'python') -- the cells below ran in one Python process
# ============================================================================

# ---- cell 112 | session 8039902e | 2026-11-04 14:28:13 | env python | status ok

import docx, re
d=docx.Document(host.artifact_path('741c158b-956a-4d2b-876f-f8560a5071c9'))
P=[p.text for p in d.paragraphs]
print(len(P))
for i,p in enumerate(P):
    if re.search(r'\b(427|433|455|468)\b',p): print('NUM',i,p[:600],'\n')
for i,p in enumerate(P):
    if re.search(r'Control 1|Control 2|control lines|both controls|Ctrl',p) and re.search(r'cell cycle|replication|prolif|mitot',p,re.I):
        print('CC',i,p[:900],'\n')

# ---- cell 114 | session 8039902e | 2026-11-04 14:28:37 | env python | status ok

import zipfile, os
z=zipfile.ZipFile(host.artifact_path('741c158b-956a-4d2b-876f-f8560a5071c9'))
media=[n for n in z.namelist() if n.startswith('word/media')]
print(media)
xml=z.read('word/document.xml').decode('utf8')
print('lnNumType' in xml, re.findall(r'<w:lnNumType[^>]*>',xml))
# paragraphs containing drawings
from docx.oxml.ns import qn
for i,p in enumerate(d.paragraphs):
    blips=p._p.findall('.//'+qn('a:blip'))
    if blips:
        rids=[b.get(qn('r:embed')) for b in blips]
        print(i,[d.part.related_parts[r].partname for r in rids], P[i-1][:60] if i else '', '|', P[i+1][:80] if i+1<len(P) else '')
os.makedirs('ms_media',exist_ok=True)
for n in media: open('ms_media/'+os.path.basename(n),'wb').write(z.read(n))

# ---- cell 115 | session 8039902e | 2026-11-04 14:28:58 | env python | status error
# NOTE: this cell stopped with an error; only the lines before the failing statement ran (they define names used later).

arts=host.artifacts()
import pandas as pd
rows=[]
for a in arts:
    rows.append((a.get('filename') if isinstance(a,dict) else getattr(a,'filename',None), a))
print(type(arts), len(arts))
print(arts[0] if len(arts) else None)

# ---- cell 116 | session 8039902e | 2026-11-04 14:29:07 | env python | status ok

print(arts.keys())
items=arts.get('artifacts') or arts.get('items')
print(len(items)); print(items[0])

# ---- cell 118 | session 8039902e | 2026-11-04 14:29:30 | env python | status ok

vid={a['filename']:a['latest_version_id'] for a in items}
c1=pd.read_csv(host.artifact_path(vid['deseq2_Patient_vs_Controle1.csv']))
c2=pd.read_csv(host.artifact_path(vid['deseq2_Patient_vs_Controle2.csv']))
cc=pd.read_csv(host.artifact_path(vid['deseq2_Controle1_vs_Controle2.csv']))
print(c1.columns.tolist()); print(c1.head(2))
dev=pd.ExcelFile(host.artifact_path(vid['development_results.xlsx'])); print(dev.sheet_names)
for s in dev.sheet_names: 
    x=dev.parse(s); print(s, x.shape, x.columns.tolist()[:12])
go=pd.ExcelFile(host.artifact_path(vid['GO_BP_GSEA_control_stable.xlsx'])); print(go.sheet_names)
for s in go.sheet_names:
    x=go.parse(s); print(s,x.shape,x.columns.tolist())

# ---- cell 119 | session 8039902e | 2026-11-04 14:29:44 | env python | status error
# NOTE: this cell stopped with an error; only the lines before the failing statement ran (they define names used later).

g3=dev.parse('GSEA_modules_3_contrasts'); gd=dev.parse('gene_set_definitions'); ms=dev.parse('module_scores_per_sample')
print(g3[g3.module.str.contains('rolif|cycle|MCPH|icroceph',case=False)].to_string())
print(gd[gd.module.str.contains('rolif|cycle',case=False)].to_string())
print(ms.iloc[:,0].tolist())
allt=go.parse('all_terms')
sel=allt[allt.term.str.lower().isin(['dna replication','mitotic cell cycle'])]
print(sel[['term','GO','size','NES','FDR','le_genes']].to_string())
print(sel.leading_edge.str[:200].tolist())

# ---- cell 120 | session 8039902e | 2026-11-04 14:31:50 | env python | status ok

import numpy as np
le=allt.set_index('term').loc['DNA replication','le_genes'].split(',')
print(len(le))
def tab(df): return df.dropna(subset=['gene_name']).sort_values('baseMean',ascending=False).drop_duplicates('gene_name').set_index('gene_name')
T1,T2,TC=tab(c1),tab(c2),tab(cc)
L=pd.DataFrame({'PvsC1':T1.log2FoldChange.reindex(le),'PvsC2':T2.log2FoldChange.reindex(le),'C1vsC2':TC.log2FoldChange.reindex(le)})
print(L.median().round(3).to_dict(), L.isna().sum().to_dict(), (L.C1vsC2<0).mean())
for g in ['MKI67','TOP2A','CDK1','CCNB1']:
    print(g, round(T1.log2FoldChange[g],2), T1.padj[g], round(T2.log2FoldChange[g],2), T2.padj[g], round(TC.log2FoldChange[g],2), TC.padj[g])
raw=pd.read_excel(host.artifact_path('8b077e07-172e-438b-b42f-a36d6a84f77c'))
print(raw.columns.tolist()[:25], raw.shape)

# ---- cell 121 | session 8039902e | 2026-11-04 14:32:04 | env python | status ok

cul=['2025-328','2025-331','2025-332','2025-338','2025-341','2025-342','2025-335','2025-336','2025-337']
R=pd.DataFrame({c:raw[c+'a']+raw[c+'b'] for c in cul}); R.index=raw['Id']
lg=np.log(R.replace(0,np.nan)); ok=lg.notna().all(1)
gm=lg[ok].mean(1); sf=np.exp((lg[ok].sub(gm,axis=0)).median())
N=R/sf; N['gene']=raw['Gene name'].values
print(sf.round(3).to_dict())
genes=['MKI67','TOP2A','CDK1','CCNB1']
sub=N[N.gene.isin(genes)].set_index('gene')[cul]
print(np.log2(sub+1).round(2))
grp={'Ctrl1':cul[:3],'Ctrl2':cul[3:6],'Patient':cul[6:]}

# ---- cell 122 | session 8039902e | 2026-11-04 14:32:43 | env python | status ok

import matplotlib as mpl, matplotlib.pyplot as plt
apply_figure_style(sizes=(8,7,6))
mpl.rcParams['svg.fonttype']='none'
col={'Ctrl1':'#56B4E9','Ctrl2':'#0072B2','Patient':'#D55E00'}
fig=plt.figure(figsize=(7.2,3.0))
gs=fig.add_gridspec(1,3,width_ratios=[1.5,1.0,1.1],wspace=0.55,left=0.07,right=0.99,bottom=0.2,top=0.8)
# a
ax=fig.add_subplot(gs[0]); rng=np.random.default_rng(1)
lvals=np.log2(sub+1)
for gi,g in enumerate(genes):
    for k,(gname,cs) in enumerate(grp.items()):
        x0=gi+(k-1)*0.25; v=lvals.loc[g,cs].values
        ax.scatter(x0+rng.uniform(-0.05,0.05,3),v,s=16,color=col[gname],edgecolor='k',lw=0.4,zorder=3,label=gname if gi==0 else None)
        ax.hlines(np.median(v),x0-0.09,x0+0.09,color='k',lw=0.9,zorder=4)
ax.set_xticks(range(4)); ax.set_xticklabels(genes,style='italic')
ax.set_ylabel('log$_2$ normalized counts'); ax.set_ylim(7.6,12.6); ax.set_xlim(-0.5,3.5)
ax.legend(frameon=False,loc='lower left',ncol=3,bbox_to_anchor=(0,-0.02),handletextpad=0.1,columnspacing=0.6)
ax.set_title('Proliferation markers are lower in patient cells\nbut also differ between the control lines',loc='left')
panel_letter(ax,'a')
# b
ax=fig.add_subplot(gs[1])
rowsb=[('Patient vs Controle1','Patient vs Ctrl1'),('Patient vs Controle2','Patient vs Ctrl2'),('Controle1 vs Controle2','Ctrl1 vs Ctrl2')]
m=g3[g3.module=='Proliferation / cell cycle'].set_index('contrast')
bc=['#555555','#555555',col['Ctrl2']]
for i,(k,lab) in enumerate(rowsb):
    ax.barh(i,m.loc[k,'NES'],color=bc[i],height=0.6)
    f=m.loc[k,'FDR']; ax.text(m.loc[k,'NES']-0.06,i,f'FDR {f:.3f}',ha='right',va='center',fontsize=6)
ax.set_yticks(range(3)); ax.set_yticklabels([l for _,l in rowsb]); ax.invert_yaxis()
ax.axvline(0,color='k',lw=0.8); ax.set_xlim(-3.4,0.3); ax.set_xlabel('NES, curated cell-cycle module\n(18 genes)')
ax.set_title('Cell-cycle module: control lines differ\nas much as patient vs controls',loc='left')
panel_letter(ax,'b')
# c
ax=fig.add_subplot(gs[2])
cols3=['PvsC1','PvsC2','C1vsC2']; labs3=['Patient\nvs Ctrl1','Patient\nvs Ctrl2','Ctrl1\nvs Ctrl2']
for i,cname in enumerate(cols3):
    v=L[cname].values
    ax.boxplot(v,positions=[i],widths=0.5,showfliers=False,medianprops=dict(color='k',lw=1.2),boxprops=dict(lw=0.7),whiskerprops=dict(lw=0.7),capprops=dict(lw=0.7))
    ax.scatter(i+rng.uniform(-0.17,0.17,len(v)),v,s=5,color=bc[i],alpha=0.6,lw=0,zorder=3)
    ax.text(i,1.05,f'{np.median(v):.2f}',ha='center',va='bottom',fontsize=6)
ax.text(-0.45,1.05,'median',ha='right',va='bottom',fontsize=6)
ax.axhline(0,color='k',lw=0.6,ls=':')
ax.set_xticks(range(3)); ax.set_xticklabels(labs3); ax.set_ylim(-1.6,1.35); ax.set_xlim(-0.55,2.55)
ax.set_ylabel('log$_2$ fold change')
ax.set_title('DNA replication leading edge (81 genes):\nalso lower in Ctrl1 than Ctrl2',loc='left')
panel_letter(ax,'c')
print(L.min().min(), L.max().max())
fig.savefig('SuppFig_proliferation_controls.svg'); fig.savefig('SuppFig_proliferation_controls.png',dpi=300)
r=fig.canvas.get_renderer()
texts=[(t,t.get_window_extent(r)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
ov=[(a.get_text(),b.get_text()) for i,(a,ba) in enumerate(texts) for b,bb in texts[i+1:] if ba.overlaps(bb)]
print(ov)

# ---- cell 126 | session 8039902e | 2026-11-04 14:33:51 | env python | status ok

for i in (60,66):
    for j,rn in enumerate(d.paragraphs[i].runs): print(i,j,len(rn.text),repr(rn.text[:120]),'...',repr(rn.text[-60:]))

# ---- cell 127 | session 8039902e | 2026-11-04 14:34:17 | env python | status ok

import copy
from docx.enum.text import WD_COLOR_INDEX
d=docx.Document(host.artifact_path('741c158b-956a-4d2b-876f-f8560a5071c9'))
def insert_after(par, anchor, newtext):
    for rn in par.runs:
        k=rn.text.find(anchor)
        if k>=0:
            cut=k+len(anchor); before,after=rn.text[:cut],rn.text[cut:]
            rn.text=before
            new=copy.deepcopy(rn._r); rn._r.addnext(new)
            nr=docx.text.run.Run(new,par); nr.text=newtext; nr.font.highlight_color=WD_COLOR_INDEX.YELLOW
            if after:
                tail=copy.deepcopy(rn._r); new.addnext(tail)
                tr=docx.text.run.Run(tail,par); tr.text=after
            return True
    raise ValueError(anchor)
p60=d.paragraphs[60]
insert_after(p60,'than in control line 1; Fig. 1c','; Additional file 2: Supplementary Figure 1d')
insert_after(p60,'FDR 0.002 for control line 1 versus control line 2','; Additional file 2: Supplementary Figure 1e')
insert_after(p60,'(median log2 fold change −0.10','; Additional file 2: Supplementary Figure 1f')
p66=d.paragraphs[66]
leg=(' (d–f) Example of the control-agreement criterion for proliferation genes. (d) Per-culture expression (log2 normalized counts; bars, median) '
 'of the proliferation markers MKI67, TOP2A, CDK1 and CCNB1, which are lower in patient cells than in both control lines but also higher in control line 2 '
 'than in control line 1. (e) Preranked GSEA of the curated proliferation/cell-cycle module (18 genes; Additional file 9: Table S2) in each DESeq2 comparison '
 '(bars, NES; FDR indicated): the two control lines differ as strongly as patient and control cells, and only one of the 18 genes is control-stable, so the module '
 'could not be tested among control-stable genes. (f) Log2 fold change of the 81 leading-edge genes of the GO term DNA replication (control-stable GSEA, Fig. 1a) '
 'in the three comparisons (boxes, median and interquartile range; whiskers, 1.5 × interquartile range; dots, genes; numbers, medians); 69% of these genes are also '
 'lower in control line 1 than in control line 2. n = 3 independent cultures per line.')
last=p66.runs[-1]; new=copy.deepcopy(last._r); last._r.addnext(new)
nr=docx.text.run.Run(new,p66); nr.text=leg; nr.font.highlight_color=WD_COLOR_INDEX.YELLOW
print(d.paragraphs[60].text[1400:2400]); print(d.paragraphs[66].text[-300:])
d.save('Truchon-Noel-Dufour-et-al_261104_SuppFig1def.docx')

# ---- cell 131 | session 8039902e | 2026-11-04 14:41:42 | env python | status ok

d0=docx.Document(host.artifact_path('741c158b-956a-4d2b-876f-f8560a5071c9'))
P=[p.text for p in d0.paragraphs]
with open('outline.txt','w',encoding='utf8') as f:
    for i,t in enumerate(P):
        if t.strip(): f.write(f'{i}\t{len(t)}\t{t[:160]}\n')
print(len(P))

# ---- cell 133 | session 8039902e | 2026-11-04 14:42:22 | env python | status ok

symbols=set(T1.index)|set(TC.index)
sec_ranges=[(23,24),(48,52),(57,62),(64,67),(70,72),(74,76),(79,80),(82,84),(87,88),(96,99),(102,105),(116,134),(137,139),(143,145),(147,160)]
def para_secs():
    for a,b in [(23,25),(48,52),(57,62),(64,67),(70,72),(74,76),(79,80),(82,83),(84,85),(87,88),(96,98),(99,100),(102,105),(116,134),(137,139),(144,145),(149,150),(152,158)]:
        for i in range(a,b): yield i
tok=re.compile(r'\b[A-Z][A-Z0-9]{1,}(?:-[A-Z0-9]+)?\b')
mention={}
for i in sorted(set(para_secs())):
    for t in tok.findall(P[i]):
        if t in symbols: mention.setdefault(t,set()).add(i)
print(len(mention))
print(sorted(mention))

# ---- cell 134 | session 8039902e | 2026-11-04 14:42:41 | env python | status ok

for k in ['C5','CP','NES','GFAP','GAPDH','HPRT1','TRAPPC9']: mention.pop(k,None)
cil=pd.read_csv(host.artifact_path(vid['primary_cilia_heatmap_genes.csv'])); print(cil.columns.tolist()[:6], cil.shape)
secg=pd.read_csv(host.artifact_path(vid['secretion_modes_genes.csv'])); print(secg.columns.tolist(), secg.shape)
fig_sets={
 'Fig1c':'BRINP1 JAG1 BMP4 ADGRG1 SEMA3A CIT MKI67 TOP2A'.split(),
 'SuppFig1c':'RAB27B TFEB RETREG1 RAB3IP RAB11FIP1 OSBPL8 RAB6B NPC2 HEXA ATP6V1A SEC23A ATL1 KDELR3 CAV2 CAV1'.split(),
 'SuppFig1d':'MKI67 TOP2A CDK1 CCNB1'.split(),
 'Fig8b':'TFEB HEXA ATP6V1A LAMP1 CTSD RETREG1 SQSTM1 CCPG1 CAV1 SEC23A KDELR3 PRKD1 RAB6B LPIN1 NPC2 PLIN2 PLIN4 HMGCS1 HMGCR EBP SCD'.split(),
 'SuppFig7b':'SEC23A SEC24D SEC24A ERGIC1 PREB KDELR3 COG6 COG5 COG4 COG7 PRKD1 RAB8A RAB6B RALA EXPH5 RPH3AL RAB3IP RIMS2 RAB27B CADPS SNAP25 CADPS2 DOC2A STXBP2 SYT7 SYT1 PTPRN CPE SCG5 LAMP2 MAP1LC3B TRIM16 CD9 CD63 MYO1C MCOLN1 ASAH1 HEXB PPT1 LAMP1 TFEB IL18 HMGB1 ANXA2 LGALS3 CASP1 FGF1'.split(),
 'SuppFig6b':'INPP5B MFHAS1 RAB3GAP2 RAB3GAP1 ZW10 TMCO4 RINT1 NBAS C2CD2L CAMSAP1 BICD2 ERGIC3 STX18 SCFD2 C2CD2 TRIM13 TMEM109 BNIP1 REEP4 SCARA3 SPART TMEM245 PBXIP1 SEC22A SSR3 OSBPL2 JPH1'.split(),
}
gcol=[c for c in cil.columns if 'gene' in c.lower()][0]; fig_sets['SuppFig3cilia']=cil[gcol].astype(str).str.replace('*','',regex=False).tolist()
shown={}
for f,gs_ in fig_sets.items():
    for g in gs_: shown.setdefault(g,[]).append(f)
missing={g:sorted(v) for g,v in mention.items() if g not in shown}
print(len(missing))
for g,v in sorted(missing.items(), key=lambda x:min(x[1])): print(g, v)

# ---- cell 142 | session 8039902e | 2026-11-04 14:45:38 | env python | status ok

for i,t in enumerate(P):
    for m in re.finditer(r'Fig(?:ure)?s?\.?\s?(1|2e|3)[a-z–,\s]*',t):
        print(i, repr(t[max(0,m.start()-60):m.end()+5]))
print(P[74][:1600])

# ---- cell 143 | session 8039902e | 2026-11-04 14:45:53 | env python | status ok

from PIL import Image
for n in ['image3.png','image4.png','image5.png','image7.png','image8.png','image9.png']:
    im=Image.open('ms_media/'+n); print(n, im.size)
ims=[Image.open('ms_media/'+n).convert('RGB') for n in ['image3.png','image4.png']]
h=600; row=[im.resize((int(im.width*h/im.height),h)) for im in ims]
canvas=Image.new('RGB',(sum(r.width for r in row)+20,h),'white'); x=0
for r in row: canvas.paste(r,(x,0)); x+=r.width+20
canvas.save('_fig3_check.png')

# ---- cell 145 | session 8039902e | 2026-11-04 14:46:18 | env python | status ok

tr=pd.ExcelFile(host.artifact_path(vid['trafficking_results.xlsx'])).parse('GSEA_control_stable')
me=pd.ExcelFile(host.artifact_path(vid['metabolic_control_stable_results.xlsx'])).parse('module_GSEA_control_stable')
pd.set_option('display.width',200)
print(tr.to_string()); print(me.to_string())

# ---- cell 146 | session 8039902e | 2026-11-04 14:46:39 | env python | status ok

def stat(g):
    r1,r2,rc=T1.loc[g],T2.loc[g],TC.loc[g]
    both=(r1.padj<0.05)&(r2.padj<0.05)&(np.sign(r1.log2FoldChange)==np.sign(r2.log2FoldChange))
    csim=((pd.isna(rc.padj))|(rc.padj>=0.05))&(abs(rc.log2FoldChange)<0.5)
    s='agree' if both and csim else ('differ' if both else 'ns')
    return dict(gene=g,l1=round(r1.log2FoldChange,2),p1=r1.padj,l2=round(r2.log2FoldChange,2),p2=r2.padj,lc=round(rc.log2FoldChange,2),pc=rc.padj,base=round(r1.baseMean),status=s)
G8=['TFEB','HEXA','ATP6V1A','LAMP1','CTSD','MCOLN1','SQSTM1','RETREG1','CCPG1','ATG3','CAV1','CAV2','CAVIN1','RAB11FIP1','RAB4B','SNX2','SNX3','SEC23A','KDELR3','PRKD1','RAB6B','LPIN1','NPC2','PLIN2','PLIN4','GPAT2','AGPAT4','ST6GALNAC5','AKR1C3','INSIG2','HMGCS1','HMGCR','INSIG1','DHCR24','EBP','TM7SF2','HSD17B7','FASN','SCD','ACSS2']
S8=pd.DataFrame([stat(g) for g in G8]); print(S8.to_string())
# WARBM genes & CDH2
print(pd.DataFrame([stat(g) for g in ['RAB3GAP1','RAB3GAP2','RAB18','TBC1D20','CDH2']]).to_string())

# ---- cell 147 | session 8039902e | 2026-11-04 14:46:58 | env python | status ok

import pymupdf
doc=pymupdf.open(p); pg=doc[0]
for b in pg.get_text('dict')['blocks']:
    for l in b.get('lines',[]):
        for s in l['spans']:
            if s['text'].strip() in ('A','B','C') or any(k in s['text'] for k in ['Exons','Control line 1','Patient line','Genomic','50% Ctrl','RAB3GAP1','Allele','Total']):
                print(repr(s['text']), [round(v) for v in s['bbox']], round(s['size'],1), s['font'])
print(len(pg.get_drawings()))

# ---- cell 150 | session 8039902e | 2026-11-04 14:48:00 | env python | status ok

ft=go.parse('figure_terms'); print(ft[['term','size','NES','FDR']].to_string())
dm=dev.parse('GSEA_control_stable'); print(dm.to_string())

# ---- cell 151 | session 8039902e | 2026-11-04 14:48:27 | env python | status ok

doc2=pymupdf.open(p); pg2=doc2[0]
for r in [(20,63,29,82),(289,63,298,82),(20,400,29,418)]:
    pg2.add_redact_annot(pymupdf.Rect(*r),fill=(1,1,1))
pg2.apply_redactions(images=pymupdf.PDF_REDACT_IMAGE_NONE, graphics=pymupdf.PDF_REDACT_LINE_ART_NONE)
cropA=pymupdf.Rect(30,62,236,398); cropB=pymupdf.Rect(238,62,582,718)
for nm,cr in [('A',cropA),('B',cropB)]:
    pix=pg2.get_pixmap(dpi=600,clip=cr); pix.save(f'team_{nm}.png'); print(nm,pix.width,pix.height)
# vector SVG of team page (A and B only, letters removed) for Illustrator
svg=pg2.get_svg_image(); open('team_RAB3GAP1_panels_AB_vector.svg','w',encoding='utf8').write(svg)
doc2.save('team_RAB3GAP1_noletters.pdf')

# ---- cell 152 | session 8039902e | 2026-11-04 14:48:48 | env python | status ok

cropA=pymupdf.Rect(10,62,240,398); cropB=pymupdf.Rect(256,62,582,718)
for nm,cr in [('A',cropA),('B',cropB)]:
    pix=pg2.get_pixmap(dpi=600,clip=cr); pix.save(f'team_{nm}.png')
imB=Image.open('team_B.png').convert('RGB'); W,H=imB.size; sc=600/72
from PIL import ImageDraw
dr_=ImageDraw.Draw(imB); dr_.rectangle([0,int((680-62)*sc),int((345-256)*sc),H],fill='white'); imB.save('team_B.png')
imA=Image.open('team_A.png').convert('RGB'); print(imA.size, imB.size)
imA.resize((imA.width//4,imA.height//4)).save('_a_small.png'); imB.resize((imB.width//6,imB.height//6)).save('_b_small.png')

# ---- cell 153 | session 8039902e | 2026-11-04 14:50:37 | env python | status ok

pix=pg2.get_pixmap(dpi=600,clip=pymupdf.Rect(10,62,240,405)); pix.save('team_A.png')
imA=np.asarray(Image.open('team_A.png').convert('RGB')); imB=np.asarray(Image.open('team_B.png').convert('RGB'))
apply_figure_style(sizes=(8,7,6)); mpl.rcParams['svg.fonttype']='none'
Nl=np.log2(N.set_index('gene',append=True).groupby(level=1).sum()[cul]+1) if False else None
# per-gene log2 normalized counts (choose highest-expressed Ensembl id per symbol)
Ng=N.copy(); Ng['mean']=Ng[cul].mean(1); Ng=Ng.sort_values('mean',ascending=False).drop_duplicates('gene').set_index('gene')[cul]
LN=np.log2(Ng+1)
def strip(ax,genes_,shade_from=None,ylim=None,title=None,legend=True):
    rng=np.random.default_rng(3)
    for gi,g in enumerate(genes_):
        for k,(gname,cs) in enumerate(grp.items()):
            x0=gi+(k-1)*0.25; v=LN.loc[g,cs].values
            ax.scatter(x0+rng.uniform(-0.05,0.05,3),v,s=14,color=col[gname],edgecolor='k',lw=0.4,zorder=3,label=gname if gi==0 else None)
            ax.hlines(np.median(v),x0-0.09,x0+0.09,color='k',lw=0.9,zorder=4)
    if shade_from is not None:
        ax.axvspan(shade_from-0.5,len(genes_)-0.5,color='#ebebeb',zorder=0,lw=0)
    ax.set_xticks(range(len(genes_))); ax.set_xticklabels(genes_,style='italic',rotation=40,ha='right')
    ax.set_xlim(-0.5,len(genes_)-0.5); ax.set_ylabel('log₂ normalized counts')
    if ylim: ax.set_ylim(*ylim)
    if title: ax.set_title(title,loc='left')
fig=plt.figure(figsize=(7.4,10.2))
outer=fig.add_gridspec(3,1,height_ratios=[5.0,2.75,2.45],hspace=0.38,left=0.07,right=0.985,top=0.975,bottom=0.05)
g1=outer[0].subgridspec(2,2,width_ratios=[1.0,1.05],height_ratios=[1.0,0.62],wspace=0.12,hspace=0.32)
axA=fig.add_subplot(g1[0,0]); axA.imshow(imA,interpolation='lanczos'); axA.axis('off'); panel_letter(axA,'a')
axB=fig.add_subplot(g1[:,1]); axB.imshow(imB,interpolation='lanczos'); axB.axis('off'); panel_letter(axB,'b')
axC=fig.add_subplot(g1[1,0])
strip(axC,['RAB3GAP1','RAB3GAP2','RAB18','TBC1D20'],ylim=(10.4,12.4),title='WARBM genes: RAB3GAP1 and RAB3GAP2 mRNA\nunchanged, RAB18 and TBC1D20 slightly increased')
axC.set_xticklabels(['RAB3GAP1','RAB3GAP2','RAB18','TBC1D20'],rotation=0,ha='center',style='italic')
axC.legend(frameon=False,loc='lower right',ncol=3,handletextpad=0.1,columnspacing=0.6,bbox_to_anchor=(1.0,-0.02))
panel_letter(axC,'c')
# d GO
g2=outer[1].subgridspec(1,2,width_ratios=[1.0,1.0],wspace=0.95)
axD=fig.add_subplot(g2[0]); f_=ft.sort_values('NES',ascending=False).reset_index(drop=True)
for i,r in f_.iterrows():
    c='#b2182b' if r.NES>0 else '#2166ac'; axD.barh(i,r.NES,color=c,height=0.72)
    lab='<0.01' if r.FDR<0.01 else f'{r.FDR:.2f}'
    axD.text(r.NES+(0.05 if r.NES>0 else -0.05),i,lab,va='center',ha='left' if r.NES>0 else 'right',fontsize=6)
axD.set_yticks(range(len(f_))); axD.set_yticklabels([f'{t} ({s})' for t,s in zip(f_.term,f_['size'])]); axD.invert_yaxis()
axD.axvline(0,color='k',lw=0.8); axD.set_xlim(-2.7,2.6); axD.set_xlabel('NES, patient vs both controls\n(control-stable genes)')
axD.set_title('GO biological processes changed\nwhen the control lines must agree',loc='left'); panel_letter(axD,'d')
# e modules
axE=fig.add_subplot(g2[1]); m_=dm[~dm.module.str.contains('HOX')].sort_values('NES',ascending=False).reset_index(drop=True)
for i,r in m_.iterrows():
    axE.barh(i,r.NES,color='#333333' if r.FDR<0.25 else '#bdbdbd',height=0.72)
    axE.text(r.NES+(0.05 if r.NES>0 else -0.05),i,f'{r.FDR:.2f}',va='center',ha='left' if r.NES>0 else 'right',fontsize=6)
axE.set_yticks(range(len(m_))); axE.set_yticklabels([f'{t} ({s})' for t,s in zip(m_.module,m_.n_control_stable_genes)]); axE.invert_yaxis()
axE.axvline(0,color='k',lw=0.8); axE.set_xlim(-2.4,2.2); axE.set_xlabel('NES, patient vs both controls\n(control-stable genes)')
axE.set_title('No development module reaches\nFDR < 0.05 when controls must agree',loc='left'); panel_letter(axE,'e')
# f strip + g,h placeholder
g3=outer[2].subgridspec(1,2,width_ratios=[1.25,0.75],wspace=0.25)
axF=fig.add_subplot(g3[0])
fg=['BRINP1','JAG1','BMP4','ADGRG1','SEMA3A','CIT','MKI67','TOP2A','CDH2']
strip(axF,fg,shade_from=6,ylim=(4.8,13.6),title='Genes changed in patient cells where the two control lines agree')
axF.text(2.5,13.3,'controls agree',ha='center',va='top',fontsize=7); axF.text(7,13.3,'controls differ\n(not interpreted)',ha='center',va='top',fontsize=7)
axF.legend(frameon=False,loc='lower right',ncol=1,handletextpad=0.1,bbox_to_anchor=(1.0,0.0))
panel_letter(axF,'f')
axG=fig.add_subplot(g3[1]); axG.axis('off')
axG.text(0.5,0.5,'g  BRINP1 RT-qPCR, fetal brain\nh  BRINP1 western blot, fetal brain\n[panels to insert]',ha='center',va='center',fontsize=8,color='#666666',transform=axG.transAxes)
fig.savefig('Figure1_fibroblast_RAB3GAP1_composite.svg'); fig.savefig('Figure1_fibroblast_RAB3GAP1_composite.png',dpi=300)
r_=fig.canvas.get_renderer()
texts=[(t,t.get_window_extent(r_)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
print([(a.get_text()[:30],b.get_text()[:30]) for i,(a,ba) in enumerate(texts) for b,bb in texts[i+1:] if ba.overlaps(bb)][:20])

# ---- cell 156 | session 8039902e | 2026-11-04 14:53:34 | env python | status ok

s1=Image.open(host.artifact_path('db26bf4b-00a2-4619-84f9-d680182b268b')).convert('RGB'); print(s1.size)
host.view_image(host.artifact_path('db26bf4b-00a2-4619-84f9-d680182b268b'))

# ---- cell 157 | session 8039902e | 2026-11-04 14:55:26 | env python | status ok

def add_ax(fig,x,y,w,h):  # inches from bottom-left
    W,H=fig.get_size_inches(); return fig.add_axes([x/W,y/H,w/W,h/H])
def img_ax(fig,im,x,y,h):
    ar=im.shape[1]/im.shape[0]; ax=add_ax(fig,x,y,h*ar,h); ax.imshow(im,interpolation='lanczos'); ax.axis('off'); return ax,h*ar
def letter(fig,ch,x,y):
    W,H=fig.get_size_inches(); fig.text(x/W,y/H,ch,fontsize=10,fontweight='bold',va='top',ha='left')
def go_panel(ax):
    f_=ft.sort_values('NES',ascending=False).reset_index(drop=True)
    for i,r in f_.iterrows():
        axc='#b2182b' if r.NES>0 else '#2166ac'; ax.barh(i,r.NES,color=axc,height=0.72)
        lab='<0.01' if r.FDR<0.01 else f'{r.FDR:.2f}'
        ax.text(r.NES+(0.05 if r.NES>0 else -0.05),i,lab,va='center',ha='left' if r.NES>0 else 'right',fontsize=6)
    ax.set_yticks(range(len(f_))); ax.set_yticklabels([f'{t} ({s})' for t,s in zip(f_.term,f_['size'])]); ax.invert_yaxis()
    ax.axvline(0,color='k',lw=0.8); ax.set_xlim(-2.8,2.6); ax.set_xlabel('NES, patient vs both controls\n(control-stable genes)')
    ax.set_title('GO biological processes changed\nwhen the control lines must agree',loc='left')
def mod_panel(ax):
    m_=dm[~dm.module.str.contains('HOX')].sort_values('NES',ascending=False).reset_index(drop=True)
    for i,r in m_.iterrows():
        ax.barh(i,r.NES,color='#333333' if r.FDR<0.25 else '#bdbdbd',height=0.72)
        ax.text(r.NES+(0.05 if r.NES>0 else -0.05),i,f'{r.FDR:.2f}',va='center',ha='left' if r.NES>0 else 'right',fontsize=6)
    ax.set_yticks(range(len(m_))); ax.set_yticklabels([f'{t} ({s})' for t,s in zip(m_.module,m_.n_control_stable_genes)]); ax.invert_yaxis()
    ax.axvline(0,color='k',lw=0.8); ax.set_xlim(-2.4,2.2); ax.set_xlabel('NES, patient vs both controls\n(control-stable genes)')
    ax.set_title('No development module reaches\nFDR < 0.05 when controls must agree',loc='left')
fig=plt.figure(figsize=(7.4,10.0))
# top row y 5.75..9.95
axA,wA=img_ax(fig,imA,0.15,5.75,4.05); letter(fig,'a',0.05,9.95)
axB,wB=img_ax(fig,imB,0.15+wA+0.15,5.75,4.05); letter(fig,'b',0.15+wA+0.1,9.95)
xc=0.15+wA+0.15+wB+0.75
axC=add_ax(fig,xc,6.35,7.3-xc,2.9)
strip(axC,['RAB3GAP1','RAB18','TBC1D20'],ylim=(10.9,12.75),title='Total RAB3GAP1 mRNA is\nmaintained; RAB18 and\nTBC1D20 slightly increased')
axC.set_xticklabels(['RAB3GAP1','RAB18','TBC1D20'],rotation=0,ha='center',style='italic')
axC.text(0,12.62,'n.s.',ha='center',va='top',fontsize=6,color='#555555')
axC.legend(frameon=False,loc='lower right',handletextpad=0.1,bbox_to_anchor=(1.02,0.0))
letter(fig,'c',xc-0.6,9.95)
axD=add_ax(fig,2.05,3.05,1.75,2.15); go_panel(axD); letter(fig,'d',0.05,5.55)
axE=add_ax(fig,5.6,3.05,1.7,2.15); mod_panel(axE); letter(fig,'e',3.95,5.55)
axF=add_ax(fig,0.6,0.55,3.6,1.75)
strip(axF,['BRINP1','JAG1','BMP4','ADGRG1','SEMA3A','CIT'],ylim=(4.8,13.2),title='Genes changed in patient cells where the two control lines agree')
axF.legend(frameon=False,loc='lower right',handletextpad=0.1,bbox_to_anchor=(1.0,0.0))
letter(fig,'f',0.05,2.75)
axG=add_ax(fig,4.6,0.55,2.7,1.9); axG.axis('off')
axG.text(0.5,0.5,'g  BRINP1 RT-qPCR, fetal brain\nh  BRINP1 western blot, fetal brain\n[panels to insert]',ha='center',va='center',fontsize=8,color='#666666',transform=axG.transAxes)
letter(fig,'g–h',4.5,2.75)
fig.savefig('Figure1_complete.svg'); fig.savefig('Figure1_complete.png',dpi=300)

# ---- cell 158 | session 8039902e | 2026-11-04 14:56:50 | env python | status ok

import matplotlib.colors as mcolors
cm=plt.get_cmap('RdBu_r'); norm=mcolors.TwoSlopeNorm(vmin=-2.5,vcenter=0,vmax=2.5)
def lfc_heat(ax,genes_,blocks=None,title=None,cbar_ax=None):
    M=np.array([[T1.log2FoldChange[g],T2.log2FoldChange[g],TC.log2FoldChange[g]] for g in genes_])
    ax.imshow(M,cmap=cm,norm=norm,aspect='auto')
    for i in range(M.shape[0]):
        for j in range(3):
            v=M[i,j]; ax.text(j,i,f'{v:.1f}',ha='center',va='center',fontsize=6,color='white' if abs(v)>1.4 else 'black')
    ax.set_yticks(range(len(genes_))); ax.set_yticklabels(genes_,style='italic')
    ax.set_xticks(range(3)); ax.set_xticklabels(['Patient\nvs Ctrl1','Patient\nvs Ctrl2','Ctrl1\nvs Ctrl2']); ax.xaxis.tick_top()
    ax.tick_params(length=0)
    for s in ax.spines.values(): s.set_visible(False)
    if blocks:
        start=0
        for name,n in blocks:
            if start>0: ax.axhline(start-0.5,color='k',lw=0.8)
            ax.text(2.62,start+(n-1)/2,name,va='center',ha='left',fontsize=6,color='#444444')
            start+=n
    if title: ax.set_title(title,loc='left',pad=24)
    if cbar_ax is not None:
        cb=plt.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cm),cax=cbar_ax,orientation='horizontal'); cb.set_label('log₂ fold change'); cb.set_ticks([-2,-1,0,1,2])
# ---------- Figure 1 (tweaked) ----------
imA_s=imA[::2,::2]; imB_s=imB[::2,::2]
fig=plt.figure(figsize=(7.4,10.0))
axA,wA=img_ax(fig,imA_s,0.15,5.75,4.05); letter(fig,'a',0.05,9.95)
axB,wB=img_ax(fig,imB_s,0.15+wA+0.15,5.75,4.05); letter(fig,'b',0.15+wA+0.1,9.95)
xc=0.15+wA+0.15+wB+0.75
axC=add_ax(fig,xc,6.35,7.3-xc,2.9)
strip(axC,['RAB3GAP1','RAB18','TBC1D20'],ylim=(10.9,12.75),title='Total RAB3GAP1 mRNA is\nmaintained; RAB18 and\nTBC1D20 slightly increased')
axC.set_xticklabels(['RAB3GAP1','RAB18','TBC1D20'],rotation=0,ha='center',style='italic')
axC.text(0,12.62,'n.s.',ha='center',va='top',fontsize=6,color='#555555')
axC.legend(frameon=False,loc='lower right',handletextpad=0.1,bbox_to_anchor=(1.02,0.0))
letter(fig,'c',xc-0.6,9.95)
axD=add_ax(fig,2.05,3.05,1.75,2.15); go_panel(axD); axD.set_xlim(-3.1,2.6); letter(fig,'d',0.05,5.55)
axE=add_ax(fig,5.65,3.05,1.65,2.15); mod_panel(axE); letter(fig,'e',4.3,5.55)
axF=add_ax(fig,0.6,0.55,3.6,1.75)
strip(axF,['BRINP1','JAG1','BMP4','ADGRG1','SEMA3A','CIT'],ylim=(4.8,13.2),title='Genes changed in patient cells where the two control lines agree')
axF.legend(frameon=False,loc='lower right',handletextpad=0.1,bbox_to_anchor=(1.0,0.0))
letter(fig,'f',0.05,2.75)
axG=add_ax(fig,4.6,0.55,2.7,1.9); axG.axis('off')
axG.text(0.5,0.5,'g  BRINP1 RT-qPCR, fetal brain\nh  BRINP1 western blot, fetal brain\n[panels to insert]',ha='center',va='center',fontsize=8,color='#666666',transform=axG.transAxes)
letter(fig,'g–h',4.5,2.75)
fig.savefig('Figure1_complete.svg'); fig.savefig('Figure1_complete.png',dpi=300); plt.close(fig)
# ---------- Figure 8 ----------
fig=plt.figure(figsize=(7.4,7.6))
axa=add_ax(fig,2.3,0.9,1.6,6.1)
trm=tr[tr.module!='Primary cilium / IFT'].sort_values('NES',ascending=False)
lip=me[me.category=='Lipid'].sort_values('NES',ascending=False)
rowsM=list(trm.itertuples())+[None]+list(lip.itertuples())
y=0; yt=[]; yl=[]
for r in rowsM:
    if r is None: axa.axhline(y-0.25,color='#999999',lw=0.5,ls=':'); y+=0.5; continue
    f=r.FDR; c='#333333' if f<0.05 else ('#8c8c8c' if f<0.25 else '#d0d0d0')
    axa.barh(y,r.NES,color=c,height=0.72)
    axa.text(r.NES+(0.05 if r.NES>0 else -0.05),y,(f'{f:.3f}' if f<0.01 else f'{f:.2f}'),va='center',ha='left' if r.NES>0 else 'right',fontsize=6)
    yt.append(y); yl.append(f'{r.module} ({r.n_control_stable_genes})'); y+=1
axa.set_yticks(yt); axa.set_yticklabels(yl); axa.invert_yaxis(); axa.axvline(0,color='k',lw=0.8); axa.set_xlim(-2.3,2.6)
axa.set_xlabel('NES, patient vs both controls\n(control-stable genes)')
axa.set_title('Only the lysosome module changes\nwhen controls must agree',loc='left')
from matplotlib.patches import Patch
axa.legend(handles=[Patch(color='#333333',label='FDR < 0.05'),Patch(color='#8c8c8c',label='FDR < 0.25'),Patch(color='#d0d0d0',label='FDR ≥ 0.25')],frameon=False,loc='lower right',fontsize=6)
letter(fig,'a',0.05,7.55)
G8b=[('Lysosome / TFEB',['TFEB','HEXA','ATP6V1A','LAMP1','CTSD','MCOLN1']),('Autophagy receptors',['SQSTM1','RETREG1','CCPG1']),
     ('Caveolae endocytosis',['CAV1','CAV2','CAVIN1']),('Recycling endosome',['RAB11FIP1','RAB4B','SNX2','SNX3']),
     ('ER–Golgi export',['SEC23A','KDELR3','PRKD1','RAB6B']),('Lipid handling',['LPIN1','NPC2','PLIN2','PLIN4']),
     ('Lipid GO leading edge',['GPAT2','AGPAT4','ST6GALNAC5','AKR1C3','INSIG2'])]
gl=[g for _,gs_ in G8b for g in gs_]
axb=add_ax(fig,4.95,1.05,1.3,5.65); cax=add_ax(fig,4.95,0.45,1.3,0.1)
lfc_heat(axb,gl,blocks=[(n,len(g_)) for n,g_ in G8b],title='Gene-level changes\n(controls agree)',cbar_ax=cax)
letter(fig,'b',4.25,7.55)
fig.savefig('Figure8_complete.svg'); fig.savefig('Figure8_complete.png',dpi=300); plt.close(fig)
# ---------- Figure 3 (a–d microscopy + e Hedgehog, agree genes) ----------
im3=np.asarray(Image.open('ms_media/image3.png').convert('RGB'))
hh=['PTCH1','PTCH2','FOXF1','SMO','GLI3']
fig=plt.figure(figsize=(7.4,4.4))
ax3,w3=img_ax(fig,im3,0.05,0.25,4.1)
Z=LN.loc[hh,cul]; Z=Z.sub(Z.mean(1),axis=0).div(Z.std(1),axis=0)
axh=add_ax(fig,w3+0.75,1.25,1.55,2.35)
axh.imshow(Z.values,cmap=cm,norm=mcolors.TwoSlopeNorm(vmin=-2,vcenter=0,vmax=2),aspect='auto')
axh.set_yticks(range(len(hh))); axh.set_yticklabels([g+('*' if T1.baseMean[g]<100 else '') for g in hh],style='italic')
axh.set_xticks(range(9)); axh.set_xticklabels([c[-3:] for c in cul],rotation=90,fontsize=6)
for xv in (2.5,5.5): axh.axvline(xv,color='k',lw=0.8)
for k,(gname,xm) in enumerate(zip(grp,[1,4,7])): axh.text(xm,-0.75,gname,ha='center',va='bottom',fontsize=7)
axh.set_title('Hedgehog target genes are\ndecreased in patient fibroblasts',loc='left',pad=16)
axbar=add_ax(fig,w3+0.75+1.6,1.25,0.75,2.35)
mfc=[(T1.log2FoldChange[g]+T2.log2FoldChange[g])/2 for g in hh]
axbar.barh(range(len(hh)),mfc,color=['#2166ac' if v<0 else '#b2182b' for v in mfc],height=0.6)
axbar.set_ylim(len(hh)-0.5,-0.5); axbar.set_yticks([]); axbar.axvline(0,color='k',lw=0.6)
axbar.set_xlabel('mean log₂FC\nvs both controls'); axbar.spines['left'].set_visible(False)
caxh=add_ax(fig,w3+0.75,0.45,1.55,0.08)
cb=plt.colorbar(mpl.cm.ScalarMappable(norm=mcolors.TwoSlopeNorm(vmin=-2,vcenter=0,vmax=2),cmap=cm),cax=caxh,orientation='horizontal'); cb.set_label('z-score (log₂ normalized counts)'); cb.set_ticks([-2,0,2])
letter(fig,'e',w3+0.2,4.35)
fig.savefig('Figure3_complete.svg'); fig.savefig('Figure3_complete.png',dpi=300); plt.close(fig)
print('done', w3)

# ---- cell 159 | session 8039902e | 2026-11-04 14:57:10 | env python | status ok

import io
def fmt1(v): 
    s=f'{v:.1f}'; return '0.0' if s=='-0.0' else s
# patch lfc_heat formatting by redefining text formatting
def lfc_heat(ax,genes_,blocks=None,title=None,cbar_ax=None,label_x=2.62):
    M=np.array([[T1.log2FoldChange[g],T2.log2FoldChange[g],TC.log2FoldChange[g]] for g in genes_])
    ax.imshow(M,cmap=cm,norm=norm,aspect='auto')
    for i in range(M.shape[0]):
        for j in range(3):
            v=M[i,j]; ax.text(j,i,fmt1(v),ha='center',va='center',fontsize=6,color='white' if abs(v)>1.4 else 'black')
    ax.set_yticks(range(len(genes_))); ax.set_yticklabels(genes_,style='italic')
    ax.set_xticks(range(3)); ax.set_xticklabels(['Patient\nvs Ctrl1','Patient\nvs Ctrl2','Ctrl1\nvs Ctrl2']); ax.xaxis.tick_top(); ax.tick_params(length=0)
    for s in ax.spines.values(): s.set_visible(False)
    if blocks:
        start=0
        for name,n in blocks:
            if start>0: ax.axhline(start-0.5,color='k',lw=0.8)
            ax.text(label_x,start+(n-1)/2,name,va='center',ha='left',fontsize=6,color='#444444'); start+=n
    if title: ax.set_title(title,loc='left',pad=24)
    if cbar_ax is not None:
        cb=plt.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cm),cax=cbar_ax,orientation='horizontal'); cb.set_label('log₂ fold change'); cb.set_ticks([-2,-1,0,1,2])
# ---- re-render Fig 8 b with fixed formatting (rebuild whole fig quickly)
exec(open('fig8_code.py').read()) if os.path.exists('fig8_code.py') else None

# ---- cell 160 | session 8039902e | 2026-11-04 14:58:05 | env python | status error
# NOTE: this cell stopped with an error; only the lines before the failing statement ran (they define names used later).

# ---------- Figure 8 ----------
fig=plt.figure(figsize=(7.4,7.6))
axa=add_ax(fig,2.3,0.9,1.6,6.1)
y=0; yt=[]; yl=[]
for r in rowsM:
    if r is None: axa.axhline(y-0.25,color='#999999',lw=0.5,ls=':'); y+=0.5; continue
    f=r.FDR; c='#333333' if f<0.05 else ('#8c8c8c' if f<0.25 else '#d0d0d0')
    axa.barh(y,r.NES,color=c,height=0.72)
    axa.text(r.NES+(0.05 if r.NES>0 else -0.05),y,(f'{f:.3f}' if f<0.01 else f'{f:.2f}'),va='center',ha='left' if r.NES>0 else 'right',fontsize=6)
    yt.append(y); yl.append(f'{r.module} ({r.n_control_stable_genes})'); y+=1
axa.set_yticks(yt); axa.set_yticklabels(yl); axa.invert_yaxis(); axa.axvline(0,color='k',lw=0.8); axa.set_xlim(-2.3,2.6)
axa.set_xlabel('NES, patient vs both controls\n(control-stable genes)')
axa.set_title('Only the lysosome module changes\nwhen controls must agree',loc='left')
axa.legend(handles=[Patch(color='#333333',label='FDR < 0.05'),Patch(color='#8c8c8c',label='FDR < 0.25'),Patch(color='#d0d0d0',label='FDR ≥ 0.25')],frameon=False,loc='lower right',fontsize=6)
letter(fig,'a',0.05,7.55)
axb=add_ax(fig,4.95,1.05,1.3,5.65); cax=add_ax(fig,4.95,0.45,1.3,0.1)
lfc_heat(axb,gl,blocks=[(n,len(g_)) for n,g_ in G8b],title='Gene-level changes\n(controls agree)',cbar_ax=cax)
letter(fig,'b',4.25,7.55)
fig.savefig('Figure8_complete.svg'); fig.savefig('Figure8_complete.png',dpi=300); plt.close(fig)
# ---------- Figure 3 ----------
fig=plt.figure(figsize=(7.4,4.4))
ax3,w3=img_ax(fig,im3,0.05,0.25,4.1)
axh=add_ax(fig,w3+0.75,1.25,1.55,2.2)
axh.imshow(Z.values,cmap=cm,norm=mcolors.TwoSlopeNorm(vmin=-2,vcenter=0,vmax=2),aspect='auto')
axh.set_yticks(range(len(hh))); axh.set_yticklabels([g+('*' if T1.baseMean[g]<100 else '') for g in hh],style='italic')
axh.set_xticks(range(9)); axh.set_xticklabels([c[-3:] for c in cul],rotation=90,fontsize=6)
for xv in (2.5,5.5): axh.axvline(xv,color='k',lw=0.8)
for gname,xm in zip(grp,[1,4,7]): axh.text(xm,-0.6,gname,ha='center',va='bottom',fontsize=7)
axh.set_title('Hedgehog target genes are\ndecreased in patient fibroblasts',loc='left',pad=22)
axbar=add_ax(fig,w3+0.75+1.6,1.25,0.75,2.2)
axbar.barh(range(len(hh)),mfc,color=['#2166ac' if v<0 else '#b2182b' for v in mfc],height=0.6)
axbar.set_ylim(len(hh)-0.5,-0.5); axbar.set_yticks([]); axbar.axvline(0,color='k',lw=0.6); axbar.set_xlim(-5.3,1.0)
axbar.set_xlabel('mean log₂FC\nvs both controls'); axbar.spines['left'].set_visible(False)
caxh=add_ax(fig,w3+0.75,0.42,1.55,0.08)
cb=plt.colorbar(mpl.cm.ScalarMappable(norm=mcolors.TwoSlopeNorm(vmin=-2,vcenter=0,vmax=2),cmap=cm),cax=caxh,orientation='horizontal'); cb.set_label('z-score (log₂ normalized counts)'); cb.set_ticks([-2,0,2])
fig.text((w3+0.75+2.4)/7.4,0.05,'* baseMean < 100',fontsize=6,color='#555555',ha='center')
letter(fig,'e',w3+0.2,4.35)
fig.savefig('Figure3_complete.svg'); fig.savefig('Figure3_complete.png',dpi=300); plt.close(fig)
# ---------- Supplementary Figure 1 ----------
s1a=np.asarray(s1)[:930]; s1c=np.asarray(s1)[930:]
fig=plt.figure(figsize=(7.4,10.2))
axab,wab=img_ax(fig,s1a,0.05,7.55,2.6)
axc,wc=img_ax(fig,s1c,0.05,3.55,3.9)
# d: control-differing genes cited in text
axd=add_ax(fig,wc+0.75,4.05,7.3-wc-0.75,3.0)
dg=['MKI67','TOP2A','CDK1','CCNB1','CDH2','HHIP']
strip(axd,dg,ylim=(-0.3,13.5),title='Genes changed vs both controls\nbut differing between control lines')
axd.legend(frameon=False,loc='lower left',handletextpad=0.1,bbox_to_anchor=(0.0,0.0))
letter(fig,'d',wc+0.1,7.4)
# e: cell-cycle module
axe=add_ax(fig,1.05,0.6,1.35,2.35)
for i,(k,lab) in enumerate(rowsb):
    axe.barh(i,m.loc[k,'NES'],color=bc[i],height=0.6)
    axe.text(m.loc[k,'NES']+0.08,i,f'FDR {m.loc[k,"FDR"]:.3f}',ha='left',va='center',fontsize=6,color='white')
axe.set_yticks(range(3)); axe.set_yticklabels([l for _,l in rowsb]); axe.invert_yaxis(); axe.axvline(0,color='k',lw=0.8)
axe.set_xlim(-2.6,0.2); axe.set_xticks([-2,-1,0]); axe.set_xlabel('NES, curated cell-cycle\nmodule (18 genes)')
axe.set_title('Cell-cycle module: control\nlines differ as much as\npatient vs controls',loc='left'); letter(fig,'e',0.05,3.35)
# f: DNA replication leading edge with labels
axf=add_ax(fig,3.05,0.6,1.75,2.35)
lab5=['PCLAF','CDC45','POLE2','GINS1','CDC7']
for i,cname in enumerate(cols3):
    v=L[cname].values
    axf.boxplot(v,positions=[i],widths=0.5,showfliers=False,medianprops=dict(color='k',lw=1.2),boxprops=dict(lw=0.7),whiskerprops=dict(lw=0.7),capprops=dict(lw=0.7))
    axf.scatter(i+rng.uniform(-0.17,0.17,len(v)),v,s=5,color=bc[i],alpha=0.5,lw=0,zorder=3)
    axf.scatter([i]*5,L.loc[lab5,cname],s=12,facecolor='none',edgecolor='k',lw=0.6,zorder=4)
    axf.text(i,0.45,f'median\n{np.median(v):.2f}',ha='center',va='bottom',fontsize=6)
for g_ in lab5:
    axf.annotate(g_,(2,L.loc[g_,'C1vsC2']),xytext=(2.45,L.loc[g_,'C1vsC2']-0.0),fontsize=5.5,style='italic',va='center',arrowprops=dict(arrowstyle='-',lw=0.4,color='#555555'))
axf.axhline(0,color='k',lw=0.6,ls=':'); axf.set_xticks(range(3)); axf.set_xticklabels(labs3); axf.set_ylim(-4.0,0.95); axf.set_xlim(-0.55,3.2)
axf.set_ylabel('log₂ fold change'); axf.set_title('DNA replication leading edge\n(81 genes): also lower in\nCtrl1 than Ctrl2',loc='left')
letter(fig,'f',2.45,3.35)
# g: SREBP cholesterol / lipogenesis genes
sg=['HMGCS1','HMGCR','INSIG1','DHCR24','EBP','TM7SF2','HSD17B7','FASN','SCD','ACSS2']
axg=add_ax(fig,5.75,0.75,1.3,2.0); caxg=add_ax(fig,5.75,0.3,1.3,0.08)
lfc_heat(axg,sg,title='SREBP targets: up in patient,\nbut lower in Ctrl1 than Ctrl2',cbar_ax=caxg)
letter(fig,'g',5.05,3.35)
fig.savefig('SuppFig1_complete.svg'); fig.savefig('SuppFig1_complete.png',dpi=300); plt.close(fig)
print('ok')

# ---- cell 162 | session 8039902e | 2026-11-04 14:58:41 | env python | status ok

G3=dev.parse('GSEA_modules_3_contrasts')
src=_ih[-1] if '_ih' in globals() else None
m=G3[G3.module=='Proliferation / cell cycle'].set_index('contrast'); print(m[['NES','FDR']])

# ---- cell 164 | session 8039902e | 2026-11-04 14:59:47 | env python | status ok

lab5=['PCLAF','CDC45','POLE2','GINS1','CDC7']; dg=['MKI67','TOP2A','CDK1','CCNB1','CDH2','HHIP']
sg=['HMGCS1','HMGCR','INSIG1','DHCR24','EBP','TM7SF2','HSD17B7','FASN','SCD','ACSS2']
rng=np.random.default_rng(1)
fig=plt.figure(figsize=(7.4,10.2))
axab,wab=img_ax(fig,s1a,0.05,7.55,2.6)
axc,wc=img_ax(fig,s1c,0.05,3.55,3.9)
axd=add_ax(fig,wc+0.75,4.05,7.3-wc-0.75,3.0)
strip(axd,dg,ylim=(-0.3,13.5),title='Genes changed vs both controls\nbut differing between control lines')
axd.legend(frameon=False,loc='lower left',handletextpad=0.1,bbox_to_anchor=(0.0,0.0))
letter(fig,'d',wc+0.1,7.4)
axe=add_ax(fig,1.05,0.6,1.35,2.35)
for i,(k,lab) in enumerate(rowsb):
    axe.barh(i,m.loc[k,'NES'],color=bc[i],height=0.6)
    axe.text(m.loc[k,'NES']+0.08,i,f'FDR {m.loc[k,"FDR"]:.3f}',ha='left',va='center',fontsize=6,color='white')
axe.set_yticks(range(3)); axe.set_yticklabels([l for _,l in rowsb]); axe.invert_yaxis(); axe.axvline(0,color='k',lw=0.8)
axe.set_xlim(-2.6,0.2); axe.set_xticks([-2,-1,0]); axe.set_xlabel('NES, curated cell-cycle\nmodule (18 genes)')
axe.set_title('Cell-cycle module: control\nlines differ as much as\npatient vs controls',loc='left'); letter(fig,'e',0.05,3.35)
axf=add_ax(fig,3.05,0.6,1.75,2.35)
for i,cname in enumerate(cols3):
    v=L[cname].values
    axf.boxplot(v,positions=[i],widths=0.5,showfliers=False,medianprops=dict(color='k',lw=1.2),boxprops=dict(lw=0.7),whiskerprops=dict(lw=0.7),capprops=dict(lw=0.7))
    axf.scatter(i+rng.uniform(-0.17,0.17,len(v)),v,s=5,color=bc[i],alpha=0.5,lw=0,zorder=3)
    axf.scatter([i]*5,L.loc[lab5,cname],s=12,facecolor='none',edgecolor='k',lw=0.6,zorder=4)
    axf.text(i,0.45,f'median\n{np.median(v):.2f}',ha='center',va='bottom',fontsize=6)
order=L.loc[lab5,'C1vsC2'].sort_values().index
for k_,g_ in enumerate(order):
    axf.annotate(g_,(2.05,L.loc[g_,'C1vsC2']),xytext=(2.5,-1.6+k_*0.35),fontsize=5.5,style='italic',va='center',arrowprops=dict(arrowstyle='-',lw=0.4,color='#555555'))
axf.axhline(0,color='k',lw=0.6,ls=':'); axf.set_xticks(range(3)); axf.set_xticklabels(labs3); axf.set_ylim(-4.0,0.95); axf.set_xlim(-0.55,3.3)
axf.set_ylabel('log₂ fold change'); axf.set_title('DNA replication leading edge\n(81 genes): also lower in\nCtrl1 than Ctrl2',loc='left')
letter(fig,'f',2.45,3.35)
axg=add_ax(fig,5.75,0.75,1.3,2.0); caxg=add_ax(fig,5.75,0.3,1.3,0.08)
lfc_heat(axg,sg,title='SREBP targets: up in patient,\nbut lower in Ctrl1 than Ctrl2',cbar_ax=caxg)
letter(fig,'g',5.05,3.35)
fig.savefig('SuppFig1_complete.svg'); fig.savefig('SuppFig1_complete.png',dpi=300); plt.close(fig)
print(L.loc[lab5].round(2).to_dict())

# ---- cell 165 | session 8039902e | 2026-11-04 15:00:33 | env python | status ok

rng=np.random.default_rng(1)
fig=plt.figure(figsize=(7.4,10.2))
img_ax(fig,s1a,0.05,7.55,2.6); _,wc=img_ax(fig,s1c,0.05,3.55,3.9)
axd=add_ax(fig,wc+0.75,4.05,7.3-wc-0.75,3.0)
strip(axd,dg,ylim=(-0.3,13.5),title='Genes changed vs both controls\nbut differing between control lines')
axd.legend(frameon=False,loc='lower left',handletextpad=0.1,bbox_to_anchor=(0.0,0.0)); letter(fig,'d',wc+0.1,7.4)
axe=add_ax(fig,1.05,0.6,1.35,2.35)
for i,(k,lab) in enumerate(rowsb):
    axe.barh(i,m.loc[k,'NES'],color=bc[i],height=0.6)
    axe.text(m.loc[k,'NES']+0.08,i,f'FDR {m.loc[k,"FDR"]:.3f}',ha='left',va='center',fontsize=6,color='white')
axe.set_yticks(range(3)); axe.set_yticklabels([l for _,l in rowsb]); axe.invert_yaxis(); axe.axvline(0,color='k',lw=0.8)
axe.set_xlim(-2.6,0.2); axe.set_xticks([-2,-1,0]); axe.set_xlabel('NES, curated cell-cycle\nmodule (18 genes)')
axe.set_title('Cell-cycle module:\ncontrols differ as much\nas patient vs controls',loc='left'); letter(fig,'e',0.05,3.35)
axf=add_ax(fig,3.2,0.6,1.65,2.35)
for i,cname in enumerate(cols3):
    v=L[cname].values
    axf.boxplot(v,positions=[i],widths=0.5,showfliers=False,medianprops=dict(color='k',lw=1.2),boxprops=dict(lw=0.7),whiskerprops=dict(lw=0.7),capprops=dict(lw=0.7))
    axf.scatter(i+rng.uniform(-0.17,0.17,len(v)),v,s=5,color=bc[i],alpha=0.5,lw=0,zorder=3)
    axf.scatter([i]*5,L.loc[lab5,cname],s=12,facecolor='none',edgecolor='k',lw=0.6,zorder=4)
    axf.text(i,0.45,f'median\n{np.median(v):.2f}',ha='center',va='bottom',fontsize=6)
order=L.loc[lab5,'C1vsC2'].sort_values(ascending=False).index
for k_,g_ in enumerate(order):
    axf.annotate(g_,(2.05,L.loc[g_,'C1vsC2']),xytext=(2.5,-0.2-k_*0.35),fontsize=5.5,style='italic',va='center',arrowprops=dict(arrowstyle='-',lw=0.4,color='#555555'))
axf.axhline(0,color='k',lw=0.6,ls=':'); axf.set_xticks(range(3)); axf.set_xticklabels(labs3); axf.set_ylim(-4.0,0.95); axf.set_xlim(-0.55,3.3)
axf.set_ylabel('log₂ fold change'); axf.set_title('DNA replication leading\nedge (81 genes): also\nlower in Ctrl1 than Ctrl2',loc='left')
letter(fig,'f',2.65,3.35)
axg=add_ax(fig,5.8,0.75,1.3,2.0); caxg=add_ax(fig,5.8,0.3,1.3,0.08)
lfc_heat(axg,sg,title='SREBP targets: up in patient,\nbut lower in Ctrl1 than Ctrl2',cbar_ax=caxg); letter(fig,'g',5.1,3.35)
fig.savefig('SuppFig1_complete.svg'); fig.savefig('SuppFig1_complete.png',dpi=300); plt.close(fig)
host.view_image('SuppFig1_complete.png',crop=(0,2000,2220,3060))

# ---- cell 166 | session 8039902e | 2026-11-04 15:00:51 | env python | status ok

dd=docx.Document(host.artifact_path('0d80ece6-aaca-421d-9fad-95322f837e22'))
PP=dd.paragraphs
for i in [49,51,59,60,61,64,66,70,71,74,82,96,97,118,119,121,125,132,138,144,154]:
    x=PP[i]._p.xml
    print(i, 'ZOTERO' in x, 'fldChar' in x, len(PP[i].runs), PP[i].text[:60])

# ---- cell 167 | session 8039902e | 2026-11-04 15:01:08 | env python | status ok

with open('paras_to_edit.txt','w',encoding='utf8') as f:
    for i in [23,24,59,64,66,82,96,97,108,111,119,121,125,126,138,144,154,157]:
        f.write(f'## {i}\n{PP[i].text}\n\n')

# ---- cell 168 | session 8039902e | 2026-11-04 15:01:18 | env python | status ok
import os; print(os.getcwd(), os.path.exists('paras_to_edit.txt'), os.path.getsize('paras_to_edit.txt'))

# ---- cell 170 | session 8039902e | 2026-11-04 15:02:50 | env python | status ok

from docx.text.run import Run
def run_field_flags(par):
    depth=0; flags=[]
    for r in par.runs:
        x=r._r
        fcs=x.findall(qn('w:fldChar')); instr=x.findall(qn('w:instrText'))
        infield=depth>0 or bool(fcs) or bool(instr)
        for fc in fcs:
            t=fc.get(qn('w:fldCharType'))
            if t=='begin': depth+=1
            elif t=='end': depth-=1
        flags.append(infield)
    return flags
def replace_in_par(par, old, new, highlight=True, count=1):
    done=0
    while done<count:
        runs=par.runs; texts=[r.text for r in runs]; full=''.join(texts)
        k=full.find(old)
        if k<0: break
        flags=run_field_flags(par)
        # locate runs
        pos=0; si=ei=None
        for i,t in enumerate(texts):
            if si is None and k < pos+len(t): si=i; soff=k-pos
            if si is not None and k+len(old) <= pos+len(t): ei=i; eoff=k+len(old)-pos; break
            pos+=len(t)
        if any(flags[si:ei+1]): raise ValueError(f'field in span: {old[:50]}')
        pre=texts[si][:soff]; post=texts[ei][eoff:]
        runs[si].text=pre
        for j in range(si+1,ei+1): runs[j]._r.getparent().remove(runs[j]._r)
        newr=copy.deepcopy(runs[si]._r); runs[si]._r.addnext(newr); nr=Run(newr,par); nr.text=new
        if highlight and new: nr.font.highlight_color=WD_COLOR_INDEX.YELLOW
        if post:
            tail=copy.deepcopy(runs[si]._r); newr.addnext(tail); tr_=Run(tail,par); tr_.text=post
            tr_.font.highlight_color = runs[si].font.highlight_color
        done+=1
    if done==0: raise ValueError('not found: '+old[:70])
    return done
def set_par_text(par,new):
    flags=run_field_flags(par); assert not any(flags)
    runs=par.runs
    # keep drawing runs
    keep=[r for r in runs if r._r.findall('.//'+qn('w:drawing'))]
    textruns=[r for r in runs if r not in keep]
    textruns[0].text=new; textruns[0].font.highlight_color=WD_COLOR_INDEX.YELLOW
    for r in textruns[1:]: r._r.getparent().remove(r._r)
print('ok')

# ---- cell 171 | session 8039902e | 2026-11-04 15:03:59 | env python | status ok

dd=docx.Document(host.artifact_path('0d80ece6-aaca-421d-9fad-95322f837e22'))
PP=dd.paragraphs
log=[]
def R(i,old,new,count=1):
    replace_in_par(PP[i],old,new,count=count); log.append((i,old[:40],new[:40]))
# 1. Fig 1 callout renumbering (paragraphs 49,60,61,132,66)
mapF={'a':'d','b':'e','c':'f','d':'g','e':'h'}
for i in [49,60,61,132,66]:
    t=PP[i].text
    for L_ in 'abcde':
        n=t.count(f'Fig. 1{L_}')
        if n: R(i,f'Fig. 1{L_}',f'Fig. 1§{L_}',count=n)
    for L_ in 'abcde':
        n=PP[i].text.count(f'Fig. 1§{L_}')
        if n: R(i,f'Fig. 1§{L_}',f'Fig. 1{mapF[L_]}',count=n)
# 'Figs' with 'b and c' none in these paras
# 2. para 60: MKI67 callout -> supplementary only
R(60,'than in control line 1; Fig. 1f; Additional file 2: Supplementary Figure 1d','than in control line 1; Additional file 2: Supplementary Figure 1d')
# 3. para 59 allele text
R(59,'RAB3GAP1 mRNA levels were unchanged (Additional file 2: Supplementary Figure 1). Sequencing analysis of the maintained RAB3GAP1 transcript revealed that it was strikingly derived almost exclusively from the maternal allele, suggesting a compensatory mechanism whereby expression from a single allele is sufficient to maintain transcript levels comparable to those observed in controls. This may be explained by escape from nonsense-mediated decay (NMD). Nevertheless, this would result in the production of a deleterious, truncated protein that is likely to be degraded by the cell (ref).',
 'Total RAB3GAP1 mRNA was unchanged against both control lines (log2 fold change +0.01 and −0.09; padj ≥ 0.35; Fig. 1c). At the position of the paternal variant (c.68G>A), 93–100% of the RAB3GAP1 reads of patient cultures carried the paternal allele, compared with none in the two control lines [exact per-library read counts to be provided by the sequencing team] (Fig. 1a), and read coverage of exons 12–17, which are deleted on the maternal allele, was maintained (Fig. 1b). The RAB3GAP1 transcript of patient fibroblasts is therefore derived almost exclusively from the paternal allele, whereas the maternal transcript lacking exons 12–17, whose frameshift creates a premature termination codon in exon 18, is barely represented, as expected if it is degraded by nonsense-mediated decay (NMD). The paternal premature termination codon lies at codon 23, close to the start codon, a position that often allows escape from NMD [REF to add: NMD escape of start-proximal premature termination codons]; because total RAB3GAP1 mRNA is maintained, the paternal transcript is likely to be over-represented relative to a single normal allele. Both alleles carry a premature termination codon.')
# 4. para 70 cilium genes names removed
R(70,', and ARL13B, IFT88, KIF3A and INPP5E were stable (Fig. 2e; Additional file 4: Supplementary Figure 3)',' (Additional file 4: Supplementary Figure 3)')
# 5. para 71 Hedgehog
R(71,'were decreased without difference between the control lines, as were HHIP (−8.3 and −9.2) and FOXF1 (−5.0 and −4.6), whereas the GLI repressor GLI3 was increased (+0.8 and +0.7; Fig. 2e). GLI1 followed the same trend but was too weakly expressed to reach significance (−1.2 and −1.3; padj ≈ 0.2).',
 'were decreased without difference between the control lines, as were FOXF1 (−5.0 and −4.6) and SMO (−0.27 and −0.36), whereas the GLI repressor GLI3 was increased (+0.8 and +0.7; Fig. 3e). HHIP was also strongly decreased (−8.3 and −9.2) but differed between the control lines (Additional file 2: Supplementary Figure 1d).')
R(71,'Because HHIP and FOXF1 also vary with the anatomical origin of fibroblasts','Because FOXF1 and HHIP also vary with the anatomical origin of fibroblasts')
R(71,', and HHIP differed between the two control lines, we base',', we base')
# 6. para 82 CDH2
R(82,'(+0.60 between control lines)','(+0.60 between control lines; Additional file 2: Supplementary Figure 1d)')
# 7. para 96
R(96,'as was TBC1D20 (+0.22 and +0.16), whereas RAB3GAP1 and RAB3GAP2 mRNA levels were unchanged (RAB3GAP1: +0.01 and −0.09; padj ≥ 0.35).','as was TBC1D20 (+0.22 and +0.16), whereas total RAB3GAP1 mRNA was unchanged (Fig. 1c).')
print(len(log))

# ---- cell 175 | session 8039902e | 2026-11-04 15:06:18 | env python | status ok

def replace_image(doc,rid,png):
    part=doc.part.related_parts[rid]
    w,h=Image.open(png).size
    # downscale for docx size: 200 dpi equivalent is fine
    im=Image.open(png); 
    if w>2200: im=im.resize((2200,int(h*2200/w)),Image.LANCZOS)
    bio=io.BytesIO(); im.save(bio,'PNG'); part._blob=bio.getvalue()
    ar=im.size[1]/im.size[0]
    for blip in doc.element.body.iter(qn('a:blip')):
        if blip.get(qn('r:embed'))==rid:
            drawing=blip
            while drawing.tag!=qn('w:drawing'): drawing=drawing.getparent()
            for ext in drawing.iter(qn('wp:extent')):
                cx=int(ext.get('cx')); ext.set('cy',str(int(cx*ar)))
            for ext in drawing.iter(qn('a:ext')):
                if ext.get('cx'): cx=int(ext.get('cx')); ext.set('cy',str(int(cx*ar)))
            return int(cx), int(cx*ar)
print(replace_image(dd,'rId9','Figure1_complete.png'))
print(replace_image(dd,'rId10','SuppFig1_complete.png'))
print(replace_image(dd,'rId11','Figure3_complete.png'))
print(replace_image(dd,'rId28','Figure8_complete.png'))
# remove image4 drawing (old Fig 3e)
for blip in list(dd.element.body.iter(qn('a:blip'))):
    if blip.get(qn('r:embed'))=='rId12':
        node=blip
        while node.tag!=qn('w:r'): node=node.getparent()
        node.getparent().remove(node); print('removed old 3e')
# check widths in inches
for rid in ['rId9','rId10','rId11','rId28']:
    for blip in dd.element.body.iter(qn('a:blip')):
        if blip.get(qn('r:embed'))==rid:
            dnode=blip
            while dnode.tag!=qn('w:drawing'): dnode=dnode.getparent()
            e=next(dnode.iter(qn('wp:extent'))); print(rid, int(e.get('cx'))/914400, int(e.get('cy'))/914400)
out='Truchon-Noel-Dufour-et-al_261104_v2_genes_figures.docx'; dd.save(out); print(os.path.getsize(out)/1e6)

# ---- cell 176 | session 8039902e | 2026-11-04 15:06:41 | env python | status ok

d2=docx.Document(out); P2=[p.text for p in d2.paragraphs]
print('Fig. 2e' in ' '.join(P2), sum('maternal allele' in t for t in P2), [i for i,t in enumerate(P2) if 'ATG3' in t])
fs2={'Fig1c':['RAB3GAP1','RAB18','TBC1D20'],'Fig1f':['BRINP1','JAG1','BMP4','ADGRG1','SEMA3A','CIT'],'Supp1c':fig_sets['SuppFig1c'],
 'Supp1d':dg,'Supp1f':lab5,'Supp1g':sg,'Fig8b':gl,'Fig3e':hh,'Supp3':fig_sets['SuppFig3cilia'],'Supp6b':fig_sets['SuppFig6b'],'Supp7b':fig_sets['SuppFig7b'],
 'TableS4':['COL4A2','AFF3','CC2D2A','CDON','ADGRG1','CIT']}
shown2={}
for f,gs_ in fs2.items():
    for g in gs_: shown2.setdefault(g,[]).append(f)
ment2={}
idx_secs=[i for i,t in enumerate(P2)]
# restrict to body before 'Abbreviations'
end=next(i for i,t in enumerate(P2) if t.strip()=='Abbreviations')
start=next(i for i,t in enumerate(P2) if t.strip()=='Material and methods')
for i in range(start,end):
    for t in tok.findall(P2[i]):
        if t in symbols and t not in ('C5','CP','NES','GFAP','GAPDH','HPRT1','TRAPPC9','SHH','SOX2','DCX','IBA1','VIM'): ment2.setdefault(t,set()).add(i)
miss=[(g,sorted(v)) for g,v in ment2.items() if g not in shown2]
print(miss)
# white genes still mentioned
wh=[(g,sorted(v)) for g,v in ment2.items() if g in T1.index and g in TC.index and stat(g)['status']=='ns']
print(wh)

# ---- cell 179 | session 8039902e | 2026-11-04 15:07:58 | env python | status ok

print(LN.loc['CDH2',cul].round(2).to_dict()); print(Ng.loc['CDH2',cul].round(0).to_dict())
print(stat('CDH2'))
i88=[i for i,t in enumerate(P2) if t.startswith('Supplementary Figure 2.')]; print(i88, P2[i88[0]] if i88 else '')
i83=[i for i,t in enumerate(P2) if t.startswith('At the transcript level, CDH2')]; print(i83, P2[i83[0]])
host.view_image('ms_media/image8.png')

# ---- cell 180 | session 8039902e | 2026-11-04 15:08:26 | env python | status ok

for i,t in enumerate(P2):
    for mm in re.finditer(r'(Additional file \d+: )?Supplementary Figure 2',t): print(i, t[max(0,mm.start()-60):mm.end()+5])
im8=np.asarray(Image.open('ms_media/image8.png').convert('RGB'))
fig=plt.figure(figsize=(7.0,4.0))
ax8,w8=img_ax(fig,im8,0.05,0.1,3.85)
axc=add_ax(fig,w8+1.05,0.55,7.0-w8-1.25,2.75)
rng=np.random.default_rng(5)
for k,(gname,cs) in enumerate(grp.items()):
    v=LN.loc['CDH2',cs].values
    axc.scatter(k+rng.uniform(-0.08,0.08,3),v,s=24,color=col[gname],edgecolor='k',lw=0.5,zorder=3)
    axc.hlines(np.median(v),k-0.18,k+0.18,color='k',lw=1.0,zorder=4)
axc.set_xticks(range(3)); axc.set_xticklabels(['Ctrl1','Ctrl2','Patient']); axc.set_xlim(-0.5,2.5)
axc.set_ylabel('CDH2, log₂ normalized counts'); axc.set_ylim(11.1,13.05)
def bracket(ax,x1,x2,y,txt):
    ax.plot([x1,x1,x2,x2],[y-0.04,y,y,y-0.04],color='k',lw=0.7); ax.text((x1+x2)/2,y+0.02,txt,ha='center',va='bottom',fontsize=6)
bracket(axc,0,1,12.55,'Ctrl1 vs Ctrl2: +0.60\npadj 4×10⁻⁹')
bracket(axc,1,2,12.12,'−0.30, padj 0.005')
bracket(axc,0,2,12.85,'Patient vs Ctrl1: −0.89, padj 4×10⁻²¹')
axc.set_title('CDH2 (N-cadherin) mRNA is not increased\nin patient fibroblasts; control lines differ',loc='left',pad=8)
letter(fig,'c',w8+0.35,3.95)
fig.savefig('SuppFig2_complete.svg'); fig.savefig('SuppFig2_complete.png',dpi=300); plt.close(fig)

# ---- cell 181 | session 8039902e | 2026-11-04 15:09:37 | env python | status ok <-- TARGET

fig=plt.figure(figsize=(7.0,4.0))
ax8,w8=img_ax(fig,im8,0.05,0.1,3.85)
axc=add_ax(fig,w8+1.05,0.55,7.0-w8-1.25,2.75)
rng=np.random.default_rng(5)
for k,(gname,cs) in enumerate(grp.items()):
    v=LN.loc['CDH2',cs].values
    axc.scatter(k+rng.uniform(-0.08,0.08,3),v,s=24,color=col[gname],edgecolor='k',lw=0.5,zorder=3)
    axc.hlines(np.median(v),k-0.18,k+0.18,color='k',lw=1.0,zorder=4)
axc.set_xticks(range(3)); axc.set_xticklabels(['Ctrl1','Ctrl2','Patient']); axc.set_xlim(-0.5,2.5)
axc.set_ylabel('CDH2, log₂ normalized counts'); axc.set_ylim(11.1,13.05)
bracket(axc,0,1,12.55,'Ctrl1 vs Ctrl2: +0.60\npadj 4×10⁻⁹')
bracket(axc,1,2,12.12,'Patient vs Ctrl2: −0.30\npadj 0.005')
bracket(axc,0,2,12.85,'Patient vs Ctrl1: −0.89, padj 4×10⁻²¹')
axc.set_title('CDH2 (N-cadherin) mRNA is not increased\nin patient fibroblasts; control lines differ',loc='left',pad=8)
letter(fig,'c',w8+0.35,3.95)
fig.savefig('SuppFig2_complete.svg'); fig.savefig('SuppFig2_complete.png',dpi=300); plt.close(fig)
# Supp Fig 1 re-render without CDH2 in d
dg=['MKI67','TOP2A','CDK1','CCNB1','HHIP']
rng=np.random.default_rng(1)
fig=plt.figure(figsize=(7.4,10.2))
img_ax(fig,s1a,0.05,7.55,2.6); _,wc=img_ax(fig,s1c,0.05,3.55,3.9)
axd=add_ax(fig,wc+0.75,4.05,7.3-wc-0.75,3.0)
strip(axd,dg,ylim=(-0.3,13.5),title='Genes changed vs both controls\nbut differing between control lines')
axd.legend(frameon=False,loc='lower left',handletextpad=0.1,bbox_to_anchor=(0.0,0.0)); letter(fig,'d',wc+0.1,7.4)
axe=add_ax(fig,1.05,0.6,1.35,2.35)
for i,(k,lab) in enumerate(rowsb):
    axe.barh(i,m.loc[k,'NES'],color=bc[i],height=0.6)
    axe.text(m.loc[k,'NES']+0.08,i,f'FDR {m.loc[k,"FDR"]:.3f}',ha='left',va='center',fontsize=6,color='white')
axe.set_yticks(range(3)); axe.set_yticklabels([l for _,l in rowsb]); axe.invert_yaxis(); axe.axvline(0,color='k',lw=0.8)
axe.set_xlim(-2.6,0.2); axe.set_xticks([-2,-1,0]); axe.set_xlabel('NES, curated cell-cycle\nmodule (18 genes)')
axe.set_title('Cell-cycle module:\ncontrols differ as much\nas patient vs controls',loc='left'); letter(fig,'e',0.05,3.35)
axf=add_ax(fig,3.2,0.6,1.65,2.35)
for i,cname in enumerate(cols3):
    v=L[cname].values
    axf.boxplot(v,positions=[i],widths=0.5,showfliers=False,medianprops=dict(color='k',lw=1.2),boxprops=dict(lw=0.7),whiskerprops=dict(lw=0.7),capprops=dict(lw=0.7))
    axf.scatter(i+rng.uniform(-0.17,0.17,len(v)),v,s=5,color=bc[i],alpha=0.5,lw=0,zorder=3)
    axf.scatter([i]*5,L.loc[lab5,cname],s=12,facecolor='none',edgecolor='k',lw=0.6,zorder=4)
    axf.text(i,0.45,f'median\n{np.median(v):.2f}',ha='center',va='bottom',fontsize=6)
order=L.loc[lab5,'C1vsC2'].sort_values(ascending=False).index
for k_,g_ in enumerate(order):
    axf.annotate(g_,(2.05,L.loc[g_,'C1vsC2']),xytext=(2.5,-0.2-k_*0.35),fontsize=5.5,style='italic',va='center',arrowprops=dict(arrowstyle='-',lw=0.4,color='#555555'))
axf.axhline(0,color='k',lw=0.6,ls=':'); axf.set_xticks(range(3)); axf.set_xticklabels(labs3); axf.set_ylim(-4.0,0.95); axf.set_xlim(-0.55,3.3)
axf.set_ylabel('log₂ fold change'); axf.set_title('DNA replication leading\nedge (81 genes): also\nlower in Ctrl1 than Ctrl2',loc='left'); letter(fig,'f',2.65,3.35)
axg=add_ax(fig,5.8,0.75,1.3,2.0); caxg=add_ax(fig,5.8,0.3,1.3,0.08)
lfc_heat(axg,sg,title='SREBP targets: up in patient,\nbut lower in Ctrl1 than Ctrl2',cbar_ax=caxg); letter(fig,'g',5.1,3.35)
fig.savefig('SuppFig1_complete.svg'); fig.savefig('SuppFig1_complete.png',dpi=300); plt.close(fig)
# docx v3
d3=docx.Document(out); Q=d3.paragraphs
replace_in_par(Q[83],'(+0.60 between control lines; Additional file 2: Supplementary Figure 1d)','(+0.60 between control lines; Additional file 3: Supplementary Figure 2c)')
for i in [88,240]:
    if Q[i].text.startswith(('Supplementary Figure 2.','Aditional File 3: Supplementary Figure 2.')):
        replace_in_par(Q[i],'Scale bars: 20 µm.','Scale bars: 20 µm. (c) CDH2 (N-cadherin) mRNA in patient and control skin fibroblasts (log2 normalized counts; three independent cultures per line; bars, median). CDH2 is lower in patient cells than in both control lines but also differs between the two control lines (DESeq2 Wald test, Benjamini–Hochberg-adjusted p values shown).')
        print('legend',i)
# Supp Fig 1 legend: remove CDH2
for i,p_ in enumerate(Q):
    if p_.text.startswith('Supplementary Figure 1. Transcriptome design'):
        replace_in_par(p_,', of CDH2 (N-cadherin) and of the Hedgehog target HHIP',' and of the Hedgehog target HHIP'); print('supp1 legend',i)
# images: Supp Fig 2 is image8; Supp Fig 1 is rId10
rid8=[k for k,v in d3.part.rels.items() if v.reltype.endswith('/image') and v.target_part.partname.endswith('image8.png')][0]
print(rid8, replace_image(d3,rid8,'SuppFig2_complete.png'), replace_image(d3,'rId10','SuppFig1_complete.png'))
out3='Truchon-Noel-Dufour-et-al_261104_v3_CDH2.docx'; d3.save(out3)
print([t[:120] for t in [d3.paragraphs[83].text[-260:]]])
