# A4: GO:BP GSEA on control-stable universe -> GO_BP_GSEA_control_stable.xlsx, Table S5 (GO BP)
# Recovered verbatim from the Claude Science execution log (project proj_4f2940a7e739).
# Target cell(s): session 8039902e cell 64, session 8039902e cell 71
# Automatic backward slice: only the cells that define names or write files needed by the targets are kept, in execution order.
# Each KERNEL block started from a fresh Python process; run the blocks in order.
# host.artifact_path('<version_id>') works only inside Claude Science; elsewhere replace it with the path to the file listed below.
# Artifact versions referenced:
#   47636919-2186-465c-9c6a-227e1de92e1f  ->  deseq2_Patient_vs_Controle2.csv
#   4f169bf1-9301-4a89-bcef-fbee8be82b0c  ->  Draft1_v11_BrainCSF_SuppFig1_PCA.docx
#   81c05c57-5c18-4371-891c-369ec911e1f6  ->  Draft1_v10_BrainCSF_genotype.docx
#   87fb0f11-91e9-417a-95cc-a9fcdf4f49a4  ->  deseq2_Patient_vs_Controle1.csv
#   8b077e07-172e-438b-b42f-a36d6a84f77c  ->  diffanaresultsannotation_deseq2_Experiment1-normalisation_rawCountMatrix.xlsx
#   9eedc050-2b8e-4b3a-b4bf-bd98eac6555f  ->  Draft1_v12_BrainCSF_autophagy_section5.docx
#   da8c0173-0199-4930-b314-4637a70ec47e  ->  diffanaresultsannotation_deseq2_Experiment1-normalisation_rawCountMatrix.xlsx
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

# ---- cell 31 | session 8039902e | 2026-11-03 19:47:41 | env rnaseq | status ok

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

# ---- cell 41 | session 8039902e | 2026-11-03 19:52:17 | env python | status ok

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

# ---- cell 45 | session 8039902e | 2026-11-03 20:51:22 | env python | status ok

from docx import Document
d=Document(host.artifact_path('4f169bf1-9301-4a89-bcef-fbee8be82b0c'))
P=d.paragraphs
i5=next(i for i,p in enumerate(P) if p.text.strip().startswith('5/'))
for i in range(i5, i5+12):
    print(i, P[i].style.name, '|', P[i].text, '\n')

# ---- cell 46 | session 8039902e | 2026-11-03 20:51:38 | env python | status ok

for i,p in enumerate(P):
    if re.search(r'(?i)autophag',p.text) and i not in (114,117) and i<215:
        print(i,'|',p.text[:1200],'\n')

# ---- cell 47 | session 8039902e | 2026-11-03 20:52:17 | env python | status ok

from docx.enum.text import WD_COLOR_INDEX
def setp(p,t,hl=True):
    for r in p.runs[1:]: r._r.getparent().remove(r._r)
    p.runs[0].text=t
    if hl: p.runs[0].font.highlight_color=WD_COLOR_INDEX.YELLOW
def rep(i, old, new):
    t=P[i].text; assert old in t, (i, old[:60]); setp(P[i], t.replace(old,new))
# heading
setp(P[113],'5/ Patient fibroblasts with impaired autophagic flux induce lysosomal and autophagy-receptor genes and show altered trafficking and secretion genes')
# opening of 114
rep(114,'We finally examined autophagy, intracellular trafficking and secretion in patient fibroblasts, the cellular processes most directly regulated by the RAB3GAP1–RAB18 pathway.',
 'We previously showed that autophagy is functionally impaired in these patient fibroblasts [Noël et al. 2025]. p62-positive particles were increased under basal conditions; their accumulation after lysosomal inhibition with bafilomycin A1 was markedly attenuated (about +35% in patient cells versus about +620% in control cells); and starvation increased neither p62-positive particles nor the LC3-II/LC3-I ratio, whereas ATG3 levels were unchanged. Electron microscopy further showed undegraded material free in the cytosol or within autophagic vacuoles, an increased number of lysosomes, and accumulation of lipid droplets and multilamellar bodies [Noël et al. 2025]. We therefore did not use the transcriptome to establish the autophagy defect, but to ask which transcriptional programmes accompany it, and how genes of intracellular trafficking and secretion, the other processes regulated by the RAB3GAP1–RAB18 pathway, are affected.')
rep(114,'This induction of lysosomal and autophagy-receptor genes, together with the p62 accumulation previously reported in patient fibroblasts [Noël et al. 2025], is compatible with a compensatory TFEB response to impaired autophagic degradation.',
 'The unchanged ATG3 transcript agrees with the unchanged ATG3 protein level, and the induction of lysosomal genes agrees with the increased number of lysosomes observed by electron microscopy in the same cells [Noël et al. 2025]. In cells with reduced basal and induced autophagic flux, this lysosomal and autophagy-receptor programme is compatible with a compensatory TFEB response to impaired autophagic degradation; TFEB nuclear translocation was not examined.')
rep(125,'Hedgehog signalling, the lysosome-autophagy system, endocytic and secretory trafficking,',
 'Hedgehog signalling genes, a lysosome–autophagy transcriptional programme that accompanies the autophagic flux defect previously shown in these cells, endocytic and secretory trafficking genes,')
rep(148,'together with the p62 accumulation previously reported in the same cells [Noël et al. 2025], suggests a compensatory response to impaired autophagic degradation.',
 'together with the reduced basal and induced autophagic flux and the accumulation of lysosomes, undegraded material and lipid droplets previously shown in the same cells [Noël et al. 2025], suggests a compensatory response to impaired autophagic degradation.')
rep(14,' [confirm: same variants as the fetus]',' (the sibling of this fetus, carrying the same variants)')
d.save('Draft1_v12_BrainCSF_autophagy_section5.docx')
D=Document('Draft1_v12_BrainCSF_autophagy_section5.docx').paragraphs
print(D[113].text); print(D[114].text[:1400])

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

# ---- cell 61 | session 8039902e | 2026-11-03 21:50:52 | env python | status ok

d=Document(host.artifact_path('9eedc050-2b8e-4b3a-b4bf-bd98eac6555f'))
P=d.paragraphs
ns='{http://schemas.openxmlformats.org/drawingml/2006/main}'; rid='{http://schemas.openxmlformats.org/officeDocument/2006/relationships}embed'
b=P[61]._p.findall('.//'+ns+'blip')[0]
open('fig1_current.png','wb').write(d.part.related_parts[b.get(rid)].blob)
print(P[62].text)
host.view_image('fig1_current.png')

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

# ---- cell 63 | session 8039902e | 2026-11-03 21:51:42 | env python | status ok

for t in list(ax.texts):
    if t.get_text() in ('up in patient','down in patient'): t.remove()
ax.text(0.03,-0.095,'← down in patient',transform=ax.transAxes,ha='left',va='top',fontsize=6,color='#2166AC')
ax.text(0.97,-0.095,'up in patient →',transform=ax.transAxes,ha='right',va='top',fontsize=6,color='#B2182B')
ax.set_xlabel('NES, patient vs both controls\n(control-stable genes only)',labelpad=14)
fig.savefig('fig1_GO_BP_control_stable.svg',bbox_inches='tight'); fig.savefig('fig1_GO_BP_control_stable.png',dpi=300,bbox_inches='tight')
r_=fig.canvas.get_renderer()
T=[(t,t.get_window_extent(r_)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
print([(a.get_text()[:25],b.get_text()[:25]) for i,(a,ba) in enumerate(T) for b,bb in T[i+1:] if ba.overlaps(bb)])
host.view_image('fig1_GO_BP_control_stable.png', crop=(0,850,1530,1250))

# ---- cell 64 | session 8039902e | 2026-11-03 21:52:00 | env python | status ok <-- TARGET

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

# ---- cell 65 | session 8039902e | 2026-11-03 21:52:19 | env python | status ok

import shutil, os
base=r'C:\Users\adeli\Documents\Warburg-project\Transcriptomique\Analyse_GO_controles_stables'
os.makedirs(base+r'\svg',exist_ok=True)
for f,sub in [('fig1_GO_BP_control_stable.png',''),('GO_BP_GSEA_control_stable.xlsx',''),('fig1_GO_BP_control_stable.svg','svg')]:
    t=os.path.join(base,sub,f)
    if not os.path.exists(t): shutil.copy(f,t)
print(os.listdir(base), os.listdir(base+r'\svg'))

# ---- cell 66 | session 8039902e | 2026-11-03 21:53:46 | env python | status ok

from PIL import Image
im=Image.open('fig1_current.png').convert('RGB'); W,H=im.size; print(W,H)
A=np.asarray(im).mean(2)
# dark pixels in top band
band=A[:140]
cols=np.where((band<80).any(0))[0]
# find clusters of columns
groups=np.split(cols, np.where(np.diff(cols)>15)[0]+1)
for g in groups[:12]:
    rows=np.where((band[:,g]<80).any(1))[0]
    print(g.min(),g.max(), rows.min(), rows.max())

# ---- cell 67 | session 8039902e | 2026-11-03 21:54:09 | env python | status ok

arr=np.asarray(im).copy()
arr[60:105,480:520]=255; arr[55:105,1470:1512]=255
oldA=arr[:,:1440]; oldB=arr[:,1440:]
go_img=np.asarray(Image.open('fig1_GO_BP_control_stable.png').convert('RGB'))
F=plt.figure(figsize=(7.2,6.6))
G=F.add_gridspec(2,2,height_ratios=[1,1],width_ratios=[1,1],hspace=0.06,wspace=0.04)
axs=[F.add_subplot(G[0,0]),F.add_subplot(G[0,1]),F.add_subplot(G[1,0]),F.add_subplot(G[1,1])]
for ax_,img in zip(axs[:3],[go_img,oldA,oldB]): ax_.imshow(img); ax_.axis('off')
axs[3].axis('off')
axs[3].text(0.5,0.5,'d  BRINP1 RT-qPCR, fetal brain\ne  BRINP1 western blot, fetal brain\n[panels to insert]',ha='center',va='center',fontsize=7,color='0.4',transform=axs[3].transAxes)
for ax_,L in zip(axs[:3],'abc'):
    p=ax_.get_position(); F.text(p.x0-0.005,p.y1-0.01,L,fontweight='bold',fontsize=10,va='top',ha='right')
F.savefig('Fig1_composite_GO.png',dpi=300,bbox_inches='tight')
host.view_image('Fig1_composite_GO.png')

# ---- cell 69 | session 8039902e | 2026-11-03 21:54:47 | env python | status ok

for i,p in enumerate(P):
    if re.search(r'(?i)prolifera|cell.cycle|DNA replication',p.text) and i not in (59,):
        for s in re.split(r'(?<=\.)\s',p.text):
            if re.search(r'(?i)prolifera|cell.cycle',s): print(i,'|',s[:400])
print('---58 tail:',P[58].text[-600:])
print('---44:',P[44].text)

# ---- cell 70 | session 8039902e | 2026-11-03 21:55:32 | env python | status ok

from docx.shared import Inches
import copy
d=Document(host.artifact_path('9eedc050-2b8e-4b3a-b4bf-bd98eac6555f')); P=d.paragraphs
def setp(p,t):
    for r in p.runs[1:]: r._r.getparent().remove(r._r)
    p.runs[0].text=t; p.runs[0].font.highlight_color=WD_COLOR_INDEX.YELLOW
shift=lambda t: re.sub(r'Fig\. 1([a-d])(?:–([a-d]))?', lambda m: 'Fig. 1'+chr(ord(m.group(1))+1)+('–'+chr(ord(m.group(2))+1) if m.group(2) else ''), t)
for i in (0,59,60,238):
    setp(P[i], shift(P[i].text))
t=P[59].text
old_pro=t[t.index('Proliferation genes illustrate'):t.index('Among control-stable genes, one of the most strongly induced')]
new_pro=('To obtain an unbiased overview, we first tested GO biological processes by GSEA restricted to the 10,180 control-stable genes (Fig. 1a; Additional file 13: Table S5). '
 'Of 2,551 GO terms tested, 271 were changed (FDR < 0.05; 45 increased and 226 decreased). Increased terms were dominated by vacuole organization and proton transmembrane transport, which reflect the lysosomal programme described in section 5, and by lipid metabolic processes, whereas decreased terms included DNA replication (NES −1.99), mitotic cell cycle (NES −1.47), cell junction assembly, actin filament-based processes and locomotion (all FDR < 0.01; Fig. 1a). '
 'Classical proliferation markers illustrate why the control-agreement criterion is needed. MKI67, TOP2A, CDK1 and CCNB1 were lower in patient cells than in both control lines, but they also differed between the two control lines (for example, MKI67 was about 1.9-fold higher in control line 2 than in control line 1; Fig. 1c), and the curated cell-cycle module differed between the two control lines as strongly as between patient and control cells (NES −2.15, FDR 0.002 for control line 1 versus control line 2). Only one of its 18 genes was control-stable, so this module could not be tested among control-stable genes, and the control-stable microcephaly (MCPH) genes were not changed as a group (NES −1.25; FDR 0.34; Fig. 1b). '
 'The broader GO terms DNA replication and mitotic cell cycle, however, contain 178 and 499 control-stable genes, and both were decreased (Fig. 1a). The fibroblast transcriptome is therefore compatible with reduced proliferation of patient cells; because the proliferative state of fibroblast cultures also differed between the two control lines, and proliferation was not measured directly, this signal is reported with caution. ')
setp(P[59], t.replace(old_pro,new_pro))
# Methods
setp(P[44], P[44].text.replace('A second GSEA, restricted to the 10,180 genes that did not differ between the two control lines, ranked genes by the mean Wald statistic of the two patient comparisons.',
 'A second GSEA was restricted to the 10,180 control-stable genes, defined as genes with a gene symbol (19,987 genes after keeping, for each symbol, the Ensembl gene with the highest mean expression) for which the two control lines did not differ (padj ≥ 0.05 or not tested, and |log2 fold change| < 0.5) and a Wald statistic was available in both patient comparisons; genes were ranked by the mean Wald statistic of the two patient comparisons.').replace(
 '[Before submission, consider repeating the analysis with fgsea on MSigDB Hallmark, Reactome and GO collections.]',
 'GO biological processes (MSigDB v2026.1.Hs, collection C5 GO:BP, retrieved with msigdbr v26.1.1) were tested with the same restricted preranked GSEA (weighted enrichment score, 10,000 random gene sets of matched size), on the 2,551 terms with 15–500 control-stable genes, with Benjamini–Hochberg correction across all terms. For Fig. 1a, terms with FDR < 0.05 and at least 50 genes were ranked by FDR and then by absolute NES, and redundant terms (Jaccard gene overlap ≥ 0.25 with a higher-ranked term) were removed; the seven top increased and seven top decreased terms are shown, and all results are given in Additional file 13: Table S5.'))
# Discussion
setp(P[129], P[129].text.replace('Proliferation genes were also lower in patient fibroblasts, but they differed to a similar extent between the two control lines, so this difference could not be attributed to RAB3GAP1 deficiency.',
 'Among control-stable genes, GO terms of DNA replication and mitotic cell cycle were also decreased in patient fibroblasts, which is compatible with reduced proliferation; classical proliferation markers, however, differed between the two control lines, and proliferation was not measured directly, so this signal remains to be confirmed.'))
# Legends
L62=P[62].text
newleg=('Figure 1. BRINP1 induction and altered developmental signalling genes in RAB3GAP1-deficient patient fibroblasts, and BRINP1 induction in the WARBM fetal brain. '
 '(a) Preranked GSEA of GO biological processes restricted to the 10,180 control-stable genes, with genes ranked by the mean Wald statistic of the two patient comparisons; the seven top increased (red) and decreased (blue) non-redundant terms with FDR < 0.05 and at least 50 genes are shown (selection rule in Methods; all terms in Additional file 13: Table S5). Bars, NES; numbers, FDR (< 0.01 when below the resolution of 10,000 permutations); in brackets, number of control-stable genes per term. '
 '(b) Preranked GSEA of curated development modules restricted to the same control-stable genes. Bars, NES; numbers, FDR; dark bars, FDR < 0.25; in brackets, number of control-stable genes per module. The proliferation/cell-cycle module could not be tested (1 of 18 genes control-stable), and the positional-identity (HOX) module, which reflects a probable difference in biopsy site, is not shown. '
 '(c) Per-culture expression (log2 normalized counts; bars, median) of genes changed in patient cells without difference between the two control lines (left) and, for comparison, of the proliferation genes MKI67 and TOP2A, which also differ between the control lines and were therefore not interpreted (grey area). Ctrl1, Ctrl2, control lines 1 and 2. ')
rest=L62[L62.index('(c) RT-qPCR'):]
rest=rest.replace('(c) RT-qPCR','(d) RT-qPCR').replace('(d) Representative western blot','(e) Representative western blot').replace('(Fig. 1d)','(Fig. 1e)').replace('For (c–d)','For (d–e)').replace('For (a–b)','For (a–c)').replace('GSEA with 20,000 random gene sets.','GSEA with 20,000 (b) or 10,000 (a) random gene sets.')
setp(P[62], newleg+rest); setp(P[216], newleg+rest)
# image
p61=P[61]
for r in p61.runs: r._r.getparent().remove(r._r)
p61.add_run().add_picture('Fig1_composite_GO.png', width=Inches(6.5))
# Additional file 13
newp=copy.deepcopy(P[238]._p); P[238]._p.addnext(newp)
from docx.text.paragraph import Paragraph
np_=Paragraph(newp,P[238]._parent)
setp(np_,'Additional file 13: Table S5. GO biological process GSEA of patient fibroblasts restricted to control-stable genes (2,551 terms tested; criteria, terms with FDR < 0.05, all terms with leading-edge genes, and terms shown in Fig. 1a).')
d.save('Draft1_v13_BrainCSF_Fig1_GO.docx')
D=Document('Draft1_v13_BrainCSF_Fig1_GO.docx').paragraphs
print(D[59].text[:2200]); print(); print(D[239].text)

# ---- cell 71 | session 8039902e | 2026-11-03 21:55:48 | env python | status ok <-- TARGET

for i in (0,59,60,129,238):
    print(i,[m.group() for m in re.finditer(r'Fig\. 1[a-e](?:–[a-e])?',D[i].text)])
print(D[129].text[D[129].text.find('Among control-stable'):][:400])
shutil.copy('GO_BP_GSEA_control_stable.xlsx','Additional_file_13_Table_S5_GO_BP_GSEA.xlsx')
for f in ['Draft1_v13_BrainCSF_Fig1_GO.docx','Fig1_composite_GO.png','Additional_file_13_Table_S5_GO_BP_GSEA.xlsx']:
    tt=os.path.join(dst,f)
    if not os.path.exists(tt): shutil.copy(f,tt)
