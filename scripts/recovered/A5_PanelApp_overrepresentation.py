# A5: PanelApp neurodevelopmental panels: Fisher over-representation -> neurodevelopmental_panelapp_genes_patient.xlsx
# Recovered verbatim from the Claude Science execution log (project proj_4f2940a7e739).
# Target cell(s): session 07c51fcf cell 197
# Automatic backward slice: only the cells that define names or write files needed by the targets are kept, in execution order.
# Each KERNEL block started from a fresh Python process; run the blocks in order.
# host.artifact_path('<version_id>') works only inside Claude Science; elsewhere replace it with the path to the file listed below.
# Artifact versions referenced:
#   1b34bab7-fd54-4c16-84d3-1ac564ebd825  ->  development_results.xlsx
#   47636919-2186-465c-9c6a-227e1de92e1f  ->  deseq2_Patient_vs_Controle2.csv
#   87fb0f11-91e9-417a-95cc-a9fcdf4f49a4  ->  deseq2_Patient_vs_Controle1.csv
#   8b077e07-172e-438b-b42f-a36d6a84f77c  ->  diffanaresultsannotation_deseq2_Experiment1-normalisation_rawCountMatrix.xlsx
#   ebcf23e8-39b7-47dd-b6dd-1033c63f427a  ->  deseq2_Controle1_vs_Controle2.csv

# ---- cell 14 | session 07c51fcf | 2026-10-29 13:22:47 | figure-style skill helper (auto-injected) | status ok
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

# ============================================================================
# KERNEL c34cef74 (session 07c51fcf, conda env 'rnaseq') -- the cells below ran in one Python process
# ============================================================================

# ---- cell 170 | session 07c51fcf | 2026-11-02 12:12:58 | env rnaseq | status ok
import pandas as pd, numpy as np
R={k:pd.read_csv(host.artifact_path(v)) for k,v in [('P1','87fb0f11-91e9-417a-95cc-a9fcdf4f49a4'),('P2','47636919-2186-465c-9c6a-227e1de92e1f'),('C','ebcf23e8-39b7-47dd-b6dd-1033c63f427a')]}
print(R['P1'].columns.tolist()); print(R['P1'].head(2).T)

# ---- cell 171 | session 07c51fcf | 2026-11-02 12:13:32 | env rnaseq | status ok
from scipy.stats import norm
def bh(p):
    p=np.asarray(p,float); n=np.sum(~np.isnan(p)); o=np.argsort(np.where(np.isnan(p),np.inf,p)); q=np.full_like(p,np.nan)
    ranked=p[o][:n]*n/np.arange(1,n+1); ranked=np.minimum.accumulate(ranked[::-1])[::-1]; q[o[:n]]=np.minimum(ranked,1); return q
M=R['P1'].set_index('Id')[['gene_name','baseMean','log2FoldChange','lfcSE','padj']].join(R['P2'].set_index('Id')[['log2FoldChange','lfcSE','padj']],rsuffix='_2').join(R['C'].set_index('Id')[['log2FoldChange','padj']],rsuffix='_C')
M.columns=['gene','baseMean','l1','se1','q1','l2','se2','q2','lC','qC']
out=[]
for t in [0,0.58,1.0]:
    post=((M.q1<0.05)&(M.q2<0.05)&(np.sign(M.l1)==np.sign(M.l2))&(M.l1.abs()>=t)&(M.l2.abs()>=t))
    # formal greaterAbs test
    qa=[]
    for l,se in [('l1','se1'),('l2','se2')]:
        z=(M[l].abs()-t)/M[se]; p=np.where(z>0, 2*norm.sf(z), 1.0) if t>0 else 2*norm.sf(M[l].abs()/M[se])
        p=np.where(M[se].isna(),np.nan,p); qa.append(bh(p))
    form=((qa[0]<0.05)&(qa[1]<0.05)&(np.sign(M.l1)==np.sign(M.l2)))
    stable=(M.qC>=0.05)&(M.lC.abs()<0.5)
    out.append([t,int(post.sum()),int((post&(M.l1>0)).sum()),int(form.sum()),int((form&stable).sum())])
print(pd.DataFrame(out,columns=['log2FC thr','post-hoc filter (both)','of which up','formal lfcThreshold test (both)','formal & controls agree']).to_string(index=False))
cited=['RAB18','TBC1D20','BRINP1','MKI67','TOP2A','CDK1','CCNB1','JAG1','BMP4','ADGRG1','SEMA3A','RELN','CDH2','PTCH1','PTCH2','HHIP','FOXF1','GLI3','CCP110','CEP97','RAB3IP','TFEB','HEXA','ATP6V1A','LAMP1','CTSD','MCOLN1','SQSTM1','RETREG1','CCPG1','SEC23A','SEC24A','KDELR3','COG5','COG6','COG7','PRKD1','RAB8A','RAB6B','EXPH5','RPH3AL','SYT7','PTPRN','RAB27B','TRIM16','CD63','HMGB1','LGALS3','HMGCS1','HMGCR','INSIG1','DHCR24','FASN','SCD','ACSS2','LPIN1','NPC2','PLIN2','PLIN4','EBP','TM7SF2','HSD17B7','SC5D','CAV1','TMCO4','NBAS','MFHAS1','REEP4','TRIM13']
g=M.drop_duplicates('gene').set_index('gene')
c=g.loc[[x for x in cited if x in g.index],['baseMean','l1','l2','q1','q2','lC']]
c['min_abs']=c[['l1','l2']].abs().min(axis=1)
c['tier']=np.select([c.min_abs>=1,c.min_abs>=0.58],['>=2-fold','1.5-2-fold'],'<1.5-fold')
print(c.sort_values('min_abs')[['l1','l2','q1','q2','tier']].round(3).to_string())

# ---- cell 173 | session 07c51fcf | 2026-11-02 12:17:11 | env rnaseq | status ok
a=host.artifacts(frame_id='07c51fcf-a746-451f-9342-0cc1ad7c4ef3')
L=sorted(a['artifacts'],key=lambda x:x['created_at'],reverse=True)
for x in L[:12]: print(x['created_at'][:19],x['filename'],x.get('is_user_upload'),x['latest_version_id'])
u=host.artifacts(); U=[x for x in u['artifacts'] if x.get('is_user_upload')]
for x in sorted(U,key=lambda x:x['created_at'],reverse=True)[:6]: print('UP',x['created_at'][:19],x['filename'],x['latest_version_id'])

# ---- cell 174 | session 07c51fcf | 2026-11-02 12:18:15 | env rnaseq | status ok
x=pd.read_excel(host.artifact_path('1b34bab7-fd54-4c16-84d3-1ac564ebd825'),sheet_name=None)
for k,v in x.items(): print(k,v.shape, v.columns.tolist()[:12])

# ---- cell 177 | session 07c51fcf | 2026-11-02 12:19:17 | env rnaseq | status ok
xl=pd.ExcelFile(host.artifact_path('8b077e07-172e-438b-b42f-a36d6a84f77c'))
print(xl.sheet_names)
h=pd.read_excel(xl,sheet_name=xl.sheet_names[0],nrows=3); print(h.columns.tolist())
gq=M.drop_duplicates('gene').set_index('gene')
print(gq.loc[['BRINP1','CIT','PCNA','JAG1','BMP4','ADGRG1','SEMA3A','CHRDL1','MKI67'],['baseMean','l1','l2','lC','qC']].round(3))

# ---- cell 178 | session 07c51fcf | 2026-11-02 12:21:12 | env rnaseq | status ok
raw=pd.read_excel(xl,sheet_name='new sheet')
ids=raw['Id']; names=raw['Gene name']
samples={'Ctrl1':['2025-328','2025-331','2025-332'],'Ctrl2':['2025-338','2025-341','2025-342'],'Patient':['2025-335','2025-336','2025-337']}
cnt=pd.DataFrame({s:raw[s+'a']+raw[s+'b'] for grp in samples.values() for s in grp}); cnt.index=ids
cnt=cnt[cnt.sum(axis=1)>=10]
lg=np.log(cnt.replace(0,np.nan)); geo=lg.mean(axis=1); ok_=geo.notna()
sf=np.exp((lg[ok_].sub(geo[ok_],axis=0)).median()); norm_=cnt/sf
sym=pd.Series(names.values,index=ids).reindex(norm_.index)
NC=norm_.copy(); NC.index=sym.values
print(sf.round(3).to_dict())
print(NC.loc[['BRINP1','MKI67']].round(0))

# ---- cell 179 | session 07c51fcf | 2026-11-02 12:21:41 | env rnaseq | status error
# NOTE: this cell stopped with an error; only the lines before the failing statement ran (they define names used later).
import matplotlib.pyplot as plt, matplotlib as mpl
apply_figure_style(sizes=(9,8,7))
cs=x['GSEA_control_stable'].copy()
cs=cs[~cs.module.str.contains('HOX')].sort_values('NES')
COL={'Ctrl1':'#56B4E9','Ctrl2':'#0072B2','Patient':'#D55E00'}
fig=plt.figure(figsize=(7.4,3.9))
gsp=fig.add_gridspec(1,2,width_ratios=[1,1.55],wspace=0.75)
ax=fig.add_subplot(gsp[0])
yy=np.arange(len(cs))
cols=['#333333' if q<0.25 else '#BBBBBB' for q in cs.FDR]
ax.barh(yy,cs.NES,color=cols,height=0.7)
ax.set_yticks(yy); ax.set_yticklabels([f"{m} ({n})" for m,n in zip(cs.module,cs.n_control_stable_genes)],fontsize=6.5)
ax.axvline(0,c='k',lw=0.7); ax.set_xlabel('NES, patient vs both controls\n(control-stable genes only)')
for yv,(nes,q) in zip(yy,zip(cs.NES,cs.FDR)):
    ax.text(nes+(0.06 if nes>0 else -0.06),yv,f"{q:.2f}",va='center',ha='left' if nes>0 else 'right',fontsize=5.5,color='0.25')
ax.set_xlim(-2.3,2.1); ax.margins(y=0.02)
ax.set_title('No development module changes\nwhen controls must agree',loc='left',fontsize=8)
ax.text(-2.3,-1.9,'Not testable: proliferation / cell cycle (1 of 18 genes control-stable)\nNumbers at bars: FDR; dark bars FDR < 0.25; HOX confound module not shown',fontsize=5.5,va='top',color='0.3',transform=ax.transData)
# panel b
genes_ok=['BRINP1','JAG1','BMP4','ADGRG1','SEMA3A','CIT']; genes_bad=['MKI67','TOP2A']
G2=genes_ok+genes_bad
ax2=fig.add_subplot(gsp[1])
rng=np.random.default_rng(1)
for i,gname in enumerate(G2):
    v=np.log2(NC.loc[gname]+1)
    if isinstance(v,pd.DataFrame): v=v.iloc[0]
    for j,(grp,ss) in enumerate(samples.items()):
        xs=i+(j-1)*0.25+rng.uniform(-0.04,0.04,3)
        ax2.scatter(xs,v[ss].values,s=14,c=COL[grp],lw=0.3,edgecolor='k',zorder=3,label=grp if i==0 else None)
        ax2.plot([i+(j-1)*0.25-0.09,i+(j-1)*0.25+0.09],[v[ss].median()]*2,c='k',lw=0.8,zorder=4)
ax2.axvspan(len(genes_ok)-0.5,len(G2)-0.5,color='0.92',zorder=0)
ax2.set_xticks(range(len(G2))); ax2.set_xticklabels(G2,fontstyle='italic',rotation=45,ha='right')
ax2.set_ylabel('log₂ normalized counts')
ax2.set_xlim(-0.6,len(G2)-0.4)
yl=ax2.get_ylim(); ax2.set_ylim(yl[0],yl[1]+1.2)
ax2.text((len(genes_ok)-1)/2,yl[1]+0.7,'controls agree',ha='center',fontsize=6.5)
ax2.text(len(genes_ok)+0.5,yl[1]+0.7,'controls differ\n(not interpreted)',ha='center',fontsize=6.5,va='center')
ax2.legend(frameon=False,fontsize=6.5,loc='lower left',handletextpad=0.1)
ax2.set_title('Patient-specific genes vs genes\nthat differ between control lines',loc='left',fontsize=8)
panel_letter(ax,'a'); panel_letter(ax2,'b')
fig.savefig('ms/fig/fig1ab_control_stable.png',dpi=300,bbox_inches='tight'); fig.savefig('ms/fig/fig1ab_control_stable.svg',bbox_inches='tight')
host.view_image('ms/fig/fig1ab_control_stable.png')

# ---- cell 180 | session 07c51fcf | 2026-11-02 12:22:09 | env rnaseq | status ok
apply_figure_style(sizes=(8,7,6))
cs=x['GSEA_control_stable'].copy(); cs=cs[~cs.module.str.contains('HOX')].sort_values('NES')
COL={'Ctrl1':'#56B4E9','Ctrl2':'#0072B2','Patient':'#D55E00'}
fig=plt.figure(figsize=(7.4,3.9)); gsp=fig.add_gridspec(1,2,width_ratios=[1,1.45],wspace=0.95)
ax=fig.add_subplot(gsp[0]); yy=np.arange(len(cs))
ax.barh(yy,cs.NES,color=['#333333' if q<0.25 else '#BBBBBB' for q in cs.FDR],height=0.7)
ax.set_yticks(yy); ax.set_yticklabels([f"{m} ({n})" for m,n in zip(cs.module,cs.n_control_stable_genes)])
ax.axvline(0,c='k',lw=0.7); ax.set_xlabel('NES, patient vs both controls\n(control-stable genes only)')
for yv,nes,q in zip(yy,cs.NES,cs.FDR):
    ax.text(nes+(0.06 if nes>0 else -0.06),yv,f"{q:.2f}",va='center',ha='left' if nes>0 else 'right',fontsize=6,color='0.3')
ax.set_xlim(-2.4,2.2); ax.set_ylim(-0.7,len(cs)-0.3)
ax.set_title('No development module reaches FDR < 0.05\nwhen controls must agree',loc='left')
ax2=fig.add_subplot(gsp[1]); rng=np.random.default_rng(1)
genes_ok=['BRINP1','JAG1','BMP4','ADGRG1','SEMA3A','CIT']; genes_bad=['MKI67','TOP2A']; G2=genes_ok+genes_bad
for i,gname in enumerate(G2):
    v=np.log2(NC.loc[gname]+1); v=v.iloc[0] if isinstance(v,pd.DataFrame) else v
    for j,(grp,ss) in enumerate(samples.items()):
        c0=i+(j-1)*0.26
        ax2.scatter(c0+rng.uniform(-0.04,0.04,3),v[ss].values,s=13,c=COL[grp],lw=0.3,edgecolor='k',zorder=3,label=grp if i==0 else None)
        ax2.plot([c0-0.09,c0+0.09],[v[ss].median()]*2,c='k',lw=0.8,zorder=4)
ax2.axvspan(len(genes_ok)-0.5,len(G2)-0.4,color='0.92',zorder=0)
ax2.set_xticks(range(len(G2))); ax2.set_xticklabels(G2,fontstyle='italic',rotation=45,ha='right')
ax2.set_ylabel('log₂ normalized counts'); ax2.set_xlim(-0.6,len(G2)-0.4)
lo,hi=ax2.get_ylim(); ax2.set_ylim(lo,hi+1.6)
ax2.text((len(genes_ok)-1)/2,hi+0.9,'controls agree',ha='center',fontsize=7)
ax2.text(len(genes_ok)+0.5,hi+0.9,'controls differ\n(not interpreted)',ha='center',va='center',fontsize=7)
ax2.legend(frameon=False,fontsize=7,loc='lower left',handletextpad=0.1,borderaxespad=0.2)
ax2.set_title('Genes changed in patient cells only\nwhere the two control lines agree',loc='left')
panel_letter(ax,'a'); panel_letter(ax2,'b')
fig.savefig('ms/fig/fig1ab_control_stable.png',dpi=300,bbox_inches='tight'); fig.savefig('ms/fig/fig1ab_control_stable.svg',bbox_inches='tight')
r_=fig.canvas.get_renderer(); T_=[(t,t.get_window_extent(r_)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
print([(a.get_text()[:20],b.get_text()[:20]) for i,(a,ba) in enumerate(T_) for b,bb in T_[i+1:] if ba.overlaps(bb)])

# ---- cell 183 | session 07c51fcf | 2026-11-02 12:23:34 | env rnaseq | status ok
import os, re, copy, shutil
from docx import Document
from docx.shared import Pt, Cm
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
from docx.text.paragraph import Paragraph
def _hl(r,color):
    rp=r.find(qn('w:rPr'))
    if rp is None: rp=OxmlElement('w:rPr'); r.insert(0,rp)
    h=rp.find(qn('w:highlight'))
    if h is None: h=OxmlElement('w:highlight'); rp.append(h)
    h.set(qn('w:val'),color)
def replace(par,old,new,hl=True):
    ts=list(par._element.iter(qn('w:t'))); full=''.join(t.text or '' for t in ts)
    s=full.find(old)
    if s<0: return False
    e=s+len(old); pos=0; first=True
    for t in ts:
        tx=t.text or ''; a,b=pos,pos+len(tx); pos=b
        if b<=s or a>=e: continue
        ls,le=max(s,a)-a,min(e,b)-a
        if first:
            t.text=tx[:ls]+new+tx[le:]; t.set('{http://www.w3.org/XML/1998/namespace}space','preserve'); first=False
            if hl and new: _hl(t.getparent(),'yellow')
        else: t.text=tx[:ls]+tx[le:]
    return True
def mkrun(text,size,italic=False,color='yellow',bold=False):
    r=OxmlElement('w:r'); rp=OxmlElement('w:rPr'); f=OxmlElement('w:rFonts')
    for k in ['ascii','hAnsi','cs']: f.set(qn('w:'+k),'Times New Roman')
    rp.append(f)
    if bold: rp.append(OxmlElement('w:b'))
    if italic: rp.append(OxmlElement('w:i'))
    sz=OxmlElement('w:sz'); sz.set(qn('w:val'),str(int(size*2))); rp.append(sz)
    h=OxmlElement('w:highlight'); h.set(qn('w:val'),color); rp.append(h)
    r.append(rp); t=OxmlElement('w:t'); t.text=text; t.set('{http://www.w3.org/XML/1998/namespace}space','preserve'); r.append(t); return r
def fill(el,text,size=12,bold=False):
    for tok in re.split(r'(\[\[.*?\]\]|\*[^*]+\*)',text):
        if not tok: continue
        if tok.startswith('[['): el.append(mkrun('['+tok[2:-2]+']',size,color='cyan',bold=bold))
        elif tok.startswith('*'): el.append(mkrun(tok[1:-1],size,italic=True,bold=bold))
        else: el.append(mkrun(tok,size,bold=bold))
def set_text(par,text,size=12,bold=False):
    for r in list(par._element):
        if r.tag!=qn('w:pPr'): par._element.remove(r)
    fill(par._element,text,size,bold)
def append(par,text,size=12): fill(par._element,text,size)
X=Document('ms/Draft1_v7_BrainCSF_RAB18_no_overfit.docx')
def fx(prefix):
    for p in X.paragraphs:
        if p.text.strip().startswith(prefix): return p
    raise KeyError(prefix)
for i,p in enumerate(X.paragraphs):
    t=p.text
    hits=[m.start() for m in re.finditer(r'prolifer|MKI67|RELN|Figure 1\.',t,re.I)]
    if hits: print(i,'|',' ... '.join(t[max(0,h-120):h+160] for h in hits[:3]),'\n')

# ---- cell 192 | session 07c51fcf | 2026-11-02 12:28:59 | env rnaseq | status ok
import requests, json
def get(url):
    out=[]; 
    while url:
        r=requests.get(url,timeout=60); r.raise_for_status(); j=r.json(); out+=j['results']; url=j.get('next')
    return out
pans=[]
for q in ['intellectual disability','microcephaly','cortical development','hydrocephalus','autism','epilepsy','cerebral malformation','cataract']:
    for p in get('https://panelapp.genomicsengland.co.uk/api/v1/panels/?search='+requests.utils.quote(q)):
        pans.append((p['id'],p['name'],p['version'],p['stats']['number_of_genes']))
pans=sorted(set(pans)); 
for p in pans: print(p)

# ---- cell 194 | session 07c51fcf | 2026-11-02 12:29:30 | env rnaseq | status ok
sel={285:'Intellectual disability',162:'Severe microcephaly',96:'Malformations of cortical development',491:'Cerebral malformation',179:'Hydrocephalus',402:'Early onset or syndromic epilepsy',230:'Congenital cataracts'}
PG={}
for pid,nm in sel.items():
    j=requests.get(f'https://panelapp.genomicsengland.co.uk/api/v1/panels/{pid}/',timeout=120).json()
    genes=[(g['gene_data']['gene_symbol'],g['confidence_level']) for g in j['genes']]
    PG[nm]={'version':j['version'],'green':sorted({s for s,c in genes if str(c)=='3'})}
    print(nm,j['version'],len(genes),'green',len(PG[nm]['green']))
json.dump(PG,open('ms/panelapp_green_panels.json','w'))

# ---- cell 195 | session 07c51fcf | 2026-11-02 12:29:53 | env rnaseq | status ok
from scipy.stats import fisher_exact
D=M.copy(); D['stable']=((D.qC>=0.05)|D.qC.isna())&(D.lC.abs()<0.5)
D['chg']=(D.q1<0.05)&(D.q2<0.05)&(np.sign(D.l1)==np.sign(D.l2))
D['big']=D.chg&D.stable&(D[['l1','l2']].abs().min(axis=1)>=0.58)&(D.baseMean>=50)
expr=D[(D.baseMean>=50)&D.stable]   # testable background: expressed, control-stable
rows=[];hits={}
for nm,v in PG.items():
    s=set(v['green']); inn=expr.gene.isin(s)
    a=int((inn&expr.big).sum()); b=int((inn&~expr.big).sum()); c=int((~inn&expr.big).sum()); d=int((~inn&~expr.big).sum())
    OR,p=fisher_exact([[a,b],[c,d]])
    rows.append([nm,len(s),int(D.gene.isin(s).sum()),int(inn.sum()),a,round(a/(a+b)*100,1),round(c/(c+d)*100,1),round(OR,2),p])
    hits[nm]=expr[inn&expr.big]
T=pd.DataFrame(rows,columns=['panel','green_genes','in_data','expressed_control_stable','changed_>=1.5x','%changed','%background','OR','p'])
T['FDR']=np.minimum(1,T.p*len(T)/T.p.rank()); print(T.round(4).to_string(index=False))
U=pd.concat([h.assign(panel=nm) for nm,h in hits.items()]).groupby('gene').agg(panels=('panel',lambda s:'; '.join(sorted(set(s)))),baseMean=('baseMean','first'),l1=('l1','first'),l2=('l2','first'),lC=('lC','first'))
U['mean_lfc']=(U.l1+U.l2)/2; U=U.sort_values('mean_lfc')
print(len(U),'unique genes; up',(U.mean_lfc>0).sum(),'down',(U.mean_lfc<0).sum())

# ---- cell 196 | session 07c51fcf | 2026-11-02 12:30:06 | env rnaseq | status ok
pd.set_option('display.max_colwidth',80)
short={'Intellectual disability':'ID','Severe microcephaly':'MIC','Malformations of cortical development':'MCD','Cerebral malformation':'CM','Hydrocephalus':'HYD','Early onset or syndromic epilepsy':'EPI','Congenital cataracts':'CAT'}
U['panels']=U.panels.apply(lambda s:','.join(short[x.strip()] for x in s.split(';')))
print(U[['panels','baseMean','l1','l2','lC']].round(2).to_string())

# ---- cell 197 | session 07c51fcf | 2026-11-02 12:30:25 | env rnaseq | status ok <-- TARGET
out_x='ms/neurodevelopmental_panelapp_genes_patient.xlsx'
with pd.ExcelWriter(out_x) as w:
    pd.DataFrame({'item':['Source','Panels (version)','Gene class','Patient change','Control agreement','Expression filter','Enrichment test'],
      'definition':['Genomics England PanelApp, downloaded 2026-11-02','; '.join(f"{k} (v{v['version']})" for k,v in PG.items()),'Green (diagnostic-grade) genes only',
      'padj<0.05 vs Ctrl1 and vs Ctrl2, same direction, |log2FC| >= 0.58 (1.5-fold) in both','Ctrl1 vs Ctrl2 padj >= 0.05 (or NA) and |log2FC| < 0.5','baseMean >= 50',
      'Fisher exact test vs all expressed control-stable genes']}).to_excel(w,'criteria',index=False)
    T.to_excel(w,'panel_enrichment',index=False)
    U.rename(columns={'l1':'log2FC_vs_Ctrl1','l2':'log2FC_vs_Ctrl2','lC':'log2FC_Ctrl1_vs_Ctrl2'}).reset_index().to_excel(w,'altered_NDD_genes',index=False)
print('saved')
