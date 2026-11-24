# A3: Hand-curated module GSEA (random gene sets) -> metabolic_modules/metabolic_control_stable/trafficking/development_results.xlsx, secretion_modes_gsea.csv
# Recovered verbatim from the Claude Science execution log (project proj_4f2940a7e739).
# Target cell(s): session 07c51fcf cell 20, session 07c51fcf cell 29, session 07c51fcf cell 58, session 07c51fcf cell 65, session 07c51fcf cell 116
# Automatic backward slice: only the cells that define names or write files needed by the targets are kept, in execution order.
# Each KERNEL block started from a fresh Python process; run the blocks in order.
# host.artifact_path('<version_id>') works only inside Claude Science; elsewhere replace it with the path to the file listed below.
# Artifact versions referenced:
#   405cc89d-b981-4995-91a0-7ad6a110ab31  ->  Truchon-et-al_261029.docx
#   47636919-2186-465c-9c6a-227e1de92e1f  ->  deseq2_Patient_vs_Controle2.csv
#   87fb0f11-91e9-417a-95cc-a9fcdf4f49a4  ->  deseq2_Patient_vs_Controle1.csv
#   8b077e07-172e-438b-b42f-a36d6a84f77c  ->  diffanaresultsannotation_deseq2_Experiment1-normalisation_rawCountMatrix.xlsx
#   ebcf23e8-39b7-47dd-b6dd-1033c63f427a  ->  deseq2_Controle1_vs_Controle2.csv

# ============================================================================
# KERNEL daacadc6 (session 07c51fcf, conda env 'rnaseq') -- the cells below ran in one Python process
# ============================================================================

# ---- cell 3 | session 07c51fcf | 2026-10-29 13:00:24 | env rnaseq | status ok
import pandas as pd, numpy as np, os
os.makedirs('meta', exist_ok=True)
p1 = pd.read_csv(host.artifact_path('87fb0f11-91e9-417a-95cc-a9fcdf4f49a4'))
p2 = pd.read_csv(host.artifact_path('47636919-2186-465c-9c6a-227e1de92e1f'))
cc = pd.read_csv(host.artifact_path('ebcf23e8-39b7-47dd-b6dd-1033c63f427a'))
for d in (p1,p2,cc): print(d.shape, list(d.columns)[:12])
xl = pd.ExcelFile(host.artifact_path('8b077e07-172e-438b-b42f-a36d6a84f77c'))
print(xl.sheet_names)
cm = xl.parse(xl.sheet_names[0], nrows=3); print(cm.columns.tolist())
# gene set availability test
import gseapy
try:
    lib = gseapy.get_library_name(organism='Human'); print('enrichr ok', len(lib))
except Exception as e: print('enrichr fail', repr(e)[:200])
try:
    from gseapy import Msigdb
    m = Msigdb(); gmt = m.get_gmt(category='h.all', dbver='2024.1.Hs'); print('msigdb ok', len(gmt))
except Exception as e: print('msigdb fail', repr(e)[:200])

# ---- cell 4 | session 07c51fcf | 2026-10-29 13:02:56 | env rnaseq | status ok
import re
raw = xl.parse(xl.sheet_names[0])
samples = [c for c in raw.columns if re.match(r'2025-\d+[ab]$', str(c))]
cnt = raw.set_index('Id')[samples]
bio = sorted(set(s[:-1] for s in samples))
cnt = pd.DataFrame({b: cnt[b+'a']+cnt[b+'b'] for b in bio})
grp = {'2025-328':'Controle1','2025-331':'Controle1','2025-332':'Controle1',
       '2025-335':'Patient','2025-336':'Patient','2025-337':'Patient',
       '2025-338':'Controle2','2025-341':'Controle2','2025-342':'Controle2'}
order = ['2025-328','2025-331','2025-332','2025-338','2025-341','2025-342','2025-335','2025-336','2025-337']
cnt = cnt[order]; cnt = cnt[cnt.sum(1)>=10]
lg = np.log(cnt.replace(0,np.nan)); ref = lg.mean(1).dropna()
sf = np.exp((lg.loc[ref.index].sub(ref,axis=0)).median()); print(sf.round(3).to_dict())
norm = cnt/sf; logn = np.log2(norm+1)
name = raw.set_index('Id')['Gene name'].reindex(logn.index)
name2 = p1.set_index('Id')['gene_name']
name = name.fillna(name2.reindex(logn.index))
logn_g = logn[name.notna()].copy(); logn_g.index = name[name.notna()]
logn_g = logn_g.groupby(level=0).mean()
print(logn_g.shape)
allg = set(logn_g.index)
# pattern sets
CI = sorted(g for g in allg if re.match(r'^NDUF(A|B|S|V|C)\d+$',g) and g not in ('NDUFA4L2','NDUFA4'))
CIII = sorted(g for g in allg if re.match(r'^UQCR',g))+['CYC1']
CIV = sorted(g for g in allg if re.match(r'^COX(4I1|5A|5B|6A1|6B1|6C|7A2|7B|7C|8A)$',g))
CV = sorted(g for g in allg if re.match(r'^ATP5',g) and g!='ATP5IF1')
mt = sorted(g for g in allg if g.startswith('MT-') and not re.match(r'MT-(T|R)',g))
print(len(CI),len(CIII),CIV,CV,mt)

# ---- cell 5 | session 07c51fcf | 2026-10-29 13:03:09 | env rnaseq | status ok
pseudo = lambda g: re.search(r'P\d+$',g) or '-' in g or g.endswith('L')
CI=[g for g in CI if not pseudo(g)]; CIII=[g for g in CIII if not pseudo(g)]; CV=[g for g in CV if not pseudo(g)]
print(CI); print(CIII); print(CV)

# ---- cell 6 | session 07c51fcf | 2026-10-29 13:03:33 | env rnaseq | status ok
S = {
# ---- Energy metabolism
'Glucose uptake (GLUT)': ['SLC2A1','SLC2A3','SLC2A10','SLC2A12'],
'Glycolysis': ['HK1','HK2','GPI','PFKL','PFKM','PFKP','ALDOA','ALDOC','TPI1','GAPDH','PGK1','PGAM1','ENO1','ENO2','PKM'],
'Glycolytic regulators (PFKFB)': ['PFKFB2','PFKFB3','PFKFB4','TIGAR'],
'Lactate production/export': ['LDHA','LDHB','SLC16A1','SLC16A3','SLC16A4','BSG'],
'PDH complex': ['PDHA1','PDHB','DLAT','DLD','PDHX','PDP1','PDP2'],
'PDH kinases (PDK)': ['PDK1','PDK2','PDK3','PDK4'],
'Pentose phosphate pathway': ['G6PD','PGLS','PGD','RPIA','RPE','TKT','TALDO1'],
'TCA cycle': ['CS','ACO2','IDH2','IDH3A','IDH3B','IDH3G','OGDH','DLST','SUCLG1','SUCLG2','SUCLA2','FH','MDH2'],
'Glutaminolysis/anaplerosis': ['GLS','GLUD1','GOT2','GPT2','PC','SLC1A5','SLC38A2','PCK2'],
'OXPHOS CI (NDUF)': CI,
'OXPHOS CII (SDH)': ['SDHA','SDHB','SDHC','SDHD'],
'OXPHOS CIII (UQCR)': CIII,
'OXPHOS CIV (COX)': CIV,
'OXPHOS CV (ATP synthase)': CV,
'mtDNA-encoded OXPHOS': mt,
'Mito biogenesis (PGC1/TFAM)': ['PPARGC1A','PPARGC1B','NRF1','TFAM','ESRRA','TFB2M','POLG','POLRMT','TFB1M'],
'Creatine/ATP buffering': ['CKB','CKMT2','CKMT1A','AK1','AK2','AK4'],
# ---- Lipid metabolism
'FA uptake/transport': ['CD36','LPL','FABP3','FABP4','FABP5','SLC27A1','SLC27A3','SLC27A4'],
'De novo lipogenesis': ['ACLY','ACACA','FASN','ACSS2','ME1','MLXIPL','SREBF1'],
'FA elongation/desaturation': ['SCD','SCD5','FADS1','FADS2','ELOVL1','ELOVL5','ELOVL6','ELOVL7'],
'Mito FA beta-oxidation': ['CPT1A','CPT1C','CPT2','SLC25A20','ACADVL','ACADL','ACADM','ACADS','HADHA','HADHB','HADH','ECHS1','ETFA','ETFB','ETFDH','ACAA2','DECR1'],
'Peroxisomal beta-oxidation': ['ACOX1','ACOX3','EHHADH','HSD17B4','ACAA1','ABCD1','ABCD3','SCP2'],
'Cholesterol biosynthesis': ['HMGCS1','HMGCR','MVK','PMVK','MVD','IDI1','FDPS','FDFT1','SQLE','LSS','CYP51A1','MSMO1','NSDHL','HSD17B7','EBP','SC5D','DHCR7','DHCR24','TM7SF2'],
'Cholesterol uptake (SREBP2)': ['LDLR','SREBF2','INSIG1','PCSK9','NPC1','NPC2','STARD4','LRP1'],
'Cholesterol efflux (LXR)': ['ABCA1','ABCG1','NR1H2','NR1H3','APOE','MYLIP','SOAT1'],
'TG synthesis': ['GPAM','GPAT3','GPAT4','AGPAT1','AGPAT2','AGPAT3','LPIN1','LPIN2','DGAT1','DGAT2','MOGAT2'],
'Lipid droplets': ['PLIN2','PLIN3','PLIN4','PLIN5','CIDEC','CIDEA'],
'Lipolysis': ['PNPLA2','LIPE','MGLL','ABHD5'],
'Phospholipid synthesis': ['CHKA','CHKB','PCYT1A','PCYT1B','CHPT1','CEPT1','ETNK1','PCYT2','PTDSS1','PTDSS2','PISD','PEMT','LPCAT1','LPCAT3','CDS1','CDS2','CDIPT'],
'Sphingolipid/ceramide': ['SPTLC1','SPTLC2','KDSR','CERS2','CERS5','CERS6','DEGS1','UGCG','SGMS1','SGMS2','ASAH1','SMPD1','SPHK1','SPHK2','SGPL1'],
'Eicosanoids/prostaglandins': ['PLA2G4A','PTGS1','PTGS2','PTGES','PTGES2','PTGIS','PTGDS','HPGD','ALOX5AP'],
'Lipid TFs/sensors (PPAR)': ['PPARA','PPARD','PPARG','RXRA','NR1H3'],
}
cat = {k:('Energy' if i<17 else 'Lipid') for i,k in enumerate(S)}
for k,v in S.items():
    miss=[g for g in v if g not in allg]
    S[k]=[g for g in v if g in allg]
    if miss: print(k,'missing',miss)
print({k:len(v) for k,v in S.items()})

# ---- cell 11 | session 07c51fcf | 2026-10-29 13:21:55 | env rnaseq | status cancelled
# NOTE: this cell was cancelled while running; the definitions at its top had already executed.
import gseapy as gp, warnings; warnings.filterwarnings('ignore')
def rnk(df):
    d = df.dropna(subset=['stat','gene_name'])
    d = d.loc[d.groupby('gene_name')['stat'].apply(lambda s: s.abs().idxmax())]
    return d.set_index('gene_name')['stat'].sort_values(ascending=False)
contr = {'Patient vs Controle1':p1,'Patient vs Controle2':p2,'Controle1 vs Controle2':cc}
res={}
for k,d in contr.items():
    r = gp.prerank(rnk=rnk(d), gene_sets=S, min_size=4, max_size=500, permutation_num=10000, seed=1, threads=8, outdir=None, verbose=False)
    t = r.res2d[['Term','NES','NOM p-val','FDR q-val','Lead_genes']].copy()
    t['contrast']=k; res[k]=t
gs = pd.concat(res.values())
gs[['NES','NOM p-val','FDR q-val']] = gs[['NES','NOM p-val','FDR q-val']].astype(float)
W = gs.pivot(index='Term',columns='contrast',values='NES')
Q = gs.pivot(index='Term',columns='contrast',values='FDR q-val')
tab = W.round(2).astype(str)+' ('+Q.round(3).astype(str)+')'
tab = tab.reindex([k for k in S if k in tab.index])
pd.set_option('display.width',250); print(tab.to_string())

# ---- cell 13 | session 07c51fcf | 2026-10-29 13:22:38 | env rnaseq | status ok
rng = np.random.default_rng(1)
def es_from_pos(pos, w, N):
    # pos: (B,n) sorted 0-based positions, w: |r| at those positions
    n = pos.shape[1]
    cw = np.cumsum(w,1); W = cw[:,-1:]
    j = np.arange(1,n+1)
    miss = (pos - j + 1)/(N-n)
    after = cw/W - miss
    before = (cw - w)/W - miss
    mx = after.max(1); mn = before.min(1)
    return np.where(np.abs(mx)>=np.abs(mn), mx, mn)
def gsea(r, sets, B=20000):
    r = r.sort_values(ascending=False); genes = r.index; N=len(r); a = np.abs(r.values)
    gidx = pd.Series(np.arange(N), index=genes)
    out=[]; nullcache={}
    for k,v in sets.items():
        v=[g for g in v if g in gidx.index]; n=len(v)
        if n<4: continue
        pos = np.sort(gidx[v].values)[None,:]
        es = es_from_pos(pos, a[pos], N)[0]
        if n not in nullcache:
            P = rng.integers(0,N,(int(B*1.1),n)); P.sort(1)
            ok = (np.diff(P,1)>0).all(1); P=P[ok][:B]
            nullcache[n]=es_from_pos(P, a[P], N)
        nu = nullcache[n]
        if es>=0: p=(np.sum(nu>=es)+1)/(np.sum(nu>=0)+1); nes=es/nu[nu>=0].mean()
        else: p=(np.sum(nu<=es)+1)/(np.sum(nu<0)+1); nes=-es/nu[nu<0].mean()
        # leading edge
        rr = r[v].sort_values(ascending=(es<0))
        out.append(dict(Term=k, size=n, ES=es, NES=nes, pval=p))
    o=pd.DataFrame(out)
    from scipy.stats import false_discovery_control
    o['FDR']=false_discovery_control(o.pval.values); return o
res={}
for k,d in contr.items():
    t=gsea(rnk(d),S); t['contrast']=k; res[k]=t
gs=pd.concat(res.values())
W=gs.pivot(index='Term',columns='contrast',values='NES').reindex(list(S))
Q=gs.pivot(index='Term',columns='contrast',values='FDR').reindex(list(S))
cols=['Patient vs Controle1','Patient vs Controle2','Controle1 vs Controle2']
tab=(W[cols].round(2).astype(str)+' ('+Q[cols].round(3).astype(str)+')')
print(tab.to_string())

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

# ---- cell 15 | session 07c51fcf | 2026-10-29 13:23:09 | env rnaseq | status ok
def bygene(d):
    d=d.dropna(subset=['gene_name']); d=d.loc[d.groupby('gene_name')['baseMean'].idxmax()]
    return d.set_index('gene_name')
g1,g2,g3=bygene(p1),bygene(p2),bygene(cc)
rows=[]
for k,v in S.items():
    for g in v:
        r=dict(module=k, category=cat[k], gene=g)
        for lab,d in [('PvsC1',g1),('PvsC2',g2),('C1vsC2',g3)]:
            r[f'log2FC_{lab}']=d.log2FoldChange.get(g,np.nan); r[f'padj_{lab}']=d.padj.get(g,np.nan)
        r['baseMean']=g1.baseMean.get(g,np.nan)
        rows.append(r)
GT=pd.DataFrame(rows)
sig=lambda c: GT[f'padj_{c}']<0.05
GT['patient_specific']=np.where(sig('PvsC1')&sig('PvsC2')&(np.sign(GT.log2FC_PvsC1)==np.sign(GT.log2FC_PvsC2)),
                                np.where(GT.log2FC_PvsC1>0,'up_in_patient','down_in_patient'),'')
summ=GT.groupby('module').agg(n=('gene','size'),up=('patient_specific',lambda s:(s=='up_in_patient').sum()),
                              down=('patient_specific',lambda s:(s=='down_in_patient').sum())).reindex(list(S))
print(summ.to_string())
print(GT[GT.module.isin(['Cholesterol biosynthesis','De novo lipogenesis','FA elongation/desaturation','Cholesterol uptake (SREBP2)','Eicosanoids/prostaglandins','Lipid droplets'])][['module','gene','baseMean','log2FC_PvsC1','log2FC_PvsC2','log2FC_C1vsC2','patient_specific']].round(2).to_string())

# ---- cell 16 | session 07c51fcf | 2026-10-29 13:24:01 | env rnaseq | status ok
import matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
apply_figure_style(sizes=(8,7,6))
terms=list(S); ny=len(terms)
Z = logn_g.sub(logn_g.mean(1),axis=0).div(logn_g.std(1)+1e-9,axis=0)
MS = pd.DataFrame({k:Z.loc[v].mean() for k,v in S.items()}).T  # modules x samples
fig,(a1,a2)=plt.subplots(1,2,figsize=(7.2,7.4),gridspec_kw=dict(width_ratios=[1,1.35],wspace=0.05),sharey=True)
y=np.arange(ny)[::-1]; ymap=dict(zip(terms,y))
nmax=2.5; cm=plt.get_cmap('RdBu_r'); nrm=TwoSlopeNorm(0,-nmax,nmax)
for xi,c in enumerate(cols):
    for t in terms:
        nes=W.loc[t,c]; q=Q.loc[t,c]
        s=20+60*min(-np.log10(q),3)/3
        a1.scatter(xi,ymap[t],s=s,c=[cm(nrm(nes))],edgecolors='k' if q<0.05 else '0.6',linewidths=1.2 if q<0.05 else 0.4,zorder=3)
a1.set_xticks(range(3)); a1.set_xticklabels(['Patient\nvs Ctrl1','Patient\nvs Ctrl2','Ctrl1\nvs Ctrl2'])
a1.set_yticks(y); a1.set_yticklabels(terms); a1.set_xlim(-0.6,2.6); a1.set_ylim(-0.8,ny-0.2)
nE=sum(1 for t in terms if cat[t]=='Energy')
for a in (a1,a2): a.axhline(ny-nE-0.5,color='0.5',lw=0.6,ls='--')
a1.axvline(1.5,color='0.8',lw=0.6)
a1.set_title('Lipid synthesis is the only block enriched\nagainst both control lines',loc='left')
a1.text(2.55,ny-0.6,'Energy',ha='right',va='top',color='0.35',fontsize=7); a1.text(2.55,ny-nE-0.8,'Lipid',ha='right',va='top',color='0.35',fontsize=7)
for qv,lab in [(0.5,'0.5'),(0.05,'0.05'),(0.001,'≤0.001')]:
    a1.scatter([],[],s=20+60*min(-np.log10(qv),3)/3,c='w',edgecolors='k' if qv<=0.05 else '0.6',label=f'FDR {lab}')
a1.legend(loc='upper center',bbox_to_anchor=(0.5,-0.07),ncol=3,frameon=False,fontsize=6,handletextpad=0.2,columnspacing=0.6)
# heatmap
mv=1.5; im=a2.imshow(MS.loc[terms].values,aspect='auto',cmap='RdBu_r',norm=TwoSlopeNorm(0,-mv,mv),extent=(-0.5,8.5,-0.5,ny-0.5))
a2.set_xticks(range(9)); a2.set_xticklabels([s[-3:] for s in order],rotation=90)
for xb in (2.5,5.5): a2.axvline(xb,color='k',lw=0.8)
for i,g in enumerate(['Controle1','Controle2','Patient']): a2.text(1+3*i,ny-0.3,g,ha='center',va='bottom',fontsize=7)
a2.set_title('Per-sample module score (mean gene z-score)',loc='left',pad=14)
a2.tick_params(axis='y',left=False)
cax1=fig.add_axes([0.13,0.005,0.25,0.012]); cb=fig.colorbar(mpl.cm.ScalarMappable(nrm,cm),cax=cax1,orientation='horizontal'); cb.set_label('GSEA NES (rank = DESeq2 Wald stat)',fontsize=6); cb.set_ticks([-2,0,2])
cax2=fig.add_axes([0.62,0.005,0.25,0.012]); cb2=fig.colorbar(im,cax=cax2,orientation='horizontal'); cb2.set_label('module score (z)',fontsize=6); cb2.set_ticks([-1.5,0,1.5])
panel_letter(a1,'a'); panel_letter(a2,'b')
fig.savefig('meta/fig_metabolic_modules.png',dpi=300,bbox_inches='tight')
print('ok')

# ---- cell 17 | session 07c51fcf | 2026-10-29 13:24:49 | env rnaseq | status ok
a1.set_title('Lipid synthesis stands out\nagainst both control lines',loc='left')
fig.savefig('meta/fig_metabolic_modules.png',dpi=300,bbox_inches='tight')
# ---- metabolic map
gi=GT.drop_duplicates('gene').set_index('gene')
def eff(g):
    if g not in gi.index: return np.nan, False
    r=gi.loc[g]; a,b=r.log2FC_PvsC1,r.log2FC_PvsC2
    spec = r.patient_specific!=''
    return (a if abs(a)<abs(b) else b), spec   # conservative: smaller of the two
def modeff(gl):
    v=[eff(g)[0] if eff(g)[1] else 0 for g in gl]; return np.median(v), sum(eff(g)[1] for g in gl), len(gl)
lanes=[
 ('Energy','Glucose → lactate',['SLC2A1','HK2','PFKP','GAPDH','PKM','LDHA','SLC16A3'],'glucose','lactate out'),
 ('Energy','Pyruvate → TCA',['PDK1','PDK4','PDHA1','CS','IDH3A','OGDH','SDHA','FH','MDH2'],'pyruvate','NADH/FADH₂'),
 ('Energy','Glutamine anaplerosis',['SLC1A5','GLS','GLUD1','GOT2','PC'],'glutamine','α-KG / OAA'),
 ('Energy','Fatty-acid β-oxidation',['CPT1A','CPT2','ACADVL','ACADM','HADHA','HADHB','ETFDH'],'acyl-CoA','acetyl-CoA'),
 ('Energy','Respiratory chain (median)',[('CI',S['OXPHOS CI (NDUF)']),('CII',S['OXPHOS CII (SDH)']),('CIII',S['OXPHOS CIII (UQCR)']),('CIV',S['OXPHOS CIV (COX)']),('CV',S['OXPHOS CV (ATP synthase)']),('mtDNA',S['mtDNA-encoded OXPHOS'])],'NADH','ATP'),
 ('Lipid','De novo FA synthesis',['ACLY','ACSS2','ACACA','FASN','ELOVL6','SCD','FADS2','FADS1'],'citrate','MUFA / PUFA'),
 ('Lipid','Mevalonate → cholesterol',['HMGCS1','HMGCR','MVD','FDPS','FDFT1','SQLE','LSS','DHCR7','DHCR24'],'acetyl-CoA','cholesterol'),
 ('Lipid','Sterol uptake / feedback',['SREBF2','LDLR','INSIG1','PCSK9','NPC1','ABCA1','ABCG1'],'LDL','efflux'),
 ('Lipid','TG & lipid droplets',['GPAM','LPIN1','DGAT1','DGAT2','PLIN2','PLIN4','PNPLA2','LIPE'],'acyl-CoA','free FA'),
 ('Lipid','Membrane lipids',['PCYT1A','CHPT1','PTDSS1','SPTLC1','CERS2','DEGS1','UGCG','SGMS1'],'acyl-CoA','PC/PS/SM'),
 ('Lipid','Arachidonate → prostanoids',['PLA2G4A','PTGS1','PTGS2','PTGES','PTGIS','PTGDS'],'membrane PL','PGE₂/PGI₂/PGD₂'),
]
vmax=2.0; nrm2=TwoSlopeNorm(0,-vmax,vmax)
fig2,ax=plt.subplots(figsize=(7.2,5.6)); ax.set_axis_off()
bw,bh,gap=0.80,0.62,0.22; x0=2.6
for i,(blk,lab,genes,start,end) in enumerate(lanes):
    yy=-i*1.0 - (0.5 if blk=='Lipid' else 0)
    ax.text(0,yy,lab,ha='left',va='center',fontsize=7)
    ax.text(x0-0.1,yy,start,ha='right',va='center',fontsize=6,style='italic',color='0.35')
    for j,g in enumerate(genes):
        xx=x0+j*(bw+gap)
        if isinstance(g,tuple):
            v,ns,nt=modeff(g[1]); name_=f'{g[0]}'; spec=True; sub=f'{ns}/{nt}'
        else:
            v,spec=eff(g); name_=g; sub=None
        fc = cm(nrm2(v)) if spec else 'white'
        ax.add_patch(mpl.patches.FancyBboxPatch((xx,yy-bh/2),bw,bh,boxstyle='round,pad=0.02',fc=fc,ec='k' if spec else '0.6',lw=0.6,ls='-' if spec else (0,(2,1.5))))
        tc = 'white' if (spec and abs(v)>1.3) else 'k'
        ax.text(xx+bw/2,yy+(0.08 if sub else 0),name_,ha='center',va='center',fontsize=5.6 if len(name_)>6 else 6,style='normal' if sub else 'italic',color=tc)
        if sub: ax.text(xx+bw/2,yy-0.17,sub,ha='center',va='center',fontsize=5,color=tc)
        if j<len(genes)-1: ax.annotate('',(xx+bw+gap,yy),(xx+bw,yy),arrowprops=dict(arrowstyle='-|>',lw=0.5,color='0.4',mutation_scale=5))
    xe=x0+len(genes)*(bw+gap)-gap+0.1
    ax.text(xe,yy,end,ha='left',va='center',fontsize=6,style='italic',color='0.35')
ax.text(0,0.75,'ENERGY',fontsize=7,weight='bold',color='0.3'); ax.text(0,-5.25+0.5-0.5-0.0,'LIPID',fontsize=7,weight='bold',color='0.3')
ax.set_xlim(-0.1,x0+9*(bw+gap)+1.6); ax.set_ylim(-11.1,1.1)
ax.set_title('Patient cells up-regulate the SREBP lipogenic/sterol programme and lose the prostanoid axis;\nglycolysis, TCA and respiratory-chain genes stay within the control range',loc='left')
cax=fig2.add_axes([0.62,0.06,0.3,0.015]); cb=fig2.colorbar(mpl.cm.ScalarMappable(nrm2,cm),cax=cax,orientation='horizontal')
cb.set_label('patient log2FC, the smaller of the vs-Ctrl1 / vs-Ctrl2 values',fontsize=6); cb.set_ticks([-2,-1,0,1,2])
ax.add_patch(mpl.patches.FancyBboxPatch((0.05,-11.0),0.5,0.4,boxstyle='round,pad=0.02',fc='w',ec='0.6',lw=0.6,ls=(0,(2,1.5)),transform=ax.transData))
ax.text(0.7,-10.8,'not padj<0.05 in the same direction vs both controls',fontsize=6,va='center')
fig2.savefig('meta/fig_metabolic_map.png',dpi=300,bbox_inches='tight'); print('ok')

# ---- cell 18 | session 07c51fcf | 2026-10-29 13:25:18 | env rnaseq | status ok
plt.close(fig2)
fig2,ax=plt.subplots(figsize=(7.4,5.8)); ax.set_axis_off()
bw,bh,gap=0.92,0.62,0.2; x0=4.9
for i,(blk,lab,genes,start,end) in enumerate(lanes):
    yy=-i*1.0 - (0.9 if blk=='Lipid' else 0)
    ax.text(0,yy,lab,ha='left',va='center',fontsize=7)
    ax.text(x0-0.12,yy,start,ha='right',va='center',fontsize=6,style='italic',color='0.35')
    for j,g in enumerate(genes):
        xx=x0+j*(bw+gap)
        if isinstance(g,tuple):
            v,ns,nt=modeff(g[1]); name_=g[0]; spec=True; sub=f'{ns}/{nt} genes'
        else:
            v,spec=eff(g); name_=g; sub=None
        fc = cm(nrm2(v)) if spec else 'white'
        ax.add_patch(mpl.patches.FancyBboxPatch((xx,yy-bh/2),bw,bh,boxstyle='round,pad=0.02',fc=fc,ec='k' if spec else '0.6',lw=0.6,ls='-' if spec else (0,(2,1.5))))
        tc = 'white' if (spec and abs(v)>1.3) else 'k'
        ax.text(xx+bw/2,yy+(0.1 if sub else 0),name_,ha='center',va='center',fontsize=6,style='normal' if sub else 'italic',color=tc)
        if sub: ax.text(xx+bw/2,yy-0.16,sub,ha='center',va='center',fontsize=5,color=tc)
        if j<len(genes)-1: ax.annotate('',(xx+bw+gap,yy),(xx+bw,yy),arrowprops=dict(arrowstyle='-|>',lw=0.5,color='0.4',mutation_scale=5))
    xe=x0+len(genes)*(bw+gap)-gap+0.1
    ax.text(xe,yy,end,ha='left',va='center',fontsize=6,style='italic',color='0.35')
ax.text(0,0.7,'ENERGY',fontsize=7,weight='bold',color='0.3'); ax.text(0,-5.2,'LIPID',fontsize=7,weight='bold',color='0.3')
ax.set_xlim(-0.1,x0+9*(bw+gap)+1.9); ax.set_ylim(-12.4,1.0)
ax.set_title('Patient cells raise the SREBP lipogenic/sterol programme and lose the prostanoid axis;\nglycolysis, TCA and respiratory-chain genes mostly stay within the control range',loc='left')
yl=-12.0
ax.add_patch(mpl.patches.FancyBboxPatch((0.05,yl-0.2),0.6,0.4,boxstyle='round,pad=0.02',fc='w',ec='0.6',lw=0.6,ls=(0,(2,1.5))))
ax.text(0.85,yl,'not padj < 0.05 in the same direction\nvs both control lines',fontsize=6,va='center')
cax=fig2.add_axes([0.60,0.075,0.3,0.015]); cb=fig2.colorbar(mpl.cm.ScalarMappable(nrm2,cm),cax=cax,orientation='horizontal')
cb.set_label('patient log2FC (smaller of vs Ctrl1 / vs Ctrl2)',fontsize=6); cb.set_ticks([-2,-1,0,1,2])
fig2.savefig('meta/fig_metabolic_map.png',dpi=300,bbox_inches='tight')
r=fig2.canvas.get_renderer()
T=[(t,t.get_window_extent(r)) for t in fig2.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
ov=[(a.get_text(),b.get_text()) for i,(a,ba) in enumerate(T) for b,bb in T[i+1:] if ba.overlaps(bb)]
print(len(ov), ov[:10])

# ---- cell 19 | session 07c51fcf | 2026-10-29 13:25:58 | env rnaseq | status ok
lanes[6]=('Lipid','Mevalonate → sterol',*lanes[6][2:]); lanes[10]=('Lipid','Arachidonate → PG',*lanes[10][2:])
lanes[4]=('Energy','Respiratory chain',*lanes[4][2:])
plt.close(fig2)
fig2,ax=plt.subplots(figsize=(8.2,5.8)); ax.set_axis_off()
bw,bh,gap=1.0,0.62,0.22; x0=4.6
for i,(blk,lab,genes,start,end) in enumerate(lanes):
    yy=-i*1.0 - (0.9 if blk=='Lipid' else 0)
    ax.text(0,yy,lab,ha='left',va='center',fontsize=7)
    ax.text(x0-0.12,yy,start,ha='right',va='center',fontsize=6,style='italic',color='0.35')
    for j,g in enumerate(genes):
        xx=x0+j*(bw+gap)
        if isinstance(g,tuple):
            v,ns,nt=modeff(g[1]); name_=g[0]; spec=True; sub=f'{ns}/{nt}'
        else:
            v,spec=eff(g); name_=g; sub=None
        fc = cm(nrm2(v)) if spec else 'white'
        ax.add_patch(mpl.patches.FancyBboxPatch((xx,yy-bh/2),bw,bh,boxstyle='round,pad=0.02',fc=fc,ec='k' if spec else '0.6',lw=0.6,ls='-' if spec else (0,(2,1.5))))
        tc = 'white' if (spec and abs(v)>1.3) else 'k'
        ax.text(xx+bw/2,yy+(0.1 if sub else 0),name_,ha='center',va='center',fontsize=6,style='normal' if sub else 'italic',color=tc)
        if sub: ax.text(xx+bw/2,yy-0.17,sub,ha='center',va='center',fontsize=5,color=tc)
        if j<len(genes)-1: ax.annotate('',(xx+bw+gap,yy),(xx+bw,yy),arrowprops=dict(arrowstyle='-|>',lw=0.5,color='0.4',mutation_scale=5))
    xe=x0+len(genes)*(bw+gap)-gap+0.12
    ax.text(xe,yy,end,ha='left',va='center',fontsize=6,style='italic',color='0.35')
ax.text(0,0.7,'ENERGY',fontsize=7,weight='bold',color='0.3'); ax.text(0,-5.2,'LIPID',fontsize=7,weight='bold',color='0.3')
ax.text(0,-4.38,'boxes = complex; n/N = subunits patient-specific; colour = median',fontsize=5,color='0.35')
ax.set_xlim(-0.1,x0+9*(bw+gap)+1.9); ax.set_ylim(-12.4,1.0)
ax.set_title('Patient cells raise the SREBP lipogenic/sterol programme and lose the prostanoid axis;\nglycolysis, TCA and respiratory-chain genes mostly stay within the control range',loc='left')
yl=-12.0
ax.add_patch(mpl.patches.FancyBboxPatch((0.05,yl-0.2),0.6,0.4,boxstyle='round,pad=0.02',fc='w',ec='0.6',lw=0.6,ls=(0,(2,1.5))))
ax.text(0.85,yl,'not padj < 0.05 in the same direction vs both control lines',fontsize=6,va='center')
cax=fig2.add_axes([0.62,0.075,0.28,0.015]); cb=fig2.colorbar(mpl.cm.ScalarMappable(nrm2,cm),cax=cax,orientation='horizontal')
cb.set_label('patient log2FC (smaller of vs Ctrl1 / vs Ctrl2)',fontsize=6,labelpad=2); cb.set_ticks([-2,-1,0,1,2])
fig2.savefig('meta/fig_metabolic_map.png',dpi=300,bbox_inches='tight')
r=fig2.canvas.get_renderer()
T=[(t,t.get_window_extent(r)) for t in fig2.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
ov=[(a.get_text(),b.get_text()) for i,(a,ba) in enumerate(T) for b,bb in T[i+1:] if ba.overlaps(bb)]
print(len(ov), ov[:10])

# ---- cell 20 | session 07c51fcf | 2026-10-29 13:26:18 | env rnaseq | status ok <-- TARGET
for t in ax.texts:
    if t.get_text().startswith('boxes ='): t.set_visible(False)
ax.text(0.05,-12.75,'Respiratory chain: one box per complex, n/N = subunits patient-specific, colour = median subunit value',fontsize=6,va='center')
ax.set_ylim(-13.0,1.0)
fig2.savefig('meta/fig_metabolic_map.png',dpi=300,bbox_inches='tight')
print(gi.loc[['ABCG1','PLIN4','PLA2G4A','PTGES','GLS','ACSS2','HMGCS1','LPIN1'],['baseMean','log2FC_PvsC1','log2FC_PvsC2','log2FC_C1vsC2','padj_PvsC1','padj_PvsC2']].round(3).to_string())
# outputs
out=GT.copy()
gsx=gs[['contrast','Term','size','ES','NES','pval','FDR']].rename(columns={'Term':'module'})
gsx['category']=gsx.module.map(cat)
with pd.ExcelWriter('meta/metabolic_modules_results.xlsx') as w:
    gsx.sort_values(['contrast','FDR']).to_excel(w,'GSEA_modules',index=False)
    out.to_excel(w,'genes_by_module',index=False)
    MS.loc[terms].round(3).to_excel(w,'module_scores_per_sample')
    pd.DataFrame([(k,cat[k],', '.join(v)) for k,v in S.items()],columns=['module','category','genes']).to_excel(w,'gene_set_definitions',index=False)
print('saved')

# ---- cell 22 | session 07c51fcf | 2026-10-29 13:32:01 | env rnaseq | status ok
GTu = GT.drop_duplicates('gene').copy()
# sample-level: patient replicates outside the range of all 6 controls
ctrl = [s for s in order if grp[s]!='Patient']; pat=[s for s in order if grp[s]=='Patient']
L = logn_g.reindex(GTu.gene)
up_sep = (L[pat].min(1) > L[ctrl].max(1)).values; dn_sep=(L[pat].max(1) < L[ctrl].min(1)).values
GTu['patient_outside_control_range'] = np.where(up_sep,'above',np.where(dn_sep,'below',''))
GTu['ctrl_range_log2'] = (L[ctrl].max(1)-L[ctrl].min(1)).values
def classify(df, fc_ctrl=0.5):
    stable = ((df.padj_C1vsC2>=0.05)|df.padj_C1vsC2.isna()) & (df.log2FC_C1vsC2.abs()<fc_ctrl)
    spec = df.patient_specific!=''
    pmin = np.minimum(df.log2FC_PvsC1.abs(), df.log2FC_PvsC2.abs())
    return stable, spec, pmin
for th in (0.3,0.5,1.0):
    st,sp,pm=classify(GTu,th)
    print(th,'stable',st.sum(),'| stable&patient',(st&sp).sum(),'| +outside range',(st&sp&(GTu.patient_outside_control_range!='')).sum())
st,sp,pm = classify(GTu,0.5)
GTu['controls_similar']=st
GTu['keep']= st & sp
GTu['patient_min_abs_log2FC']=pm
GTu['ratio_patient_vs_ctrl_diff']= pm/ (GTu.log2FC_C1vsC2.abs()+0.05)
k=GTu[GTu.keep].sort_values(['category','module'])
print(k[['module','gene','baseMean','log2FC_PvsC1','log2FC_PvsC2','log2FC_C1vsC2','padj_C1vsC2','patient_outside_control_range']].round(3).to_string())

# ---- cell 23 | session 07c51fcf | 2026-10-29 13:33:04 | env rnaseq | status ok
print('patient-specific metabolic genes before filter:', (GTu.patient_specific!='').sum())
# genome-wide control-stable universe
m = g1[['baseMean','log2FoldChange','stat','padj']].join(g2[['log2FoldChange','stat','padj']],lsuffix='_PvsC1',rsuffix='_PvsC2').join(g3[['log2FoldChange','stat','padj']].rename(columns=lambda c:c+'_C1vsC2'))
stab = ((m.padj_C1vsC2>=0.05)|m.padj_C1vsC2.isna()) & (m.log2FoldChange_C1vsC2.abs()<0.5)
U = m[stab & m.stat_PvsC1.notna() & m.stat_PvsC2.notna()].copy()
print('genome-wide control-stable genes:', len(U), 'of', m.log2FoldChange_C1vsC2.notna().sum())
U['rank'] = (U.stat_PvsC1+U.stat_PvsC2)/2
Ss = {k:[g for g in v if g in U.index] for k,v in S.items()}
gsr = gsea(U['rank'], {k:v for k,v in Ss.items() if len(v)>=4})
gsr['category']=gsr.Term.map(cat)
gsr['n_genes_total']=gsr.Term.map(lambda t:len(S[t]))
print(gsr.sort_values('pval')[['Term','size','n_genes_total','NES','pval','FDR']].round(3).to_string())
print('modules dropped (<4 stable genes):',[k for k,v in Ss.items() if len(v)<4])
# genome-wide filtered DEG list
sigb = (U.padj_PvsC1<0.05)&(U.padj_PvsC2<0.05)&(np.sign(U.log2FoldChange_PvsC1)==np.sign(U.log2FoldChange_PvsC2))
print('genome-wide patient-specific & control-stable:', sigb.sum(), 'up', (sigb&(U.log2FoldChange_PvsC1>0)).sum())

# ---- cell 24 | session 07c51fcf | 2026-10-29 13:33:37 | env rnaseq | status ok
from matplotlib.patches import Rectangle
apply_figure_style(sizes=(8,7,6))
GTu['patient_mean_log2FC']=(GTu.log2FC_PvsC1+GTu.log2FC_PvsC2)/2
d=GTu.dropna(subset=['log2FC_C1vsC2','patient_mean_log2FC'])
CU,CD='#b2182b','#2166ac'
fig,ax=plt.subplots(figsize=(5.6,4.6))
ax.axvspan(-0.5,0.5,color='0.92',zorder=0)
oth=d[~d.keep]; ps=oth[oth.patient_specific!='']
ax.scatter(oth.log2FC_C1vsC2,oth.patient_mean_log2FC,s=8,c='0.75',lw=0,label='other metabolic genes',zorder=1)
ax.scatter(ps.log2FC_C1vsC2,ps.patient_mean_log2FC,s=10,facecolors='none',edgecolors='0.45',lw=0.5,label='patient-specific, but controls differ',zorder=2)
kk=d[d.keep]
ax.scatter(kk.log2FC_C1vsC2,kk.patient_mean_log2FC,s=16,c=np.where(kk.patient_mean_log2FC>0,CU,CD),lw=0.3,edgecolors='k',label='kept: controls similar, patient changed',zorder=3)
ax.axhline(0,color='0.5',lw=0.5); ax.axvline(0,color='0.5',lw=0.5)
lab=kk[kk.patient_mean_log2FC.abs()>0.75].sort_values('patient_mean_log2FC')
for i,(_,r) in enumerate(lab.iterrows()):
    side = 1 if i%2==0 else -1
    ax.annotate(r.gene,(r.log2FC_C1vsC2,r.patient_mean_log2FC),xytext=(0.62*side+r.log2FC_C1vsC2*0.3, r.patient_mean_log2FC),
                fontsize=6,style='italic',ha='left' if side>0 else 'right',va='center',arrowprops=dict(arrowstyle='-',lw=0.4,color='0.3'))
ax.set_xlabel('control difference, log2FC Ctrl1 vs Ctrl2'); ax.set_ylabel('patient change, mean log2FC vs Ctrl1 and vs Ctrl2')
ax.set_xlim(-3.2,3.2)
ax.set_title(f'{len(kk)} of {(d.patient_specific!="").sum()} patient-specific metabolic genes have similar controls',loc='left')
ax.text(0,ax.get_ylim()[1]*0.97,'|Ctrl1−Ctrl2| < 0.5 and\nnot significant',ha='center',va='top',fontsize=6,color='0.35')
ax.legend(loc='lower right',frameon=False,fontsize=6,markerscale=1.2)
fig.savefig('meta/fig_control_vs_patient_scatter.png',dpi=300,bbox_inches='tight')
r_=fig.canvas.get_renderer(); T=[(t,t.get_window_extent(r_)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
print('overlaps',[(a.get_text(),b.get_text()) for i,(a,ba) in enumerate(T) for b,bb in T[i+1:] if ba.overlaps(bb)])

# ---- cell 25 | session 07c51fcf | 2026-10-29 13:34:03 | env rnaseq | status ok
plt.close(fig)
fig,ax=plt.subplots(figsize=(5.6,4.4))
ax.axvspan(-0.5,0.5,color='0.92',zorder=0)
ax.scatter(oth.log2FC_C1vsC2,oth.patient_mean_log2FC.clip(lower=-3.4),s=8,c='0.75',lw=0,label='other metabolic genes',zorder=1)
ax.scatter(ps.log2FC_C1vsC2,ps.patient_mean_log2FC.clip(lower=-3.4),s=10,facecolors='none',edgecolors='0.45',lw=0.5,label='patient-specific, but controls differ',zorder=2)
ax.scatter(kk.log2FC_C1vsC2,kk.patient_mean_log2FC,s=16,c=np.where(kk.patient_mean_log2FC>0,CU,CD),lw=0.3,edgecolors='k',label='kept: controls similar, patient changed',zorder=3)
ax.axhline(0,color='0.5',lw=0.5); ax.axvline(0,color='0.5',lw=0.5)
lab=kk[kk.patient_mean_log2FC.abs()>0.75].sort_values('patient_mean_log2FC',ascending=False)
ys=list(lab.patient_mean_log2FC.values); 
for i in range(1,len(ys)):
    if ys[i-1]-ys[i]<0.2 and np.sign(ys[i])==np.sign(ys[i-1]): ys[i]=ys[i-1]-0.2
for y_,(_,r) in zip(ys,lab.iterrows()):
    ax.annotate(r.gene,(r.log2FC_C1vsC2,r.patient_mean_log2FC),xytext=(1.0,y_),fontsize=6,style='italic',ha='left',va='center',
                arrowprops=dict(arrowstyle='-',lw=0.4,color='0.4',shrinkA=0,shrinkB=2))
off=oth[oth.patient_mean_log2FC<-3.4]
for _,r in off.iterrows(): ax.annotate(f'{r.gene} ({r.patient_mean_log2FC:.1f}, off-scale)',(r.log2FC_C1vsC2,-3.4),xytext=(r.log2FC_C1vsC2-0.1,-3.1),fontsize=6,ha='left',color='0.35',style='italic')
ax.set_ylim(-3.6,2.7); ax.set_xlim(-2.6,2.6)
ax.set_xlabel('control difference, log2FC Ctrl1 vs Ctrl2'); ax.set_ylabel('patient change, mean log2FC vs both controls')
ax.set_title(f'{len(kk)} of {(d.patient_specific!="").sum()} patient-specific metabolic genes have similar controls',loc='left')
ax.text(0,-3.5,'controls similar\n|log2FC| < 0.5, padj ≥ 0.05',ha='center',va='bottom',fontsize=6,color='0.35')
ax.legend(loc='upper left',frameon=False,fontsize=6,bbox_to_anchor=(0,0.36))
fig.savefig('meta/fig_control_vs_patient_scatter.png',dpi=300,bbox_inches='tight')
r_=fig.canvas.get_renderer(); T=[(t,t.get_window_extent(r_)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
print('overlaps',[(a.get_text(),b.get_text()) for i,(a,ba) in enumerate(T) for b,bb in T[i+1:] if ba.overlaps(bb)], list(off.gene))

# ---- cell 26 | session 07c51fcf | 2026-10-29 13:34:29 | env rnaseq | status ok
kk2 = GTu[GTu.keep].copy()
kk2['cat_o']=kk2.category.map({'Energy':0,'Lipid':1}); kk2['mod_o']=kk2.module.map({k:i for i,k in enumerate(S)})
kk2=kk2.sort_values(['cat_o','mod_o','patient_mean_log2FC'],ascending=[True,True,False])
Zk = Z.loc[kk2.gene, order]
n=len(kk2)
fig,(axh,axb)=plt.subplots(1,2,figsize=(5.4,8.6),gridspec_kw=dict(width_ratios=[9,2.2],wspace=0.04),sharey=True)
im=axh.imshow(Zk.values,aspect='auto',cmap='RdBu_r',norm=TwoSlopeNorm(0,-2,2),extent=(-0.5,8.5,n-0.5,-0.5))
axh.set_yticks(range(n)); axh.set_yticklabels(kk2.gene,fontstyle='italic',fontsize=6)
axh.set_xticks(range(9)); axh.set_xticklabels([s[-3:] for s in order],rotation=90)
for xb in (2.5,5.5): axh.axvline(xb,color='k',lw=0.8)
for i,g in enumerate(['Controle1','Controle2','Patient']): axh.text(1+3*i,-1.0,g,ha='center',va='bottom',fontsize=7)
# module separators and labels
prev=None
for i,(m_,c_) in enumerate(zip(kk2.module,kk2.category)):
    if m_!=prev:
        if i>0: 
            for a in (axh,axb): a.axhline(i-0.5,color='w' if a is axh else '0.8',lw=1.0 if a is axh else 0.5)
        prev=m_
ne=(kk2.category=='Energy').sum()
for a in (axh,axb): a.axhline(ne-0.5,color='k',lw=1.2)
cols_=np.where(kk2.patient_mean_log2FC>0,CU,CD)
axb.barh(range(n),kk2.patient_mean_log2FC,color=cols_,height=0.7)
axb.axvline(0,color='0.4',lw=0.5); axb.set_xlabel('patient\nmean log2FC'); axb.tick_params(axis='y',left=False)
axb.set_xlim(-3.3,2.6)
# module names on right
mods=kk2.groupby('module',sort=False).apply(lambda x:(np.where(kk2.module==x.name)[0].mean()))
for m_,yc in mods.items(): axb.text(2.75,yc,m_,fontsize=5.5,va='center',ha='left',color='0.3')
axh.text(-0.5,-2.6,'ENERGY',fontsize=7,weight='bold',color='0.3'); axh.text(-3.6,ne+0.3,'LIPID',fontsize=7,weight='bold',color='0.3',va='top',ha='left')
axh.set_title(f'{n} metabolic genes stable between controls and changed in patient',loc='left',pad=22)
cax=fig.add_axes([0.16,0.06,0.3,0.01]); cb=fig.colorbar(im,cax=cax,orientation='horizontal'); cb.set_label('z-score of log2 normalised counts (9 samples)',fontsize=6); cb.set_ticks([-2,0,2])
fig.savefig('meta/fig_control_stable_heatmap.png',dpi=300,bbox_inches='tight'); print(n, ne)

# ---- cell 27 | session 07c51fcf | 2026-10-29 13:35:06 | env rnaseq | status ok
for t in axh.texts:
    if t.get_text()=='ENERGY': t.set_position((-3.6,-0.3)); t.set_va('top'); t.set_ha('left')
fig.savefig('meta/fig_control_stable_heatmap.png',dpi=300,bbox_inches='tight')
# revised map: 3 states
gu=GTu.set_index('gene')
def state(g):
    if g not in gu.index: return 'na',np.nan
    r=gu.loc[g]
    if r.keep: return 'keep', r.patient_mean_log2FC
    if r.patient_specific!='': return 'ctrl_differ', r.patient_mean_log2FC
    return 'ns', np.nan
fig2,ax=plt.subplots(figsize=(8.2,5.9)); ax.set_axis_off()
bw,bh,gap=1.0,0.62,0.22; x0=4.6
for i,(blk,lab,genes,start,end) in enumerate(lanes):
    yy=-i*1.0 - (0.9 if blk=='Lipid' else 0)
    ax.text(0,yy,lab,ha='left',va='center',fontsize=7)
    ax.text(x0-0.12,yy,start,ha='right',va='center',fontsize=6,style='italic',color='0.35')
    for j,g in enumerate(genes):
        xx=x0+j*(bw+gap); sub=None
        if isinstance(g,tuple):
            sts=[state(x) for x in g[1]]; nk=sum(s=='keep' for s,_ in sts)
            v=np.median([vv if s=='keep' else 0 for s,vv in sts]); s_='keep'; name_=g[0]; sub=f'{nk}/{len(g[1])}'
        else:
            s_,v=state(g); name_=g
        if s_=='keep': fc,ec,ls,h=cm(nrm2(v)),'k','-',None
        elif s_=='ctrl_differ': fc,ec,ls,h='0.88','0.5','-','//////'
        else: fc,ec,ls,h='white','0.6',(0,(2,1.5)),None
        p=mpl.patches.FancyBboxPatch((xx,yy-bh/2),bw,bh,boxstyle='round,pad=0.02',fc=fc,ec=ec,lw=0.6,ls=ls,hatch=h)
        ax.add_patch(p)
        tc='white' if (s_=='keep' and abs(v)>1.3) else 'k'
        ax.text(xx+bw/2,yy+(0.1 if sub else 0),name_,ha='center',va='center',fontsize=6,style='normal' if sub else 'italic',color=tc,
                bbox=dict(fc='0.88',ec='none',pad=0.3) if s_=='ctrl_differ' else None)
        if sub: ax.text(xx+bw/2,yy-0.17,sub,ha='center',va='center',fontsize=5,color=tc)
        if j<len(genes)-1: ax.annotate('',(xx+bw+gap,yy),(xx+bw,yy),arrowprops=dict(arrowstyle='-|>',lw=0.5,color='0.4',mutation_scale=5))
    ax.text(x0+len(genes)*(bw+gap)-gap+0.12,yy,end,ha='left',va='center',fontsize=6,style='italic',color='0.35')
ax.text(0,0.7,'ENERGY',fontsize=7,weight='bold',color='0.3'); ax.text(0,-5.2,'LIPID',fontsize=7,weight='bold',color='0.3')
ax.set_xlim(-0.1,x0+9*(bw+gap)+1.9); ax.set_ylim(-13.4,1.0)
ax.set_title('With controls required to agree, the patient signal shifts to PGC-1α, glutaminase, PFKFB3 and\nglycerolipid genes; most sterol-synthesis genes drop out because Ctrl1 and Ctrl2 already differ',loc='left')
for k_,(fc,ec,ls,h,txt) in enumerate([( 'white','0.6',(0,(2,1.5)),None,'not changed in patient vs both controls'),
                                      ('0.88','0.5','-','//////','changed in patient, but Ctrl1 ≠ Ctrl2 (excluded)')]):
    yl=-11.9-0.55*k_
    ax.add_patch(mpl.patches.FancyBboxPatch((0.05,yl-0.18),0.6,0.36,boxstyle='round,pad=0.02',fc=fc,ec=ec,lw=0.6,ls=ls,hatch=h))
    ax.text(0.85,yl,txt,fontsize=6,va='center')
ax.text(0.05,-13.15,'Respiratory chain: one box per complex, n/N = subunits kept, colour = median',fontsize=6,va='center')
cax=fig2.add_axes([0.62,0.075,0.28,0.015]); cb=fig2.colorbar(mpl.cm.ScalarMappable(nrm2,cm),cax=cax,orientation='horizontal')
cb.set_label('patient mean log2FC (kept genes)',fontsize=6,labelpad=2); cb.set_ticks([-2,-1,0,1,2])
fig2.savefig('meta/fig_metabolic_map_control_stable.png',dpi=300,bbox_inches='tight'); print('ok')

# ---- cell 28 | session 07c51fcf | 2026-10-29 13:35:54 | env rnaseq | status ok
lanes2=[list(l) for l in lanes]
lanes2[0][2]=['SLC2A1','HK2','PFKP','PFKFB3','GAPDH','PKM','LDHA','SLC16A3','SLC16A4']
lanes2[4][2]=['PPARGC1A']+lanes[4][2]; lanes2[4][1]='PGC-1α → respiratory chain'
lanes2[9][2]=['PCYT1A','CHPT1','CDIPT','CDS1','PTDSS1','SPTLC1','CERS2','UGCG','SGMS1']
lanes2[3][2]=['CD36','CPT1A','CPT1C','CPT2','ACADVL','ACADM','HADHA','HADHB','ETFDH']
import inspect
plt.close('all')
def draw_map(lanes_, fname):
    fig2,ax=plt.subplots(figsize=(8.4,5.9)); ax.set_axis_off()
    bw,bh,gap=1.0,0.62,0.22; x0=5.0
    for i,(blk,lab,genes,start,end) in enumerate(lanes_):
        yy=-i*1.0 - (0.9 if blk=='Lipid' else 0)
        ax.text(0,yy,lab,ha='left',va='center',fontsize=7)
        ax.text(x0-0.12,yy,start,ha='right',va='center',fontsize=6,style='italic',color='0.35')
        for j,g in enumerate(genes):
            xx=x0+j*(bw+gap); sub=None
            if isinstance(g,tuple):
                sts=[state(x) for x in g[1]]; nk=sum(s=='keep' for s,_ in sts)
                v=np.median([vv if s=='keep' else 0 for s,vv in sts]); s_='keep'; name_=g[0]; sub=f'{nk}/{len(g[1])}'
            else:
                s_,v=state(g); name_=g
            if s_=='keep': fc,ec,ls,h=cm(nrm2(v)),'k','-',None
            elif s_=='ctrl_differ': fc,ec,ls,h='0.88','0.5','-','//////'
            else: fc,ec,ls,h='white','0.6',(0,(2,1.5)),None
            ax.add_patch(mpl.patches.FancyBboxPatch((xx,yy-bh/2),bw,bh,boxstyle='round,pad=0.02',fc=fc,ec=ec,lw=0.6,ls=ls,hatch=h))
            tc='white' if (s_=='keep' and abs(v)>1.3) else 'k'
            ax.text(xx+bw/2,yy+(0.1 if sub else 0),name_,ha='center',va='center',fontsize=5.6 if len(name_)>7 else 6,style='normal' if sub else 'italic',color=tc,
                    bbox=dict(fc='0.88',ec='none',pad=0.3) if s_=='ctrl_differ' else None)
            if sub: ax.text(xx+bw/2,yy-0.17,sub,ha='center',va='center',fontsize=5,color=tc)
            if j<len(genes)-1: ax.annotate('',(xx+bw+gap,yy),(xx+bw,yy),arrowprops=dict(arrowstyle='-|>',lw=0.5,color='0.4',mutation_scale=5))
        ax.text(x0+len(genes)*(bw+gap)-gap+0.12,yy,end,ha='left',va='center',fontsize=6,style='italic',color='0.35')
    ax.text(0,0.7,'ENERGY',fontsize=7,weight='bold',color='0.3'); ax.text(0,-5.2,'LIPID',fontsize=7,weight='bold',color='0.3')
    ax.set_xlim(-0.1,x0+10*(bw+gap)+1.4); ax.set_ylim(-13.4,1.0)
    ax.set_title('With controls required to agree, the patient signal shifts to PGC-1α, glutaminase, PFKFB3 and\nglycerolipid genes; most sterol-synthesis genes drop out because Ctrl1 and Ctrl2 already differ',loc='left')
    for k_,(fc,ec,ls,h,txt) in enumerate([('white','0.6',(0,(2,1.5)),None,'not changed in patient vs both controls'),
                                          ('0.88','0.5','-','//////','changed in patient, but Ctrl1 ≠ Ctrl2 (excluded)')]):
        yl=-11.9-0.55*k_
        ax.add_patch(mpl.patches.FancyBboxPatch((0.05,yl-0.18),0.6,0.36,boxstyle='round,pad=0.02',fc=fc,ec=ec,lw=0.6,ls=ls,hatch=h))
        ax.text(0.85,yl,txt,fontsize=6,va='center')
    ax.text(0.05,-13.15,'Respiratory chain: one box per complex, n/N = subunits kept, colour = median',fontsize=6,va='center')
    cax=fig2.add_axes([0.62,0.075,0.28,0.015]); cb=fig2.colorbar(mpl.cm.ScalarMappable(nrm2,cm),cax=cax,orientation='horizontal')
    cb.set_label('patient mean log2FC (kept genes)',fontsize=6,labelpad=2); cb.set_ticks([-2,-1,0,1,2])
    fig2.savefig(fname,dpi=300,bbox_inches='tight')
draw_map(lanes2,'meta/fig_metabolic_map_control_stable.png'); print('ok')

# ---- cell 29 | session 07c51fcf | 2026-10-29 13:36:19 | env rnaseq | status ok <-- TARGET
colsK=['category','module','gene','baseMean','log2FC_PvsC1','padj_PvsC1','log2FC_PvsC2','padj_PvsC2','log2FC_C1vsC2','padj_C1vsC2','patient_mean_log2FC','patient_specific','controls_similar','keep','patient_outside_control_range']
gw = U[sigb].copy(); gw['patient_mean_log2FC']=(gw.log2FoldChange_PvsC1+gw.log2FoldChange_PvsC2)/2
gw['direction']=np.where(gw.patient_mean_log2FC>0,'up_in_patient','down_in_patient')
gw=gw.drop(columns='rank').sort_values('patient_mean_log2FC',key=abs,ascending=False)
crit=pd.DataFrame({'criterion':['Controls similar','Patient changed','Kept gene','Module test','Sample check'],
 'definition':['Controle1 vs Controle2: padj >= 0.05 (or NA) AND |log2FC| < 0.5',
               'padj < 0.05 in Patient vs Controle1 AND Patient vs Controle2, same direction (no FC cutoff)',
               'Controls similar AND patient changed',
               'Preranked GSEA restricted to the 10,180 control-stable genes; rank = mean of the two patient Wald stats; modules with <4 stable genes not tested',
               'patient_outside_control_range: all 3 patient samples above (or below) all 6 control samples']})
with pd.ExcelWriter('meta/metabolic_control_stable_results.xlsx') as w:
    crit.to_excel(w,'criteria',index=False)
    kk2[colsK].to_excel(w,'kept_metabolic_genes',index=False)
    GTu.sort_values(['category','module'])[colsK].to_excel(w,'all_metabolic_genes_flags',index=False)
    gsr[['category','Term','size','n_genes_total','NES','pval','FDR']].rename(columns={'Term':'module','size':'n_control_stable_genes'}).sort_values('pval').to_excel(w,'module_GSEA_control_stable',index=False)
    gw.reset_index().rename(columns={'gene_name':'gene'}).to_excel(w,'genomewide_kept_genes',index=False)
print(len(kk2), len(gw), (kk2.patient_outside_control_range!='').sum())

# ---- cell 32 | session 07c51fcf | 2026-10-29 13:41:24 | env rnaseq | status ok
lab=kk[kk.patient_mean_log2FC.abs()>0.75].sort_values('patient_mean_log2FC',ascending=False)
ys=list(lab.patient_mean_log2FC.values)
for i in range(1,len(ys)):
    if ys[i-1]-ys[i]<0.2 and np.sign(ys[i])==np.sign(ys[i-1]): ys[i]=ys[i-1]-0.2
print(list(lab.gene))

# ---- cell 33 | session 07c51fcf | 2026-10-29 13:42:12 | env rnaseq | status ok
f3,ax=plt.subplots(figsize=(5.6,4.4))
ax.axvspan(-0.5,0.5,color='0.92',zorder=0)
ax.scatter(oth.log2FC_C1vsC2,oth.patient_mean_log2FC.clip(lower=-3.4),s=8,c='0.75',lw=0,label='other metabolic genes',zorder=1)
ax.scatter(ps.log2FC_C1vsC2,ps.patient_mean_log2FC.clip(lower=-3.4),s=10,facecolors='none',edgecolors='0.45',lw=0.5,label='patient-specific, but controls differ',zorder=2)
ax.scatter(kk.log2FC_C1vsC2,kk.patient_mean_log2FC,s=16,c=np.where(kk.patient_mean_log2FC>0,CU,CD),lw=0.3,edgecolors='k',label='kept: controls similar, patient changed',zorder=3)
ax.axhline(0,color='0.5',lw=0.5); ax.axvline(0,color='0.5',lw=0.5)
for y_,(_,r) in zip(ys,lab.iterrows()):
    ax.annotate(r.gene,(r.log2FC_C1vsC2,r.patient_mean_log2FC),xytext=(1.0,y_),fontsize=6,style='italic',ha='left',va='center',arrowprops=dict(arrowstyle='-',lw=0.4,color='0.4',shrinkA=0,shrinkB=2))
for _,r in off.iterrows(): ax.annotate(f'{r.gene} ({r.patient_mean_log2FC:.1f}, off-scale)',(r.log2FC_C1vsC2,-3.4),xytext=(r.log2FC_C1vsC2-0.1,-3.1),fontsize=6,ha='left',color='0.35',style='italic')
ax.set_ylim(-3.6,2.7); ax.set_xlim(-2.6,2.6)
ax.set_xlabel('control difference, log2FC Ctrl1 vs Ctrl2'); ax.set_ylabel('patient change, mean log2FC vs both controls')
ax.set_title(f'{len(kk)} of {(d.patient_specific!="").sum()} patient-specific metabolic genes have similar controls',loc='left')
ax.text(0,-3.5,'controls similar\n|log2FC| < 0.5, padj ≥ 0.05',ha='center',va='bottom',fontsize=6,color='0.35')
ax.legend(loc='upper left',frameon=False,fontsize=6,bbox_to_anchor=(0,0.36))
f3.savefig('svg/fig_control_vs_patient_scatter.svg',bbox_inches='tight')
# 4) modules
f4,(a1,a2)=plt.subplots(1,2,figsize=(7.2,7.4),gridspec_kw=dict(width_ratios=[1,1.35],wspace=0.05),sharey=True)
y=np.arange(ny)[::-1]; ymap=dict(zip(terms,y))
for xi,c in enumerate(cols):
    for t in terms:
        nes=W.loc[t,c]; q=Q.loc[t,c]; s=20+60*min(-np.log10(q),3)/3
        a1.scatter(xi,ymap[t],s=s,c=[cm(nrm(nes))],edgecolors='k' if q<0.05 else '0.6',linewidths=1.2 if q<0.05 else 0.4,zorder=3)
a1.set_xticks(range(3)); a1.set_xticklabels(['Patient\nvs Ctrl1','Patient\nvs Ctrl2','Ctrl1\nvs Ctrl2'])
a1.set_yticks(y); a1.set_yticklabels(terms); a1.set_xlim(-0.6,2.6); a1.set_ylim(-0.8,ny-0.2)
for a in (a1,a2): a.axhline(ny-nE-0.5,color='0.5',lw=0.6,ls='--')
a1.axvline(1.5,color='0.8',lw=0.6)
a1.set_title('Lipid synthesis stands out\nagainst both control lines',loc='left')
a1.text(2.55,ny-0.6,'Energy',ha='right',va='top',color='0.35',fontsize=7); a1.text(2.55,ny-nE-0.8,'Lipid',ha='right',va='top',color='0.35',fontsize=7)
for qv,lb in [(0.5,'0.5'),(0.05,'0.05'),(0.001,'≤0.001')]:
    a1.scatter([],[],s=20+60*min(-np.log10(qv),3)/3,c='w',edgecolors='k' if qv<=0.05 else '0.6',label=f'FDR {lb}')
a1.legend(loc='upper center',bbox_to_anchor=(0.5,-0.07),ncol=3,frameon=False,fontsize=6,handletextpad=0.2,columnspacing=0.6)
im=a2.imshow(MS.loc[terms].values,aspect='auto',cmap='RdBu_r',norm=TwoSlopeNorm(0,-1.5,1.5),extent=(-0.5,8.5,-0.5,ny-0.5))
a2.set_xticks(range(9)); a2.set_xticklabels([s[-3:] for s in order],rotation=90)
for xb in (2.5,5.5): a2.axvline(xb,color='k',lw=0.8)
for i,g in enumerate(['Controle1','Controle2','Patient']): a2.text(1+3*i,ny-0.3,g,ha='center',va='bottom',fontsize=7)
a2.set_title('Per-sample module score (mean gene z-score)',loc='left',pad=14); a2.tick_params(axis='y',left=False)
c1=f4.add_axes([0.13,0.005,0.25,0.012]); cb=f4.colorbar(mpl.cm.ScalarMappable(nrm,cm),cax=c1,orientation='horizontal'); cb.set_label('GSEA NES (rank = DESeq2 Wald stat)',fontsize=6); cb.set_ticks([-2,0,2])
c2=f4.add_axes([0.62,0.005,0.25,0.012]); cb2=f4.colorbar(im,cax=c2,orientation='horizontal'); cb2.set_label('module score (z)',fontsize=6); cb2.set_ticks([-1.5,0,1.5])
panel_letter(a1,'a'); panel_letter(a2,'b')
f4.savefig('svg/fig_metabolic_modules.svg',bbox_inches='tight')
# 5) first-pass map
state_cs = state
def state_fp(g):
    v,spec=eff(g); return ('keep',v) if spec else ('ns',np.nan)
state = state_fp
draw_map(lanes,'svg/_tmp.svg')
f5=plt.gcf(); a5=f5.axes[0]
a5.set_title('Patient cells raise the SREBP lipogenic/sterol programme and lose the prostanoid axis;\nglycolysis, TCA and respiratory-chain genes mostly stay within the control range',loc='left')
for t in a5.texts:
    tx=t.get_text()
    if tx.startswith('changed in patient, but'): t.set_visible(False)
    if tx.startswith('not changed in patient'): t.set_text('not padj < 0.05 in the same direction vs both control lines')
    if tx.startswith('Respiratory chain:'): t.set_text('Respiratory chain: one box per complex, n/N = subunits patient-specific, colour = median subunit value')
for p in a5.patches:
    if p.get_hatch(): p.set_visible(False)
f5.axes[1].set_xlabel('patient log2FC (smaller of vs Ctrl1 / vs Ctrl2)',fontsize=6)
f5.savefig('svg/fig_metabolic_map.svg',bbox_inches='tight'); f5.savefig('svg/_check_fp_map.png',dpi=110,bbox_inches='tight')
os.remove('svg/_tmp.svg'); state = state_cs
for f_ in sorted(os.listdir('svg')): print(f_, os.path.getsize('svg/'+f_))

# ---- cell 37 | session 07c51fcf | 2026-10-29 13:46:45 | env rnaseq | status ok
orderI=['IL-1 / IL-18 axis','Inflammasome / pyroptosis','TLR / MyD88 signalling','NF-kB core','TNF axis','IL-6 family / JAK-STAT3','Nucleic-acid sensing (cGAS-STING / RLR)',
        'Type I IFN response (ISG)','IFN-gamma response / MHC',
        'CXC chemokines','CC chemokines','Complement','Prostanoid signalling','Alarmins / DAMPs','SASP / matrix remodelling','TGF-beta / fibro-inflammatory','Resolution / anti-inflammatory',
        'Prior RAB3GAP1 inflammation list (your xlsx)']
I={k:I[k] for k in orderI}
catI={k:('Signalling' if i<7 else 'Interferon' if i<9 else 'Effectors' if i<17 else 'Prior list') for i,k in enumerate(orderI)}
# first-pass GSEA
resI={k:gsea(rnk(dd),I).assign(contrast=k) for k,dd in contr.items()}
gsI=pd.concat(resI.values())
WI=gsI.pivot(index='Term',columns='contrast',values='NES').reindex(orderI)[cols]
QI=gsI.pivot(index='Term',columns='contrast',values='FDR').reindex(orderI)[cols]
print((WI.round(2).astype(str)+' ('+QI.round(3).astype(str)+')').to_string())
# gene table
rows=[]
for k,v in I.items():
    for g in v:
        r=dict(module=k,category=catI[k],gene=g,baseMean=g1.baseMean.get(g,np.nan))
        for lab_,dd in [('PvsC1',g1),('PvsC2',g2),('C1vsC2',g3)]:
            r[f'log2FC_{lab_}']=dd.log2FoldChange.get(g,np.nan); r[f'padj_{lab_}']=dd.padj.get(g,np.nan)
        rows.append(r)
GI=pd.DataFrame(rows)
sgn=lambda c: GI[f'padj_{c}']<0.05
GI['patient_specific']=np.where(sgn('PvsC1')&sgn('PvsC2')&(np.sign(GI.log2FC_PvsC1)==np.sign(GI.log2FC_PvsC2)),np.where(GI.log2FC_PvsC1>0,'up_in_patient','down_in_patient'),'')
st_,sp_,pm_=classify(GI,0.5)
GI['controls_similar']=st_; GI['keep']=st_&sp_
GI['patient_mean_log2FC']=(GI.log2FC_PvsC1+GI.log2FC_PvsC2)/2
LI=logn_g.reindex(GI.gene)
GI['patient_outside_control_range']=np.where((LI[pat].min(1)>LI[ctrl].max(1)).values,'above',np.where((LI[pat].max(1)<LI[ctrl].min(1)).values,'below',''))
GIu=GI.drop_duplicates('gene').copy()
print('unique genes',len(GIu),'patient-specific',(GIu.patient_specific!='').sum(),'kept',GIu.keep.sum(),'kept&outside',(GIu.keep&(GIu.patient_outside_control_range!='')).sum())
for th in (0.3,1.0):
    a_,b_,_=classify(GIu,th); print(th,(a_&b_).sum())
# control-stable GSEA
Is={k:[g for g in v if g in U.index] for k,v in I.items()}
gsrI=gsea(U['rank'],{k:v for k,v in Is.items() if len(v)>=4}); gsrI['n_genes_total']=gsrI.Term.map(lambda t:len(I[t]))
print(gsrI.sort_values('pval')[['Term','size','n_genes_total','NES','pval','FDR']].round(3).to_string())
print('not tested:',[k for k,v in Is.items() if len(v)<4])

# ---- cell 39 | session 07c51fcf | 2026-10-29 13:47:27 | env rnaseq | status ok
print(GIu.set_index('gene').loc[['IL33','IL18','C5AR2','EREG','GBP5','CD4','BIRC7','CD14','CFD'],['baseMean','log2FC_C1vsC2','padj_C1vsC2','patient_mean_log2FC']].round(4))
pmin=np.minimum(GIu.log2FC_PvsC1.abs(),GIu.log2FC_PvsC2.abs())
alt=(GIu.patient_specific!='')&(GIu.log2FC_C1vsC2.abs()<1)&(pmin>=3*GIu.log2FC_C1vsC2.abs())
GIu['alt_rule_patient_3x_ctrl']=alt
print('alt rule',alt.sum(),'extra vs keep:',sorted(set(GIu.gene[alt])-set(GIu.gene[GIu.keep])))

# ---- cell 40 | session 07c51fcf | 2026-10-29 13:48:20 | env rnaseq | status ok
os.makedirs('infl',exist_ok=True)
apply_figure_style(sizes=(8,7,6)); mpl.rcParams['svg.fonttype']='none'
def savefig2(f,name):
    f.savefig(f'infl/{name}.png',dpi=300,bbox_inches='tight'); f.savefig(f'infl/{name}.svg',bbox_inches='tight')
# ---------- 1. module dot-plot + per-sample scores
termsI=orderI; nyI=len(termsI)
MSI=pd.DataFrame({k:Z.loc[v].mean() for k,v in I.items()}).T
def short(t): return t.replace(' (your xlsx)','\n(your xlsx)') if 'Prior' in t else t
f1,(a1,a2)=plt.subplots(1,2,figsize=(7.4,5.6),gridspec_kw=dict(width_ratios=[1,1.3],wspace=0.05),sharey=True)
yI=np.arange(nyI)[::-1]; ym=dict(zip(termsI,yI))
for xi,c in enumerate(cols):
    for t in termsI:
        nes=WI.loc[t,c]; q=QI.loc[t,c]
        if np.isnan(nes): a1.text(xi,ym[t],'n.t.',ha='center',va='center',fontsize=6,color='0.5'); continue
        s=20+60*min(-np.log10(q),3)/3
        a1.scatter(xi,ym[t],s=s,c=[cm(nrm(nes))],edgecolors='k' if q<0.05 else '0.6',linewidths=1.2 if q<0.05 else 0.4,zorder=3)
a1.set_xticks(range(3)); a1.set_xticklabels(['Patient\nvs Ctrl1','Patient\nvs Ctrl2','Ctrl1\nvs Ctrl2'])
a1.set_yticks(yI); a1.set_yticklabels([short(t) for t in termsI]); a1.set_xlim(-0.6,2.6); a1.set_ylim(-0.8,nyI-0.2)
bounds=[7,9,17]
for b in bounds:
    for a in (a1,a2): a.axhline(nyI-b-0.5,color='0.5',lw=0.6,ls='--')
a1.axvline(1.5,color='0.8',lw=0.6)
for lbl,top in [('Signalling',0),('Interferon',7),('Effectors',9),('Prior list',17)]:
    a1.text(2.58,nyI-top-0.6,lbl,ha='right',va='top',color='0.35',fontsize=6)
a1.set_title('NF-κB, TLR and interferon/MHC\nmodules rise vs both controls',loc='left')
for qv,lb in [(0.5,'0.5'),(0.05,'0.05'),(0.001,'≤0.001')]:
    a1.scatter([],[],s=20+60*min(-np.log10(qv),3)/3,c='w',edgecolors='k' if qv<=0.05 else '0.6',label=f'FDR {lb}')
a1.legend(loc='upper center',bbox_to_anchor=(0.5,-0.1),ncol=3,frameon=False,fontsize=6,handletextpad=0.2,columnspacing=0.6)
im=a2.imshow(MSI.loc[termsI].values,aspect='auto',cmap='RdBu_r',norm=TwoSlopeNorm(0,-1.5,1.5),extent=(-0.5,8.5,-0.5,nyI-0.5))
a2.set_xticks(range(9)); a2.set_xticklabels([s[-3:] for s in order],rotation=90)
for xb in (2.5,5.5): a2.axvline(xb,color='k',lw=0.8)
for i,g in enumerate(['Controle1','Controle2','Patient']): a2.text(1+3*i,nyI-0.3,g,ha='center',va='bottom',fontsize=7)
a2.set_title('Per-sample module score (mean gene z-score)',loc='left',pad=14); a2.tick_params(axis='y',left=False)
c1=f1.add_axes([0.16,-0.03,0.22,0.012]); cb=f1.colorbar(mpl.cm.ScalarMappable(nrm,cm),cax=c1,orientation='horizontal'); cb.set_label('GSEA NES (rank = DESeq2 Wald stat)',fontsize=6); cb.set_ticks([-2,0,2])
c2=f1.add_axes([0.62,-0.03,0.25,0.012]); cb2=f1.colorbar(im,cax=c2,orientation='horizontal'); cb2.set_label('module score (z)',fontsize=6); cb2.set_ticks([-1.5,0,1.5])
panel_letter(a1,'a'); panel_letter(a2,'b')
savefig2(f1,'fig_inflammation_modules'); print('f1 ok')

# ---- cell 41 | session 07c51fcf | 2026-10-29 13:48:56 | env rnaseq | status ok
dI=GIu.dropna(subset=['log2FC_C1vsC2','patient_mean_log2FC'])
othI=dI[~dI.keep]; psI=othI[othI.patient_specific!='']; kkI=dI[dI.keep]
YL=(-7.5,6.5)
f2,ax=plt.subplots(figsize=(5.8,4.8))
ax.axvspan(-0.5,0.5,color='0.92',zorder=0)
ax.scatter(othI.log2FC_C1vsC2,othI.patient_mean_log2FC,s=8,c='0.75',lw=0,label='other inflammation genes',zorder=1)
ax.scatter(psI.log2FC_C1vsC2,psI.patient_mean_log2FC,s=10,facecolors='none',edgecolors='0.45',lw=0.5,label='patient-specific, but controls differ',zorder=2)
ax.scatter(kkI.log2FC_C1vsC2,kkI.patient_mean_log2FC,s=16,c=np.where(kkI.patient_mean_log2FC>0,CU,CD),lw=0.3,edgecolors='k',label='kept: controls similar, patient changed',zorder=3)
ax.axhline(0,color='0.5',lw=0.5); ax.axvline(0,color='0.5',lw=0.5)
def stack(vals,gap):
    ys=list(vals)
    for i in range(1,len(ys)):
        if ys[i-1]-ys[i]<gap: ys[i]=ys[i-1]-gap
    return ys
labI=kkI[kkI.patient_mean_log2FC.abs()>1.2].sort_values('patient_mean_log2FC',ascending=False)
for y_,(_,r) in zip(stack(labI.patient_mean_log2FC,0.45),labI.iterrows()):
    ax.annotate(r.gene,(r.log2FC_C1vsC2,r.patient_mean_log2FC),xytext=(1.25,y_),fontsize=6,style='italic',ha='left',va='center',arrowprops=dict(arrowstyle='-',lw=0.4,color='0.4',shrinkA=0,shrinkB=2))
# large patient effects excluded because controls differ significantly (but < 0.5 or small)
big=psI[(psI.patient_mean_log2FC.abs()>4)].sort_values('patient_mean_log2FC',ascending=False)
for y_,(_,r) in zip(stack(big.patient_mean_log2FC,0.45),big.iterrows()):
    ax.annotate(r.gene,(r.log2FC_C1vsC2,r.patient_mean_log2FC),xytext=(-3.0,y_),fontsize=6,style='italic',ha='right',va='center',color='0.35',arrowprops=dict(arrowstyle='-',lw=0.4,color='0.6',shrinkA=0,shrinkB=2))
ax.set_xlim(-6,4.2); ax.set_ylim(*YL)
ax.set_xlabel('control difference, log2FC Ctrl1 vs Ctrl2'); ax.set_ylabel('patient change, mean log2FC vs both controls')
ax.set_title(f'{len(kkI)} of {(dI.patient_specific!="").sum()} patient-specific inflammation genes have similar controls',loc='left')
ax.text(0,YL[0]+0.15,'controls similar\n|log2FC| < 0.5, padj ≥ 0.05',ha='center',va='bottom',fontsize=6,color='0.35')
ax.text(-5.9,YL[1]-0.2,'grey labels: large patient change,\nexcluded because Ctrl1 ≠ Ctrl2',fontsize=6,color='0.35',va='top')
ax.legend(loc='lower right',frameon=False,fontsize=6,bbox_to_anchor=(1.0,0.0))
savefig2(f2,'fig_inflammation_control_vs_patient_scatter')
print(list(labI.gene), list(big.gene))
print(dI.log2FC_C1vsC2.min(),dI.log2FC_C1vsC2.max(),dI.patient_mean_log2FC.min(),dI.patient_mean_log2FC.max())

# ---- cell 44 | session 07c51fcf | 2026-10-29 13:51:16 | env rnaseq | status ok
def kept_heatmap(GU, setorder, catorder, title, name):
    k=GU[GU.keep].copy()
    k['c_o']=k.category.map({c:i for i,c in enumerate(catorder)}); k['m_o']=k.module.map({m:i for i,m in enumerate(setorder)})
    k=k.sort_values(['c_o','m_o','patient_mean_log2FC'],ascending=[True,True,False]); n=len(k)
    Zk=Z.loc[k.gene,order]
    f,(axh,axb)=plt.subplots(1,2,figsize=(5.6,0.14*n+1.6),gridspec_kw=dict(width_ratios=[9,2.2],wspace=0.04),sharey=True)
    im=axh.imshow(Zk.values,aspect='auto',cmap='RdBu_r',norm=TwoSlopeNorm(0,-2,2),extent=(-0.5,8.5,n-0.5,-0.5))
    axh.set_yticks(range(n)); axh.set_yticklabels(k.gene,fontstyle='italic',fontsize=6)
    axh.set_xticks(range(9)); axh.set_xticklabels([s[-3:] for s in order],rotation=90)
    for xb in (2.5,5.5): axh.axvline(xb,color='k',lw=0.8)
    for i,g in enumerate(['Controle1','Controle2','Patient']): axh.text(1+3*i,-0.9,g,ha='center',va='bottom',fontsize=7)
    prev=None
    for i,m_ in enumerate(k.module):
        if m_!=prev and i>0:
            axh.axhline(i-0.5,color='w',lw=1.0); axb.axhline(i-0.5,color='0.8',lw=0.5)
        prev=m_
    pc=None
    for i,c_ in enumerate(k.category):
        if c_!=pc:
            if i>0:
                for a in (axh,axb): a.axhline(i-0.5,color='k',lw=1.2)
            axh.text(-4.2,i-0.3,c_.upper(),fontsize=6.5,weight='bold',color='0.3',va='top',ha='left')
            pc=c_
    axb.barh(range(n),k.patient_mean_log2FC,color=np.where(k.patient_mean_log2FC>0,CU,CD),height=0.7)
    axb.axvline(0,color='0.4',lw=0.5); axb.set_xlabel('patient\nmean log2FC'); axb.tick_params(axis='y',left=False)
    lim=max(2.5,np.ceil(k.patient_mean_log2FC.abs().max())); axb.set_xlim(-lim,lim)
    mods=k.groupby('module',sort=False).apply(lambda x:np.where(k.module.values==x.name)[0].mean())
    for m_,yc in mods.items(): axb.text(lim*1.08,yc,m_,fontsize=5.5,va='center',ha='left',color='0.3')
    axh.set_title(title,loc='left',pad=20)
    cax=f.add_axes([0.16,0.02,0.3,0.008]); cb=f.colorbar(im,cax=cax,orientation='horizontal'); cb.set_label('z-score of log2 normalised counts (9 samples)',fontsize=6); cb.set_ticks([-2,0,2])
    savefig2(f,name); return k
kIo=kept_heatmap(GIu,orderI,['Signalling','Interferon','Effectors','Prior list'],f'{GIu.keep.sum()} inflammation genes stable between controls and changed in patient','fig_inflammation_control_stable_heatmap')
print(len(kIo))

# ---- cell 45 | session 07c51fcf | 2026-10-29 13:51:38 | env rnaseq | status ok
gIu=GIu.set_index('gene')
def st_fp_I(g):
    if g not in gIu.index: return 'na',np.nan
    r=gIu.loc[g]
    if r.patient_specific=='': return 'ns',np.nan
    a,b=r.log2FC_PvsC1,r.log2FC_PvsC2; return 'keep',(a if abs(a)<abs(b) else b)
def st_cs_I(g):
    if g not in gIu.index: return 'na',np.nan
    r=gIu.loc[g]
    if r.keep: return 'keep',r.patient_mean_log2FC
    if r.patient_specific!='': return 'ctrl_differ',r.patient_mean_log2FC
    return 'ns',np.nan
lanesI=[
 ('SIGNALLING','IL-1 / TLR → NF-κB',['IL1R1','IL1RAP','TLR4','CD14','MYD88','IRAK4','TRAF6','IKBKB','NFKBIA','RELA'],'IL-1 / LPS','NF-κB'),
 ('SIGNALLING','TNF → NF-κB (both arms)',['TNFRSF1A','TRADD','TRAF2','TNFAIP3','NFKB1','NFKB2','RELB','BCL3','NFKBIE'],'TNF','target genes'),
 ('SIGNALLING','Inflammasome',['NLRP3','NEK7','PYCARD','CASP1','CASP4','GSDMD','IL1B','IL18'],'DAMP','IL-1β / pyroptosis'),
 ('SIGNALLING','IL-6 family → STAT3',['IL6','IL6R','IL6ST','OSMR','JAK1','STAT3','SOCS3','CEBPB','CEBPD'],'IL-6 / OSM','acute phase'),
 ('SIGNALLING','Nucleic-acid sensing',['CGAS','STING1','IFIH1','DDX58','MAVS','TBK1','IRF3','IRF7'],'DNA / RNA','IFN-β'),
 ('INTERFERON','Type I IFN response',['IFNAR1','IFNAR2','STAT1','STAT2','IRF9','ISG15','OAS1','MX1','IFI27'],'IFN-α/β','ISGs'),
 ('INTERFERON','IFN-γ response / MHC',['IFNGR1','IFNGR2','IRF1','GBP2','GBP5','CIITA','PSMB8','TAP1','HLA-C'],'IFN-γ','antigen presentation'),
 ('EFFECTORS','Chemokines',['CXCL1','CXCL2','CXCL8','CXCL12','CXCL14','CCL2','CCL7','CCL8'],'','leukocyte recruitment'),
 ('EFFECTORS','Complement',['C1R','C1S','C3','CFB','CFD','CFH','C5AR1','C5AR2','CD55'],'','opsonisation'),
 ('EFFECTORS','Prostanoids',['PLA2G4A','PTGS2','PTGES','PTGER2','PTGER4','HPGD'],'membrane PL','PGE₂ signalling'),
 ('EFFECTORS','Alarmins / SASP',['IL33','IL1RL1','HMGB1','S100A4','MMP1','MMP3','SERPINE1','PLAU','CDKN1A'],'','tissue damage'),
 ('EFFECTORS','TGF-β / resolution',['TGFB3','TGFBR1','SMAD3','ACTA2','IL1RN','ANXA1','ZFP36','DUSP1','TNFAIP6'],'','repair / brake'),
]
print('missing in data:',[g for l in lanesI for g in l[2] if g not in gIu.index and g not in allg])
print('in data but not in modules:',[g for l in lanesI for g in l[2] if g not in gIu.index and g in allg])

# ---- cell 46 | session 07c51fcf | 2026-10-29 13:52:18 | env rnaseq | status ok
def draw_map_generic(lanes_, statefn, title, legend_items, cbar_label, name, foot=None):
    blocks=list(dict.fromkeys(l[0] for l in lanes_))
    f,ax=plt.subplots(figsize=(8.6,6.4)); ax.set_axis_off()
    bw,bh,gap=1.0,0.62,0.22; x0=5.2; y=0.0; prevb=None
    for blk,lab_,genes,start,end in lanes_:
        if blk!=prevb:
            if prevb is not None: y-=0.55
            ax.text(0,y,blk,fontsize=7,weight='bold',color='0.3',va='center'); y-=0.8; prevb=blk
        ax.text(0,y,lab_,ha='left',va='center',fontsize=7)
        if start: ax.text(x0-0.12,y,start,ha='right',va='center',fontsize=6,style='italic',color='0.35')
        for j,g in enumerate(genes):
            xx=x0+j*(bw+gap); s_,v=statefn(g)
            if s_=='keep': fc,ec,ls,h=cm(nrm2(v)),'k','-',None
            elif s_=='ctrl_differ': fc,ec,ls,h='0.88','0.5','-','//////'
            elif s_=='na': fc,ec,ls,h='0.97','0.8',(0,(1,1.5)),None
            else: fc,ec,ls,h='white','0.6',(0,(2,1.5)),None
            ax.add_patch(mpl.patches.FancyBboxPatch((xx,y-bh/2),bw,bh,boxstyle='round,pad=0.02',fc=fc,ec=ec,lw=0.6,ls=ls,hatch=h))
            tc='white' if (s_=='keep' and abs(v)>1.3) else ('0.55' if s_=='na' else 'k')
            ax.text(xx+bw/2,y,g,ha='center',va='center',fontsize=5.4 if len(g)>6 else 6,style='italic',color=tc,
                    bbox=dict(fc='0.88',ec='none',pad=0.3) if s_=='ctrl_differ' else None)
            if j<len(genes)-1: ax.annotate('',(xx+bw+gap,y),(xx+bw,y),arrowprops=dict(arrowstyle='-|>',lw=0.5,color='0.4',mutation_scale=5))
        ax.text(x0+len(genes)*(bw+gap)-gap+0.12,y,end,ha='left',va='center',fontsize=6,style='italic',color='0.35')
        y-=1.0
    y-=0.3
    for fc,ec,ls,h,txt in legend_items:
        ax.add_patch(mpl.patches.FancyBboxPatch((0.05,y-0.18),0.6,0.36,boxstyle='round,pad=0.02',fc=fc,ec=ec,lw=0.6,ls=ls,hatch=h))
        ax.text(0.85,y,txt,fontsize=6,va='center'); y-=0.55
    if foot: ax.text(0.05,y,foot,fontsize=6,va='center',color='0.3'); y-=0.5
    ax.set_xlim(-0.1,x0+10*(bw+gap)+2.0); ax.set_ylim(y-0.2,0.6)
    ax.set_title(title,loc='left')
    cax=f.add_axes([0.62,0.085,0.28,0.014]); cb=f.colorbar(mpl.cm.ScalarMappable(nrm2,cm),cax=cax,orientation='horizontal')
    cb.set_label(cbar_label,fontsize=6,labelpad=2); cb.set_ticks([-2,-1,0,1,2])
    savefig2(f,name); return f
L_ns=('white','0.6',(0,(2,1.5)),None,'not padj < 0.05 in the same direction vs both controls')
L_cd=('0.88','0.5','-','//////','changed in patient, but Ctrl1 ≠ Ctrl2 (excluded)')
L_na=('0.97','0.8',(0,(1,1.5)),None,'not expressed (filtered, rowSum < 10)')
draw_map_generic(lanesI,st_fp_I,'Patient fibroblasts shift up NF-κB, TLR/CD14 and interferon genes and lose\nIL-33, IL-18, complement factor D and the prostanoid axis (all genes changed vs both controls)',
                 [L_ns],'patient log2FC (smaller of vs Ctrl1 / vs Ctrl2)','fig_inflammation_map',
                 foot='colour scale saturates at ±2; full values in the workbook')
draw_map_generic(lanesI,st_cs_I,'With controls required to agree, the patient keeps the NF-κB, CD14 and ISG increases and\nthe CFD/C5AR1/PLAU decreases; IL33, IL18 and prostanoid genes drop out because Ctrl1 ≠ Ctrl2',
                 [L_ns,L_cd],'patient mean log2FC (kept genes)','fig_inflammation_map_control_stable',
                 foot='colour scale saturates at ±2; full values in the workbook')
print('ok', [ (g,st_fp_I(g)) for g in ['IL33','IL18','CFD','PTGES','IL1B','IL6','CXCL8','CCL2']])

# ---- cell 49 | session 07c51fcf | 2026-10-29 13:57:57 | env rnaseq | status ok
MG = {
'Microglia identity (homeostatic)':['P2RY12','P2RY13','TMEM119','CX3CR1','SALL1','GPR34','OLFML3','HEXB','CSF1R','SPI1','IRF8','MAFB','SIGLEC8','FCRLS','SLC2A5','CD33'],
'Myeloid / phagocytic machinery':['PTPRC','AIF1','ITGAM','ITGB2','CD68','TREM2','TYROBP','FCGR1A','FCER1G','LY86','MERTK','AXL','CD14','TLR4','CD4','C1QA','C1QB','C1QC','LYZ'],
'Disease-associated microglia (DAM) genes':['APOE','LPL','CST7','CLEC7A','ITGAX','SPP1','CD9','LGALS3','GPNMB','CTSD','CTSB','CD74','HLA-DRA','CIITA','GBP5'],
'Signals to microglia: growth & survival':['CSF1','IL34','TGFB1','TGFB2','TGFB3','GDF15'],
'Signals to microglia: "don\'t-eat-me" / calming':['CX3CL1','CD200','CD47','CD22','SIGLEC10'],
'Signals to microglia: alarmins & cytokines':['IL33','IL18','IL1A','IL1B','IL6','TNF','CCL2','CCL7','CCL8','CXCL12','CXCL14','IL1RN'],
'Signals to microglia: complement / pruning':['C1R','C1S','C3','C4A','C4B','CFB','CFD','CFH','C5AR1','C5AR2','C3AR1','CD55','CD59','SERPING1'],
'Signals to microglia: phagocytosis ligands':['GAS6','PROS1','MFGE8','CALR','APOE','LRP1','ANXA1'],
'Microglial receptors for these signals':['IL1RL1','IL18R1','TGFBR1','TGFBR2','SIRPA','CD200R1','CCR2','CXCR4','CR1','CR2'],
}
rows=[]
cm_mean = norm.copy(); 
nm = name.reindex(norm.index)
for k,v in MG.items():
    for g in v:
        r=dict(group=k,gene=g)
        ids = nm[nm==g].index
        if len(ids)==0:
            r.update(detected='not detected (filtered or absent)'); rows.append(r); continue
        idd = norm.loc[ids].sum(1).idxmax()
        r['mean_norm_Controle1']=norm.loc[idd,[s for s in order if grp[s]=='Controle1']].mean()
        r['mean_norm_Controle2']=norm.loc[idd,[s for s in order if grp[s]=='Controle2']].mean()
        r['mean_norm_Patient']=norm.loc[idd,pat].mean()
        for lab_,dd in [('PvsC1',g1),('PvsC2',g2),('C1vsC2',g3)]:
            r[f'log2FC_{lab_}']=dd.log2FoldChange.get(g,np.nan); r[f'padj_{lab_}']=dd.padj.get(g,np.nan)
        mx=max(r['mean_norm_Controle1'],r['mean_norm_Controle2'],r['mean_norm_Patient'])
        r['detected']='expressed (≥50)' if mx>=50 else ('low (10-50)' if mx>=10 else 'trace (<10)')
        rows.append(r)
MGt=pd.DataFrame(rows)
s1=(MGt.padj_PvsC1<0.05)&(MGt.padj_PvsC2<0.05)&(np.sign(MGt.log2FC_PvsC1)==np.sign(MGt.log2FC_PvsC2))
MGt['patient_specific']=np.where(s1,np.where(MGt.log2FC_PvsC1>0,'up','down'),'')
st__=((MGt.padj_C1vsC2>=0.05)|MGt.padj_C1vsC2.isna())&(MGt.log2FC_C1vsC2.abs()<0.5)
MGt['keep_control_stable']=s1&st__
MGt['patient_mean_log2FC']=(MGt.log2FC_PvsC1+MGt.log2FC_PvsC2)/2
pd.set_option('display.width',250)
print(MGt[['group','gene','detected','mean_norm_Controle1','mean_norm_Controle2','mean_norm_Patient','patient_mean_log2FC','log2FC_C1vsC2','patient_specific','keep_control_stable']].round(2).to_string())

# ---- cell 50 | session 07c51fcf | 2026-10-29 13:59:03 | env rnaseq | status ok
os.makedirs('mg',exist_ok=True)
idg=['P2RY12','CX3CR1','TREM2','TYROBP','AIF1','ITGAM','C1QA','IRF8','SPI1','PTPRC','GPR34','CSF1R','SALL1','TMEM119']
# panel b: patient-specific, expressed in at least one group (>=50 or low 10-50)
pb=MGt[(MGt.patient_specific!='')&(MGt.detected!='trace (<10)')&(~MGt.group.str.startswith('Microglia identity')|MGt.gene.isin(['CSF1R']))].drop_duplicates('gene').copy()
grp_short={'Myeloid / phagocytic machinery':'Myeloid / innate sensing','Disease-associated microglia (DAM) genes':'DAM-type genes',
 'Signals to microglia: growth & survival':'Growth / survival cues','Signals to microglia: "don\'t-eat-me" / calming':'"Don\'t-eat-me" cues',
 'Signals to microglia: alarmins & cytokines':'Alarmins / cytokines','Signals to microglia: complement / pruning':'Complement / pruning',
 'Signals to microglia: phagocytosis ligands':'Phagocytosis ligands','Microglial receptors for these signals':'Receptors (IL-33, TGF-β, SIRPα)',
 'Microglia identity (homeostatic)':'Microglia identity'}
pb['g']=pb.group.map(grp_short)
gorder=['Alarmins / cytokines','Complement / pruning','Phagocytosis ligands','Growth / survival cues','"Don\'t-eat-me" cues','Receptors (IL-33, TGF-β, SIRPα)','Myeloid / innate sensing','DAM-type genes','Microglia identity']
pb['go']=pb.g.map({g:i for i,g in enumerate(gorder)})
pb=pb.sort_values(['go','patient_mean_log2FC']).reset_index(drop=True)
n=len(pb); print(n)
f,(axA,axB)=plt.subplots(1,2,figsize=(7.4,6.2),gridspec_kw=dict(width_ratios=[1,1.5],wspace=0.75))
# A: identity markers
idt=MGt.set_index('gene').loc[idg]
yy=np.arange(len(idg))[::-1]
gc={'Controle1':'#9e9e9e','Controle2':'#5f5f5f','Patient':'#7b3294'}
for j,(gname,col) in enumerate([('Controle1','mean_norm_Controle1'),('Controle2','mean_norm_Controle2'),('Patient','mean_norm_Patient')]):
    vals=idt[col].fillna(0).values+1
    axA.scatter(vals,yy+(j-1)*0.22,s=14,c=gc[gname],label=gname,zorder=3,lw=0)
axA.set_xscale('log'); axA.set_xlim(0.7,1e5)
axA.set_xticks([1,10,100,1e3,1e4,1e5]); axA.set_xticklabels(['0','10','100','1k','10k','100k'])
axA.axvspan(0.7,11,color='0.93',zorder=0)
axA.set_yticks(yy); axA.set_yticklabels(idg,fontstyle='italic')
axA.set_xlabel('mean normalised count + 1')
axA.text(1.2,len(idg)-0.4,'absent / trace',fontsize=6,color='0.4',va='bottom')
axA.set_title('Core microglia identity genes\nare absent (fibroblasts)',loc='left')
axA.legend(frameon=False,fontsize=6,loc='lower right')
# B: lollipop
yb=np.arange(n)[::-1]
for i,r in pb.iterrows():
    y_=yb[i]; v=r.patient_mean_log2FC; c=CU if v>0 else CD
    axB.plot([0,v],[y_,y_],color='0.7',lw=0.8,zorder=1)
    axB.scatter(v,y_,s=26,facecolors=c if r.keep_control_stable else 'white',edgecolors=c,lw=1.1,zorder=3)
axB.axvline(0,color='0.4',lw=0.6)
axB.set_yticks(yb); axB.set_yticklabels(pb.gene,fontstyle='italic',fontsize=6)
prev=None
for i,r in pb.iterrows():
    if r.g!=prev:
        if i>0: axB.axhline(yb[i]+0.5,color='0.85',lw=0.5)
        prev=r.g
mids=pb.groupby('g',sort=False).apply(lambda x: yb[x.index].mean())
xr=8.6
for g_,ym_ in mids.items(): axB.text(xr,ym_,g_,fontsize=5.8,color='0.3',va='center',ha='left')
axB.set_xlim(-7.6,8.4); axB.set_xlabel('patient mean log2FC vs both controls')
axB.set_title('Microglia-relevant signals changed in patient',loc='left')
axB.scatter([],[],s=26,facecolors='0.3',edgecolors='0.3',label='controls similar (kept)')
axB.scatter([],[],s=26,facecolors='white',edgecolors='0.3',lw=1.1,label='Ctrl1 ≠ Ctrl2')
axB.legend(frameon=False,fontsize=6,loc='lower left',bbox_to_anchor=(0,-0.02))
panel_letter(axA,'a'); panel_letter(axB,'b')
f.savefig('mg/fig_microglia_relevant_genes.png',dpi=300,bbox_inches='tight'); f.savefig('mg/fig_microglia_relevant_genes.svg',bbox_inches='tight')
print(list(pb.gene))

# ---- cell 52 | session 07c51fcf | 2026-10-29 14:05:22 | env rnaseq | status ok
def clean_sets(sets):
    out={}
    for k,v in sets.items():
        out[k]=list(dict.fromkeys(g for g in v if g in allg))
    return out
def build_theme(sets, catmap):
    res={k:gsea(rnk(dd),{a:b for a,b in sets.items() if len(b)>=4}).assign(contrast=k) for k,dd in contr.items()}
    gs_=pd.concat(res.values())
    W_=gs_.pivot(index='Term',columns='contrast',values='NES').reindex(list(sets))[cols]
    Q_=gs_.pivot(index='Term',columns='contrast',values='FDR').reindex(list(sets))[cols]
    rows=[]
    for k,v in sets.items():
        for g in v:
            r=dict(module=k,category=catmap[k],gene=g,baseMean=g1.baseMean.get(g,np.nan))
            for lab_,dd in [('PvsC1',g1),('PvsC2',g2),('C1vsC2',g3)]:
                r[f'log2FC_{lab_}']=dd.log2FoldChange.get(g,np.nan); r[f'padj_{lab_}']=dd.padj.get(g,np.nan)
            rows.append(r)
    G=pd.DataFrame(rows)
    sg=lambda c: G[f'padj_{c}']<0.05
    G['patient_specific']=np.where(sg('PvsC1')&sg('PvsC2')&(np.sign(G.log2FC_PvsC1)==np.sign(G.log2FC_PvsC2)),np.where(G.log2FC_PvsC1>0,'up_in_patient','down_in_patient'),'')
    a_,b_,_=classify(G,0.5); G['controls_similar']=a_; G['keep']=a_&b_
    G['patient_mean_log2FC']=(G.log2FC_PvsC1+G.log2FC_PvsC2)/2
    L_=logn_g.reindex(G.gene)
    G['patient_outside_control_range']=np.where((L_[pat].min(1)>L_[ctrl].max(1)).values,'above',np.where((L_[pat].max(1)<L_[ctrl].min(1)).values,'below',''))
    pmn=np.minimum(G.log2FC_PvsC1.abs(),G.log2FC_PvsC2.abs())
    G['alt_rule_patient_3x_ctrl']=(G.patient_specific!='')&(G.log2FC_C1vsC2.abs()<1)&(pmn>=3*G.log2FC_C1vsC2.abs())
    Gu=G.drop_duplicates('gene').copy()
    ss={k:[g for g in v if g in U.index] for k,v in sets.items()}
    gsr_=gsea(U['rank'],{k:v for k,v in ss.items() if len(v)>=4}); gsr_['n_genes_total']=gsr_.Term.map(lambda t:len(sets[t]))
    MS_=pd.DataFrame({k:Z.loc[v].mean() for k,v in sets.items() if len(v)>0}).T
    return dict(sets=sets,cat=catmap,gs=gs_,W=W_,Q=Q_,G=G,Gu=Gu,gsr=gsr_,MS=MS_,untested=[k for k,v in ss.items() if len(v)<4])
def summarize(T):
    print((T['W'].round(2).astype(str)+' ('+T['Q'].round(3).astype(str)+')').to_string())
    Gu=T['Gu']; dd=Gu.dropna(subset=['log2FC_C1vsC2'])
    print('genes',len(Gu),'patient-specific (testable)',(dd.patient_specific!='').sum(),'kept',Gu.keep.sum())
    print(T['gsr'].sort_values('pval')[['Term','size','n_genes_total','NES','pval','FDR']].round(3).to_string())
TR = {
'Warburg Micro / RAB3GAP-RAB18 complex':['RAB3GAP1','RAB3GAP2','RAB18','TBC1D20','ZW10','NBAS','RINT1','STX18','USE1','BNIP1','RAB3A','RAB3B','RAB3D','RAB3IP'],
'ER exit / COPII':['SEC23A','SEC23B','SEC24A','SEC24B','SEC24C','SEC24D','SEC13','SEC31A','SAR1A','SAR1B','PREB','SEC16A','MIA3','MIA2','LMAN1','LMAN2','SURF4','TFG'],
'COPI / retrograde Golgi-ER':['COPA','COPB1','COPB2','COPG1','COPG2','COPE','COPZ1','COPZ2','ARCN1','ARF1','ARF4','GBF1','KDELR1','KDELR2','KDELR3'],
'Golgi tethers (TRAPP / COG / golgins)':['TRAPPC1','TRAPPC2','TRAPPC3','TRAPPC4','TRAPPC5','TRAPPC6A','TRAPPC8','TRAPPC9','TRAPPC10','TRAPPC11','TRAPPC12','COG1','COG2','COG3','COG4','COG5','COG6','COG7','COG8','GOLGA2','GOLGA5','GORASP1','GORASP2','USO1','GOLGB1','TRIP11'],
'Secretory Rabs':['RAB1A','RAB1B','RAB2A','RAB6A','RAB6B','RAB8A','RAB8B','RAB10','RAB27A','RAB27B','RAB26','RAB37','RAB13'],
'Exocytosis / SNAREs / exocyst':['STX3','STX4','STX6','STX7','STX12','SNAP23','SNAP29','VAMP3','VAMP4','VAMP7','VAMP8','STXBP2','STXBP3','EXOC1','EXOC2','EXOC3','EXOC4','EXOC5','EXOC6','EXOC7','EXOC8'],
'Endocytosis (clathrin / caveolae)':['CLTC','CLTA','CLTB','AP2A1','AP2A2','AP2B1','AP2M1','AP2S1','DNM1','DNM2','EPN1','PICALM','FCHO2','CAV1','CAV2','CAVIN1','CAVIN2','CAVIN3'],
'Early / recycling endosome':['RAB5A','RAB5B','RAB5C','EEA1','RABEP1','RABGEF1','RAB4A','RAB4B','RAB11A','RAB11B','RAB11FIP1','RAB11FIP5','RAB35','ARF6','SNX1','SNX2','SNX3','SNX27'],
'Retromer / retriever / WASH':['VPS26A','VPS26B','VPS29','VPS35','VPS26C','VPS35L','CCDC93','CCDC22','COMMD1','COMMD3','WASHC1','WASHC2C','WASHC3','WASHC4','WASHC5'],
'ESCRT / multivesicular body':['TSG101','VPS28','VPS37A','VPS37B','HGS','STAM','CHMP1A','CHMP1B','CHMP2A','CHMP2B','CHMP3','CHMP4B','CHMP5','CHMP6','VPS4A','VPS4B','PDCD6IP'],
'Late endosome / HOPS':['RAB7A','RAB9A','RILP','VPS11','VPS16','VPS18','VPS33A','VPS39','VPS41','PLEKHM1','ARL8B','NPC1','NPC2'],
'Lysosome / V-ATPase / TFEB':['LAMP1','LAMP2','CD63','CTSB','CTSD','CTSL','GBA','HEXA','HEXB','ATP6V1A','ATP6V1B2','ATP6V0A1','ATP6V0D1','ATP6AP1','ATP6AP2','TFEB','TFE3','MCOLN1'],
'Autophagy core':['ULK1','ATG13','RB1CC1','ATG101','BECN1','PIK3C3','PIK3R4','ATG14','UVRAG','WIPI1','WIPI2','ATG2A','ATG9A','ATG5','ATG12','ATG16L1','ATG7','ATG3','ATG4B','MAP1LC3A','MAP1LC3B','GABARAP','GABARAPL1','GABARAPL2'],
'Selective autophagy receptors':['SQSTM1','NBR1','OPTN','CALCOCO2','TAX1BP1','FUNDC1','BNIP3','BNIP3L','PINK1','PRKN','FAM134B','RETREG1','TEX264','CCPG1'],
'ER-lipid droplet contacts (RAB18-linked)':['RAB18','PLIN2','PLIN3','BSCL2','FITM2','ZFYVE1','SPART','FAF2','AUP1','LDAH','PNPLA2','ACSL3'],
'ER shaping & membrane contact sites':['RTN1','RTN3','RTN4','REEP1','REEP5','ATL1','ATL2','ATL3','LNPK','CKAP4','VAPA','VAPB','OSBP','OSBPL5','OSBPL8','STARD3','PDZD8','MFN2','ESYT1','ESYT2'],
'Microtubule motors & adaptors':['KIF5A','KIF5B','KIF5C','KIF1A','KIF1B','KIF1C','KIF3A','KIF13A','DYNC1H1','DYNC1I2','DYNLL1','DCTN1','DCTN2','BICD1','BICD2','HOOK1','HOOK3','MAPRE1'],
'Primary cilium / IFT':['IFT88','IFT80','IFT57','IFT20','IFT140','IFT172','BBS1','BBS2','BBS4','BBS5','BBS7','ARL13B','RAB23','RAB8A','TTC21B','KIF3B'],
}
TR=clean_sets(TR)
catTR={k:('RAB3GAP' if i==0 else 'Secretory' if i<6 else 'Endo-lysosomal' if i<12 else 'Autophagy' if i<14 else 'Organelle contacts & transport') for i,k in enumerate(TR)}
print({k:len(v) for k,v in TR.items()})
T_tr=build_theme(TR,catTR); summarize(T_tr)

# ---- cell 54 | session 07c51fcf | 2026-10-29 14:06:26 | env rnaseq | status ok
def fig_modules(T, title, name, wrap=None, figsize=(7.6,6.0)):
    sets=T['sets']; W_,Q_,MS_=T['W'],T['Q'],T['MS']; terms_=[t for t in sets if t in MS_.index]; ny_=len(terms_)
    f,(a1,a2)=plt.subplots(1,2,figsize=figsize,gridspec_kw=dict(width_ratios=[1,1.3],wspace=0.05),sharey=True)
    y_=np.arange(ny_)[::-1]; ym_=dict(zip(terms_,y_))
    for xi,c in enumerate(cols):
        for t in terms_:
            nes=W_.loc[t,c]; q=Q_.loc[t,c]
            if np.isnan(nes): a1.text(xi,ym_[t],'n.t.',ha='center',va='center',fontsize=6,color='0.5'); continue
            s=20+60*min(-np.log10(q),3)/3
            a1.scatter(xi,ym_[t],s=s,c=[cm(nrm(nes))],edgecolors='k' if q<0.05 else '0.6',linewidths=1.2 if q<0.05 else 0.4,zorder=3)
    a1.set_xticks(range(3)); a1.set_xticklabels(['Patient\nvs Ctrl1','Patient\nvs Ctrl2','Ctrl1\nvs Ctrl2'])
    a1.set_yticks(y_); a1.set_yticklabels([wrap(t) if wrap else t for t in terms_]); a1.set_xlim(-0.6,2.6); a1.set_ylim(-0.8,ny_-0.2)
    cats=[T['cat'][t] for t in terms_]
    for i in range(1,ny_):
        if cats[i]!=cats[i-1]:
            for a in (a1,a2): a.axhline(ny_-i-0.5,color='0.5',lw=0.6,ls='--')
    starts=[0]+[i for i in range(1,ny_) if cats[i]!=cats[i-1]]
    for s_ in starts: a1.text(2.58,ny_-s_-0.6,cats[s_],ha='right',va='top',color='0.35',fontsize=5.5)
    a1.axvline(1.5,color='0.8',lw=0.6); a1.set_title(title,loc='left')
    for qv,lb in [(0.5,'0.5'),(0.05,'0.05'),(0.001,'≤0.001')]:
        a1.scatter([],[],s=20+60*min(-np.log10(qv),3)/3,c='w',edgecolors='k' if qv<=0.05 else '0.6',label=f'FDR {lb}')
    a1.legend(loc='upper center',bbox_to_anchor=(0.5,-0.1),ncol=3,frameon=False,fontsize=6,handletextpad=0.2,columnspacing=0.6)
    im=a2.imshow(MS_.loc[terms_].values,aspect='auto',cmap='RdBu_r',norm=TwoSlopeNorm(0,-1.5,1.5),extent=(-0.5,8.5,-0.5,ny_-0.5))
    a2.set_xticks(range(9)); a2.set_xticklabels([s[-3:] for s in order],rotation=90)
    for xb in (2.5,5.5): a2.axvline(xb,color='k',lw=0.8)
    for i,g in enumerate(['Controle1','Controle2','Patient']): a2.text(1+3*i,ny_-0.3,g,ha='center',va='bottom',fontsize=7)
    a2.set_title('Per-sample module score (mean gene z-score)',loc='left',pad=14); a2.tick_params(axis='y',left=False)
    c1=f.add_axes([0.16,-0.03,0.22,0.012]); cb=f.colorbar(mpl.cm.ScalarMappable(nrm,cm),cax=c1,orientation='horizontal'); cb.set_label('GSEA NES (rank = DESeq2 Wald stat)',fontsize=6); cb.set_ticks([-2,0,2])
    c2=f.add_axes([0.62,-0.03,0.25,0.012]); cb2=f.colorbar(im,cax=c2,orientation='horizontal'); cb2.set_label('module score (z)',fontsize=6); cb2.set_ticks([-1.5,0,1.5])
    panel_letter(a1,'a'); panel_letter(a2,'b'); savefig2(f,name); return f
def fig_scatter(T, noun, name, lab_thr=1.0, big_thr=3.0):
    Gu=T['Gu']; d_=Gu.dropna(subset=['log2FC_C1vsC2','patient_mean_log2FC'])
    o=d_[~d_.keep]; p_=o[o.patient_specific!='']; k=d_[d_.keep]
    ylo=min(-3,np.floor(d_.patient_mean_log2FC.min())-0.8); yhi=max(3,np.ceil(d_.patient_mean_log2FC.max())+0.6)
    xlo=min(-3,np.floor(d_.log2FC_C1vsC2.min())-0.3); xhi=max(3,np.ceil(d_.log2FC_C1vsC2.max())+0.3)
    f,ax=plt.subplots(figsize=(5.8,4.8)); ax.axvspan(-0.5,0.5,color='0.92',zorder=0)
    ax.scatter(o.log2FC_C1vsC2,o.patient_mean_log2FC,s=8,c='0.75',lw=0,label=f'other {noun} genes',zorder=1)
    ax.scatter(p_.log2FC_C1vsC2,p_.patient_mean_log2FC,s=10,facecolors='none',edgecolors='0.45',lw=0.5,label='patient-specific, but controls differ',zorder=2)
    ax.scatter(k.log2FC_C1vsC2,k.patient_mean_log2FC,s=16,c=np.where(k.patient_mean_log2FC>0,CU,CD),lw=0.3,edgecolors='k',label='kept: controls similar, patient changed (red up, blue down)',zorder=3)
    ax.axhline(0,color='0.5',lw=0.5); ax.axvline(0,color='0.5',lw=0.5)
    gapy=(yhi-ylo)/34
    lb=k[k.patient_mean_log2FC.abs()>lab_thr].sort_values('patient_mean_log2FC',ascending=False)
    for y_,(_,r) in zip(stack(lb.patient_mean_log2FC,gapy),lb.iterrows()):
        ax.annotate(r.gene,(r.log2FC_C1vsC2,r.patient_mean_log2FC),xytext=(xhi*0.32,y_),fontsize=6,style='italic',ha='left',va='center',arrowprops=dict(arrowstyle='-',lw=0.4,color='0.4',shrinkA=0,shrinkB=2))
    nr=p_[(p_.patient_mean_log2FC.abs()>big_thr)&(p_.log2FC_C1vsC2.abs()<1)].sort_values('patient_mean_log2FC',ascending=False)
    for y_,(_,r) in zip(stack(nr.patient_mean_log2FC,gapy),nr.iterrows()):
        ax.annotate(r.gene,(r.log2FC_C1vsC2,r.patient_mean_log2FC),xytext=(xlo*0.3,y_),fontsize=6,style='italic',ha='right',va='center',color='0.3',arrowprops=dict(arrowstyle='-',lw=0.4,color='0.55',shrinkA=0,shrinkB=2))
    ax.set_xlim(xlo,xhi); ax.set_ylim(ylo,yhi)
    ax.set_xlabel('control difference, log2FC Ctrl1 vs Ctrl2'); ax.set_ylabel('patient change, mean log2FC vs both controls')
    ax.set_title(f'{len(k)} of {(d_.patient_specific!="").sum()} patient-specific {noun} genes have similar controls',loc='left')
    ax.text(0,yhi-0.1,'controls similar\n|log2FC| < 0.5, padj ≥ 0.05',ha='center',va='top',fontsize=6,color='0.35')
    if len(nr): ax.text(xlo+0.1,ylo+0.1,f'grey labels: patient change > {2**big_thr:.0f}-fold, control difference < 2-fold,\nexcluded because Ctrl1 vs Ctrl2 is significant or |log2FC| ≥ 0.5',fontsize=6,color='0.35',va='bottom')
    ax.legend(loc='upper left',frameon=False,fontsize=6)
    savefig2(f,name); return f
def mk_states(T):
    gi_=T['Gu'].set_index('gene')
    def fp(g):
        if g not in gi_.index: return 'na',np.nan
        r=gi_.loc[g]
        if r.patient_specific=='': return 'ns',np.nan
        a,b=r.log2FC_PvsC1,r.log2FC_PvsC2; return 'keep',(a if abs(a)<abs(b) else b)
    def cs(g):
        if g not in gi_.index: return 'na',np.nan
        r=gi_.loc[g]
        if r.keep: return 'keep',r.patient_mean_log2FC
        if r.patient_specific!='': return 'ctrl_differ',r.patient_mean_log2FC
        return 'ns',np.nan
    return fp,cs
def write_book(T, fname, extra_crit):
    colsX=['category','module','gene','baseMean','log2FC_PvsC1','padj_PvsC1','log2FC_PvsC2','padj_PvsC2','log2FC_C1vsC2','padj_C1vsC2','patient_mean_log2FC','patient_specific','controls_similar','keep','patient_outside_control_range','alt_rule_patient_3x_ctrl']
    cr=crit.copy(); cr.loc[len(cr)]=['Alternative rule (column alt_rule_patient_3x_ctrl, information only)','patient-specific AND |log2FC Ctrl1 vs Ctrl2| < 1 AND smaller patient |log2FC| >= 3 x |Ctrl1 vs Ctrl2 log2FC|']
    for a,b in extra_crit: cr.loc[len(cr)]=[a,b]
    gsx=T['gs'][['contrast','Term','size','NES','pval','FDR']].rename(columns={'Term':'module'}); gsx['category']=gsx.module.map(T['cat'])
    with pd.ExcelWriter(fname) as w:
        cr.to_excel(w,'criteria',index=False)
        T['Gu'][T['Gu'].keep].sort_values(['category','module','patient_mean_log2FC'])[colsX].to_excel(w,'kept_genes',index=False)
        T['G'].sort_values(['category','module'])[colsX].to_excel(w,'all_genes_flags',index=False)
        gsx.sort_values(['contrast','FDR']).to_excel(w,'GSEA_modules_3_contrasts',index=False)
        T['gsr'][['Term','size','n_genes_total','NES','pval','FDR']].rename(columns={'Term':'module','size':'n_control_stable_genes'}).sort_values('pval').to_excel(w,'GSEA_control_stable',index=False)
        T['MS'].round(3).to_excel(w,'module_scores_per_sample')
        pd.DataFrame([(k,T['cat'][k],len(v),', '.join(v)) for k,v in T['sets'].items()],columns=['module','category','n_genes','genes']).to_excel(w,'gene_set_definitions',index=False)
print('functions ready')

# ---- cell 55 | session 07c51fcf | 2026-10-29 14:07:04 | env rnaseq | status ok
OUT='traf'; os.makedirs(OUT,exist_ok=True)
def savefig2(f,name):
    f.savefig(f'{OUT}/{name}.png',dpi=300,bbox_inches='tight'); f.savefig(f'{OUT}/{name}.svg',bbox_inches='tight')
wrapTR=lambda t: t.replace(' (TRAPP / COG / golgins)','\n(TRAPP / COG / golgins)').replace(' (RAB18-linked)','\n(RAB18-linked)')
fig_modules(T_tr,'Lysosome / V-ATPase / TFEB and late endosome\nmodules rise vs both controls','fig_trafficking_modules',wrap=wrapTR,figsize=(7.6,6.2))
fig_scatter(T_tr,'trafficking','fig_trafficking_control_vs_patient_scatter',lab_thr=0.7,big_thr=3)
kept_heatmap(T_tr['Gu'],list(TR),list(dict.fromkeys(catTR.values())),f"{T_tr['Gu'].keep.sum()} trafficking genes stable between controls and changed in patient",'fig_trafficking_control_stable_heatmap')
print('ok')

# ---- cell 56 | session 07c51fcf | 2026-10-29 14:08:01 | env rnaseq | status ok
ren={'Organelle contacts & transport':'Contacts & motors','Endo-lysosomal':'Endo-lysosome'}
for k in catTR: catTR[k]=ren.get(catTR[k],catTR[k])
T_tr['cat']=catTR
for key in ('G','Gu'): T_tr[key]['category']=T_tr[key].module.map(catTR)
def fig_scatter(T, noun, name, lab_thr=1.0, big_thr=3.0):
    Gu=T['Gu']; d_=Gu.dropna(subset=['log2FC_C1vsC2','patient_mean_log2FC'])
    o=d_[~d_.keep]; p_=o[o.patient_specific!='']; k=d_[d_.keep]
    ylo=min(-2.5,np.floor(d_.patient_mean_log2FC.min())-0.9); yhi=max(2.5,np.ceil(d_.patient_mean_log2FC.max())+1.2)
    xlo=min(-2.5,np.floor(d_.log2FC_C1vsC2.min())-0.3); xhi=max(2.5,np.ceil(d_.log2FC_C1vsC2.max())+0.3)
    f,ax=plt.subplots(figsize=(5.8,4.8)); ax.axvspan(-0.5,0.5,color='0.92',zorder=0)
    ax.scatter(o.log2FC_C1vsC2,o.patient_mean_log2FC,s=8,c='0.75',lw=0,label=f'other {noun} genes',zorder=1)
    ax.scatter(p_.log2FC_C1vsC2,p_.patient_mean_log2FC,s=10,facecolors='none',edgecolors='0.45',lw=0.5,label='patient-specific, but controls differ',zorder=2)
    ax.scatter(k.log2FC_C1vsC2,k.patient_mean_log2FC,s=16,c=np.where(k.patient_mean_log2FC>0,CU,CD),lw=0.3,edgecolors='k',label='kept: controls similar, patient changed (red up, blue down)',zorder=3)
    ax.axhline(0,color='0.5',lw=0.5); ax.axvline(0,color='0.5',lw=0.5)
    gapy=(yhi-ylo)/34
    lb=k[k.patient_mean_log2FC.abs()>lab_thr].sort_values('patient_mean_log2FC',ascending=False)
    for y_,(_,r) in zip(stack(lb.patient_mean_log2FC,gapy),lb.iterrows()):
        ax.annotate(r.gene,(r.log2FC_C1vsC2,r.patient_mean_log2FC),xytext=(xhi*0.36,y_),fontsize=6,style='italic',ha='left',va='center',arrowprops=dict(arrowstyle='-',lw=0.4,color='0.4',shrinkA=0,shrinkB=2))
    nr=p_[(p_.patient_mean_log2FC.abs()>big_thr)&(p_.log2FC_C1vsC2.abs()<1)].sort_values('patient_mean_log2FC',ascending=False)
    for y_,(_,r) in zip(stack(nr.patient_mean_log2FC,gapy),nr.iterrows()):
        ax.annotate(r.gene,(r.log2FC_C1vsC2,r.patient_mean_log2FC),xytext=(xlo*0.36,y_),fontsize=6,style='italic',ha='right',va='center',color='0.3',arrowprops=dict(arrowstyle='-',lw=0.4,color='0.55',shrinkA=0,shrinkB=2))
    ax.set_xlim(xlo,xhi); ax.set_ylim(ylo,yhi)
    ax.set_xlabel('control difference, log2FC Ctrl1 vs Ctrl2'); ax.set_ylabel('patient change, mean log2FC vs both controls')
    ax.set_title(f'{len(k)} of {(d_.patient_specific!="").sum()} patient-specific {noun} genes have similar controls',loc='left')
    ax.text(0,ylo+0.1,'controls similar\n|log2FC| < 0.5, padj ≥ 0.05',ha='center',va='bottom',fontsize=6,color='0.35')
    if len(nr): ax.text(xhi-0.1,ylo+0.1,f'grey labels: patient change > {2**big_thr:.0f}-fold,\ncontrol difference < 2-fold but excluded',fontsize=6,color='0.35',va='bottom',ha='right')
    ax.legend(loc='upper left',frameon=False,fontsize=6)
    savefig2(f,name); return f
plt.close('all')
fig_modules(T_tr,'Lysosome / TFEB module rises\nvs both controls','fig_trafficking_modules',wrap=wrapTR,figsize=(7.6,6.2))
fig_scatter(T_tr,'trafficking','fig_trafficking_control_vs_patient_scatter',lab_thr=0.7,big_thr=3)
kept_heatmap(T_tr['Gu'],list(TR),list(dict.fromkeys(catTR.values())),f"{T_tr['Gu'].keep.sum()} trafficking genes stable between controls and changed in patient",'fig_trafficking_control_stable_heatmap')
print('ok')

# ---- cell 57 | session 07c51fcf | 2026-10-29 14:08:34 | env rnaseq | status ok
f_=plt.gcf()
for t in f_.axes[0].texts:
    if t.get_text().isupper() and t.get_text().strip(): t.set_x(-5.4)
savefig2(f_,'fig_trafficking_control_stable_heatmap')
# maps
fpT,csT=mk_states(T_tr)
lanesTR=[
 ('SECRETORY','Warburg Micro complex',['RAB3GAP1','RAB3GAP2','RAB18','TBC1D20','RAB3IP','ZW10','NBAS','RINT1','STX18'],'','RAB18 at ER'),
 ('SECRETORY','ER exit (COPII)',['SAR1A','SEC23A','SEC24A','SEC24D','SEC13','SEC31A','MIA3','SEC16A','LMAN1'],'ER','ERGIC'),
 ('SECRETORY','Golgi & retrograde',['COPA','COPB2','ARF1','KDELR3','GBF1','TRAPPC6A','COG5','COG6','GOLGA2'],'ERGIC','Golgi'),
 ('SECRETORY','Post-Golgi & exocytosis',['RAB6B','RAB8A','RAB10','RAB27B','STX6','SNAP23','VAMP7','EXOC4','EXOC7'],'TGN','plasma membrane'),
 ('ENDOCYTIC','Uptake',['CAV1','CAV2','CAVIN1','CLTC','AP2S1','DNM2','PICALM'],'plasma membrane','early endosome'),
 ('ENDOCYTIC','Sorting & recycling',['RAB5A','EEA1','RAB4B','RAB11A','RAB11FIP1','SNX2','SNX3','VPS35','WASHC1'],'early endosome','recycling'),
 ('ENDOCYTIC','Maturation → lysosome',['HGS','CHMP6','RAB7A','RAB9A','VPS41','NPC1','NPC2','LAMP1','LAMP2'],'MVB','lysosome'),
 ('ENDOCYTIC','Lysosome function',['TFEB','TFE3','MCOLN1','ATP6V1A','ATP6AP2','CTSD','HEXA','HEXB','CD63'],'','degradation'),
 ('AUTOPHAGY','Autophagosome formation',['ULK1','BECN1','PIK3C3','ATG9A','WIPI2','ATG5','ATG16L1','MAP1LC3A','MAP1LC3B'],'','autophagosome'),
 ('AUTOPHAGY','Cargo receptors',['SQSTM1','NBR1','OPTN','CALCOCO2','RETREG1','TEX264','CCPG1','BNIP3','GABARAPL1'],'cargo','ER-phagy / aggrephagy'),
 ('CONTACTS','ER–lipid droplet / MCS',['BSCL2','AUP1','PLIN2','PLIN3','ATL1','VAPA','OSBPL8','STARD3','MFN2'],'ER','contacts'),
]
print([g for l in lanesTR for g in l[2] if g not in T_tr['Gu'].gene.values])

# ---- cell 58 | session 07c51fcf | 2026-10-29 14:09:07 | env rnaseq | status ok <-- TARGET
plt.close('all')
draw_map_generic(lanesTR,fpT,'Patient fibroblasts raise lysosome / TFEB, autophagy-receptor and endosomal genes and lower\ncaveolae and ER-exit genes; RAB3GAP1 and RAB3GAP2 mRNA are unchanged (genes changed vs both controls)',
                 [L_ns],'patient log2FC (smaller of vs Ctrl1 / vs Ctrl2)','fig_trafficking_map',foot='colour scale saturates at ±2; full values in the workbook')
draw_map_generic(lanesTR,csT,'With controls required to agree, the lysosome / TFEB, autophagy-receptor and caveolae changes remain;\nRAB18, TBC1D20 and RAB3IP rise slightly, RAB3GAP1/2 are unchanged',
                 [L_ns,L_cd],'patient mean log2FC (kept genes)','fig_trafficking_map_control_stable',foot='colour scale saturates at ±2; full values in the workbook')
write_book(T_tr,f'{OUT}/trafficking_results.xlsx',[('Gene sets','Hand-curated intracellular-trafficking modules (sheet gene_set_definitions), including the Warburg Micro genes RAB3GAP1, RAB3GAP2, RAB18, TBC1D20 and RAB18 effectors')])
print(sorted(os.listdir(OUT)))

# ---- cell 59 | session 07c51fcf | 2026-10-29 14:10:07 | env rnaseq | status ok
import inspect, textwrap
src = inspect.getsource(draw_map_generic) if False else None
def draw_map_generic(lanes_, statefn, title, legend_items, cbar_label, name, foot=None):
    f,ax=plt.subplots(figsize=(8.6,6.4)); ax.set_axis_off()
    bw,bh,gap=1.0,0.62,0.22; x0=5.2; y=0.0; prevb=None
    for blk,lab_,genes,start,end in lanes_:
        if blk!=prevb:
            if prevb is not None: y-=0.55
            ax.text(0,y,blk,fontsize=7,weight='bold',color='0.3',va='center'); y-=0.8; prevb=blk
        ax.text(0,y,lab_,ha='left',va='center',fontsize=7)
        if start: ax.text(x0-0.12,y,start,ha='right',va='center',fontsize=6,style='italic',color='0.35')
        for j,g in enumerate(genes):
            xx=x0+j*(bw+gap); s_,v=statefn(g)
            if s_=='keep': fc,ec,ls,h=cm(nrm2(v)),'k','-',None
            elif s_=='ctrl_differ': fc,ec,ls,h='0.88','0.5','-','//////'
            elif s_=='na': fc,ec,ls,h='0.97','0.8',(0,(1,1.5)),None
            else: fc,ec,ls,h='white','0.6',(0,(2,1.5)),None
            ax.add_patch(mpl.patches.FancyBboxPatch((xx,y-bh/2),bw,bh,boxstyle='round,pad=0.02',fc=fc,ec=ec,lw=0.6,ls=ls,hatch=h))
            tc='white' if (s_=='keep' and abs(v)>1.3) else ('0.55' if s_=='na' else 'k')
            fs=4.7 if len(g)>=8 else (5.4 if len(g)>6 else 6)
            ax.text(xx+bw/2,y,g,ha='center',va='center',fontsize=fs,style='italic',color=tc,
                    bbox=dict(fc='0.88',ec='none',pad=0.3) if s_=='ctrl_differ' else None)
            if j<len(genes)-1: ax.annotate('',(xx+bw+gap,y),(xx+bw,y),arrowprops=dict(arrowstyle='-|>',lw=0.5,color='0.4',mutation_scale=5))
        ax.text(x0+len(genes)*(bw+gap)-gap+0.12,y,end,ha='left',va='center',fontsize=6,style='italic',color='0.35')
        y-=1.0
    y-=0.3
    for fc,ec,ls,h,txt in legend_items:
        ax.add_patch(mpl.patches.FancyBboxPatch((0.05,y-0.18),0.6,0.36,boxstyle='round,pad=0.02',fc=fc,ec=ec,lw=0.6,ls=ls,hatch=h))
        ax.text(0.85,y,txt,fontsize=6,va='center'); y-=0.55
    if foot: ax.text(0.05,y,foot,fontsize=6,va='center',color='0.3'); y-=0.5
    ax.set_xlim(-0.1,x0+10*(bw+gap)+2.0); ax.set_ylim(y-0.2,0.6)
    ax.set_title(title,loc='left')
    cax=f.add_axes([0.62,0.085,0.28,0.014]); cb=f.colorbar(mpl.cm.ScalarMappable(nrm2,cm),cax=cax,orientation='horizontal')
    cb.set_label(cbar_label,fontsize=6,labelpad=2); cb.set_ticks([-2,-1,0,1,2])
    savefig2(f,name); return f
plt.close('all')
draw_map_generic(lanesTR,fpT,'Patient fibroblasts raise lysosome / TFEB, autophagy-receptor and endosomal genes and lower\ncaveolae and ER-exit genes; RAB3GAP1 and RAB3GAP2 mRNA are unchanged (genes changed vs both controls)',
                 [L_ns],'patient log2FC (smaller of vs Ctrl1 / vs Ctrl2)','fig_trafficking_map',foot='colour scale saturates at ±2; full values in the workbook')
draw_map_generic(lanesTR,csT,'With controls required to agree, the lysosome / TFEB, autophagy-receptor and caveolae changes remain;\nRAB18, TBC1D20 and RAB3IP rise slightly, RAB3GAP1/2 are unchanged',
                 [L_ns,L_cd],'patient mean log2FC (kept genes)','fig_trafficking_map_control_stable',foot='colour scale saturates at ±2; full values in the workbook')
plt.close('all'); print('ok')

# ---- cell 60 | session 07c51fcf | 2026-10-29 14:11:11 | env rnaseq | status ok
import re as _re
hox=sorted(g for g in allg if _re.match(r'^HOX[ABCD]\d+$',g))
DV_raw = {
# ---- global development
'WNT signalling':['WNT2','WNT2B','WNT5A','WNT5B','WNT7B','WNT11','FZD1','FZD2','FZD4','FZD6','FZD7','FZD8','LRP5','LRP6','CTNNB1','AXIN2','LEF1','TCF7L1','TCF7L2','DKK1','DKK2','DKK3','SFRP1','SFRP2','SFRP4','RSPO3','LGR4','LGR5','NKD1','NOTUM'],
'Hedgehog signalling':['SHH','IHH','DHH','PTCH1','PTCH2','SMO','GLI1','GLI2','GLI3','HHIP','SUFU','KIF7','BOC','CDON','GAS1'],
'NOTCH signalling':['NOTCH1','NOTCH2','NOTCH3','NOTCH4','JAG1','JAG2','DLL1','DLL4','HES1','HEY1','HEY2','HEYL','RBPJ','MAML2','NRARP','DLK1'],
'BMP signalling':['BMP2','BMP4','BMP5','BMP6','BMP7','BMPR1A','BMPR1B','BMPR2','ACVR1','SMAD1','SMAD5','SMAD9','ID1','ID2','ID3','ID4','NOG','GREM1','GREM2','CHRDL1','BAMBI'],
'FGF signalling':['FGF1','FGF2','FGF5','FGF7','FGF9','FGF18','FGFR1','FGFR2','FGFR3','FGFR4','SPRY1','SPRY2','SPRY4','ETV4','ETV5','DUSP6','FLRT2','FLRT3'],
'Retinoic acid':['ALDH1A1','ALDH1A2','ALDH1A3','CYP26A1','CYP26B1','RARA','RARB','RARG','CRABP1','CRABP2','RBP1','STRA6','DHRS3','RDH10'],
'Hippo / YAP-TAZ':['YAP1','WWTR1','TEAD1','TEAD2','TEAD4','CCN2','CCN1','ANKRD1','AMOTL2','LATS1','LATS2','NF2','SAV1','STK3','STK4'],
'IGF / growth axis':['IGF1','IGF2','IGF1R','IGF2R','IGFBP2','IGFBP3','IGFBP4','IGFBP5','IGFBP6','PAPPA','PAPPA2','GHR','INSR','H19'],
'Proliferation / cell cycle':['MKI67','TOP2A','CCNB1','CCNB2','CDK1','CCNA2','CCNE1','E2F1','MCM2','MCM3','MCM6','PCNA','AURKA','AURKB','PLK1','BUB1','CDC20','CENPF'],
'Positional identity (HOX) - confound':hox+['HOTAIR','PITX1','TBX5','TBX15','SHOX2','HAND2','PAX3','ALX1','LHX2','EMX2','TBX4','EN1'],
# ---- brain development
'Primary microcephaly (MCPH) genes':['MCPH1','WDR62','CDK5RAP2','KNL1','ASPM','CENPJ','STIL','CEP135','CEP152','ZNF335','PHC1','CDK6','CENPE','SASS6','MFSD2A','ANKLE2','CIT','WDFY3','KIF14','NCAPD2','NCAPD3','NCAPH','NUP37','MAP11','COPB2','PDCD6IP'],
'Warburg Micro / Martsolf genes':['RAB3GAP1','RAB3GAP2','RAB18','TBC1D20'],
'Neural progenitor / neurogenesis TFs':['SOX2','PAX6','NES','HES5','FOXG1','EMX1','OTX2','NEUROD1','NEUROG2','EOMES','TBR1','ASCL1','SOX11','SOX4','POU3F2','DLX2','NR2F1'],
'Neuronal migration / lissencephaly':['PAFAH1B1','DCX','RELN','VLDLR','LRP8','DAB1','CDK5','CDK5R1','TUBA1A','TUBB2B','TUBB3','KIF2A','NDE1','NDEL1','ARX','FLNA','ADGRG1','LAMB1','LAMC3'],
'Axon guidance':['SEMA3A','SEMA3C','SEMA3D','SEMA3E','SEMA5A','SEMA6A','PLXNA1','PLXNA2','PLXNA4','PLXND1','NRP1','NRP2','EFNB1','EFNB2','EPHA2','EPHA4','EPHB2','EPHB4','NTN1','NTN4','UNC5B','UNC5C','DCC','ROBO1','ROBO2','SLIT2','SLIT3'],
'Neurotrophins & receptors':['BDNF','NGF','NTF3','NTF4','NTRK1','NTRK2','NTRK3','NGFR','GDNF','GFRA1','RET','CNTF','CNTFR','ARTN','PSPN'],
'Synapse / synaptic vesicle':['RAB3A','RAB3B','RAB3C','SYN1','SYP','SYT1','SNAP25','STX1A','VAMP2','CPLX1','RIMS1','UNC13A','NRXN1','NRXN3','NLGN1','NLGN2','NLGN3','SHANK2','DLG4','GRIA1','GRIN1'],
'Glia / myelination':['MBP','PLP1','MPZ','PMP22','SOX10','OLIG1','OLIG2','GFAP','S100B','AQP4','SLC1A3','NFIA','NFIB','MAG','EGR2'],
'Eye / lens development':['PAX6','SIX3','SIX6','OTX2','RAX','VSX2','MAF','MAFB','CRYAB','CRYAA','FOXE3','PITX2','PITX3','FOXC1','PROX1','SOX1','BMP4','LCTL'],
}
DV=clean_sets(DV_raw)
nglob=10
catDV={k:('Global development' if i<nglob else 'Brain & eye development') for i,k in enumerate(DV)}
det=pd.DataFrame({k:(len(DV[k]),len(DV_raw[k])) for k in DV_raw},index=['expressed','total']).T
print(det.to_string())
T_dv=build_theme(DV,catDV); summarize(T_dv)

# ---- cell 62 | session 07c51fcf | 2026-10-29 14:12:25 | env rnaseq | status ok
OUT='dev'; os.makedirs(OUT,exist_ok=True)
wrapDV=lambda t: t.replace(' - confound','\n(biopsy-site confound)').replace('Neural progenitor / neurogenesis TFs','Neural progenitor TFs').replace(' / lissencephaly','\n/ lissencephaly')
fig_modules(T_dv,'NOTCH, proliferation and MCPH modules fall;\npositional HOX module rises','fig_development_modules',wrap=wrapDV,figsize=(7.6,6.4))
fig_scatter(T_dv,'development','fig_development_control_vs_patient_scatter',lab_thr=1.4,big_thr=4)
kept_heatmap(T_dv['Gu'],list(DV),['Global development','Brain & eye development'],f"{T_dv['Gu'].keep.sum()} development genes stable between controls and changed in patient",'fig_development_control_stable_heatmap')
f_=plt.gcf()
for t in f_.axes[0].texts:
    if t.get_text().isupper() and t.get_text().strip(): t.set_x(-5.6)
savefig2(f_,'fig_development_control_stable_heatmap'); print('ok')

# ---- cell 63 | session 07c51fcf | 2026-10-29 14:13:02 | env rnaseq | status ok
plt.close('all')
fig_modules(T_dv,'NOTCH, cell-cycle and MCPH\nmodules fall; HOX rises','fig_development_modules',wrap=wrapDV,figsize=(7.6,6.4))
f_=fig_scatter(T_dv,'development','fig_development_control_vs_patient_scatter',lab_thr=1.4,big_thr=4)
ax=f_.axes[0]
for t in ax.texts:
    if t.get_text().startswith('grey labels'):
        t.set_position((ax.get_xlim()[1]-0.1,ax.get_ylim()[1]-0.15)); t.set_va('top')
ax.legend(loc='lower left',frameon=False,fontsize=6)
savefig2(f_,'fig_development_control_vs_patient_scatter'); print('ok')

# ---- cell 64 | session 07c51fcf | 2026-10-29 14:13:30 | env rnaseq | status ok
for t in ax.texts:
    if t.get_text().startswith('grey labels'): t.set_position((ax.get_xlim()[1]-0.1,-9.9)); t.set_va('top')
ax.legend(loc='upper left',frameon=False,fontsize=6)
savefig2(f_,'fig_development_control_vs_patient_scatter')
f_.savefig('dev/_chk.png',dpi=90,bbox_inches='tight'); print('ok')

# ---- cell 65 | session 07c51fcf | 2026-10-29 14:14:46 | env rnaseq | status ok <-- TARGET
os.remove('dev/_chk.png'); plt.close('all')
fpD,csD=mk_states(T_dv)
lanesDV=[
 ('GLOBAL DEVELOPMENT','WNT',['WNT2','WNT2B','WNT5A','FZD1','FZD7','LRP6','CTNNB1','AXIN2','SFRP1','DKK2'],'','β-catenin targets'),
 ('GLOBAL DEVELOPMENT','Hedgehog',['HHIP','PTCH1','PTCH2','SMO','BOC','CDON','GLI2','GLI3','KIF7'],'','GLI targets'),
 ('GLOBAL DEVELOPMENT','NOTCH',['JAG1','NOTCH1','NOTCH2','NOTCH3','RBPJ','HES1','HEY1','HEYL'],'','HES/HEY'),
 ('GLOBAL DEVELOPMENT','BMP',['BMP4','CHRDL1','GREM1','NOG','BMPR1A','BMPR2','SMAD1','ID1','ID3'],'','ID genes'),
 ('GLOBAL DEVELOPMENT','FGF',['FGF2','FGF18','FGFR1','FGFR2','SPRY1','SPRY4','ETV4','ETV5','DUSP6'],'','MAPK feedback'),
 ('GLOBAL DEVELOPMENT','RA / IGF growth',['ALDH1A1','RDH10','CYP26B1','CRABP2','IGF2','H19','IGFBP6','IGFBP5','IGF1R'],'','growth'),
 ('GLOBAL DEVELOPMENT','Cell cycle',['MKI67','TOP2A','CDK1','PCNA','MCM2','CCNB1','AURKA','PLK1','E2F1'],'','proliferation'),
 ('POSITIONAL IDENTITY (biopsy-site confound)','HOX / limb code',['HOXA10','HOXA13','HOXC10','HOXC11','HOTAIR','HOXD10','HOXD11','PITX1','TBX5','PAX3'],'',''),
 ('BRAIN & EYE DEVELOPMENT','Microcephaly (MCPH)',['ASPM','WDR62','CDK5RAP2','CENPJ','STIL','CEP152','KNL1','CIT','MCPH1'],'','centrosome / mitosis'),
 ('BRAIN & EYE DEVELOPMENT','Warburg Micro / Martsolf',['RAB3GAP1','RAB3GAP2','RAB18','TBC1D20'],'',''),
 ('BRAIN & EYE DEVELOPMENT','Progenitor TFs',['SOX2','NES','SOX11','SOX4','PAX6','FOXG1','NR2F1','POU3F2'],'',''),
 ('BRAIN & EYE DEVELOPMENT','Migration / cortex',['RELN','DAB1','VLDLR','LRP8','PAFAH1B1','DCX','TUBB3','ADGRG1','FLNA'],'','cortical layering'),
 ('BRAIN & EYE DEVELOPMENT','Axon guidance',['SEMA3A','SEMA3E','NRP1','PLXNA2','EFNB1','EPHB2','NTN4','SLIT2','ROBO1'],'',''),
 ('BRAIN & EYE DEVELOPMENT','Neurotrophins',['NGF','BDNF','NTF3','NTRK2','NTRK3','NGFR','GDNF','GFRA1'],'',''),
 ('BRAIN & EYE DEVELOPMENT','Synapse',['RAB3A','SNAP25','SYT1','STX1A','NRXN1','NLGN3','SHANK2','DLG4'],'',''),
 ('BRAIN & EYE DEVELOPMENT','Glia / eye',['GFAP','SLC1A3','MBP','MPZ','PMP22','MAF','MAFB','PITX2','CRYAB'],'',''),
]
L_na2=('0.97','0.8',(0,(1,1.5)),None,'not expressed in fibroblasts (filtered, rowSum < 10)')
def draw_tall(lanes_,stf,title,leg,lab,name):
    global draw_map_generic
    f=draw_map_generic(lanes_,stf,title,leg,lab,name,foot='colour scale saturates at ±2; full values in the workbook')
    f.set_size_inches(8.6,8.4); savefig2(f,name); return f
draw_tall(lanesDV,fpD,'Patient fibroblasts lose NOTCH (JAG1/NOTCH3), BMP4/CHRDL1, cell-cycle and MCPH gene expression and\nshow the HOX positional switch; most brain-specific genes are not expressed (genes changed vs both controls)',
          [L_ns,L_na2],'patient log2FC (smaller of vs Ctrl1 / vs Ctrl2)','fig_development_map')
draw_tall(lanesDV,csD,'With controls required to agree: JAG1, BMP4, CHRDL1, PTCH1, H19, IGFBP6, SEMA3A, ADGRG1, CIT and SHANK2\nfall, FGF18, SPRY1 and AXIN2 rise; most cell-cycle/MCPH changes drop out because Ctrl1 ≠ Ctrl2',
          [L_ns,L_cd,L_na2],'patient mean log2FC (kept genes)','fig_development_map_control_stable')
write_book(T_dv,'dev/development_results.xlsx',[('Gene sets','Hand-curated development modules: 10 global (signalling pathways, growth, proliferation, HOX positional identity) and 9 brain/eye modules. Positional identity (HOX) is a known biopsy-site confound, not a disease signal.'),
   ('Expressed fraction','Brain-specific genes are often not expressed in fibroblasts; see sheet gene_set_definitions (expressed genes only) vs the full lists in this sheet below')])
with pd.ExcelWriter('dev/development_results.xlsx',mode='a',engine='openpyxl') as w:
    det.rename(columns={'expressed':'n_expressed_in_fibroblasts','total':'n_genes_in_list'}).to_excel(w,'expressed_fraction')
plt.close('all'); print(sorted(os.listdir('dev')))

# ============================================================================
# KERNEL 137b8d8b (session 07c51fcf, conda env 'rnaseq') -- the cells below ran in one Python process
# ============================================================================

# ---- cell 83 | session 07c51fcf | 2026-11-01 20:44:16 | env rnaseq | status ok
import docx, os, re, json
p=host.artifact_path('405cc89d-b981-4995-91a0-7ad6a110ab31')
D=docx.Document(p)
os.makedirs('ms',exist_ok=True)
lines=[]
for i,para in enumerate(D.paragraphs):
    t=para.text.strip()
    if t: lines.append(f"[{i}|{para.style.name}] {t}")
open('ms/truchon_paras.txt','w',encoding='utf8').write('\n'.join(lines))
print(len(D.paragraphs), len(lines), len(D.tables), len(D.inline_shapes), sum(len(l) for l in lines))
print('\n'.join(l[:160] for l in lines[:60]))

# ---- cell 87 | session 07c51fcf | 2026-11-01 20:46:13 | env rnaseq | status ok
import pandas as pd, numpy as np
r={k:pd.read_csv(host.artifact_path(v)) for k,v in {'PvsC1':'87fb0f11-91e9-417a-95cc-a9fcdf4f49a4','PvsC2':'47636919-2186-465c-9c6a-227e1de92e1f','C1vsC2':'ebcf23e8-39b7-47dd-b6dd-1033c63f427a'}.items()}
def bg(d): d=d.dropna(subset=['gene_name']); return d.loc[d.groupby('gene_name')['baseMean'].idxmax()].set_index('gene_name')
G={k:bg(d) for k,d in r.items()}
cols=['PvsC1','PvsC2','C1vsC2']
sig={c:(r[c].padj<0.05).sum() for c in cols}; tested={c:r[c].padj.notna().sum() for c in cols}
a,b=r['PvsC1'].set_index('Id'),r['PvsC2'].set_index('Id')
both=(a.padj<0.05)&(b.padj.reindex(a.index)<0.05); conc=both&(np.sign(a.log2FoldChange)==np.sign(b.log2FoldChange.reindex(a.index)))
print(sig,tested,both.sum(),conc.sum(),(conc&(a.log2FoldChange>0)).sum(),(conc&(a.log2FoldChange<0)).sum())
genes=['RAB3GAP1','RAB3GAP2','RAB18','TBC1D20','RAB3IP','CDH2','CTNNB1','TGOLN2','BRINP1','MKI67','TOP2A','CCNB1','PCNA','CDK1','PTCH1','PTCH2','GLI1','GLI2','GLI3','HHIP','FOXF1','SMO','ARL13B','IFT88','CCP110','CEP97',
 'TFEB','LAMP1','LAMP2','CTSD','HEXA','ATP6V1A','MCOLN1','SQSTM1','RETREG1','CCPG1','MAP1LC3A','MAP1LC3B','GABARAPL1','ATG3','ATG16L1',
 'SEC23A','SEC24A','KDELR3','CAV1','CAV2','CAVIN1','RAB27B','RAB6B','RAB8A','RAB11FIP1','STX6','COG5','COG6','OSBPL8','BSCL2',
 'HMGCR','HMGCS1','LDLR','SREBF2','SREBF1','INSIG1','FASN','SCD','DHCR7','DHCR24','PLIN2','PLIN4','LPIN1','ACSS2','GLS','PPARGC1A','ABCA1','ABCG1','NPC1','NPC2','APOE','LRP1','JAG1','BMP4','CHRDL1','ADGRG1','SEMA3A','SHANK2','CIT','RELN','SOX11','NES','FOXG1','ZIC1','ZIC4','LHX2','PAX3','PITX1','TBX5','HOTAIR','HOXC10','HOXA13','OTX2','TTR','KL','CLIC6','IGF2','BMP7','SHH','WNT5A','FGF2']
rows=[]
for g in genes:
    if g not in G['PvsC1'].index: rows.append(dict(gene=g,note='not expressed/filtered')); continue
    d=dict(gene=g,baseMean=round(G['PvsC1'].baseMean[g],1))
    for c in cols: d[f'lfc_{c}']=round(G[c].log2FoldChange.get(g,np.nan),2); d[f'padj_{c}']=G[c].padj.get(g,np.nan)
    rows.append(d)
GV=pd.DataFrame(rows).set_index('gene'); GV.to_csv('ms/gene_values.csv')
pd.set_option('display.width',250); pd.set_option('display.max_rows',200)
f=lambda x: f'{x:.1e}' if isinstance(x,float) and x<0.001 else (f'{x:.3f}' if isinstance(x,float) else x)
print(GV.map(f).to_string())

# ---- cell 92 | session 07c51fcf | 2026-11-01 20:49:31 | env rnaseq | status ok
from docx.oxml.ns import qn
P=D.paragraphs
img=[i for i,p in enumerate(P) if p._element.findall('.//'+qn('w:drawing'))]
print('img paras',img)
for i in img: 
    # nearest following legend
    j=i+1
    while j<len(P) and not P[j].text.strip(): j+=1
    print(i,'->',j,P[j].text[:60])
p9=P[9]; print([(r.text[:25],r.font.superscript, r.style.name if r.style else None) for r in p9.runs][:12])
print(len(P[9].runs))
# fields? check for w:fldSimple or instrText (Zotero/EndNote)
x=P[9]._element.xml; print('fld' in x, 'instrText' in x, x.count('w:r>'))
print(D.sections[0].page_width, D.styles['Normal'].font.name, D.styles['Normal'].font.size)

# ---- cell 94 | session 07c51fcf | 2026-11-01 20:52:28 | env rnaseq | status ok
import re, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
xl=pd.ExcelFile(host.artifact_path('8b077e07-172e-438b-b42f-a36d6a84f77c')); raw=xl.parse(xl.sheet_names[0])
samples=[c for c in raw.columns if re.match(r'2025-\d+[ab]$',str(c))]
cnt=raw.set_index('Id')[samples]; bio=sorted(set(s[:-1] for s in samples))
cnt=pd.DataFrame({b:cnt[b+'a']+cnt[b+'b'] for b in bio}); cnt=cnt[cnt.sum(1)>=10]
lg=np.log(cnt.replace(0,np.nan)); ref=lg.mean(1).dropna(); sf=np.exp(lg.loc[ref.index].sub(ref,axis=0).median()); norm=cnt/sf
order=['2025-328','2025-331','2025-332','2025-338','2025-341','2025-342','2025-335','2025-336','2025-337']
idmap=r['PvsC1'].dropna(subset=['gene_name']).sort_values('baseMean',ascending=False).drop_duplicates('gene_name').set_index('gene_name')['Id']
assert {'norm','idmap'}<=globals().keys()

# ---- cell 95 | session 07c51fcf | 2026-11-01 20:53:01 | env rnaseq | status ok
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':7,'axes.titlesize':8,'axes.labelsize':7,'xtick.labelsize':6,'ytick.labelsize':6,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
CU,CD='#b2182b','#2166ac'
groups=[('Hedgehog pathway readout',['PTCH1','PTCH2','HHIP','GLI1','GLI2','FOXF1','SMO','GLI3']),
        ('Cilium machinery (reference)',['ARL13B','IFT88','KIF3A','INPP5E','CEP164','TTBK2','BBS1'])]
gl=[g for _,v in groups for g in v]
Lg=np.log2(norm.loc[idmap[gl].values,order]+1); Lg.index=gl
Zg=Lg.sub(Lg.mean(1),axis=0).div(Lg.std(1),axis=0)
def stat(g):
    a,b,c=G['PvsC1'].loc[g],G['PvsC2'].loc[g],G['C1vsC2'].loc[g]
    ps=(a.padj<0.05)&(b.padj<0.05)&(np.sign(a.log2FoldChange)==np.sign(b.log2FoldChange))
    cs=((c.padj>=0.05) or np.isnan(c.padj))&(abs(c.log2FoldChange)<0.5)
    return ('kept' if ps and cs else 'ctrl_differ' if ps else 'ns'), (a.log2FoldChange+b.log2FoldChange)/2, a.baseMean
S_=pd.DataFrame([stat(g) for g in gl],index=gl,columns=['status','mfc','bm'])
n=len(gl)
f=plt.figure(figsize=(4.6,0.19*n+1.3))
gs_=f.add_gridspec(1,3,width_ratios=[9,0.6,2.6],wspace=0.05)
aH=f.add_subplot(gs_[0]); aS=f.add_subplot(gs_[1],sharey=aH); aB=f.add_subplot(gs_[2],sharey=aH)
im=aH.imshow(Zg.values,aspect='auto',cmap='RdBu_r',norm=TwoSlopeNorm(0,-2,2),extent=(-0.5,8.5,n-0.5,-0.5))
aH.set_yticks(range(n)); aH.set_yticklabels([g+('*' if bm<100 else '') for g,bm in zip(gl,S_.bm)],fontstyle='italic')
aH.set_xticks(range(9)); aH.set_xticklabels([s[-3:] for s in order],rotation=90)
for xb in (2.5,5.5): aH.axvline(xb,color='k',lw=0.8)
for i,g in enumerate(['Ctrl1','Ctrl2','Patient']): aH.text(1+3*i,-0.8,g,ha='center',va='bottom',fontsize=7)
ng=len(groups[0][1])
for a in (aH,aS,aB): a.axhline(ng-0.5,color='k' if a is aH else '0.5',lw=1.2 if a is aH else 0.6)
sc={'kept':'#333333','ctrl_differ':'#bdbdbd','ns':'white'}
for i,s_ in enumerate(S_.status): aS.add_patch(mpl.patches.Rectangle((0,i-0.5),1,1,fc=sc[s_],ec='0.6',lw=0.3,hatch='////' if s_=='ctrl_differ' else None))
aS.set_xlim(0,1); aS.set_xticks([0.5]); aS.set_xticklabels(['status'],rotation=90); aS.tick_params(axis='y',left=False,labelleft=False)
for sp in aS.spines.values(): sp.set_visible(False)
v=S_.mfc.values
aB.barh(range(n),v,color=np.where(S_.status=='ns','0.75',np.where(v>0,CU,CD)),height=0.7); aB.axvline(0,color='0.4',lw=0.5)
aB.set_xlim(-9.5,2.5); aB.tick_params(axis='y',left=False,labelleft=False); aB.set_xlabel('patient mean log2FC\nvs both controls')
aB.text(2.7,(ng-1)/2,'Hedgehog\nreadout',fontsize=6,va='center',color='0.3'); aB.text(2.7,ng+(n-ng-1)/2,'cilium\nmachinery',fontsize=6,va='center',color='0.3')
aH.set_title('Hedgehog targets fall in patient fibroblasts;\ncilium machinery genes are unchanged',loc='left',pad=14)
from matplotlib.patches import Patch
f.legend(handles=[Patch(fc='#333333',ec='0.6',label='padj<0.05 vs both controls, controls agree'),Patch(fc='#bdbdbd',ec='0.6',hatch='////',label='padj<0.05 vs both controls, Ctrl1 ≠ Ctrl2'),Patch(fc='white',ec='0.6',label='not significant vs both controls')],
         loc='upper left',bbox_to_anchor=(0.02,0.0),frameon=False,fontsize=5.8)
cax=f.add_axes([0.62,-0.06,0.28,0.012]); cb=f.colorbar(im,cax=cax,orientation='horizontal'); cb.set_label('z-score (log2 normalised counts)',fontsize=6); cb.set_ticks([-2,0,2])
f.text(0.62,-0.16,'* baseMean < 100',fontsize=5.5,color='0.35')
os.makedirs('ms/fig',exist_ok=True)
f.savefig('ms/fig/fig3e_hedgehog_readout.png',dpi=300,bbox_inches='tight'); f.savefig('ms/fig/fig3e_hedgehog_readout.svg',bbox_inches='tight')
print(S_.round(2).to_string())

# ---- cell 97 | session 07c51fcf | 2026-11-01 20:53:43 | env rnaseq | status ok
for i in range(205,247):
    t=P[i].text.strip()
    if t: print(i,P[i].style.name,t[:90])

# ---- cell 100 | session 07c51fcf | 2026-11-01 20:58:55 | env rnaseq | status ok
import copy
from docx import Document
from docx.text.paragraph import Paragraph
from docx.oxml import OxmlElement
from docx.shared import Cm, Pt
TOK=re.compile(r'(\*\*.+?\*\*|\*[^*\s][^*]*?\*|\[\[.+?\]\]|\^\{.+?\})')
def _run(text,size=12,b=False,i=False,hl='yellow',sup=False):
    r=OxmlElement('w:r'); rp=OxmlElement('w:rPr')
    f=OxmlElement('w:rFonts')
    for a in ('w:ascii','w:hAnsi','w:cs','w:eastAsia'): f.set(qn(a),'Times New Roman')
    rp.append(f)
    if b: rp.append(OxmlElement('w:b'))
    if i: rp.append(OxmlElement('w:i'))
    if hl:
        h=OxmlElement('w:highlight'); h.set(qn('w:val'),hl); rp.append(h)
    s=OxmlElement('w:sz'); s.set(qn('w:val'),str(int(size*2))); rp.append(s)
    s2=OxmlElement('w:szCs'); s2.set(qn('w:val'),str(int(size*2))); rp.append(s2)
    if sup:
        v=OxmlElement('w:vertAlign'); v.set(qn('w:val'),'superscript'); rp.append(v)
    l=OxmlElement('w:lang'); l.set(qn('w:val'),'en-US'); rp.append(l)
    r.append(rp); t=OxmlElement('w:t'); t.set(qn('xml:space'),'preserve'); t.text=text; r.append(t); return r
def fill(pel,text,size=12,bold=False,hl='yellow'):
    for part in TOK.split(text):
        if not part: continue
        if part.startswith('**') and part.endswith('**'): pel.append(_run(part[2:-2],size,True,False,hl))
        elif part.startswith('[[') : pel.append(_run('['+part[2:-2]+']',size,bold,False,'cyan'))
        elif part.startswith('^{'): pel.append(_run(part[2:-1],size,bold,False,hl,sup=True))
        elif part.startswith('*') and part.endswith('*') and len(part)>2: pel.append(_run(part[1:-1],size,bold,True,hl))
        else: pel.append(_run(part,size,bold,False,hl))
def _clear(pel):
    for ch in list(pel):
        if ch.tag!=qn('w:pPr'): pel.remove(ch)
def new_after(anchor,template,text='',size=12,bold=False,hl='yellow'):
    a=anchor._element if hasattr(anchor,'_element') else anchor
    n=copy.deepcopy(template._element); _clear(n); a.addnext(n)
    if text: fill(n,text,size,bold,hl)
    return Paragraph(n,template._parent)
def set_text(par,text,size=12,bold=False,hl='yellow'):
    _clear(par._element); fill(par._element,text,size,bold,hl)
def append(par,text,size=12,bold=False,hl='yellow'): fill(par._element,text,size,bold,hl)
def delete(par):
    e=par._element; e.getparent().remove(e)
def add_image_after(anchor,template,path,width_cm=16):
    p=new_after(anchor,template); p.add_run().add_picture(path,width=Cm(width_cm)); return p
def replace(par,old,new,hl=True,regex=False):
    ts=[t for t in par._element.iter(qn('w:t'))]
    full=''.join(t.text or '' for t in ts)
    m=re.search(old,full) if regex else (re.search(re.escape(old),full))
    if not m: return False
    s,e=m.span(); pos=0; first=True
    for t in ts:
        tx=t.text or ''; a,b=pos,pos+len(tx); pos=b
        if b<=s or a>=e: continue
        ls,le=max(s,a)-a,min(e,b)-a
        if first:
            t.text=tx[:ls]+new+tx[le:]; first=False
            if hl:
                r=t.getparent(); rp=r.find(qn('w:rPr'))
                if rp is None: rp=OxmlElement('w:rPr'); r.insert(0,rp)
                h=OxmlElement('w:highlight'); h.set(qn('w:val'),'yellow'); rp.append(h)
        else: t.text=tx[:ls]+tx[le:]
    return True
def replace_all(par,old,new,regex=True):
    n=0
    while replace(par,old,new,hl=False,regex=regex): 
        n+=1
        if n>20: break
    return n
SRC=host.artifact_path('405cc89d-b981-4995-91a0-7ad6a110ab31')
art=lambda v: host.artifact_path(v)
print('ok')

# ---- cell 104 | session 07c51fcf | 2026-11-01 21:03:05 | env rnaseq | status ok
d=Document('ms/Draft1_BrainCSF_interface_RAB18_cilia_transcriptome.docx')
txt=[p.text for p in d.paragraphs]
for i,t in enumerate(txt):
    if re.match(r'^(\d/|Figure|Fig\.|Supplementary|Aditional|Conclusion|Limitation|Discussion|Results|Material|Patient-derived|RNA extr|Differential|Gene-set|BRINP1 imm|Introduction|Abstract)',t.strip()): print(i,t[:110])
print([ (i,t[:80]) for i,t in enumerate(txt) if re.search(r'microglia|IBA1|macrophage',t)][:20])

# ---- cell 105 | session 07c51fcf | 2026-11-01 21:11:13 | env rnaseq | status ok
for p in d.paragraphs:
    if p.text.strip().startswith('Limitation of the neuropathological approach'): replace(p,'Limitation of the neuropathological approach','Limitations')
d.save('ms/Draft1_BrainCSF_interface_RAB18_cilia_transcriptome.docx')
# ================= PAPER 2
d2=Document(SRC); R=d2.paragraphs
BODY,SUBH,MSUB,LEG,H1=R[46],R[45],R[15],R[49],R[44]
note=new_after(R[0],BODY,'',size=10); note._element.getparent().remove(note._element); R[0]._element.addprevious(note._element)
fill(note._element,'DRAFT 2 – neuro-immune paper (prepared from Truchon et al. 261029). Yellow = new or rewritten text; turquoise = citation placeholders to insert with Zotero (existing Zotero citations in untouched paragraphs are preserved; run Zotero "Refresh" to renumber). The ChP-RAB18-TGN, cilia and N-cadherin results were moved to Draft 1 and are cited here as the companion study. Figures and supplementary figures were renumbered (old Fig. 7–11 → Fig. 1–5; old Supp. Fig. 4–7 → Supp. Fig. 1–4); the original "Fig. 10" references in the ChP macrophage section were corrected to the ChP figure (now Fig. 5).',10)
set_text(R[0],'RAB3GAP1 deficiency alters microglial and choroid plexus macrophage development and the inflammatory signalling profile of patient cells in Warburg Micro syndrome',12,True)
append(R[1],' [adapt author list for this study; add transcriptome contributors]',12)
set_text(R[6],"**Abstract:** Microglia and the border-associated macrophages of the choroid plexus (ChP) shape brain development and depend on signals from their cellular environment, yet their involvement in genetic neurodevelopmental disorders remains poorly explored in human tissue. Warburg Micro syndrome (WARBM), caused by biallelic pathogenic variants in *RAB3GAP1*, a regulator of RAB3- and RAB18-dependent membrane trafficking, combines prenatal cortical abnormalities with a progressive postnatal neurological course. We recently showed that RAB3GAP1 deficiency disrupts the fetal ChP-cerebrospinal fluid (CSF)-neuroepithelial interface. Here, we examined the brain immune compartment of the same gestational week 23 (GW23) WARBM fetus and the inflammatory signalling profile of patient-derived fibroblasts. RAB3GAP1 was expressed in fetal microglia and ChP macrophages. In the WARBM fetus, microglia accumulated in the germinal zone and were halved in the cortical plate, were rarely apposed to the disorganized radial glial scaffold, and showed shorter and less branched processes in both regions, with a shift of cortical plate microglia towards a less complex morphological profile. IBA1-positive macrophages were halved in the ChP, mainly through the loss of intravascular and intraventricular cells. Bulk RNA sequencing of patient fibroblasts, compared with two control lines, revealed increased TLR/CD14, NF-κB and interferon-response programmes and decreased prostanoid synthesis, together with altered expression of secreted cues that regulate microglia in the brain, including a near-complete loss of the alarmin IL-33, decreased MFG-E8 and complement factor D, and increased CSF1, IL-34 and chemokines. Together, these findings indicate that RAB3GAP1 deficiency perturbs both brain-resident myeloid cells and the inflammatory and immune-modulatory signalling of patient cells, and identify immune development as a component of WARBM pathogenesis that may contribute to its postnatal progression.")
set_text(R[7],'**Keywords:** Warburg Micro syndrome, RAB3GAP1, microglia, choroid plexus macrophages, neuroinflammation, IL-33, transcriptomics')
ok=replace(R[11],'ChP-CSF-immune axis','brain immune compartment')
set_text(R[13],"In a GW23 fetal brain with *RAB3GAP1*-related WARBM, we previously reported impaired corticogenesis, increased apoptosis in the subventricular zone and impaired autophagy [[Noël et al. 2025]]. In a companion study, we showed in the same fetus a disruption of the ChP-CSF-neuroepithelial interface, with altered RAB18 and trans-Golgi network organization in the ChP epithelium and radial glia, reduced primary cilium density, and, in patient fibroblasts, reduced proliferation, activation of a lysosome-autophagy programme and altered lipid metabolism [[Truchon et al., companion study]]. The ChP and the ventricular neuroepithelium are also key niches for brain immune development: the ChP is an entry route and a source of immune-modulatory factors for microglia, and radial glia provide a scaffold along which immature microglia migrate [[Cui et al.; Hehnly et al.; Monier et al.; Rosin et al.]]. Because membrane trafficking and autophagy are central to myeloid-cell function [[Deretic & Levine; Houtman et al.]], RAB3GAP1 deficiency could affect brain immune cells both directly and through their altered niche. We therefore examined parenchymal microglia and ChP-resident macrophages in the same WARBM fetus, and analysed inflammatory and immune-signalling genes in the transcriptome of patient fibroblasts carrying *RAB3GAP1* variants. We show that RAB3GAP1 is expressed in fetal microglia and ChP macrophages, and that its loss of function is associated with altered microglial distribution, reduced association with radial glia and delayed morphological maturation, and with a reduction of ChP macrophages. Patient cells display activation of innate immune and interferon programmes, together with altered expression of secreted cues known to regulate microglia, including a loss of IL-33. These findings identify immune development as a previously unrecognized component of WARBM and suggest that a vulnerable immune compartment, established before birth, may contribute to the postnatal progression of the disease.")
# methods: remove non-immune quantifications
for i in (28,30,31,32,33,38,39): delete(R[i])
ok2=replace(R[20],'Anti-N-cadherin (1:500, 66219-1-Ig, Proteintech); ','')
ok3=replace(R[20],'Anti-TGN46 (1:400, AHP500086587, Biorad); Anti-Arl13β (1:700, 66739-1-Ig, Proteintech); ','')
a=R[42]
a=new_after(a,MSUB,'Patient-derived fibroblasts and RNA sequencing',13,True)
a=new_after(a,BODY,"Skin fibroblasts from a WARBM patient carrying compound heterozygous *RAB3GAP1* variants [confirm: identical to the fetus] and from two age-matched control children (ethics approval: Robert-Debré Hospital, 2007*A0101251) were cultured, sequenced and analysed as described in the companion study [[Truchon et al., companion study]]. Briefly, total RNA from three independent cultures per line was sequenced (two lanes per library, 21–29 million gene-assigned reads; GRCh38, Ensembl 105), lane counts were summed per culture, and differential expression was tested with PyDESeq2 (v0.5.4; design ~condition; Wald test with Benjamini–Hochberg correction). The patient line was compared with each control line separately, and genes were considered changed when padj < 0.05 against both control lines with the same direction of change, without fold-change threshold. Genes were further flagged when the two control lines did not differ (padj ≥ 0.05 and |log2 fold change| < 0.5).")
a=new_after(a,MSUB,'Inflammation gene-set analysis',13,True)
a=new_after(a,BODY,"Seventeen hand-curated modules covering cytokine, inflammasome, Toll-like receptor, NF-κB, TNF, IL-6/JAK-STAT3, nucleic-acid sensing, type I and type II interferon, chemokine, complement, prostanoid, alarmin, senescence-associated, TGF-β and resolution pathways, together with a module of 14 candidate inflammation genes identified previously, were tested by preranked GSEA on the DESeq2 Wald statistic (20,000 random gene sets of matched size; Benjamini–Hochberg correction across modules; Additional file 6: Table S2). A second GSEA was restricted to the 10,180 genes that did not differ between control lines. Genes encoding secreted or membrane cues that regulate microglia and brain macrophages (growth and survival factors, 'eat-me' and 'don't-eat-me' signals, alarmins, cytokines, chemokines and complement) were curated from the literature (Additional file 7: Table S3).")
# results: delete brain-CSF results 45-82
for i in range(45,83): delete(R[i])
replace(R[83],'4/','1/')
ok4=replace(R[85],'and the present study shows alterations of the brain-CSF interface','and our companion study showed alterations of the brain-CSF interface [[Truchon et al., companion study]]')
ok5=replace(R[94],'Given the ChP defects described above','Given the ChP defects described in our companion study')
replace(R[113],'5/','2/')
print(ok,ok2,ok3,ok4,ok5)

# ---- cell 106 | session 07c51fcf | 2026-11-01 21:11:46 | env rnaseq | status ok
pars=d2.paragraphs
# ChP section paragraph(s): fix Fig. 10 -> Fig. 5 first
n=replace_all(R[114],r'Fig\. 10','§F5')
maps=[(r'Fig\. 10','§F4'),(r'Figure 10\.','§G4.'),(r'Figure 11\.','§G5.'),(r'Fig\. 7','§F1'),(r'Figure 7\.','§G1.'),(r'Fig\. 8','§F2'),(r'Figure 8\.','§G2.'),(r'Fig\. 9','§F3'),
      (r'Supplementary Figure 4','§S1'),(r'Supplementary Figure 5','§S2'),(r'Supplementary Figure 6','§S3'),(r'Supplementary Figure 7','§S4'),
      (r'[Aa]d?ditional [Ff]ile 5','§A2'),(r'[Aa]d?ditional [Ff]ile 6','§A3'),(r'[Aa]d?ditional [Ff]ile 7','§A4'),(r'[Aa]d?ditional [Ff]ile 8','§A5')]
cnt={}
for p in pars:
    for o,t in maps:
        k=replace_all(p,o,t); cnt[o]=cnt.get(o,0)+k
fin={'§F5':'Fig. 5','§F4':'Fig. 4','§G4.':'Figure 4.','§G5.':'Figure 5.','§F1':'Fig. 1','§G1.':'Figure 1.','§F2':'Fig. 2','§G2.':'Figure 2.','§F3':'Fig. 3',
     '§S1':'Supplementary Figure 1','§S2':'Supplementary Figure 2','§S3':'Supplementary Figure 3','§S4':'Supplementary Figure 4',
     '§A2':'Additional file 2','§A3':'Additional file 3','§A4':'Additional file 4','§A5':'Additional file 5'}
for p in pars:
    for o,t in fin.items(): replace_all(p,re.escape(o),t)
print(n,cnt)
left=[p.text[:80] for p in d2.paragraphs if '§' in p.text]; print(left)

# ---- cell 112 | session 07c51fcf | 2026-11-01 21:28:46 | env rnaseq | status ok
from scipy.stats import false_discovery_control
rng=np.random.default_rng(1)
def es_from_pos(pos,w,N):
    n=pos.shape[1]; cw=np.cumsum(w,1); W=cw[:,-1:]; j=np.arange(1,n+1); miss=(pos-j+1)/(N-n)
    after=cw/W-miss; before=(cw-w)/W-miss; mx=after.max(1); mn=before.min(1)
    return np.where(np.abs(mx)>=np.abs(mn),mx,mn)
def gsea(rk,sets,B=20000):
    rk=rk.sort_values(ascending=False); N=len(rk); a=np.abs(rk.values); gidx=pd.Series(np.arange(N),index=rk.index); out=[]; cache={}
    for k,v in sets.items():
        v=[g for g in v if g in gidx.index]; n=len(v)
        if n<4: continue
        pos=np.sort(gidx[v].values)[None,:]; es=es_from_pos(pos,a[pos],N)[0]
        if n not in cache:
            Pm=rng.integers(0,N,(int(B*1.1),n)); Pm.sort(1); Pm=Pm[(np.diff(Pm,1)>0).all(1)][:B]; cache[n]=es_from_pos(Pm,a[Pm],N)
        nu=cache[n]
        if es>=0: p=(np.sum(nu>=es)+1)/(np.sum(nu>=0)+1); nes=es/nu[nu>=0].mean()
        else: p=(np.sum(nu<=es)+1)/(np.sum(nu<0)+1); nes=-es/nu[nu<0].mean()
        out.append(dict(Term=k,size=n,NES=nes,pval=p))
    o=pd.DataFrame(out); o['FDR']=false_discovery_control(o.pval.values); return o
rank=lambda d: d.dropna(subset=['stat'])['stat']
m=G['PvsC1'][['stat']].join(G['PvsC2'][['stat']],lsuffix='1',rsuffix='2').join(G['C1vsC2'][['log2FoldChange','padj']])
U=m[((m.padj>=0.05)|m.padj.isna())&(m.log2FoldChange.abs()<0.5)&m.stat1.notna()&m.stat2.notna()]
allg=set(G['PvsC1'].index)
SEC_raw={
# constitutive
'ER export (COPII, TANGO1)':['SAR1A','SAR1B','SEC23A','SEC23B','SEC24A','SEC24B','SEC24C','SEC24D','SEC13','SEC31A','SEC16A','PREB','MIA3','MIA2','TFG','LMAN1','LMAN2','SURF4','ERGIC1','ERGIC2','ERGIC3'],
'ER–Golgi recycling (COPI, KDEL receptors)':['COPA','COPB1','COPB2','COPG1','COPE','COPZ1','ARCN1','ARF1','ARF4','GBF1','KDELR1','KDELR2','KDELR3','TMED2','TMED9','TMED10'],
'Golgi organisation & glycosylation tethers':['COG1','COG2','COG3','COG4','COG5','COG6','COG7','COG8','GOLGA2','GOLGB1','GOLGA5','USO1','TRIP11','GOLPH3','TRAPPC3','TRAPPC8','TRAPPC9','TRAPPC11','TRAPPC12'],
'TGN sorting & constitutive carriers':['TGOLN2','PI4KB','PRKD1','PRKD2','ARFGEF1','ARFGEF2','AP1G1','AP1B1','AP1M1','GGA1','GGA2','GGA3','RAB6A','RAB6B','RAB8A','RAB8B','RAB10','RAB13','KIF13A','KIF5B'],
'Constitutive exocytosis (exocyst, PM SNAREs)':['EXOC1','EXOC2','EXOC3','EXOC4','EXOC5','EXOC6','EXOC7','EXOC8','RALA','RALB','STX4','SNAP23','VAMP3','STXBP3','RAB11A','RAB11B'],
# regulated
'Regulated secretory Rabs & effectors (RAB3/RAB27)':['RAB3A','RAB3B','RAB3C','RAB3D','RAB27A','RAB27B','RAB37','RAB26','RIMS1','RIMS2','RPH3A','RPH3AL','MYRIP','MLPH','SYTL1','SYTL2','SYTL3','SYTL4','SYTL5','EXPH5','RAB3GAP1','RAB3GAP2','RAB3IP','DENND4C','MADD'],
'Ca2+-triggered fusion machinery':['SYT1','SYT4','SYT7','SYT11','DOC2A','DOC2B','CPLX1','CPLX2','UNC13A','UNC13B','UNC13D','STXBP1','STXBP2','CADPS','CADPS2','SNAP25','STX1A','STX3','VAMP2','VAMP8'],
'Dense-core / secretory granule biogenesis & cargo':['CHGA','CHGB','SCG2','SCG3','SCG5','PCSK1','PCSK2','CPE','PTPRN','PTPRN2','SCGN','BAIAP3','HID1','VGF','SYP'],
# unconventional
'Secretory autophagy & GRASP/Golgi bypass (UPS type III–IV)':['GORASP1','GORASP2','SEC22B','TRIM16','TMED10','ATG5','ATG16L1','MAP1LC3B','RAB8A','HSP90AA1','HSPA8','LAMP2'],
'Exosome / MVB-derived vesicle release':['CD63','CD81','CD9','TSG101','PDCD6IP','SDCBP','SMPD3','RAB27A','RAB27B','RAB35','RAB7A','VPS4A','VPS4B','HGS','FLOT1','FLOT2','CHMP4B','STAM'],
'Lysosomal exocytosis':['SYT7','VAMP7','MCOLN1','TFEB','LAMP1','STX4','SNAP23','ASAH1','HEXB','PPT1','RAB10','MYO1C'],
'Leaderless cargo & direct translocation (UPS type I)':['FGF2','FGF1','IL1B','IL1A','IL18','HMGB1','MIF','LGALS1','LGALS3','ANXA1','ANXA2','TXN','GSDMD','CASP1','EN2','ATP1A1'],
}
SEC={k:list(dict.fromkeys(g for g in v if g in allg)) for k,v in SEC_raw.items()}
catS={k:('Constitutive' if i<5 else 'Regulated' if i<8 else 'Unconventional') for i,k in enumerate(SEC)}
cols=['PvsC1','PvsC2','C1vsC2']
gsS=pd.concat([gsea(rank(G[c]),SEC).assign(contrast=c) for c in cols])
WS=gsS.pivot(index='Term',columns='contrast',values='NES').reindex(list(SEC))[cols]
QS=gsS.pivot(index='Term',columns='contrast',values='FDR').reindex(list(SEC))[cols]
gsrS=gsea((U.stat1+U.stat2)/2,{k:[g for g in v if g in U.index] for k,v in SEC.items()})
print({k:f'{len(SEC[k])}/{len(set(SEC_raw[k]))}' for k in SEC})
print((WS.round(2).astype(str)+' ('+QS.round(3).astype(str)+')').to_string())
print(gsrS.round(3).to_string())

# ---- cell 114 | session 07c51fcf | 2026-11-01 21:29:21 | env rnaseq | status ok
rows=[]
for k,v in SEC.items():
    for g in v:
        a_,b_=G['PvsC1'].loc[g],G['PvsC2'].loc[g]
        lc=G['C1vsC2'].log2FoldChange.get(g,np.nan); pc=G['C1vsC2'].padj.get(g,np.nan)
        ps=(a_.padj<0.05)&(b_.padj<0.05)&(np.sign(a_.log2FoldChange)==np.sign(b_.log2FoldChange))
        cs=(not (pc<0.05)) and (abs(lc)<0.5 if not np.isnan(lc) else False)
        rows.append(dict(mode=catS[k],module=k,gene=g,baseMean=a_.baseMean,lfc1=a_.log2FoldChange,padj1=a_.padj,lfc2=b_.log2FoldChange,padj2=b_.padj,lfcC=lc,padjC=pc,
                         status='kept' if ps and cs else 'ctrl_differ' if ps else 'ns'))
TS=pd.DataFrame(rows); TS['mfc']=(TS.lfc1+TS.lfc2)/2
TSu=TS.drop_duplicates('gene')
print(TSu.groupby('mode').status.value_counts().unstack(fill_value=0))
print(TS[TS.status!='ns'].sort_values(['mode','module','mfc'])[['module','gene','baseMean','lfc1','lfc2','lfcC','status']].round(2).to_string())

# ---- cell 115 | session 07c51fcf | 2026-11-01 21:30:09 | env rnaseq | status ok
cm=plt.get_cmap('RdBu_r'); nrm=TwoSlopeNorm(0,-2.5,2.5)
terms=list(SEC); ny=len(terms); gi=gsrS.set_index('Term')
f,(a1,a2)=plt.subplots(1,2,figsize=(7.6,6.4),gridspec_kw=dict(width_ratios=[1.0,1.05],wspace=1.05))
y=np.arange(ny)[::-1]
for xi in range(4):
    for t,yy in zip(terms,y):
        if xi<3: nes,q=WS.loc[t,cols[xi]],QS.loc[t,cols[xi]]
        else:
            if t not in gi.index: a1.text(xi,yy,'n.t.',ha='center',va='center',fontsize=5.5,color='0.5'); continue
            nes,q=gi.loc[t,'NES'],gi.loc[t,'FDR']
        a1.scatter(xi,yy,s=18+60*min(-np.log10(q),3)/3,c=[cm(nrm(nes))],edgecolors='k' if q<0.05 else '0.6',linewidths=1.1 if q<0.05 else 0.4,zorder=3)
short={t:t.replace(' (UPS type III–IV)','').replace(' (UPS type I)','').replace('Secretory autophagy & GRASP/Golgi bypass','Secretory autophagy / GRASP bypass') for t in terms}
a1.set_xticks(range(4)); a1.set_xticklabels(['Patient\nvs Ctrl1','Patient\nvs Ctrl2','Ctrl1\nvs Ctrl2','Patient,\ncontrol-\nstable\ngenes'],fontsize=5.8)
a1.set_yticks(y); a1.set_yticklabels([short[t] for t in terms],fontsize=6); a1.set_xlim(-0.6,3.6); a1.set_ylim(-0.8,ny-0.2)
for xb in (1.5,2.5): a1.axvline(xb,color='0.85',lw=0.6)
cc=[catS[t] for t in terms]
for i in range(1,ny):
    if cc[i]!=cc[i-1]: a1.axhline(ny-i-0.5,color='0.5',lw=0.6,ls='--')
for lab_,start in [('Constitutive',0),('Regulated',5),('Unconventional',8)]:
    a1.text(-0.55,ny-start-0.25,lab_,fontsize=6,color='0.3',weight='bold',va='bottom')
a1.set_title('No secretion mode changes as a whole\n(all FDR ≥ 0.03, none vs both controls)',loc='left')
for qv,lb in [(0.5,'FDR 0.5'),(0.05,'0.05'),(0.001,'≤0.001')]:
    a1.scatter([],[],s=18+60*min(-np.log10(qv),3)/3,c='w',edgecolors='k' if qv<=0.05 else '0.6',label=lb)
a1.legend(loc='upper center',bbox_to_anchor=(0.45,-0.14),ncol=3,frameon=False,fontsize=6,handletextpad=0.2,columnspacing=0.6)
cax=f.add_axes([0.12,-0.07,0.22,0.011]); cb=f.colorbar(mpl.cm.ScalarMappable(nrm,cm),cax=cax,orientation='horizontal'); cb.set_label('GSEA NES',fontsize=6); cb.set_ticks([-2,0,2])
pp=TS[TS.status!='ns'].copy(); pp['o']=pp.module.map({t:i for i,t in enumerate(terms)})
pp=pp.sort_values(['o','mfc']).reset_index(drop=True)
yb=np.arange(len(pp))[::-1]
for i,rw in pp.iterrows():
    v=rw.mfc; c=CU if v>0 else CD
    a2.plot([0,v],[yb[i],yb[i]],color='0.75',lw=0.8,zorder=1)
    a2.scatter(v,yb[i],s=18,facecolors=c if rw.status=='kept' else 'white',edgecolors=c,lw=1.0,zorder=3)
a2.axvline(0,color='0.4',lw=0.6)
a2.set_yticks(yb); a2.set_yticklabels([g+('∗' if bm<100 else '') for g,bm in zip(pp.gene,pp.baseMean)],fontstyle='italic',fontsize=5.4)
prev=None; pm=None
for i,rw in pp.iterrows():
    if rw.module!=prev and i>0: a2.axhline(yb[i]+0.5,color='0.88' if rw['mode']==pm else '0.4',lw=0.5 if rw['mode']==pm else 0.9,ls='-' if rw['mode']==pm else '--')
    prev=rw.module; pm=rw['mode']
a2.set_xlim(-6.5,4.2)
mids=pp.groupby('module',sort=False)['o'].apply(lambda x: yb[x.index].mean())
for m_,ym in mids.items(): a2.text(4.35,ym,short[m_],fontsize=5.2,color='0.3',va='center')
a2.set_xlabel('patient mean log2FC vs both controls')
a2.set_title(f'{len(pp)} secretion genes changed vs both controls',loc='left')
a2.scatter([],[],s=18,facecolors='0.3',edgecolors='0.3',label='controls similar'); a2.scatter([],[],s=18,facecolors='white',edgecolors='0.3',lw=1.0,label='Ctrl1 ≠ Ctrl2')
a2.legend(loc='upper left',frameon=False,fontsize=6)
a2.text(0.0,-0.075,'∗ baseMean < 100',transform=a2.transAxes,fontsize=5.5,color='0.35',va='top')
for a,l in ((a1,'a'),(a2,'b')): a.text(-0.02,1.02,l,transform=a.transAxes,ha='right',va='bottom',fontsize=10,weight='bold')
f.savefig('ms/fig/fig_secretion_modes.png',dpi=300,bbox_inches='tight'); f.savefig('ms/fig/fig_secretion_modes.svg',bbox_inches='tight')
print(QS.min().round(3).to_dict(), len(pp))

# ---- cell 116 | session 07c51fcf | 2026-11-01 21:30:33 | env rnaseq | status ok <-- TARGET
a1.set_title('No secretion mode changes as a whole\nagainst both control lines',loc='left',pad=10)
for t in a1.texts:
    if t.get_text() in ('Constitutive','Regulated','Unconventional'): t.set_x(3.55); t.set_ha('right')
f.savefig('ms/fig/fig_secretion_modes.png',dpi=300,bbox_inches='tight'); f.savefig('ms/fig/fig_secretion_modes.svg',bbox_inches='tight')
TS.to_csv('ms/secretion_modes_genes.csv',index=False)
pd.concat([gsS.assign(set='3 contrasts'),gsrS.assign(contrast='patient, control-stable genes',set='control-stable')]).to_csv('ms/secretion_modes_gsea.csv',index=False)
print('ok')
