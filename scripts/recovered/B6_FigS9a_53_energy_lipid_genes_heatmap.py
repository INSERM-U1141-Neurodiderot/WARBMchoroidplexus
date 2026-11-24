# B6: Fig. S9a heatmap of 53 energy/lipid genes -> fig_control_stable_heatmap.svg, Additional_file_15_FigureS9_energy_lipid_genes.svg
# Recovered verbatim from the Claude Science execution log (project proj_4f2940a7e739).
# Target cell(s): session 07c51fcf cell 27, session 8039902e cell 503
# Automatic backward slice: only the cells that define names or write files needed by the targets are kept, in execution order.
# Each KERNEL block started from a fresh Python process; run the blocks in order.
# host.artifact_path('<version_id>') works only inside Claude Science; elsewhere replace it with the path to the file listed below.
# Artifact versions referenced:
#   09cb8077-1d74-475a-ab75-85920b26d87a  ->  metabolic_control_stable_results.xlsx
#   47636919-2186-465c-9c6a-227e1de92e1f  ->  deseq2_Patient_vs_Controle2.csv
#   6eefad22-4ba1-4a18-82cc-10b93f00b27f  ->  diffanaresultsannotation_deseq2_Experiment1-normalisation_normalisedCountMatrix.xlsx
#   87fb0f11-91e9-417a-95cc-a9fcdf4f49a4  ->  deseq2_Patient_vs_Controle1.csv
#   8b077e07-172e-438b-b42f-a36d6a84f77c  ->  diffanaresultsannotation_deseq2_Experiment1-normalisation_rawCountMatrix.xlsx
#   a6da260a-ca8d-487f-ac9e-effce74bafbd  ->  Truchon-Dufour-Noël-et-al_FBCNS_261115.docx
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

# ---- cell 27 | session 07c51fcf | 2026-10-29 13:35:06 | env rnaseq | status ok <-- TARGET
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

# ============================================================================
# KERNEL 2da54fc1 (session 8039902e, conda env 'python') -- the cells below ran in one Python process
# ============================================================================

# ---- cell 497 | session 8039902e | 2026-11-15 17:04:19 | env python | status ok
import docx, re, os, zipfile, shutil, json, copy, collections
os.makedirs('fb15',exist_ok=True)
src=host.artifact_path('a6da260a-ca8d-487f-ac9e-effce74bafbd'); shutil.copy(src,'fb15/orig.docx')
D=docx.Document('fb15/orig.docx'); P=D.paragraphs
with open('fb15/paras.txt','w',encoding='utf-8') as f:
    for i,p in enumerate(P): f.write(f'[{i}] ({p.style.name}) {p.text}\n')
xml=zipfile.ZipFile('fb15/orig.docx').read('word/document.xml').decode('utf8')
print(len(P),'fields',xml.count('fldCharType="begin"'),'ZOTERO',xml.count('ZOTERO'),'comments',xml.count('commentReference'),'strike',xml.count('<w:strike'),'red',xml.count('FF0000'))
for i,p in enumerate(P):
    t=p.text
    if any(k in t for k in ['MRI','ventricul','Here supp','Lipid metabolism','lathosterol','Additional file 14','Additional file 13','Berkowicz']):
        print(i,t[:300]); print()

# ---- cell 501 | session 8039902e | 2026-11-15 17:08:06 | env python | status ok
import pandas as pd, numpy as np
xf=pd.ExcelFile(host.artifact_path('09cb8077-1d74-475a-ab75-85920b26d87a'))
kept=xf.parse('kept_metabolic_genes'); mods=xf.parse('module_GSEA_control_stable')
print(kept[['category','module','gene','log2FC_PvsC1','log2FC_PvsC2','log2FC_C1vsC2','padj_C1vsC2','patient_mean_log2FC']].to_string())
print(mods[mods.category=='Energy'][['module','n_control_stable_genes','NES','FDR']].to_string())
nc=pd.read_excel(host.artifact_path('6eefad22-4ba1-4a18-82cc-10b93f00b27f'))
samples=[c for c in nc.columns if str(c).startswith(('Control','Patient'))]
nc['mean']=nc[samples].mean(axis=1); ncs=nc.sort_values('mean',ascending=False).drop_duplicates('Gene name').set_index('Gene name')
missing=[g for g in kept.gene if g not in ncs.index]; print('missing',missing, samples)

# ---- cell 502 | session 8039902e | 2026-11-15 17:08:56 | env python | status ok
import matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
mpl.rcParams.update({'font.family':'Arial','pdf.fonttype':42,'svg.fonttype':'none','font.size':7,'axes.linewidth':0.6,
 'xtick.major.width':0.6,'ytick.major.width':0.6,'xtick.labelsize':7,'ytick.labelsize':7,'xtick.major.size':2,'ytick.major.size':0})
MM=1/25.4
genes=kept.gene.tolist(); cats=kept.category.tolist(); modl=kept.module.tolist()
X=np.log2(ncs.loc[genes,samples].astype(float)+1)
Z=((X.T-X.mean(axis=1))/X.std(axis=1,ddof=1)).T.values
lab_samples=['328','331','332','338','341','342','335','336','337']
nE=cats.count('Energy'); gap=0.8
ypos=np.array([i if c=='Energy' else i+gap for i,c in enumerate(cats)])
rowh=3.15; top=10; Hrows=(len(genes)+gap)*rowh
FW,FH=170,top+Hrows+22
fig=plt.figure(figsize=(FW*MM,FH*MM))
def ax_mm(x,y,w,h): return fig.add_axes([x/FW,1-(y+h)/FH,w/FW,h/FH])
hx,hw=27,63
axh=ax_mm(hx,top,hw,Hrows)
norm=TwoSlopeNorm(vmin=-2,vcenter=0,vmax=2)
for yi,zrow in zip(ypos,Z):
    for j,v in enumerate(zrow):
        axh.add_patch(plt.Rectangle((j,yi),1,1,color=plt.cm.RdBu_r(norm(np.clip(v,-2,2))),lw=0))
axh.set_xlim(0,9); axh.set_ylim(ypos.max()+1,0)
for xv in (3,6): axh.axvline(xv,color='white',lw=1.5)
axh.axhline(nE+gap/2,color='black',lw=0.8,xmin=-0.0)
axh.set_yticks(ypos+0.5); axh.set_yticklabels(genes,style='italic'); axh.tick_params(axis='y',pad=1.5)
axh.set_xticks(np.arange(9)+0.5); axh.set_xticklabels(lab_samples,rotation=90)
for s in axh.spines.values(): s.set_visible(False)
for k,g in enumerate(['Ctrl1','Ctrl2','Patient']): axh.text(1.5+3*k,-0.6,g,ha='center',va='bottom',fontsize=8,fontweight='bold')
# category labels (rotated)
fig.text(3/FW,1-(top+nE*rowh/2)/FH,'Energy',rotation=90,ha='center',va='center',fontsize=8,fontweight='bold')
fig.text(3/FW,1-(top+(nE+gap+(len(genes)-nE)/2)*rowh)/FH,'Lipid',rotation=90,ha='center',va='center',fontsize=8,fontweight='bold')
# bars
axb=ax_mm(hx+hw+4,top,24,Hrows)
mfc=kept.patient_mean_log2FC.values
axb.barh(ypos+0.5,mfc,height=0.72,color=['#b2182b' if v>0 else '#2166ac' for v in mfc])
axb.axvline(0,color='black',lw=0.6); axb.set_ylim(ypos.max()+1,0); axb.set_xlim(-3.3,2.6); axb.set_yticks([])
axb.set_xticks([-2,0,2]); 
for s in ('top','right','left'): axb.spines[s].set_visible(False)
axb.set_xlabel('Patient mean log2 fold change\nvs both controls',fontsize=7)
# module labels and separators
start=0
blocks=[]
for i in range(1,len(genes)+1):
    if i==len(genes) or modl[i]!=modl[start]:
        blocks.append((start,i-1,modl[start])); start=i
for a_,b_,m in blocks:
    y0=ypos[a_]; y1=ypos[b_]+1
    axb.text(2.75,(y0+y1)/2,m,ha='left',va='center',fontsize=7,clip_on=False)
    if b_<len(genes)-1 and not (cats[b_]=='Energy' and cats[b_+1]=='Lipid'):
        axb.plot([-3.3,9.0],[y1,y1],color='#bbbbbb',lw=0.4,clip_on=False)
        axh.axhline(y1,color='white',lw=0.6)
axb.plot([-3.3,9.0],[nE+gap/2]*2,color='black',lw=0.8,clip_on=False)
# colorbar
cax=ax_mm(hx+6,top+Hrows+12,hw-12,2.6)
cb=mpl.colorbar.ColorbarBase(cax,cmap=plt.cm.RdBu_r,norm=mpl.colors.Normalize(-2,2),orientation='horizontal',ticks=[-2,-1,0,1,2])
cb.outline.set_linewidth(0.5); cax.tick_params(labelsize=7,length=2)
cax.set_xlabel('z-score of log2 normalized counts',fontsize=7,labelpad=2)
fig.canvas.draw(); r_=fig.canvas.get_renderer()
texts=[(t,t.get_window_extent(r_)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
ov=[(a.get_text()[:20],b.get_text()[:20]) for i,(a,ba) in enumerate(texts) for b,bb in texts[i+1:] if ba.overlaps(bb)]
fb=fig.bbox; out_=[t.get_text()[:25] for t,b in texts if b.x0<fb.x0-1 or b.x1>fb.x1+1 or b.y0<fb.y0-1 or b.y1>fb.y1+1]
print('overlaps',ov[:10],'outside',out_, 'sizes',sorted({t.get_fontsize() for t,_ in texts}), 'FH',FH)
os.makedirs('fb15/fig',exist_ok=True)
kw=dict(bbox_inches='tight',pad_inches=0.03)
fig.savefig('fb15/fig/Additional_file_15_FigureS9_energy_lipid_genes.png',dpi=300,**kw)

# ---- cell 503 | session 8039902e | 2026-11-15 17:09:51 | env python | status ok <-- TARGET
base='fb15/fig/Additional_file_15_FigureS9_energy_lipid_genes'
fig.savefig(base+'.pdf',**kw); fig.savefig(base+'.svg',**kw); fig.savefig(base+'.tif',dpi=300,pil_kwargs={'compression':'tiff_lzw'},**kw)
from lxml import etree
from docx.oxml.ns import qn
ORDER=['rStyle','rFonts','b','bCs','i','iCs','caps','smallCaps','strike','dstrike','outline','shadow','emboss','imprint','noProof','snapToGrid','vanish','webHidden','color','spacing','w','kern','position','sz','szCs','highlight','u','effect','bdr','shd','fitText','vertAlign','rtl','cs','em','lang','eastAsianLayout','specVanish','oMath']
def set_rpr(r,tag,attrs=None):
    rpr=r.find(qn('w:rPr'))
    if rpr is None: rpr=etree.Element(qn('w:rPr')); r.insert(0,rpr)
    old=rpr.find(qn('w:'+tag))
    if old is not None: rpr.remove(old)
    el=etree.Element(qn('w:'+tag))
    for k_,v_ in (attrs or {}).items(): el.set(qn('w:'+k_),v_)
    pos=ORDER.index(tag); idx=len(rpr)
    for j,ch in enumerate(rpr):
        nm=etree.QName(ch).localname
        if nm in ORDER and ORDER.index(nm)>pos: idx=j; break
    rpr.insert(idx,el)
red=lambda r: set_rpr(r,'color',{'val':'FF0000'})
def strike(r): set_rpr(r,'strike'); red(r)
def raw_runs(el):
    info=[]; inres=[]
    for r in el.iter(qn('w:r')):
        fc=r.find(qn('w:fldChar'))
        if fc is not None:
            t=fc.get(qn('w:fldCharType'))
            if t=='begin': inres.append(False)
            elif t=='separate' and inres: inres[-1]=True
            elif t=='end' and inres: inres.pop()
            continue
        if r.findall(qn('w:t')) and not r.findall(qn('w:instrText')):
            info.append([r,''.join(t.text or '' for t in r.findall(qn('w:t'))),len(inres)>0])
    return info
def runs_info(p):
    el=p._p if hasattr(p,'_p') else p
    return [x for x in raw_runs(el) if x[0].find(qn('w:rPr')) is None or x[0].find(qn('w:rPr')).find(qn('w:strike')) is None]
def ptext(p): return ''.join(x[1] for x in runs_info(p))
def _set_text(r,txt):
    for t in r.findall(qn('w:t')): r.remove(t)
    t=etree.SubElement(r,qn('w:t')); t.text=txt; t.set('{http://www.w3.org/XML/1998/namespace}space','preserve')
def split_at(p,pos):
    acc=0
    for r,txt,inf in runs_info(p):
        if acc<pos<acc+len(txt):
            r2=copy.deepcopy(r); _set_text(r,txt[:pos-acc]); _set_text(r2,txt[pos-acc:]); r.addnext(r2); return
        acc+=len(txt)
def newrun(base,txt,italic=False):
    r2=copy.deepcopy(base)
    for ch in list(r2):
        if etree.QName(ch).localname!='rPr': r2.remove(ch)
    rpr=r2.find(qn('w:rPr'))
    if rpr is not None:
        for tg in ('strike','dstrike','vanish','i','iCs','vertAlign','b','bCs'):
            e=rpr.find(qn('w:'+tg))
            if e is not None: rpr.remove(e)
    t=etree.SubElement(r2,qn('w:t')); t.text=txt; t.set('{http://www.w3.org/XML/1998/namespace}space','preserve')
    red(r2)
    if italic: set_rpr(r2,'i')
    return r2
def field_end_after(r):
    p=r
    while p.tag!=qn('w:p'): p=p.getparent()
    allr=list(p.iter(qn('w:r'))); i=allr.index(r); depth=1
    for rr in allr[i+1:]:
        fc=rr.find(qn('w:fldChar'))
        if fc is not None:
            t=fc.get(qn('w:fldCharType'))
            if t=='begin': depth+=1
            elif t=='end':
                depth-=1
                if depth==0: return rr
    return r
print('ok')
