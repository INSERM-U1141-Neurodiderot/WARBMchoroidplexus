#!/usr/bin/env python3
"""
Figure 1b-c - RAB3GAP1 allele-specific expression and RNA-seq coverage
=====================================================================
Source: rab3gap1_figure.py (team script that produced the panels pasted in Fig. 1;
panel letters A/B here = Fig. 1b/1c, panel C (RPKM) was not used in the article).

Article (manuscript 261128): Fig. 8b-c (Fig. 1b-c in earlier drafts).

Panels:
  A  Allele-specific expression: fraction of reads carrying the paternal nonsense
     allele (c.68G>A / p.Trp23*) per condition                         -> Fig. 1b
  B  Per-base RNA-seq coverage across RAB3GAP1 with gene-structure track -> Fig. 1c
  C  Total RAB3GAP1 expression (RPKM) per sample and condition          (not in article)

Input: the output folder of scripts/rab3gap1_bam/quantif_plot.bash. Its small tables are
stored in data/derived/rab3gap1_multisample/ (per-base depth gzipped), so the figure can be
redrawn without the BAM files.

Usage:  python scripts/figures/fig8bc_rab3gap1_ase.py [results_dir]
Output: results/figures/RAB3GAP1_ASE_figure.{pdf,png}

Changes vs the original script (layout and computations unchanged):
  * default input = data/derived/rab3gap1_multisample, output = results/figures/;
  * depth_perbase.txt may be gzipped (depth_perbase.txt.gz).
Known issues reproduced as published:
  * SNP_POS = 135,171,453 is not c.68 (c.68G>A is chr2:135,052,479, RAB3GAP1 is on the + strand);
  * exons are numbered per Ensembl transcript: "exons 12-17" are coloured/shaded for ALL
    RAB3GAP1 transcripts, so the shaded deletion region is wider than the canonical exons 12-17.
"""

import sys, os, warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.gridspec as gridspec
import matplotlib.ticker as mticker
import matplotlib.colors as mcolors
from matplotlib.lines import Line2D
from scipy import stats as spstats
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_RESULTS = _ROOT / 'data' / 'derived' / 'rab3gap1_multisample'
RESULTS_FIG = _ROOT / 'results' / 'figures'

# ── Journal-style rcParams ─────────────────────────────────────────────────────
plt.rcParams.update({
    "font.family":        "sans-serif",
    "font.sans-serif":    ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
    "font.size":          7,
    "axes.titlesize":     8,
    "axes.labelsize":     7,
    "xtick.labelsize":    6.5,
    "ytick.labelsize":    6.5,
    "axes.linewidth":     0.6,
    "xtick.major.width":  0.6,
    "ytick.major.width":  0.6,
    "xtick.major.size":   2.5,
    "ytick.major.size":   2.5,
    "xtick.minor.size":   1.5,
    "ytick.minor.size":   1.5,
    "legend.fontsize":    6.5,
    "legend.frameon":     False,
    "pdf.fonttype":       42,
    "ps.fonttype":        42,
    "axes.spines.top":    False,
    "axes.spines.right":  False,
})

# ── Constants ──────────────────────────────────────────────────────────────────
GENE_START = 135_052_283
GENE_END   = 135_176_667
SNP_POS    = 135_171_453      # g.G5215A / c.68G>A on minus strand
DEL_EXONS  = set(range(12, 18))  # exons 12-17 (maternal deletion)

# Colours — Nature Genetics / Cell style, colourblind-friendly
PALETTE = {
    "control_line1":  "#2B6CB0",   # steel blue
    "control_line2":  "#276749",   # forest green
    "patient_line":   "#C53030",   # crimson
}
FALLBACK_COLORS = ["#7B341E","#553C9A","#B7791F","#276749","#234E52"]

EXON_COLOR   = "#4299E1"   # intact exon blocks
DEL_COLOR    = "#E53E3E"   # exons 12-17
SNP_COLOR    = "#276749"   # SNP marker
INTRON_COLOR = "#718096"


# ── Utilities ─────────────────────────────────────────────────────────────────

def exon_num(name):
    try:    return int(str(name).split("_")[1])
    except: return 999

def get_cond_color(conditions):
    out, fb = {}, iter(FALLBACK_COLORS)
    for c in conditions:
        out[c] = PALETTE.get(c, next(fb, "#333333"))
    return out

def sig_label(p):
    if p < 0.001: return "***"
    if p < 0.01:  return "**"
    if p < 0.05:  return "*"
    return "ns"

def panel_label(ax, letter, dx=-0.14, dy=1.07):
    ax.text(dx, dy, letter, transform=ax.transAxes,
            fontsize=11, fontweight="bold", va="top", ha="left",
            fontfamily="sans-serif")


# ── Data loading ───────────────────────────────────────────────────────────────

def load_data(d):
    out = {}

    # Allele-specific counts
    p = os.path.join(d, "merged", "allele_counts_all_samples.tsv")
    if os.path.exists(p):
        ac = pd.read_csv(p, sep="\t")
        ac["ratio_alt_pct"] = pd.to_numeric(ac["ratio_alt_pct"], errors="coerce")
        out["allele"] = ac.dropna(subset=["ratio_alt_pct"])
    else:
        out["allele"] = pd.DataFrame()

    # RPKM
    p = os.path.join(d, "merged", "junction_and_rpkm_all_samples.tsv")
    if os.path.exists(p):
        rk = pd.read_csv(p, sep="\t")
        rk["rpkm"] = pd.to_numeric(rk["rpkm"], errors="coerce")
        out["rpkm"] = rk.dropna(subset=["rpkm"])
    else:
        out["rpkm"] = pd.DataFrame()

    # Per-base profiles
    sdir     = os.path.join(d, "per_sample")
    profiles = {}
    if os.path.isdir(sdir):
        for sd in sorted(os.listdir(sdir)):
            fp = os.path.join(sdir, sd, "depth_perbase.txt")
            if not os.path.exists(fp):
                fp += ".gz"          # repo copy is gzipped
            if not os.path.exists(fp):
                continue
            try:
                df = pd.read_csv(fp, sep="\t", header=None,
                                 names=["sample","condition","pos","depth"])
                if df.empty: continue
                step = max(1, len(df) // 3500)
                df   = df.iloc[::step].copy()
                profiles[(df["condition"].iloc[0], df["sample"].iloc[0])] = df
            except Exception:
                pass
    out["profiles"] = profiles

    # Exon BED
    p = os.path.join(d, "RAB3GAP1_exons_all.bed")
    if os.path.exists(p):
        bed = pd.read_csv(p, sep="\t", header=None,
                          names=["chr","start","end","name","score","strand"])
        bed["exon_num"] = bed["name"].apply(exon_num)
        out["exons"] = bed.sort_values("exon_num").reset_index(drop=True)
    else:
        out["exons"] = pd.DataFrame()

    return out


# ── Panel A ────────────────────────────────────────────────────────────────────

def draw_A(ax, allele, cond_color, conditions):
    rng = np.random.default_rng(42)

    if allele.empty:
        ax.text(0.5, 0.5, "No data", ha="center", va="center",
                transform=ax.transAxes, color="gray", fontsize=7)
        return

    for i, cond in enumerate(conditions):
        vals  = allele.loc[allele["condition"] == cond, "ratio_alt_pct"].values
        col   = cond_color[cond]
        rgb   = mcolors.to_rgb(col)

        ax.boxplot(vals, positions=[i], widths=0.36, patch_artist=True,
                   showfliers=False, zorder=3,
                   boxprops=dict(facecolor=(*rgb, 0.15),
                                 edgecolor=col, linewidth=0.9),
                   medianprops=dict(color=col, linewidth=2.0),
                   whiskerprops=dict(color=col, linewidth=0.9),
                   capprops=dict(color=col, linewidth=0.9))

        jit = rng.uniform(-0.09, 0.09, len(vals))
        ax.scatter(i + jit, vals, color=col, s=18, alpha=0.88, zorder=5,
                   edgecolors="white", linewidths=0.35)

    # Reference lines
    for y, ls in [(0, ":"), (50, ":"), (100, ":")]:
        ax.axhline(y, color="#A0AEC0", linewidth=0.55, linestyle=ls, zorder=0)

    # Significance brackets
    pat  = [c for c in conditions if "patient" in c.lower()]
    ctrl = [c for c in conditions if "patient" not in c.lower()]
    if pat and len(allele) > 1:
        pv = allele.loc[allele["condition"] == pat[0], "ratio_alt_pct"].values
        pi = conditions.index(pat[0])
        yb = 106
        for c in ctrl:
            cv  = allele.loc[allele["condition"] == c, "ratio_alt_pct"].values
            ci_ = conditions.index(c)
            if len(pv) >= 2 and len(cv) >= 2:
                _, p = spstats.mannwhitneyu(pv, cv, alternative="two-sided")
                lbl  = sig_label(p)
            else:
                lbl = "n.d."
            x1, x2 = sorted([pi, ci_])
            h = 2.5
            ax.plot([x1, x1, x2, x2], [yb, yb+h, yb+h, yb],
                    color="#4A5568", lw=0.65, clip_on=False)
            ax.text((x1+x2)/2, yb+h+0.4, lbl, ha="center", va="bottom",
                    fontsize=6.5, clip_on=False,
                    color="#4A5568",
                    fontstyle="italic" if lbl == "ns" else "normal")
            yb += 13

    ax.set_xticks(range(len(conditions)))
    ax.set_xticklabels([c.replace("_", "\n") for c in conditions],
                       linespacing=1.15)
    ax.set_ylabel("Paternal allele reads (%)", labelpad=3)
    ax.set_ylim(-8, 128)
    ax.yaxis.set_major_locator(mticker.MultipleLocator(25))
    ax.set_title("Allele-specific expression\n(paternal c.68G>A)", pad=3, loc="left")


# ── Panel B ────────────────────────────────────────────────────────────────────

def draw_gene_track(ax, exons, xmin, xmax):
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(-1.5, 2.0)
    ax.axis("off")

    ax.plot([xmin, xmax], [0.5, 0.5],
            color=INTRON_COLOR, lw=1.0, zorder=1, solid_capstyle="round")

    # Orientation arrows
    span = (xmax - xmin)
    for xa in np.linspace(xmin + span*0.07, xmax - span*0.07, 8):
        ax.annotate("", xy=(xa + span*0.01, 0.5), xytext=(xa, 0.5),
                    arrowprops=dict(arrowstyle="-|>", color=INTRON_COLOR,
                                    lw=0.4, mutation_scale=4),
                    annotation_clip=False)

    if exons.empty:
        return

    for _, row in exons.iterrows():
        en  = row["exon_num"]
        col = DEL_COLOR if en in DEL_EXONS else EXON_COLOR
        w   = row["end"] - row["start"]
        ax.add_patch(mpatches.Rectangle(
            (row["start"], 0.07), w, 0.87,
            linewidth=0, facecolor=col, zorder=2))
        n_ex = exons["exon_num"].max()
        if en == 1 or en == n_ex or en % 5 == 0 or en in DEL_EXONS:
            ax.text(row["start"] + w/2, 1.10, str(en),
                    ha="center", va="bottom", fontsize=5,
                    color="#2D3748",
                    fontweight="bold" if en in DEL_EXONS else "normal")

    ax.axvline(SNP_POS, color=SNP_COLOR, lw=1.1,
               linestyle="--", ymin=0.05, ymax=0.95, zorder=4)
    ax.text(SNP_POS, -0.8, "c.68G>A", ha="center", va="top",
            fontsize=5, color=SNP_COLOR, style="italic")


def draw_B(ax_gene, axes_cov, profiles, exons, cond_color, conditions):
    if not profiles:
        ax_gene.text(0.5, 0.5, "No depth data", ha="center", va="center",
                     transform=ax_gene.transAxes, color="gray")
        ax_gene.axis("off")
        return

    all_pos = np.concatenate([df["pos"].values for df in profiles.values()])
    xmin, xmax = int(all_pos.min()), int(all_pos.max())

    draw_gene_track(ax_gene, exons, xmin, xmax)
    ax_gene.set_title(
        f"RAB3GAP1  chr2:{xmin:,}–{xmax:,}", pad=3, loc="left")

    # Deletion region
    del_s = del_e = None
    if not exons.empty:
        d12 = exons[exons["exon_num"].isin(DEL_EXONS)]
        if not d12.empty:
            del_s, del_e = d12["start"].min(), d12["end"].max()

    # Legend on gene track
    handles = [
        mpatches.Patch(facecolor=EXON_COLOR, edgecolor="none",
                       label="Exons (intact allele)"),
        mpatches.Patch(facecolor=DEL_COLOR, edgecolor="none",
                       label="Exons 12–17 (maternal deletion)"),
        Line2D([0],[0], color=SNP_COLOR, lw=1.0, linestyle="--",
               label="Paternal SNP (c.68G>A)"),
    ]
    ax_gene.legend(handles=handles, loc="lower right",
                   fontsize=5.5, ncol=3,
                   bbox_to_anchor=(1.0, 1.65), frameon=False)

    gmax = max(df["depth"].max() for df in profiles.values()) * 1.10

    for ai, cond in enumerate(conditions):
        ax    = axes_cov[ai]
        col   = cond_color[cond]
        cprof = [(k, v) for k, v in profiles.items() if k[0] == cond]

        # Individual traces
        for (_, _smp), df in cprof:
            ax.plot(df["pos"], df["depth"],
                    color=col, lw=0.28, alpha=0.40, zorder=2)

        # Mean ± shade
        if cprof:
            dfs = [df.set_index("pos")["depth"] for _, df in cprof]
            combined = pd.concat(dfs, axis=1).fillna(0).sort_index()
            mean_d   = combined.mean(axis=1)
            std_d    = combined.std(axis=1).fillna(0)
            ax.fill_between(mean_d.index, mean_d - std_d, mean_d + std_d,
                            color=col, alpha=0.12, linewidth=0, zorder=1)
            ax.plot(mean_d.index, mean_d.values,
                    color=col, lw=1.0, zorder=3)

        if del_s and del_e:
            ax.axvspan(del_s, del_e, alpha=0.07, color=DEL_COLOR,
                       linewidth=0, zorder=0)
            for xb in [del_s, del_e]:
                ax.axvline(xb, color=DEL_COLOR, lw=0.55,
                           linestyle="--", alpha=0.45)

        ax.axvline(SNP_POS, color=SNP_COLOR, lw=0.8, linestyle="--", alpha=0.7)

        n = len(cprof)
        ax.set_xlim(xmin, xmax)
        ax.set_ylim(0, gmax)
        ax.set_ylabel(cond.replace("_", " ") + f"\n(n={n})",
                      fontsize=6, labelpad=2)
        ax.yaxis.set_major_locator(mticker.MaxNLocator(3, integer=True))
        ax.xaxis.set_major_formatter(
            mticker.FuncFormatter(lambda v, _: f"{v/1e6:.2f}"))
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["bottom"].set_linewidth(0.5)
        ax.spines["left"].set_linewidth(0.5)

        if ai < len(conditions) - 1:
            ax.set_xticklabels([])
        else:
            ax.set_xlabel("Genomic position (Mb)", labelpad=2)


# ── Panel C ────────────────────────────────────────────────────────────────────

def draw_C(ax, rpkm_df, cond_color, conditions):
    rng = np.random.default_rng(42)

    if rpkm_df.empty:
        ax.text(0.5, 0.5, "No RPKM data", ha="center", va="center",
                transform=ax.transAxes, color="gray")
        return

    ctrl_vals  = rpkm_df.loc[
        ~rpkm_df["condition"].str.contains("patient", case=False), "rpkm"]
    ctrl_med   = ctrl_vals.median() if len(ctrl_vals) > 0 else None

    for i, cond in enumerate(conditions):
        vals = rpkm_df.loc[rpkm_df["condition"] == cond, "rpkm"].values
        col  = cond_color[cond]
        rgb  = mcolors.to_rgb(col)
        mean = vals.mean() if len(vals) else 0
        sem  = (vals.std(ddof=1) / np.sqrt(len(vals))
                if len(vals) > 1 else 0)

        ax.bar(i, mean, width=0.50, color=(*rgb, 0.65),
               edgecolor=col, linewidth=0.8, zorder=2)
        ax.errorbar(i, mean, yerr=sem, fmt="none",
                    ecolor="#2D3748", elinewidth=0.8,
                    capsize=2.8, capthick=0.8, zorder=4)
        jit = rng.uniform(-0.12, 0.12, len(vals))
        ax.scatter(i + jit, vals, color=col, s=18, alpha=0.90, zorder=5,
                   edgecolors="white", linewidths=0.35)

    if ctrl_med:
        ax.axhline(ctrl_med * 0.5, color="#C53030", lw=0.85,
                   linestyle=":", alpha=0.80, zorder=1,
                   label="50% ctrl median")
        ax.axhline(ctrl_med, color="#718096", lw=0.65,
                   linestyle="--", alpha=0.55, zorder=1,
                   label="ctrl median")
        ax.legend(loc="upper right", fontsize=6,
                  handlelength=1.8, labelspacing=0.3)

    ax.set_xticks(range(len(conditions)))
    ax.set_xticklabels([c.replace("_", "\n") for c in conditions],
                       linespacing=1.15)
    ax.set_ylabel("RPKM", labelpad=3)
    ax.set_ylim(bottom=0)
    ax.set_xlim(-0.55, len(conditions) - 0.45)
    ax.yaxis.set_major_locator(mticker.MaxNLocator(5, integer=True))
    ax.set_title("Total expression level", pad=3, loc="left")


# ── Assemble figure ────────────────────────────────────────────────────────────

def build_figure(results_dir):
    data       = load_data(results_dir)
    plot_dir   = str(RESULTS_FIG)
    os.makedirs(plot_dir, exist_ok=True)

    allele   = data["allele"]
    rpkm_df  = data["rpkm"]
    profiles = data["profiles"]
    exons    = data["exons"]

    # Condition order: controls alphabetically, then patients
    all_c = []
    for df in [allele, rpkm_df]:
        if not df.empty:
            all_c = df["condition"].unique().tolist(); break
    if not all_c:
        all_c = list({k[0] for k in profiles})

    ctrl       = sorted(c for c in all_c if "patient" not in c.lower())
    pat        = sorted(c for c in all_c if "patient"     in c.lower())
    conditions = ctrl + pat
    n_cond     = len(conditions)
    cond_color = get_cond_color(conditions)

    # ── Figure canvas ─────────────────────────────────────────────────────────
    # Nature: max 174 mm wide (two-column) × up to 234 mm tall
    fig_w = 17.4 / 2.54   # → 6.85 in
    fig_h = 20.5 / 2.54   # → 8.07 in
    fig   = plt.figure(figsize=(fig_w, fig_h))

    # Top-level: 2 columns
    outer = gridspec.GridSpec(
        1, 2, figure=fig,
        width_ratios=[1, 1.7],
        wspace=0.45,
        left=0.09, right=0.97,
        top=0.95, bottom=0.07)

    # Left: A (top) + C (bottom)
    left = gridspec.GridSpecFromSubplotSpec(
        2, 1, subplot_spec=outer[0],
        height_ratios=[1.1, 0.95],
        hspace=0.54)

    ax_A = fig.add_subplot(left[0])
    ax_C = fig.add_subplot(left[1])

    # Right: gene track + n_cond coverage
    hr = [0.50] + [1.0] * n_cond
    right = gridspec.GridSpecFromSubplotSpec(
        1 + n_cond, 1, subplot_spec=outer[1],
        height_ratios=hr,
        hspace=0.06)

    ax_gene  = fig.add_subplot(right[0])
    axes_cov = [fig.add_subplot(right[i+1]) for i in range(n_cond)]

    # ── Draw ─────────────────────────────────────────────────────────────────
    draw_A(ax_A, allele, cond_color, conditions)
    draw_B(ax_gene, axes_cov, profiles, exons, cond_color, conditions)
    draw_C(ax_C, rpkm_df, cond_color, conditions)

    # Panel letters
    panel_label(ax_A,    "A", dx=-0.16, dy=1.09)
    panel_label(ax_gene, "B", dx=-0.05, dy=1.25)
    panel_label(ax_C,    "C", dx=-0.16, dy=1.09)

    # Shared legend (bottom)
    leg_h = [mpatches.Patch(facecolor=cond_color[c], edgecolor=cond_color[c],
                             label=c.replace("_", " "))
             for c in conditions]
    fig.legend(handles=leg_h, loc="lower center", ncol=n_cond,
               fontsize=6.5, frameon=False,
               bbox_to_anchor=(0.5, 0.002),
               columnspacing=1.2, handlelength=1.0)

    # ── Save ─────────────────────────────────────────────────────────────────
    base = os.path.join(plot_dir, "RAB3GAP1_ASE_figure")
    fig.savefig(base + ".pdf", bbox_inches="tight")
    fig.savefig(base + ".png", bbox_inches="tight", dpi=300)
    plt.close(fig)
    print(f"  ✓  {base}.pdf")
    print(f"  ✓  {base}.png")
    return base + ".png"


if __name__ == "__main__":
    rdir = sys.argv[1] if len(sys.argv) > 1 else str(DEFAULT_RESULTS)
    if not os.path.isdir(rdir):
        print(f"ERROR: '{rdir}' not found", file=sys.stderr)
        sys.exit(1)
    print(f"Reading results from: {rdir}")
    build_figure(rdir)