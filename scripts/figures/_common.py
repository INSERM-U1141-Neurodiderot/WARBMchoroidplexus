"""Shared helpers for the figure scripts (paths, data loading, style, fonts).

All paths are relative to the repository root, so every script can be run
from anywhere:  python scripts/figures/<script>.py
"""
from pathlib import Path
import os

import numpy as np
import pandas as pd
import matplotlib as mpl

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
RNASEQ = DATA / "rnaseq"
DERIVED = DATA / "derived"
EXTERNAL = DATA / "external"
PANELS = DATA / "figure_panels"
RESULTS = ROOT / "results" / "figures"
RESULTS.mkdir(parents=True, exist_ok=True)

DESEQ = {
    "PvsC1": RNASEQ / "deseq2_Patient_vs_Controle1.csv",
    "PvsC2": RNASEQ / "deseq2_Patient_vs_Controle2.csv",
    "C1vsC2": RNASEQ / "deseq2_Controle1_vs_Controle2.csv",
}
RAW_COUNTS = RNASEQ / "diffanaresultsannotation_deseq2_Experiment1-normalisation_rawCountMatrix.xlsx"
NORM_COUNTS = RNASEQ / "diffanaresultsannotation_deseq2_Experiment1-normalisation_normalisedCountMatrix.xlsx"
DE_SYMBOL = RNASEQ / "DE_all_genes_symbol_level.csv"

# Biological cultures (each one = two sequencing lanes, suffix a/b in the count matrix)
CULTURES = ["2025-328", "2025-331", "2025-332",   # control line 1
            "2025-338", "2025-341", "2025-342",   # control line 2
            "2025-335", "2025-336", "2025-337"]   # WARBM patient
GROUPS = {"Ctrl1": CULTURES[:3], "Ctrl2": CULTURES[3:6], "Patient": CULTURES[6:]}
GROUP_COLORS = {"Ctrl1": "#56B4E9", "Ctrl2": "#0072B2", "Patient": "#D55E00"}


def out(name):
    """Path of an output file in results/figures/."""
    return RESULTS / name


# --------------------------------------------------------------------------- data
def load_deseq_raw():
    return {k: pd.read_csv(v) for k, v in DESEQ.items()}


def by_gene(d):
    """One row per gene symbol: keep the Ensembl id with the highest baseMean."""
    d = d.dropna(subset=["gene_name"])
    return d.loc[d.groupby("gene_name")["baseMean"].idxmax()].set_index("gene_name")


def load_deseq_by_gene():
    return {k: by_gene(d) for k, d in load_deseq_raw().items()}


def control_stable_universe(G):
    """Genes not different between control lines (padj >= 0.05 and |log2FC| < 0.5),
    with a Wald statistic in both patient comparisons. Adds the GSEA rank
    (mean Wald statistic of the two patient comparisons)."""
    m = (G["PvsC1"][["stat"]]
         .join(G["PvsC2"][["stat"]], lsuffix="1", rsuffix="2")
         .join(G["C1vsC2"][["log2FoldChange", "padj"]]))
    U = m[((m.padj >= 0.05) | m.padj.isna()) & (m.log2FoldChange.abs() < 0.5)
          & m.stat1.notna() & m.stat2.notna()].copy()
    U["rank"] = (U.stat1 + U.stat2) / 2
    return U


def load_lane_summed_counts():
    raw = pd.read_excel(RAW_COUNTS, engine="openpyxl")
    R = pd.DataFrame({c: raw[c + "a"] + raw[c + "b"] for c in CULTURES})
    R.index = raw["Id"]
    return R, raw["Gene name"].values


def log2_normalized_counts():
    """DESeq2 median-of-ratios normalisation of lane-summed counts,
    log2(x+1), one row per gene symbol (highest-expressed Ensembl id)."""
    R, names = load_lane_summed_counts()
    lg = np.log(R.replace(0, np.nan))
    ok = lg.notna().all(1)
    gm = lg[ok].mean(1)
    sf = np.exp(lg[ok].sub(gm, axis=0).median())
    N = R / sf
    N["gene"] = names
    N["mean"] = N[CULTURES].mean(1)
    N = (N.sort_values("mean", ascending=False)
           .drop_duplicates("gene").set_index("gene")[CULTURES])
    return np.log2(N + 1)


# --------------------------------------------------------------------------- style
def apply_figure_style(sizes=(8, 7, 6), font=None):
    base, secondary, tick = sizes
    rc = {
        "font.family": "sans-serif",
        "font.size": base, "axes.labelsize": base, "axes.titlesize": base,
        "legend.fontsize": secondary, "xtick.labelsize": tick, "ytick.labelsize": tick,
        "axes.linewidth": 0.6, "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 3, "ytick.major.size": 3,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "axes.spines.top": False, "axes.spines.right": False,
        "legend.frameon": False, "figure.dpi": 200,
        "savefig.dpi": 300, "savefig.bbox": "tight",
        "axes.titlelocation": "left", "lines.linewidth": 1.2, "patch.linewidth": 0.6,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    }
    if font:
        rc["font.sans-serif"] = [font, "Arial", "Liberation Sans", "DejaVu Sans"]
    else:
        rc["font.sans-serif"] = ["Arial", "Liberation Sans", "DejaVu Sans"]
    mpl.rcParams.update(rc)


def panel_letter(ax, letter, dx=-0.18, dy=1.02, fontsize=None):
    import matplotlib.pyplot as plt
    fontsize = fontsize or plt.rcParams.get("font.size", 8) + 1
    ax.text(dx, dy, letter, transform=ax.transAxes, fontweight="bold",
            fontsize=fontsize, va="bottom", ha="left")


def font_file(bold=False, italic=False):
    """Path to an Arial (or metric-compatible) TTF, used by PyMuPDF to retype text.

    Override with the environment variables ARIAL_TTF / ARIAL_BOLD_TTF / ARIAL_ITALIC_TTF /
    ARIAL_BOLD_ITALIC_TTF. The original scripts used C:\\Windows\\Fonts\\arial*.ttf.
    """
    key = {(False, False): "ARIAL_TTF", (True, False): "ARIAL_BOLD_TTF",
           (False, True): "ARIAL_ITALIC_TTF", (True, True): "ARIAL_BOLD_ITALIC_TTF"}[(bold, italic)]
    env = os.environ.get(key)
    if env and Path(env).exists():
        return env
    names = {(False, False): ["arial.ttf", "Arial.ttf", "LiberationSans-Regular.ttf", "DejaVuSans.ttf"],
             (True, False): ["arialbd.ttf", "Arial Bold.ttf", "LiberationSans-Bold.ttf", "DejaVuSans-Bold.ttf"],
             (False, True): ["ariali.ttf", "Arial Italic.ttf", "LiberationSans-Italic.ttf", "DejaVuSans-Oblique.ttf"],
             (True, True): ["arialbi.ttf", "Arial Bold Italic.ttf", "LiberationSans-BoldItalic.ttf",
                            "DejaVuSans-BoldOblique.ttf"]}[(bold, italic)]
    dirs = [Path(r"C:\Windows\Fonts"), Path("/Library/Fonts"), Path("/System/Library/Fonts/Supplemental"),
            Path.home() / ".fonts", Path.home() / ".local/share/fonts",
            Path("/usr/share/fonts"), Path("/usr/local/share/fonts"),
            Path(mpl.get_data_path()) / "fonts" / "ttf"]
    for n in names:
        for d in dirs:
            if not d.exists():
                continue
            hit = next(iter(d.rglob(n)), None) if d.is_dir() else None
            if hit:
                return str(hit)
    raise FileNotFoundError(f"No Arial-compatible font found; set {key}.")
