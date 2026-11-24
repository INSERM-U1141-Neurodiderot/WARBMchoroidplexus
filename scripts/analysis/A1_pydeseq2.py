"""A1 - PyDESeq2 differential expression of the patient-fibroblast RNA-seq.

Produces (results/analysis/):
    deseq2_Patient_vs_Controle1.csv
    deseq2_Patient_vs_Controle2.csv
    deseq2_Controle1_vs_Controle2.csv
One row per Ensembl gene: Id, gene_name, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj
(PyDESeq2 Wald tests). These are the reference tables data/rnaseq/deseq2_*.csv read by every
transcriptome figure and by A2 (Table S2), A3, A4.

Input:
    data/rnaseq/diffanaresultsannotation_deseq2_Experiment1-normalisation_rawCountMatrix.xlsx
    (Eoulsan HTSeq-count matrix, 18 libraries = 9 cultures x 2 lanes a/b; artifact 8b077e07).

Method (identical to the original cells): the two sequencing lanes of each culture are summed;
genes with a total count >= 10 are kept; DeseqDataSet(design="~condition", refit_cooks=True)
(PyDESeq2 0.5.4, default settings, no LFC shrinkage); Wald contrasts.

Source: scripts/recovered/A1_pydeseq2_differential_expression.py
    - session 290d9b4d cells 17-19 (kernel 'python'): load 8b077e07, sum lanes, condition per
      culture (328/331/332 = Controle1, 338/341/342 = Controle2, 335/336/337 = Patient);
    - session 290d9b4d cell 20 (kernel 'rnaseq', TARGET): 9-culture DESeq2 -> Patient vs
      Controle1 and Patient vs Controle2.

Deviations from the verbatim code:
    - The handoff files (handoff/collapsed_counts18.csv, gene_names18.csv, design18.json) that
      passed data between the two kernels are replaced by in-memory objects.
    - deseq2_Controle1_vs_Controle2.csv is NOT written by cell 20. It was written at 11:26 on
      27/10 (artifact ebcf23e8), before cell 17, by the first, controls-only analysis of the same
      session (cells 6-16; only cell 6 is in the recovered slice: it saved the 6 lane-summed
      control cultures and the Controle1/Controle2 design). Those cells read the earlier upload
      da8c0173 of the raw count matrix, which contains only the 12 control libraries; its control
      columns and annotation are identical to 8b077e07 (asserted in cell 18 and re-checked), so
      the repository matrix is used here. The 6-culture model (same filter rowSum >= 10, same
      DeseqDataSet settings, contrast Controle1 vs Controle2) is a reconstruction; it is
      checked against data/rnaseq/deseq2_Controle1_vs_Controle2.csv (24,565 genes, vs 26,087
      for the 9-culture model).
    - Exploratory QC prints (library sizes, correlations, PCA, sex genes) are dropped.

Reproducibility note: the rerun is deterministic in a given environment but not bit-identical
to the reference CSVs (same genes, identical baseMean; log2FC within 1e-3; lfcSE within 0.05%
for 98% of genes, a few dozen genes with different dispersion estimates). The original
session's own reruns differ from each other in the same way (DE_all_genes_symbol_level.csv vs
deseq2_*.csv). Counts: padj < 0.05 = 7,993 / 8,053 / 6,004 (published 7,958 / 8,052 / 6,005).
Downstream tables (A2 Table S2, A3, A4) read the reference copies in data/rnaseq/.

Run:  python scripts/analysis/A1_pydeseq2.py      (about 1 min)
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "figures"))
from _common import RAW_COUNTS, ROOT  # noqa: E402

import pandas as pd  # noqa: E402
from pydeseq2.dds import DeseqDataSet  # noqa: E402
from pydeseq2.ds import DeseqStats  # noqa: E402

OUT = ROOT / "results" / "analysis"
OUT.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------- counts (cells 17-19)
xl = pd.ExcelFile(RAW_COUNTS)
df2 = xl.parse(xl.sheet_names[0])
s2 = [c for c in df2.columns if str(c).startswith("2025-")]
cnt2 = df2.set_index("Id")[s2]
name2 = df2.set_index("Id")["Gene name"]
cond_of = {"328": "Controle1", "331": "Controle1", "332": "Controle1",
           "335": "Patient", "336": "Patient", "337": "Patient",
           "338": "Controle2", "341": "Controle2", "342": "Controle2"}
pairs2 = sorted({s[:-1] for s in s2})                      # 9 cultures
coll2 = pd.DataFrame({p: cnt2[[p + "a", p + "b"]].sum(axis=1) for p in pairs2})
design = {p: cond_of[p[5:8]] for p in pairs2}


def run_deseq(counts, design, contrasts):
    """Cell 20: filter rowSum >= 10, DESeq2 ~condition, Wald test for each contrast."""
    meta = pd.DataFrame({"condition": [design[s] for s in counts.columns]}, index=counts.columns)
    keep = counts.sum(axis=1) >= 10
    cts = counts.loc[keep].T
    print(f"genes: {cts.shape[1]}  samples: {cts.shape[0]}")
    dds = DeseqDataSet(counts=cts, metadata=meta, design="~condition", refit_cooks=True, quiet=True)
    dds.deseq2()
    print("size factors:", dds.obs["size_factors"].round(3).to_dict())
    res = {}
    for a, b in contrasts:
        st = DeseqStats(dds, contrast=["condition", a, b], quiet=True)
        st.summary()
        r = st.results_df.copy()
        r.insert(0, "gene_name", name2.reindex(r.index).values)
        r.index.name = "Id"
        res[(a, b)] = r
    return res


def report(r, label):
    s = r[r.padj < 0.05]
    print(f"{label}: tested {int(r.padj.notna().sum())}, padj<0.05 {len(s)} "
          f"(up {int((s.log2FoldChange > 0).sum())}, down {int((s.log2FoldChange < 0).sum())}), "
          f"|LFC|>1 {int((s.log2FoldChange.abs() > 1).sum())}")


# ---------------------------------------------------------------- 9 cultures (cell 20)
res9 = run_deseq(coll2, design, [("Patient", "Controle1"), ("Patient", "Controle2")])
for ref in ["Controle1", "Controle2"]:
    r = res9[("Patient", ref)]
    r.to_csv(OUT / f"deseq2_Patient_vs_{ref}.csv")
    report(r, f"Patient vs {ref}")

# ---------------------------------------------------------------- 6 control cultures (cells 6-16, reconstructed)
ctrl = [p for p in pairs2 if design[p] != "Patient"]
res6 = run_deseq(coll2[ctrl], design, [("Controle1", "Controle2")])
r = res6[("Controle1", "Controle2")]
r.to_csv(OUT / "deseq2_Controle1_vs_Controle2.csv")
report(r, "Controle1 vs Controle2")
print("written to", OUT)
