# WARBMchoroidplexus

Code for the transcriptome, western-blot and image-statistics analyses of

> Truchon A., Dufour A., Noël E. *et al.* — *Disruption of the fetal choroid
> plexus-cerebrospinal fluid-neuroepithelial interface converges on RAB18 in
> RAB3GAP1-related Warburg Micro syndrome* (submitted to *Fluids and Barriers of the CNS*).

Patient fibroblasts (3 cultures) are compared with two control lines (3 cultures each).
A gene is "changed" when padj < 0.05 against both control lines in the same direction, and
interpreted only if the control lines do not differ (padj ≥ 0.05 and |log2FC| < 0.5,
"control-stable"; 10,180 genes).

## Quick start

The input data are **not stored in this repository** (see [Data](#data)). Place them in
`data/` at the repository root, then:

```bash
conda env create -f environment.yml
conda activate warbm-figures
bash run_all.sh                     # ~5 min; writes results/analysis/ and results/figures/
```

Optional:
- `conda env create -f environment-r.yml` then
  `Rscript scripts/analysis/A4_go_bp_msigdb_export.R` re-exports the MSigDB GO:BP gene sets
  (msigdbr 26.1.1, MSigDB 2026.1.Hs) to `data/external/go_bp_msigdb.tsv.gz`.
- `BAM_DIR=/path/to/bams bash run_all.sh` also runs `A6_A7` on the 9 BAM files.
- Fig. 1b–c: see [RAB3GAP1 from the BAM files](#rab3gap1-from-the-bam-files-fig-1bc).
- PyMuPDF-based scripts look for Arial; set `ARIAL_TTF` / `ARIAL_BOLD_TTF` if it is not found
  (Liberation Sans / DejaVu Sans are used as fall-backs).

## Pipeline

```
raw counts (Eoulsan/HTSeq) ─ A1 PyDESeq2 ─► deseq2_*.csv ─ A2 ─► DE_all_genes_symbol_level.csv, Table S2/S3
                                              │
                                              ├─ A3 module GSEA ─► development / trafficking / metabolic / secretion results
                                              ├─ A4 GO:BP GSEA  ─► GO_BP_GSEA_control_stable.xlsx (Table S4)
                                              └─ A5 PanelApp ORA ─► Table S5
BAM files ─ rab3gap1_bam/quantif_plot.bash ─► rab3gap1_multisample/ ─ fig1bc_rab3gap1_ase.py ─► Fig. 1b–c
BAM files ─ A6_A7 ─► c.68G>A allele counts, RAB3GAP1 depth/junctions (independent cross-check)
WB TIFFs  ─ B7 ─► BRINP1 densitometry          Analysis-Resume.xlsx ─ B8 ─► imaging statistics re-check
data/ tables ─ scripts/figures/* ─► figure panels
```

Analysis scripts write to `results/analysis/`; figure scripts read the **reference tables in
`data/`** (the files used for the article), so figures are reproduced exactly.

## Reproducibility status

| Step | Script | Check against the article files |
|---|---|---|
| A1 DESeq2 | `scripts/analysis/A1_pydeseq2.py` | ≈ equal: log2FC within 7e-4; padj<0.05 counts 7,993 / 8,053 / 6,004 vs 7,958 / 8,052 / 6,005 (PyDESeq2 numerical noise between platforms; the original sessions' own reruns differ by the same amount) |
| A2 merge, Tables S2–S3 | `A2_merge_flags_tableS2.py` | Table S2 (4,938 genes) and Table S3 identical when built from the reference DESeq2 tables |
| A3 module GSEA | `A3_module_gsea.py` | identical (all NES / FDR, 6 files) |
| A4 GO:BP GSEA | `A4_go_bp_gsea.py` (+ `.R` export) | identical (Table S4, all sheets) |
| A5 PanelApp | `A5_panelapp_ora.py` | identical (Table S5); panels cached at the article versions |
| A6_A7 BAM | `A6_A7_rab3gap1_bam_summary.py` | c.68 A allele 0 % (controls) / 100 % (patient) as in Fig. 1b; coverage matches Fig. 1c traces (r = 0.96–0.98) |
| B7 western blot | `B7_brinp1_western_blot_densitometry.py` | fetal brain ≈ 2-fold |
| B8 imaging stats | `B8_imaging_statistics.py` | all 18 Prism tests reproduced |

| Article figure | Figure script | Status |
|---|---|---|
| Fig. 1 | `fig1_final.py` | ✅ reproduces the session PDF (geometry within 1 pt); b–c, g pasted from `Figure_1_261110.ai` |
| Fig. 1b–c | `scripts/rab3gap1_bam/quantif_plot.bash` → `fig1bc_rab3gap1_ase.py` | ⚠️ scripts in place, **not re-run** (BAM step needs a cluster: ~17 GB RAM per BAM) |
| Fig. 2e | `fig2e_hedgehog_cilium_readout.py` | ✅ 15 genes + status as published |
| Fig. 2d, 3–7, S4b | GraphPad Prism (values in `data/imaging/`) | re-checked by B8 |
| Fig. 8 | `fig8_panels.py` (+ `fig8_layout.py` for the Illustrator-edited version) | ✅ all FDR / gene / log2FC labels (6 cells print "-0.0" vs "0.0") |
| Add. file 6 – Fig. S1 a–c | `figS1_panels_a-c.py` | ✅ PCA 80.2 / 18.6 %, design counts, scatter |
| Add. file 6 – Fig. S1 d–g | `figS1_panels_d-g.py` | ✅ (panel f medians −0.37 / −0.45 / −0.10) |
| Add. file 9 – Fig. S3 | `figS3_cilia_heatmap.py` | ✅ |
| Add. file 10 – Fig. S4c | `figS4c_cdh2.py` | ✅ (a–b are immunofluorescence) |
| Add. file 12 – Fig. S6 | `figS6ab_rab18_interactors.py`, `figS6cd_gef_dependence_sterol.py` | ✅ |
| Add. file 14 – Fig. S8 | `figS8_secretion_modes.py` | ✅ |
| Add. file 15 – Fig. S9 | `figS9a_energy_lipid_heatmap.py`, `figS9_assembly.py` | ✅ (assembly still pastes panel a from the corrected `.ai`) |

Final typography (CTR1/Ctrl1 labels, ✱ symbols, label positions) was edited in Adobe
Illustrator after export; those edits are not scripted.

## Repository layout

```
scripts/
  analysis/      A1–A6_A7, B7, B8: analyses
  figures/       figure scripts; _common.py = paths, normalisation, style, fonts
  rab3gap1_bam/  quantif_plot.bash (+ SLURM wrapper, sample sheet): RAB3GAP1 from the BAMs (Fig. 1b–c)
  upstream/      exploratory cluster analyses not used in the article (kallisto allele-aware, rMATS)
  recovered/     verbatim cells recovered from the original analysis sessions (provenance only)
data/            input data — not versioned (see below)
results/         outputs — not versioned
```

## Data

Not versioned (`data/` and `results/` are git-ignored). Raw FASTQ files and gene counts:
GEO **GSEXXXXXX** (accession to be added); processed tables, western-blot images and imaging
values: to be deposited (e.g. Zenodo). The scripts expect this layout:

| Folder | File | Origin / used by |
|---|---|---|
| `rnaseq/` | `diffanaresultsannotation_deseq2_Experiment1-normalisation_rawCountMatrix.xlsx` | HTSeq-count matrix from the Eoulsan pipeline (18 libraries = 9 cultures × 2 lanes, suffix a/b) — A1, A2, A3, figures |
| `rnaseq/` | `diffanaresultsannotation_deseq2_Experiment1-normalisation_normalisedCountMatrix.xlsx` | Eoulsan/DESeq2 normalised counts — Fig. S9 |
| `rnaseq/` | `deseq2_Patient_vs_Controle1.csv`, `deseq2_Patient_vs_Controle2.csv`, `deseq2_Controle1_vs_Controle2.csv` | **reference** PyDESeq2 results used for the article (A1 reproduces them within numerical noise) |
| `rnaseq/` | `DE_all_genes_symbol_level.csv` | reference symbol-level merge with control-agreement flags (A2) |
| `rnaseq/eoulsan/` | `eoulsan-design.txt`, `eoulsan-workflow.xml`, `README_RNA-Seq.txt`, `qc_summary_18libraries.csv` | sequencing facility pipeline and library QC |
| `derived/` | `development_results.xlsx`, `trafficking_results.xlsx`, `metabolic_modules_results.xlsx`, `metabolic_control_stable_results.xlsx`, `secretion_modes_gsea.csv`, `secretion_modes_genes.csv` | reference outputs of A3 |
| `derived/` | `GO_BP_GSEA_control_stable.xlsx` | reference output of A4 (= Table S4) |
| `derived/` | `Additional_file_2_-_Table_S2__v2_.xlsx` | curated modules + GSEA results (= Table S3) |
| `derived/` | `Table_S2_curated_modules_revised-nov-4th.xlsx` | earlier module-definition workbook copied by A2 into Table S3 |
| `derived/` | `primary_cilia_results.xlsx` | cilium module results (traceability; Fig. S3 recomputes them) |
| `derived/` | `rab3gap1_bam_summary.xlsx`, `rab3gap1_depth_per_base.csv.gz` | output of A6_A7 (c.68 allele counts, exons, junctions, per-base depth over RAB3GAP1) |
| `derived/rab3gap1_multisample/` | *(to be generated on a cluster)* | output tables of `quantif_plot.bash`, read by `fig1bc_rab3gap1_ase.py` |
| `external/` | `Kiss2023_JBC_mmc3.xlsx` | Supplementary table mmc3 of Kiss RS *et al.*, J Biol Chem 2023 (RAB18 BioID) — Fig. S6 |
| `external/` | `go_bp_msigdb.tsv.gz` | MSigDB 2026.1.Hs C5 GO:BP (7,538 sets), msigdbr 26.1.1 — A4 |
| `external/panelapp/` | `panel_<id>_v<version>.tsv` | Genomics England PanelApp panels at the Table S5 versions — A5 (downloaded if absent) |
| `western_blot/` | `BRINP1-WB-foetus.pptx`, `20251208-fibros-brinp1-2_2_Chemiluminescence_.tif`, `20251205-fibros-actine-0.2sec_1_Chemiluminescence_.tif` | raw chemiluminescence images — B7 |
| `imaging/` | `Analysis-Resume_Truchon-Dufour-Noel-et-al.xlsx` | per-image / ROI / cell values and GraphPad Prism statistics — B8 |
| `figure_panels/` | `Figure_1_261110.ai` | team figure; Fig. 1 panels c and g are pasted from it |
| `figure_panels/` | `Figure8_v2.ai` | Illustrator-edited Fig. 8, re-typeset by `fig8_layout.py` |
| `figure_panels/` | `Additional_file_15_-_Supplementary_Figure_9_261116-corrected.ai` | Fig. S9a pasted by `figS9_assembly.py` |
| `figure_panels/` | `SuppFig1_composite.png` | fallback copy of Fig. S1 a–c (regenerated by `figS1_panels_a-c.py`) |

The Eoulsan "rawPooledCountMatrix" used by A2 is not needed: it is exactly the lane sum of the
raw count matrix and is rebuilt by the script.

## RAB3GAP1 from the BAM files (Fig. 1b–c)

`scripts/rab3gap1_bam/quantif_plot.bash` processes the 9 BAMs: samtools mpileup at c.68G>A
(chr2:135,052,479), bedtools coverage per exon, samtools depth over RAB3GAP1, exon 11→18
junction reads and RPKM, written to `rab3gap1_multisample/`. `quantif_plot_execute.bash` is the
SLURM wrapper used on the cluster (cluster-specific paths).

```bash
sed "s#BAM_DIR#/path/to/bams#" scripts/rab3gap1_bam/samplesheet_template.tsv > samplesheet.tsv
bash scripts/rab3gap1_bam/quantif_plot.bash samplesheet.tsv Homo_sapiens.GRCh38.dna.toplevel.fa sgdb_only_chr_Homo_sapiens_ens105.gtf
RAB3GAP1_DIR=rab3gap1_multisample bash run_all.sh     # or: python scripts/figures/fig1bc_rab3gap1_ase.py rab3gap1_multisample
```

- Sample sheet: SAMPLE, CONDITION, BAM path, no header; conditions must be `control_line1`,
  `control_line2`, `patient_line` (colour keys of the figure script).
- Requirements: samtools ≥ 1.15, bcftools, bedtools, python3 (pandas, matplotlib, scipy,
  seaborn) and **GNU awk** (the junction count uses gawk's 3-argument `match()`; mawk silently
  returns 0).
- References: Ensembl 105 GRCh38 genome (chromosome named `2`, as in the BAMs) and Ensembl 105
  GTF with `chr` prefix (only the RAB3GAP1 lines are used).
- Memory: `bedtools coverage -b <BAM>` without `-sorted` loads the whole BAM (~17 GB RAM per
  sample): run it on a cluster node.
- Copy the small output tables to `data/derived/rab3gap1_multisample/` (per-base depth may be
  gzipped) so that `run_all.sh` redraws the figure without the BAMs.

Known issues in these scripts: exons are taken from *all* RAB3GAP1 Ensembl transcripts, so the
"exons 12–17" region spans chr2:135,126,583–135,162,651 instead of the exons 12–17 of
ENST00000264158 / NM_012233.3 (135,129,995–135,135,932); in `fig1bc_rab3gap1_ase.py`,
`SNP_POS = 135,171,453` is not c.68 (chr2:135,052,479; the allele counts use the correct position).

## Exploratory cluster analyses (`scripts/upstream/`, not used in the article)

Not described in the Methods and feeding no figure; kept for traceability (cluster paths).

- `kallisto_allele_specific/`: `duplicate_transcripts_ensg_00000115839.py` duplicates each
  RAB3GAP1 transcript into a paternal (`_PA`) and a maternal (`_MA`, exons 12–17 removed) copy;
  `apply_coding_mutation_v2.py` writes c.68G>A into the `_PA` copies (Biopython);
  `gff_transcript.bash` builds the transcriptome (gffread) and the kallisto index;
  `kallisto_quantif.bash` quantifies the 18 libraries (kallisto 0.50.1, single-end, -l 90 -s 20,
  100 bootstraps). In `gff_transcript.bash` every `kallisto quant` writes to the same folder;
  `kallisto_quantif.bash` has the correct output names.
- `rmats/mats_splicing.bash`: rMATS-turbo 4.2.0 differential splicing (Ctrl1 vs patient,
  Ctrl1 vs Ctrl2, Ctrl2 vs patient).

## Provenance of the code

- `scripts/recovered/`: cells recovered on 2026-11-23 from the execution log of the original
  interactive analysis sessions (290d9b4d, 07c51fcf, 8039902e), exactly as they were run, by an
  automatic backward slice that keeps only the cells needed by the target outputs. They call
  `host.artifact_path('<version_id>')` (only valid in the original environment; each file header
  lists the matching file names) and contain exploratory cells. Each script in
  `scripts/analysis/` and most of `scripts/figures/` is a cleaned, runnable version of one of
  them (item IDs A1–A6_A7, B1–B8; source cells are listed in each docstring).
- Exported session bundles (`script-<id>.zip`) gave the first versions of `fig8_layout.py`
  (36c498a2), `figS1_panels_d-g.py` (57a21317), `figS3_cilia_heatmap.py` (c214a7e8),
  `figS6ab_rab18_interactors.py` (ca0267d7), `figS6cd_gef_dependence_sterol.py` (ddc32711),
  `figS8_secretion_modes.py` (470be226) and `figS9_assembly.py` (1f352c0f), and the input files.
- `scripts/rab3gap1_bam/`, `scripts/upstream/` and `fig1bc_rab3gap1_ase.py` (from
  `rab3gap1_figure.py`) are the team's cluster scripts.
- Original conda environments: `rnaseq` (PyDESeq2 0.5.4, GSEA), `python` (figures, BAM,
  densitometry), `go_enrich` (R, msigdbr 26.1.1).

## Citation / licence

To be completed (licence not yet chosen).
