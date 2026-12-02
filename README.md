# WARBMchoroidplexus

Analysis code accompanying the article

> **Disruption of the fetal choroid plexus-cerebrospinal fluid-neuroepithelial interface
> converges on RAB18 in RAB3GAP1-related Warburg Micro syndrome**
> Truchon A.\*, Dufour A.\*, Noël E.\*, Guimiot F., Morel C., Jacquier S., Bergametti F.,
> Drunat S., Vial Y., Dournaud P., Capri Y., Kiss R.S., Handley M.T., Passemard S., Gressens P.,
> Van Steenwinckel J., de Roux N., Orts-Del'Immagine A.
> *Fluids and Barriers of the CNS* (submitted). \* equal contribution.
> Université Paris Cité, Inserm UMR 1141 NeuroDiderot, Paris, France.

## About the study

Warburg Micro syndrome (WARBM) is a rare neurodevelopmental disorder most often caused by
biallelic variants in *RAB3GAP1*, a regulator of RAB-dependent membrane trafficking and of
RAB18. We studied the frontal telencephalon and lateral-ventricle choroid plexus of a
gestational-week-23 fetus carrying compound heterozygous *RAB3GAP1* variants (NM_012233.3:
paternal c.68G>A, p.(Trp23\*); maternal deletion of exons 12–17), and performed RNA sequencing of
skin fibroblasts from the proband and two age-matched control lines (three cultures each).

This repository contains the code used for:

- the **fibroblast transcriptome**: differential expression, control-agreement filtering,
  gene-set enrichment, neurodevelopmental gene panels, comparison with the RAB18 proximity
  interactome, allele-specific expression of *RAB3GAP1*;
- the **BRINP1 western-blot densitometry**;
- a **re-check of the statistics** of the imaging quantifications (the quantifications
  themselves were done in Fiji and Imaris and analysed in GraphPad Prism 10.3.1);
- the plots of the corresponding figure panels.

### Transcriptome design in brief

The two control lines differ from each other at 6,005 of 21,230 tested genes, so the patient
line is compared with each control line separately (PyDESeq2, Wald test, Benjamini–Hochberg).
A gene is **changed** when padj < 0.05 against both control lines in the same direction, and is
interpreted only if the two control lines do not differ (padj ≥ 0.05 and |log2FC| < 0.5;
**control-stable** genes, n = 10,180). Gene sets are tested by preranked GSEA on the
control-stable genes, ranked by the mean Wald statistic of the two patient comparisons.

## Where each figure and table comes from

| Article item | Script(s) |
|---|---|
| Fig. 2b–c, 3b–f, 4b–f, 5b, 5d, 6d, 7b–c and Additional file 9 – Fig. S4b (imaging quantifications) | GraphPad Prism; statistics re-checked by `scripts/analysis/B8_imaging_statistics.py` |
| Fig. 8a, d–f (RAB3GAP1 complex expression, GO and development GSEA, control-stable genes) | `scripts/figures/fig8a-f_final.py` |
| Fig. 8b–c (allele-specific expression at c.68G>A, RNA-seq coverage of *RAB3GAP1*) | `scripts/rab3gap1_bam/quantif_plot.bash` → `scripts/figures/fig8bc_rab3gap1_ase.py` |
| Fig. 8g–h (Hedgehog readout genes, *CDH2*) and assembly of Fig. 8 | `scripts/figures/fig8gh_hedgehog_cdh2.py` |
| Fig. 9 (trafficking, autophagy and lipid modules) | `scripts/figures/fig9_panels.py` (`fig9_layout.py`: final page layout) |
| Fig. 10 (lipid-metabolism genes; SREBP targets) | `scripts/figures/figS9a_energy_lipid_heatmap.py` (a, lipid genes of the 53-gene heatmap), `figS9_assembly.py` (b) |
| Additional file 2 – Fig. S1 (BRINP1 western blots) | `scripts/analysis/B7_brinp1_western_blot_densitometry.py` |
| Additional file 3 – Table S2 (genes changed against both control lines) | `scripts/analysis/A1_pydeseq2.py`, `A2_merge_flags_tableS2.py` |
| Additional file 4 – Table S3 (curated gene modules, module GSEA) | `scripts/analysis/A3_module_gsea.py`, `A2_merge_flags_tableS2.py` |
| Additional file 5 – Table S4 (GO biological process GSEA) | `scripts/analysis/A4_go_bp_msigdb_export.R`, `A4_go_bp_gsea.py` |
| Additional file 6 – Table S5 (Genomics England PanelApp panels) | `scripts/analysis/A5_panelapp_ora.py` |
| Additional file 10 – Fig. S5 (PCA, comparison design, control-agreement criterion) | `scripts/figures/figS5_panels_a-c.py`, `figS5_panels_d-g.py` |
| Additional file 11 – Fig. S6 (primary-cilium genes) | `scripts/figures/figS6_cilia_heatmap.py` |
| Additional file 12 – Fig. S7 (secretion pathways) | `scripts/figures/figS7_secretion_modes.py` |
| Additional file 13 – Fig. S8 (RAB18 interactors, sterol-synthesis genes) | `scripts/figures/figS8ab_rab18_interactors.py`, `figS8cd_gef_dependence_sterol.py` |
| Additional file 14 – Fig. S9 (energy-metabolism genes) | `scripts/figures/figS9a_energy_lipid_heatmap.py` (energy genes of the 53-gene heatmap) |

Figure scripts produce the data panels; final typography and assembly were done in Adobe
Illustrator, except Fig. 8, assembled by `fig8gh_hedgehog_cdh2.py` (editable SVG and PDF with
live text). The figures and additional files follow the numbering of the manuscript version of
28 November 2026; each script's header gives the number it had in earlier drafts. The 53-gene
energy/lipid heatmap drawn by `figS9a_energy_lipid_heatmap.py` was split into Fig. 10a and
Fig. S9 outside this repository.

## Data

Raw sequencing data (FASTQ) and gene counts are available from GEO under accession
**[GSEXXXXXX — to be added]**. The processed tables, raw western-blot images and imaging values
used by the scripts are available at **[data DOI — to be added]**. Download them into a `data/`
folder at the repository root with the following layout:

```
data/
  rnaseq/          raw and normalised count matrices (Eoulsan / HTSeq-count, Ensembl 105),
                   PyDESeq2 results of the three comparisons, symbol-level merged table,
                   eoulsan/ (pipeline design, workflow and library QC)
  derived/         gene-set enrichment results (modules, GO), Table S3 module definitions,
                   RAB3GAP1 allele / coverage summary
  external/        Kiss et al. 2023 J Biol Chem RAB18 BioID table (mmc3),
                   MSigDB 2026.1.Hs GO:BP gene sets (go_bp_msigdb.tsv.gz),
                   panelapp/ (PanelApp panels at the versions given in Table S5)
  western_blot/    chemiluminescence images (BRINP1, actin)
  imaging/         imaging quantification values and Prism statistics
  figure_panels/   panels assembled with the plots (Fig. 8, Fig. 9, Fig. S5, Fig. 10 / S9)
```

Figure scripts read the reference result tables in `data/` (those used for the article);
analysis scripts recompute them into `results/analysis/`.

## Installation

```bash
conda env create -f environment.yml          # Python 3.11, pandas, scipy, matplotlib, PyMuPDF, svglib, PyDESeq2 0.5.4
conda activate warbm-figures
```

Optional, only to re-export the MSigDB gene sets: `conda env create -f environment-r.yml`
(R 4.4, msigdbr 26.1.1).

## Usage

```bash
bash run_all.sh        # ~5 min; analyses -> results/analysis/, figures -> results/figures/
```

Each script can also be run on its own, e.g. `python scripts/figures/figS6_cilia_heatmap.py`.
Text in some figures is set in Arial; if it is not installed, set `ARIAL_TTF`,
`ARIAL_BOLD_TTF` (and, for Fig. 8, `ARIAL_ITALIC_TTF`, `ARIAL_BOLD_ITALIC_TTF`) to the font
files (Liberation Sans / DejaVu Sans are used otherwise).

### Allele-specific expression and coverage of RAB3GAP1 (Fig. 8b–c)

This step works on the aligned reads (BAM files, from the GEO FASTQ files aligned with STAR to
GRCh38 / Ensembl 105) and is best run on a computing cluster (`bedtools coverage` needs
~17 GB RAM per sample).

```bash
sed "s#BAM_DIR#/path/to/bams#" scripts/rab3gap1_bam/samplesheet_template.tsv > samplesheet.tsv
bash scripts/rab3gap1_bam/quantif_plot.bash samplesheet.tsv Homo_sapiens.GRCh38.dna.toplevel.fa annotation_ens105_chr-prefixed.gtf
python scripts/figures/fig8bc_rab3gap1_ase.py rab3gap1_multisample
```

Requirements: samtools ≥ 1.15, bcftools, bedtools, GNU awk (`gawk`) and the Python packages
above. The GTF chromosome names must carry the `chr` prefix; the genome FASTA uses Ensembl
names (`2`), as the BAM files. `scripts/rab3gap1_bam/quantif_plot_execute.bash` is the SLURM submission script we
used. `scripts/analysis/A6_A7_rab3gap1_bam_summary.py` gives an independent summary of the same
reads (c.68 allele counts, exon junctions, per-base depth).

## Reproducibility

Running the analysis scripts on the deposited data reproduces the article results:

- module GSEA (Table S3), GO GSEA (Table S4) and PanelApp analysis (Table S5): identical values;
- Tables S2 and S3: identical when built from the deposited PyDESeq2 results;
- PyDESeq2 itself is not bit-reproducible across platforms: re-running it gives log2 fold
  changes within 7 × 10⁻⁴ of the published values, with a few genes changing side of the
  padj = 0.05 threshold. Downstream steps therefore use the deposited PyDESeq2 tables.

## Repository content

```
scripts/
  analysis/      transcriptome analyses (A1–A6_A7), western blot (B7), imaging statistics (B8)
  figures/       figure panels; _common.py = paths, normalisation, plotting style
  rab3gap1_bam/  RAB3GAP1 allele-specific expression and coverage from the BAM files
  upstream/      exploratory analyses not reported in the article (allele-aware kallisto
                 quantification, rMATS splicing), kept for transparency
  recovered/     original analysis cells from which the scripts above were derived (for
                 traceability; they are not meant to be run)
run_all.sh       runs all analyses and figures
environment.yml  Python environment; environment-r.yml: optional R environment
```

## Citation

If you use this code, please cite the article above (full reference and DOI will be added on
publication).

## Licence

GNU GPL v3 License

## Contact

Please open an issue on this repository, or contact the corresponding author of the article.
