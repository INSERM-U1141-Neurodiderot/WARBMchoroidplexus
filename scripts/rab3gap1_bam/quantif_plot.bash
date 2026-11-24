#!/usr/bin/env bash
# =============================================================================
# RAB3GAP1 - ASE multi-échantillons avec comparaison inter-conditions
# Gene : RAB3GAP1 (ENSG00000115839) — chr2:135,052,283-135,176,667
#
# Mutation paternelle : g.G5215A / c.68G>A  (non-sens → NMD potentiel)
# Mutation maternelle : c.ex12-17del         (délétion exons 12 à 17)
#
# Usage :
#   ./rab3gap1_ase_multisample.sh  samplesheet.tsv  genome.fa  annotation.gtf
#
# Format samplesheet.tsv (séparateur tabulation, pas d'en-tête) :
#   SAMPLE_ID   CONDITION   /chemin/vers/fichier.bam
#
# Exemple :
#   patient1_T0   untreated   /data/patient1_T0.bam
#   patient1_T1   treated     /data/patient1_T1.bam
#   patient2_T0   untreated   /data/patient2_T0.bam
#   ctrl1         control     /data/ctrl1.bam
#
# Prérequis : samtools >= 1.15, bcftools, bedtools, python3
#             python packages : matplotlib, pandas, scipy, seaborn
# =============================================================================

set -uo pipefail
# Note: on n'utilise PAS set -e pour éviter les sorties silencieuses
# sur les grep/samtools qui retournent 1 légitimement (0 résultat trouvé)

# ─── 1. ARGUMENTS ─────────────────────────────────────────────────────────────

SAMPLESHEET="${1:?Usage: $0 <samplesheet.tsv> <genome.fa> <annotation.gtf>}"
REF="${2:?Fournir le génome de référence (FASTA)}"
GTF="${3:?Fournir le fichier GTF}"

OUTDIR="rab3gap1_multisample"
GENE_ID="ENSG00000115839"
CHR="chr2"
GENE_START=135052283
GENE_END=135176667

# SNP paternel (brin minus — voir commentaire script précédent)
SNP_PAT_POS=135052479
SNP_PAT_REF="G"
SNP_PAT_ALT="A"

# ─── 2. INITIALISATION ────────────────────────────────────────────────────────

mkdir -p "${OUTDIR}"/{logs,per_sample,merged,plots}
LOG="${OUTDIR}/logs/pipeline.log"
exec > >(tee -a "$LOG") 2>&1

echo "══════════════════════════════════════════════════════════"
echo "  RAB3GAP1 ASE — pipeline multi-échantillons — $(date)"
echo "══════════════════════════════════════════════════════════"

# ─── 3. VÉRIFICATIONS ─────────────────────────────────────────────────────────

for tool in samtools bcftools bedtools python3 awk; do
    command -v "$tool" &>/dev/null \
        || { echo "ERREUR : '$tool' introuvable."; exit 1; }
done

[[ -f "$SAMPLESHEET" ]] || { echo "ERREUR : Samplesheet introuvable."; exit 1; }
[[ -f "$REF" ]]         || { echo "ERREUR : Référence introuvable."; exit 1; }
[[ -f "$GTF" ]]         || { echo "ERREUR : GTF introuvable."; exit 1; }

# Lire et valider le samplesheet
N_SAMPLES=$(grep -c $'^\S' "$SAMPLESHEET" || true)
echo ""
echo "  Samplesheet : $SAMPLESHEET ($N_SAMPLES échantillons)"
echo "  Colonnes attendues : SAMPLE_ID <TAB> CONDITION <TAB> BAM_PATH"
echo ""

# Afficher le samplesheet
printf "  %-20s %-15s %s\n" "SAMPLE" "CONDITION" "BAM"
while IFS=$'\t' read -r SAMPLE COND BAM_PATH; do
    [[ -z "$SAMPLE" || "$SAMPLE" =~ ^# ]] && continue
    [[ -f "$BAM_PATH" ]] \
        && STATUS="✓" \
        || STATUS="✗ MANQUANT"
    printf "  %-20s %-15s %s  %s\n" "$SAMPLE" "$COND" "$BAM_PATH" "$STATUS"
done < "$SAMPLESHEET"
echo ""

# ─── 4. EXTRACTION DES EXONS 12-17 DEPUIS LE GTF (une seule fois) ─────────────

echo "[1/6] Extraction des coordonnées des exons depuis le GTF..."

EXONS_BED="${OUTDIR}/RAB3GAP1_exons_all.bed"
EXONS_12_17_BED="${OUTDIR}/RAB3GAP1_exons_12_17.bed"

grep -w "$GENE_ID" "$GTF" \
    | awk '$3 == "exon"' \
    | awk '{
        for(i=1;i<=NF;i++){
            if($i=="exon_number"){exnum=$(i+1); gsub(/[";]/,"",exnum)}
        }
        print $1"\t"$4-1"\t"$5"\texon_"exnum"\t0\t"$7
    }' \
    | sort -k1,1 -k2,2n \
    > "$EXONS_BED"

awk '$4 ~ /^exon_(1[2-7])$/' "$EXONS_BED" > "$EXONS_12_17_BED"

if [[ ! -s "$EXONS_12_17_BED" ]]; then
    sort -k2,2nr "$EXONS_BED" | awk 'NR>=12 && NR<=17' > "$EXONS_12_17_BED"
fi

DEL_START=$(awk 'NR==1{print $2}' "$EXONS_12_17_BED")
DEL_END=$(awk 'END{print $3}' "$EXONS_12_17_BED")
echo "  ✓ Exons 12-17 : ${CHR}:${DEL_START}-${DEL_END}"

# ─── 5. BOUCLE PAR ÉCHANTILLON ────────────────────────────────────────────────

echo ""
echo "[2/6] Traitement par échantillon..."

# En-têtes des fichiers de résultats agrégés
ALLELE_TABLE="${OUTDIR}/merged/allele_counts_all_samples.tsv"
COVERAGE_TABLE="${OUTDIR}/merged/coverage_per_exon_all_samples.tsv"
DELETION_TABLE="${OUTDIR}/merged/deletion_coverage_all_samples.tsv"

echo -e "sample\tcondition\tposition\tref\talt\ttotal_reads\tcount_ref\tcount_alt\tratio_alt_pct" \
    > "$ALLELE_TABLE"
echo -e "sample\tcondition\texon\tmean_depth" \
    > "$COVERAGE_TABLE"
echo -e "sample\tcondition\tmean_depth_gene\tmean_depth_del\tratio_del" \
    > "$DELETION_TABLE"

echo -e "sample\tcondition\tjunction_reads_ex11_ex18\treads_on_gene\ttotal_mapped\trpkm" \
    > "${OUTDIR}/merged/junction_and_rpkm_all_samples.tsv"

while IFS=$'\t' read -r SAMPLE COND BAM_PATH; do
    # Ignorer lignes vides et commentaires
    [[ -z "$SAMPLE" || "$SAMPLE" =~ ^# ]] && continue
    # Trim espaces/CR éventuels (fichiers Windows)
    SAMPLE="${SAMPLE//[$'\r\n ']}"
    COND="${COND//[$'\r\n ']}"
    BAM_PATH="${BAM_PATH//[$'\r\n ']}"

    [[ ! -f "$BAM_PATH" ]] && { echo "  ⚠ $SAMPLE : BAM absent ($BAM_PATH), ignoré."; continue; }

    echo ""
    echo "  ── Échantillon : $SAMPLE  [${COND}] ──────────────────"
    SDIR="${OUTDIR}/per_sample/${SAMPLE}"
    mkdir -p "$SDIR"

    # ── Indexation si nécessaire ─────────────────────────────────────────────
    if [[ ! -f "${BAM_PATH}.bai" ]] && [[ ! -f "${BAM_PATH%.bam}.bai" ]]; then
        echo "    → Indexation du BAM..."
        samtools index -@ 4 "$BAM_PATH" \
            && echo "    ✓ Indexation OK" \
            || { echo "    ✗ Échec indexation, échantillon ignoré."; continue; }
    fi
    echo "    ✓ Index BAM présent"

    # ── Détection du préfixe chromosomique dans le BAM ───────────────────────
    # Stratégie : extraire les noms de séquences du header, chercher chr2 ou 2
    HEADER_CHROMS=$(samtools view -H "$BAM_PATH" 2>/dev/null \
        | awk '/^@SQ/{for(i=1;i<=NF;i++) if($i~/^SN:/) print substr($i,4)}')

    SCHR=""
    if echo "$HEADER_CHROMS" | grep -qx "chr2"; then
        SCHR="chr2"
    elif echo "$HEADER_CHROMS" | grep -qx "2"; then
        SCHR="2"
    else
        echo "    ✗ Chromosome 2 introuvable dans le header BAM. Contenu du header :"
        echo "$HEADER_CHROMS" | head -5
        echo "    Échantillon ignoré."
        continue
    fi
    echo "    ✓ Préfixe chromosomique détecté : '${SCHR}'"

    # ── Adapter le BED au préfixe chromosomique du BAM ───────────────────────
    # (le BED généré depuis le GTF peut avoir un préfixe différent)
    EXONS_BED_LOCAL="${SDIR}/exons_all.bed"
    EXONS_12_17_LOCAL="${SDIR}/exons_12_17.bed"

    BED_CHR=$(awk 'NR==1{print $1; exit}' "$EXONS_BED")
    if [[ "$BED_CHR" != "$SCHR" ]]; then
        echo "    → Adaptation du BED ($BED_CHR → $SCHR)..."
        # Remplacer le préfixe chr dans le BED, ou l'ajouter
        if [[ "$SCHR" == "chr2" && "$BED_CHR" == "2" ]]; then
            sed 's/^2\t/chr2\t/' "$EXONS_BED"     > "$EXONS_BED_LOCAL"
            sed 's/^2\t/chr2\t/' "$EXONS_12_17_BED" > "$EXONS_12_17_LOCAL"
        elif [[ "$SCHR" == "2" && "$BED_CHR" == "chr2" ]]; then
            sed 's/^chr2\t/2\t/' "$EXONS_BED"     > "$EXONS_BED_LOCAL"
            sed 's/^chr2\t/2\t/' "$EXONS_12_17_BED" > "$EXONS_12_17_LOCAL"
        else
            cp "$EXONS_BED"      "$EXONS_BED_LOCAL"
            cp "$EXONS_12_17_BED" "$EXONS_12_17_LOCAL"
        fi
    else
        cp "$EXONS_BED"      "$EXONS_BED_LOCAL"
        cp "$EXONS_12_17_BED" "$EXONS_12_17_LOCAL"
    fi

    SNP_REGION="${SCHR}:${SNP_PAT_POS}-${SNP_PAT_POS}"
    GENE_REGION="${SCHR}:${GENE_START}-${GENE_END}"
    DEL_REGION="${SCHR}:${DEL_START}-${DEL_END}"

    # ── 5a. Comptage allèle-spécifique au SNP paternel ──────────────────────
    echo "    → Comptage allèle-spécifique (${SNP_REGION})..."

    MPILEUP_OUT=$(samtools mpileup \
        -f "$REF" \
        -r "$SNP_REGION" \
        --min-BQ 20 \
        --min-MQ 20 \
        --max-depth 10000 \
        "$BAM_PATH" 2>/dev/null || true)

    if [[ -z "$MPILEUP_OUT" ]]; then
        # Position non couverte ou hors région → écrire NA
        echo -e "${SAMPLE}\t${COND}\t${SNP_PAT_POS}\t${SNP_PAT_REF}\t${SNP_PAT_ALT}\t0\t0\t0\tNA" \
            >> "$ALLELE_TABLE"
        echo "    ⚠ Aucune lecture au SNP paternel (couverture nulle à cette position)"
    else
        echo "$MPILEUP_OUT" \
            | awk -v smp="$SAMPLE" -v cond="$COND" \
                  -v ref="$SNP_PAT_REF" -v alt="$SNP_PAT_ALT" \
                  -v pos="$SNP_PAT_POS" '
            {
                seq=toupper($5); n_ref=0; n_alt=0
                for(i=1;i<=length(seq);i++){
                    c=substr(seq,i,1)
                    if(c=="."||c==",") n_ref++
                    else if(c==alt)    n_alt++
                }
                total=$4
                ratio=(total>0)?sprintf("%.2f",n_alt/total*100):"NA"
                print smp"\t"cond"\t"pos"\t"ref"\t"alt"\t"total"\t"n_ref"\t"n_alt"\t"ratio
            }' >> "$ALLELE_TABLE"
        echo "    ✓ Comptage allèle-spécifique OK"
    fi

    # ── 5b. Couverture moyenne par exon ─────────────────────────────────────
    echo "    → Couverture par exon (bedtools)..."
    EXON_DEPTH_S="${SDIR}/depth_per_exon.txt"

    # Pas de -sorted : évite les erreurs de tri chr/no-chr
    bedtools coverage \
        -a "$EXONS_BED_LOCAL" \
        -b "$BAM_PATH" \
        -mean 2>/dev/null \
        | awk -v smp="$SAMPLE" -v cond="$COND" \
              '{printf "%s\t%s\t%s\t%.2f\n", smp, cond, $4, $7}' \
        > "$EXON_DEPTH_S" || true

    if [[ -s "$EXON_DEPTH_S" ]]; then
        cat "$EXON_DEPTH_S" >> "$COVERAGE_TABLE"
        echo "    ✓ Couverture par exon calculée"
    else
        echo "    ⚠ Couverture par exon vide (vérifier concordance chr/no-chr entre BED et BAM)"
    fi

    # ── 5c. Couverture globale vs exons 12-17 (délétion maternelle) ──────────
    echo "    → Couverture gène entier et exons 12-17..."

    MEAN_GENE=$(samtools depth -a -q 20 \
        -r "$GENE_REGION" \
        "$BAM_PATH" 2>/dev/null \
        | awk '{s+=$3;n++} END{if(n>0) printf "%.2f",s/n; else print "0"}' \
        || echo "0")

    MEAN_DEL=$(samtools depth -a -q 20 \
        -r "$DEL_REGION" \
        "$BAM_PATH" 2>/dev/null \
        | awk '{s+=$3;n++} END{if(n>0) printf "%.2f",s/n; else print "0"}' \
        || echo "0")

    RATIO_DEL=$(awk -v d="$MEAN_DEL" -v g="$MEAN_GENE" \
        'BEGIN{printf "%.3f",(g>0)?d/g:0}')

    echo -e "${SAMPLE}\t${COND}\t${MEAN_GENE}\t${MEAN_DEL}\t${RATIO_DEL}" \
        >> "$DELETION_TABLE"
    echo "    ✓ Gène : ${MEAN_GENE}x  |  Exons 12-17 : ${MEAN_DEL}x  |  Ratio : ${RATIO_DEL}"

    # ── 5d. Profil per-base dans le gène (pour plot empilé) ──────────────────
    echo "    → Profil de couverture per-base..."
    samtools depth \
        -a -q 20 \
        -r "$GENE_REGION" \
        "$BAM_PATH" 2>/dev/null \
        | awk -v smp="$SAMPLE" -v cond="$COND" \
              '{print smp"\t"cond"\t"$2"\t"$3}' \
        > "${SDIR}/depth_perbase.txt" || true

    NLINES=$(wc -l < "${SDIR}/depth_perbase.txt" 2>/dev/null || echo 0)
    echo "    ✓ Profil per-base : ${NLINES} positions"

    # ── 5e. Comptage des reads de jonction exon11→exon18 (ARN maternel résiduel)
    # Un read qui saute la délétion aura un opérateur N dans son CIGAR qui
    # commence avant DEL_START et finit après DEL_END.
    echo "    → Détection des reads de jonction sautant ex12-17..."
    JUNCTION_COUNT=$(samtools view \
        -F 2308 -q 20 \
        "$BAM_PATH" "${SCHR}:${DEL_START}-${DEL_END}" 2>/dev/null \
        | awk -v ds="$DEL_START" -v de="$DEL_END" '
        {
            pos=int($4); cigar=$6; offset=pos; found=0
            while (match(cigar, /([0-9]+)([MNIDSHPXm=])/, a)) {
                len=int(a[1]); type=a[2]
                if (type=="N") {
                    ns=offset; ne=offset+len
                    if (ns<=ds && ne>=de) { found=1; break }
                }
                if (type~/[MDNX=]/) offset+=len
                cigar=substr(cigar, RSTART+RLENGTH)
            }
            if (found) count++
        }
        END { print (count+0) }' 2>/dev/null || echo "0")

    # Total des reads sur le gène (pour normaliser)
    READS_ON_GENE=$(samtools view -c -F 2308 -q 20 \
        "$BAM_PATH" "$GENE_REGION" 2>/dev/null || echo "0")

    # Reads totaux mappés (idxstats est rapide car lit l'index)
    TOTAL_MAPPED=$(samtools idxstats "$BAM_PATH" 2>/dev/null \
        | awk '{s+=$3} END{print s}')

    # RPKM = reads_gene / (gene_kb * total_mapped_M)
    GENE_KB=$(echo "$GENE_START $GENE_END" | awk '{printf "%.3f", ($2-$1)/1000}')
    RPKM=$(awk -v r="$READS_ON_GENE" -v l="$GENE_KB" -v t="$TOTAL_MAPPED" \
        'BEGIN{ printf "%.4f", (t>0 && l>0) ? r/(l*(t/1e6)) : 0 }')

    echo "    ✓ Reads jonction ex11→ex18 : ${JUNCTION_COUNT}  |  RPKM gène : ${RPKM}"
    echo -e "${SAMPLE}\t${COND}\t${JUNCTION_COUNT}\t${READS_ON_GENE}\t${TOTAL_MAPPED}\t${RPKM}" \
        >> "${OUTDIR}/merged/junction_and_rpkm_all_samples.tsv"

    echo "  ── $SAMPLE terminé ✓ ────────────────────────────"

done < "$SAMPLESHEET"

echo ""
echo "  ✓ Traitement de tous les échantillons terminé."

# ─── 6. NORMALISATION TPM-like DE LA COUVERTURE ───────────────────────────────
# (diviser par la profondeur médiane de chaque échantillon)
echo ""
echo "[3/6] Normalisation de la couverture inter-échantillons..."

NORM_SCRIPT="${OUTDIR}/merged/normalize_coverage.py"
cat > "$NORM_SCRIPT" << 'EOF'
import pandas as pd, os

cov = pd.read_csv("rab3gap1_multisample/merged/coverage_per_exon_all_samples.tsv", sep="\t")
# Normaliser par médiane du sample (pour comparaison inter-échantillons)
medians = cov.groupby("sample")["mean_depth"].transform("median")
cov["norm_depth"] = cov["mean_depth"] / medians.clip(lower=1)
cov.to_csv("rab3gap1_multisample/merged/coverage_per_exon_normalized.tsv", sep="\t", index=False)
print("  Normalisation OK")
EOF
python3 "$NORM_SCRIPT"

# ─── 7. TESTS STATISTIQUES INTER-CONDITIONS ───────────────────────────────────

echo ""
echo "[4/6] Tests statistiques inter-conditions..."

python3 << 'PYEOF'
import sys, warnings
warnings.filterwarnings("ignore")
try:
    import pandas as pd
    import numpy as np
    from scipy import stats
    from itertools import combinations
except ImportError as e:
    print(f"  Package manquant : {e}. Installer avec : pip install pandas scipy")
    sys.exit(0)

OUTDIR = "rab3gap1_multisample"

# ── Test sur le ratio allèle paternel ────────────────────────────────────────
allele = pd.read_csv(f"{OUTDIR}/merged/allele_counts_all_samples.tsv", sep="\t")
allele["ratio_alt_pct"] = pd.to_numeric(allele["ratio_alt_pct"], errors="coerce")
allele = allele.dropna(subset=["ratio_alt_pct"])

conditions = allele["condition"].unique()
print("\n  ── Ratio ALT (allèle paternel muté) par condition ──")
summary = allele.groupby("condition")["ratio_alt_pct"].agg(
    n="count", mean="mean", median="median", std="std"
)
print(summary.to_string())

results = []
for c1, c2 in combinations(conditions, 2):
    g1 = allele.loc[allele["condition"]==c1, "ratio_alt_pct"].values
    g2 = allele.loc[allele["condition"]==c2, "ratio_alt_pct"].values
    if len(g1) >= 2 and len(g2) >= 2:
        stat, pval = stats.mannwhitneyu(g1, g2, alternative="two-sided")
        fc = np.mean(g1)/np.mean(g2) if np.mean(g2) != 0 else np.nan
        results.append({
            "cond1": c1, "cond2": c2,
            "mean_c1": round(np.mean(g1),2), "mean_c2": round(np.mean(g2),2),
            "fold_change": round(fc,3), "pval_mannwhitney": round(pval,4)
        })
    else:
        results.append({
            "cond1": c1, "cond2": c2,
            "mean_c1": round(np.mean(g1),2) if len(g1)>0 else "NA",
            "mean_c2": round(np.mean(g2),2) if len(g2)>0 else "NA",
            "fold_change": "NA", "pval_mannwhitney": "NA (n<2)"
        })

if results:
    res_df = pd.DataFrame(results)
    print("\n  Comparaisons par paires (test Mann-Whitney) :")
    print(res_df.to_string(index=False))
    res_df.to_csv(f"{OUTDIR}/merged/stats_allele_paternel.tsv", sep="\t", index=False)

# ── Test sur le ratio délétion maternelle ────────────────────────────────────
deletion = pd.read_csv(f"{OUTDIR}/merged/deletion_coverage_all_samples.tsv", sep="\t")
deletion["ratio_del"] = pd.to_numeric(deletion["ratio_del"], errors="coerce")

print("\n  ── Ratio couverture exons 12-17 / gène par condition ──")
print(deletion.groupby("condition")["ratio_del"].agg(
    n="count", mean="mean", median="median", std="std"
).to_string())

del_results = []
for c1, c2 in combinations(deletion["condition"].unique(), 2):
    g1 = deletion.loc[deletion["condition"]==c1, "ratio_del"].dropna().values
    g2 = deletion.loc[deletion["condition"]==c2, "ratio_del"].dropna().values
    if len(g1) >= 2 and len(g2) >= 2:
        stat, pval = stats.mannwhitneyu(g1, g2, alternative="two-sided")
        del_results.append({
            "cond1": c1, "cond2": c2,
            "median_c1": round(np.median(g1),3),
            "median_c2": round(np.median(g2),3),
            "pval": round(pval,4)
        })

if del_results:
    pd.DataFrame(del_results).to_csv(
        f"{OUTDIR}/merged/stats_deletion_maternelle.tsv", sep="\t", index=False)

print("\n  ✓ Tests statistiques terminés.")
PYEOF

# ─── 8. GRAPHIQUES COMPARATIFS ────────────────────────────────────────────────

echo ""
echo "[5/6] Génération des graphiques comparatifs..."

python3 << 'PYEOF'
import sys, os, warnings
warnings.filterwarnings("ignore")
try:
    import pandas as pd
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
    from matplotlib.ticker import MaxNLocator
    import matplotlib.colors as mcolors
except ImportError as e:
    print(f"  Package manquant : {e}")
    sys.exit(0)

OUTDIR   = "rab3gap1_multisample"
PLOTDIR  = f"{OUTDIR}/plots"
os.makedirs(PLOTDIR, exist_ok=True)

GENE_START = 135052283
GENE_END   = 135176667
SNP_POS    = 135052479
DEL_START  = None
DEL_END    = None

# Charger les exons 12-17 pour overlay
try:
    ex_del = pd.read_csv(f"{OUTDIR}/RAB3GAP1_exons_12_17.bed",
                         sep="\t", header=None,
                         names=["chr","start","end","name","score","strand"])
    DEL_START = ex_del["start"].min()
    DEL_END   = ex_del["end"].max()
except Exception:
    pass

# Palette de couleurs par condition
allele = pd.read_csv(f"{OUTDIR}/merged/allele_counts_all_samples.tsv", sep="\t")
conditions = sorted(allele["condition"].unique())
palette = plt.colormaps["tab10"].resampled(max(len(conditions), 1))
cond_color = {c: palette(i) for i, c in enumerate(conditions)}

# ═════════════════════════════════════════════════════════════════════════════
# FIGURE 1 : Ratio allèle paternel (ALT%) par condition — strip + boxplot
# ═════════════════════════════════════════════════════════════════════════════
fig1, ax1 = plt.subplots(figsize=(max(5, len(conditions)*1.5 + 2), 5))

allele["ratio_alt_pct"] = pd.to_numeric(allele["ratio_alt_pct"], errors="coerce")
allele_clean = allele.dropna(subset=["ratio_alt_pct"])

for i, cond in enumerate(conditions):
    sub = allele_clean.loc[allele_clean["condition"]==cond, "ratio_alt_pct"].values
    color = cond_color[cond]
    # Boxplot
    bp = ax1.boxplot(sub, positions=[i], widths=0.35, patch_artist=True,
                     showfliers=False,
                     boxprops=dict(facecolor=(*color[:3], 0.25), linewidth=1),
                     medianprops=dict(color=color, linewidth=2),
                     whiskerprops=dict(color=color, linewidth=1),
                     capprops=dict(color=color, linewidth=1))
    # Strip plot
    jitter = np.random.uniform(-0.08, 0.08, size=len(sub))
    ax1.scatter(np.full(len(sub), i) + jitter, sub, color=color,
                s=60, alpha=0.85, zorder=3, edgecolors="white", linewidths=0.5)

ax1.axhline(50, color="gray", linestyle="--", linewidth=0.8, alpha=0.6,
            label="Ratio 50% (biallélique)")
ax1.axhline(0,  color="#2CA87F", linestyle=":", linewidth=0.8, alpha=0.6,
            label="0% → NMD complet allèle pat.")
ax1.set_xticks(range(len(conditions)))
ax1.set_xticklabels(conditions, fontsize=10)
ax1.set_ylabel("Ratio ALT % (allèle paternel muté)", fontsize=11)
ax1.set_title("RAB3GAP1 — Expression allèle paternel (g.G5215A)\npar condition", fontsize=12)
ax1.set_ylim(-5, 105)
ax1.legend(fontsize=8, loc="upper right")
ax1.spines[["top","right"]].set_visible(False)
plt.tight_layout()
plt.savefig(f"{PLOTDIR}/fig1_allele_paternel_par_condition.svg", dpi=150, bbox_inches="tight")
plt.close()
print("  ✓ Fig.1 : ratio allèle paternel")

# ─────────────────────────────────────────────────────────────────────────────
# FONCTIONS UTILITAIRES PARTAGÉES
# ─────────────────────────────────────────────────────────────────────────────

def exon_num(name):
    try:    return int(str(name).split("_")[1])
    except: return 999

def load_exons_bed():
    """Charge le BED de tous les exons et retourne un DataFrame trié."""
    bed = pd.read_csv(f"{OUTDIR}/RAB3GAP1_exons_all.bed",
                      sep="\t", header=None,
                      names=["chr","start","end","name","score","strand"])
    bed["exon_num"] = bed["name"].apply(exon_num)
    return bed.sort_values("exon_num").reset_index(drop=True)

def draw_gene_structure(ax, exons_bed, exon_positions, snp_pos=None,
                        proportional=True, label_every=2):
    """
    Dessine la structure exon/intron sur un axe 'ax'.
    exon_positions : dict {exon_name: x_center} sur l'axe (coordonnées data)
    proportional   : True → introns proportionnels; False → espacement régulier
    """
    ax.set_ylim(-0.8, 1.8)
    ax.axis("off")

    n = len(exon_positions)
    x_vals = sorted(exon_positions.values())
    x_min, x_max = x_vals[0], x_vals[-1]

    # Ligne centrale (intron)
    ax.plot([x_min - 0.3, x_max + 0.3], [0.5, 0.5],
            color="#555555", linewidth=1.8, zorder=1, solid_capstyle="round")

    for _, row in exons_bed.iterrows():
        en   = row["exon_num"]
        name = row["name"]
        if name not in exon_positions:
            continue
        xc    = exon_positions[name]
        color = "#E8593C" if 12 <= en <= 17 else "#5A84C3"

        if proportional:
            # Largeur proportionnelle à la taille réelle de l'exon
            gstart = exons_bed["start"].min()
            gend   = exons_bed["end"].max()
            gspan  = gend - gstart
            total_x_span = x_max - x_min if x_max > x_min else 1
            exon_len = row["end"] - row["start"]
            w = max(0.25, (exon_len / gspan) * total_x_span * n * 0.6)
            w = min(w, 0.92)
        else:
            w = 0.72

        rect = mpatches.FancyBboxPatch(
            (xc - w/2, 0.1), w, 0.8,
            boxstyle="square,pad=0",
            linewidth=0.7, edgecolor="white",
            facecolor=color, zorder=2)
        ax.add_patch(rect)

        # Labels : tous les N exons + toujours exons 12-17
        if en % label_every == 1 or 12 <= en <= 17:
            ax.text(xc, 1.05, str(en),
                    ha="center", va="bottom", fontsize=7,
                    color="#222222", fontweight="bold" if 12 <= en <= 17 else "normal")

    # SNP paternel
    if snp_pos is not None and snp_pos in exon_positions:
        xs = exon_positions[snp_pos]
        ax.axvline(xs, color="#2CA87F", linewidth=1.8,
                   linestyle="--", ymin=0, ymax=1, zorder=3)
        ax.text(xs, -0.5, "SNP\npat.", ha="center",
                fontsize=6.5, color="#2CA87F", style="italic")

    ax.set_xlim(x_min - 0.8, x_max + 0.8)

    # Légende
    p1 = mpatches.Patch(color="#5A84C3", label="Exons (intacts, tous transcr.)")
    p2 = mpatches.Patch(color="#E8593C", label="Exons 12-17 (délétion allèle mat.)")
    p3 = plt.Line2D([0],[0], color="#2CA87F", linestyle="--",
                    linewidth=1.5, label="SNP paternel c.68G>A")
    ax.legend(handles=[p1, p2, p3], loc="upper right",
              fontsize=7.5, framealpha=0.95, ncol=3,
              bbox_to_anchor=(1.0, 1.6))

# Charger les données communes
try:
    norm_cov = pd.read_csv(f"{OUTDIR}/merged/coverage_per_exon_normalized.tsv", sep="\t")
    norm_cov["exon_num"] = norm_cov["exon"].apply(exon_num)
    exon_order = (norm_cov.drop_duplicates("exon")
                          .sort_values("exon_num")["exon"].tolist())
    exons_bed = load_exons_bed()
    exon_to_idx = {e: i for i, e in enumerate(exon_order)}
    snp_closest = (exons_bed
                   .iloc[((exons_bed["start"]+exons_bed["end"])/2 - SNP_POS)
                         .abs().argsort()]
                   .iloc[0]["name"])
    snp_x_key = snp_closest  # clé pour exon_to_idx
except Exception as e:
    print(f"  ✗ Chargement données couverture échoué : {e}")
    norm_cov = None
    exon_order = []
    exons_bed = pd.DataFrame()
    exon_to_idx = {}
    snp_x_key = None

# Charger exons_bed pour usage partagé par Fig3
try:
    exons_bed = pd.read_csv(f"{OUTDIR}/RAB3GAP1_exons_all.bed",
                            sep="\t", header=None,
                            names=["chr","start","end","name","score","strand"])
    def exon_num(name):
        try:    return int(str(name).split("_")[1])
        except: return 999
    exons_bed["exon_num"] = exons_bed["name"].apply(exon_num)
    exons_bed = exons_bed.sort_values("exon_num").reset_index(drop=True)
except Exception as e:
    exons_bed = pd.DataFrame()
    print(f"  ⚠ BED exons non chargé : {e}")

# ═════════════════════════════════════════════════════════════════════════════
# FIGURE 2 — Reads de jonction exon11→exon18 (ARN maternel résiduel)
# ═════════════════════════════════════════════════════════════════════════════
# ═════════════════════════════════════════════════════════════════════════════
# FIGURE 2 — Reads de jonction exon11→exon18 (ARN maternel résiduel)
# 0 reads = NMD complet ; >0 patient seulement = fraction résiduelle
# ═════════════════════════════════════════════════════════════════════════════
try:
    jr = pd.read_csv(f"{OUTDIR}/merged/junction_and_rpkm_all_samples.tsv", sep="\t")
    jr["junction_reads_ex11_ex18"] = pd.to_numeric(
        jr["junction_reads_ex11_ex18"], errors="coerce").fillna(0)
    jr["reads_on_gene"] = pd.to_numeric(jr["reads_on_gene"], errors="coerce").fillna(1)
    jr["junction_per_M"] = jr["junction_reads_ex11_ex18"] / (jr["reads_on_gene"] / 1e6)

    fig2, (ax2a, ax2b) = plt.subplots(1, 2, figsize=(12, 5),
                                       gridspec_kw={"width_ratios": [1.4, 1]})

    sample_order_jr = []
    for cond in conditions:
        sample_order_jr += jr.loc[jr["condition"]==cond, "sample"].tolist()

    colors_jr = [cond_color[jr.loc[jr["sample"]==s, "condition"].values[0]]
                 for s in sample_order_jr]
    counts_jr = [jr.loc[jr["sample"]==s, "junction_reads_ex11_ex18"].values[0]
                 for s in sample_order_jr]

    bars = ax2a.bar(range(len(sample_order_jr)), counts_jr,
                    color=colors_jr, edgecolor="white", linewidth=0.5, alpha=0.85)
    for bar, val in zip(bars, counts_jr):
        ax2a.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.05,
                  str(int(val)), ha="center", va="bottom", fontsize=8.5,
                  fontweight="bold" if val > 0 else "normal",
                  color="#E8593C" if val > 0 else "#555555")

    prev = None
    for i, s in enumerate(sample_order_jr):
        curr = jr.loc[jr["sample"]==s, "condition"].values[0]
        if prev and curr != prev:
            ax2a.axvline(i - 0.5, color="gray", linewidth=1.0,
                         linestyle="--", alpha=0.5)
        prev = curr

    ax2a.set_xticks(range(len(sample_order_jr)))
    ax2a.set_xticklabels(sample_order_jr, rotation=40, ha="right", fontsize=8)
    ax2a.set_ylabel("Reads jonction exon11→exon18 (count brut)", fontsize=10)
    ax2a.set_title("Détection ARN maternel résiduel\n(reads sautant la délétion ex12-17)",
                   fontsize=11, fontweight="bold")
    ax2a.spines[["top","right"]].set_visible(False)
    ax2a.legend(handles=[mpatches.Patch(color=cond_color[c], label=c)
                         for c in conditions], fontsize=8, loc="upper right")

    for i, cond in enumerate(conditions):
        sub   = jr.loc[jr["condition"]==cond, "junction_per_M"].values
        color = cond_color[cond]
        if len(sub) == 0: continue
        ax2b.boxplot(sub, positions=[i], widths=0.4, patch_artist=True,
                     showfliers=False,
                     boxprops=dict(facecolor=(*color[:3], 0.2), linewidth=1.2),
                     medianprops=dict(color=color, linewidth=2.5),
                     whiskerprops=dict(color=color), capprops=dict(color=color))
        jitter = np.random.uniform(-0.1, 0.1, len(sub))
        ax2b.scatter(np.full(len(sub), i) + jitter, sub, color=color,
                     s=65, alpha=0.9, zorder=4, edgecolors="white", linewidths=0.5)

    ax2b.set_xticks(range(len(conditions)))
    ax2b.set_xticklabels(conditions, fontsize=9)
    ax2b.set_ylabel("Reads jonction / M reads gène\n(normalisation intra-gène)", fontsize=10)
    ax2b.set_title("Comparaison par condition\n(normalisé)", fontsize=11, fontweight="bold")
    ax2b.spines[["top","right"]].set_visible(False)

    zero_pat = jr.loc[jr["condition"].str.contains("patient", case=False),
                      "junction_reads_ex11_ex18"].sum()
    fig2.text(0.01, 0.01,
              f"Reads jonction ex11→ex18 détectés chez le(s) patient(s) : {int(zero_pat)}\n"
              "0 reads = NMD complet.  >0 chez patient uniquement → fraction résiduelle d'ARN maternel.",
              fontsize=8, color="#555555", style="italic")

    plt.tight_layout(rect=[0, 0.07, 1, 1])
    plt.savefig(f"{PLOTDIR}/fig2_junction_reads_NMD.svg", dpi=150, bbox_inches="tight")
    plt.close()
    print("  ✓ Fig.2 : reads jonction exon11→exon18 (détection NMD maternel)")
except Exception as e:
    import traceback
    print(f"  ⚠ Fig.2 ignorée : {e}")
    traceback.print_exc()

# ═════════════════════════════════════════════════════════════════════════════
# FIGURE 3 — Track gène + profils de couverture per-base par condition
# ═════════════════════════════════════════════════════════════════════════════
SAMPLEDIR = f"{OUTDIR}/per_sample"
profiles  = {}
for sample_dir in sorted(os.listdir(SAMPLEDIR)):
    depth_f = os.path.join(SAMPLEDIR, sample_dir, "depth_perbase.txt")
    if not os.path.exists(depth_f): continue
    try:
        df = pd.read_csv(depth_f, sep="\t", header=None,
                         names=["sample","condition","pos","depth"])
        if df.empty: continue
        step = max(1, len(df)//4000)
        df   = df.iloc[::step].copy()
        key  = (df["condition"].iloc[0], df["sample"].iloc[0])
        profiles[key] = df
    except Exception:
        pass

if profiles:
    n_cond = len(conditions)
    fig3 = plt.figure(figsize=(16, 1.8 + 3.5 * n_cond))
    gs3  = GridSpec(1 + n_cond, 1, figure=fig3,
                    height_ratios=[0.9] + [3.0] * n_cond, hspace=0.08)
    ax3_gene = fig3.add_subplot(gs3[0])
    cov_axes = [fig3.add_subplot(gs3[i+1]) for i in range(n_cond)]

    all_pos = np.concatenate([df["pos"].values for df in profiles.values()])
    xmin_g, xmax_g = int(all_pos.min()), int(all_pos.max())

    # ── Track gène (coordonnées génomiques réelles) ───────────────────────────
    ax3_gene.set_xlim(xmin_g, xmax_g)
    ax3_gene.set_ylim(-1.2, 2.0)
    ax3_gene.axis("off")
    ax3_gene.set_title("RAB3GAP1 — Profils de couverture per-base par condition",
                       fontsize=12, fontweight="bold", loc="left", pad=4)

    ax3_gene.plot([xmin_g, xmax_g], [0.5, 0.5],
                  color="#555555", linewidth=2.0, zorder=1, solid_capstyle="round")

    if not exons_bed.empty:
        for _, row in exons_bed.iterrows():
            en  = row["exon_num"]
            col = "#E8593C" if 12 <= en <= 17 else "#5A84C3"
            w   = row["end"] - row["start"]
            ax3_gene.add_patch(mpatches.Rectangle(
                (row["start"], 0.05), w, 0.9,
                linewidth=0, facecolor=col, zorder=2))
            if en == 1 or en % 5 == 0 or 12 <= en <= 17:
                ax3_gene.text(row["start"] + w/2, 1.1, str(en),
                              ha="center", va="bottom", fontsize=6.5,
                              color="#111111",
                              fontweight="bold" if 12 <= en <= 17 else "normal")

    ax3_gene.axvline(SNP_POS, color="#2CA87F", linewidth=2.0,
                     linestyle="--", ymin=0, ymax=1, zorder=4)
    ax3_gene.text(SNP_POS, -0.8, "SNP pat.\n(c.68G>A)",
                  ha="center", fontsize=6.5, color="#2CA87F", style="italic")

    p1 = mpatches.Patch(color="#5A84C3", label="Exons (intacts)")
    p2 = mpatches.Patch(color="#E8593C", label="Exons 12-17 (délétion allèle mat.)")
    p3 = plt.Line2D([0],[0], color="#2CA87F", linestyle="--",
                    linewidth=1.5, label="SNP paternel c.68G>A")
    ax3_gene.legend(handles=[p1, p2, p3], loc="upper right",
                    fontsize=8, framealpha=0.95, ncol=3)

    # ── Panneaux couverture par condition ─────────────────────────────────────
    for ax_i, cond in enumerate(conditions):
        ax = cov_axes[ax_i]
        cond_profiles = [(k, v) for k, v in profiles.items() if k[0] == cond]
        for (_, smp), df in cond_profiles:
            color = cond_color[cond]
            ax.fill_between(df["pos"], df["depth"],
                            alpha=0.30, color=color, linewidth=0)
            ax.plot(df["pos"], df["depth"],
                    alpha=0.75, color=color, linewidth=0.7, label=smp)

        if DEL_START and DEL_END:
            ax.axvspan(DEL_START, DEL_END, alpha=0.10, color="#E8593C")
            for xb in [DEL_START, DEL_END]:
                ax.axvline(xb, color="#E8593C", linewidth=0.8,
                           linestyle="--", alpha=0.6)
        ax.axvline(SNP_POS, color="#2CA87F", linewidth=1.5,
                   linestyle="--", alpha=0.9)

        ax.set_xlim(xmin_g, xmax_g)
        ax.set_ylabel(f"{cond}\n(couverture)", fontsize=9)
        ax.legend(fontsize=7, loc="upper left", ncol=3, framealpha=0.7)
        ax.spines[["top","right"]].set_visible(False)
        ax.ticklabel_format(axis="x", style="plain")
        if ax_i < n_cond - 1:
            ax.set_xticklabels([])

    cov_axes[-1].set_xlabel("Position génomique (chr2)", fontsize=11)
    plt.savefig(f"{PLOTDIR}/fig3_track_gene_coverage.svg",
                dpi=150, bbox_inches="tight")
    plt.close()
    print("  ✓ Fig.3 : track gène + profils de couverture per-base par condition")
else:
    print("  ⚠ Fig.3 : aucun profil per-base disponible")

# ═════════════════════════════════════════════════════════════════════════════
# FIGURE 4 — Expression totale RAB3GAP1 par sample (RPKM)
# Haploinsuffisance attendue ≈ 50% ; compensation ≈ 100% ; NMD pat. ≪ 50%
# ═════════════════════════════════════════════════════════════════════════════
try:
    jr = pd.read_csv(f"{OUTDIR}/merged/junction_and_rpkm_all_samples.tsv", sep="\t")
    jr["rpkm"] = pd.to_numeric(jr["rpkm"], errors="coerce")
    jr_clean   = jr.dropna(subset=["rpkm"])

    fig4, (ax4a, ax4b) = plt.subplots(1, 2, figsize=(13, 6),
                                       gridspec_kw={"width_ratios": [1.6, 1]})

    # ── Panneau gauche : barres RPKM par sample ───────────────────────────────
    sample_order4 = []
    for cond in conditions:
        sample_order4 += jr_clean.loc[jr_clean["condition"]==cond, "sample"].tolist()

    for idx, smp in enumerate(sample_order4):
        row   = jr_clean.loc[jr_clean["sample"]==smp].iloc[0]
        cond  = row["condition"]
        color = cond_color[cond]
        ax4a.bar(idx, row["rpkm"], color=color, alpha=0.80,
                 edgecolor="white", linewidth=0.4)
        ax4a.text(idx, row["rpkm"] + jr_clean["rpkm"].max()*0.012,
                  f"{row['rpkm']:.1f}",
                  ha="center", va="bottom", fontsize=7.5, rotation=90)

    # Médiane par condition + séparateurs
    ctrl_rpkms = jr_clean.loc[
        ~jr_clean["condition"].str.contains("patient", case=False), "rpkm"]
    global_median_ctrl = ctrl_rpkms.median() if len(ctrl_rpkms) > 0 else np.nan

    for i, cond in enumerate(conditions):
        sub_smp = [s for s in sample_order4
                   if jr_clean.loc[jr_clean["sample"]==s, "condition"].values[0]==cond]
        sub_idx = [j for j, s in enumerate(sample_order4) if s in sub_smp]
        if sub_idx:
            med = jr_clean.loc[jr_clean["sample"].isin(sub_smp), "rpkm"].median()
            ax4a.hlines(med, min(sub_idx)-0.4, max(sub_idx)+0.4,
                        colors=cond_color[cond], linewidths=2.5,
                        linestyles="--", label=f"Médiane {cond}: {med:.1f}", zorder=5)
        if i < len(conditions)-1:
            next_smp = [s for s in sample_order4
                        if jr_clean.loc[jr_clean["sample"]==s, "condition"].values[0]
                        == conditions[i+1]]
            next_idx = [j for j, s in enumerate(sample_order4) if s in next_smp]
            if next_idx:
                ax4a.axvline(min(next_idx)-0.5, color="gray",
                             linewidth=1.0, linestyle=":", alpha=0.6)

    if not np.isnan(global_median_ctrl):
        ax4a.axhline(global_median_ctrl * 0.5, color="#E8593C",
                     linewidth=1.3, linestyle=":", alpha=0.75,
                     label=f"50% médiane ctrl ({global_median_ctrl*0.5:.1f}) → haploinsuff.")

    ax4a.set_xticks(range(len(sample_order4)))
    ax4a.set_xticklabels(sample_order4, rotation=40, ha="right", fontsize=8.5)
    ax4a.set_ylabel("RPKM  (reads/kb/M reads mappés)", fontsize=10)
    ax4a.set_title("Niveau d'expression de RAB3GAP1\npar échantillon", fontsize=11, fontweight="bold")
    ax4a.legend(fontsize=8, loc="upper right", framealpha=0.9)
    ax4a.spines[["top","right"]].set_visible(False)

    # ── Panneau droit : boxplot + strip par condition ──────────────────────────
    for i, cond in enumerate(conditions):
        sub   = jr_clean.loc[jr_clean["condition"]==cond, "rpkm"].values
        color = cond_color[cond]
        if len(sub) == 0: continue
        ax4b.boxplot(sub, positions=[i], widths=0.42, patch_artist=True,
                     showfliers=False,
                     boxprops=dict(facecolor=(*color[:3], 0.18), linewidth=1.2),
                     medianprops=dict(color=color, linewidth=3.0),
                     whiskerprops=dict(color=color, linewidth=1.2),
                     capprops=dict(color=color, linewidth=1.2))
        jitter = np.random.uniform(-0.12, 0.12, len(sub))
        ax4b.scatter(np.full(len(sub), i) + jitter, sub, color=color,
                     s=70, alpha=0.9, zorder=4, edgecolors="white", linewidths=0.6)

    if not np.isnan(global_median_ctrl):
        ax4b.axhline(global_median_ctrl * 0.5, color="#E8593C",
                     linewidth=1.3, linestyle=":", alpha=0.75,
                     label="50% médiane ctrl")
        ax4b.axhline(global_median_ctrl, color="gray",
                     linewidth=0.8, linestyle="--", alpha=0.5,
                     label="Médiane ctrl")
        ax4b.legend(fontsize=8)

    ax4b.set_xticks(range(len(conditions)))
    ax4b.set_xticklabels(conditions, fontsize=9)
    ax4b.set_ylabel("RPKM", fontsize=10)
    ax4b.set_title("Comparaison par condition", fontsize=11, fontweight="bold")
    ax4b.spines[["top","right"]].set_visible(False)

    fig4.text(0.01, 0.01,
              "RPKM patient ≈ 50% ctrl → haploinsuffisance (1 allèle stable).  "
              "≈ ctrl → compensation.  ≪ ctrl → NMD de l'allèle paternel (stop c.68G>A).",
              fontsize=8, color="#444444", style="italic")

    plt.tight_layout(rect=[0, 0.07, 1, 1])
    plt.savefig(f"{PLOTDIR}/fig4_rpkm_expression_level.svg",
                dpi=150, bbox_inches="tight")
    plt.close()
    print("  ✓ Fig.4 : RPKM par sample et par condition")
except Exception as e:
    import traceback
    print(f"  ⚠ Fig.4 ignorée : {e}")
    traceback.print_exc()

print("\n  Graphiques générés dans : rab3gap1_multisample/plots/")
PYEOF

# ─── 9. RAPPORT FINAL ─────────────────────────────────────────────────────────

echo ""
echo "[6/6] Génération du rapport final..."

REPORT="${OUTDIR}/rapport_final_multisample.txt"

{
echo "══════════════════════════════════════════════════════════════════"
echo "  RAPPORT ASE MULTI-ÉCHANTILLONS — RAB3GAP1 (ENSG00000115839)"
echo "  $(date)"
echo "══════════════════════════════════════════════════════════════════"
echo ""
echo "SAMPLESHEET : $SAMPLESHEET"
echo "RÉFÉRENCE   : $REF"
echo ""
echo "──────────────────────────────────────────────────────────────────"
echo "ALLÈLE PATERNEL  g.G5215A / c.68G>A"
echo "──────────────────────────────────────────────────────────────────"
column -t "$ALLELE_TABLE"
echo ""
[[ -f "${OUTDIR}/merged/stats_allele_paternel.tsv" ]] && {
    echo "Tests statistiques inter-conditions (Mann-Whitney) :"
    column -t "${OUTDIR}/merged/stats_allele_paternel.tsv"
}
echo ""
echo "──────────────────────────────────────────────────────────────────"
echo "ALLÈLE MATERNEL  c.ex12-17del (ratio couverture)"
echo "──────────────────────────────────────────────────────────────────"
column -t "$DELETION_TABLE"
echo ""
[[ -f "${OUTDIR}/merged/stats_deletion_maternelle.tsv" ]] && {
    echo "Tests statistiques inter-conditions (Mann-Whitney) :"
    column -t "${OUTDIR}/merged/stats_deletion_maternelle.tsv"
}
echo ""
echo "──────────────────────────────────────────────────────────────────"
echo "GRAPHIQUES"
echo "──────────────────────────────────────────────────────────────────"
echo "  Fig.1 : Ratio allèle paternel par condition (boxplot)"
echo "  Fig.2 : Ratio délétion maternelle par condition (boxplot)"
echo "  Fig.3 : Profils de couverture empilés par condition"
echo "  Fig.4 : Heatmap couverture normalisée exon × échantillon"
echo "══════════════════════════════════════════════════════════════════"
} | tee "$REPORT"

echo ""
echo "══════════════════════════════════════════════════════════════════"
echo "  Pipeline terminé. Résultats dans : ${OUTDIR}/"
echo "  Rapport  : $REPORT"
echo "══════════════════════════════════════════════════════════════════"