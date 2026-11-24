# A4 (part 1) - export of the MSigDB C5 GO:BP gene sets used by A4_go_bp_gsea.py
#
# Produces : data/external/go_bp_msigdb.tsv.gz  (columns gs_name, gs_exact_source,
#            gene_symbol, ensembl_gene; one row per unique set x gene x Ensembl id)
# Used for : Additional file 4 - Table S4 (GO BP GSEA on control-stable genes) and Fig. 1a
# Source   : scripts/recovered/A4_GO_BP_msigdb_export.R (session 8039902e, cell 51,
#            conda env 'go_enrich', msigdbr 26.1.1 -> MSigDB 2026.1.Hs, 7,538 GO:BP sets).
# Requires : R with msigdbr 26.1.1 and data.table, e.g.
#              micromamba create -p ./renv -c conda-forge r-base=4.4 r-msigdbr=26.1.1 r-data.table r-curl
#            msigdbr downloads the gene-set database on first use (network needed once).
# Deviations from the verbatim cell: exploratory prints dropped; output written gzip-compressed
#            to data/external/ instead of go_bp_msigdb.tsv in the working directory; the
#            msigdbr / MSigDB versions are checked so that a different release is not used silently.
# Run      : Rscript scripts/analysis/A4_go_bp_msigdb_export.R

suppressPackageStartupMessages(library(msigdbr))

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
root <- normalizePath(file.path(here, "..", ".."))
out_file <- file.path(root, "data", "external", "go_bp_msigdb.tsv.gz")

if (as.character(packageVersion("msigdbr")) != "26.1.1")
  warning("msigdbr ", as.character(packageVersion("msigdbr")),
          " differs from the version used in the article (26.1.1)")

gobp <- msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
db_version <- unique(gobp$db_version)
cat("MSigDB", db_version, ":", nrow(gobp), "rows,", length(unique(gobp$gs_name)), "GO:BP sets\n")
if (!identical(db_version, "2026.1.Hs"))
  warning("MSigDB ", db_version, " differs from the release used in the article (2026.1.Hs)")

keep <- intersect(c("gs_name", "gs_exact_source", "gene_symbol", "ensembl_gene"), names(gobp))
data.table::fwrite(unique(gobp[, keep]), out_file, sep = "\t")
cat("written", out_file, "\n")
