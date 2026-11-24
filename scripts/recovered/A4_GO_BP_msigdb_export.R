# A4 (part 1): export of MSigDB C5 GO:BP gene sets with msigdbr -> go_bp_msigdb.tsv (read by A4_GO_BP_GSEA_control_stable.py)
# Recovered verbatim: session 8039902e, cell 51, 2026-11-03 21:35:36, conda env 'go_enrich' (R).
# The exported file is also stored as artifact go_bp_msigdb.tsv (version e6efd1a5-aeaf-40ff-a857-141efa79a3eb).
library(msigdbr)
cols <- msigdbr_collections()
print(as.data.frame(cols)[grepl("^C5", cols$gs_collection), ])
gobp <- msigdbr(species="Homo sapiens", collection="C5", subcollection="GO:BP")
cat(nrow(gobp), length(unique(gobp$gs_name)), "\n")
print(head(as.data.frame(gobp[, intersect(c("gs_name","gs_exact_source","gene_symbol","ensembl_gene","db_version"), names(gobp))]), 3))
data.table::fwrite(unique(gobp[, intersect(c("gs_name","gs_exact_source","gene_symbol","ensembl_gene"), names(gobp))]), "go_bp_msigdb.tsv", sep="\t")
cat(unique(gobp$db_version), "\n")
