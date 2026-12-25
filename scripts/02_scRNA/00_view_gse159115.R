suppressPackageStartupMessages(library(data.table))
# Program by anno: focus on key programs in Macro vs Tumor
pa <- fread("D:/KIRC_IJMS/results/tables/gse159115_program_by_anno.csv")
key_progs <- c("cuproptosis", "tam_m2", "senescence_sasp", "lactate_glycolysis", "cd8_exhaustion")
cat("Median program scores (key cell types):\n")
print(dcast(pa[program %in% key_progs & author_anno %in%
               c("Macro", "Tumor", "Tcell", "Tcell_CD8", "vSMC")],
            author_anno ~ program, value.var = "median_score"))

# Signature expression in Macro vs Tumor
se <- fread("D:/KIRC_IJMS/results/tables/gse159115_signature_expr_by_anno.csv")
cat("\n13-gene mean expression (Macro vs Tumor):\n")
print(dcast(se[author_anno %in% c("Macro", "Tumor")],
            gene ~ author_anno, value.var = "mean_expr"))

# Patient-level reproducibility of coupling-related signature in macrophages
mp <- fread("D:/KIRC_IJMS/results/tables/gse159115_signature_macro_by_patient.csv")
cat("\nMacro pct expressing key TAM genes across patients:\n")
print(dcast(mp[gene %in% c("C1QA", "VSIG4", "MRC1", "LGMN")],
            gene ~ patient, value.var = "pct_expr"))

cp <- fread("D:/KIRC_IJMS/results/tables/gse159115_cupro_tam_coupling.csv")
cat("\nCoupling summary:\n"); print(cp)
