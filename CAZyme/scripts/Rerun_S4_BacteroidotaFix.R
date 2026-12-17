# Re-run differential CAZyme GLM with corrected Bacteroidota classification
# (Bacteroidota Recalcitrant=FALSE per Fig S1 evidence).
#
# This script mirrors the relevant block of CAZyme_Analysis_new.R and
# regenerates Table S4 (CAZyme_Recalcitrant_All / Sig).
#
# To run on your machine:
#   Rscript Rerun_S4_BacteroidotaFix.R
# Optional: CAZyme_ROOT=/path/to/02_CAZyme_Analysis (default: ../tables, i.e. CAZyme/tables in this repo)
#
# Output files (under <CAZyme_ROOT>/02_Analysis_Tables/):
#   CAZyme_Recalcitrant_All_BacteroidotaFix.txt
#   Table_S4_BacteroidotaFix.txt    <-- replacement for Table S4

suppressPackageStartupMessages({
  library(data.table)
  library(zCompositions)
  library(vegan)
  library(emmeans)
  library(car)
})

root <- path.expand(Sys.getenv("CAZyme_ROOT", unset = "../tables"))
if (!file.exists(file.path(root, "01_Input_Data", "CAZyme_Counts.txt"))) {
  stop("CAZyme_ROOT not found or missing 01_Input_Data/CAZyme_Counts.txt:\n  ", root)
}
setwd(root)
message("Using CAZyme_ROOT: ", normalizePath(root, winslash = "/"))

##### Load #####
cazy_counts <- fread("./01_Input_Data/CAZyme_Counts.txt")
cazy_metadata <- fread("./01_Input_Data/CAZyme_Metadata.txt")
genome_metadata <- fread("./01_Input_Data/Genome_metadata.txt")

cat("Recalcitrant counts after fix:\n")
print(table(genome_metadata$R226_Phylum, genome_metadata$Recalcitrant))
stopifnot("Bacteroidota must be FALSE" =
  all(genome_metadata[R226_Phylum == "Bacteroidota", Recalcitrant] == FALSE))

cazy_counts_mat <- as.matrix(cazy_counts[, -1], rownames = cazy_counts$Bin)

##### Filter #####
filt_genomes <- subset(
  genome_metadata,
  R226_Kingdom != "Archaea" & Contamination <= 5 & Completeness >= 70
)$Bin

cazy_counts_mat_filt <- cazy_counts_mat[
  which(rownames(cazy_counts_mat) %in% filt_genomes), ]
cazy_counts_mat_filt <- cazy_counts_mat_filt[
  , which(colSums(cazy_counts_mat_filt) != 0)]

genome_metadata_filt <- subset(genome_metadata, Bin %in% filt_genomes)

##### CLR-normalize #####
cazy_counts_mat_filt_no0 <- apply(cazy_counts_mat_filt, 2,
                                  function(x) sum(x > 0)) >= 2
cazy_counts_mat_filt_no0 <- cazy_counts_mat_filt[, cazy_counts_mat_filt_no0]
cazy_counts_mat_filt_no0 <- zCompositions::cmultRepl(
  cazy_counts_mat_filt_no0, output = "p-counts", z.delete = FALSE)
cazy_counts_mat_filt_no0_clr <- vegan::decostand(
  cazy_counts_mat_filt_no0, method = "clr")

##### Per-CAZyme GLM #####
cazy_recal_res <- data.frame(
  Annotation = colnames(cazy_counts_mat_filt_no0_clr),
  Anova_Coeff = NA, Anova_pval = NA,
  emm_est = NA, emm_se = NA,
  recal_elevated = NA, emm_pval = NA
)

for (i in 1:nrow(cazy_recal_res)) {
  cazy_tmp <- data.frame(
    Bin = rownames(cazy_counts_mat_filt_no0_clr),
    Abund = cazy_counts_mat_filt_no0_clr[, i]
  )
  cazy_tmp <- merge(cazy_tmp, genome_metadata, by = "Bin")
  lm_tmp <- glm(Abund ~ Recalcitrant, data = cazy_tmp)
  anova_tmp <- car::Anova(lm_tmp)
  cazy_recal_res[i, 2] <- anova_tmp$`LR Chisq`
  cazy_recal_res[i, 3] <- anova_tmp$`Pr(>Chisq)`
  emm <- emmeans::emmeans(lm_tmp, ~ Recalcitrant)
  ctr <- summary(contrast(emm, method = "pairwise"))
  cazy_recal_res[i, 4] <- ctr$estimate
  cazy_recal_res[i, 5] <- ctr$SE
  cazy_recal_res[i, 6] <- ifelse(cazy_recal_res[i, 4] > 0, FALSE, TRUE)
  cazy_recal_res[i, 7] <- ctr$p.value
}

##### FDR + write #####
cazy_recal_res$anova_fdr <- p.adjust(cazy_recal_res$Anova_pval, method = "fdr")
cazy_recal_res$emm_fdr   <- p.adjust(cazy_recal_res$emm_pval,   method = "fdr")

cazy_recal_res <- merge(cazy_recal_res, cazy_metadata,
                        by = "Annotation", all.x = TRUE)

cazy_recal_res_sig <- subset(cazy_recal_res,
  anova_fdr <= 0.05 & emm_pval <= 0.05)

dir.create("./02_Analysis_Tables", showWarnings = FALSE)
fwrite(cazy_recal_res,
       "./02_Analysis_Tables/CAZyme_Recalcitrant_All_BacteroidotaFix.txt",
       quote = FALSE, sep = "\t")
fwrite(cazy_recal_res_sig,
       "./02_Analysis_Tables/Table_S4_BacteroidotaFix.txt",
       quote = FALSE, sep = "\t")

cat("\nWrote: CAZyme_Recalcitrant_All_BacteroidotaFix.txt (", nrow(cazy_recal_res), "rows )\n")
cat("Wrote: Table_S4_BacteroidotaFix.txt (", nrow(cazy_recal_res_sig), "significant rows )\n")
cat("  Recalcitrant-elevated:    ", sum(cazy_recal_res_sig$recal_elevated == TRUE),  "\n")
cat("  NOT Recalcitrant-elevated:", sum(cazy_recal_res_sig$recal_elevated == FALSE), "\n")
