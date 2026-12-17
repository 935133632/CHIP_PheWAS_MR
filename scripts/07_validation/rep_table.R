# Validation summary table (largest-sample validation), one row per disease x exposure.
# Columns: FinnGen R13 estimate | largest-sample combined estimate (+ r2=0.001 and weighted-median check). Independent (non-overlapping) validation is kept outside the paper in data/outcomes/independent_validation/.
# Output: data/outcomes/replication/validation_total_table.tsv  and  validation_not_validated.tsv
suppressMessages(library(data.table))
od <- "data/outcomes"; rd <- file.path(od, "replication")
fg <- fread(file.path(od, "finngen_r13", "forward_mr_primary_table.tsv"))
cm <- fread(file.path(rd, "combined_mr_all_methods.tsv"))
# disease -> FinnGen endpoint, independent validation accession (NA = none), name of the combined analysis
M <- rbindlist(list(
  list("MPN", "MYELOPROF_NONCML", "GCST90475608", "MPN"),
  list("Polycythaemia vera", "POLYCYTVERA", "GCST90475609", "Polycythaemia vera"),
  list("Essential thrombocythaemia", "THROMBOCYTAEMIA", NA, "Essential thrombocythaemia"),
  list("AML", "C3_AML_WIDE", "GCST90707271", "AML"),
  list("MDS", "C3_MYELODYSP_SYNDR_WIDE", NA, "MDS"),
  list("Non-Hodgkin lymphoma", "C3_NONHODGKIN_WIDE", "GCST90477247", "Non-Hodgkin lymphoma"),
  list("CLL", "C3_CLL_WIDE", "GCST90475613", "CLL (consortium)"),
  list("MGUS", "C3_MGUS_WIDE", NA, "MGUS (consortium)"),
  list("Melanoma", "C3_MELANOMA_SKIN_WIDE", "GCST90475578", "Melanoma"),
  list("Skin cancer", "C3_SKIN", "GCST90475575", "Skin cancer"),
  list("Thyroid cancer", "C3_THYROID_GLAND_WIDE", "GCST90475600", "Thyroid cancer (GBMI + MVP)"),
  list("Brain malignancy", "C3_BRAIN_WIDE", NA, "Brain malignancy"),
  list("Glioblastoma", "C3_GBM", NA, "Glioblastoma"),
  list("Meningioma", "CD2_BENIGN_MENINGES", NA, "Meningioma (benign meninges)"),
  list("Uterine leiomyoma", "CD2_BENIGN_LEIOMYOMA_UTERI", NA, "Uterine leiomyoma"),
  list("BPH", "N14_PROSTHYPERPLA", "GCST90476153", "BPH"),
  list("Hyperparathyroidism", "E4_HYPERPARA", "GCST90475693", "Hyperparathyroidism"),
  list("Atrial fibrillation", "I9_AF", "GCST90475967", "Atrial fibrillation (consortium)"),
  list("IPF", "IPF", "GCST90476034", "IPF (GBMI + MVP)"),
  list("ILD", "ILD_ENDPOINTS", NA, "ILD"),
  list("Cerebral atherosclerosis", "I9_CEREBATHER", "GCST90477985", "Cerebral atherosclerosis")))
setnames(M, c("disease", "phenocode", "acc", "comb_name"))
exps <- c("CHIP_inclusive_EUR", "CHIP_exclusive_EUR", "DNMT3A_EUR", "TET2_EUR")
f <- function(b, se) sprintf("%.2f (%.2f-%.2f)", exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se))
rows <- list()
for (ex in exps) for (i in seq_len(nrow(M))) {
  m <- M[i]; g <- fg[phenocode == m$phenocode & exposure == ex]
  c1 <- cm[disease == m$comb_name & set == paste0(ex, "|r2=0.1") & method == "IVW"]
  c2 <- cm[disease == m$comb_name & set == paste0(ex, "|r2=0.001") & method == "IVW"]
  cwm <- cm[disease == m$comb_name & set == paste0(ex, "|r2=0.1") & method == "WeightedMedian"]
  rows[[length(rows) + 1]] <- data.table(
    exposure = ex, disease = m$disease, fg_endpoint = m$phenocode, fg_cases = if (nrow(g)) g$num_cases else NA,
    fg_OR = if (nrow(g)) f(g$b_ivw, g$se_ivw) else NA, fg_p = if (nrow(g)) signif(g$p_ivw, 3) else NA,
    fg_b = if (nrow(g)) g$b_ivw else NA_real_, fg_se = if (nrow(g)) g$se_ivw else NA_real_,
    comb_b = if (nrow(c1)) c1$b else NA_real_, comb_se = if (nrow(c1)) c1$se else NA_real_,
    comb_nsnp = if (nrow(c1)) c1$nsnp else NA, comb_OR = if (nrow(c1)) f(c1$b, c1$se) else NA, comb_p = if (nrow(c1)) signif(c1$p, 3) else NA,
    comb_same_dir_as_fg = if (nrow(c1) && nrow(g)) sign(c1$b) == sign(g$b_ivw) else NA,
    comb_WM_p = if (nrow(cwm)) signif(cwm$p, 3) else NA,
    comb_r001_OR = if (nrow(c2)) f(c2$b, c2$se) else NA, comb_r001_p = if (nrow(c2)) signif(c2$p, 3) else NA)
}
tab <- rbindlist(rows)
tab[, overall := fifelse(is.na(comb_p), "not analysable",
          fifelse(comb_p < 0.05 & comb_same_dir_as_fg %in% TRUE & !is.na(comb_r001_p) & comb_r001_p < 0.05, "supported (r2=0.1 and r2=0.001)",
          fifelse(comb_p < 0.05 & comb_same_dir_as_fg %in% TRUE, "supported (r2=0.1 only)",
          fifelse(comb_same_dir_as_fg %in% TRUE, "same direction, not significant", "not supported"))))]
fwrite(tab, file.path(rd, "validation_total_table.tsv"), sep = "\t")
cat("\n=== overall status by exposure ===\n"); print(dcast(tab[, .N, by = .(exposure, overall)], overall ~ exposure, value.var = "N", fill = 0))
cat("\n=== CHIP ===\n"); print(tab[exposure == "CHIP_inclusive_EUR", .(disease, fg_OR, comb_OR, comb_p, r001_p = comb_r001_p, overall)], row.names = FALSE)
# endpoints with tier A/B that are not in any validated disease group
tg <- fread(file.path(od, "finngen_r13", "replication_targets.tsv"))
nv <- tg[grepl("^14", group), .(exposure, phenocode, phenotype, num_cases, tier, OR)]
nv[, reason := "no same-phenotype large European GWAS available for validation"]
fwrite(nv, file.path(rd, "validation_not_validated.tsv"), sep = "\t"); cat("\nnot validated (group 14):", uniqueN(nv$phenocode), "endpoints\n")
