# Validation (largest-sample GWAS) vs FinnGen (CHIP_inclusive, DNMT3A; IVW, r2=0.1 with LD matrix): per-dataset estimate, heterogeneity vs FinnGen, fixed-effect meta of the two MR estimates.
# Output: data/outcomes/independent_validation/replication_summary.tsv
suppressMessages(library(data.table))
od <- "data/outcomes"; rd <- file.path(od, "replication")
map <- rbindlist(list(
  list("GCST90475608", "MPN (PheCode 200)", "MYELOPROF_NONCML", "MVP", "independent"),
  list("GCST90475609", "Polycythaemia vera", "POLYCYTVERA", "MVP", "independent"),
  list("GCST90475578", "Melanoma", "C3_MELANOMA_SKIN_WIDE", "MVP", "independent"),
  list("GCST90475575", "Skin cancer", "C3_SKIN", "MVP", "independent"),
  list("GCST90476034", "IPF (PheCode 504.1)", "IPF", "MVP", "independent"),
  list("GCST90984755", "IPF meta-analysis", "IPF", "IPF consortium meta (N=32,618)", "UKB controls only"),
  list("GCST90477247", "Non-Hodgkin lymphoma", "C3_NONHODGKIN_WIDE", "MVP", "independent"),
  list("GCST90475693", "Hyperparathyroidism", "E4_HYPERPARA", "MVP", "independent"),
  list("GCST90475691", "Parathyroid disorders", "E4_PARATHYRO", "MVP", "independent"),
  list("GCST90475614", "Myeloid leukaemia (204.2, broader than AML)", "C3_AML_WIDE", "MVP", "independent"),
  list("GCST90475613", "CLL (PheCode 204.12)", "C3_CLL_WIDE", "MVP", "independent"),
  list("GCST90624738", "CLL pooled", "C3_CLL_WIDE", "pooled incl. UKB+FinnGen", "non-independent"),
  list("GCST90476153", "BPH (PheCode 600)", "N14_PROSTHYPERPLA", "MVP", "independent"),
  list("GCST90475967", "Atrial fibrillation (427.2)", "I9_AF", "MVP", "independent"),
  list("GCST90624412", "Atrial fibrillation pooled", "I9_AF", "pooled incl. UKB+FinnGen", "non-independent"),
  list("GCST90475600", "Thyroid cancer (PheCode 193)", "C3_THYROID_GLAND_WIDE", "MVP", "independent"),
  list("GCST90624745", "MGUS pooled", "C3_MGUS_WIDE", "pooled incl. UKB+FinnGen", "non-independent"),
  list("GCST90477985", "Cerebral atherosclerosis", "I9_CEREBATHER", "MVP", "independent"),
  list("GCST90707271", "AML consortium (4 GWAS + 2 new, 4,710 cases)", "C3_AML_WIDE", "AML consortium", "independent"),
  list("GCST90399720", "IPF GBMI", "IPF", "GBMI incl. FinnGen+UKB", "non-independent"),
  list("GCST90399736", "Thyroid cancer GBMI", "C3_THYROID_GLAND_WIDE", "GBMI incl. FinnGen+UKB", "non-independent")))
setnames(map, c("acc", "disease", "phenocode", "source", "independence"))
fg <- fread(file.path(od, "finngen_r13", "forward_mr_primary_table.tsv"))[, .(phenocode, exposure, fg_cases = num_cases, fg_b = b_ivw, fg_se = se_ivw, fg_p = p_ivw)]
rp <- fread(file.path(od, "independent_validation", "replication_mr_all_methods.tsv"))
ivw <- rp[method == "IVW" & grepl("r2=0.1$", set), .(acc, exposure = sub("\\|.*", "", set), rep_nsnp = nsnp, rep_b = b, rep_se = se, rep_p = p)]
wm <- rp[method == "WeightedMedian" & grepl("r2=0.1$", set), .(acc, exposure = sub("\\|.*", "", set), rep_wm_b = b, rep_wm_p = p)]
r1 <- rp[method == "IVW" & grepl("r2=0.001$", set), .(acc, exposure = sub("\\|.*", "", set), rep_b_r001 = b, rep_p_r001 = p)]
x <- merge(merge(merge(map, ivw, by = "acc"), wm, by = c("acc", "exposure")), r1, by = c("acc", "exposure"), all.x = TRUE)
x <- merge(x, fg, by = c("phenocode", "exposure"))
x[, `:=`(het_z = (fg_b - rep_b) / sqrt(fg_se^2 + rep_se^2))][, het_p := 2 * pnorm(-abs(het_z))]
w1 <- 1 / x$fg_se^2; w2 <- 1 / x$rep_se^2
x[, `:=`(meta_b = (fg_b * w1 + rep_b * w2) / (w1 + w2), meta_se = sqrt(1 / (w1 + w2)))][, meta_p := 2 * pnorm(-abs(meta_b / meta_se))]
x[, validated := fifelse(independence != "independent", "n/a (overlaps FinnGen/UKB)", fifelse(sign(rep_b) == sign(fg_b) & rep_p < 0.05, "supported", fifelse(sign(rep_b) == sign(fg_b), "same direction, not significant", "opposite direction")))]
fwrite(x[order(exposure, independence, disease)], file.path(od, "independent_validation", "replication_summary.tsv"), sep = "\t")
f <- function(b, se) sprintf("%.2f (%.2f-%.2f)", exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se))
for (ex in unique(x$exposure)) {
  cat("\n=====", ex, "=====\n")
  print(x[exposure == ex][order(independence, disease), .(disease, src = substr(source, 1, 12), FinnGen = f(fg_b, fg_se), Validation = f(rep_b, rep_se), rep_p = signif(rep_p, 2), het_p = signif(het_p, 2), Meta = f(meta_b, meta_se), validated)], row.names = FALSE)
}
