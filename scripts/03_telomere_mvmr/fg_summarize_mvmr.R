suppressMessages(library(data.table))
od <- "data/outcomes/finngen_r13"
r <- fread(file.path(od, "mvmr_tl_hits.tsv"))
cat("pairs:", nrow(r), "| with MVMR result:", sum(!is.na(r$b_chip_mv)), "| too few instruments:", sum(r$note == "too few instruments", na.rm = TRUE), "\n")
cat("median instruments:", median(r$n_iv, na.rm = TRUE), "| median conditional F (CHIP, TL):", round(median(r$condF_chip, na.rm = TRUE), 1), round(median(r$condF_tl, na.rm = TRUE), 1), "\n")
cat("\n== per exposure: pairs | CHIP effect remains (P<0.05, same direction) after TL adjustment | median ratio adjusted/univariable | TL P<0.05 | conditional F of CHIP <10 ==\n")
print(r[!is.na(b_chip_mv), .(pairs = .N, remain = sum(tl_adjusted_ok), median_ratio = round(median(ratio_mv_uv), 2), TL_sig = sum(p_tl_mv < 0.05), condF_lt10 = sum(condF_chip < 10)), by = exposure])
cat("\n== CHIP_inclusive: pairs where the CHIP effect does NOT remain after TL adjustment ==\n")
print(r[exposure == "CHIP_inclusive_EUR" & !tl_adjusted_ok & !is.na(b_chip_mv)][order(p_main), .(phenotype = substr(phenotype, 1, 40), cases = num_cases, OR_main = round(exp(b_main), 2), OR_TLadj = round(exp(b_chip_mv), 2), p_TLadj = signif(p_chip_mv, 2), TL_OR = round(exp(b_tl_mv), 2), TL_p = signif(p_tl_mv, 2))], row.names = FALSE)
cat("\n== CHIP_inclusive: key endpoints (OR main vs TL-adjusted) ==\n")
k <- r[exposure == "CHIP_inclusive_EUR" & grepl("thrombocyth|Polycyth|Myeloprolif|Acute myeloid|Myelodys|Liquid|glioblastoma|pulmonary fibrosis|Interstitial|Hyperplasia of prostate|Malignant neoplasm of skin|Basal cell|melanoma, incl|Leiomyoma|Atrial", phenotype, ignore.case = TRUE)]
print(k[order(p_main), .(phenotype = substr(phenotype, 1, 38), OR_main = round(exp(b_main), 2), OR_uv = round(exp(b_chip_uv), 2), OR_TLadj = round(exp(b_chip_mv), 2), p_TLadj = signif(p_chip_mv, 2), TL_OR = round(exp(b_tl_mv), 2), TL_p = signif(p_tl_mv, 2), condF = round(condF_chip, 1))], row.names = FALSE)
cat("\n== TL itself significant after adjusting for CHIP (CHIP_inclusive) ==\n")
print(r[exposure == "CHIP_inclusive_EUR" & p_tl_mv < 0.05][order(p_tl_mv), .(phenotype = substr(phenotype, 1, 40), TL_OR_per_SD = round(exp(b_tl_mv), 2), TL_p = signif(p_tl_mv, 2), OR_TLadj = round(exp(b_chip_mv), 2), p_TLadj = signif(p_chip_mv, 2))], row.names = FALSE)
