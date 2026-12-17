suppressMessages(library(data.table))
od <- "data/outcomes/finngen_r13"
f <- fread(file.path(od, "hits_followup.tsv")); w <- fread(file.path(od, "forward_mr_hits_levels.tsv"))
x <- merge(w[L4 == TRUE, .(phenocode, exposure, phenotype, category, num_cases, nsnp_ivw = nsnp, b_ivw, se_ivw, p_ivw, fdr_ivw)], f[, !c("nsnp", "ivw_b", "ivw_p")], by = c("phenocode", "exposure"))
x[, `:=`(OR = exp(b_ivw), lo = exp(b_ivw - 1.96 * se_ivw), hi = exp(b_ivw + 1.96 * se_ivw))]
x[, presso_ok := (presso_raw_p < 0.05 & sign(presso_raw_b) == sign(b_ivw)) | (!is.na(presso_corr_p) & presso_corr_p < 0.05 & sign(presso_corr_b) == sign(b_ivw))]
x[, radial_ok := fifelse(radial_n_outliers == 0 | is.na(radial_n_outliers), radial_p < 0.05, !is.na(radial_cleaned_p) & radial_cleaned_p < 0.05 & sign(radial_cleaned_b) == sign(b_ivw))]
x[, loo_ok := loo_sign_flip == FALSE & loo_max_p < 0.05]
x[, L5 := presso_ok & radial_ok & loo_ok]
x[, pleio_global := presso_global_p < 0.05]
fwrite(x, file.path(od, "hits_followup_merged.tsv"), sep = "\t")
cat("===== per exposure: L4 pairs | MR-PRESSO ok | Radial ok | leave-one-out ok (no sign flip, all p<0.05) | all three (L5) =====\n")
print(x[, .(L4 = .N, presso_ok = sum(presso_ok, na.rm = TRUE), radial_ok = sum(radial_ok, na.rm = TRUE), loo_ok = sum(loo_ok, na.rm = TRUE), L5 = sum(L5, na.rm = TRUE), PRESSO_global_sig = sum(pleio_global, na.rm = TRUE)), by = exposure][order(exposure)])
cat("\nLOO failures: sign flip =", sum(x$loo_sign_flip, na.rm = TRUE), "| max p >= 0.05 =", sum(x$loo_max_p >= 0.05, na.rm = TRUE), "\n")
cat("most frequent most-influential SNP:\n"); print(x[, .N, by = loo_most_influential][order(-N)][1:5])
y <- x[exposure == "CHIP_inclusive_EUR" & L5 == TRUE][order(p_ivw)]
cat("\n===== CHIP_inclusive L5 =====", nrow(y), "(risk-increasing", sum(y$b_ivw > 0), ", protective", sum(y$b_ivw < 0), ")\n")
print(y[, .(phenotype = substr(phenotype, 1, 38), cases = num_cases, OR = round(OR, 2), lo = round(lo, 2), hi = round(hi, 2), p = signif(p_ivw, 2), presso_glob = signif(presso_global_p, 2), n_out_radial = radial_n_outliers)], row.names = FALSE, nrows = 80)
z <- x[exposure == "CHIP_inclusive_EUR" & L5 == FALSE]; cat("\nCHIP_inclusive L4 but NOT L5:", nrow(z), "\n"); print(z[, .(phenotype = substr(phenotype, 1, 36), OR = round(OR, 2), p = signif(p_ivw, 2), presso_ok, radial_ok, loo_ok)], row.names = FALSE, nrows = 30)
