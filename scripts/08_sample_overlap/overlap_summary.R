suppressMessages(library(data.table))
od <- "data/outcomes/overlap_methods"
# combined (meta-analysed) outcome GWAS: COMB_* ; consortium GWAS that already contain FinnGen, UK Biobank and MVP: AF, CLL, MGUS, stroke
keep <- c(list.files(file.path(od, "results"), pattern = "^COMB_", full.names = TRUE),
          file.path(od, "results", c("GCST90624412_Atrial_fibrillation.tsv", "GCST90624738_CLL.tsv", "GCST90624745_MGUS.tsv", "GCST90104539_Stroke_any.tsv", "GCST90104540_Ischaemic_stroke.tsv")))
x <- rbindlist(lapply(keep, fread), fill = TRUE)
ml <- x[method == "MRlap"]
a5 <- x[method == "MR-APSS (IV P<5e-05)"]; a8 <- x[method == "MR-APSS (IV P<5e-08)"]
o <- ml[, .(ov_outcome = outcome, ov_accession = accession, ov_n_iv_mrlap = n_iv, ov_OR_observed = round(exp(b_observed), 3), ov_p_observed = signif(p_observed, 3),
            ov_OR_corrected = round(exp(b_corrected), 3), ov_OR_corrected_lo = round(exp(b_corrected - 1.96 * se_corrected), 3), ov_OR_corrected_hi = round(exp(b_corrected + 1.96 * se_corrected), 3),
            ov_p_corrected = signif(p_corrected, 3), ov_ratio = round(b_corrected / b_observed, 2), ov_ldsc_intercept = round(ldsc_cross_intercept, 4), ov_ldsc_intercept_se = round(ldsc_cross_intercept_se, 4))]
o <- merge(o, a5[, .(ov_outcome = outcome, ov_apss5_n_iv = n_iv, ov_apss5_beta = round(b_corrected, 3), ov_apss5_p = signif(p_corrected, 3))], by = "ov_outcome")
o <- merge(o, a8[, .(ov_outcome = outcome, ov_apss8_n_iv = n_iv, ov_apss8_beta = round(b_corrected, 3), ov_apss8_p = signif(p_corrected, 3))], by = "ov_outcome")
o[, ov_same_direction := sign(log(ov_OR_observed)) == sign(log(ov_OR_corrected)) & sign(ov_apss8_beta) == sign(log(ov_OR_observed))]
fwrite(o, file.path(od, "overlap_summary.tsv"), sep = "\t")
print(o[order(ov_p_corrected), .(ov_outcome, ov_OR_observed, ov_OR_corrected, ov_p_corrected, ov_ratio, ov_ldsc_intercept, ov_apss5_p, ov_apss8_p, ov_same_direction)])
cat("max |ratio-1|:", max(abs(o$ov_ratio - 1)), " range intercept:", range(o$ov_ldsc_intercept), "\n")
cat("MRlap P<0.05:", o[ov_p_corrected < .05, .N], " of which APSS8<0.05:", o[ov_p_corrected < .05 & ov_apss8_p < .05, .N], " APSS5<0.05:", o[ov_p_corrected < .05 & ov_apss5_p < .05, .N], " either:", o[ov_p_corrected < .05 & (ov_apss8_p < .05 | ov_apss5_p < .05), .N], "\n")
cat("observed P<0.05:", o[ov_p_observed < .05, .N], " corrected:", o[ov_p_corrected < .05, .N], "\n")
