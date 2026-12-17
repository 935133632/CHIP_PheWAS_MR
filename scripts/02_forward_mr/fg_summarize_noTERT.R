suppressMessages(library(data.table))
od <- "data/outcomes/finngen_r13"
w <- fread(file.path(od, "forward_mr_primary_table.tsv")); nt <- fread(file.path(od, "forward_mr_noTERT.tsv"))
nt[, exposure := sub("[|].*", "", set)]
a <- nt[method == "IVW", .(phenocode, exposure, nsnp_nT = nsnp, b_nT = b, se_nT = se, p_nT = p)]
b <- nt[method == "WeightedMedian", .(phenocode, exposure, b_wm_nT = b, p_wm_nT = p)]
cc <- nt[method == "MR-cML", .(phenocode, exposure, b_cml_nT = b, p_cml_nT = p)]
w <- Reduce(function(x, y) merge(x, y, by = c("phenocode", "exposure"), all.x = TRUE), list(w, a, b, cc))
w[, fdr_nT := p.adjust(p_nT, "BH"), by = exposure]
w[, `:=`(OR_nT = exp(b_nT), same_dir_nT = sign(b_nT) == sign(b_ivw))]
w[, class := fifelse(fdr_ivw >= 0.05, "not significant",
              fifelse(fdr_nT < 0.05 & same_dir_nT, "survives TERT removal (FDR<0.05)",
              fifelse(p_nT < 0.05 & same_dir_nT, "attenuated, nominal p<0.05 without TERT", "lost without TERT region")))]
fwrite(w, file.path(od, "forward_mr_primary_table_with_noTERT.tsv"), sep = "\t")
cat("===== among IVW FDR<0.05 endpoints: effect of removing the TERT region =====\n")
print(dcast(w[fdr_ivw < 0.05, .N, by = .(exposure, class)], exposure ~ class, value.var = "N", fill = 0))
cat("\nmedian ratio of effect without TERT / with TERT (log-OR), among FDR hits:\n"); print(w[fdr_ivw < 0.05, .(n = .N, median_ratio = round(median(b_nT / b_ivw, na.rm = TRUE), 2)), by = exposure])
x <- w[exposure == "CHIP_inclusive_EUR" & fdr_ivw < 0.05][order(p_ivw)]
cat("\n===== CHIP_inclusive FDR hits: OR with all IVs vs without the TERT region =====\n")
print(x[, .(phenotype = substr(phenotype, 1, 40), cases = num_cases, OR = round(OR, 2), p = signif(p_ivw, 2), OR_noTERT = round(OR_nT, 2), p_noTERT = signif(p_nT, 2), fdr_noTERT = signif(fdr_nT, 2), class = substr(class, 1, 12))], row.names = FALSE, nrows = 100)
