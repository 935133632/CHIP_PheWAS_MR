# Summary of reverse MR (FinnGen endpoint -> secondary CHIP-related traits: ASXL1, JAK2, PPM1D, SF3B1, SRSF2, TP53, autosomal mCA). Output: reverse_mr_primary_table_extra.tsv
suppressMessages(library(data.table))
od <- "data/outcomes/finngen_r13"
r <- rbindlist(lapply(list.files(file.path(od, "mr_reverse_extra"), full.names = TRUE), readRDS), fill = TRUE)
ep <- fread(file.path(od, "endpoints_analysis.tsv"))[, .(phenocode, phenotype, category, type, num_cases)]
r <- merge(r, ep, by = "phenocode"); fwrite(r, file.path(od, "reverse_mr_all_methods_extra.tsv"), sep = "\t")
p6 <- r[thr == 1e-6 & method == "IVW", .(phenocode, outcome, phenotype, category, num_cases, nsnp, b_ivw = b, se_ivw = se, p_ivw = p)]
p6[, fdr_ivw := p.adjust(p_ivw, "BH"), by = outcome]
p6[, OR := exp(b_ivw)]
fwrite(p6, file.path(od, "reverse_mr_primary_table_extra.tsv"), sep = "\t")
cat("rows (IVW, P<1e-6 instruments):", nrow(p6), " endpoints:", uniqueN(p6$phenocode), "\n")
print(p6[, .(analysed = .N, nominal_p05 = sum(p_ivw < 0.05), FDR05 = sum(fdr_ivw < 0.05), lambda = round(median(qchisq(p_ivw, 1, lower.tail = FALSE)) / qchisq(0.5, 1), 2), median_nsnp = median(nsnp)), by = outcome][order(outcome)])
cat("\nFDR < 0.05 reverse associations:\n")
print(p6[fdr_ivw < 0.05][order(p_ivw), .(outcome, phenotype = substr(phenotype, 1, 44), cases = num_cases, nsnp, OR = round(OR, 2), p = signif(p_ivw, 2), fdr = signif(fdr_ivw, 2))], nrows = 40)
