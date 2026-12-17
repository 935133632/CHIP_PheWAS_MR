suppressMessages(library(data.table))
od <- "data/outcomes/finngen_r13"
r <- rbindlist(lapply(list.files(file.path(od, "mr_forward_extra"), full.names = TRUE), readRDS), fill = TRUE)
ep <- fread(file.path(od, "endpoints_analysis.tsv"))
r <- merge(r, ep[, .(phenocode, phenotype, category, type, num_cases)], by = "phenocode")
r[, `:=`(exposure = sub("[|].*", "", set), r2 = sub(".*r2=", "", set))]
fwrite(r, file.path(od, "forward_mr_all_methods_extra.tsv"), sep = "\t")
cat("rows:", nrow(r), "| endpoints:", uniqueN(r$phenocode), "\n")
cat("\nIVs matched per set (IVW row), median [min-max]:\n"); print(r[method == "IVW", .(median = median(nsnp), min = min(nsnp), max = max(nsnp), n_set = n_set[1]), by = set][order(set)])
# ---- primary table (r2 = 0.1) ------------------------------------------------------------------------------------
p1 <- r[r2 == "0.1" & type == "binary"]
g <- function(m, col) p1[method == m, .(phenocode, exposure, v = get(col))]
w <- p1[method == "IVW", .(phenocode, phenotype, category, num_cases, exposure, nsnp, b_ivw = b, se_ivw = se, p_ivw = p, Q_p = extra)]
for (m in c("WeightedMedian", "MR-cML", "MR-RAPS", "WeightedMode", "ConMix", "MR-Egger")) {
  x <- p1[method == m, .(phenocode, exposure, b, p, extra)]; setnames(x, c("b", "p", "extra"), paste0(c("b_", "p_", "x_"), m)); w <- merge(w, x, by = c("phenocode", "exposure"), all.x = TRUE)
}
w[, fdr_ivw := p.adjust(p_ivw, "BH"), by = exposure]
# robustness set r2 = 0.001
rb <- r[r2 == "0.001" & method == "IVW", .(phenocode, exposure, nsnp_r001 = nsnp, b_r001 = b, p_r001 = p)]; w <- merge(w, rb, by = c("phenocode", "exposure"), all.x = TRUE)
sg <- function(x) sign(x)
w[, supported := fdr_ivw < 0.05 & (p_WeightedMedian < 0.05 | `p_MR-cML` < 0.05) & sg(b_ivw) == sg(b_WeightedMedian) & sg(b_ivw) == sg(`b_MR-cML`) & sg(b_ivw) == sg(b_MR_RAPS <- `b_MR-RAPS`)]
w[, robust_r001 := p_r001 < 0.05 & sg(b_r001) == sg(b_ivw)]
w[, `:=`(OR = exp(b_ivw), OR_lo = exp(b_ivw - 1.96 * se_ivw), OR_hi = exp(b_ivw + 1.96 * se_ivw))]
fwrite(w, file.path(od, "forward_mr_primary_table_extra.tsv"), sep = "\t")
cat("\n===== per exposure: tested / IVW nominal p<0.05 / FDR<0.05 / multi-method supported / also r2=0.001 consistent =====\n")
print(w[, .(tested = .N, nominal = sum(p_ivw < 0.05, na.rm = TRUE), FDR05 = sum(fdr_ivw < 0.05, na.rm = TRUE), supported = sum(supported, na.rm = TRUE), supported_and_r001 = sum(supported & robust_r001, na.rm = TRUE), median_IVs = median(nsnp, na.rm = TRUE)), by = exposure][order(exposure)])
lam <- w[, .(lambda_ivw = median(qchisq(p_ivw, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1), frac_Qp_lt_0.05 = mean(Q_p < 0.05, na.rm = TRUE)), by = exposure]; cat("\ngenomic-inflation-style lambda of IVW p-values across endpoints, and share with Q p<0.05:\n"); print(lam)
