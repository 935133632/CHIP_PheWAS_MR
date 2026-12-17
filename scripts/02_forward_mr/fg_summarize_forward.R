suppressMessages(library(data.table))
od <- "data/outcomes/finngen_r13"
r <- rbindlist(lapply(list.files(file.path(od, "mr_forward"), full.names = TRUE), readRDS), fill = TRUE)
ep <- fread(file.path(od, "endpoints_analysis.tsv"))
r <- merge(r, ep[, .(phenocode, phenotype, category, type, num_cases)], by = "phenocode")
r[, `:=`(exposure = sub("[|].*", "", set), r2 = sub(".*r2=", "", set))]
fwrite(r, file.path(od, "forward_mr_all_methods.tsv"), sep = "\t")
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
fwrite(w, file.path(od, "forward_mr_primary_table.tsv"), sep = "\t")
cat("\n===== per exposure: tested / IVW nominal p<0.05 / FDR<0.05 / multi-method supported / also r2=0.001 consistent =====\n")
print(w[, .(tested = .N, nominal = sum(p_ivw < 0.05, na.rm = TRUE), FDR05 = sum(fdr_ivw < 0.05, na.rm = TRUE), supported = sum(supported, na.rm = TRUE), supported_and_r001 = sum(supported & robust_r001, na.rm = TRUE), median_IVs = median(nsnp, na.rm = TRUE)), by = exposure][order(exposure)])
lam <- w[, .(lambda_ivw = median(qchisq(p_ivw, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1), frac_Qp_lt_0.05 = mean(Q_p < 0.05, na.rm = TRUE)), by = exposure]; cat("\ngenomic-inflation-style lambda of IVW p-values across endpoints, and share with Q p<0.05:\n"); print(lam)
cat("\n===== top 30 for CHIP_inclusive by IVW p (OR per unit log-odds of CHIP) =====\n")
print(w[exposure == "CHIP_inclusive_EUR"][order(p_ivw)][1:30, .(phenotype = substr(phenotype, 1, 42), cases = num_cases, nsnp, OR = round(OR, 2), lo = round(OR_lo, 2), hi = round(OR_hi, 2), p = signif(p_ivw, 2), fdr = signif(fdr_ivw, 2), sup = supported, r001 = robust_r001)], row.names = FALSE)
cat("\n===== haematological / myeloid endpoints (positive-control check), CHIP_inclusive =====\n")
print(w[exposure == "CHIP_inclusive_EUR" & grepl("myelo|polycyth|thrombocyth|leuk|lymphom|anaemia|anemia|neutrop|cytopen|haemato|hemato", phenotype, ignore.case = TRUE)][order(p_ivw)][1:15, .(phenotype = substr(phenotype, 1, 48), cases = num_cases, nsnp, OR = round(OR, 2), p = signif(p_ivw, 2), fdr = signif(fdr_ivw, 2))], row.names = FALSE)
