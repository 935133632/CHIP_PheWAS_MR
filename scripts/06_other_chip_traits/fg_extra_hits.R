suppressMessages(library(data.table))
w <- fread("data/outcomes/finngen_r13/forward_mr_primary_table_extra.tsv")
setnames(w, c("b_MR-cML", "p_MR-cML", "b_MR-RAPS", "p_MR-RAPS", "p_MR-Egger", "x_MR-Egger"), c("b_cML", "p_cML", "b_RAPS", "p_RAPS", "p_Egger", "egger_int_p"), skip_absent = TRUE)
d <- function(x, ref) sign(x) == sign(ref)
w[, sup_n := (p_WeightedMedian < 0.05 & d(b_WeightedMedian, b_ivw)) + (p_cML < 0.05 & d(b_cML, b_ivw)) + (p_RAPS < 0.05 & d(b_RAPS, b_ivw)) + (p_WeightedMode < 0.05 & d(b_WeightedMode, b_ivw)) + (p_ConMix < 0.05 & d(b_ConMix, b_ivw))]
w[, dir_all := d(b_WeightedMedian, b_ivw) & d(b_cML, b_ivw) & d(b_RAPS, b_ivw) & d(b_WeightedMode, b_ivw)]
w[, `:=`(L1 = fdr_ivw < 0.05,
         L2 = fdr_ivw < 0.05 & sup_n >= 1 & dir_all,
         L3 = fdr_ivw < 0.05 & sup_n >= 2 & dir_all,
         L4 = fdr_ivw < 0.05 & sup_n >= 2 & dir_all & robust_r001)]
cat("Hit levels per exposure (L1 IVW FDR<0.05; L2 + >=1 other method p<0.05 and same direction in WM/cML/RAPS/mode; L3 + >=2 other methods; L4 = L3 + r2=0.001 consistent):\n")
print(w[, .(tested = .N, L1 = sum(L1, na.rm = TRUE), L2 = sum(L2, na.rm = TRUE), L3 = sum(L3, na.rm = TRUE), L4 = sum(L4, na.rm = TRUE)), by = exposure][order(exposure)])
x <- w[exposure == "CHIP_inclusive_EUR" & L4 == TRUE]; cat("\nCHIP_inclusive L4 hits:", nrow(x), "| risk-increasing:", sum(x$b_ivw > 0), "| protective:", sum(x$b_ivw < 0), "\n")
x[, cat1 := sub(" [(].*", "", category)]; cat("\nL4 hits by FinnGen category:\n"); print(x[, .N, by = cat1][order(-N)], nrows = 30)
cat("\nL4 protective (OR<1):\n"); print(x[b_ivw < 0][order(p_ivw), .(phenotype = substr(phenotype, 1, 44), cases = num_cases, OR = round(OR, 2), p = signif(p_ivw, 2))], row.names = FALSE)
cat("\nIn L1 but NOT L4 (CHIP_inclusive): count", sum(w$exposure == "CHIP_inclusive_EUR" & w$L1 & !w$L4, na.rm = TRUE), "\n")
fwrite(w, "data/outcomes/finngen_r13/forward_mr_hits_levels_extra.tsv", sep = "\t")
