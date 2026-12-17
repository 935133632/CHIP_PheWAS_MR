suppressMessages(library(data.table))
od <- "data/outcomes/finngen_r13"
r <- rbindlist(lapply(list.files(file.path(od, "mr_reverse"), full.names = TRUE), readRDS), fill = TRUE)
ep <- fread(file.path(od, "endpoints_analysis.tsv"))[, .(phenocode, phenotype, category, type, num_cases)]
r <- merge(r, ep, by = "phenocode"); fwrite(r, file.path(od, "reverse_mr_all_methods.tsv"), sep = "\t")
cat("rows:", nrow(r), "| endpoints:", uniqueN(r$phenocode), "\n")
cat("\nInstruments used per analysis (IVW rows), median [min-max]:\n")
print(r[method == "IVW", .(median = median(nsnp), min = min(nsnp), max = max(nsnp), analyses = .N), by = .(thr, outcome)][order(thr, outcome)])

wide <- function(thr_) {
  d <- r[thr == thr_ & type == "binary"]
  w <- d[method == "IVW", .(phenocode, phenotype, category, num_cases, outcome, nsnp, b_ivw = b, se_ivw = se, p_ivw = p, Q_p = extra)]
  for (m in c("WeightedMedian", "MR-cML", "MR-RAPS", "WeightedMode", "ConMix")) {
    x <- d[method == m, .(phenocode, outcome, b, p)]; setnames(x, c("b", "p"), paste0(c("b_", "p_"), m)); w <- merge(w, x, by = c("phenocode", "outcome"), all.x = TRUE)
  }
  w
}
p6 <- wide(1e-6); p8 <- wide(5e-8)
p6[, fdr_ivw := p.adjust(p_ivw, "BH"), by = outcome]
sg <- function(x, ref) sign(x) == sign(ref)
p6[, sup_n := (`p_WeightedMedian` < 0.05 & sg(`b_WeightedMedian`, b_ivw)) + (`p_MR-cML` < 0.05 & sg(`b_MR-cML`, b_ivw)) + (`p_MR-RAPS` < 0.05 & sg(`b_MR-RAPS`, b_ivw)) + (`p_WeightedMode` < 0.05 & sg(`b_WeightedMode`, b_ivw)) + (`p_ConMix` < 0.05 & sg(`b_ConMix`, b_ivw))]
p6[, dir_all := sg(`b_WeightedMedian`, b_ivw) & sg(`b_MR-cML`, b_ivw) & sg(`b_MR-RAPS`, b_ivw) & sg(`b_WeightedMode`, b_ivw)]
rb <- p8[, .(phenocode, outcome, nsnp_5e8 = nsnp, b_5e8 = b_ivw, p_5e8 = p_ivw)]
p6 <- merge(p6, rb, by = c("phenocode", "outcome"), all.x = TRUE)
p6[, `:=`(R1 = fdr_ivw < 0.05, R2 = fdr_ivw < 0.05 & sup_n >= 1 & dir_all, R3 = fdr_ivw < 0.05 & sup_n >= 2 & dir_all)]
p6[, R4 := R3 & !is.na(p_5e8) & p_5e8 < 0.05 & sg(b_5e8, b_ivw)]
p6[, OR_chip := exp(b_ivw)]
fwrite(p6, file.path(od, "reverse_mr_primary_table.tsv"), sep = "\t")

cat("\n===== reverse MR (disease -> CHIP), primary P<1e-6 instruments: analysed / IVW nominal p<0.05 / R1 FDR<0.05 / R2 / R3 / R4 (R3 + P<5e-8 instruments consistent) =====\n")
print(p6[, .(analysed = .N, nominal = sum(p_ivw < 0.05, na.rm = TRUE), R1 = sum(R1, na.rm = TRUE), R2 = sum(R2, na.rm = TRUE), R3 = sum(R3, na.rm = TRUE), R4 = sum(R4, na.rm = TRUE), median_IVs = median(nsnp)), by = outcome][order(outcome)])
lam <- p6[, .(lambda = median(qchisq(p_ivw, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1), frac_Qp_lt_0.05 = mean(Q_p < 0.05, na.rm = TRUE)), by = outcome]; cat("\ninflation-style lambda of IVW p-values and share with Q p<0.05:\n"); print(lam)

x <- p6[outcome == "CHIP" & R1 == TRUE][order(p_ivw)]
cat("\n===== reverse R1 hits for CHIP total:", nrow(x), "(disease raises CHIP:", sum(x$b_ivw > 0), ", lowers:", sum(x$b_ivw < 0), ") =====\n")
print(x[, .(phenotype = substr(phenotype, 1, 42), cases = num_cases, nsnp, OR_chip_per_logodds = round(OR_chip, 2), p = signif(p_ivw, 2), fdr = signif(fdr_ivw, 2), sup_n, R4)], row.names = FALSE, nrows = 60)

f <- fread(file.path(od, "forward_mr_hits_levels.tsv"))[exposure == "CHIP_inclusive_EUR", .(phenocode, b_fwd = b_ivw, p_fwd = p_ivw, fdr_fwd = fdr_ivw, L4)]
b <- merge(p6[outcome == "CHIP"], f, by = "phenocode")
cat("\nendpoints analysed in both directions (CHIP total):", nrow(b), "\n")
cat("forward FDR<0.05 & reverse FDR<0.05 (bidirectional):", sum(b$fdr_fwd < 0.05 & b$fdr_ivw < 0.05, na.rm = TRUE), "\n")
cat("reverse FDR<0.05 only (forward not significant):", sum(b$fdr_ivw < 0.05 & b$fdr_fwd >= 0.05, na.rm = TRUE), "\n")
cat("forward FDR<0.05 only (reverse not significant, among endpoints analysable in reverse):", sum(b$fdr_fwd < 0.05 & b$fdr_ivw >= 0.05, na.rm = TRUE), "\n")
cat("\n== bidirectional (both FDR<0.05) ==\n"); print(b[fdr_fwd < 0.05 & fdr_ivw < 0.05][order(p_fwd), .(phenotype = substr(phenotype, 1, 40), cases = num_cases, fwd_OR = round(exp(b_fwd), 2), fwd_p = signif(p_fwd, 2), rev_OR = round(OR_chip, 2), rev_p = signif(p_ivw, 2), nsnp_rev = nsnp)], row.names = FALSE)
cat("\n== reverse-only hits (reverse FDR<0.05, forward not) ==\n"); print(b[fdr_ivw < 0.05 & fdr_fwd >= 0.05][order(p_ivw)][1:25, .(phenotype = substr(phenotype, 1, 40), cases = num_cases, rev_OR = round(OR_chip, 2), rev_p = signif(p_ivw, 2), fdr_rev = signif(fdr_ivw, 2), fwd_OR = round(exp(b_fwd), 2), fwd_p = signif(p_fwd, 2), nsnp_rev = nsnp, sup_n)], row.names = FALSE)
