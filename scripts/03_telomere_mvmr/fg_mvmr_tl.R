# MVMR (CHIP + leukocyte telomere length) -> FinnGen endpoints, for the L4 forward hits of CHIP_inclusive and DNMT3A.
suppressMessages({library(data.table); library(MVMR); library(TwoSampleMR)})
od <- "data/outcomes/finngen_r13"; ex <- "data/telomere_mvmr"
pos <- readRDS(file.path(od, "mvmr_iv_positions.rds"))
hits <- fread(file.path(od, "hits_followup_merged.tsv"))[exposure %in% c("CHIP_inclusive_EUR", "DNMT3A_EUR"), .(phenocode, exposure, phenotype, num_cases, b_ivw, se_ivw, p_ivw)]
sets <- list(CHIP_inclusive_EUR = fread(file.path(ex, "mvmr_CHIP_TL_snps.tsv"), select = c("rsid", "ea", "nea", "eaf", "beta", "se", "b_tl", "se_tl")),
             DNMT3A_EUR = fread(file.path(ex, "mvmr_DNMT3A_TL_snps.tsv"), select = c("rsid", "ea", "nea", "eaf", "beta", "se", "b_tl", "se_tl")))
pal <- function(a, b) (a %in% c("A", "T") & b %in% c("A", "T")) | (a %in% c("C", "G") & b %in% c("C", "G"))
res <- list()
for (i in seq_len(nrow(hits))) {
  code <- hits$phenocode[i]; exn <- hits$exposure[i]; sc <- readRDS(file.path(od, "scan_tl", paste0(code, ".rds")))
  s <- merge(sets[[exn]], pos, by = "rsid"); s[, chr := as.character(chr)]
  if (nrow(sc) == 0) next
  sc[, chr := as.character(chr)]
  m <- merge(s, sc, by = c("chr", "pos"), suffixes = c("", ".o"), allow.cartesian = TRUE)
  m <- m[(ea == alt & nea == ref) | (ea == ref & nea == alt)][!duplicated(rsid)]
  m[, by := ifelse(ea == alt, beta.o, -beta.o)]
  m <- m[is.finite(by) & se.o > 0 & is.finite(b_tl) & is.finite(se_tl) & !(pal(ea, nea) & abs(eaf - 0.5) < 0.08)]
  if (nrow(m) < 20) { res[[i]] <- data.table(phenocode = code, exposure = exn, n_iv = nrow(m), note = "too few instruments"); next }
  rin <- format_mvmr(BXGs = cbind(m$beta, m$b_tl), BYG = m$by, seBXGs = cbind(m$se, m$se_tl), seBYG = m$se.o, RSID = m$rsid)
  fs <- suppressWarnings(strength_mvmr(rin, gencov = 0)); pl <- suppressWarnings(pleiotropy_mvmr(rin, gencov = 0)); iv <- suppressWarnings(ivw_mvmr(rin))
  uv <- TwoSampleMR::mr_ivw(m$beta, m$by, m$se, m$se.o); ut <- TwoSampleMR::mr_ivw(m$b_tl, m$by, m$se_tl, m$se.o)
  res[[i]] <- data.table(phenocode = code, exposure = exn, n_iv = nrow(m),
    b_chip_mv = iv[1, 1], se_chip_mv = iv[1, 2], p_chip_mv = iv[1, 4], b_tl_mv = iv[2, 1], se_tl_mv = iv[2, 2], p_tl_mv = iv[2, 4],
    b_chip_uv = uv$b, p_chip_uv = uv$pval, b_tl_uv = ut$b, p_tl_uv = ut$pval, condF_chip = fs$exposure1[1], condF_tl = fs$exposure2[1], Qp_pleio = pl$Qpval, note = "")
}
r <- rbindlist(res, fill = TRUE); r <- merge(r, hits[, .(phenocode, exposure, phenotype, num_cases, b_main = b_ivw, p_main = p_ivw)], by = c("phenocode", "exposure"))
r[, ratio_mv_uv := b_chip_mv / b_chip_uv]
r[, tl_adjusted_ok := !is.na(p_chip_mv) & p_chip_mv < 0.05 & sign(b_chip_mv) == sign(b_main)]
fwrite(r, file.path(od, "mvmr_tl_hits.tsv"), sep = "\t")
cat("pairs:", nrow(r), "| with MVMR result:", sum(!is.na(r$b_chip_mv)), "\n")
cat("median instruments:", median(r$n_iv, na.rm = TRUE), "| median conditional F (CHIP, TL):", round(median(r$condF_chip, na.rm = TRUE), 1), round(median(r$condF_tl, na.rm = TRUE), 1), "\n")
cat("\n== per exposure: pairs | CHIP effect remains P<0.05 & same direction after TL adjustment | median ratio (adjusted/univariable) | TL itself P<0.05 ==\n")
print(r[!is.na(b_chip_mv), .(pairs = .N, remain = sum(tl_adjusted_ok), median_ratio = round(median(ratio_mv_uv), 2), TL_sig = sum(p_tl_mv < 0.05), cond_F_chip_lt10 = sum(condF_chip < 10)), by = exposure])
cat("\n== CHIP_inclusive pairs where the CHIP effect does NOT remain after TL adjustment ==\n")
print(r[exposure == "CHIP_inclusive_EUR" & !tl_adjusted_ok & !is.na(b_chip_mv)][order(p_main), .(phenotype = substr(phenotype, 1, 40), cases = num_cases, OR_main = round(exp(b_main), 2), OR_TLadj = round(exp(b_chip_mv), 2), p_TLadj = signif(p_chip_mv, 2), TL_OR = round(exp(b_tl_mv), 2), TL_p = signif(p_tl_mv, 2))], row.names = FALSE)
cat("\n== largest changes: ratio adjusted/univariable below 0.7 or above 1.3 (CHIP_inclusive) ==\n")
print(r[exposure == "CHIP_inclusive_EUR" & !is.na(ratio_mv_uv) & (ratio_mv_uv < 0.7 | ratio_mv_uv > 1.3)][order(ratio_mv_uv), .(phenotype = substr(phenotype, 1, 40), ratio = round(ratio_mv_uv, 2), OR_uv = round(exp(b_chip_uv), 2), OR_TLadj = round(exp(b_chip_mv), 2), p_TLadj = signif(p_chip_mv, 2))], row.names = FALSE)
