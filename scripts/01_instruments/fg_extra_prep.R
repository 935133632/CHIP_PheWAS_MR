# Secondary exposures (exploratory): instrument sets + LD matrices for ASXL1, JAK2, PPM1D, SF3B1, SRSF2, TP53 and autosomal mCA (Kessler 2022, European), selected at P < 1e-5 because
# fewer than three variants reach P < 5e-8. Writes data/outcomes/finngen_r13/iv_sets_extra.rds and iv_positions_extra.rds (separate from the main iv_sets.rds).
suppressMessages(library(data.table))
od <- "data/outcomes/finngen_r13"; kd <- "data/kessler2022/iv"
PLINK <- Sys.getenv("PLINK", "plink"); REF <- "data/reference/1kg.v3/EUR"
trs <- c("ASXL1_EUR", "JAK2_EUR", "PPM1D_EUR", "SF3B1_EUR", "SRSF2_EUR", "TP53_EUR", "mCAaut_EUR"); thr <- "p1e-05"
sets <- list(); Rl <- list()
for (tr in trs) for (r2 in c("0.1", "0.001")) {
  d <- fread(file.path(kd, sprintf("IV_%s_%s_r2%s.tsv", tr, thr, r2)))
  d <- d[!duplicated(rsid), .(rsid, chr = chromosome, pos = base_pair_location, ea = effect_allele, nea = other_allele, eaf, beta, se, p = p_value, ncase = num_cases, nctrl = num_controls)]
  nm <- sprintf("%s|r2=%s", tr, r2); sets[[nm]] <- d
  if (r2 == "0.1") {
    f <- file.path(od, sprintf("ldx_%s", tr)); writeLines(d$rsid, paste0(f, ".snps"))
    system2(PLINK, c("--bfile", REF, "--extract", paste0(f, ".snps"), "--r", "square", "--make-just-bim", "--out", f), stdout = FALSE, stderr = FALSE)
    bim <- fread(paste0(f, ".bim"), col.names = c("chr", "rsid", "cm", "pos", "a1", "a2")); L <- as.matrix(fread(paste0(f, ".ld"), header = FALSE))
    i <- match(bim$rsid, d$rsid); s <- ifelse(bim$a1 == d$ea[i], 1, ifelse(bim$a1 == d$nea[i], -1, NA)); L <- L * outer(s, s)
    R <- diag(nrow(d)); dimnames(R) <- list(d$rsid, d$rsid); R[bim$rsid, bim$rsid] <- L; R[is.na(R)] <- 0; diag(R) <- 1
    Rl[[nm]] <- R
  }
  f1 <- (d$beta / d$se)^2
  cat(sprintf("%s: %d IVs | single-variant F: median %.1f, min %.1f | min P %.1e\n", nm, nrow(d), median(f1), min(f1), min(d$p)))
}
saveRDS(list(sets = sets, R = Rl), file.path(od, "iv_sets_extra.rds"))
ivs <- unique(rbindlist(lapply(sets, function(d) d[, .(chr, pos)])))[order(chr, pos)]; saveRDS(ivs, file.path(od, "iv_positions_extra.rds"))
cat("positions to read:", nrow(ivs), "\n")
