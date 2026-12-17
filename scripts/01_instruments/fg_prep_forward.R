# Prepare forward-MR inputs: exposure IV sets (+ LD matrices for r2=0.1 sets) and the analysable FinnGen endpoint list.
suppressMessages(library(data.table))
od <- "data/outcomes/finngen_r13"; kd <- "data/kessler2022/iv"
PLINK <- Sys.getenv("PLINK", "plink"); REF <- "data/reference/1kg.v3/EUR"
trs <- c("CHIP_inclusive_EUR", "CHIP_exclusive_EUR", "DNMT3A_EUR", "TET2_EUR")
sets <- list(); Rl <- list()
for (tr in trs) for (r2 in c("0.1", "0.001")) {
  d <- fread(file.path(kd, sprintf("IV_%s_p5e-08_r2%s.tsv", tr, r2)))
  d <- d[!duplicated(rsid), .(rsid, chr = chromosome, pos = base_pair_location, ea = effect_allele, nea = other_allele, eaf, beta, se, p = p_value, ncase = num_cases, nctrl = num_controls)]
  nm <- sprintf("%s|r2=%s", tr, r2); sets[[nm]] <- d
  if (r2 == "0.1") {
    f <- file.path(od, sprintf("ld_%s", tr)); writeLines(d$rsid, paste0(f, ".snps"))
    system2(PLINK, c("--bfile", REF, "--extract", paste0(f, ".snps"), "--r", "square", "--make-just-bim", "--out", f), stdout = FALSE, stderr = FALSE)
    bim <- fread(paste0(f, ".bim"), col.names = c("chr", "rsid", "cm", "pos", "a1", "a2")); L <- as.matrix(fread(paste0(f, ".ld"), header = FALSE))
    i <- match(bim$rsid, d$rsid); s <- ifelse(bim$a1 == d$ea[i], 1, ifelse(bim$a1 == d$nea[i], -1, NA)); L <- L * outer(s, s)
    R <- diag(nrow(d)); dimnames(R) <- list(d$rsid, d$rsid); R[bim$rsid, bim$rsid] <- L; R[is.na(R)] <- 0; diag(R) <- 1
    Rl[[nm]] <- R
    cat(sprintf("%s: %d IVs, %d in LD reference, max |off-diagonal r| = %.2f\n", nm, nrow(d), nrow(bim), max(abs(R[upper.tri(R)]))))
  }
}
saveRDS(list(sets = sets, R = Rl), file.path(od, "iv_sets.rds"))
m <- fread(file.path(od, "finngen_R13_manifest.tsv")); m[, `:=`(num_cases = as.numeric(num_cases), num_controls = as.numeric(num_controls))]
m <- m[num_cases >= 300]
m[, excl := grepl("^Comorbidities of|^Drug purchase|^XXII", category)]
cat("excluded by category:", sum(m$excl), "\n"); m <- m[excl == FALSE]
m[, type := ifelse(grepl("^Quantitative", category), "quantitative", "binary")]
m <- m[order(-num_cases)][!duplicated(phenotype)]            # same disease text: keep the version with most cases (WIDE)
m[, n_eff := ifelse(type == "binary", 4 / (1 / num_cases + 1 / num_controls), num_cases)]
fwrite(m[, .(phenocode, phenotype, category, type, num_cases, num_controls, n_eff)], file.path(od, "endpoints_analysis.tsv"), sep = "\t")
cat("analysable endpoints:", nrow(m), "(binary", sum(m$type == "binary"), ", quantitative", sum(m$type == "quantitative"), ")\n")
