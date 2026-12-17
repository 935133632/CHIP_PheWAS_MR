# Sample-overlap-aware MR of total CHIP (UK Biobank-based GWAS) on outcomes whose GWAS also contain UK Biobank samples.
#   MRlap  (Mounier & Kutalik 2023): corrects the IVW estimate for bias from sample overlap, winner's curse and weak instruments.
#   MR-APSS (Hu et al. 2022): accounts for sample overlap, population structure and pleiotropy with a mixture model on genome-wide z-scores.
# Usage: Rscript overlap_mrlap_apss.R <GCST accession> <outcome label>
suppressMessages({library(data.table); library(MRlap); library(MRAPSS)})
args <- commandArgs(trailingOnly = TRUE); acc <- args[1]; lab <- args[2]
root <- Sys.getenv("CHIP_MR_ROOT", ".")   # repository root; set by run_overlap.sh, which starts each outcome in its own work folder
od <- file.path(root, "data/outcomes/overlap_methods"); outf <- file.path(od, "results"); dir.create(outf, recursive = TRUE, showWarnings = FALSE)
LD <- file.path(root, "data/reference/eur_w_ld_chr"); HM3 <- file.path(LD, "w_hm3.snplist")
PLINK <- Sys.getenv("PLINK", "plink"); REF <- file.path(root, "data/reference/1kg.v3/EUR")
hm3 <- fread(HM3)

# ---- exposure: total CHIP, HapMap3 variants (GCST90165267; data/kessler2022/ldsc_in)
ex <- fread(file.path(root, "data/kessler2022/ldsc_in/GCST90165267.txt"))
ex[, se := abs(BETA) / qnorm(P / 2, lower.tail = FALSE)]; ex <- ex[is.finite(se) & se > 0]
cat("exposure variants:", nrow(ex), "median N:", median(ex$N), "\n")

# ---- outcome: harmonised GWAS Catalog file (HapMap3 variants cached after the first read)
dir.create(file.path(od, "cache"), recursive = TRUE, showWarnings = FALSE); cf <- file.path(od, "cache", paste0(acc, "_hm3.rds"))
if (grepl("^UKBM:", acc)) {      # UK Biobank-only columns of the FinnGen R12 FinnGen-UKBB meta-analysis (stream_ukbb_meta.py)
  code <- sub("^UKBM:", "", acc); mp <- fread(file.path(root, "data/outcomes/replication/meta_r12_ukbb_mapping.tsv"), select = c("fg_phenotype", "ukbb_phenotype", "ukbb_n_cases", "ukbb_n_controls"))
  mp <- mp[fg_phenotype == code | ukbb_phenotype == code][1]; neff <- 4 / (1 / mp$ukbb_n_cases + 1 / mp$ukbb_n_controls); if (code == "MPN_pan") neff <- 4 / (1 / 1255 + 1 / 414840)   # Pan-UKB phecode 200, EUR
  o <- fread(file.path(od, "ukbmeta", paste0(code, ".tsv")))[, .(chr = CHR, pos = POS, ea = ALT, oa = REF, beta = UKBB_beta, se = UKBB_sebeta, p = UKBB_pval, rsid, N = neff)]
  o <- o[is.finite(beta) & is.finite(se) & se > 0]; cf <- NULL
} else if (grepl("^COMB:", acc)) {      # fixed-effect meta-analysis of the outcome components (combine_overlap_meta.R)
  o <- fread(file.path(od, "combined", paste0(sub("^COMB:", "", acc), ".tsv"))); cf <- NULL
} else if (file.exists(cf)) o <- readRDS(cf) else {
  f <- file.path(od, paste0(acc, ".h.tsv.gz")); hd <- names(fread(f, nrows = 0)); cat("outcome columns:", paste(hd, collapse = ","), "
")
  pick <- function(...) { x <- intersect(c(...), hd); if (!length(x)) stop("column not found: ", paste(c(...), collapse = "/")); x[1] }
  cols <- c(chr = pick("chromosome", "hm_chrom"), pos = pick("base_pair_location", "hm_pos"), ea = pick("effect_allele", "hm_effect_allele"), oa = pick("other_allele", "hm_other_allele"),
            beta = pick("beta", "hm_beta"), se = pick("standard_error"), p = pick("p_value"), rsid = pick("rsid", "hm_rsid", "variant_id"))
  nc <- intersect(c("N_case", "n_case", "num_cases"), hd); nn <- intersect(c("N_ctrl", "n_ctrl", "num_controls"), hd); nt <- intersect(c("n", "N", "sample_size"), hd)
  o <- fread(f, select = unique(c(cols, nc, nn, nt))); setnames(o, cols, names(cols))
  o <- o[rsid %in% hm3$SNP & is.finite(beta) & is.finite(se) & se > 0]
  if (length(nc) && length(nn)) o[, N := 4 / (1 / get(nc[1]) + 1 / get(nn[1]))] else if (length(nt)) o[, N := get(nt[1])] else if (nzchar(Sys.getenv("NCASE"))) o[, N := 4 / (1 / as.numeric(Sys.getenv("NCASE")) + 1 / as.numeric(Sys.getenv("NCTRL")))] else stop("no sample size column")
  o <- o[!is.na(N), .(chr, pos, ea, oa, beta, se, p, rsid, N)]; saveRDS(o, cf)
}
cat("outcome HM3 variants:", nrow(o), " median effective N:", round(median(o$N)), "
")

# ---- MRlap
ex_l <- merge(ex[, .(rsid = SNP, a1 = A1, a2 = A2, beta = BETA, se, N)], o[, .(rsid, chr, pos)], by = "rsid")
setnames(ex_l, c("a1", "a2"), c("alt", "ref"))
ex_l <- ex_l[, .(rsid, chr = as.integer(sub("^X$", "23", chr)), pos, alt, ref, beta, se, N)]
o_l <- o[, .(rsid, chr = as.integer(sub("^X$", "23", chr)), pos, alt = toupper(ea), ref = toupper(oa), beta, se, N)]
ex_l <- ex_l[!is.na(chr)]; o_l <- o_l[!is.na(chr)]
res <- list()
mr <- tryCatch(MRlap(exposure = as.data.frame(ex_l), exposure_name = "CHIP", outcome = as.data.frame(o_l), outcome_name = lab, ld = LD, hm3 = HM3, MR_threshold = 5e-8, MR_pruning_dist = 500, MR_pruning_LD = 0.1,
                     MR_plink = PLINK, MR_bfile = REF, save_logfiles = FALSE, verbose = FALSE), error = function(e) { message("MRlap failed: ", conditionMessage(e)); NULL })
if (!is.null(mr)) {
  a <- mr$MRcorrection; ld_ <- mr$LDSC
  res[["MRlap"]] <- data.table(outcome = lab, accession = acc, method = "MRlap", n_iv = length(a$IVs), b_observed = a$observed_effect, se_observed = a$observed_effect_se, p_observed = a$observed_effect_p,
                               b_corrected = a$corrected_effect, se_corrected = a$corrected_effect_se, p_corrected = a$corrected_effect_p, ldsc_cross_intercept = ld_$int_crosstrait, ldsc_cross_intercept_se = ld_$int_crosstrait_se, ldsc_overlap_h2_corr = NA_real_)
}

# ---- MR-APSS
fmt <- function(d, bcol, secol, a1, a2, pcol, ncol, snp, n = NULL) {
  x <- as.data.frame(d[, c(snp, a1, a2, bcol, secol, pcol, ncol), with = FALSE]); names(x) <- c("SNP", "A1", "A2", "b", "se", "p", "n")
  MRAPSS::format_data(x, snp_col = "SNP", b_col = "b", se_col = "se", A1_col = "A1", A2_col = "A2", p_col = "p", n_col = "n")   # no frequency column: the MAF filter is skipped
}
ap <- withCallingHandlers(tryCatch({
  e1 <- fmt(ex[, .(SNP, A1, A2, BETA, se, P, N)], "BETA", "se", "A1", "A2", "P", "N", "SNP")
  o1 <- fmt(o[, .(SNP = rsid, A1 = toupper(ea), A2 = toupper(oa), beta, se, p, N)], "beta", "se", "A1", "A2", "p", "N", "SNP")
  dir.create(file.path(od, "cache"), recursive = TRUE, showWarnings = FALSE); saveRDS(list(e1 = e1, o1 = o1), file.path(od, "cache", paste0(gsub(":", "_", acc), "_formatted.rds")))
  pa <- MRAPSS::est_paras(dat1 = e1, dat2 = o1, trait1.name = "CHIP", trait2.name = lab, ldscore.dir = LD)
  out <- list()
  for (thr in c(5e-5, 5e-8)) {
    dat <- MRAPSS::clump(pa$dat, IV.Threshold = thr, SNP_col = "SNP", pval_col = "pval.exp", clump_kb = 1000, clump_r2 = 0.001, bfile = REF, plink_bin = PLINK)
    r <- MRAPSS::MRAPSS(dat, exposure = "CHIP", outcome = lab, C = pa$C, Omega = pa$Omega, Cor.SelectionBias = TRUE)
    out[[as.character(thr)]] <- data.table(outcome = lab, accession = acc, method = paste0("MR-APSS (IV P<", format(thr, scientific = TRUE), ")"), n_iv = nrow(dat),
      b_corrected = r$beta, se_corrected = if (!is.null(r$beta.se)) r$beta.se else r$beta_se, p_corrected = as.numeric(r$pvalue), ldsc_cross_intercept = pa$C[1, 2])
  }
  rbindlist(out, fill = TRUE)
}, error = function(e) { message("MR-APSS failed: ", conditionMessage(e)); NULL }), error = function(e) { cs <- sys.calls(); message(paste(vapply(cs, function(z) substr(paste(deparse(z), collapse = " "), 1, 120), ""), collapse = "
")) })
if (!is.null(ap)) { res[["APSS"]] <- ap; print(ap) }
out <- rbindlist(res, fill = TRUE)
fwrite(out, file.path(outf, paste0(gsub(":", "_", acc), "_", lab, ".tsv")), sep = "\t"); print(out)
