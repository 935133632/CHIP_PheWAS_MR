# Reverse-MR inputs for the secondary exposures (ASXL1, JAK2, PPM1D, SF3B1, SRSF2, TP53, mCA) - FinnGen endpoint lead variants (exposure) and their effects on CHIP (outcome, local Kessler files, GRCh38).
suppressMessages({library(data.table); library(Rsamtools); library(GenomicRanges)})
od <- "data/outcomes/finngen_r13"; kd <- "data/kessler2022"
ep <- fread(file.path(od, "endpoints_analysis.tsv")); ep <- ep[file.exists(file.path(od, "gws", paste0(phenocode, ".tsv.gz")))]
cat("endpoints with GWS file:", nrow(ep), "\n")
read_iv <- function(code) {
  d <- fread(file.path(od, "gws", paste0(code, ".tsv.gz")), na.strings = c("NA", ""))
  d <- d[peak %in% c(TRUE, "True", "true") & chrom %in% as.character(1:22) & is.finite(pval) & is.finite(beta) & is.finite(sebeta) & sebeta > 0 & is.finite(af_alt) & !is.na(rsids)]
  d[, `:=`(rsid = sub(",.*", "", rsids), maf = pmin(af_alt, 1 - af_alt), chr = as.integer(chrom))]
  d <- d[maf > 0.01 & !(chr == 6 & pos >= 25e6 & pos <= 34e6) & pval < 1e-6]              # MAF>1%, no MHC, primary threshold P<1e-6
  d[!duplicated(paste(chr, pos)), .(rsid, chr, pos, ea = alt, nea = ref, eaf = af_alt, beta, se = sebeta, p = pval)]
}
f_exp <- file.path(od, "reverse_exp_instruments.rds")
if (file.exists(f_exp)) { exp_l <- readRDS(f_exp); cat("instrument tables loaded from cache
") } else {
suppressMessages(library(parallel)); cl <- makeCluster(8)
clusterExport(cl, c("read_iv", "od")); clusterEvalQ(cl, suppressMessages(library(data.table)))
exp_l <- setNames(parLapplyLB(cl, ep$phenocode, read_iv), ep$phenocode); stopCluster(cl)
saveRDS(exp_l, file.path(od, "reverse_exp_instruments.rds")); cat("instrument tables saved
")
}
n5 <- sapply(exp_l, function(d) sum(d$p < 5e-8)); n6 <- sapply(exp_l, nrow)
cat(sprintf("endpoints with >=3 IVs: P<1e-6: %d | P<5e-8: %d\n", sum(n6 >= 3), sum(n5 >= 3)))
pos <- unique(rbindlist(exp_l)[, .(chr, pos)])[order(chr, pos)]; cat("unique positions to look up in CHIP files:", nrow(pos), "\n")
HDR <- c("chromosome","base_pair_location","effect_allele","other_allele","odds_ratio","standard_error","effect_allele_frequency","p_value","variant_id","ci_upper","ci_lower","name","trait","cohort","model","num_cases","cases_ref","cases_het","cases_alt","num_controls","controls_ref","controls_het","controls_alt","additional_info","hm_coordinate_conversion","hm_code","rsid")
chip_at <- function(acc) {
  tb <- TabixFile(file.path(kd, paste0(acc, ".h.tsv.gz"))); out <- list()
  npos <- nrow(pos)
  for (s in seq(1, npos, by = 1500)) {
    p <- pos[seq(s, min(s + 1499, npos))]
    ln <- unlist(scanTabix(tb, param = GRanges(as.character(p$chr), IRanges(p$pos, p$pos))), use.names = FALSE)
    if (length(ln)) { x <- fread(text = ln, header = FALSE, sep = "	", fill = TRUE, na.strings = "NA", select = c(1, 2, 3, 4, 5, 7, 8, 16, 20, 24)); setnames(x, HDR[c(1, 2, 3, 4, 5, 7, 8, 16, 20, 24)]); out[[length(out) + 1]] <- x }
  }
  d <- rbindlist(out); d[, se := as.numeric(sub(".*REGENIE_SE=([^;]+).*", "\\1", additional_info))]; d[, beta := log(odds_ratio)]
  d[is.finite(beta) & is.finite(se) & se > 0, .(chr = chromosome, pos = base_pair_location, ea = effect_allele, nea = other_allele, eaf = effect_allele_frequency, beta, se, p = p_value, ncase = num_cases, nctrl = num_controls)]
}
accs <- c(ASXL1 = "GCST90165259", JAK2 = "GCST90165273", PPM1D = "GCST90165275", SF3B1 = "GCST90165277", SRSF2 = "GCST90165279", TP53 = "GCST90165283", mCAaut = "GCST90165285")
chip <- lapply(accs, chip_at)
cat("CHIP rows retrieved:", paste(names(chip), sapply(chip, nrow), collapse = ", "), "\n")
saveRDS(list(exp = exp_l, chip = chip, ep = ep), file.path(od, "reverse_input_extra.rds"))
