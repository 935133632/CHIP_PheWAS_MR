# Fixed-effect inverse-variance meta-analysis of the genome-wide (HapMap3) outcome summary statistics per disease group:
# FinnGen R13 + UK Biobank (FinnGen R12 meta UKBB columns, or Pan-UKB for MPN) + MVP, or a consortium GWAS + MVP.
# Output: data/outcomes/overlap_methods/combined/<label>.tsv (chr pos ea oa beta se p rsid N)
suppressMessages(library(data.table))
od <- "data/outcomes/overlap_methods"; dir.create(file.path(od, "combined"), recursive = TRUE, showWarnings = FALSE)
man <- fread("data/outcomes/finngen_r13/finngen_R13_manifest.tsv", select = c("phenocode", "num_cases", "num_controls"))
mp <- fread("data/outcomes/replication/meta_r12_ukbb_mapping.tsv", select = c("fg_phenotype", "ukbb_phenotype", "ukbb_n_cases", "ukbb_n_controls"))
neff <- function(c, n) 4 / (1 / c + 1 / n)
load_comp <- function(type, id) {
  if (type == "fg") { x <- fread(file.path(od, "comp", paste0("fg13_", id, ".tsv")), select = 1:8); m <- man[phenocode == id]; x[, N := neff(m$num_cases, m$num_controls)] }
  else if (type == "ukb") { x <- fread(file.path(od, "ukbmeta", paste0(id, ".tsv"))); n <- if (id == "MPN_pan") neff(1255, 414840) else { q <- mp[fg_phenotype == id | ukbb_phenotype == id][1]; neff(q$ukbb_n_cases, q$ukbb_n_controls) }
    x <- x[is.finite(UKBB_beta) & is.finite(UKBB_sebeta), .(chr = as.character(CHR), pos = POS, ea = ALT, oa = REF, beta = UKBB_beta, se = UKBB_sebeta, p = UKBB_pval, rsid)]; x[, N := n] }
  else if (type == "mvp") { x <- fread(file.path(od, "comp", paste0("cat_", id, ".tsv"))); setnames(x, "neff", "N") }
  else if (type == "cons") { cf <- file.path(od, "cache", paste0(id, "_hm3.rds"))
    if (file.exists(cf)) x <- readRDS(cf)[, .(chr = as.character(chr), pos, ea, oa, beta, se, p, rsid, N)]
    else { hm3 <- fread("data/reference/eur_w_ld_chr/w_hm3.snplist")   # AML meta-analysis (4,710 cases, 12,938 controls): no cached file yet
      x <- fread(file.path(od, paste0(id, ".h.tsv.gz")), select = c("chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error", "p_value", "rsid"))
      setnames(x, c("chr", "pos", "ea", "oa", "beta", "se", "p", "rsid")); x <- x[rsid %in% hm3$SNP]; x[, N := neff(4710, 12938)] } }
  x[, chr := as.character(chr)][is.finite(beta) & is.finite(se) & se > 0, .(chr, pos, ea = toupper(ea), oa = toupper(oa), beta, se, rsid, N)][!duplicated(rsid)]
}
G <- list(
  MPN = list(c("fg", "MYELOPROF_NONCML"), c("ukb", "MPN_pan"), c("mvp", "GCST90475608")),
  Polycythaemia_vera = list(c("fg", "POLYCYTVERA"), c("ukb", "POLYCYTVERA"), c("mvp", "GCST90475609")),
  Essential_thrombocythaemia = list(c("fg", "THROMBOCYTAEMIA"), c("ukb", "THROMBOCYTAEMIA")),
  Melanoma = list(c("fg", "C3_MELANOMA_SKIN_WIDE"), c("ukb", "C3_MELANOMA_SKIN_EXALLC"), c("mvp", "GCST90475578")),
  Skin_cancer = list(c("fg", "C3_SKIN"), c("ukb", "C3_SKIN_EXALLC"), c("mvp", "GCST90475575")),
  Non_Hodgkin_lymphoma = list(c("fg", "C3_NONHODGKIN_WIDE"), c("ukb", "C3_NONHODGKIN_EXALLC"), c("mvp", "GCST90477247")),
  Hyperparathyroidism = list(c("fg", "E4_HYPERPARA"), c("ukb", "E4_HYPERPARA"), c("mvp", "GCST90475693")),
  BPH = list(c("fg", "N14_PROSTHYPERPLA"), c("ukb", "N14_PROSTHYPERPLA"), c("mvp", "GCST90476153")),
  Cerebral_atherosclerosis = list(c("fg", "I9_CEREBATHER"), c("ukb", "I9_CEREBATHER"), c("mvp", "GCST90477985")),
  AML = list(c("cons", "GCST90707271"), c("mvp", "GCST90475614")),
  MDS = list(c("fg", "C3_MYELODYSP_SYNDR_WIDE"), c("ukb", "C3_MYELODYSP_SYNDR_EXALLC")),
  Brain_malignancy = list(c("fg", "C3_BRAIN_WIDE"), c("ukb", "C3_BRAIN_EXALLC")),
  Glioblastoma = list(c("fg", "C3_GBM"), c("ukb", "C3_GBM_EXALLC")),
  Meningioma = list(c("fg", "CD2_BENIGN_MENINGES"), c("ukb", "CD2_BENIGN_MENINGES")),
  Uterine_leiomyoma = list(c("fg", "CD2_BENIGN_LEIOMYOMA_UTERI"), c("ukb", "CD2_BENIGN_LEIOMYOMA_UTERI")),
  ILD = list(c("fg", "ILD_ENDPOINTS"), c("ukb", "ILD_ENDPOINTS")),
  Liver_cirrhosis = list(c("fg", "K11_FIBROCHIRLIV"), c("ukb", "K11_FIBROCHIRLIV"), c("mvp", "GCST90476081")),
  IPF = list(c("cons", "GCST90399720"), c("mvp", "GCST90476034")),
  Thyroid_cancer = list(c("cons", "GCST90399736"), c("mvp", "GCST90475600")),
  Coronary_artery_disease = list(c("cons", "GCST90132314"), c("mvp", "GCST90475929")),
  Heart_failure = list(c("cons", "GCST90399713"), c("mvp", "GCST90475981")),
  COPD = list(c("cons", "GCST90399694"), c("mvp", "GCST90476027")),
  Pneumonia = list(c("cons", "GCST90624053"), c("mvp", "GCST90480245")),
  Sepsis = list(c("cons", "GCST90270871"), c("mvp", "GCST90477021")))
arg <- commandArgs(trailingOnly = TRUE); labs <- if (length(arg)) arg else names(G)
for (lab in labs) {
  out <- file.path(od, "combined", paste0(lab, ".tsv")); if (file.exists(out)) next
  cs <- lapply(G[[lab]], function(z) load_comp(z[1], z[2])); ref <- cs[[1]]
  acc <- ref[, .(rsid, chr, pos, ea, oa, w = 1 / se^2, wb = beta / se^2, N)]
  for (k in seq_along(cs)[-1]) {
    y <- merge(acc[, .(rsid, ea, oa)], cs[[k]][, .(rsid, ea2 = ea, oa2 = oa, beta, se, N2 = N)], by = "rsid")
    y[, b := fifelse(ea == ea2 & oa == oa2, beta, fifelse(ea == oa2 & oa == ea2, -beta, NA_real_))]; y <- y[is.finite(b)]
    acc <- merge(acc, y[, .(rsid, w2 = 1 / se^2, wb2 = b / se^2, N2)], by = "rsid", all.x = TRUE)
    acc[!is.na(w2), `:=`(w = w + w2, wb = wb + wb2, N = N + N2)]; acc[, c("w2", "wb2", "N2") := NULL]
  }
  r <- acc[, .(chr, pos, ea, oa, beta = wb / w, se = 1 / sqrt(w), rsid, N)]; r[, p := 2 * pnorm(-abs(beta / se))]
  fwrite(r[, .(chr, pos, ea, oa, beta, se, p, rsid, N)], out, sep = "\t"); cat(lab, "components:", length(cs), "variants:", nrow(r), "median N:", round(median(r$N)), "\n")
}
