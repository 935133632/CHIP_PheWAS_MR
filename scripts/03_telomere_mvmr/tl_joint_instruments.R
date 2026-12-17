# Joint instrument sets for the telomere-adjusted multivariable MR of CHIP and DNMT3A CHIP: variants genome-wide significant for CHIP or telomere length,
# clumped on the smaller P value (r2 < 0.001, 10 Mb), aligned to the CHIP effect allele. (CHIP without mCA: mvmr_excl.R.)
# Variants also had to be present in the MPN GWAS ebi-a-GCST90000032, the first outcome analysed with these sets.
# Input: tl_fetch_opengwas.R and scan_rsid.sh (rsid_effects_<accession>.tsv). Output: data/telomere_mvmr/mvmr_<CHIP|DNMT3A>_TL_snps.tsv
suppressMessages(library(data.table))
od <- "data/telomere_mvmr"; PLINK <- Sys.getenv("PLINK", "plink"); REF <- "data/reference/1kg.v3/EUR"
kess <- function(acc) {
  d <- fread(file.path(od, sprintf("rsid_effects_%s.tsv", acc)))
  d[, se := as.numeric(sub(".*REGENIE_SE=([^;]+).*", "\\1", additional_info))]; d[, beta := log(odds_ratio)]
  d[is.finite(beta) & is.finite(se) & se > 0, .(rsid, ea = effect_allele, nea = other_allele, eaf = effect_allele_frequency, beta, se, p = p_value)][!duplicated(rsid)]
}
og <- function(id) as.data.table(readRDS(file.path(od, sprintf("union_%s.rds", id))))[, .(rsid, ea, nea, eaf, beta, se, p)][!duplicated(rsid)]
pal <- function(a, b) (a %in% c("A", "T") & b %in% c("A", "T")) | (a %in% c("C", "G") & b %in% c("C", "G"))
# align y to x's effect allele; drops allele mismatches and ambiguous palindromic variants
align <- function(x, y) {
  m <- merge(x, y, by = "rsid", suffixes = c("", ".y"))
  m <- m[(ea == ea.y & nea == nea.y) | (ea == nea.y & nea == ea.y)]; sw <- m$ea == m$nea.y & m$nea == m$ea.y
  m[sw, `:=`(beta.y = -beta.y, eaf.y = 1 - eaf.y)]
  m <- m[!(pal(ea, nea) & (abs(eaf - 0.5) < 0.08 | abs(eaf.y - 0.5) < 0.08))]
  disc <- pal(m$ea, m$nea) & ((m$eaf - 0.5) * (m$eaf.y - 0.5) < 0); m[disc, `:=`(beta.y = -beta.y, eaf.y = 1 - eaf.y)]   # discordant frequency: opposite strand
  m
}
tl <- og("ieu-b-4879"); tlh <- as.data.table(readRDS(file.path(od, "tl_tophits.rds")))$rsid; mpn <- og("ebi-a-GCST90000032")
build <- function(name, acc, set) {
  ch <- kess(acc); iv <- fread(sprintf("data/kessler2022/iv/IV_%s_p5e-08_r20.001.tsv", set))$rsid; cand <- unique(c(iv, tlh))
  pj <- merge(ch[rsid %in% cand, .(rsid, p_chip = p)], tl[rsid %in% cand, .(rsid, p_tl = p)], by = "rsid", all = TRUE)
  pj[, P := pmin(p_chip, p_tl, na.rm = TRUE)]; pj <- pj[is.finite(P) & P < 5e-8]
  f <- file.path(od, sprintf("mvmr_%s", name)); fwrite(pj[, .(SNP = rsid, P)], paste0(f, ".in"), sep = "\t")
  system2(PLINK, c("--bfile", REF, "--clump", paste0(f, ".in"), "--clump-p1", "5e-8", "--clump-p2", "5e-8", "--clump-r2", "0.001", "--clump-kb", "10000", "--out", f), stdout = FALSE, stderr = FALSE)
  cl <- fread(paste0(f, ".clumped"), select = "SNP")$SNP
  a <- align(ch[rsid %in% cl], tl[, .(rsid, ea, nea, eaf, beta, se)]); setnames(a, c("beta.y", "se.y"), c("b_tl", "se_tl"))
  a <- merge(a[, .(rsid, ea, nea, eaf, beta, se, b_tl, se_tl)], mpn[, .(rsid, ea.o = ea, nea.o = nea, eaf.o = eaf)], by = "rsid")
  a <- a[(ea == ea.o & nea == nea.o) | (ea == nea.o & nea == ea.o)][!(pal(ea, nea) & (abs(eaf - 0.5) < 0.08 | abs(eaf.o - 0.5) < 0.08))]
  fwrite(a[, .(rsid, ea, nea, eaf, beta, se, b_tl, se_tl)], paste0(f, "_TL_snps.tsv"), sep = "\t"); cat(name, "+ telomere length: clumped", length(cl), "| usable", nrow(a), "\n")
}
build("CHIP", "GCST90165267", "CHIP_inclusive_EUR"); build("DNMT3A", "GCST90165271", "DNMT3A_EUR")
