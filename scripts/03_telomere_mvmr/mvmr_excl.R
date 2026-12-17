# MVMR (CHIP without mCA + leukocyte telomere length) for the L4 endpoints of CHIP_exclusive_EUR, mirroring the CHIP-total and DNMT3A analysis (fg_mvmr_tl.R).
# Steps: (A) joint instrument set (CHIP-excl or TL genome-wide significant, plink clump r2 0.001 / 10 Mb on min P), (B) read the L4 endpoints at those positions, (C) MVMR; appends to mvmr_tl_hits.tsv.
suppressMessages({library(data.table); library(Rsamtools); library(GenomicRanges); library(MVMR); library(TwoSampleMR)})
od <- "data/outcomes/finngen_r13"; pd <- "data/telomere_mvmr"; kd <- "data/kessler2022"
PLINK <- Sys.getenv("PLINK", "plink"); REF <- "data/reference/1kg.v3/EUR"
say <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)), flush = TRUE)
pal <- function(a, b) (a %in% c("A", "T") & b %in% c("A", "T")) | (a %in% c("C", "G") & b %in% c("C", "G"))
# ---------------- (A) instruments
iv <- readRDS(file.path(od, "iv_sets.rds")); e_iv <- iv$sets[["CHIP_exclusive_EUR|r2=0.001"]]
pos <- unique(rbind(fread(file.path(pd, "rsid_effects_GCST90165267.tsv"), select = c("rsid", "chromosome", "base_pair_location"))[, .(rsid, chr = as.character(chromosome), pos = base_pair_location)],
                    e_iv[, .(rsid, chr = as.character(chr), pos)]))[!duplicated(rsid)]
kf <- file.path(kd, "GCST90165261.h.tsv.gz"); tf <- TabixFile(kf); con <- gzfile(kf); hdr <- strsplit(readLines(con, n = 1), "\t")[[1]]; close(con)
ln <- unlist(scanTabix(tf, param = GRanges(pos$chr, IRanges(pos$pos, pos$pos))), use.names = FALSE)
d <- fread(text = ln, header = FALSE, sep = "\t", col.names = hdr, na.strings = c("NA", ""))
d[, `:=`(se = as.numeric(sub(".*REGENIE_SE=([^;]+).*", "\\1", additional_info)), beta = log(odds_ratio))]
d <- merge(d[, .(chr = as.character(chromosome), pos = base_pair_location, ea = effect_allele, nea = other_allele, eaf = effect_allele_frequency, beta, se, p = p_value)], pos, by = c("chr", "pos"))
K <- d[is.finite(beta) & is.finite(se) & se > 0][!duplicated(rsid)]
say("CHIP-excl effects at %d candidate positions", nrow(K))
tl <- as.data.table(readRDS(file.path(pd, "union_ieu-b-4879.rds")))[, .(rsid, ea, nea, eaf, beta, se, p)][!duplicated(rsid)]; tlh <- as.data.table(readRDS(file.path(pd, "tl_tophits.rds")))[, .(rsid, p)]
cand <- unique(c(e_iv$rsid, tlh$rsid))
pj <- merge(K[rsid %in% cand, .(rsid, p_chip = p)], tl[rsid %in% cand, .(rsid, p_tl = p)], by = "rsid", all = TRUE); pj[, P := pmin(p_chip, p_tl, na.rm = TRUE)]; pj <- pj[is.finite(P) & P < 5e-8]
ex_dir <- pd; f <- file.path(ex_dir, "mvmr_CHIPexcl.in"); fwrite(pj[, .(SNP = rsid, P)], f, sep = "\t")
system2(PLINK, c("--bfile", REF, "--clump", f, "--clump-p1", "5e-8", "--clump-p2", "5e-8", "--clump-r2", "0.001", "--clump-kb", "10000", "--out", file.path(ex_dir, "mvmr_CHIPexcl")), stdout = FALSE, stderr = FALSE)
cl <- fread(file.path(ex_dir, "mvmr_CHIPexcl.clumped"), select = "SNP")$SNP
m <- merge(K[rsid %in% cl], tl, by = "rsid", suffixes = c("", ".t")); m <- m[(ea == ea.t & nea == nea.t) | (ea == nea.t & nea == ea.t)]
m[, `:=`(b_tl = ifelse(ea == ea.t, beta.t, -beta.t), se_tl = se.t, eaf_tl = ifelse(ea == ea.t, eaf.t, 1 - eaf.t))]
m <- m[!(pal(ea, nea) & (abs(eaf - 0.5) < 0.08 | abs(eaf_tl - 0.5) < 0.08))]
S <- m[, .(rsid, chr, pos, ea, nea, eaf, beta, se, b_tl, se_tl)]
say("joint CHIP-excl + TL instruments: clumped %d, usable %d", length(cl), nrow(S)); fwrite(S, file.path(ex_dir, "mvmr_CHIPexcl_TL_snps.tsv"), sep = "\t")
# ---------------- (B) outcomes at the joint positions
hits <- fread(file.path(od, "forward_mr_hits_levels.tsv"))[exposure == "CHIP_exclusive_EUR" & L4 == TRUE, .(phenocode, exposure, phenotype, num_cases, b_main = b_ivw, p_main = p_ivw)]
man <- fread(file.path(od, "finngen_R13_manifest.tsv"))[phenocode %in% hits$phenocode, .(phenocode, path_https)]
sd <- file.path(od, "scan_tl_excl"); dir.create(sd, recursive = TRUE, showWarnings = FALSE)
for (i in seq_len(nrow(man))) {
  out <- file.path(sd, paste0(man$phenocode[i], ".rds")); if (file.exists(out)) next
  for (att in 1:4) {
    r <- tryCatch({
      ln <- unlist(scanTabix(TabixFile(man$path_https[i]), param = GRanges(S$chr, IRanges(S$pos, S$pos))), use.names = FALSE)
      dd <- fread(text = ln, header = FALSE, sep = "\t", select = c(1, 2, 3, 4, 5, 7, 9, 10, 11), col.names = c("chr", "pos", "ref", "alt", "rsid", "p", "beta", "se", "af"), na.strings = c("NA", ""))
      if (uniqueN(dd$pos) < 0.8 * nrow(S)) stop("incomplete"); saveRDS(dd, out); TRUE }, error = function(e) FALSE)
    if (isTRUE(r)) break; Sys.sleep(3 * att)
  }
}
say("scanned %d endpoints", length(list.files(sd)))
# ---------------- (C) MVMR
res <- list()
for (i in seq_len(nrow(hits))) {
  code <- hits$phenocode[i]; fo <- file.path(sd, paste0(code, ".rds")); if (!file.exists(fo)) { res[[i]] <- data.table(phenocode = code, exposure = "CHIP_exclusive_EUR", n_iv = 0L, note = "outcome scan missing"); next }
  sc <- readRDS(fo); sc[, chr := as.character(chr)]
  mm <- merge(S, sc, by = c("chr", "pos"), suffixes = c("", ".o"), allow.cartesian = TRUE)
  mm <- mm[(ea == alt & nea == ref) | (ea == ref & nea == alt)][!duplicated(rsid)]; mm[, by := ifelse(ea == alt, beta.o, -beta.o)]
  mm <- mm[is.finite(by) & se.o > 0 & is.finite(b_tl) & is.finite(se_tl)]
  if (nrow(mm) < 20) { res[[i]] <- data.table(phenocode = code, exposure = "CHIP_exclusive_EUR", n_iv = nrow(mm), note = "too few instruments"); next }
  rin <- format_mvmr(BXGs = cbind(mm$beta, mm$b_tl), BYG = mm$by, seBXGs = cbind(mm$se, mm$se_tl), seBYG = mm$se.o, RSID = mm$rsid)
  fs <- suppressWarnings(strength_mvmr(rin, gencov = 0)); pl <- suppressWarnings(pleiotropy_mvmr(rin, gencov = 0)); mv <- suppressWarnings(ivw_mvmr(rin))
  uv <- TwoSampleMR::mr_ivw(mm$beta, mm$by, mm$se, mm$se.o); ut <- TwoSampleMR::mr_ivw(mm$b_tl, mm$by, mm$se_tl, mm$se.o)
  res[[i]] <- data.table(phenocode = code, exposure = "CHIP_exclusive_EUR", n_iv = nrow(mm), b_chip_mv = mv[1, 1], se_chip_mv = mv[1, 2], p_chip_mv = mv[1, 4], b_tl_mv = mv[2, 1], se_tl_mv = mv[2, 2], p_tl_mv = mv[2, 4],
    b_chip_uv = uv$b, p_chip_uv = uv$pval, b_tl_uv = ut$b, p_tl_uv = ut$pval, condF_chip = fs$exposure1[1], condF_tl = fs$exposure2[1], Qp_pleio = pl$Qpval, note = "")
}
r <- rbindlist(res, fill = TRUE); r <- merge(r, hits, by = c("phenocode", "exposure")); r[, ratio_mv_uv := b_chip_mv / b_chip_uv]
r[, tl_adjusted_ok := !is.na(p_chip_mv) & p_chip_mv < 0.05 & sign(b_chip_mv) == sign(b_main)]
old <- fread(file.path(od, "mvmr_tl_hits.tsv")); if (!file.exists(file.path(od, "mvmr_tl_hits_before_excl.tsv"))) fwrite(old, file.path(od, "mvmr_tl_hits_before_excl.tsv"), sep = "\t")
fwrite(rbind(old[exposure != "CHIP_exclusive_EUR"], r, fill = TRUE), file.path(od, "mvmr_tl_hits.tsv"), sep = "\t")
say("CHIP-excl pairs: %d | MVMR done: %d | CHIP effect remains after TL adjustment: %d | median ratio %.2f | median instruments %.0f | median conditional F %.1f",
    nrow(r), sum(!is.na(r$b_chip_mv)), sum(r$tl_adjusted_ok, na.rm = TRUE), median(r$ratio_mv_uv, na.rm = TRUE), median(r$n_iv, na.rm = TRUE), median(r$condF_chip, na.rm = TRUE))
