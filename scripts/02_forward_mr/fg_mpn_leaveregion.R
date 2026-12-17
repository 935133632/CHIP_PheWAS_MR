# MPN endpoints: leave-region-out sensitivity (JAK2 chr9:4.0-5.5 Mb, TERT chr5:0.75-1.80 Mb, GRCh38) for total CHIP and DNMT3A CHIP, plus per-instrument Wald ratios.
suppressMessages(library(data.table)); source("scripts/02_forward_mr/mr_panel.R")
od <- "data/outcomes/finngen_r13"; iv <- readRDS(file.path(od, "iv_sets.rds")); ep <- fread(file.path(od, "endpoints_analysis.tsv"))
codes <- c("THROMBOCYTAEMIA", "POLYCYTVERA", "MYELOPROF_NONCML", "CHRONMYELOPRO")
pal <- function(a, b) (a %in% c("A", "T") & b %in% c("A", "T")) | (a %in% c("C", "G") & b %in% c("C", "G"))
res <- list(); wald <- list()
for (code in codes) {
  i <- which(ep$phenocode == code); sc <- readRDS(file.path(od, "scan", paste0(code, ".rds"))); sc[, chr := as.character(chr)]; setkey(sc, chr, pos)
  for (nm in c("CHIP_inclusive_EUR|r2=0.1", "DNMT3A_EUR|r2=0.1")) {
    s <- copy(iv$sets[[nm]]); s[, chr := as.character(chr)]
    m <- merge(s, sc, by = c("chr", "pos"), suffixes = c("", ".o"), allow.cartesian = TRUE)
    m <- m[(ea == alt & nea == ref) | (ea == ref & nea == alt)][!duplicated(rsid)]
    m[, by := ifelse(ea == alt, beta.o, -beta.o)]
    m <- m[is.finite(by) & se.o > 0 & !(pal(ea, nea) & abs(eaf - 0.5) < 0.08)]
    m[, wald := by / beta]; m[, wz := wald / (se.o / abs(beta))]
    wald[[paste(code, nm)]] <- m[, .(phenocode = code, set = nm, rsid, chr, pos, beta, by, se.o, wald, wz)]
    inJ <- function(d) d$chr == "9" & d$pos > 4e6 & d$pos < 5.5e6; inT <- function(d) d$chr == "5" & d$pos > 750000 & d$pos < 1800000
    for (v in c("all", "noJAK2", "noTERT", "noJAK2_noTERT")) {
      k <- m[ !(v %in% c("noJAK2", "noJAK2_noTERT") & inJ(m)) & !(v %in% c("noTERT", "noJAK2_noTERT") & inT(m)) ]
      R <- iv$R[[nm]][k$rsid, k$rsid, drop = FALSE]; nx <- 4 / (1 / s$ncase[1] + 1 / s$nctrl[1])
      r <- run_panel(k$beta, k$by, k$se.o * 0 + k$se, k$se.o, R = R, n = min(nx, ep$n_eff[i]), panel = "robust", presso = FALSE, seed = 1)
      r[, `:=`(phenocode = code, set = nm, variant = v, n_used = nrow(k))]; res[[length(res) + 1]] <- r
    }
  }
}
out <- rbindlist(res, fill = TRUE); fwrite(out, file.path(od, "mpn_leave_region_out.tsv"), sep = "\t"); fwrite(rbindlist(wald), file.path(od, "mpn_instrument_wald.tsv"), sep = "\t")
out[, OR := exp(b)]; print(out[method %in% c("IVW", "WeightedMedian", "MR-cML"), .(phenocode, set = sub("[|].*", "", set), variant, n_used, method, OR = round(OR, 2), p = signif(p, 2))], nrows = 200)
