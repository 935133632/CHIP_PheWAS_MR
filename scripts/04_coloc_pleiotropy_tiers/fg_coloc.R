# Colocalisation of CHIP loci (Kessler CHIP_inclusive) with FinnGen R13 endpoints that have L4 hits. coloc.abf + SuSiE/coloc.susie.
# Usage: Rscript fg_coloc.R <workers> [n_loci] [n_endpoints]
suppressMessages({library(parallel); library(data.table)})
args <- commandArgs(trailingOnly = TRUE); nw <- as.integer(args[1]); nl <- if (length(args) >= 2) as.integer(args[2]) else NA; ne <- if (length(args) >= 3) as.integer(args[3]) else NA
od <- "data/outcomes/finngen_r13"; cd <- file.path(od, "coloc"); kd <- "data/kessler2022"; dir.create(cd, recursive = TRUE, showWarnings = FALSE)
PLINK <- Sys.getenv("PLINK", "plink"); REF <- "data/reference/1kg.v3/EUR"; FLANK <- 5e5
hits <- fread(file.path(od, "hits_followup_merged.tsv")); eps <- unique(hits$phenocode)
man <- fread(file.path(od, "finngen_R13_manifest.tsv"))[phenocode %in% eps, .(phenocode, path_https, num_cases, num_controls)]
leads <- fread(file.path(kd, "iv", "IV_CHIP_inclusive_EUR_p5e-08_r20.001.tsv")); setorder(leads, chromosome, base_pair_location)
leads[, cl := cumsum(c(TRUE, diff(base_pair_location) > 1e6 | diff(chromosome) != 0))]
loci <- leads[, .(chr = chromosome[1], lead = rsid[which.min(p_value)], s = min(base_pair_location) - FLANK, e = max(base_pair_location) + FLANK), by = cl]
if (!is.na(nl)) loci <- loci[seq_len(nl)]
if (!is.na(ne)) man <- man[seq_len(ne)]
cat(sprintf("[%s] loci: %d | endpoints: %d | pairs: %d | workers: %d\n", format(Sys.time(), "%H:%M:%S"), nrow(loci), nrow(man), nrow(loci) * nrow(man), nw))
HDR <- c("chromosome","base_pair_location","effect_allele","other_allele","odds_ratio","standard_error","effect_allele_frequency","p_value","variant_id","ci_upper","ci_lower","name","trait","cohort","model","num_cases","cases_ref","cases_het","cases_alt","num_controls","controls_ref","controls_het","controls_alt","additional_info","hm_coordinate_conversion","hm_code","rsid")

# ---- step 1: per-locus CHIP data and LD matrix (once) ----------------------------------------------------------------
prep <- function(i, loci, kd, cd, PLINK, REF, HDR) {
  suppressMessages({library(data.table); library(Rsamtools); library(GenomicRanges)})
  L <- loci[i]; f <- file.path(cd, sprintf("locus_%s.rds", L$lead)); if (file.exists(f)) return("cached")
  ln <- scanTabix(TabixFile(file.path(kd, "GCST90165267.h.tsv.gz")), param = GRanges(as.character(L$chr), IRanges(max(1, L$s), L$e)))[[1]]
  d <- fread(text = ln, header = FALSE, sep = "\t", col.names = HDR, fill = TRUE, na.strings = "NA")
  d[, se := as.numeric(sub(".*REGENIE_SE=([^;]+).*", "\\1", additional_info))]; d[, beta := log(odds_ratio)]
  d <- d[is.finite(beta) & is.finite(se) & se > 0 & !is.na(rsid) & is.finite(effect_allele_frequency) & pmin(effect_allele_frequency, 1 - effect_allele_frequency) > 0.005 & is.finite(p_value)]
  d <- d[!duplicated(rsid), .(rsid, chr = chromosome, pos = base_pair_location, ea = effect_allele, nea = other_allele, eaf = effect_allele_frequency, beta, se, p = p_value, ncase = num_cases, nctrl = num_controls)]
  w <- file.path(cd, paste0("ld_", L$lead)); writeLines(d$rsid, paste0(w, ".snps"))
  system2(PLINK, c("--bfile", REF, "--extract", paste0(w, ".snps"), "--r", "square", "--make-just-bim", "--out", w), stdout = FALSE, stderr = FALSE)
  b <- fread(paste0(w, ".bim"), col.names = c("chr", "rsid", "cm", "pos", "a1", "a2")); R <- as.matrix(fread(paste0(w, ".ld"), header = FALSE))
  dd <- d[match(b$rsid, rsid)]; s <- ifelse(b$a1 == dd$ea, 1, ifelse(b$a1 == dd$nea, -1, NA)); ok <- !is.na(s)
  R <- R[ok, ok] * outer(s[ok], s[ok]); dd <- dd[ok]; diag(R) <- 1; R[is.na(R)] <- 0; dimnames(R) <- list(dd$rsid, dd$rsid)
  saveRDS(list(chip = dd, R = R, L = L), f); unlink(paste0(w, c(".snps", ".ld", ".bim", ".nosex", ".log"))); "ok"
}
cl <- makeCluster(nw); on.exit(stopCluster(cl))
st <- unlist(parLapplyLB(cl, seq_len(nrow(loci)), prep, loci = loci, kd = kd, cd = cd, PLINK = PLINK, REF = REF, HDR = HDR))
cat("locus prep:", paste(names(table(st)), table(st), collapse = ", "), "\n")

# ---- step 2: endpoint x locus ------------------------------------------------------------------------------------------
pairs <- CJ(i = seq_len(nrow(loci)), j = seq_len(nrow(man)))
work <- function(k, pairs, loci, man, cd) {
  suppressMessages({library(data.table); library(Rsamtools); library(GenomicRanges); library(coloc); library(susieR)})
  L <- loci[pairs$i[k]]; E <- man[pairs$j[k]]; dir.create(file.path(cd, "pairs"), recursive = TRUE, showWarnings = FALSE)
  of <- file.path(cd, "pairs", sprintf("%s__%s.rds", E$phenocode, L$lead)); if (file.exists(of)) return("cached")
  lc <- readRDS(file.path(cd, sprintf("locus_%s.rds", L$lead))); ch <- lc$chip; R0 <- lc$R
  base <- data.table(phenocode = E$phenocode, locus = L$lead, chr = L$chr)
  fin <- function(x) { saveRDS(x, of); "ok" }
  ln <- NULL
  for (att in 1:3) { ln <- tryCatch(scanTabix(TabixFile(E$path_https), param = GRanges(as.character(L$chr), IRanges(max(1, L$s), L$e)))[[1]], error = function(e) NULL); if (!is.null(ln)) break; Sys.sleep(3 * att) }
  if (is.null(ln) || !length(ln)) return(fin(cbind(base, data.table(note = "no data"))))
  res <- tryCatch({
    fg <- fread(text = ln, header = FALSE, sep = "\t", select = c(2, 3, 4, 5, 7, 9, 10, 11), col.names = c("pos", "ref", "alt", "rsids", "p", "beta", "se", "af"), na.strings = c("NA", ""))
    fg[, rsid := sub(",.*", "", rsids)]
    fg <- fg[is.finite(beta) & is.finite(se) & se > 0 & !is.na(rsid) & is.finite(af) & pmin(af, 1 - af) > 0.005][!duplicated(rsid)]
    m <- merge(ch, fg, by = "rsid", suffixes = c("", ".o")); m <- m[(ea == alt & nea == ref) | (ea == ref & nea == alt)]
    m[, `:=`(by = ifelse(ea == alt, beta.o, -beta.o), eaf_o = ifelse(ea == alt, af, 1 - af))]
    pal <- (m$ea %in% c("A", "T") & m$nea %in% c("A", "T")) | (m$ea %in% c("C", "G") & m$nea %in% c("C", "G"))
    m <- m[!(pal & (abs(m$eaf - 0.5) < 0.08 | abs(m$eaf_o - 0.5) < 0.08))]
    if (nrow(m) < 100) return(cbind(base, data.table(n_snps = nrow(m), note = "too few shared variants")))
    s2 <- E$num_cases / (E$num_cases + E$num_controls); N2 <- E$num_cases + E$num_controls
    d1 <- list(snp = m$rsid, beta = m$beta, varbeta = m$se^2, MAF = pmin(m$eaf, 1 - m$eaf), type = "cc", s = m$ncase[1] / (m$ncase[1] + m$nctrl[1]), N = m$ncase[1] + m$nctrl[1])
    d2 <- list(snp = m$rsid, beta = m$by, varbeta = m$se.o^2, MAF = pmin(m$eaf_o, 1 - m$eaf_o), type = "cc", s = s2, N = N2)
    sm <- suppressWarnings(coloc.abf(d1, d2))$summary
    out <- cbind(base, data.table(n_snps = nrow(m), minP_chip = min(m$p), minP_out = min(m$p.o), PP.H0 = sm[["PP.H0.abf"]], PP.H1 = sm[["PP.H1.abf"]], PP.H2 = sm[["PP.H2.abf"]], PP.H3 = sm[["PP.H3.abf"]], PP.H4 = sm[["PP.H4.abf"]], note = ""))
    if (min(m$p.o) < 1e-4) {                       # SuSiE only where the outcome shows a signal
      R <- R0[m$rsid, m$rsid]; d1$LD <- R; d1$position <- seq_len(nrow(m)); d2$LD <- R; d2$position <- seq_len(nrow(m))
      S1 <- tryCatch(suppressWarnings(runsusie(d1, maxit = 200, repeat_until_convergence = FALSE, min_abs_corr = 0.1)), error = function(e) NULL)
      S2 <- tryCatch(suppressWarnings(runsusie(d2, maxit = 200, repeat_until_convergence = FALSE, min_abs_corr = 0.1)), error = function(e) NULL)
      out[, CS_chip := if (is.null(S1)) NA_integer_ else length(S1$sets$cs)]; out[, CS_out := if (is.null(S2)) NA_integer_ else length(S2$sets$cs)]
      if (!is.null(S1) && !is.null(S2) && length(S1$sets$cs) > 0 && length(S2$sets$cs) > 0) {
        cs <- tryCatch(suppressWarnings(coloc.susie(S1, S2)), error = function(e) NULL)
        if (!is.null(cs) && !is.null(cs$summary) && nrow(cs$summary) > 0) { out[, susie_maxPP4 := max(cs$summary$PP.H4.abf)]; out[, susie_pairs := nrow(cs$summary)] }
      }
    }
    out
  }, error = function(e) cbind(base, data.table(note = paste("ERR", substr(conditionMessage(e), 1, 80)))))
  fin(res)
}
t0 <- Sys.time()
st <- unlist(parLapplyLB(cl, seq_len(nrow(pairs)), work, pairs = pairs, loci = loci, man = man, cd = cd))
cat(sprintf("[%s] done in %.1f min | %s\n", format(Sys.time(), "%H:%M:%S"), as.numeric(difftime(Sys.time(), t0, units = "mins")), paste(names(table(st)), table(st), collapse = ", ")))
out <- rbindlist(lapply(list.files(file.path(cd, "pairs"), full.names = TRUE), readRDS), fill = TRUE); fwrite(out, file.path(od, "coloc_pairs.tsv"), sep = "\t"); cat("rows:", nrow(out), "\n")
