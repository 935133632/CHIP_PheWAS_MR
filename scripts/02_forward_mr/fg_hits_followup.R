# Follow-up for L4 hits: MR-PRESSO (1000 draws), RadialMR, leave-one-SNP-out. Usage: Rscript fg_hits_followup.R <workers> [limit]
suppressMessages({library(parallel); library(data.table)})
args <- commandArgs(trailingOnly = TRUE); nw <- as.integer(args[1]); lim <- if (length(args) >= 2) as.integer(args[2]) else NA
od <- "data/outcomes/finngen_r13"; outd <- file.path(od, "hits_followup"); dir.create(outd, recursive = TRUE, showWarnings = FALSE)
hits <- fread(file.path(od, "forward_mr_hits_levels.tsv"))[L4 == TRUE, .(phenocode, exposure, phenotype)]
ep <- fread(file.path(od, "endpoints_analysis.tsv")); hits <- merge(hits, ep[, .(phenocode, n_eff)], by = "phenocode")
if (!is.na(lim)) hits <- hits[seq_len(lim)]
cat(sprintf("[%s] hit pairs: %d (exposure x endpoint), workers: %d\n", format(Sys.time(), "%H:%M:%S"), nrow(hits), nw))
work <- function(i, hits, od, outd) {
  suppressMessages({library(data.table); library(MRPRESSO); library(RadialMR); library(MendelianRandomization)})
  code <- hits$phenocode[i]; ex <- hits$exposure[i]; of <- file.path(outd, sprintf("%s__%s.rds", code, ex)); if (file.exists(of)) return("cached")
  sc <- readRDS(file.path(od, "scan", paste0(code, ".rds"))); iv <- readRDS(file.path(od, "iv_sets.rds")); nm <- paste0(ex, "|r2=0.1")
  sc[, chr := as.character(chr)]; setkey(sc, chr, pos); s <- copy(iv$sets[[nm]]); s[, chr := as.character(chr)]
  pal <- function(a, b) (a %in% c("A", "T") & b %in% c("A", "T")) | (a %in% c("C", "G") & b %in% c("C", "G"))
  m <- merge(s, sc, by = c("chr", "pos"), suffixes = c("", ".o"), allow.cartesian = TRUE); m <- m[(ea == alt & nea == ref) | (ea == ref & nea == alt)][!duplicated(rsid)]
  m[, by := ifelse(ea == alt, beta.o, -beta.o)]; m <- m[is.finite(by) & se.o > 0 & !(pal(ea, nea) & abs(eaf - 0.5) < 0.08)]
  R <- iv$R[[nm]][m$rsid, m$rsid, drop = FALSE]; n <- nrow(m)
  ivw_ld <- function(k) { o <- MendelianRandomization::mr_ivw(MendelianRandomization::mr_input(bx = m$beta[k], bxse = m$se[k], by = m$by[k], byse = m$se.o[k], correlation = R[k, k, drop = FALSE])); c(b = o@Estimate, se = o@StdError, p = o@Pvalue) }
  full <- ivw_ld(seq_len(n)); res <- list(phenocode = code, exposure = ex, nsnp = n, ivw_b = full[["b"]], ivw_p = full[["p"]])
  # --- MR-PRESSO ---
  set.seed(i); d <- data.frame(bx = m$beta, by = m$by, sx = m$se, sy = m$se.o)
  pr <- tryCatch(suppressWarnings(MRPRESSO::mr_presso(BetaOutcome = "by", BetaExposure = "bx", SdOutcome = "sy", SdExposure = "sx", OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = d, NbDistribution = 1000, SignifThreshold = 0.05)), error = function(e) NULL)
  if (!is.null(pr)) {
    mm <- pr$`Main MR results`; res$presso_raw_b <- mm[1, "Causal Estimate"]; res$presso_raw_p <- mm[1, "P-value"]
    res$presso_global_p <- suppressWarnings(as.numeric(sub("<", "", pr$`MR-PRESSO results`$`Global Test`$Pvalue)))
    res$presso_corr_b <- if (nrow(mm) >= 2) mm[2, "Causal Estimate"] else NA; res$presso_corr_p <- if (nrow(mm) >= 2) mm[2, "P-value"] else NA
    o <- pr$`MR-PRESSO results`$`Distortion Test`; res$presso_n_outliers <- if (is.list(o) && !is.null(o$`Outliers Indices`)) length(o$`Outliers Indices`) else 0L
    res$presso_distortion_p <- if (is.list(o) && !is.null(o$Pvalue)) suppressWarnings(as.numeric(o$Pvalue)) else NA
  }
  # --- RadialMR ---
  rd <- tryCatch({ r <- RadialMR::format_radial(m$beta, m$by, m$se, m$se.o, m$rsid); f <- RadialMR::ivw_radial(r, alpha = 0.05, weights = 3, tol = 0.0001); f }, error = function(e) NULL)
  if (!is.null(rd)) { out <- rd$outliers; res$radial_n_outliers <- if (is.data.frame(out)) nrow(out) else 0L; res$radial_b <- unname(rd$coef[1, 1]); res$radial_p <- unname(rd$coef[1, 4]) }
  if (!is.null(rd) && is.data.frame(rd$outliers) && nrow(rd$outliers) > 0 && n - nrow(rd$outliers) >= 3) { k <- which(!(m$rsid %in% rd$outliers$SNP)); o2 <- ivw_ld(k); res$radial_cleaned_b <- o2[["b"]]; res$radial_cleaned_p <- o2[["p"]] }
  # --- leave-one-SNP-out ---
  loo <- t(sapply(seq_len(n), function(j) ivw_ld(setdiff(seq_len(n), j)))); sg <- sign(full[["b"]])
  res$loo_min_p <- min(loo[, "p"]); res$loo_max_p <- max(loo[, "p"]); res$loo_all_p_lt_0.05 <- all(loo[, "p"] < 0.05); res$loo_sign_flip <- any(sign(loo[, "b"]) != sg)
  j <- which.max(abs(loo[, "b"] - full[["b"]])); res$loo_most_influential <- m$rsid[j]; res$loo_b_without_it <- loo[j, "b"]; res$loo_p_without_it <- loo[j, "p"]
  saveRDS(as.data.table(lapply(res, function(x) if (length(x)) x else NA)), of); "ok"
}
cl <- makeCluster(nw); on.exit(stopCluster(cl)); t0 <- Sys.time()
st <- unlist(parLapplyLB(cl, seq_len(nrow(hits)), work, hits = hits, od = od, outd = outd))
cat(sprintf("[%s] done in %.1f min | %s\n", format(Sys.time(), "%H:%M:%S"), as.numeric(difftime(Sys.time(), t0, units = "mins")), paste(names(table(st)), table(st), collapse = ", ")))
out <- rbindlist(lapply(list.files(outd, pattern = "rds$", full.names = TRUE), readRDS), fill = TRUE); fwrite(out, file.path(od, "hits_followup.tsv"), sep = "\t"); cat("rows written:", nrow(out), "\n")
