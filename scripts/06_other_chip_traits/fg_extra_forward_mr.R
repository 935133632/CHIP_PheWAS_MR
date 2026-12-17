# Forward MR for the other CHIP-related traits (ASXL1, JAK2, PPM1D, SF3B1, SRSF2, TP53, autosomal mCA). Usage: Rscript fg_extra_forward_mr.R <workers> [limit]
suppressMessages({library(parallel); library(data.table)})
args <- commandArgs(trailingOnly = TRUE); nw <- as.integer(args[1]); lim <- if (length(args) >= 2) as.integer(args[2]) else NA
od <- "data/outcomes/finngen_r13"; outd <- file.path(od, "mr_forward_extra"); dir.create(outd, recursive = TRUE, showWarnings = FALSE)
ep <- fread(file.path(od, "endpoints_analysis.tsv"))
ep <- ep[phenocode %in% sub("[.]rds$", "", list.files(file.path(od, "scan_extra")))]          # only scanned endpoints
if (!is.na(lim)) ep <- ep[order(-num_cases)][seq_len(lim)]
cat(sprintf("[%s] endpoints to analyse: %d, workers: %d\n", format(Sys.time(), "%H:%M:%S"), nrow(ep), nw))
work <- function(i, ep, od, outd) {
  source("scripts/02_forward_mr/mr_panel.R")
  code <- ep$phenocode[i]; of <- file.path(outd, paste0(code, ".rds"))
  if (file.exists(of)) return("cached")
  sc <- readRDS(file.path(od, "scan_extra", paste0(code, ".rds"))); iv <- readRDS(file.path(od, "iv_sets_extra.rds"))
  res <- list(); nout <- ep$n_eff[i]
  if (nrow(sc) == 0) { saveRDS(data.table(), of); return("empty") }
  sc[, chr := as.character(chr)]; setkey(sc, chr, pos)
  pal <- function(a, b) (a %in% c("A", "T") & b %in% c("A", "T")) | (a %in% c("C", "G") & b %in% c("C", "G"))
  for (nm in names(iv$sets)) {
    s <- copy(iv$sets[[nm]]); s[, chr := as.character(chr)]
    m <- merge(s, sc, by = c("chr", "pos"), suffixes = c("", ".o"), allow.cartesian = TRUE)
    m <- m[(ea == alt & nea == ref) | (ea == ref & nea == alt)]
    m <- m[!duplicated(rsid)]
    m[, `:=`(by = ifelse(ea == alt, beta.o, -beta.o), eaf_o = ifelse(ea == alt, af, 1 - af))]
    m <- m[is.finite(by) & is.finite(se.o) & se.o > 0 & !(pal(ea, nea) & abs(eaf - 0.5) < 0.08)]
    primary <- grepl("r2=0.1$", nm); n_set <- nrow(s)
    if (nrow(m) < 2) { res[[nm]] <- data.table(set = nm, method = "none", nsnp = nrow(m), n_set = n_set, note = "fewer than 2 IVs matched"); next }
    R <- if (primary) iv$R[[nm]][m$rsid, m$rsid, drop = FALSE] else NULL
    nx <- 4 / (1 / s$ncase[1] + 1 / s$nctrl[1]); r <- run_panel(m$beta, m$by, m$se, m$se.o, R = R, n = min(nx, nout), panel = if (primary) "primary" else "robust", presso = FALSE, seed = i)
    r[, `:=`(set = nm, n_set = n_set)]; res[[nm]] <- r
  }
  out <- rbindlist(res, fill = TRUE); out[, phenocode := code]; saveRDS(out, of); "ok"
}
cl <- makeCluster(nw); on.exit(stopCluster(cl)); t0 <- Sys.time()
st <- unlist(parLapplyLB(cl, seq_len(nrow(ep)), work, ep = ep, od = od, outd = outd))
cat(sprintf("[%s] done in %.1f min | %s\n", format(Sys.time(), "%H:%M:%S"), as.numeric(difftime(Sys.time(), t0, units = "mins")), paste(names(table(st)), table(st), collapse = ", ")))
