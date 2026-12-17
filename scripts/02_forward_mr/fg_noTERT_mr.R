# Sensitivity for every endpoint: drop instruments in the TERT region (chr5:0.75-1.80 Mb, GRCh38), refit LD-aware IVW, weighted median, MR-cML.
suppressMessages({library(parallel); library(data.table)})
nw <- as.integer(commandArgs(trailingOnly = TRUE)[1])
od <- "data/outcomes/finngen_r13"
ep <- fread(file.path(od, "endpoints_analysis.tsv"))[type == "binary"]
work <- function(i, ep, od) {
  source("scripts/02_forward_mr/mr_panel.R")
  code <- ep$phenocode[i]; sc <- readRDS(file.path(od, "scan", paste0(code, ".rds"))); iv <- readRDS(file.path(od, "iv_sets.rds"))
  if (nrow(sc) == 0) return(NULL)
  sc[, chr := as.character(chr)]; setkey(sc, chr, pos); res <- list()
  pal <- function(a, b) (a %in% c("A", "T") & b %in% c("A", "T")) | (a %in% c("C", "G") & b %in% c("C", "G"))
  for (nm in grep("r2=0.1$", names(iv$sets), value = TRUE)) {
    s <- copy(iv$sets[[nm]]); s[, chr := as.character(chr)]
    m <- merge(s, sc, by = c("chr", "pos"), suffixes = c("", ".o"), allow.cartesian = TRUE)
    m <- m[(ea == alt & nea == ref) | (ea == ref & nea == alt)][!duplicated(rsid)]
    m[, by := ifelse(ea == alt, beta.o, -beta.o)]
    m <- m[is.finite(by) & se.o > 0 & !(pal(ea, nea) & abs(eaf - 0.5) < 0.08)]
    m <- m[!(chr == "5" & pos > 750000 & pos < 1800000)]
    if (nrow(m) < 3) next
    R <- iv$R[[nm]][m$rsid, m$rsid, drop = FALSE]; nx <- 4 / (1 / s$ncase[1] + 1 / s$nctrl[1])
    r <- run_panel(m$beta, m$by, m$se, m$se.o, R = R, n = min(nx, ep$n_eff[i]), panel = "robust", presso = FALSE, seed = i)
    r[, `:=`(set = nm, phenocode = code, n_set = nrow(s))]; res[[nm]] <- r
  }
  rbindlist(res, fill = TRUE)
}
cl <- makeCluster(nw); on.exit(stopCluster(cl)); t0 <- Sys.time()
out <- rbindlist(parLapplyLB(cl, seq_len(nrow(ep)), work, ep = ep, od = od), fill = TRUE)
fwrite(out, file.path(od, "forward_mr_noTERT.tsv"), sep = "\t")
cat(sprintf("done in %.1f min, rows %d\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), nrow(out)))
