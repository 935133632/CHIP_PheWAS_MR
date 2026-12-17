# Reverse MR for the other CHIP-related traits (ASXL1, JAK2, PPM1D, SF3B1, SRSF2, TP53, autosomal mCA). Usage: Rscript fg_extra_reverse_mr.R <workers> [limit]
suppressMessages({library(parallel); library(data.table)})
args <- commandArgs(trailingOnly = TRUE); nw <- as.integer(args[1]); lim <- if (length(args) >= 2) as.integer(args[2]) else NA
od <- "data/outcomes/finngen_r13"; outd <- file.path(od, "mr_reverse_extra"); dir.create(outd, recursive = TRUE, showWarnings = FALSE)
inp <- readRDS(file.path(od, "reverse_input_extra.rds")); ep <- inp$ep
ep <- ep[sapply(ep$phenocode, function(c) sum(inp$exp[[c]]$p < 1e-6) >= 3)]            # >=3 IVs at the primary threshold
if (!is.na(lim)) ep <- ep[order(-num_cases)][seq_len(lim)]
cat(sprintf("[%s] endpoints with >=3 IVs: %d, workers: %d\n", format(Sys.time(), "%H:%M:%S"), nrow(ep), nw))
work <- function(i, ep, inp, outd) {
  source("scripts/02_forward_mr/mr_panel.R")
  code <- ep$phenocode[i]; of <- file.path(outd, paste0(code, ".rds")); if (file.exists(of)) return("cached")
  pal <- function(a, b) (a %in% c("A", "T") & b %in% c("A", "T")) | (a %in% c("C", "G") & b %in% c("C", "G"))
  res <- list()
  for (thr in c(1e-6, 5e-8)) {
    e <- inp$exp[[code]][p < thr]; if (nrow(e) < 3) next
    for (oc in names(inp$chip)) {
      ch <- inp$chip[[oc]]; setkey(ch, chr, pos)
      m <- merge(e, ch, by = c("chr", "pos"), suffixes = c("", ".o"))
      m <- m[(ea == ea.o & nea == nea.o) | (ea == nea.o & nea == ea.o)][!duplicated(rsid)]
      m[, by := ifelse(ea == ea.o, beta.o, -beta.o)]
      m <- m[is.finite(by) & se.o > 0 & !(pal(ea, nea) & abs(eaf - 0.5) < 0.08)]
      if (nrow(m) < 3) { res[[length(res) + 1]] <- data.table(thr = thr, outcome = oc, method = "none", nsnp = nrow(m), n_set = nrow(e), note = "fewer than 3 IVs matched"); next }
      nout <- 4 / (1 / ch$ncase[1] + 1 / ch$nctrl[1])
      r <- run_panel(m$beta, m$by, m$se, m$se.o, R = NULL, n = min(ep$n_eff[i], nout), panel = if (thr == 1e-6) "primary" else "robust", presso = FALSE, seed = i)
      r[, `:=`(thr = thr, outcome = oc, n_set = nrow(e))]; res[[length(res) + 1]] <- r
    }
  }
  out <- rbindlist(res, fill = TRUE); out[, phenocode := code]; saveRDS(out, of); "ok"
}
cl <- makeCluster(nw); on.exit(stopCluster(cl)); t0 <- Sys.time()
st <- unlist(parLapplyLB(cl, seq_len(nrow(ep)), work, ep = ep, inp = inp, outd = outd))
cat(sprintf("[%s] done in %.1f min | %s\n", format(Sys.time(), "%H:%M:%S"), as.numeric(difftime(Sys.time(), t0, units = "mins")), paste(names(table(st)), table(st), collapse = ", ")))
