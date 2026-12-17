# Read the CHIP-exclusive L4 endpoints at the joint CHIP-excl + telomere-length instrument positions (GRCh38): one position at a time with retries, endpoints in parallel.
# Usage: Rscript mvmr_excl_scan.R <workers>   (run after mvmr_excl.R has written mvmr_CHIPexcl_TL_snps.tsv; mvmr_excl.R then finds the scans and runs the MVMR)
suppressMessages({library(parallel); library(data.table)})
nw <- as.integer(commandArgs(trailingOnly = TRUE)[1]); od <- "data/outcomes/finngen_r13"
S <- fread("data/telomere_mvmr/mvmr_CHIPexcl_TL_snps.tsv", select = c("rsid", "chr", "pos"))
hits <- fread(file.path(od, "forward_mr_hits_levels.tsv"))[exposure == "CHIP_exclusive_EUR" & L4 == TRUE, .(phenocode)]
man <- fread(file.path(od, "finngen_R13_manifest.tsv"))[phenocode %in% hits$phenocode, .(phenocode, path_https)]
sd <- file.path(od, "scan_tl_excl"); dir.create(sd, recursive = TRUE, showWarnings = FALSE)
cat(sprintf("[%s] endpoints %d, positions %d, workers %d\n", format(Sys.time(), "%H:%M:%S"), nrow(man), nrow(S), nw), flush = TRUE)
work <- function(i, man, S, sd) {
  suppressMessages({library(Rsamtools); library(GenomicRanges); library(data.table)})
  out <- file.path(sd, paste0(man$phenocode[i], ".rds")); if (file.exists(out)) return("cached")
  tf <- TabixFile(man$path_https[i]); open(tf); ln <- character(0); bad <- 0L
  for (j in seq_len(nrow(S))) {
    r1 <- NULL
    for (k in 1:4) {
      r1 <- tryCatch(unlist(scanTabix(tf, param = GRanges(as.character(S$chr[j]), IRanges(S$pos[j], S$pos[j]))), use.names = FALSE), error = function(e) NULL)
      if (!is.null(r1)) break
      try(close(tf), silent = TRUE); Sys.sleep(2 * k); tf <- TabixFile(man$path_https[i]); open(tf)
    }
    if (is.null(r1)) bad <- bad + 1L else ln <- c(ln, r1)
  }
  try(close(tf), silent = TRUE)
  if (bad > 0.1 * nrow(S)) return(paste("FAILED", bad))
  d <- if (length(ln)) fread(text = ln, header = FALSE, sep = "\t", select = c(1, 2, 3, 4, 5, 7, 9, 10, 11), col.names = c("chr", "pos", "ref", "alt", "rsid", "p", "beta", "se", "af"), na.strings = c("NA", "")) else data.table()
  saveRDS(d, out); paste("ok", nrow(d))
}
cl <- makeCluster(nw); on.exit(stopCluster(cl)); t0 <- Sys.time()
st <- unlist(parLapplyLB(cl, seq_len(nrow(man)), work, man = man, S = S, sd = sd))
cat(sprintf("[%s] done in %.1f min | %d ok, %d failed\n", format(Sys.time(), "%H:%M:%S"), as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(!grepl("FAILED", st)), sum(grepl("FAILED", st))))
