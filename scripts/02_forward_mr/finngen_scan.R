# Remote tabix scan of FinnGen R13 summary statistics at the CHIP instrument positions (GRCh38).
# Usage: Rscript finngen_scan.R <n_workers> <min_cases> [limit]
suppressMessages({library(parallel); library(data.table)})
args <- commandArgs(trailingOnly = TRUE); nw <- as.integer(args[1]); minc <- as.numeric(args[2]); lim <- if (length(args) >= 3) as.integer(args[3]) else NA
od <- "data/outcomes/finngen_r13"; sd <- file.path(od, "scan"); dir.create(sd, recursive = TRUE, showWarnings = FALSE)
m <- fread(file.path(od, "finngen_R13_manifest.tsv")); m[, num_cases := as.numeric(num_cases)]
m <- m[num_cases >= minc][order(-num_cases)]; if (!is.na(lim)) m <- m[seq_len(lim)]
ivf <- list.files("data/kessler2022/iv", pattern = "^IV_(CHIP_inclusive_EUR|CHIP_exclusive_EUR|DNMT3A_EUR|TET2_EUR)_p5e-08_.*tsv$", full.names = TRUE)
ivs <- unique(rbindlist(lapply(ivf, fread))[, .(chr = chromosome, pos = base_pair_location)])[order(chr, pos)]
saveRDS(ivs, file.path(od, "iv_positions_main.rds"))
cat(sprintf("[%s] endpoints: %d (cases>=%g), positions: %d, workers: %d\n", format(Sys.time(), "%H:%M:%S"), nrow(m), minc, nrow(ivs), nw))
work <- function(i, m, ivs, sd) {
  suppressMessages({library(Rsamtools); library(GenomicRanges); library(data.table)})
  code <- m$phenocode[i]; out <- file.path(sd, paste0(code, ".rds"))
  if (file.exists(out)) return(c(code, "cached", NA))
  t0 <- Sys.time()
  for (att in 1:3) {
    r <- tryCatch({
      tb <- TabixFile(m$path_https[i])
      ln <- unlist(scanTabix(tb, param = GRanges(as.character(ivs$chr), IRanges(ivs$pos, ivs$pos))), use.names = FALSE)
      d <- if (length(ln)) fread(text = ln, header = FALSE, sep = "\t", select = c(1, 2, 3, 4, 5, 7, 9, 10, 11), col.names = c("chr", "pos", "ref", "alt", "rsid", "p", "beta", "se", "af"), na.strings = c("NA", "")) else data.table()
      saveRDS(d, out); nrow(d)
    }, error = function(e) NULL)
    if (!is.null(r)) return(c(code, "ok", sprintf("%d rows, %.0fs", r, as.numeric(difftime(Sys.time(), t0, units = "secs")))))
    Sys.sleep(5 * att)
  }
  c(code, "FAILED", NA)
}
cl <- makeCluster(nw); on.exit(stopCluster(cl))
t0 <- Sys.time()
res <- parLapplyLB(cl, seq_len(nrow(m)), work, m = m, ivs = ivs, sd = sd)
res <- as.data.table(do.call(rbind, res)); setnames(res, c("phenocode", "status", "info"))
cat(sprintf("[%s] done in %.1f min\n", format(Sys.time(), "%H:%M:%S"), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
print(res[, .N, by = status]); fwrite(res, file.path(od, "scan_status_last_run.tsv"), sep = "\t")
cov <- rbindlist(lapply(res[status %in% c("ok", "cached")]$phenocode, function(c) { d <- readRDS(file.path(sd, paste0(c, ".rds"))); data.table(phenocode = c, n_rows = nrow(d), n_pos = if (nrow(d)) uniqueN(d[, paste(chr, pos)]) else 0L) }))
cat(sprintf("positions requested: %d | median positions found per endpoint: %g (min %g, max %g)\n", nrow(ivs), median(cov$n_pos), min(cov$n_pos), max(cov$n_pos)))
