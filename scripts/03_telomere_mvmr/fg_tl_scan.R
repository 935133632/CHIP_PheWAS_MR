# Remote tabix scan of the FinnGen R13 hit endpoints at the joint CHIP + telomere-length MVMR instrument positions (GRCh38).
# Usage: Rscript fg_tl_scan.R <workers>
suppressMessages({library(parallel); library(data.table)})
nw <- as.integer(commandArgs(trailingOnly = TRUE)[1])
od <- "data/outcomes/finngen_r13"; sd <- file.path(od, "scan_tl"); dir.create(sd, recursive = TRUE, showWarnings = FALSE)
ex <- "data/telomere_mvmr"
snps <- unique(rbindlist(lapply(c("CHIP", "DNMT3A"), function(n) fread(file.path(ex, sprintf("mvmr_%s_TL_snps.tsv", n)), select = "rsid")))$rsid)
k <- fread("data/telomere_mvmr/rsid_effects_GCST90165267.tsv", select = c("rsid", "chromosome", "base_pair_location"))[rsid %in% snps][!duplicated(rsid)]
ivs <- k[, .(rsid, chr = chromosome, pos = base_pair_location)][order(chr, pos)]
cat(sprintf("[%s] MVMR instruments: %d rsIDs, positions found: %d\n", format(Sys.time(), "%H:%M:%S"), length(snps), nrow(ivs)))
saveRDS(ivs, file.path(od, "mvmr_iv_positions.rds"))
hits <- fread(file.path(od, "hits_followup_merged.tsv")); eps <- unique(hits$phenocode)
m <- fread(file.path(od, "finngen_R13_manifest.tsv"))[phenocode %in% eps, .(phenocode, path_https)]
cat(sprintf("endpoints: %d, workers: %d\n", nrow(m), nw))
work <- function(i, m, ivs, sd) {
  suppressMessages({library(Rsamtools); library(GenomicRanges); library(data.table)})
  code <- m$phenocode[i]; out <- file.path(sd, paste0(code, ".rds")); if (file.exists(out)) return("cached")
  for (att in 1:3) {
    ok <- tryCatch({
      ln <- unlist(scanTabix(TabixFile(m$path_https[i]), param = GRanges(as.character(ivs$chr), IRanges(ivs$pos, ivs$pos))), use.names = FALSE)
      d <- if (length(ln)) fread(text = ln, header = FALSE, sep = "\t", select = c(1, 2, 3, 4, 5, 7, 9, 10, 11), col.names = c("chr", "pos", "ref", "alt", "rsid", "p", "beta", "se", "af"), na.strings = c("NA", "")) else data.table()
      saveRDS(d, out); TRUE
    }, error = function(e) FALSE)
    if (ok) return("ok"); Sys.sleep(5 * att)
  }
  "FAILED"
}
cl <- makeCluster(nw); on.exit(stopCluster(cl)); t0 <- Sys.time()
st <- unlist(parLapplyLB(cl, seq_len(nrow(m)), work, m = m, ivs = ivs, sd = sd))
cat(sprintf("[%s] done in %.1f min | %s\n", format(Sys.time(), "%H:%M:%S"), as.numeric(difftime(Sys.time(), t0, units = "mins")), paste(names(table(st)), table(st), collapse = ", ")))
