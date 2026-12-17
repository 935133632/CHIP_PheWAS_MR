# Pan-UKB (GRCh37, tabix on S3): read the 103 CHIP IV positions for the target phenotypes.
# Output: data/outcomes/replication/scan_pan/<trait_type>-<phenocode>-<sex>.tsv (header + rows, EUR columns kept as-is).
suppressMessages({library(Rsamtools); library(GenomicRanges); library(data.table)})
rd <- "data/outcomes/replication"; od <- file.path(rd, "scan_pan"); dir.create(od, recursive = TRUE, showWarnings = FALSE)
iv <- fread(file.path(rd, "iv_rsids_grch37.tsv"))
targets <- c("phecode-200-both_sexes", "phecode-200.1-both_sexes", "icd10-D46-both_sexes", "phecode-172.1-both_sexes", "phecode-172-both_sexes",
             "phecode-202.2-both_sexes", "phecode-191.1-both_sexes", "phecode-225.1-both_sexes", "phecode-218.1-females", "phecode-193-both_sexes",
             "phecode-252.1-both_sexes", "phecode-600-males", "phecode-433.12-both_sexes", "phecode-204.12-both_sexes", "phecode-204.2-both_sexes",
             "phecode-427.2-both_sexes", "phecode-172.21-both_sexes")
arg <- commandArgs(trailingOnly = TRUE); if (length(arg)) targets <- arg
for (t in targets) {
  out <- file.path(od, paste0(t, ".tsv")); if (file.exists(out)) { cat(t, ": cached\n"); next }
  url <- sprintf("https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/%s.tsv.bgz", t)
  idx <- sprintf("https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files_tabix/%s.tsv.bgz.tbi", t)
  hdr <- tryCatch(strsplit(readLines(gzcon(url(url, "rb")), n = 1), "\t")[[1]], error = function(e) NULL)
  ln <- character(0); bad <- 0L
  tf <- TabixFile(url, index = idx); open(tf)
  for (j in seq_len(nrow(iv))) {
    r1 <- NULL
    for (k in 1:4) {
      r1 <- tryCatch(unlist(scanTabix(tf, param = GRanges(iv$chr37[j], IRanges(iv$pos37[j], iv$pos37[j]))), use.names = FALSE), error = function(e) NULL)
      if (!is.null(r1)) break
      try(close(tf), silent = TRUE); Sys.sleep(2 * k); tf <- TabixFile(url, index = idx); open(tf)
    }
    if (is.null(r1)) bad <- bad + 1L else ln <- c(ln, r1)
  }
  close(tf)
  if (is.null(hdr)) { cat(t, ": header read failed\n"); next }
  writeLines(c(paste(hdr, collapse = "\t"), ln), out)
  cat(sprintf("%s: %d rows, %d positions failed\n", t, length(ln), bad))
}
