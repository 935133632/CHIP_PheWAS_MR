# UKB (Pan-UKB EUR, redefined to FinnGen endpoints) and Estonian Biobank components from the FinnGen R12 + UKBB meta-analysis (European only).
# Reads the 103 CHIP IV positions (GRCh38) by remote tabix; keeps the per-study columns, not the meta columns.
# Output: data/outcomes/replication/scan_ukbmeta/<R12 endpoint>.rds
suppressMessages({library(Rsamtools); library(GenomicRanges); library(data.table)})
rd <- "data/outcomes/replication"; od <- file.path(rd, "scan_ukbmeta"); dir.create(od, recursive = TRUE, showWarnings = FALSE)
ivs <- readRDS("data/outcomes/finngen_r13/iv_positions_main.rds")
codes <- c("POLYCYTVERA", "THROMBOCYTAEMIA", "N14_PROSTHYPERPLA", "E4_HYPERPARA", "C3_MYELODYSP_SYNDR_EXALLC", "C3_BRAIN_EXALLC", "C3_GBM_EXALLC",
           "CD2_BENIGN_LEIOMYOMA_UTERI", "CD2_BENIGN_MENINGES", "C3_MELANOMA_SKIN_EXALLC", "C3_NONHODGKIN_EXALLC", "C3_SKIN_EXALLC",
           "C3_BASAL_CELL_CARCINOMA_EXALLC", "C3_AML_EXALLC", "C3_THYROID_GLAND_EXALLC", "I9_CEREBATHER", "ILD_ENDPOINTS")
arg <- commandArgs(trailingOnly = TRUE); if (length(arg)) codes <- arg
base <- "https://storage.googleapis.com/finngen-public-data-r12/meta_analysis/ukbb/summary_stats/finngen_R12_%s_meta_out.tsv.gz"
for (cd in codes) {
  out <- file.path(od, paste0(cd, ".rds")); if (file.exists(out)) { cat(cd, ": cached\n"); next }
  u <- sprintf(base, cd); tf <- TabixFile(u, index = paste0(u, ".tbi")); open(tf)
  hdr <- sub("^#", "", strsplit(headerTabix(tf)$header, "\t")[[1]]); chrs <- seqnamesTabix(tf)
  pre <- if (any(grepl("^chr", chrs))) "chr" else ""
  ln <- character(0); bad <- 0L
  for (j in seq_len(nrow(ivs))) {
    r1 <- NULL
    for (k in 1:4) {
      r1 <- tryCatch(unlist(scanTabix(tf, param = GRanges(paste0(pre, ivs$chr[j]), IRanges(ivs$pos[j], ivs$pos[j]))), use.names = FALSE), error = function(e) NULL)
      if (!is.null(r1)) break
      try(close(tf), silent = TRUE); Sys.sleep(2 * k); tf <- TabixFile(u, index = paste0(u, ".tbi")); open(tf)
    }
    if (is.null(r1)) bad <- bad + 1L else ln <- c(ln, r1)
  }
  close(tf)
  d <- if (length(ln)) fread(text = ln, header = FALSE, sep = "\t", col.names = hdr, na.strings = c("NA", "")) else data.table()
  keep <- intersect(c("CHR", "POS", "REF", "ALT", "FINNGEN_beta", "FINNGEN_sebeta", "FINNGEN_pval", "FINNGEN_af_alt", "UKBB_beta", "UKBB_sebeta", "UKBB_pval", "UKBB_af_alt",
                      "ESTBB_beta", "ESTBB_sebeta", "ESTBB_pval", "ESTBB_af_alt", "rsid"), names(d))
  saveRDS(d[, ..keep], out)
  cat(sprintf("%s: %d rows, %d failed, UKBB non-missing %d, ESTBB non-missing %d\n", cd, nrow(d), bad, if (nrow(d)) sum(is.finite(d$UKBB_beta)) else 0L, if (nrow(d) && "ESTBB_beta" %in% names(d)) sum(is.finite(d$ESTBB_beta)) else 0L))
}
