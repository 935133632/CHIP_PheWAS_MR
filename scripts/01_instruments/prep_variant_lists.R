# Variant lists used by the validation scripts and the GWAS Catalog lookup: all instruments of the four CHIP phenotypes (r2 < 0.1 and r2 < 0.001 sets).
# Output: data/outcomes/replication/iv_positions.tsv (GRCh38 chr, pos) and iv_rsids.tsv (rsid, chr, pos, ea, nea)
suppressMessages(library(data.table))
rd <- "data/outcomes/replication"; dir.create(rd, recursive = TRUE, showWarnings = FALSE)
s <- readRDS("data/outcomes/finngen_r13/iv_sets.rds")$sets
v <- unique(rbindlist(lapply(s, function(d) d[, .(rsid, chr, pos, ea, nea)])), by = "rsid")
fwrite(v, file.path(rd, "iv_rsids.tsv"), sep = "\t"); fwrite(unique(v[, .(chr, pos)])[order(chr, pos)], file.path(rd, "iv_positions.tsv"), sep = "\t")
cat("variants:", nrow(v), "\n")
