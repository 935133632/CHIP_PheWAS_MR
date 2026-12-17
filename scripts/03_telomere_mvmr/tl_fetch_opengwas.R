# Telomere-length (ieu-b-4879) instruments, and the telomere-length and MPN (ebi-a-GCST90000032) associations of all candidate instruments, from OpenGWAS.
# Needs the environment variable OPENGWAS_JWT (personal OpenGWAS token). Output folder: data/telomere_mvmr
suppressMessages({library(ieugwasr); library(data.table)})
od <- "data/telomere_mvmr"; dir.create(od, recursive = TRUE, showWarnings = FALSE)
tl <- tophits(id = "ieu-b-4879", pval = 5e-8, r2 = 0.001, kb = 10000, clump = 1); saveRDS(tl, file.path(od, "tl_tophits.rds")); cat("telomere-length instruments:", nrow(tl), "\n")
chip <- unique(rbindlist(lapply(list.files("data/kessler2022/iv", pattern = "^IV_.*_EUR_p5e-08_.*tsv$", full.names = TRUE), fread))$rsid)
u <- unique(c(chip, tl$rsid)); writeLines(u, file.path(od, "rsid_union.txt")); cat("candidate rsIDs:", length(u), "\n")
for (id in c("ieu-b-4879", "ebi-a-GCST90000032")) {
  x <- rbindlist(lapply(split(u, ceiling(seq_along(u) / 50)), function(v) as.data.table(associations(variants = v, id = id, proxies = 0))), fill = TRUE)
  x[, `:=`(beta = as.numeric(beta), se = as.numeric(se), p = as.numeric(p), eaf = as.numeric(eaf))]
  saveRDS(x, file.path(od, sprintf("union_%s.rds", id))); cat(id, "rows:", nrow(x), "\n")
}
