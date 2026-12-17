# [Null-result validation] Largest-sample check of the non-significant cardiovascular, respiratory, infection and liver endpoints. Largest-sample validation (combined estimate) per disease: fixed-effect inverse-variance meta of the outcome summary statistics at the CHIP IV positions, then MR.
# Components (European only): FinnGen R13 (own scan), MVP EUR (GCST9047xxxx), UKB (Pan-UKB EUR redefined to FinnGen endpoints, from the FinnGen R12 + UKBB meta files),
# Pan-UKB (MPN only), consortium GWAS (GBMI IPF / thyroid cancer). Consortia that already contain a cohort are never combined with that cohort again.
# Output: data/outcomes/replication/nulls_noTERT_combined_mr_all_methods.tsv, nulls_noTERT_combined_summary.tsv
suppressMessages(library(data.table))
source("scripts/02_forward_mr/mr_panel.R")
od <- "data/outcomes"; rd <- file.path(od, "replication")
iv <- readRDS(file.path(od, "finngen_r13", "iv_sets.rds"))
sets <- grep("^(CHIP_inclusive|CHIP_exclusive|DNMT3A|TET2)_EUR", names(iv$sets), value = TRUE)
ivmap <- merge(fread(file.path(rd, "iv_rsids.tsv"))[, .(rsid, chr, pos)], fread(file.path(rd, "iv_rsids_grch37.tsv")), by = "rsid")   # GRCh38 chr/pos <-> GRCh37 pos
pal <- function(a, b) (a %in% c("A", "T") & b %in% c("A", "T")) | (a %in% c("C", "G") & b %in% c("C", "G"))

# ---- component loaders: each returns chr (chr), pos (GRCh38), ea, nea, beta, se on the log-OR scale
ld_cat <- function(acc) {                       # GWAS Catalog harmonised file (MVP: OR + CI; others beta + SE)
  d <- fread(file.path(rd, "scan_raw", paste0(acc, ".tsv")), na.strings = c("NA", "#NA", ""))
  g <- function(x) if (x %in% names(d)) d[[x]] else rep(NA_real_, nrow(d))
  beta <- if ("beta" %in% names(d)) g("beta") else log(g("odds_ratio"))
  se <- g("standard_error"); if ("ci_upper" %in% names(d)) se <- ifelse(is.finite(se), se, (log(g("ci_upper")) - log(g("ci_lower"))) / 3.92)
  data.table(chr = as.character(d$chromosome), pos = d$base_pair_location, ea = d$effect_allele, nea = d$other_allele, beta = beta, se = se)
}
ld_fg13 <- function(code) { d <- readRDS(file.path(od, "finngen_r13", "scan", paste0(code, ".rds"))); data.table(chr = as.character(d$chr), pos = d$pos, ea = d$alt, nea = d$ref, beta = d$beta, se = d$se) }
ld_ukbm <- function(code) { d <- readRDS(file.path(rd, "scan_ukbmeta", paste0(code, ".rds"))); data.table(chr = as.character(d$CHR), pos = d$POS, ea = d$ALT, nea = d$REF, beta = d$UKBB_beta, se = d$UKBB_sebeta) }
ld_pan <- function(nm) {                        # Pan-UKB, GRCh37 -> GRCh38 through the IV rsid table
  d <- fread(file.path(rd, "scan_pan", paste0(nm, ".tsv")), na.strings = c("NA", ""))
  m <- merge(d[, .(chr37 = as.character(chr), pos37 = pos, ref, alt, beta = beta_EUR, se = se_EUR)], ivmap[, .(chr38 = as.character(chr), pos38 = pos, chr37 = as.character(chr37), pos37)], by = c("chr37", "pos37"))
  m[, .(chr = chr38, pos = pos38, ea = alt, nea = ref, beta, se)]
}
comp <- function(type, id) switch(type, cat = ld_cat(id), fg = ld_fg13(id), ukb = ld_ukbm(id), pan = ld_pan(id))

# ---- disease definitions: list of components (type, id)
D <- list(
  "Coronary artery disease (Aragam + MVP + FinnGen)" = list(c("cat", "GCST90132314"), c("cat", "GCST90475929"), c("fg", "I9_CHD")),
  "Heart failure (GBMI + MVP)"  = list(c("cat", "GCST90399713"), c("cat", "GCST90475981")),
  "Ischaemic stroke (GIGASTROKE)" = list(c("cat", "GCST90104540")),
  "Any stroke (GIGASTROKE)"     = list(c("cat", "GCST90104539")),
  "COPD (GBMI + MVP)"           = list(c("cat", "GCST90399694"), c("cat", "GCST90476027")),
  "Pneumonia (UKB-FinnGen + MVP)" = list(c("cat", "GCST90624053"), c("cat", "GCST90480245")),
  "Sepsis (UKB-FinnGen + MVP)"  = list(c("cat", "GCST90270871"), c("cat", "GCST90477021")),
  "Liver cirrhosis (FinnGen + UKB + MVP)" = list(c("cat", "GCST90476081"), c("fg", "K11_FIBROCHIRLIV"), c("ukb", "K11_FIBROCHIRLIV")))

align <- function(ivset, cp) {                  # one component aligned to the IV effect allele
  s <- copy(ivset); s[, chr := as.character(chr)]
  m <- merge(s[, .(rsid, chr, pos, ea, nea, eaf)], cp[is.finite(beta) & is.finite(se) & se > 0], by = c("chr", "pos"), suffixes = c("", ".o"))
  m <- m[(ea == ea.o & nea == nea.o) | (ea == nea.o & nea == ea.o)]
  m[, b := ifelse(ea == ea.o, beta, -beta)]
  m[, .SD[which.min(se)], by = rsid][, .(rsid, b, se)]
}
res <- list(); cover <- list()
for (dz in names(D)) {
  cps <- tryCatch(lapply(D[[dz]], function(x) comp(x[1], x[2])), error = function(e) { cat(dz, ": load failed -", conditionMessage(e), "\n"); NULL })
  if (is.null(cps)) next
  for (nm in sets) {
    s <- iv$sets[[nm]]
    al <- lapply(cps, function(cp) align(s, cp))
    all <- rbindlist(lapply(seq_along(al), function(i) al[[i]][, k := i]))
    mt <- all[, .(by = sum(b / se^2) / sum(1 / se^2), sy = 1 / sqrt(sum(1 / se^2)), ncomp = .N), by = rsid]
    m <- merge(s[, .(rsid, chr, pos, ea, nea, eaf, beta, se)], mt, by = "rsid")
    m <- m[!(pal(ea, nea) & abs(eaf - 0.5) < 0.08)]
    m <- m[!(chr == "5" & pos > 750000 & pos < 1800000)]   # TERT region removed
    primary <- grepl("r2=0.1$", nm)
    cover[[paste(dz, nm)]] <- data.table(disease = dz, set = nm, n_set = nrow(s), n_iv = nrow(m), comp_cover = paste(sapply(al, nrow), collapse = "/"))
    if (nrow(m) < 2) next
    R <- if (primary) iv$R[[nm]][m$rsid, m$rsid, drop = FALSE] else NULL
    nx <- 4 / (1 / s$ncase[1] + 1 / s$nctrl[1])
    r <- run_panel(m$beta, m$by, m$se, m$sy, R = R, n = nx, panel = if (primary) "primary" else "robust", presso = FALSE, seed = 1)
    r[, `:=`(disease = dz, set = nm, n_set = nrow(s))]; res[[paste(dz, nm)]] <- r
  }
  cat(dz, "done\n")
}
out <- rbindlist(res, fill = TRUE); fwrite(out, file.path(rd, "nulls_noTERT_combined_mr_all_methods.tsv"), sep = "\t")
cv <- rbindlist(cover); fwrite(cv, file.path(rd, "nulls_noTERT_combined_iv_coverage.tsv"), sep = "\t")
f <- function(b, se) sprintf("%.2f (%.2f-%.2f)", exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se))
x <- merge(out[method == "IVW" & grepl("r2=0.1$", set), .(disease, exposure = sub("\\|.*", "", set), b, se, p, nsnp)], cv[grepl("r2=0.1$", set), .(disease, exposure = sub("\\|.*", "", set), comp_cover)], by = c("disease", "exposure"))
x[, `:=`(OR = f(b, se), p = signif(p, 3))]
fwrite(x, file.path(rd, "nulls_noTERT_combined_summary.tsv"), sep = "\t")
for (ex in unique(x$exposure)) { cat("\n=====", ex, "=====\n"); print(x[exposure == ex, .(disease, nsnp, comp_cover, OR, p)], row.names = FALSE) }
