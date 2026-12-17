# Pleiotropy check 2: drop instruments that are GWAS Catalog (P < 5e-8) associations for the endpoint's own disease, or for the outcome in FinnGen, then re-estimate.
# Catalog lookup is by exact rsID of each instrument (catalog_iv_hits.py). Endpoint -> trait matching by keyword rules (below); endpoints with no rule are reported.
suppressMessages({library(data.table)})
source("scripts/02_forward_mr/mr_panel.R")
od <- "data/outcomes/finngen_r13"
cat_ <- fread(file.path(od, "catalog_iv_hits.tsv"))
cat_ <- cat_[!grepl("clonal hematopoiesis|telomer|aging|epigenetic", efo_traits, ignore.case = TRUE)]
rules <- list(
  c("melanoma|skin|basal cell|keratinocyte|squamous", "melanoma|skin|basal cell|keratinocyte|sebaceous|epidermal"),
  c("brain|glio|cns|nervous|mening|eye_brain", "glioma|glioblastoma|central nervous|nervous system|mening"),
  c("thyroid", "thyroid|hashimoto"),
  c("leiomyoma|uter|menorr|ovar|genital|benign neoplasm", "leiomyoma|menorrhagia|ovarian|genital|uterine|benign|polyp"),
  c("prostat", "prostat"),
  c("breast", "breast"),
  c("lung|pulmon|bronch", "lung"),
  c("bladder|urin|renal|kidney", "bladder|urinary|renal"),
  c("colon|bowel|rect", "colon"),
  c("leuk|aml|lymph|myelo|thrombocyth|polycyth|mpn|mds|hematolog|haematolog|liquid", "leukemia|lymphoid|lymphoma|myeloproliferative"),
  c("malignant|cancer|neoplasm|tumou?r|carcinoma|solid", "cancer|carcinoma|neoplasm|melanoma|glioma|leukemia|lymphoid|adenocarcinoma|polyp"),
  c("coronary|heart|atrial|hypertens|cardi", "coronary|hypertens|atrial|heart|cardi"),
  c("rheumat|autoimmun", "rheumatoid|autoimmune|hashimoto"),
  c("infect|pneumon|sepsis|herpes|gonoc", "infection|sepsis|pneumon"),
  c("hyperparathyroid|parathyr", "parathyroid")
)
tr_for <- function(phen) { m <- unlist(lapply(rules, function(r) if (grepl(r[1], phen, ignore.case = TRUE)) r[2])); if (length(m)) paste(m, collapse = "|") else NA_character_ }
# L4 pairs with a telomere-adjusted estimate (CHIP, CHIP without mCA, DNMT3A CHIP); the result is read by fg_evidence_tiers.R
mv <- fread(file.path(od, "mvmr_tl_hits.tsv"))[!is.na(tl_adjusted_ok), .(phenocode, exposure)]
tiers <- merge(fread(file.path(od, "hits_followup_merged.tsv"))[, .(phenocode, exposure, phenotype, category)], mv, by = c("phenocode", "exposure"))
iv <- readRDS(file.path(od, "iv_sets.rds"))
pal <- function(a, b) (a %in% c("A", "T") & b %in% c("A", "T")) | (a %in% c("C", "G") & b %in% c("C", "G"))
res <- list()
for (i in seq_len(nrow(tiers))) {
  code <- tiers$phenocode[i]; ex <- tiers$exposure[i]; nm <- paste0(ex, "|r2=0.1"); phen <- paste(tiers$phenotype[i], code)
  rx <- tr_for(phen)
  sc <- readRDS(file.path(od, "scan", paste0(code, ".rds"))); sc[, chr := as.character(chr)]
  s <- copy(iv$sets[[nm]]); s[, chr := as.character(chr)]
  m <- merge(s, sc, by = c("chr", "pos"), suffixes = c("", ".o"), allow.cartesian = TRUE)
  m <- m[(ea == alt & nea == ref) | (ea == ref & nea == alt)]; m <- m[!duplicated(rsid)]
  m[, by := ifelse(ea == alt, beta.o, -beta.o)]
  m <- m[is.finite(by) & is.finite(se.o) & se.o > 0 & !(pal(ea, nea) & abs(eaf - 0.5) < 0.08)]
  R <- iv$R[[nm]]
  one <- function(mm) {
    r <- MendelianRandomization::mr_ivw(MendelianRandomization::mr_input(bx = mm$beta, bxse = mm$se, by = mm$by, byse = mm$se.o, correlation = R[mm$rsid, mm$rsid, drop = FALSE]))
    wm <- tryCatch(TwoSampleMR::mr_weighted_median(mm$beta, mm$by, mm$se, mm$se.o), error = function(e) list(b = NA, se = NA, pval = NA))
    list(b = r@Estimate, se = r@StdError, p = r@Pvalue, wm_b = wm$b, wm_p = wm$pval)
  }
  all_ <- one(m)
  cat_hit <- if (is.na(rx)) character(0) else unique(cat_[grepl(rx, efo_traits, ignore.case = TRUE), rsid])
  bad_c <- m[rsid %in% cat_hit]; bad_o <- m[p.o < 5e-8]
  bad <- unique(rbind(bad_c, bad_o)); k <- m[!rsid %in% bad$rsid]
  ex_ <- if (nrow(bad) > 0 && nrow(k) >= 3) one(k) else all_
  res[[i]] <- data.table(phenocode = code, exposure = ex, rule = ifelse(is.na(rx), "none", "matched"), n_iv = nrow(m), n_catalog = nrow(bad_c), n_outcome_sig = nrow(bad_o), n_removed = nrow(bad),
    removed = paste(bad$rsid, collapse = ";"), b_all = all_$b, p_all = all_$p, b_excl = ex_$b, se_excl = ex_$se, p_excl = ex_$p, wm_b_excl = ex_$wm_b, wm_p_excl = ex_$wm_p)
}
out <- rbindlist(res); out <- merge(out, tiers, by = c("phenocode", "exposure"))
out[, `:=`(same_dir = sign(b_excl) == sign(b_all), ratio = b_excl / b_all)]
fwrite(out, file.path(od, "pleio_catalog_excluded.tsv"), sep = "\t")
cat("pairs", nrow(out), "| no keyword rule:", sum(out$rule == "none"), "| with IV removed:", sum(out$n_removed > 0), "| of which via catalog:", sum(out$n_catalog > 0), "\n")
print(out[, .(pairs = .N, removed = sum(n_removed > 0), robust = sum(p_excl < 0.05 & same_dir), lost = sum(!(p_excl < 0.05 & same_dir))), by = exposure])
print(unique(out[rule == "none", .(phenotype)]), nrows = 40)
