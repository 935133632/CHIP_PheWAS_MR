suppressMessages(library(data.table))
od <- "data/outcomes/finngen_r13"
f <- fread(file.path(od, "hits_followup_merged.tsv"))                       # L4 hits + MR-PRESSO / Radial / LOO
mv <- fread(file.path(od, "mvmr_tl_hits.tsv"))[, .(phenocode, exposure, b_chip_mv, p_chip_mv, condF_chip, b_tl_mv, p_tl_mv, tl_adjusted_ok, ratio_mv_uv)]
co <- fread(file.path(od, "coloc_by_endpoint.tsv"))[, .(phenocode, n_informative, n_shared, n_moderate, n_distinct, shared_loci)]
rv <- fread(file.path(od, "reverse_mr_primary_table.tsv"))
rv <- rv[outcome == "CHIP", .(phenocode, rev_nsnp = nsnp, rev_b = b_ivw, rev_p = p_ivw, rev_fdr = fdr_ivw)]
x <- Reduce(function(a, b) merge(a, b, by = intersect(names(a), names(b)), all.x = TRUE), list(f[, .(phenocode, exposure, phenotype, category, num_cases, nsnp_ivw, b_ivw, se_ivw, p_ivw, fdr_ivw, presso_global_p, radial_n_outliers, loo_sign_flip, loo_max_p, L5)], mv))
x <- merge(x, co, by = "phenocode", all.x = TRUE); x <- merge(x, rv, by = "phenocode", all.x = TRUE)
x[, `:=`(OR = exp(b_ivw), lo = exp(b_ivw - 1.96 * se_ivw), hi = exp(b_ivw + 1.96 * se_ivw), OR_TLadj = exp(b_chip_mv))]
x[, coloc_support := fifelse(is.na(n_informative) | n_informative == 0, "none (no signal at CHIP loci)", fifelse(n_shared >= 1, paste0("shared at ", n_shared, " loci"), fifelse(n_moderate >= 1, "moderate only", "no shared locus")))]
x[, rev_flag := fifelse(is.na(rev_fdr), "not analysable", fifelse(rev_fdr < 0.05, "reverse significant", "reverse null"))]
x[, bidirectional := rev_flag == "reverse significant"]
# horizontal-pleiotropy check (fg_pleio_catalog.R): instruments removed if significant for the outcome in FinnGen or a GWAS Catalog association of the endpoint's disease
pl <- fread(file.path(od, "pleio_catalog_excluded.tsv"))[, .(phenocode, exposure, pleio_n_removed = n_removed, pleio_b_excl = b_excl, pleio_se_excl = se_excl, pleio_p_excl = p_excl, pleio_same_dir = same_dir)]
x <- merge(x, pl, by = c("phenocode", "exposure"), all.x = TRUE)
x[, pleio_ok := !is.na(pleio_p_excl) & pleio_p_excl < 0.05 & pleio_same_dir]
x[, OR_pleio_excl := exp(pleio_b_excl)]
x[, tier := fifelse(tl_adjusted_ok & pleio_ok & n_shared >= 1, "A: robust to TL adjustment and to excluding known susceptibility loci, shared locus",
            fifelse(tl_adjusted_ok & pleio_ok, "B: robust to TL adjustment and to excluding known susceptibility loci, no locus-level confirmation",
                    "C: attenuated by TL adjustment or by excluding known susceptibility loci"))]
x[is.na(tl_adjusted_ok), tier := ""]                                             # TET2: too few instruments for TL-adjusted MVMR, not tiered
x[is.na(n_shared) & tl_adjusted_ok & pleio_ok, tier := "B: robust to TL adjustment and to excluding known susceptibility loci, no locus-level confirmation"]
fwrite(x, file.path(od, "evidence_tiers.tsv"), sep = "\t")
cat("===== evidence tiers per exposure =====\n"); print(dcast(x[, .N, by = .(exposure, tier)], tier ~ exposure, value.var = "N", fill = 0))
y <- x[exposure == "CHIP_inclusive_EUR"][order(tier, p_ivw)]
cat("\n===== CHIP_inclusive Tier A =====\n")
print(y[grepl("^A", tier), .(phenotype = substr(phenotype, 1, 38), cases = num_cases, OR = round(OR, 2), lo = round(lo, 2), hi = round(hi, 2), OR_TLadj = round(OR_TLadj, 2), shared = n_shared, informative = n_informative, rev = substr(rev_flag, 1, 12))], row.names = FALSE, nrows = 60)
cat("\n===== CHIP_inclusive Tier B (no locus-level confirmation: outcome underpowered or no shared locus) =====\n")
print(y[grepl("^B", tier), .(phenotype = substr(phenotype, 1, 38), cases = num_cases, OR = round(OR, 2), OR_TLadj = round(OR_TLadj, 2), informative = n_informative, shared = n_shared, distinct = n_distinct, coloc = substr(coloc_support, 1, 28))], row.names = FALSE, nrows = 60)
