suppressMessages(library(data.table))
od <- "data/outcomes/finngen_r13"
c1 <- fread(file.path(od, "coloc_pairs.tsv")); ep <- fread(file.path(od, "endpoints_analysis.tsv"))[, .(phenocode, phenotype, num_cases)]
c1 <- merge(c1, ep, by = "phenocode", all.x = TRUE)
cat("pairs:", nrow(c1), "| with results (PP.H4):", sum(!is.na(c1$PP.H4)), "| notes:", paste(names(table(c1$note)), table(c1$note), collapse = "; "), "\n")
c1[, informative := minP_chip < 5e-8 & minP_out < 1e-4]
c1[, PP4 := pmax(PP.H4, susie_maxPP4, na.rm = TRUE)]; c1[is.infinite(PP4), PP4 := PP.H4]
c1[, call := fifelse(!informative, "outcome has no signal (uninformative)", fifelse(PP4 >= 0.8, "shared (PP4>=0.8)", fifelse(PP4 >= 0.5, "moderate (0.5-0.8)", fifelse(PP.H3 >= 0.8, "distinct variants (PP.H3>=0.8)", "inconclusive"))))]
cat("\nall endpoint-locus pairs by call:\n"); print(c1[, .N, by = call][order(-N)])
cat("\nSuSiE evidence: pairs with coloc.susie result:", sum(!is.na(c1$susie_maxPP4)), "| where susie PP4>=0.8 but abf PP.H4<0.8:", sum(c1$susie_maxPP4 >= 0.8 & c1$PP.H4 < 0.8, na.rm = TRUE), "\n")
e <- c1[, .(n_loci = .N, n_informative = sum(informative, na.rm = TRUE), n_shared = sum(call == "shared (PP4>=0.8)"), n_moderate = sum(call == "moderate (0.5-0.8)"), n_distinct = sum(call == "distinct variants (PP.H3>=0.8)"), shared_loci = paste(locus[call == "shared (PP4>=0.8)"], collapse = ",")), by = .(phenocode, phenotype, num_cases)]
cat("\nendpoints (", nrow(e), ") with >=1 shared locus (PP4>=0.8):", sum(e$n_shared >= 1), "| >=1 shared or moderate:", sum(e$n_shared + e$n_moderate >= 1), "| no informative locus:", sum(e$n_informative == 0), "\n")
cat("\nshared-locus counts by locus (lead SNP) over all endpoints:\n"); print(c1[call == "shared (PP4>=0.8)", .N, by = locus][order(-N)][1:10])
cat("\ntop endpoints by number of shared loci:\n"); print(e[order(-n_shared, -n_moderate)][1:30, .(phenotype = substr(phenotype, 1, 40), cases = num_cases, n_informative, n_shared, n_moderate, n_distinct, shared_loci = substr(shared_loci, 1, 40))], row.names = FALSE)
fwrite(e, file.path(od, "coloc_by_endpoint.tsv"), sep = "\t"); fwrite(c1, file.path(od, "coloc_pairs_annotated.tsv"), sep = "\t")
