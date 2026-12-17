suppressMessages(library(data.table))
od <- "data/outcomes/finngen_r13"
x <- fread(file.path(od, "evidence_tiers.tsv"))[tier %like% "^A|^B"]
grp <- list(
  "1 MPN / PV / ET" = "myeloprolif|thrombocyth|polycyth",
  "2 Myeloid and lymphoid malignancy (AML, MDS, NHL, CLL, MGUS)" = "acute myeloid|myelodys|Liquid cancers|Non-Hodgkin|lymphocytic|Marginal zone|gammopathy|myeloma",
  "3 Brain tumours (glioma, meningioma)" = "glioblastoma|malignant neoplasm of brain|eye, brain|meningioma|meninges|skull",
  "4 Melanoma and skin cancer" = "melanoma|melanocytic|naevi|of skin|basal cell",
  "5 Prostate / male genital" = "prostate|male genital|retention of urine",
  "6 Uterine fibroids and female genital" = "leiomyoma|uterine|menorrhagia|genital tract|ovary",
  "7 Atrial fibrillation" = "atrial fibrillation",
  "8 Pulmonary fibrosis / ILD" = "pulmonary fibrosis|interstitial lung",
  "9 Parathyroid" = "parathyroid",
  "10 Thyroid cancer" = "thyroid",
  "11 Other blood and white-cell disorders" = "diseases of blood|white blood cells|purpura|blood-forming",
  "12 Cerebral atherosclerosis" = "cerebral atherosclerosis",
  "13 Aggregate cancer / neoplasm endpoints" = "^Malignant neoplasm$|wide definition|Solid cancers|Benign neoplasms")
x[, group := "14 Other (low priority: periodontitis, migraine, epilepsy, pregnancy, injury ...)"]
for (g in rev(names(grp))) x[grepl(grp[[g]], phenotype, ignore.case = TRUE), group := g]
x[, tier1 := substr(tier, 1, 1)]
s <- x[, .(endpoints = .N, tierA = sum(tier1 == "A"), tierB = sum(tier1 == "B"), exposures = paste(sort(unique(sub("_EUR", "", exposure))), collapse = "+"), top_example = phenotype[which.max(num_cases)], max_cases = max(num_cases), OR_range = sprintf("%.2f-%.2f", min(OR), max(OR))), by = group][order(group)]
print(s[, .(group, endpoints, tierA, tierB, exposures, max_cases, OR_range)], row.names = FALSE)
cat("\nexamples per group (largest-case endpoint, FinnGen code):\n")
print(x[, .SD[which.max(num_cases)], by = group][order(group), .(group = substr(group, 1, 28), phenocode, phenotype = substr(phenotype, 1, 40), cases = num_cases)], row.names = FALSE)
fwrite(x[order(group, -num_cases), .(group, exposure, tier, phenocode, phenotype, num_cases, OR = round(OR, 2), lo = round(lo, 2), hi = round(hi, 2), OR_TLadj = round(OR_TLadj, 2), n_shared, n_informative)], file.path(od, "replication_targets.tsv"), sep = "\t")
