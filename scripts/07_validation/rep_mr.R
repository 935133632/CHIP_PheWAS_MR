# Validation MR (largest-sample GWAS): CHIP -> disease, per replication GWAS (IV rows streamed by rep_stream.py into data/outcomes/replication/scan_raw/<acc>.tsv).
# Usage: Rscript rep_mr.R   -> data/outcomes/replication/replication_mr_all_methods.tsv
suppressMessages(library(data.table))
source("scripts/02_forward_mr/mr_panel.R")
od <- "data/outcomes"; rd <- file.path(od, "replication"); dir.create(file.path(od, "independent_validation"), recursive = TRUE, showWarnings = FALSE)
iv <- readRDS(file.path(od, "finngen_r13", "iv_sets.rds"))
sets <- grep("^(CHIP_inclusive|CHIP_exclusive|DNMT3A|TET2)_EUR", names(iv$sets), value = TRUE)
pal <- function(a, b) (a %in% c("A", "T") & b %in% c("A", "T")) | (a %in% c("C", "G") & b %in% c("C", "G"))

read_out <- function(f) {
  d <- fread(f, na.strings = c("NA", "#NA", ""))
  if (!nrow(d)) return(NULL)
  g <- function(x) if (x %in% names(d)) d[[x]] else rep(NA_real_, nrow(d))
  beta <- if ("beta" %in% names(d)) g("beta") else log(g("odds_ratio"))
  se <- g("standard_error")
  if ("ci_upper" %in% names(d)) se <- ifelse(is.finite(se), se, (log(g("ci_upper")) - log(g("ci_lower"))) / 3.92)
  data.table(chr = as.character(d$chromosome), pos = d$base_pair_location, ea = d$effect_allele, nea = d$other_allele,
             beta = beta, se = se, eaf = g("effect_allele_frequency"), p = g("p_value"), ncase = g("num_cases"), nctrl = g("num_controls"), n = g("n"))
}

files <- list.files(file.path(rd, "scan_raw"), pattern = "[.]tsv$", full.names = TRUE)
res <- list()
for (f in files) {
  acc <- sub("[.]tsv$", "", basename(f)); sc <- read_out(f)
  if (is.null(sc)) { cat(acc, ": empty\n"); next }
  sc <- sc[is.finite(beta) & is.finite(se) & se > 0]
  nout <- if (any(is.finite(sc$ncase))) 4 / (1 / median(sc$ncase, na.rm = TRUE) + 1 / median(sc$nctrl, na.rm = TRUE)) else median(sc$n, na.rm = TRUE)
  cat(sprintf("%s: %d usable rows, outcome n_eff %.0f\n", acc, nrow(sc), nout))
  for (nm in sets) {
    s <- copy(iv$sets[[nm]]); s[, chr := as.character(chr)]
    m <- merge(s, sc, by = c("chr", "pos"), suffixes = c("", ".o"))
    m <- m[(ea == ea.o & nea == nea.o) | (ea == nea.o & nea == ea.o)]
    m <- m[!duplicated(rsid)]
    m[, `:=`(by = ifelse(ea == ea.o, beta.o, -beta.o), eaf_o = ifelse(ea == ea.o, eaf.o, 1 - eaf.o))]
    m <- m[!(pal(ea, nea) & abs(eaf - 0.5) < 0.08)]
    primary <- grepl("r2=0.1$", nm)
    if (nrow(m) < 2) { res[[paste(acc, nm)]] <- data.table(acc = acc, set = nm, method = "none", nsnp = nrow(m), n_set = nrow(s), note = "fewer than 2 IVs matched"); next }
    R <- if (primary) iv$R[[nm]][m$rsid, m$rsid, drop = FALSE] else NULL
    nx <- 4 / (1 / s$ncase[1] + 1 / s$nctrl[1])
    r <- run_panel(m$beta, m$by, m$se, m$se.o, R = R, n = min(nx, nout, na.rm = TRUE), panel = if (primary) "primary" else "robust", presso = FALSE, seed = 1)
    r[, `:=`(acc = acc, set = nm, n_set = nrow(s))]; res[[paste(acc, nm)]] <- r
  }
}
out <- rbindlist(res, fill = TRUE)
fwrite(out, file.path(od, "independent_validation", "replication_mr_all_methods.tsv"), sep = "\t")
x <- out[method == "IVW" & grepl("r2=0.1$", set), .(acc, exposure = sub("\\|.*", "", set), nsnp, OR = round(exp(b), 3), lo = round(exp(b - 1.96 * se), 3), hi = round(exp(b + 1.96 * se), 3), p = signif(p, 3))]
print(x[order(exposure, acc)], row.names = FALSE)
