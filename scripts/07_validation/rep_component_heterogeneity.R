# Heterogeneity between the outcome datasets combined in the largest-sample analyses (CHIP, r2 < 0.1 instruments).
# (1) MR estimate in each component (LD-aware IVW) and Cochran's Q / I2 between the component estimates, with a random-effects (DerSimonian-Laird) combination;
# (2) Cochran's Q per instrument between the component outcome associations.
# The component loaders and disease definitions are those of rep_meta.R and rep_meta_nulls.R. Output: data/outcomes/replication/component_heterogeneity.tsv
suppressMessages(library(data.table))
sd_ <- "scripts/07_validation"
defs <- function(f) { e <- new.env(parent = globalenv()); x <- readLines(file.path(sd_, f)); x <- x[seq_len(grep("^(only|res) <- ", x)[1] - 1)]; eval(parse(text = x), e); e }
Qtest <- function(b, se) { w <- 1 / se^2; m <- sum(w * b) / sum(w); Q <- sum(w * (b - m)^2); k <- length(b); df <- k - 1
  t2 <- max(0, (Q - df) / (sum(w) - sum(w^2) / sum(w))); wr <- 1 / (se^2 + t2)
  list(b = m, se = 1 / sqrt(sum(w)), Q = Q, p = pchisq(Q, df, lower.tail = FALSE), I2 = max(0, (Q - df) / Q) * 100, b_re = sum(wr * b) / sum(wr), se_re = 1 / sqrt(sum(wr))) }
ivwR <- function(bx, by, sy, R) { O <- solve(outer(sy, sy) * R); d <- sum(bx * (O %*% bx)); b <- sum(bx * (O %*% by)) / d; r <- by - b * bx
  phi <- max(1, sqrt(sum(r * (O %*% r)) / (length(bx) - 1))); c(b, phi / sqrt(d)) }                # multiplicative random effects over the instruments
out <- list(); nm <- "CHIP_inclusive_EUR|r2=0.1"
for (f in c("rep_meta.R", "rep_meta_nulls.R")) { e <- defs(f); s <- e$iv$sets[[nm]]; R <- e$iv$R[[nm]]
  for (dz in names(e$D)) { ids <- e$D[[dz]]; if (length(ids) < 2) next
    al <- rbindlist(lapply(seq_along(ids), function(i) e$align(s, e$comp(ids[[i]][1], ids[[i]][2]))[, k := i]))
    al <- merge(al, s[, .(rsid, ea, nea, eaf, bx = beta)], by = "rsid"); al <- al[!(e$pal(ea, nea) & abs(eaf - 0.5) < 0.08)]
    est <- al[, { z <- ivwR(bx, b, se, R[rsid, rsid, drop = FALSE]); .(n = .N, b = z[1], se = z[2]) }, by = k][order(k)]
    h <- Qtest(est$b, est$se); v <- al[, if (.N > 1) Qtest(b, se)[c("p", "I2")], by = rsid]
    src <- vapply(ids, function(z) c(cat = z[2], fg = paste("FinnGen R13", z[2]), ukb = paste("UK Biobank", z[2]), pan = paste("Pan-UKB", z[2]))[[z[1]]], "")
    out[[dz]] <- data.table(disease = dz, het_components = paste(src, collapse = " / "), het_component_OR = paste(sprintf("%.2f (%.2f-%.2f)", exp(est$b), exp(est$b - 1.96 * est$se), exp(est$b + 1.96 * est$se)), collapse = " / "),
      het_Q = h$Q, het_p = h$p, het_I2 = h$I2, het_re_OR = exp(h$b_re), het_re_lo = exp(h$b_re - 1.96 * h$se_re), het_re_hi = exp(h$b_re + 1.96 * h$se_re), het_re_p = 2 * pnorm(-abs(h$b_re / h$se_re)),
      het_fe_OR = exp(h$b), het_n_variants = nrow(v), het_n_var_p05 = sum(v$p < 0.05), het_n_var_bonf = sum(v$p < 0.05 / nrow(v)), het_median_I2 = median(v$I2)) } }
o <- rbindlist(out); fwrite(o, "data/outcomes/replication/component_heterogeneity.tsv", sep = "\t")
