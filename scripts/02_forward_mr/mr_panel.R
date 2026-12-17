# Shared MR method panel used by the FinnGen forward and reverse scans.
# run_panel(bx, by, sx, sy, R, n, panel, presso, seed) -> data.table, one row per method.
#   panel = "primary"   : LD-aware IVW (when R given), weighted median, weighted mode, ConMix, MR-cML, MR-RAPS, MR-Egger (+ Q)
#   panel = "robust"    : IVW, weighted median, MR-cML, MR-Egger (+ Q)
# All functions are called with explicit namespaces (MendelianRandomization masks TwoSampleMR::mr_ivw etc.).
suppressMessages({library(data.table); library(TwoSampleMR); library(MendelianRandomization); library(mr.raps); library(MRcML); library(MRPRESSO)})

.na_row <- function(method, m, note = NA_character_) data.table(method = method, nsnp = m, b = NA_real_, se = NA_real_, p = NA_real_, extra = NA_real_, note = note)

run_panel <- function(bx, by, sx, sy, R = NULL, n = NA_real_, panel = "primary", presso = FALSE, seed = 1) {
  m <- length(bx); out <- list(); set.seed(seed)
  add <- function(x) out[[length(out) + 1L]] <<- x
  safe <- function(method, expr, minsnp) { if (m < minsnp) return(add(.na_row(method, m, "too few IVs"))); r <- tryCatch(expr, error = function(e) .na_row(method, m, substr(conditionMessage(e), 1, 60))); add(r) }
  # --- IVW (LD-aware when R is supplied) and Cochran's Q ---------------------------------------------------------------
  safe("IVW", {
    if (!is.null(R) && m >= 2) {
      o <- MendelianRandomization::mr_ivw(MendelianRandomization::mr_input(bx = bx, bxse = sx, by = by, byse = sy, correlation = R))
      data.table(method = "IVW", nsnp = m, b = o@Estimate, se = o@StdError, p = o@Pvalue, extra = o@Heter.Stat[2], note = "LD-corrected")
    } else {
      o <- TwoSampleMR::mr_ivw(bx, by, sx, sy)
      data.table(method = "IVW", nsnp = m, b = o$b, se = o$se, p = o$pval, extra = pchisq(o$Q, o$Q_df, lower.tail = FALSE), note = "independent")
    }
  }, 2)
  safe("WeightedMedian", { o <- TwoSampleMR::mr_weighted_median(bx, by, sx, sy); data.table(method = "WeightedMedian", nsnp = m, b = o$b, se = o$se, p = o$pval, extra = NA_real_, note = NA_character_) }, 3)
  safe("MR-Egger", { o <- TwoSampleMR::mr_egger_regression(bx, by, sx, sy); data.table(method = "MR-Egger", nsnp = m, b = o$b, se = o$se, p = o$pval, extra = o$pval_i, note = "extra = intercept P") }, 4)
  safe("MR-cML", {
    o <- MRcML::mr_cML(b_exp = bx, b_out = by, se_exp = sx, se_out = sy, n = n, K_vec = 0:min(10, m - 2), random_start = 10, maxit = 200, random_seed = seed)
    data.table(method = "MR-cML", nsnp = m, b = o$MA_BIC_theta, se = o$MA_BIC_se, p = o$MA_BIC_p, extra = length(o$BIC_invalid), note = "extra = invalid IVs removed (BIC)")
  }, 5)
  if (panel == "primary") {
    safe("WeightedMode", { o <- TwoSampleMR::mr_weighted_mode(bx, by, sx, sy, parameters = list(nboot = 300, Cov = 0, penk = 20, phi = 1, alpha = 0.05)); data.table(method = "WeightedMode", nsnp = m, b = o$b, se = o$se, p = o$pval, extra = NA_real_, note = NA_character_) }, 4)
    safe("ConMix", {
      o <- MendelianRandomization::mr_conmix(MendelianRandomization::mr_input(bx = bx, bxse = sx, by = by, byse = sy), CIMin = -6, CIMax = 6, CIStep = 0.02)
      data.table(method = "ConMix", nsnp = m, b = o@Estimate, se = NA_real_, p = o@Pvalue, extra = length(o@Valid), note = "extra = IVs in valid mixture component")
    }, 5)
    safe("MR-RAPS", { o <- suppressWarnings(mr.raps::mr.raps(bx, by, sx, sy, over.dispersion = TRUE, loss.function = "huber")); data.table(method = "MR-RAPS", nsnp = m, b = o$beta.hat, se = o$beta.se, p = o$beta.p.value, extra = NA_real_, note = NA_character_) }, 5)
    if (presso && m >= 4) safe("MR-PRESSO", {
      d <- data.frame(bx = bx, by = by, sx = sx, sy = sy)
      o <- suppressWarnings(MRPRESSO::mr_presso(BetaOutcome = "by", BetaExposure = "bx", SdOutcome = "sy", SdExposure = "sx", OUTLIERtest = TRUE, DISTORTIONtest = FALSE, data = d, NbDistribution = 1000, SignifThreshold = 0.05))
      mm <- o$`Main MR results`; gp <- suppressWarnings(as.numeric(sub("<", "", o$`MR-PRESSO results`$`Global Test`$Pvalue)))
      i <- if (nrow(mm) >= 2 && !is.na(mm[2, "Causal Estimate"])) 2 else 1
      data.table(method = "MR-PRESSO", nsnp = m, b = mm[i, "Causal Estimate"], se = mm[i, "Sd"], p = mm[i, "P-value"], extra = gp, note = paste0(if (i == 2) "outlier-corrected" else "raw", "; extra = global test P"))
    }, 4)
  }
  rbindlist(out, fill = TRUE)
}
