###############################################################################
# analyse_strata_paired_point_tests.R
#
# CLASSICAL (NON-BOOTSTRAP) PAIRED HYPOTHESIS TESTS ON THE POINT ESTIMATES
# ---------------------------------------------------------------------
# Companion to the bootstrap inference in
# analyse_strata_paired_bootstrap_cohort_tracer_realign(_bca).R.
#
# Instead of resampling, this script tests the SINGLE-RUN point estimates
# directly. For each participant we have the pooled-model and
# stratified-model estimated age of A+ onset (EAOA), and their paired
# difference diff_single = (stratified - pooled). The question asked here
# is the classical paired one: do the pooled and stratified estimates
# differ, on average / in location, and by how much (with confidence
# intervals that come from the test theory, NOT from bootstrapping)?
#
# For each (A+ definition x processing pipeline x stratifying variable),
# both at the whole-comparison level and within each stratum level, it
# reports:
#
#   PARAMETRIC
#     * Paired t-test on diff_single (equivalently a one-sample t-test of
#       the differences against 0): t, df, p, and the t-based 95% CI on
#       the MEAN difference in years.
#     * Cohen's dz = mean(diff)/sd(diff) with a large-sample normal CI,
#       plus a Cohen magnitude band.
#
#   NON-PARAMETRIC
#     * Wilcoxon signed-rank test: V, p, the Hodges-Lehmann location
#       estimate (pseudomedian) and its 95% CI (distribution-free).
#     * Sign test (binomial on the signs): p, and a distribution-free
#       95% CI for the median from order statistics.
#     * Matched-pairs rank-biserial correlation as a non-parametric
#       effect size, and the proportion of participants with strat > pooled.
#
#   MULTIPLICITY
#     * Benjamini-Hochberg-adjusted p-values, computed WITHIN each
#       (A+ definition x scope) family (comparison-level tests adjusted
#       together; stratum-level tests adjusted together), for both the
#       t-test and the Wilcoxon p.
#
# IMPORTANT - large n: the A+ sets here run to ~1000+ participants, so the
# t-test and Wilcoxon test will flag even trivially small differences as
# "statistically significant". Read the EFFECT SIZES and the CONFIDENCE
# INTERVALS IN YEARS as the primary result; treat the p-values as
# secondary. A mean shift of, say, 0.05 yr with a CI of [0.02, 0.08] is
# "significant" but practically negligible. The dz_magnitude column and
# the forest plots are there to keep that front of mind.
#
# NOTE - signed vs absolute: a hypothesis test of "are the two models
# different" is a test on the SIGNED difference (does stratification shift
# EAOA up or down). The mean ABSOLUTE difference (the headline of the
# bootstrap analysis) is a magnitude and is not zero-testable, so it is
# reported here only as a descriptive column (mean_abs_diff,
# median_abs_diff), not tested.
#
# INPUT  : <analysis_dir>/<proc>_<strata>/diff_summary_enriched.csv
#          (written by the main realign analysis; run that first). Each
#          row is one participant with diff_single, estaget0_pooled_single,
#          estaget0_strat_single, apos_label, apos_in_all_procs, stratum,
#          and is_outlier already attached.
# OUTPUT : <analysis_dir>/point_estimate_tests/
#            paired_point_tests_all.csv              (one row per test)
#            forest_comparison_<def>.png             (comparison-level)
#            forest_by_level_<def>.png               (stratum-level)
#
# Author: William Coath
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(forcats)
})

# =============================================================================
# 0.  CONFIGURATION
# =============================================================================

# Main realign analysis output dir (its out_dir). The per-comparison
# enriched CSVs live under <analysis_dir>/<proc>_<strata>/.
analysis_dir <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/stratified_paired_bootstrap_cohort_tracer_trunc/realign_R_analysis"

out_dir <- file.path(analysis_dir, "point_estimate_tests")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

conf_level <- 0.95

proc_tags     <- c("study", "wc", "wcwm")
proc_labels   <- c(study = "Study-specific", wc = "TEMPOS-WC", wcwm = "TEMPOS-COMP")
strata_tags   <- c("cohort", "tracer")
strata_labels <- c(cohort = "Cohort", tracer = "Tracer")

# A+ definitions, mirroring the bootstrap inference so the point-estimate
# tests and the bootstrap CIs sit on the same participant footing.
#   per_proc      : A+ at last scan UNDER THIS pipeline (apos_label == "A+")
#   in_all_procs  : A+ at last scan UNDER EVERY pipeline (fixed common set)
apos_defs <- list(
  list(tag = "apos_per_proc",     lab = "A+ per proc",
       fn = function(df) df %>% filter(apos_label == "A+")),
  list(tag = "apos_in_all_procs", lab = "A+ under all procs",
       fn = function(df) df %>% filter(apos_in_all_procs %in% TRUE))
)

# =============================================================================
# 1.  STATISTICAL HELPERS
# =============================================================================

# Distribution-free CI for the median from order statistics (binomial
# method): for level conf the bounds are the k-th and (n-k+1)-th order
# statistics with k = qbinom((1-conf)/2, n, 0.5). Returns c(lo, hi).
median_ci_df <- function(x, conf = 0.95) {
  x <- sort(x[is.finite(x)]); n <- length(x)
  if (n < 6) return(c(NA_real_, NA_real_))
  k <- qbinom((1 - conf) / 2, n, 0.5)
  if (k < 1) k <- 1
  c(x[k], x[n - k + 1])
}

# Matched-pairs rank-biserial correlation (Kerby 2014) as a non-parametric
# paired effect size. r = (R+ - R-)/S, ranks taken on |d| over non-zero d,
# S = total rank sum. Positive r => stratified > pooled predominates.
# Range [-1, 1].
rank_biserial_paired <- function(d) {
  d <- d[is.finite(d) & d != 0]; n <- length(d)
  if (n < 2) return(NA_real_)
  r <- rank(abs(d))
  (sum(r[d > 0]) - sum(r[d < 0])) / (n * (n + 1) / 2)
}

# Cohen magnitude band for |dz| (Cohen 1988 thresholds).
dz_band <- function(dz) {
  a <- abs(dz)
  dplyr::case_when(
    is.na(a)  ~ NA_character_,
    a < 0.20  ~ "negligible",
    a < 0.50  ~ "small",
    a < 0.80  ~ "medium",
    TRUE      ~ "large"
  )
}

# All paired tests + effect sizes for one vector of paired differences d
# (= stratified - pooled). Returns a one-row tibble. Every quantity is
# NA-guarded so a degenerate cell (n < 3, zero variance, etc.) still
# returns a row rather than erroring.
paired_tests <- function(d, conf = 0.95) {
  d <- d[is.finite(d)]; n <- length(d)
  out <- tibble::tibble(
    n = n, mean_diff = NA_real_, sd_diff = NA_real_, median_diff = NA_real_,
    mean_abs_diff = NA_real_, median_abs_diff = NA_real_, skew_diff = NA_real_,
    t_stat = NA_real_, t_df = NA_real_, p_t = NA_real_,
    t_ci_lo = NA_real_, t_ci_hi = NA_real_, t_sig = NA,
    w_stat = NA_real_, p_wilcox = NA_real_,
    hl_est = NA_real_, hl_ci_lo = NA_real_, hl_ci_hi = NA_real_, wilcox_sig = NA,
    n_pos = NA_integer_, n_neg = NA_integer_, n_zero = NA_integer_,
    prop_pos = NA_real_, p_sign = NA_real_,
    median_ci_lo = NA_real_, median_ci_hi = NA_real_,
    cohens_dz = NA_real_, dz_ci_lo = NA_real_, dz_ci_hi = NA_real_,
    dz_magnitude = NA_character_, rank_biserial = NA_real_
  )
  if (n < 3) return(out)

  m <- mean(d); s <- sd(d)
  out$mean_diff       <- m
  out$sd_diff         <- s
  out$median_diff     <- median(d)
  out$mean_abs_diff   <- mean(abs(d))
  out$median_abs_diff <- median(abs(d))
  out$skew_diff       <- if (is.finite(s) && s > 0) mean(((d - m) / s)^3) else NA_real_
  out$n_pos  <- sum(d > 0); out$n_neg <- sum(d < 0); out$n_zero <- sum(d == 0)
  out$prop_pos <- out$n_pos / n

  # ---- Parametric: paired t (one-sample on the differences) ----
  tt <- tryCatch(t.test(d, mu = 0, conf.level = conf), error = function(e) NULL)
  if (!is.null(tt)) {
    out$t_stat  <- unname(tt$statistic)
    out$t_df    <- unname(tt$parameter)
    out$p_t     <- tt$p.value
    out$t_ci_lo <- tt$conf.int[1]
    out$t_ci_hi <- tt$conf.int[2]
    out$t_sig   <- (out$t_ci_lo > 0) || (out$t_ci_hi < 0)
  }

  # ---- Non-parametric: Wilcoxon signed-rank + Hodges-Lehmann CI ----
  # exact = FALSE: with n in the hundreds/thousands and ties, the normal
  # approximation is used (exact is infeasible and would error on ties).
  wt <- tryCatch(suppressWarnings(
    wilcox.test(d, mu = 0, conf.int = TRUE, conf.level = conf, exact = FALSE)),
    error = function(e) NULL)
  if (!is.null(wt)) {
    out$w_stat   <- unname(wt$statistic)
    out$p_wilcox <- wt$p.value
    if (!is.null(wt$estimate)) out$hl_est <- unname(wt$estimate)
    if (!is.null(wt$conf.int)) {
      out$hl_ci_lo <- wt$conf.int[1]
      out$hl_ci_hi <- wt$conf.int[2]
      out$wilcox_sig <- (out$hl_ci_lo > 0) || (out$hl_ci_hi < 0)
    }
  }

  # ---- Sign test (binomial on signs; zeros dropped) ----
  nz <- d[d != 0]; nnz <- length(nz)
  if (nnz > 0) {
    bt <- tryCatch(binom.test(sum(nz > 0), nnz, 0.5), error = function(e) NULL)
    if (!is.null(bt)) out$p_sign <- bt$p.value
  }
  mci <- median_ci_df(d, conf)
  out$median_ci_lo <- mci[1]; out$median_ci_hi <- mci[2]

  # ---- Effect sizes ----
  dz <- if (is.finite(s) && s > 0) m / s else NA_real_
  out$cohens_dz <- dz
  if (is.finite(dz)) {
    # Large-sample (normal) SE for a one-sample/paired d. With n in the
    # hundreds this is a close approximation; for an exact noncentral-t
    # interval use effectsize::cohens_d().
    se_dz <- sqrt(1 / n + dz^2 / (2 * n))
    zc <- qnorm(1 - (1 - conf) / 2)
    out$dz_ci_lo <- dz - zc * se_dz
    out$dz_ci_hi <- dz + zc * se_dz
  }
  out$dz_magnitude  <- dz_band(dz)
  out$rank_biserial <- rank_biserial_paired(d)
  out
}

# =============================================================================
# 2.  READ ONE COMPARISON'S ENRICHED CSV
# =============================================================================
read_enriched <- function(proc_tag, strata_tag) {
  fp <- file.path(analysis_dir, sprintf("%s_%s", proc_tag, strata_tag),
                  "diff_summary_enriched.csv")
  if (!file.exists(fp)) {
    message(sprintf("  Missing enriched CSV (%s/%s) -- run the main realign analysis first; skipping.",
                    proc_tag, strata_tag))
    return(NULL)
  }
  read_csv(fp, show_col_types = FALSE) %>%
    mutate(
      apos_label        = as.character(apos_label),
      stratum           = as.character(stratum),
      is_outlier        = as.logical(is_outlier),
      apos_in_all_procs = as.logical(apos_in_all_procs)
    )
}

# =============================================================================
# 3.  RUN ALL TESTS
# =============================================================================
cat("\nClassical paired point-estimate tests (no bootstrap)...\n\n")

rows <- list()

for (ad in apos_defs) {
  for (pt in proc_tags) {
    for (st in strata_tags) {

      ds <- read_enriched(pt, st)
      if (is.null(ds)) next

      # A+ (under this definition), non-outlier, finite paired diff.
      base <- ad$fn(ds) %>%
        filter(!(is_outlier %in% TRUE), is.finite(diff_single))
      if (nrow(base) < 3) {
        message(sprintf("  %s | %s | %s: <3 participants, skipping.",
                        ad$tag, pt, st))
        next
      }

      meta <- tibble::tibble(
        apos_definition = ad$lab,
        proc_tag = pt, strata_tag = st,
        proc_label   = unname(proc_labels[[pt]]),
        strata_label = unname(strata_labels[[st]])
      )

      # ---- Comparison-level test (all A+ in this comparison) ----
      rows[[length(rows) + 1]] <- bind_cols(
        meta,
        tibble::tibble(scope = "comparison", level = "ALL"),
        paired_tests(base$diff_single, conf_level)
      )

      # ---- Per-stratum-level tests ----
      for (lvl in sort(unique(base$stratum))) {
        dlv <- base %>% filter(stratum == lvl)
        rows[[length(rows) + 1]] <- bind_cols(
          meta,
          tibble::tibble(scope = "stratum_level", level = lvl),
          paired_tests(dlv$diff_single, conf_level)
        )
      }

      cat(sprintf("  tested %s | %s | %s : n=%d (+%d levels)\n",
                  ad$tag, pt, st, nrow(base),
                  length(unique(base$stratum))))
    }
  }
}

if (length(rows) == 0) stop("No tests produced; check analysis_dir and inputs.")

results <- bind_rows(rows)

# ---- Multiplicity: BH within each (definition x scope) family -----------
results <- results %>%
  group_by(apos_definition, scope) %>%
  mutate(
    p_t_BH      = p.adjust(p_t,      method = "BH"),
    p_wilcox_BH = p.adjust(p_wilcox, method = "BH"),
    p_sign_BH   = p.adjust(p_sign,   method = "BH")
  ) %>%
  ungroup() %>%
  # Stable ordering for the CSV
  mutate(row_order = match(strata_tag, strata_tags) * 100 +
                     match(proc_tag, proc_tags) * 10 +
                     (scope == "stratum_level")) %>%
  arrange(apos_definition, row_order, level) %>%
  select(-row_order)

write_csv(results, file.path(out_dir, "paired_point_tests_all.csv"))
cat(sprintf("\nWrote test table: %s\n",
            file.path(out_dir, "paired_point_tests_all.csv")))

# Console: headline comparison-level table.
cat("\nComparison-level results (signed paired difference, strat - pooled):\n")
results %>%
  filter(scope == "comparison") %>%
  transmute(apos_definition, proc_label, strata_label, n,
            mean_diff = round(mean_diff, 3),
            t_CI = sprintf("[%.3f, %.3f]", t_ci_lo, t_ci_hi),
            p_t = signif(p_t, 3), p_t_BH = signif(p_t_BH, 3),
            hl = round(hl_est, 3),
            wilcox_CI = sprintf("[%.3f, %.3f]", hl_ci_lo, hl_ci_hi),
            p_wil = signif(p_wilcox, 3), p_wil_BH = signif(p_wilcox_BH, 3),
            dz = round(cohens_dz, 3), dz_mag = dz_magnitude,
            r_rb = round(rank_biserial, 3)) %>%
  as.data.frame() %>%
  print(row.names = FALSE)

# =============================================================================
# 4.  FOREST PLOTS  (parametric mean + t-CI vs non-parametric HL + Wilcoxon CI)
# =============================================================================

# Shared forest builder. df has row_label plus the test columns; sig_col
# names the BH-adjusted p used for the significance star.
build_forest <- function(df, title, subtitle, sig_col = "p_wilcox_BH") {
  df <- df %>%
    mutate(
      sig_star = ifelse(!is.na(.data[[sig_col]]) & .data[[sig_col]] < 0.05, "*", ""),
      row_label = factor(row_label, levels = rev(unique(row_label)))
    )
  x_all <- c(df$t_ci_lo, df$t_ci_hi, df$hl_ci_lo, df$hl_ci_hi,
             df$mean_diff, df$hl_est, 0)
  x_all <- x_all[is.finite(x_all)]
  pad <- 0.04 * diff(range(x_all))

  ggplot(df, aes(y = row_label)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
    # Parametric: mean + t 95% CI (solid, blue)
    geom_errorbarh(aes(xmin = t_ci_lo, xmax = t_ci_hi),
                   height = 0.18, linewidth = 0.6, colour = "#4D4D80") +
    geom_point(aes(x = mean_diff, shape = "Mean (paired t 95% CI)"),
               size = 2.8, colour = "#4D4D80") +
    # Non-parametric: Hodges-Lehmann + Wilcoxon 95% CI (dashed, orange,
    # nudged down so the two intervals don't overplot)
    geom_errorbarh(aes(xmin = hl_ci_lo, xmax = hl_ci_hi),
                   height = 0, linewidth = 0.6, colour = "#D55E00",
                   linetype = "dashed",
                   position = position_nudge(y = -0.16)) +
    geom_point(aes(x = hl_est, shape = "Hodges-Lehmann (Wilcoxon 95% CI)"),
               size = 2.8, colour = "#D55E00", fill = NA, stroke = 1.0,
               position = position_nudge(y = -0.16)) +
    geom_text(aes(x = pmax(t_ci_hi, hl_ci_hi, na.rm = TRUE) + pad,
                  label = sig_star),
              hjust = 0, size = 5, colour = "#B2182B") +
    scale_shape_manual(
      values = c("Mean (paired t 95% CI)" = 16,
                 "Hodges-Lehmann (Wilcoxon 95% CI)" = 5),
      name = NULL) +
    labs(title = title, subtitle = subtitle,
         x = "Paired difference in EAOA (stratified - pooled, years)",
         y = NULL) +
    theme_bw(base_size = 12) +
    theme(plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey30", size = 9),
          legend.position = "top")
}

for (ad in apos_defs) {
  # ---- Comparison-level forest ----
  comp <- results %>%
    filter(apos_definition == ad$lab, scope == "comparison") %>%
    mutate(row_label = sprintf("%s | %s", proc_label, strata_label))
  if (nrow(comp) > 0) {
    p_comp <- build_forest(
      comp,
      title    = sprintf("Paired point-estimate test: stratified - pooled EAOA  [%s]", ad$lab),
      subtitle = "Mean (t 95% CI, blue) vs Hodges-Lehmann (Wilcoxon 95% CI, orange).  * = BH-adjusted Wilcoxon p < 0.05.  Large n: read CIs/effect sizes, not just p.")
    ggsave(file.path(out_dir, sprintf("forest_comparison_%s.png", ad$tag)),
           p_comp, width = 10, height = 4.8, dpi = 200)
  }

  # ---- Stratum-level forest ----
  lev <- results %>%
    filter(apos_definition == ad$lab, scope == "stratum_level") %>%
    mutate(row_label = sprintf("%s | %s | %s", proc_label, strata_label, level))
  if (nrow(lev) > 0) {
    p_lev <- build_forest(
      lev,
      title    = sprintf("Paired point-estimate test by stratum level: stratified - pooled EAOA  [%s]", ad$lab),
      subtitle = "Mean (t 95% CI, blue) vs Hodges-Lehmann (Wilcoxon 95% CI, orange).  * = BH-adjusted Wilcoxon p < 0.05.")
    ggsave(file.path(out_dir, sprintf("forest_by_level_%s.png", ad$tag)),
           p_lev, width = 10.5, height = 0.42 * nrow(lev) + 2.2, dpi = 200)
  }
}

cat(sprintf("\nForest plots and CSV written to:\n  %s\n", out_dir))
cat("\nReminder: with these sample sizes, statistical significance is easy to\n",
    "reach. Interpret the year-scale confidence intervals and the effect\n",
    "sizes (cohens_dz / dz_magnitude / rank_biserial) as the primary result.\n", sep = "")
