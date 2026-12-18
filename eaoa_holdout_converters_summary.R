###############################################################################
# eaoa_holdout_converters_summary.R
#
# Summarises the out-of-sample check for R1.3 from the outputs of either
#   sila_holdout_converters_kfold.m (design = "kfold", recommended), or
#   sila_holdout_converters_single.m + _bootstrap.m (design = "single")
#
# For the SAME converters, compares EAOA from
#   - the out-of-sample model: the fold model that did not see the converter
#     (kfold), or the model fitted without any converters (single)
#   - the published full-sample model -> in-sample
# Both are produced by the same SILA_estimate call in MATLAB, so differences
# reflect only the removal of the converters from training.
#
# Metrics (same definitions as eaoa_observed_conversion_concordance_
# reverter_sensitivity.R):
#   accuracy        : EAOA within [last A- age, first A+ age] (inclusive),
#                     Wilson 95% CI
#   midpoint error  : EAOA - window midpoint (years), mean with t-based 95% CI,
#                     median absolute error
#   interval overlap: bootstrapped 95% CI overlaps the window (if available)
# Samples: converters who remained A+ (primary) and all converters.
# Groups: overall, cohort, tracer.
#
# Outputs (in <holdout_dir>/R_summary/):
#   holdout_converter_detail.csv     one row per converter x model
#   holdout_summary.csv              metrics by sample x model x group
#   holdout_paired_comparison.csv    out-of-sample vs in-sample, same converters
#   holdout_curve_comparison.png     full vs hold-out trajectory (+ difference)
#   holdout_forest.png               accuracy / overlap, in- vs out-of-sample
#   holdout_results_text.txt         draft results sentences, numbers filled
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# =============================================================================
# 0. PATHS
# =============================================================================
# design: "kfold"  -> outputs of sila_holdout_converters_kfold.m (recommended)
#         "single" -> outputs of sila_holdout_converters_single.m / _bootstrap.m
#                     (all converters held out at once; biased near the
#                     threshold, kept for reference)
design <- "kfold"
N_FOLDS <- 10    # must match K in the MATLAB script (used in the text only)
B_FOLD  <- 200   # bootstrap replicates per fold (used in the text only)

root_dir    <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper"
holdout_dir <- file.path(root_dir, "output",
                         if (design == "kfold") "holdout_converters_kfold" else "holdout_converters")
out_dir     <- file.path(holdout_dir, "R_summary")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

f_conv        <- file.path(holdout_dir, "wcwm_holdout_converters_list.csv")
f_onsets      <- file.path(holdout_dir, "wcwm_holdout_single_converter_onsets.csv")
f_curve_cmp   <- file.path(holdout_dir, if (design == "kfold")
                   "wcwm_kfold_curve_comparison.csv" else "wcwm_holdout_single_curve_comparison.csv")
f_tsila_ho    <- file.path(holdout_dir, if (design == "kfold")
                   "wcwm_kfold_fold_tsila.csv" else "wcwm_holdout_single_tsila.csv")
f_ci_ho       <- file.path(holdout_dir, "wcwm_holdout_bootstrap_converter_ci_table.csv")
f_tsila_full  <- file.path(root_dir, "output", "final_full_pooled_models",
                           "wcwm_final_pooled_single_tsila.csv")
# Published in-sample bootstrap intervals (realigned full sample)
f_ci_full     <- file.path(root_dir, "output", "final_full_pooled_bootstrap",
                           "realign_full_sample", "wcwm_final_pooled_bootstrap_ci_table.csv")

POS_THRESHOLD   <- 20
MIN_N_FOR_RANGE <- 10
MODEL_LEVELS    <- c("In-sample (full model)",
                     if (design == "kfold") "Out-of-sample (cross-validated)"
                     else "Out-of-sample (converters held out)")

as_flag <- function(x) toupper(as.character(x)) %in% c("1", "TRUE", "T")

# =============================================================================
# 1. LOAD
# =============================================================================
conv <- read.csv(f_conv, stringsAsFactors = FALSE) %>%
  mutate(subid = as.character(subid), reverter = as_flag(reverter),
         obs_mid = (obs_lo + obs_hi) / 2, obs_width = obs_hi - obs_lo,
         follow_up = last_age - first_age)

onsets <- read.csv(f_onsets, stringsAsFactors = FALSE) %>%
  mutate(subid = as.character(subid))

read_ci <- function(f, id_col) {
  if (!file.exists(f)) return(NULL)
  read.csv(f, stringsAsFactors = FALSE) %>%
    transmute(subid = as.character(.data[[id_col]]), lower, upper)
}
ci_ho   <- read_ci(f_ci_ho,   "subid")
ci_full <- read_ci(f_ci_full, "orig_subid")
has_ci  <- !is.null(ci_ho) && !is.null(ci_full)
if (!has_ci)
  message("Bootstrap interval files not both found; interval overlap is skipped.\n",
          "  hold-out: ", f_ci_ho, " (", file.exists(f_ci_ho), ")\n",
          "  full:     ", f_ci_full, " (", file.exists(f_ci_full), ")")

cat(sprintf("Converters: %d (%d remained A+, %d reverters)\n",
            nrow(conv), sum(!conv$reverter), sum(conv$reverter)))

# Check: aligning only the converters to the published curve (as the hold-out
# scripts do) should give the same EAOA as aligning the whole sample together
# (sila_realign_full_sample_single_final_full_pooled.m). A non-zero difference
# would mean SILA_estimate results depend on who else is in the call.
f_full_realigned <- file.path(root_dir, "output", "final_full_pooled_models",
                              "realign_full_sample",
                              "wcwm_final_pooled_single_onsets_realigned.csv")
if (file.exists(f_full_realigned)) {
  chk <- read.csv(f_full_realigned, stringsAsFactors = FALSE) %>%
    transmute(subid = as.character(orig_subid), estaget0_published = estaget0) %>%
    inner_join(onsets %>% select(subid, estaget0_full), by = "subid")
  cat(sprintf(paste0("Check: converters-only vs whole-sample alignment to the published curve: ",
                     "%d matched, max |difference| = %.2e years\n"),
              nrow(chk), max(abs(chk$estaget0_full - chk$estaget0_published), na.rm = TRUE)))
} else {
  message("Published realigned onsets not found, alignment check skipped: ", f_full_realigned)
}

# =============================================================================
# 2. ONE ROW PER CONVERTER x MODEL
# =============================================================================
est_long <- onsets %>%
  select(subid, estaget0_holdout, estaget0_full) %>%
  pivot_longer(-subid, names_to = "model", values_to = "estaget0") %>%
  mutate(model = ifelse(model == "estaget0_holdout", MODEL_LEVELS[2], MODEL_LEVELS[1]))

if (has_ci) {
  ci_long <- bind_rows(
    ci_ho   %>% mutate(model = MODEL_LEVELS[2]),
    ci_full %>% mutate(model = MODEL_LEVELS[1]))
  est_long <- est_long %>% left_join(ci_long, by = c("subid", "model"))
} else {
  est_long <- est_long %>% mutate(lower = NA_real_, upper = NA_real_)
}

detail <- conv %>%
  inner_join(est_long, by = "subid") %>%
  filter(is.finite(estaget0)) %>%
  mutate(
    model            = factor(model, levels = MODEL_LEVELS),
    point_in         = estaget0 >= obs_lo & estaget0 <= obs_hi,
    midpoint_err     = estaget0 - obs_mid,
    interval_overlap = if (has_ci) lower <= obs_hi & upper >= obs_lo else NA
  )
write.csv(detail, file.path(out_dir, "holdout_converter_detail.csv"), row.names = FALSE)

n_missing <- conv %>% anti_join(detail %>% distinct(subid), by = "subid") %>% nrow()
if (n_missing > 0) cat(sprintf("  %d converters without an EAOA estimate (excluded)\n", n_missing))

# =============================================================================
# 3. SUMMARY METRICS
# =============================================================================
wilson <- function(x, n, z = qnorm(0.975)) {
  if (n == 0) return(c(NA_real_, NA_real_))
  p <- x / n; d <- 1 + z^2 / n
  c0 <- (p + z^2 / (2 * n)) / d
  h  <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
  100 * c(c0 - h, c0 + h)
}
t_ci <- function(x) {
  x <- x[is.finite(x)]; n <- length(x)
  if (n < 2) return(c(mean(x), NA_real_, NA_real_))
  m <- mean(x); se <- sd(x) / sqrt(n)
  c(m, m - qt(0.975, n - 1) * se, m + qt(0.975, n - 1) * se)
}
summ <- function(df) {
  n  <- nrow(df)
  wp <- wilson(sum(df$point_in), n)
  mp <- t_ci(df$midpoint_err)
  out <- tibble(
    n_converters       = n,
    n_point_in         = sum(df$point_in),
    pct_point_in       = 100 * mean(df$point_in),
    pct_point_in_lo    = wp[1], pct_point_in_hi = wp[2],
    midpoint_err_mean  = mp[1], midpoint_err_lo = mp[2], midpoint_err_hi = mp[3],
    abs_midpoint_err_median = median(abs(df$midpoint_err)),
    median_n_scans     = median(df$n_scans),
    median_follow_up   = median(df$follow_up),
    median_obs_width   = median(df$obs_width)
  )
  if (has_ci) {
    ok <- !is.na(df$interval_overlap)
    wo <- wilson(sum(df$interval_overlap[ok]), sum(ok))
    out <- out %>% mutate(n_interval = sum(ok),
                          n_interval_overlap = sum(df$interval_overlap[ok]),
                          pct_interval_overlap = 100 * mean(df$interval_overlap[ok]),
                          pct_interval_overlap_lo = wo[1],
                          pct_interval_overlap_hi = wo[2])
  }
  out
}

samples <- list(
  "Remained A+ (primary)" = function(d) filter(d, !reverter),
  "All converters"        = function(d) d
)

summary_tbl <- bind_rows(lapply(names(samples), function(s) {
  d <- samples[[s]](detail)
  bind_rows(
    d %>% group_by(model) %>% group_modify(~ summ(.x)) %>% ungroup() %>%
      mutate(grouping = "Overall", level = "All"),
    d %>% group_by(model, level = tracer) %>% group_modify(~ summ(.x)) %>% ungroup() %>%
      mutate(grouping = "Tracer"),
    d %>% group_by(model, level = cohort) %>% group_modify(~ summ(.x)) %>% ungroup() %>%
      mutate(grouping = "Cohort")
  ) %>% mutate(sample = s)
})) %>%
  relocate(sample, model, grouping, level)
write.csv(summary_tbl, file.path(out_dir, "holdout_summary.csv"), row.names = FALSE)

cat("\nOverall results:\n")
print(summary_tbl %>% filter(grouping == "Overall") %>%
        transmute(sample, model, n = n_converters,
                  accuracy = sprintf("%d (%.0f%% [%.0f-%.0f])", n_point_in,
                                     pct_point_in, pct_point_in_lo, pct_point_in_hi),
                  midpoint = sprintf("%.2f [%.2f, %.2f]", midpoint_err_mean,
                                     midpoint_err_lo, midpoint_err_hi)),
      row.names = FALSE)

# =============================================================================
# 4. PAIRED COMPARISON: out-of-sample vs in-sample, same converters
# =============================================================================
paired <- bind_rows(lapply(names(samples), function(s) {
  w <- samples[[s]](detail) %>%
    select(subid, model, estaget0, point_in) %>%
    mutate(model = ifelse(model == MODEL_LEVELS[2], "out", "in")) %>%
    pivot_wider(names_from = model, values_from = c(estaget0, point_in)) %>%
    filter(is.finite(estaget0_in), is.finite(estaget0_out))
  d  <- w$estaget0_out - w$estaget0_in
  dc <- t_ci(d)
  b  <- sum(w$point_in_in & !w$point_in_out)   # in-sample correct only
  c_ <- sum(!w$point_in_in & w$point_in_out)   # out-of-sample correct only
  tibble(sample = s, n = nrow(w),
         eaoa_diff_mean = dc[1], eaoa_diff_lo = dc[2], eaoa_diff_hi = dc[3],
         eaoa_absdiff_median = median(abs(d)), eaoa_absdiff_max = max(abs(d)),
         n_correct_in_only = b, n_correct_out_only = c_,
         mcnemar_exact_p = if (b + c_ > 0) binom.test(b, b + c_)$p.value else NA_real_)
}))
write.csv(paired, file.path(out_dir, "holdout_paired_comparison.csv"), row.names = FALSE)
cat("\nOut-of-sample minus in-sample EAOA (same converters):\n")
print(paired, row.names = FALSE)

# =============================================================================
# 5. FIGURES
# =============================================================================
# (a) trajectories: full vs hold-out, with difference panel
ho_label   <- if (design == "kfold") "Cross-validation fold models" else "Converters held out"
tsila_full <- read.csv(f_tsila_full) %>% mutate(model = "Full sample (published)", fold = 0L)
tsila_ho   <- read.csv(f_tsila_ho) %>% mutate(model = ho_label)
if (!"fold" %in% names(tsila_ho)) tsila_ho$fold <- 1L
curves     <- bind_rows(tsila_ho, tsila_full) %>%
  select(model, fold, val, adtime) %>%
  mutate(model = factor(model, levels = c(ho_label, "Full sample (published)")))
curve_cmp  <- read.csv(f_curve_cmp)
if (!"fold" %in% names(curve_cmp)) curve_cmp$fold <- 1L

curve_cols <- setNames(c("#D55E00", "#0072B2"), c(ho_label, "Full sample (published)"))
p_curve <- ggplot(curves, aes(adtime, val, colour = model, group = interaction(model, fold))) +
  geom_hline(yintercept = POS_THRESHOLD, linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_line(aes(linewidth = model), alpha = 0.8) +
  scale_linewidth_manual(values = setNames(c(0.4, 1.0), names(curve_cols)), guide = "none") +
  scale_colour_manual(values = curve_cols, name = NULL) +
  labs(x = "Time from 20 CL threshold (years)", y = "Centiloid") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")

p_diff <- ggplot(curve_cmp %>% filter(is.finite(diff_holdout_minus_full)),
                 aes(cl, diff_holdout_minus_full, group = fold)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = POS_THRESHOLD, linetype = "dotted", colour = "grey40") +
  geom_line(colour = "#D55E00", linewidth = 0.5, alpha = 0.8) +
  geom_point(colour = "#D55E00", size = 0.8) +
  labs(x = "Centiloid",
       y = if (design == "kfold") "Time difference,\nfold - full (years)"
           else "Time difference,\nheld out - full (years)") +
  theme_bw(base_size = 11)

if (requireNamespace("patchwork", quietly = TRUE)) {
  p_both <- patchwork::wrap_plots(p_curve, p_diff, ncol = 1, heights = c(2, 1))
  ggsave(file.path(out_dir, "holdout_curve_comparison.png"), p_both,
         width = 7, height = 8, dpi = 200)
} else {
  ggsave(file.path(out_dir, "holdout_curve_comparison.png"), p_curve, width = 7, height = 5, dpi = 200)
  ggsave(file.path(out_dir, "holdout_curve_difference.png"), p_diff,  width = 7, height = 3.5, dpi = 200)
}

# (b) forest: accuracy (and overlap) in- vs out-of-sample, primary sample
fd <- summary_tbl %>% filter(sample == "Remained A+ (primary)")
fl <- fd %>% transmute(model, grouping, level, n = n_converters,
                       metric = "EAOA within observed window",
                       pct = pct_point_in, lo = pct_point_in_lo, hi = pct_point_in_hi)
if (has_ci)
  fl <- bind_rows(fl, fd %>% transmute(model, grouping, level, n = n_converters,
                                       metric = "95% CI overlaps window",
                                       pct = pct_interval_overlap,
                                       lo = pct_interval_overlap_lo,
                                       hi = pct_interval_overlap_hi))
fl <- fl %>%
  mutate(grouping = factor(grouping, levels = c("Overall", "Tracer", "Cohort")),
         row_lab  = sprintf("%s (n = %d)", level, n),
         row_lab  = factor(row_lab, levels = rev(unique(row_lab))),
         model    = factor(model, levels = MODEL_LEVELS))
nudge <- c(0.17, -0.17); names(nudge) <- MODEL_LEVELS
p_forest <- ggplot(fl, aes(pct, row_lab, colour = model))
for (m in MODEL_LEVELS) {
  pn <- position_nudge(y = nudge[[m]])
  p_forest <- p_forest +
    geom_errorbarh(data = filter(fl, model == m), aes(xmin = lo, xmax = hi),
                   height = 0.15, position = pn) +
    geom_point(data = filter(fl, model == m), size = 2, position = pn)
}
p_forest <- p_forest +
  facet_grid(grouping ~ metric, scales = "free_y", space = "free_y") +
  scale_colour_manual(values = setNames(c("#0072B2", "#D55E00"), MODEL_LEVELS), name = NULL) +
  scale_x_continuous(limits = c(0, 100)) +
  labs(x = "% of converters (Wilson 95% CI)", y = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", strip.text.y = element_text(angle = 0),
        panel.grid.minor = element_blank())
ggsave(file.path(out_dir, "holdout_forest.png"), p_forest,
       width = 10, height = 1.5 + 0.55 * n_distinct(fl$row_lab), dpi = 200)

# =============================================================================
# 6. DRAFT RESULTS TEXT
# =============================================================================
get_ov <- function(s, m) summary_tbl %>%
  filter(sample == s, model == m, grouping == "Overall")
fmt_yr <- function(x) sub("^-", "\u2212", sprintf("%.2f", x))

o  <- get_ov("Remained A+ (primary)", MODEL_LEVELS[2])
i  <- get_ov("Remained A+ (primary)", MODEL_LEVELS[1])
oa <- get_ov("All converters",        MODEL_LEVELS[2])
pr <- paired %>% filter(sample == "Remained A+ (primary)")
cc <- curve_cmp %>% filter(cl >= POS_THRESHOLD, cl <= 100, is.finite(diff_holdout_minus_full))

design_txt <- if (design == "kfold") sprintf(paste0(
    "To evaluate accuracy out of sample, we used %d-fold cross-validation: all participants ",
    "were split into %d folds, stratified by cohort and converter status, and each converter's ",
    "EAOA was estimated from their final scan with a pooled model fitted without their fold, ",
    "with the smoothing kernel fixed to the value selected on the full sample. The fold ",
    "trajectories differed from the full-sample trajectory by at most %.2f years between 20 and ",
    "100 CL."), N_FOLDS, N_FOLDS, max(abs(cc$diff_holdout_minus_full))) else sprintf(paste0(
    "To evaluate accuracy out of sample, we refitted the pooled model after removing all %d ",
    "observed converters from the training data, with the smoothing kernel fixed to the value ",
    "selected on the full sample. The refitted trajectory differed from the full-sample ",
    "trajectory by at most %.2f years between 20 and 100 CL."),
    nrow(conv), max(abs(cc$diff_holdout_minus_full)))
model_txt <- if (design == "kfold") "cross-validated" else "refitted"

txt <- c(
  paste(design_txt, sprintf(paste0(
    "Using the %s models, EAOA fell ",
    "within the observed conversion window for %d of %d converters who remained A+ ",
    "(%.0f%%; 95%% CI %.0f\u2013%.0f%%), compared with %d (%.0f%%) when the same converters ",
    "were estimated with the full-sample model. The mean conversion midpoint error was %s years ",
    "(95%% CI %s to %s; median absolute error %s years)."),
    model_txt,
    o$n_point_in, o$n_converters, o$pct_point_in, o$pct_point_in_lo, o$pct_point_in_hi,
    i$n_point_in, i$pct_point_in,
    fmt_yr(o$midpoint_err_mean), fmt_yr(o$midpoint_err_lo), fmt_yr(o$midpoint_err_hi),
    fmt_yr(o$abs_midpoint_err_median))),
  if (has_ci) sprintf(paste0(
    "The bootstrapped 95%% CI from the %s models%s overlapped the observed window in %d of ",
    "%d converters (%.0f%%; 95%% CI %.0f\u2013%.0f%%), compared with %d (%.0f%%) in-sample."),
    model_txt,
    if (design == "kfold") sprintf(" (%d replicates per fold)", B_FOLD) else "",
    o$n_interval_overlap, o$n_interval, o$pct_interval_overlap,
    o$pct_interval_overlap_lo, o$pct_interval_overlap_hi,
    i$n_interval_overlap, i$pct_interval_overlap) else
    if (design == "kfold")
      "[Interval overlap: run sila_holdout_converters_kfold.m with run_bootstrap = true.]"
    else "[Interval overlap: run sila_holdout_converters_bootstrap.m.]",
  sprintf(paste0(
    "Out-of-sample EAOA differed from in-sample EAOA by %s years on average ",
    "(95%% CI %s to %s; median absolute difference %s years). Including the %d converters who ",
    "later returned below 20 CL, out-of-sample accuracy was %.0f%% (n = %d)."),
    fmt_yr(pr$eaoa_diff_mean), fmt_yr(pr$eaoa_diff_lo), fmt_yr(pr$eaoa_diff_hi),
    fmt_yr(pr$eaoa_absdiff_median), sum(conv$reverter),
    oa$pct_point_in, oa$n_converters)
)
writeLines(c("DRAFT (auto-generated; check before use)", "", txt),
           file.path(out_dir, "holdout_results_text.txt"), useBytes = TRUE)
cat("\n", paste(txt, collapse = "\n\n"), "\n", sep = "")

# Sanity check: in-sample accuracy here should reproduce the published
# analysis (106 of 156 for converters who remained A+).
cat(sprintf("\nCheck: in-sample accuracy (remained A+) = %d of %d; published analysis: 106 of 156.\n",
            i$n_point_in, i$n_converters))
cat(sprintf("Outputs in %s\n", out_dir))


read.csv(file.path(out_dir, "holdout_summary.csv")) %>%
  filter(model == "Out-of-sample (cross-validated)",
         (sample == "Remained A+ (primary)" & grouping == "Cohort" & level %in% c("ADNI", "WISC")) |
           (sample == "All converters" & grouping == "Overall")) %>%
  select(sample, level, n_converters, n_point_in, pct_point_in, pct_point_in_lo, pct_point_in_hi,
         midpoint_err_mean, midpoint_err_lo, midpoint_err_hi,
         n_interval_overlap, pct_interval_overlap) %>%
  mutate(across(where(is.numeric), ~ round(.x, 2)))
