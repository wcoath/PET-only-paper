# =============================================================================
# Cross-tracer EAOA comparison (R1.1 / R2.4)
#
# Reads the outputs of sila_realign_crosstracer_single.m (point estimates) and
# sila_realign_crosstracer_bootstrap.m (B paired estimates per pseudo-subject),
# joins them to crosstracer_sila_key.csv / crosstracer_sila_input.csv, and
# compares EAOA within participant.
#
# Design (author, 11 Dec):
#   set "closest_pair": for each participant, EAOA from each of the two
#            scans (one per tracer) closest in time. Short-interval
#            participants contribute their near-simultaneous pair. The gap
#            between the two scans is analysed as a moderator (bands, and the
#            signed gap: intercept = tracer difference at zero gap).
#   All tracer pairs are analysed together (all values are Centiloids from the
#   same harmonized pipeline), with each pair also summarised separately.
#   The last-scan-of-each-tracer set ("tracer_series") is still in the export
#   but is not analysed (author decision, 11 Dec: too much for the revision).
#
# Orientation: difference = less common tracer - more common tracer (the
# rarity order used for tracer selection, NAV4694 < FBB < PiB < FBP):
# PiB - FBP, FBB - FBP, NAV4694 - PiB. "Reference" = the more common tracer.
# Positive = the less common tracer gives a LATER onset.
#
# Inference (author decision, 11 Dec):
#   point_single   mean of single-run paired differences
#   95% CI         TWO-LEVEL bootstrap: within each model replicate, resample
#                  participants with replacement and take the mean paired
#                  difference; 2.5/97.5 percentiles across replicates
#                  (participant sampling + model uncertainty). No model-only CI
#                  and no per-participant replicate-based flags: both tracers
#                  are aligned to the same pooled curve in each replicate, so
#                  model uncertainty largely cancels in the paired difference.
#   |difference|   median (IQR), mean, % > 1 yr and > 2 yr (single-run).
#
# A+ status: the pseudo-subject's (last) scan >= 20 CL - for closest_pair this
# is the paired scan itself - defined separately for each processing method.
# Extreme values flagged (|diff| > 60 y or EAOA outside 0-200 y), not excluded.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ---- 0. Settings -------------------------------------------------------------
root_dir   <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper"
data_dir   <- file.path(root_dir, "data")
single_dir <- file.path(root_dir, "output", "final_full_pooled_models", "crosstracer")
boot_dir   <- file.path(root_dir, "output", "final_full_pooled_bootstrap", "crosstracer")
out_dir    <- file.path(root_dir, "output", "dual_tracer", "eaoa")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

procs        <- c(wcwm = "TEMPOS-COMP", wc = "TEMPOS-WC")   # file tag -> label
cl_pos       <- 20
EXTREME_DIFF <- 60        # years, as DIFF_OUTLIER_THRESHOLD in the Figure 3 script
ONSET_RANGE  <- c(0, 200) # as ONSET_REALISTIC_RANGE
PRIMARY_SET  <- "closest_pair"
set.seed(2026)

tracer_cols <- c(FBB = "#E69F00", FBP = "#56B4E9", NAV4694 = "#CC79A7", PiB = "#009E73")
gap_cols    <- c("<0.5 y" = "#D55E00", "0.5-2 y" = "#E69F00", "2-5 y" = "#56B4E9", ">=5 y" = "#0072B2")
status_cols <- c("A- on both" = "#999999", "A+ on one tracer" = "#CC79A7", "A+ on both" = "#009E73")
comp_levels <- c("PiB - FBP", "FBB - FBP", "NAV4694 - PiB")
comp_shapes <- c("PiB - FBP" = 16, "FBB - FBP" = 17, "NAV4694 - PiB" = 15)

# Axis labels that name the tracer pairs present in the plotted data
diff_lab <- function(d, sep = "\n")
  paste0("EAOA difference (years)", sep,
         paste(intersect(comp_levels, as.character(unique(d$comparison))), collapse = ", "))
scan_lab <- function(tr) paste0("EAOA from the ", paste(sort(unique(tr)), collapse = " or "), " scan (years)")
set_labs    <- c(closest_pair  = "Closest cross-tracer pair",
                 tracer_series = "Last scan of each tracer")

save_plot <- function(p, name, w = 9, h = 6)
  ggsave(file.path(out_dir, name), p, width = w, height = h, dpi = 300, bg = "white")
save_csv <- function(x, name) write.csv(x, file.path(out_dir, name), row.names = FALSE)

# Readable theme for the agreement figures (black axis text, larger sizes)
theme_pub <- function(base = 20) {
  theme_bw(base_size = base) +
    theme(axis.text    = element_text(size = base - 2, colour = "black"),
          axis.title   = element_text(size = base),
          plot.title   = element_text(size = base + 1, face = "bold"),
          legend.text  = element_text(size = base - 2),
          legend.title = element_text(size = base - 1),
          legend.position = "bottom")
}

# Pooled single-run trajectory for a processing method (adtime, val).
# SILA (truncate_aget0 = 'yes') places any scan with CL below min(val) of the
# curve at the curve's first point (min(adtime)), so EAOA from such a scan is
# age - min(adtime) whatever the tracer: these scans carry no information on
# timing and are removed from the time-from-threshold / Centiloid analyses.
traj_path <- function(tag)
  file.path(root_dir, "output", "final_full_pooled_models", paste0(tag, "_final_pooled_single_tsila.csv"))
q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))

# ---- 1. Key and input --------------------------------------------------------
key0 <- read.csv(file.path(data_dir, "crosstracer_sila_key.csv"), stringsAsFactors = FALSE) %>%
  rename(real_subid = orig_subid) %>%
  mutate(ref  = ifelse(grepl("FBP", combo), "FBP", "PiB"),
         role = ifelse(tracer == ref, "ref", "other"))
inp <- read.csv(file.path(data_dir, "crosstracer_sila_input.csv"), stringsAsFactors = FALSE)
stopifnot(PRIMARY_SET %in% key0$set)

# Key with A+ status at the pseudo-subject's last scan for ONE processing method
key_for_proc <- function(lab) {
  last_p <- inp %>%
    filter(proc == lab) %>%
    group_by(subid) %>%
    slice_max(pet_age, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    transmute(subid, last_cl_p = cl)
  key0 %>%
    select(-any_of(c("last_cl", "apos_last", "apos_both_last"))) %>%
    left_join(last_p, by = "subid") %>%
    mutate(last_cl = last_cl_p, apos_last = last_cl_p >= cl_pos) %>%
    select(-last_cl_p) %>%
    group_by(set, participant_id) %>%
    mutate(apos_both_last = all(apos_last)) %>%
    ungroup()
}

# ---- 2. Loaders ---------------------------------------------------------------
load_proc <- function(tag) {
  list(
    single = read.csv(file.path(single_dir, paste0(tag, "_crosstracer_onsets_realigned.csv"))) %>%
      transmute(subid = orig_subid, est = estaget0),
    ci = read.csv(file.path(boot_dir, paste0(tag, "_crosstracer_ci_table.csv"))) %>%
      transmute(subid = orig_subid, boot_median = median, lower, upper, ci_length, n_rep),
    boot = read.csv(file.path(boot_dir, paste0(tag, "_crosstracer_boot_onsets.csv"))) %>%
      transmute(subid = orig_subid, bootstrap, est_b = estaget0)
  )
}

# Replicate-level paired differences (participant x replicate, within set)
make_boot_wide <- function(L, k) {
  L$boot %>%
    inner_join(k %>% select(subid, set, participant_id, role), by = "subid") %>%
    select(-subid) %>%
    pivot_wider(names_from = role, values_from = est_b) %>%
    mutate(diff_b = other - ref)
}

# One row per participant (within set): reference vs other tracer
make_wide <- function(L, k) {
  k %>%
    left_join(L$single, by = "subid") %>%
    left_join(L$ci,     by = "subid") %>%
    pivot_wider(
      id_cols     = c(set, participant_id, cohort, combo, apos_both_last,
                      gap_last_scans_yrs, short_interval_ppt),
      names_from  = role,
      values_from = c(tracer, est, lower, upper, ci_length, n_rep, n_scans,
                      n_short_interval, last_age, last_cl, apos_last, in_main_analysis)) %>%
    mutate(
      comparison   = factor(paste(tracer_other, "-", tracer_ref), levels = comp_levels),
      diff         = est_other - est_ref,                   # single-run paired difference
      mean_est     = (est_other + est_ref) / 2,
      gap_yrs      = gap_last_scans_yrs,                    # pair gap / last-scan gap
      gap_signed   = last_age_other - last_age_ref,         # > 0: other tracer scanned later
      marginal_overlap = pmax(lower_other, lower_ref) <= pmin(upper_other, upper_ref),
      flag_extreme = abs(diff) > EXTREME_DIFF |
                     est_ref < ONSET_RANGE[1] | est_ref > ONSET_RANGE[2] |
                     est_other < ONSET_RANGE[1] | est_other > ONSET_RANGE[2],
      gap_band     = factor(cut(gap_yrs, c(-Inf, 0.5, 2, 5, Inf), right = FALSE,
                                labels = names(gap_cols)), levels = names(gap_cols)),
      set_lab      = unname(set_labs[set]))
}

# ---- 3. Summary of paired differences ----------------------------------------
# Lin's concordance correlation coefficient (agreement with the identity line;
# penalises offset and scale differences, unlike Pearson's r). 1/n moments.
ccc <- function(x, y) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]
  if (length(x) < 3) return(NA_real_)
  mx <- mean(x); my <- mean(y)
  2 * mean((x - mx) * (y - my)) / (mean((x - mx)^2) + mean((y - my)^2) + (mx - my)^2)
}

summarise_pairs <- function(w, bw, label) {
  d <- w %>% filter(is.finite(diff))
  n <- nrow(d)
  if (n < 2) return(tibble(analysis = label, n = n))
  bm <- bw %>%
    filter(set == d$set[1], participant_id %in% d$participant_id, is.finite(diff_b))
  # Two-level bootstrap: one participant resample per model replicate; the
  # mean difference, r and CCC are computed on the same resample
  split_b <- split(bm[, c("ref", "other")], bm$bootstrap)
  bs <- t(vapply(split_b, function(r) {
    r <- r[sample(nrow(r), replace = TRUE), , drop = FALSE]
    c(mean_diff = mean(r$other - r$ref),
      r         = if (nrow(r) > 2) suppressWarnings(cor(r$other, r$ref)) else NA_real_,
      ccc       = ccc(r$ref, r$other))
  }, numeric(3)))
  twolvl_b <- bs[, "mean_diff"]
  absd <- abs(d$diff)
  tibble(
    analysis             = label,
    n                    = n,
    median_gap_yrs       = median(d$gap_yrs),
    point_single         = mean(d$diff),
    boot_mean            = mean(twolvl_b),
    ci_lo                = q(twolvl_b, 0.025),
    ci_hi                = q(twolvl_b, 0.975),
    ci_excludes_zero     = q(twolvl_b, 0.025) > 0 | q(twolvl_b, 0.975) < 0,
    n_replicates         = length(twolvl_b),
    median_diff          = median(d$diff),
    sd_diff              = sd(d$diff),
    loa_lo               = mean(d$diff) - 1.96 * sd(d$diff),
    loa_hi               = mean(d$diff) + 1.96 * sd(d$diff),
    median_abs_diff      = median(absd),
    q25_abs_diff         = q(absd, 0.25),
    q75_abs_diff         = q(absd, 0.75),
    mean_abs_diff        = mean(absd),
    pct_abs_gt_1yr       = 100 * mean(absd > 1),
    pct_abs_gt_2yr       = 100 * mean(absd > 2),
    pct_marginal_overlap = 100 * mean(d$marginal_overlap, na.rm = TRUE),
    median_ci_len_ref    = median(d$ci_length_ref, na.rm = TRUE),
    median_ci_len_other  = median(d$ci_length_other, na.rm = TRUE),
    r                    = if (n > 2) cor(d$est_other, d$est_ref) else NA_real_,
    r_lo                 = q(bs[, "r"], 0.025),
    r_hi                 = q(bs[, "r"], 0.975),
    ccc                  = ccc(d$est_ref, d$est_other),
    ccc_lo               = q(bs[, "ccc"], 0.025),
    ccc_hi               = q(bs[, "ccc"], 0.975),
    n_flag_extreme       = sum(d$flag_extreme, na.rm = TRUE)
  )
}

# Signed-gap regression: intercept = tracer difference at zero gap,
# slope = change per year that the other tracer's scan is later. CIs from the
# two-level bootstrap (participants resampled within each model replicate).
gap_regression <- function(d, bw, label) {
  d <- d %>% filter(is.finite(diff), is.finite(gap_signed))
  if (nrow(d) < 5) return(NULL)
  fit <- coef(lm(diff ~ gap_signed, data = d))
  bm <- bw %>%
    filter(set == d$set[1], participant_id %in% d$participant_id, is.finite(diff_b)) %>%
    left_join(d %>% select(participant_id, gap_signed), by = "participant_id")
  boots <- t(vapply(split(bm, bm$bootstrap), function(r) {
    r <- r[sample(nrow(r), replace = TRUE), ]
    coef(lm(diff_b ~ gap_signed, data = r))
  }, numeric(2)))
  tibble(analysis = label, n = nrow(d),
         intercept = unname(fit[1]), intercept_lo = q(boots[, 1], 0.025), intercept_hi = q(boots[, 1], 0.975),
         slope     = unname(fit[2]), slope_lo     = q(boots[, 2], 0.025), slope_hi     = q(boots[, 2], 0.975))
}

# ---- 3b. Difference by time from threshold and by Centiloid -------------------
# Time from threshold for each tracer = age at that tracer's scan - EAOA from
# it (negative = before threshold); x = mean over the two tracers. Centiloid x
# = mean of the two scans' CLs (does not depend on the EAOA estimates).
add_time_cl <- function(d) {
  d %>%
    filter(is.finite(diff)) %>%
    mutate(
      mean_dtt     = ((last_age_ref - est_ref) + (last_age_other - est_other)) / 2,
      mean_last_cl = (last_cl_ref + last_cl_other) / 2,
      status = factor(case_when(apos_last_ref & apos_last_other   ~ "A+ on both",
                                !apos_last_ref & !apos_last_other ~ "A- on both",
                                TRUE                              ~ "A+ on one tracer"),
                      levels = names(status_cols)),
      dtt_band = cut(mean_dtt, c(-Inf, -10, -5, 0, 5, 10, Inf), right = FALSE,
                     labels = c("< -10 y", "-10 to -5 y", "-5 to 0 y", "0 to 5 y", "5 to 10 y", ">= 10 y")),
      cl_band  = cut(mean_last_cl, c(-Inf, 10, 20, 40, 70, Inf), right = FALSE,
                     labels = c("< 10 CL", "10-20 CL", "20-40 CL", "40-70 CL", ">= 70 CL")))
}

band_summ <- function(dat, bw, bvar, xvar) {
  bind_rows(lapply(levels(dat[[bvar]]), function(b) {
    s <- dat %>% filter(.data[[bvar]] == b)
    if (nrow(s) < 2) return(NULL)
    summarise_pairs(s, bw, b) %>%
      mutate(bvar = bvar, band = b, x_mid = median(s[[xvar]]),
             set_lab = dat$set_lab[1],
             n_apos_both = sum(s$status == "A+ on both"),
             n_aneg_both = sum(s$status == "A- on both"))
  }))
}

plot_by_x <- function(dat, bands_df, xvar, bvar, xlab, vline, file_stub, title, show_bands = TRUE) {
  bd  <- bands_df %>% filter(bvar == !!bvar)
  dat <- dat %>% mutate(abs_diff = abs(diff))
  # Full y-range (no zoom). Band summaries (orange) only where band_y is given.
  mk <- function(yv, yl, band_y = NULL, band_lo = NULL, band_hi = NULL) {
    p <- ggplot(dat, aes(x = .data[[xvar]], y = .data[[yv]])) +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
      geom_vline(xintercept = vline, linetype = "dotted", colour = "grey40") +
      geom_point(aes(colour = status), size = 2, alpha = 0.6)
    if (!is.null(band_y))
      p <- p + geom_pointrange(data = bd, inherit.aes = FALSE,
                               aes(x = x_mid, y = .data[[band_y]],
                                   ymin = .data[[band_lo]], ymax = .data[[band_hi]]),
                               colour = "#D55E00", size = 0.6, linewidth = 1)
    p + scale_colour_manual(values = status_cols, name = NULL, drop = FALSE) +
      labs(x = xlab, y = yl) +
      theme_pub()
  }
  p_s <- (if (show_bands) mk("diff", diff_lab(dat), "point_single", "ci_lo", "ci_hi")
          else            mk("diff", diff_lab(dat))) +
    labs(title = "A. Difference")
  p_a <- mk("abs_diff", "|EAOA difference| (years)") +     # no median/IQR summary
    labs(title = "B. Absolute difference")
  if (requireNamespace("patchwork", quietly = TRUE)) {
    fig <- patchwork::wrap_plots(p_s, p_a, ncol = 1) +
      patchwork::plot_layout(guides = "collect") +
      patchwork::plot_annotation(title = title,
                                 theme = theme(plot.title = element_text(size = 18, face = "bold"))) &
      theme(legend.position = "bottom")
    save_plot(fig, paste0(file_stub, ".png"), w = 10, h = 10)
  } else {
    save_plot(p_s, paste0(file_stub, "_signed.png"),   w = 10, h = 5.5)
    save_plot(p_a, paste0(file_stub, "_absolute.png"), w = 10, h = 5.5)
  }
}

# ---- 4. Run for each processing method ---------------------------------------
all_summ <- list(); all_gapreg <- list()
for (tag in names(procs)) {
  lab <- procs[[tag]]
  cat("\n==================== ", lab, " ====================\n", sep = "")
  k  <- key_for_proc(lab)
  L  <- load_proc(tag)
  bw <- make_boot_wide(L, k)
  w  <- make_wide(L, k)

  # Scans below the pooled curve's minimum (truncated to its first point by SILA)
  if (file.exists(traj_path(tag))) {
    min_val <- min(read.csv(traj_path(tag))$val, na.rm = TRUE)
  } else {
    warning("Trajectory file not found, truncated scans NOT removed: ", traj_path(tag))
    min_val <- -Inf
  }
  w <- w %>% mutate(trunc_ref   = last_cl_ref   < min_val,
                    trunc_other = last_cl_other < min_val,
                    truncated   = trunc_ref | trunc_other)
  cat(sprintf("Pooled curve min(val) = %.2f CL. Pairs with >= 1 scan below it (removed from A- / time / CL analyses):\n", min_val))
  print(w %>% filter(set == PRIMARY_SET) %>%
          count(comparison, apos_both_last, truncated, trunc_ref, trunc_other))
  save_csv(w, paste0(tag, "_crosstracer_wide.csv"))

  cat("Pseudo-subjects with no point estimate:", sum(is.na(L$single$est)), "of", nrow(L$single), "\n")
  cat("Replicates per pseudo-subject (n_rep): ",
      paste(range(L$ci$n_rep, na.rm = TRUE), collapse = " to "), "\n", sep = "")

  cp  <- w %>% filter(set == PRIMARY_SET)
  cpf <- cp %>% filter(apos_both_last)     # primary sample: A+ on both, all tracer pairs

  cat("\nClosest pairs, A+ at both paired scans, by comparison and gap band:\n")
  print(cp %>% filter(apos_both_last) %>% count(comparison, cohort, gap_band))

  res <- bind_rows(
    summarise_pairs(cpf, bw, "Primary: A+ on both, all tracer pairs"),
    bind_rows(lapply(comp_levels, function(cmp)
      summarise_pairs(cpf %>% filter(comparison == cmp), bw, paste0("Tracer pair: ", cmp)))),
    bind_rows(lapply(c("ADNI", "OASIS", "WISC"), function(co)
      summarise_pairs(cpf %>% filter(cohort == co), bw, paste0("Cohort: ", co)))),
    bind_rows(lapply(levels(cpf$gap_band), function(g)
      summarise_pairs(cpf %>% filter(gap_band == g), bw, paste0("Gap between scans: ", g)))),
    summarise_pairs(cp %>% filter(!apos_last_ref, !apos_last_other, !truncated), bw,
                    "Descriptive: A- on both, all tracer pairs, above curve minimum")
  ) %>% filter(n > 0) %>% mutate(proc = lab, .before = 1)

  print(as.data.frame(res %>%
          select(analysis, n, median_gap_yrs, point_single, ci_lo, ci_hi, sd_diff,
                 median_abs_diff, q25_abs_diff, q75_abs_diff, pct_abs_gt_2yr,
                 r, ccc, ccc_lo, ccc_hi, n_flag_extreme)),
        digits = 3)
  all_summ[[tag]] <- res

  # ---- Tracer vs scan order: difference ~ signed gap ---------------------------
  greg <- bind_rows(
    gap_regression(cpf, bw, "A+ on both, all tracer pairs"),
    gap_regression(cpf %>% filter(comparison == "PiB - FBP"), bw, "A+ on both, PiB - FBP")) %>%
    mutate(proc = lab, .before = 1)
  cat("\nDifference ~ signed gap (age at less common tracer scan - age at more common tracer scan);",
      "intercept = tracer difference at zero gap:\n")
  print(as.data.frame(greg), digits = 3)
  all_gapreg[[tag]] <- greg

  # ---- A+ on one scan only (closest pair): is the A- scan before the A+ scan's onset?
  disc <- cp %>%
    filter(apos_last_ref != apos_last_other) %>%
    mutate(
      est_pos     = ifelse(apos_last_ref, est_ref, est_other),
      upper_pos   = ifelse(apos_last_ref, upper_ref, upper_other),
      age_neg     = ifelse(apos_last_ref, last_age_other, last_age_ref),
      cl_neg      = ifelse(apos_last_ref, last_cl_other, last_cl_ref),
      cl_pos_scan = ifelse(apos_last_ref, last_cl_ref, last_cl_other),
      neg_before_onset_point = age_neg <= est_pos,
      neg_before_onset_ci    = age_neg <= upper_pos,
      yrs_neg_after_onset    = age_neg - est_pos)
  cat("\nClosest pairs with A+ on one scan only: A- scan before the A+ scan's EAOA?\n")
  print(disc %>% count(comparison, gap_band, neg_before_onset_point, neg_before_onset_ci))
  save_csv(disc, paste0(tag, "_crosstracer_discordant.csv"))

  # ---- Difference by time from threshold and by Centiloid (all statuses) -------
  cp_t  <- add_time_cl(cp %>% filter(!truncated))
  bands <- bind_rows(
    band_summ(cp_t, bw, "dtt_band", "mean_dtt"),
    band_summ(cp_t, bw, "cl_band",  "mean_last_cl")) %>%
    mutate(proc = lab, .before = 1)
  cat("\nDifference by time from threshold and by Centiloid (all tracer pairs and A+/A- statuses; truncated scans removed):\n")
  print(as.data.frame(bands %>%
          select(set_lab, band, n, n_apos_both, n_aneg_both, point_single, ci_lo, ci_hi,
                 median_abs_diff, q25_abs_diff, q75_abs_diff, pct_abs_gt_2yr)), digits = 3)
  save_csv(bands, paste0(tag, "_crosstracer_diff_by_time_and_cl.csv"))

  # ---- Plots (TEMPOS-COMP only) -----------------------------------------------
  if (tag == "wcwm") cpf_comp <- cpf   # kept for the trajectory figure (section 6)

  if (tag == "wcwm" && nrow(cpf) > 1) {
    prim <- res[1, ]

    # (1) Paired differences by cohort, coloured by gap between the two scans
    p_pd <- ggplot(cpf %>% filter(is.finite(diff)), aes(x = cohort, y = diff)) +
      annotate("rect", xmin = -Inf, xmax = Inf, ymin = prim$ci_lo, ymax = prim$ci_hi,
               fill = "#D55E00", alpha = 0.12) +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30") +
      geom_hline(yintercept = prim$point_single, colour = "#D55E00") +
      geom_boxplot(width = 0.3, outlier.shape = NA, colour = "grey40") +
      geom_jitter(aes(colour = gap_band, shape = comparison), width = 0.12, height = 0, size = 1.8, alpha = 0.85) +
      scale_colour_manual(values = gap_cols, drop = FALSE, name = "Gap between\nthe two scans") +
      scale_shape_manual(values = comp_shapes, name = "Tracer pair") +
      labs(x = NULL, y = diff_lab(cpf),
           title = "Within-person EAOA difference, closest cross-tracer pair (A+ on both; TEMPOS-COMP)",
           subtitle = "Orange line and band: mean and two-level bootstrap 95% CI, all cohorts") +
      theme_bw(base_size = 10) +
      theme(plot.subtitle = element_text(size = 8, colour = "grey30"))
    save_plot(p_pd, "eaoa_01_paired_differences.png", w = 8, h = 5)

    # (1b) Difference by signed gap (tracer vs scan order)
    gp <- greg[1, ]
    p_so <- ggplot(cpf, aes(gap_signed, diff)) +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
      geom_vline(xintercept = 0, linetype = "dotted", colour = "grey40") +
      geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey75") +
      geom_point(aes(colour = cohort, shape = comparison), size = 1.8, alpha = 0.8) +
      scale_shape_manual(values = comp_shapes, name = "Tracer pair") +
      labs(x = "Age at less common tracer scan - age at more common tracer scan (years)",
           y = diff_lab(cpf), colour = NULL,
           title = "EAOA difference by which tracer was scanned later (closest pair; A+ on both)",
           subtitle = sprintf("Intercept (difference at zero gap) %.2f y [%.2f, %.2f]; slope %.2f y per year [%.2f, %.2f]; two-level bootstrap CIs",
                              gp$intercept, gp$intercept_lo, gp$intercept_hi,
                              gp$slope, gp$slope_lo, gp$slope_hi)) +
      theme_bw(base_size = 10) +
      theme(plot.subtitle = element_text(size = 8, colour = "grey30"))
    save_plot(p_so, "eaoa_01b_diff_by_signed_gap.png", w = 8, h = 5)

    # (2) Each tracer's EAOA interval per participant (descriptive)
    long <- cpf %>%
      select(participant_id, cohort, mean_est, tracer_ref, tracer_other,
             est_ref, lower_ref, upper_ref, est_other, lower_other, upper_other) %>%
      pivot_longer(-c(participant_id, cohort, mean_est),
                   names_to = c(".value", "role"), names_pattern = "(tracer|est|lower|upper)_(ref|other)") %>%
      mutate(pid = factor(participant_id, levels = unique(cpf$participant_id[order(cpf$mean_est)])))
    p_int <- ggplot(long, aes(y = pid, colour = tracer)) +
      geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0,
                     position = position_dodge(width = 0.6), alpha = 0.8) +
      geom_point(aes(x = est), position = position_dodge(width = 0.6), size = 1) +
      scale_colour_manual(values = tracer_cols) +
      facet_grid(cohort ~ ., scales = "free_y", space = "free_y") +
      labs(x = "EAOA (years): single-run estimate and bootstrap 95% interval", y = NULL, colour = NULL,
           title = "EAOA from each scan of the closest cross-tracer pair (A+ on both; TEMPOS-COMP)") +
      theme_bw(base_size = 9) +
      theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
            panel.grid.major.y = element_blank(), legend.position = "top")
    save_plot(p_int, "eaoa_02_paired_intervals.png", w = 7, h = max(6, 2 + 0.07 * nrow(cpf)))

    # (3) Scatter, with overall agreement statistics
    # (mean difference and limits of agreement are shown in panel B)
    stats_lab <- sprintf(paste(
      "n = %d",
      "Pearson r = %.2f [%.2f, %.2f]",
      "Lin's CCC = %.2f [%.2f, %.2f]",
      "Median |difference| = %.1f y (IQR %.1f-%.1f)",
      sep = "\n"),
      prim$n, prim$r, prim$r_lo, prim$r_hi, prim$ccc, prim$ccc_lo, prim$ccc_hi,
      prim$median_abs_diff, prim$q25_abs_diff, prim$q75_abs_diff)
    # Place the box at the top-left of the data range (hjust = 0 keeps the
    # lines left-aligned; a negative hjust misaligns multi-line labels)
    # Same limits on both axes so the identity line is at 45 degrees
    lims_sc <- range(c(cpf$lower_ref, cpf$upper_ref, cpf$est_ref,
                       cpf$lower_other, cpf$upper_other, cpf$est_other), na.rm = TRUE)
    p_sc <- ggplot(cpf, aes(est_ref, est_other)) +
      geom_abline(linetype = "dashed", colour = "grey40") +
      geom_errorbar(aes(ymin = lower_other, ymax = upper_other), colour = "grey75", width = 0) +
      geom_errorbarh(aes(xmin = lower_ref, xmax = upper_ref), colour = "grey75", height = 0) +
      geom_point(aes(colour = gap_band, shape = comparison), size = 3) +
      annotate("label", x = lims_sc[1], y = lims_sc[2], hjust = 0, vjust = 1, label = stats_lab,
               size = 6, label.size = 0.25, fill = alpha("white", 0.9), lineheight = 1.1) +
      scale_colour_manual(values = gap_cols, drop = FALSE, name = "Gap between scans") +
      scale_shape_manual(values = comp_shapes, name = "Tracer pair") +
      coord_cartesian(xlim = lims_sc, ylim = lims_sc) +   # same limits on both axes; no fixed aspect,
                                                          # so the panel fills its space in the composite
      labs(x = scan_lab(cpf$tracer_ref), y = scan_lab(cpf$tracer_other),
           title = "A. EAOA by tracer, A+ on both") +
      theme_pub()
    save_plot(p_sc, "eaoa_03_scatter.png", w = 8.5, h = 9)

    # (4) Pseudo-Bland-Altman: EAOA difference by the mean Centiloid of the two
    #     scans (mean EAOA mixes age with Centiloid level, so CL is the more
    #     informative x-axis). The same CL disagreement maps to more years where
    #     the pooled curve is shallow (near threshold) than where it is steep.
    cpf_cl <- cpf %>% mutate(mean_cl = (last_cl_ref + last_cl_other) / 2)
    ann <- function(y, lab) annotate("text", x = Inf, y = y, hjust = 1.03, vjust = -0.4,
                                     label = lab, size = 6, colour = "black")
    p_pba <- ggplot(cpf_cl, aes(mean_cl, diff)) +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
      annotate("rect", xmin = -Inf, xmax = Inf, ymin = prim$ci_lo, ymax = prim$ci_hi,
               fill = "grey40", alpha = 0.12) +
      geom_hline(yintercept = prim$point_single, colour = "grey20") +
      geom_hline(yintercept = c(prim$loa_lo, prim$loa_hi), linetype = "dotted", colour = "grey20") +
      geom_point(aes(colour = gap_band, shape = comparison), size = 3) +
      ann(prim$point_single, sprintf("Mean %.2f y [%.2f, %.2f]", prim$point_single, prim$ci_lo, prim$ci_hi)) +
      ann(prim$loa_hi, sprintf("+1.96 SD %.1f y", prim$loa_hi)) +
      ann(prim$loa_lo, sprintf("-1.96 SD %.1f y", prim$loa_lo)) +
      scale_colour_manual(values = gap_cols, drop = FALSE, name = "Gap between scans") +
      scale_shape_manual(values = comp_shapes, name = "Tracer pair") +
      labs(x = "Mean Centiloid of the two scans (TEMPOS-COMP)",
           y = diff_lab(cpf),
           title = "B. Difference by Centiloid, A+ on both") +
      theme_pub()
    save_plot(p_pba, "eaoa_04_pseudo_bland_altman_by_cl.png", w = 8.5, h = 9)

    # (5) EAOA difference by mean Centiloid, closest pair, ALL amyloid statuses
    #     (A- on both, A+ on one, A+ on both); pairs with a scan below the pooled
    #     curve's minimum removed (cp_t). Same data as the top panel of eaoa_07.
    cat("\nPanel C (closest pair, all tracer pairs, truncated scans removed), by status:\n")
    print(cp_t %>% count(comparison, status))
    p_c <- ggplot(cp_t, aes(mean_last_cl, diff)) +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
      geom_vline(xintercept = cl_pos, linetype = "dotted", colour = "grey40") +
      geom_point(aes(colour = status, shape = comparison), size = 3, alpha = 0.7) +
      scale_colour_manual(values = status_cols, drop = FALSE, name = "Amyloid status at the two scans",
                          guide = guide_legend(title.position = "top", order = 1)) +
      scale_shape_manual(values = comp_shapes, name = "Tracer pair",
                         guide = guide_legend(title.position = "top", order = 2)) +
      scale_x_continuous(breaks = seq(-100, 300, by = 10)) +
      labs(x = "Mean Centiloid of the two scans (TEMPOS-COMP)",
           y = diff_lab(cp_t),
           title = "C. Difference by Centiloid, all amyloid statuses") +
      theme_pub() +
      theme(legend.box = "horizontal", legend.box.just = "bottom",   # side by side
            legend.spacing.x = unit(10, "pt"),
            legend.justification = c(1, 0),
            legend.background = element_rect(fill = alpha("white", 0.9), colour = "grey60"),
            legend.margin = margin(6, 8, 6, 8))
    # Legend inside the empty bottom-right of the panel
    # (ggplot2 >= 3.5 uses legend.position.inside; older versions a numeric position)
    p_c <- if (utils::packageVersion("ggplot2") >= "3.5.0") {
      p_c + theme(legend.position = "inside", legend.position.inside = c(0.99, 0.02))
    } else {
      p_c + theme(legend.position = c(0.99, 0.02))
    }

    # Composite (supplement): A scatter + B pseudo-Bland-Altman (A+ on both),
    # C all amyloid statuses
    if (requireNamespace("patchwork", quietly = TRUE)) {
      top_ab <- patchwork::wrap_plots(p_sc, p_pba, nrow = 1) +
        patchwork::plot_layout(guides = "collect") &
        theme(legend.position = "bottom")
      fig_abc <- patchwork::wrap_plots(top_ab, p_c, ncol = 1, heights = c(1, 0.8)) &
        theme(plot.margin = margin(4, 6, 4, 6))
      save_plot(fig_abc, "eaoa_03b_scatter_and_pseudo_BA.png", w = 16, h = 16)
    }

    # (6, 7) By time from threshold and by Centiloid (closest pair, all tracer
    #       pairs); pairs with a scan below the pooled curve's minimum removed.
    #       Points only; band summaries stay in the CSV.
    plot_by_x(cp_t, bands, "mean_dtt", "dtt_band",
              "Mean time from threshold at the two scans (years)", 0,
              "eaoa_06_diff_by_time_from_threshold", "Closest cross-tracer pair",
              show_bands = FALSE)
    plot_by_x(cp_t, bands, "mean_last_cl", "cl_band",
              "Mean Centiloid of the two scans (TEMPOS-COMP)", cl_pos,
              "eaoa_07_diff_by_centiloid", "Closest cross-tracer pair",
              show_bands = FALSE)
  }
}

# ---- 6. Trajectory figure: CL by age -> aligned to pooled curve -> CL by EAOA --
# Same scans (closest cross-tracer pair, A+ on both, TEMPOS-COMP), same y-axis:
#   A  CL vs age at scan           - horizontal spread = time between scans
#   B  aligned to the pooled curve - x = age at scan - participant's mean EAOA
#                                    (the age gap is kept); if the tracers
#                                    agree both scans sit on the curve, and
#                                    each lies |difference|/2 off it otherwise
#   C  CL vs EAOA                  - each scan at its own EAOA; agreement
#                                    turns the pair's line vertical
# Lines join the two scans of a participant (coloured by gap); points are
# filled by tracer. A full version and an example version are written.
traj_file   <- traj_path("wcwm")
EXAMPLE_IDS <- NULL   # set to a vector of participant_ids to choose the examples
N_PER_BAND  <- 3      # otherwise: this many random participants per gap band

make_traj_fig <- function(d, traj, file_stub, title) {
  sc <- d %>%
    filter(is.finite(est_ref), is.finite(est_other)) %>%
    transmute(participant_id, cohort, gap_band,
              mean_eaoa = (est_ref + est_other) / 2,
              ref_tracer   = tracer_ref,   ref_age   = last_age_ref,   ref_cl   = last_cl_ref,   ref_eaoa   = est_ref,
              other_tracer = tracer_other, other_age = last_age_other, other_cl = last_cl_other, other_eaoa = est_other) %>%
    pivot_longer(-c(participant_id, cohort, gap_band, mean_eaoa),
                 names_to = c("role", ".value"), names_pattern = "(ref|other)_(.*)") %>%
    mutate(t_aligned = age - mean_eaoa)
  if (nrow(sc) == 0) return(invisible(NULL))

  y_lim <- range(c(sc$cl, cl_pos), na.rm = TRUE)
  x_b   <- range(sc$t_aligned, na.rm = TRUE) + c(-2, 2)
  tr    <- traj %>% filter(adtime >= x_b[1], adtime <= x_b[2])

  base <- function(p) {
    p +
      geom_hline(yintercept = cl_pos, linetype = "dotted", colour = "grey50") +
      geom_line(aes(group = participant_id, colour = gap_band), linewidth = 0.4, alpha = 0.7) +
      geom_point(aes(fill = tracer), shape = 21, colour = "grey20", size = 1.8, stroke = 0.3) +
      scale_colour_manual(values = gap_cols, drop = FALSE, name = "Gap between scans") +
      scale_fill_manual(values = tracer_cols, name = "Tracer") +
      coord_cartesian(ylim = y_lim) +
      theme_bw(base_size = 10) +
      theme(legend.position = "bottom", plot.title = element_text(size = 10, face = "bold"))
  }
  pA <- base(ggplot(sc, aes(age, cl))) +
    labs(x = "Age at scan (years)", y = "Centiloid (TEMPOS-COMP)", title = "A. Centiloid by age")
  pB <- base(ggplot(sc, aes(t_aligned, cl)) +
               geom_line(data = tr, aes(adtime, val), inherit.aes = FALSE,
                         colour = "black", linewidth = 1) +
               geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40")) +
    labs(x = "Age at scan - participant's mean EAOA (years)", y = NULL,
         title = "B. Aligned to the pooled trajectory")
  pC <- base(ggplot(sc, aes(eaoa, cl))) +
    labs(x = "EAOA from each scan (years)", y = NULL, title = "C. Centiloid by EAOA")

  if (requireNamespace("patchwork", quietly = TRUE)) {
    fig <- patchwork::wrap_plots(pA, pB, pC, nrow = 1) +
      patchwork::plot_layout(guides = "collect") +
      patchwork::plot_annotation(
        title = title,
        caption = paste("Closest cross-tracer pair per participant, A+ on both scans. Lines join each participant's two scans.",
                        "B: black line = pooled TEMPOS-COMP trajectory; scans of a participant who gets the same EAOA from both tracers lie on it.",
                        "C: a vertical line = identical EAOA from the two scans.", sep = "\n")) &
      theme(legend.position = "bottom")
    save_plot(fig, paste0(file_stub, ".png"), w = 15, h = 6)
  } else {
    save_plot(pA, paste0(file_stub, "_A.png"), w = 6, h = 5)
    save_plot(pB, paste0(file_stub, "_B.png"), w = 6, h = 5)
    save_plot(pC, paste0(file_stub, "_C.png"), w = 6, h = 5)
  }
}

if (exists("cpf_comp") && nrow(cpf_comp) > 1 && file.exists(traj_file)) {
  traj <- read.csv(traj_file) %>% select(adtime, val) %>% arrange(adtime)
  make_traj_fig(cpf_comp, traj, "eaoa_08_trajectory_alignment_all",
                "Closest cross-tracer pairs: from age to the pooled trajectory to EAOA (all A+ on both)")
  ex_ids <- if (!is.null(EXAMPLE_IDS)) EXAMPLE_IDS else {
    set.seed(11)
    cpf_comp %>% filter(is.finite(diff)) %>% group_by(gap_band) %>%
      slice_sample(n = N_PER_BAND) %>% pull(participant_id)
  }
  make_traj_fig(cpf_comp %>% filter(participant_id %in% ex_ids), traj,
                "eaoa_08_trajectory_alignment_examples",
                "Closest cross-tracer pairs: examples by gap between scans")
  cat("Example participants in eaoa_08_trajectory_alignment_examples: ",
      paste(ex_ids, collapse = ", "), "\n", sep = "")
} else if (!file.exists(traj_file)) {
  cat("Trajectory file not found, skipping section 6: ", traj_file, "\n", sep = "")
}

summ  <- bind_rows(all_summ)
gapr  <- bind_rows(all_gapreg)
save_csv(summ, "crosstracer_eaoa_summary.csv")
save_csv(gapr, "crosstracer_eaoa_gap_regression.csv")

# ---- 5. Summary forest (point + two-level CI), TEMPOS-COMP and TEMPOS-WC -----
fs <- summ %>%
  filter(!grepl("^Descriptive", analysis), n >= 2) %>%
  mutate(row = factor(paste(proc, "|", analysis, sprintf("(n = %d)", n)),
                      levels = rev(unique(paste(proc, "|", analysis, sprintf("(n = %d)", n))))))
p_fs <- ggplot(fs, aes(y = row)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.3, colour = "#4D4D80") +
  geom_point(aes(x = point_single), colour = "#D55E00", size = 2.5) +
  labs(x = "Mean paired EAOA difference (less common - more common tracer, years)", y = NULL,
       title = "Cross-tracer EAOA: mean paired difference",
       subtitle = "Point: mean of single-run differences. Bar: 95% CI, two-level bootstrap (participants resampled within each model replicate).") +
  theme_bw(base_size = 10) +
  theme(plot.subtitle = element_text(size = 8, colour = "grey30"))
save_plot(p_fs, "eaoa_00_summary_forest.png", w = 10, h = 0.3 * nrow(fs) + 2)

# ---- 5b. Simplified forest: primary analysis only, TEMPOS-WC and TEMPOS-COMP --
# Formatting matches plot_inference_forest_bylevel() in
# analyse_strata_paired_bootstrap_cohort_tracer_realign.R (Figure 3): error bar
# = 95% CI (here two-level bootstrap), point = mean of single-run differences,
# red star when the CI excludes zero, proc order and colours as in that script.
proc_order <- c("TEMPOS-WC", "TEMPOS-COMP")                     # top to bottom
PROC_COLS  <- c("TEMPOS-WC" = "#0072B2", "TEMPOS-COMP" = "#D55E00")
fp <- summ %>%
  filter(grepl("^Primary", analysis), proc %in% proc_order) %>%
  mutate(proc = factor(proc, levels = proc_order)) %>%
  arrange(proc) %>%
  mutate(row_label = sprintf("%s | all tracer pairs (n = %d)", proc, n),
         row_label = factor(row_label, levels = rev(row_label)))
p_fp <- ggplot(fp, aes(y = row_label, colour = proc)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.25, linewidth = 1) +
  geom_point(aes(x = point_single), shape = 16, size = 3) +
  geom_text(aes(x = ci_hi, label = ifelse(ci_excludes_zero, " *", "")),
            hjust = 0, size = 7, colour = "#B2182B", show.legend = FALSE) +
  scale_colour_manual(values = PROC_COLS, breaks = proc_order, name = "Processing") +
  labs(x = "Mean paired EAOA difference (less common - more common tracer, years)", y = NULL) +
  theme_bw(base_size = 12) +
  theme(panel.grid.major.y = element_blank(),
        axis.text.y  = element_text(face = "bold", size = 14),
        axis.text.x  = element_text(size = 14),
        axis.title.x = element_text(face = "bold", size = 14),
        legend.position = "bottom")
ggsave(file.path(out_dir, "eaoa_00b_forest_primary.png"), p_fp,
       width = 10, height = 0.45 * nrow(fp) + 2.5, dpi = 200, bg = "white")

cat("\nOutputs written to ", out_dir, "\n", sep = "")
