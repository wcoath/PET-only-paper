###############################################################################
# eaoa_observed_conversion_concordance_reverter_sensitivity.R
#
# Same analysis as eaoa_observed_conversion_concordance.R, run on two samples:
#   1. all_converters : every observed A- -> A+ converter (reverters scored on
#                       their first crossing)
#   2. no_reverters   : converters who stayed >= 20 CL on every scan after the
#                       crossing. This matches the definition in the
#                       Betthauser et al. (2022, Brain) SILA validation, so it
#                       is the like-for-like comparison with that paper.
#
# Compares model-estimated amyloid onset age (EAOA; estaget0 + 95% bootstrap
# CI, estimated from each participant's FINAL scan) with the OBSERVED
# conversion window [age at last scan < 20 CL, age at first scan >= 20 CL].
#
# Concordance (as % of converters), Overall / each tracer / each cohort:
#   point    : estaget0 within the observed window (ends inclusive)
#   interval : 95% CI overlaps the observed window
#   (secondary) interval_within: 95% CI entirely inside the window
#   Wilson 95% CIs for every percentage.
# Midpoint accuracy: EAOA - midpoint of the observed window (years; negative =
#   estimate earlier), summarised as mean (t-based 95% CI), SD, median [IQR]
#   and mean / median absolute error, as in Betthauser et al. (2022).
# Scan characteristics per group: number of scans (total, mean/SD, median
#   [IQR], range; scans up to and after conversion), follow-up duration
#   (first to last scan), observed window width, and time from conversion
#   to the final scan used for EAOA.
#
# Outputs (out_root):
#   converter_window_flags.csv                 all participants, conversion flags
#   concordance_summary_both_samples.csv       summaries for both samples, stacked
#   concordance_forest_both_samples.png        side-by-side comparison of samples
#   results_text.txt                           draft results paragraph(s), numbers filled
#   all_converters/  and  no_reverters/        full per-sample output set:
#     converter_concordance_detail.csv, concordance_summary.csv,
#     concordance_summary_cohort_x_tracer.csv, caterpillar_*.png,
#     concordance_forest.png, spaghetti_*.png (trimmed + _untrimmed),
#     results_text.txt
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# =============================================================================
# 0. CONFIGURATION
# =============================================================================
root_dir <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper"
data_dir <- file.path(root_dir, "data")
out_root <- file.path(root_dir, "output", "eaoa_observed_concordance")
dir.create(out_root, showWarnings = FALSE, recursive = TRUE)

pet_file   <- file.path(data_dir, "MR-free_suvr_cl_combined_full_adjustment_finalfull_demog.csv")
model_file <- file.path(data_dir, "wcwm_pooled_survival_dataset_ADI_CDR.csv")

POS_THRESHOLD <- 20        # Centiloid positivity threshold
CROSSING      <- "first"   # "first" or "last" A- -> A+ crossing

COHORT_LEVELS <- c("ADNI", "OASIS", "WISC")
TRACER_LEVELS <- c("FBP", "PiB", "FBB", "NAV4694")

# Okabe-Ito, matching the rest of the project
STATUS_COLS <- c("Point in window"            = "#009E73",
                 "CI overlaps, point outside" = "#E69F00",
                 "No overlap"                 = "#D55E00")
WINDOW_COL  <- "grey10"

# =============================================================================
# 1. LOAD DATA
# =============================================================================
df.full <- read.csv(pet_file) %>%
  filter(proc == "TEMPOS-COMP", drop_flag == 0) %>%
  select(participant_id, pet_age, cl, cohort, tracer) %>%
  filter(!is.na(pet_age), !is.na(cl)) %>%
  arrange(participant_id, pet_age)

model.df <- read.csv(model_file) %>%
  select(participant_id, estaget0, boot_lower_estaget0, boot_upper_estaget0,
         model_cohort = cohort, model_tracer = tracer,
         any_of(c("amy_status_last", "last_age"))) %>%
  distinct(participant_id, .keep_all = TRUE)

# Sanity check: with drop_flag == 0 each participant should have one tracer.
multi_tracer <- df.full %>%
  group_by(participant_id) %>%
  summarise(n_tracers = n_distinct(tracer), .groups = "drop") %>%
  filter(n_tracers > 1)
if (nrow(multi_tracer) > 0)
  warning(sprintf("%d participants have >1 tracer after drop_flag == 0; first tracer used.",
                  nrow(multi_tracer)))

# =============================================================================
# 2. OBSERVED CONVERSION WINDOW
# =============================================================================
# For each participant, a "crossing" is a scan >= threshold whose immediately
# preceding scan is < threshold. The window runs from that preceding scan's age
# to the crossing scan's age.
conv_all <- df.full %>%
  group_by(participant_id) %>%
  arrange(pet_age, .by_group = TRUE) %>%
  mutate(pos       = cl >= POS_THRESHOLD,
         prev_pos  = lag(pos),
         prev_age  = lag(pet_age),
         crossing  = pos & !is.na(prev_pos) & !prev_pos) %>%
  summarise(
    cohort          = first(cohort),
    tracer          = first(tracer),
    n_scans         = n(),
    baseline_pos    = first(pos),
    final_pos       = last(pos),
    first_age       = first(pet_age),
    final_age       = last(pet_age),
    # Scans up to and including the crossing scan (first / last crossing)
    n_scans_to_conv_first = if (any(crossing)) min(which(crossing)) else NA_integer_,
    n_scans_to_conv_last  = if (any(crossing)) max(which(crossing)) else NA_integer_,
    final_cl        = last(cl),
    n_crossings     = sum(crossing),
    win_lo_first    = if (any(crossing)) prev_age[min(which(crossing))] else NA_real_,
    win_hi_first    = if (any(crossing)) pet_age[min(which(crossing))]  else NA_real_,
    win_lo_last     = if (any(crossing)) prev_age[max(which(crossing))] else NA_real_,
    win_hi_last     = if (any(crossing)) pet_age[max(which(crossing))]  else NA_real_,
    # Reverter: any scan < threshold after the first crossing
    reverter        = if (any(crossing))
                        any(!pos[seq_along(pos) > min(which(crossing))])
                      else FALSE,
    .groups = "drop"
  ) %>%
  mutate(
    converter = n_crossings > 0,
    obs_lo    = if (CROSSING == "last") win_lo_last else win_lo_first,
    obs_hi    = if (CROSSING == "last") win_hi_last else win_hi_first,
    follow_up_yrs   = final_age - first_age,
    n_scans_to_conv = if (CROSSING == "last") n_scans_to_conv_last else n_scans_to_conv_first,
    n_scans_after_conv = n_scans - n_scans_to_conv,
    group_status = case_when(
      converter               ~ "Converter",
      baseline_pos            ~ "Baseline A+ (excluded)",
      n_scans == 1            ~ "Single scan, A- (excluded)",
      TRUE                    ~ "Stable A- (excluded)"
    )
  )

write.csv(conv_all, file.path(out_root, "converter_window_flags.csv"), row.names = FALSE)

cat("\nParticipant classification (longitudinal PET):\n")
print(table(conv_all$group_status))
cat(sprintf("Converters flagged as reverters: %d\n",
            sum(conv_all$converter & conv_all$reverter)))
cat(sprintf("Converters with >1 crossing: %d\n",
            sum(conv_all$n_crossings > 1)))

# =============================================================================
# PREVIOUSLY REPORTED WITHIN-COHORT SILA ACCURACY (Betthauser et al., 2022,
# Brain; Supplementary Table 4). Used only in the auto-generated results text.
# Values: accuracy % (lower, upper CI), n converters, and mean conversion
# midpoint error in years (lower, upper CI).
# =============================================================================
PREV_SILA <- list(
  ADNI = c(pct = 61.1, lo = 49.9, hi = 72.4, n = 72,
           mid = -0.42, mid_lo = -0.83, mid_hi = -0.01),
  WISC = c(pct = 77.3, lo = 59.8, hi = 94.8, n = 22,     # reported as WRAP
           mid = -0.64, mid_lo = -1.35, mid_hi =  0.08)
)
PREV_LABEL <- c(ADNI = "ADNI", WISC = "WISC/WRAP")

# Minimum group size for a cohort/tracer to count in the "ranged from" clause
MIN_N_FOR_RANGE <- 10

# =============================================================================
# 3-7. PER-SAMPLE ANALYSIS
# =============================================================================
# run_sample() runs scoring, summaries and every figure for one converter
# sample, writing to out_dir. Returns the summary table tagged with the sample.
run_sample <- function(conv_in, out_dir, sample_lab) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  cat(sprintf("\n\n################ SAMPLE: %s ################\n", sample_lab))

  # Every figure saved in this function gets the sample as a caption, so
  # files from the two samples can't be confused once copied elsewhere.
  ggsave <- function(filename, plot, ...)
    ggplot2::ggsave(filename,
                    plot + labs(caption = sprintf("Sample: %s", sample_lab)), ...)

  # =============================================================================
  # 3. JOIN MODEL ESTIMATES AND SCORE CONCORDANCE
  # =============================================================================
  conv <- conv_in %>%
    left_join(model.df, by = "participant_id")

  n_no_est <- sum(!is.finite(conv$estaget0))
  if (n_no_est > 0)
    cat(sprintf("Converters without a model estimate (excluded from concordance): %d\n", n_no_est))

  # Cohort / tracer labels come from the longitudinal data; report disagreement.
  n_coh_mismatch <- sum(!is.na(conv$model_cohort) & conv$model_cohort != conv$cohort)
  n_trc_mismatch <- sum(!is.na(conv$model_tracer) & conv$model_tracer != conv$tracer)
  if (n_coh_mismatch + n_trc_mismatch > 0)
    cat(sprintf("Label mismatch vs model file: cohort = %d, tracer = %d\n",
                n_coh_mismatch, n_trc_mismatch))

  conv <- conv %>%
    filter(is.finite(estaget0),
           is.finite(boot_lower_estaget0), is.finite(boot_upper_estaget0)) %>%
    mutate(
      cohort = factor(cohort, levels = intersect(COHORT_LEVELS, unique(cohort))),
      tracer = factor(tracer, levels = c(intersect(TRACER_LEVELS, unique(tracer)),
                                         setdiff(unique(tracer), TRACER_LEVELS))),
      obs_width   = obs_hi - obs_lo,
      obs_mid     = (obs_lo + obs_hi) / 2,
      ci_width    = boot_upper_estaget0 - boot_lower_estaget0,

      # Midpoint accuracy (as in Betthauser et al., 2022): EAOA minus the
      # midpoint of the observed window. Negative = estimate earlier.
      midpoint_err     = estaget0 - obs_mid,
      abs_midpoint_err = abs(midpoint_err),
      # Time from the first A+ scan to the final scan used for estaget0
      yrs_conv_to_final = final_age - obs_hi,

      point_in       = estaget0 >= obs_lo & estaget0 <= obs_hi,
      interval_overlap = boot_lower_estaget0 <= obs_hi & boot_upper_estaget0 >= obs_lo,
      interval_within = boot_lower_estaget0 >= obs_lo & boot_upper_estaget0 <= obs_hi,

      # Signed distance from the point estimate to the window (0 if inside;
      # negative = estimate earlier than window, positive = later).
      point_dist = case_when(estaget0 < obs_lo ~ estaget0 - obs_lo,
                             estaget0 > obs_hi ~ estaget0 - obs_hi,
                             TRUE              ~ 0),
      point_side = case_when(estaget0 < obs_lo ~ "Early",
                             estaget0 > obs_hi ~ "Late",
                             TRUE              ~ "Within"),
      status = factor(case_when(point_in         ~ "Point in window",
                                interval_overlap ~ "CI overlaps, point outside",
                                TRUE             ~ "No overlap"),
                      levels = names(STATUS_COLS))
    )

  write.csv(conv %>%
              select(participant_id, cohort, tracer,
                     n_scans, n_scans_to_conv, n_scans_after_conv, n_crossings, reverter,
                     first_age, final_age, follow_up_yrs, yrs_conv_to_final, final_cl,
                     obs_lo, obs_hi, obs_mid, obs_width,
                     estaget0, boot_lower_estaget0, boot_upper_estaget0, ci_width,
                     midpoint_err, abs_midpoint_err,
                     point_in, interval_overlap, interval_within,
                     point_side, point_dist, status,
                     any_of(c("model_cohort", "model_tracer", "amy_status_last"))),
            file.path(out_dir, "converter_concordance_detail.csv"), row.names = FALSE)

  # =============================================================================
  # 4. CONCORDANCE SUMMARIES
  # =============================================================================
  wilson <- function(x, n, z = qnorm(0.975)) {
    if (n == 0) return(c(NA_real_, NA_real_))
    p      <- x / n
    denom  <- 1 + z^2 / n
    centre <- (p + z^2 / (2 * n)) / denom
    half   <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / denom
    100 * c(centre - half, centre + half)
  }

  # Mean with t-based 95% CI (NA when n < 2)
  t_ci <- function(x) {
    x <- x[is.finite(x)]; n <- length(x)
    if (n < 2) return(c(mean = if (n == 1) x else NA_real_, lo = NA_real_, hi = NA_real_))
    se <- sd(x) / sqrt(n); m <- mean(x)
    c(mean = m, lo = m - qt(0.975, n - 1) * se, hi = m + qt(0.975, n - 1) * se)
  }
  qq <- function(x, p) unname(quantile(x, p, na.rm = TRUE))

  summarise_conc <- function(df) {
    n   <- nrow(df)
    mp  <- t_ci(df$midpoint_err)
    out <- tibble(
      n_converters        = n,
      n_reverters         = sum(df$reverter),

      # ---- Scan / follow-up characteristics ---------------------------------
      n_scans_total          = sum(df$n_scans),
      n_scans_mean           = mean(df$n_scans),
      n_scans_sd             = sd(df$n_scans),
      n_scans_median         = median(df$n_scans),
      n_scans_q25            = qq(df$n_scans, 0.25),
      n_scans_q75            = qq(df$n_scans, 0.75),
      n_scans_min            = min(df$n_scans),
      n_scans_max            = max(df$n_scans),
      n_scans_to_conv_median = median(df$n_scans_to_conv),
      n_scans_after_conv_median = median(df$n_scans_after_conv),
      follow_up_mean         = mean(df$follow_up_yrs),
      follow_up_sd           = sd(df$follow_up_yrs),
      follow_up_median       = median(df$follow_up_yrs),
      follow_up_q25          = qq(df$follow_up_yrs, 0.25),
      follow_up_q75          = qq(df$follow_up_yrs, 0.75),
      follow_up_min          = min(df$follow_up_yrs),
      follow_up_max          = max(df$follow_up_yrs),
      obs_width_mean         = mean(df$obs_width),
      obs_width_sd           = sd(df$obs_width),
      median_obs_width       = median(df$obs_width),
      obs_width_q25          = qq(df$obs_width, 0.25),
      obs_width_q75          = qq(df$obs_width, 0.75),
      yrs_conv_to_final_median = median(df$yrs_conv_to_final),
      yrs_conv_to_final_q25  = qq(df$yrs_conv_to_final, 0.25),
      yrs_conv_to_final_q75  = qq(df$yrs_conv_to_final, 0.75),
      median_ci_width        = median(df$ci_width),

      # ---- Midpoint accuracy: EAOA - window midpoint (years) ---------------
      midpoint_err_mean      = mp[["mean"]],
      midpoint_err_lo        = mp[["lo"]],
      midpoint_err_hi        = mp[["hi"]],
      midpoint_err_sd        = sd(df$midpoint_err),
      midpoint_err_median    = median(df$midpoint_err),
      midpoint_err_q25       = qq(df$midpoint_err, 0.25),
      midpoint_err_q75       = qq(df$midpoint_err, 0.75),
      abs_midpoint_err_mean  = mean(df$abs_midpoint_err),
      abs_midpoint_err_median = median(df$abs_midpoint_err),

      n_point_in          = sum(df$point_in),
      pct_point_in        = 100 * mean(df$point_in),
      n_interval_overlap  = sum(df$interval_overlap),
      pct_interval_overlap = 100 * mean(df$interval_overlap),
      n_interval_within   = sum(df$interval_within),
      pct_interval_within = 100 * mean(df$interval_within),
      n_point_early       = sum(df$point_side == "Early"),
      n_point_late        = sum(df$point_side == "Late"),
      median_abs_dist_outside = if (any(!df$point_in))
                                  median(abs(df$point_dist[!df$point_in])) else NA_real_
    )
    w_pt <- wilson(out$n_point_in, n)
    w_iv <- wilson(out$n_interval_overlap, n)
    w_wi <- wilson(out$n_interval_within, n)
    out %>% mutate(pct_point_in_lo         = w_pt[1], pct_point_in_hi         = w_pt[2],
                   pct_interval_overlap_lo = w_iv[1], pct_interval_overlap_hi = w_iv[2],
                   pct_interval_within_lo  = w_wi[1], pct_interval_within_hi  = w_wi[2])
  }

  by_group <- function(df, var, label) {
    df %>%
      group_by(level = .data[[var]]) %>%
      group_modify(~ summarise_conc(.x)) %>%
      ungroup() %>%
      mutate(grouping = label, level = as.character(level), .before = 1)
  }

  summary_tbl <- bind_rows(
    summarise_conc(conv) %>% mutate(grouping = "Overall", level = "All", .before = 1),
    by_group(conv, "tracer", "Tracer"),
    by_group(conv, "cohort", "Cohort")
  )
  write.csv(summary_tbl, file.path(out_dir, "concordance_summary.csv"), row.names = FALSE)

  summary_cxt <- conv %>%
    group_by(cohort, tracer) %>%
    group_modify(~ summarise_conc(.x)) %>%
    ungroup()
  write.csv(summary_cxt, file.path(out_dir, "concordance_summary_cohort_x_tracer.csv"),
            row.names = FALSE)

  cat(sprintf("\nConcordance (crossing = '%s'):\n", CROSSING))
  print(summary_tbl %>%
          transmute(grouping, level, n = n_converters,
                    point    = sprintf("%.1f%% [%.1f, %.1f]", pct_point_in,
                                       pct_point_in_lo, pct_point_in_hi),
                    interval = sprintf("%.1f%% [%.1f, %.1f]", pct_interval_overlap,
                                       pct_interval_overlap_lo, pct_interval_overlap_hi),
                    midpoint_err = sprintf("%+.2f [%+.2f, %+.2f]", midpoint_err_mean,
                                           midpoint_err_lo, midpoint_err_hi),
                    scans    = sprintf("%.0f [%.0f-%.0f]", n_scans_median,
                                       n_scans_q25, n_scans_q75),
                    follow_up = sprintf("%.1f [%.1f-%.1f]", follow_up_median,
                                        follow_up_q25, follow_up_q75)),
        row.names = FALSE)

  # =============================================================================
  # 5. CATERPILLAR PLOTS
  # =============================================================================
  # One row per converter, ordered by observed window (lower bound, then upper).
  # Black = observed [last A-, first A+] window; coloured segment = model 95% CI,
  # drawn just below the window; dot = estaget0. Colour = concordance status.
  Y_NUDGE <- 0.3

  make_caterpillar <- function(df, facet_var = NULL, title) {
    d <- df
    if (!is.null(facet_var)) {
      d <- d %>% mutate(fv = droplevels(as.factor(.data[[facet_var]])))
      n_lab <- d %>%
        group_by(fv) %>%
        summarise(facet_lab = sprintf("%s (n = %d; point %.0f%%, CI %.0f%%)",
                                      as.character(fv[1]), n(),
                                      100 * mean(point_in), 100 * mean(interval_overlap)),
                  .groups = "drop")
      d <- d %>%
        left_join(n_lab, by = "fv") %>%
        mutate(facet_lab = factor(facet_lab, levels = n_lab$facet_lab)) %>%
        group_by(fv)
    } else {
      d <- d %>% mutate(facet_lab = sprintf("All converters (n = %d; point %.0f%%, CI %.0f%%)",
                                            n(), 100 * mean(point_in),
                                            100 * mean(interval_overlap)))
    }
    d <- d %>%
      arrange(obs_lo, obs_hi, .by_group = TRUE) %>%
      mutate(yrank = row_number()) %>%
      ungroup()

    # Robust x-range: 0.5-99.5th percentile of everything drawn, so a few very
    # wide CIs don't squash the axis (segments are clipped, not dropped).
    x_vals <- c(d$obs_lo, d$obs_hi, d$boot_lower_estaget0, d$boot_upper_estaget0, d$estaget0)
    x_lim  <- quantile(x_vals, c(0.005, 0.995), na.rm = TRUE, names = FALSE)
    x_lim  <- x_lim + c(-1, 1)

    n_facets <- if (is.null(facet_var)) 1 else n_distinct(d$facet_lab)
    ncol_f   <- min(2, n_facets)
    max_rows <- max(d$yrank)

    p <- ggplot(d) +
      geom_segment(aes(x = obs_lo, xend = obs_hi, y = yrank, yend = yrank),
                   colour = WINDOW_COL, linewidth = 0.6) +
      geom_segment(aes(x = boot_lower_estaget0, xend = boot_upper_estaget0,
                       y = yrank - Y_NUDGE, yend = yrank - Y_NUDGE, colour = status),
                   linewidth = 0.5, alpha = 0.8) +
      geom_point(aes(x = estaget0, y = yrank - Y_NUDGE, colour = status),
                 size = 0.8) +
      facet_wrap(vars(facet_lab), scales = "free_y", ncol = ncol_f) +
      scale_colour_manual(values = STATUS_COLS, name = NULL, drop = FALSE) +
      coord_cartesian(xlim = x_lim) +
      labs(title = title,
           subtitle = paste0("Black = observed window [last scan < ", POS_THRESHOLD,
                             " CL, first scan >= ", POS_THRESHOLD,
                             " CL]; coloured = model 95% CI with point estimate (from final scan)."),
           x = "Age (years)", y = "Converters (ordered by observed window)") +
      theme_bw(base_size = 11) +
      theme(plot.title         = element_text(face = "bold"),
            plot.subtitle      = element_text(colour = "grey40", size = 8.5),
            axis.text.y        = element_blank(),
            axis.ticks.y       = element_blank(),
            panel.grid.major.y = element_blank(),
            panel.grid.minor   = element_blank(),
            strip.background   = element_rect(fill = "grey92"),
            strip.text         = element_text(face = "bold"),
            legend.position    = "bottom")

    n_panel_rows <- ceiling(n_facets / ncol_f)
    attr(p, "fig_h") <- max(5, n_panel_rows * (0.04 * max_rows + 1.2) + 1)
    attr(p, "fig_w") <- if (ncol_f == 1) 9 else 14
    p
  }

  save_cat <- function(p, fname) {
    ggsave(file.path(out_dir, fname), p,
           width = attr(p, "fig_w"), height = attr(p, "fig_h"),
           dpi = 200, limitsize = FALSE)
    cat(sprintf("  wrote %s\n", fname))
  }

  cat("\nWriting figures:\n")
  save_cat(make_caterpillar(conv, NULL,     "Model EAOA vs observed conversion window"),
           "caterpillar_overall.png")
  save_cat(make_caterpillar(conv, "tracer", "Model EAOA vs observed conversion window, by tracer"),
           "caterpillar_by_tracer.png")
  save_cat(make_caterpillar(conv, "cohort", "Model EAOA vs observed conversion window, by cohort"),
           "caterpillar_by_cohort.png")

  # =============================================================================
  # 6. CONCORDANCE FOREST (point vs interval, with Wilson 95% CI)
  # =============================================================================
  forest_df <- bind_rows(
    summary_tbl %>% transmute(grouping, level, n_converters,
                              metric = "Point estimate in window",
                              pct = pct_point_in, lo = pct_point_in_lo, hi = pct_point_in_hi),
    summary_tbl %>% transmute(grouping, level, n_converters,
                              metric = "95% CI overlaps window",
                              pct = pct_interval_overlap, lo = pct_interval_overlap_lo,
                              hi = pct_interval_overlap_hi)
  ) %>%
    mutate(metric   = factor(metric, levels = c("Point estimate in window",
                                                "95% CI overlaps window")),
           grouping = factor(grouping, levels = c("Overall", "Tracer", "Cohort")),
           row_lab  = sprintf("%s (n = %d)", level, n_converters),
           row_lab  = factor(row_lab, levels = rev(unique(row_lab))))

  p_forest <- ggplot(forest_df, aes(x = pct, y = row_lab, colour = metric)) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25) +
    geom_point(size = 2.2) +
    geom_text(aes(x = hi, label = sprintf(" %.0f%%", pct)),
              hjust = 0, size = 3, show.legend = FALSE) +
    facet_grid(grouping ~ metric, scales = "free_y", space = "free_y") +
    scale_colour_manual(values = c("Point estimate in window" = "#0072B2",
                                   "95% CI overlaps window"   = "#D55E00"),
                        name = NULL) +
    scale_x_continuous(limits = c(0, 112), breaks = seq(0, 100, 25)) +
    labs(title = "Concordance of model EAOA with observed conversion window",
         subtitle = "% of converters; bars = Wilson 95% CI",
         x = "Concordance (%)", y = NULL) +
    theme_bw(base_size = 11) +
    theme(plot.title       = element_text(face = "bold"),
          plot.subtitle    = element_text(colour = "grey40", size = 9),
          strip.background = element_rect(fill = "grey92"),
          strip.text.y     = element_text(face = "bold", angle = 0),
          panel.grid.minor = element_blank(),
          legend.position  = "none")

  ggsave(file.path(out_dir, "concordance_forest.png"), p_forest,
         width = 10, height = 1.2 + 0.45 * n_distinct(forest_df$row_lab) + 1, dpi = 200)
  cat("  wrote concordance_forest.png\n")

  # =============================================================================
  # 7. SPAGHETTI PLOTS: longitudinal CL for converters, by concordance status
  # =============================================================================
  # One line per converter (all their scans), faceted and coloured by status.
  #   (a) CL vs age, with each converter's estaget0 marked as an x on the
  #       20 CL line. Overall, and as a grid by tracer / by cohort.
  #   (b) CL vs time from estimated onset (pet_age - estaget0). If the model
  #       is accurate, trajectories should cross 20 CL close to x = 0.
  spag <- df.full %>%
    select(participant_id, pet_age, cl) %>%
    inner_join(conv %>% select(participant_id, status, estaget0, cohort, tracer),
               by = "participant_id") %>%
    mutate(t_from_est = pet_age - estaget0) %>%
    arrange(participant_id, pet_age)

  onset_pts <- spag %>% distinct(participant_id, status, estaget0, cohort, tracer)

  make_spaghetti <- function(d, x_var, x_lab, row_var = NULL, title, trim = TRUE) {
    # Per-panel n, shown top-left of each panel
    n_df <- onset_pts %>%
      count(across(all_of(c(row_var, "status"))), name = "n") %>%
      mutate(lab = sprintf("n = %d", n))

    # trim = TRUE clips axes to the central data range; FALSE shows everything,
    # including the onset markers (x) and the 20 CL line.
    if (trim) {
      x_lim <- quantile(d[[x_var]], c(0.005, 0.995), na.rm = TRUE, names = FALSE)
      y_lim <- quantile(d$cl,       c(0.002, 0.998), na.rm = TRUE, names = FALSE)
    } else {
      x_all <- c(d[[x_var]], if (x_var == "pet_age") onset_pts$estaget0 else 0)
      x_lim <- range(x_all,                 na.rm = TRUE, finite = TRUE)
      y_lim <- range(c(d$cl, POS_THRESHOLD), na.rm = TRUE, finite = TRUE)
    }

    p <- ggplot(d, aes(x = .data[[x_var]], y = cl, group = participant_id, colour = status)) +
      geom_hline(yintercept = POS_THRESHOLD, linetype = "dashed", colour = "grey30") +
      geom_line(alpha = 0.35, linewidth = 0.3) +
      geom_point(alpha = 0.5, size = 0.5)

    if (x_var == "pet_age") {
      p <- p + geom_point(data = onset_pts,
                          aes(x = estaget0, y = POS_THRESHOLD),
                          inherit.aes = FALSE, shape = 4, size = 0.9,
                          colour = "grey10", alpha = 0.6)
    } else {
      p <- p + geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30")
    }

    facet <- if (is.null(row_var)) facet_wrap(~ status, nrow = 1)
             else facet_grid(reformulate("status", row_var))

    p +
      geom_text(data = n_df, aes(x = -Inf, y = Inf, label = lab),
                inherit.aes = FALSE, hjust = -0.15, vjust = 1.5,
                size = 3, colour = "grey20") +
      facet +
      scale_colour_manual(values = STATUS_COLS, guide = "none") +
      coord_cartesian(xlim = x_lim, ylim = y_lim) +
      labs(title = title, x = x_lab, y = "Centiloid") +
      theme_bw(base_size = 11) +
      theme(plot.title       = element_text(face = "bold"),
            plot.subtitle    = element_text(colour = "grey40", size = 8.5),
            strip.background = element_rect(fill = "grey92"),
            strip.text       = element_text(face = "bold"),
            panel.grid.minor = element_blank())
  }

  age_sub <- sprintf("Dashed line = %d CL; x = model point estimate of onset age (estaget0).",
                     POS_THRESHOLD)

  aligned_sub <- sprintf(paste0("Dashed lines = %d CL and estimated onset (x = 0). ",
                                "Accurate estimates cross %d CL near x = 0."),
                         POS_THRESHOLD, POS_THRESHOLD)

  # Each figure is written twice: trimmed (axes clipped to the central data
  # range) and untrimmed (full range, suffix _untrimmed).
  for (trim in c(TRUE, FALSE)) {
    sfx       <- if (trim) "" else "_untrimmed"
    trim_note <- if (trim) "" else " (untrimmed axes)"

    p_sp <- make_spaghetti(spag, "pet_age", "Age (years)", NULL,
                           paste0("Converter Centiloid trajectories by concordance status", trim_note),
                           trim = trim) +
      labs(subtitle = age_sub)
    fname <- sprintf("spaghetti_by_status%s.png", sfx)
    ggsave(file.path(out_dir, fname), p_sp, width = 14, height = 5, dpi = 200)
    cat(sprintf("  wrote %s\n", fname))

    for (rv in c("tracer", "cohort")) {
      n_rows <- n_distinct(spag[[rv]])
      p_sp_g <- make_spaghetti(spag, "pet_age", "Age (years)", rv,
                               sprintf("Converter Centiloid trajectories by concordance status and %s%s",
                                       rv, trim_note),
                               trim = trim) +
        labs(subtitle = age_sub)
      fname <- sprintf("spaghetti_by_status_x_%s%s.png", rv, sfx)
      ggsave(file.path(out_dir, fname), p_sp_g,
             width = 14, height = 1 + 3.2 * n_rows, dpi = 200)
      cat(sprintf("  wrote %s\n", fname))
    }

    p_sp_t <- make_spaghetti(spag, "t_from_est",
                             "Time from estimated onset (years; age - estaget0)", NULL,
                             paste0("Converter Centiloid trajectories aligned to model-estimated onset",
                                    trim_note),
                             trim = trim) +
      labs(subtitle = aligned_sub)
    fname <- sprintf("spaghetti_by_status_aligned_to_estaget0%s.png", sfx)
    ggsave(file.path(out_dir, fname), p_sp_t, width = 14, height = 5, dpi = 200)
    cat(sprintf("  wrote %s\n", fname))
  }

  summary_tbl %>% mutate(sample = sample_lab, .before = 1)
}

# =============================================================================
# 8. AUTO-GENERATED RESULTS TEXT
# =============================================================================
fmt_ci <- function(pct, lo, hi)
  sprintf("%.0f%% (95%% CI %.0f\u2013%.0f%%)", pct, lo, hi)

# Years to 2 dp with a typographic minus sign
fmt_yr <- function(x) {
  if (is.na(x)) return("NA")
  out <- sprintf("%.2f", x)
  sub("^-", "\u2212", out)
}

get_row <- function(s, grouping, level) {
  r <- s[s$grouping == grouping & s$level == level, ]
  if (nrow(r) == 0) NULL else r[1, ]
}

results_paragraph <- function(s, sample_tag) {
  ov <- get_row(s, "Overall", "All")

  intro <- if (sample_tag == "no_reverters")
    sprintf(paste0("Among the %d participants with an observed A\u2212 to A+ conversion ",
                   "during follow-up who remained A+ on all subsequent scans"),
            ov$n_converters)
  else
    sprintf(paste0("Among the %d participants with an observed A\u2212 to A+ conversion ",
                   "during follow-up%s"),
            ov$n_converters,
            if (ov$n_reverters > 0)
              sprintf(" (including %d who later returned below %d CL)",
                      ov$n_reverters, POS_THRESHOLD) else "")

  s1 <- sprintf(paste0("%s, the pooled model's EAOA fell within the observed conversion ",
                       "window (between the age at the last A\u2212 scan and the first A+ scan) ",
                       "for %d of %d converters, %s."),
                intro, ov$n_point_in, ov$n_converters,
                fmt_ci(ov$pct_point_in, ov$pct_point_in_lo, ov$pct_point_in_hi))

  # Scan / follow-up description of these converters
  s_scans <- sprintf(paste0("These converters had a median of %.0f PET scans (IQR %.0f\u2013%.0f; ",
                            "%d scans in total) over a median follow-up of %.1f years ",
                            "(IQR %.1f\u2013%.1f), and the median observed conversion window ",
                            "was %.1f years (IQR %.1f\u2013%.1f)."),
                     ov$n_scans_median, ov$n_scans_q25, ov$n_scans_q75, ov$n_scans_total,
                     ov$follow_up_median, ov$follow_up_q25, ov$follow_up_q75,
                     ov$median_obs_width, ov$obs_width_q25, ov$obs_width_q75)

  # Comparison with previously reported within-cohort accuracy
  cmp_parts <- c()
  for (coh in names(PREV_SILA)) {
    r <- get_row(s, "Cohort", coh)
    if (is.null(r)) next
    pv <- PREV_SILA[[coh]]
    cmp_parts <- c(cmp_parts, sprintf(
      "%s: %.0f%% [%.0f\u2013%.0f%%] here vs. %.1f%% [%.1f\u2013%.1f%%] previously",
      PREV_LABEL[[coh]], r$pct_point_in, r$pct_point_in_lo, r$pct_point_in_hi,
      pv[["pct"]], pv[["lo"]], pv[["hi"]]))
  }
  s2 <- if (length(cmp_parts) > 0)
    sprintf(paste0("This is comparable to the within-cohort SILA accuracy previously ",
                   "reported for the same cohorts (%s; Betthauser et al., 2022)."),
            paste(cmp_parts, collapse = "; "))
  else ""

  # Midpoint accuracy, with previous within-cohort values
  mid_parts <- c()
  for (coh in names(PREV_SILA)) {
    r <- get_row(s, "Cohort", coh)
    if (is.null(r)) next
    pv <- PREV_SILA[[coh]]
    mid_parts <- c(mid_parts, sprintf(
      "%s: %s (%s to %s) here vs. %s (%s to %s) previously",
      PREV_LABEL[[coh]],
      fmt_yr(r$midpoint_err_mean), fmt_yr(r$midpoint_err_lo), fmt_yr(r$midpoint_err_hi),
      fmt_yr(pv[["mid"]]), fmt_yr(pv[["mid_lo"]]), fmt_yr(pv[["mid_hi"]])))
  }
  s_mid <- sprintf(paste0("The mean difference between EAOA and the midpoint of the observed ",
                          "conversion window was %s years (95%% CI %s to %s; median absolute ",
                          "difference %s years)%s."),
                   fmt_yr(ov$midpoint_err_mean), fmt_yr(ov$midpoint_err_lo),
                   fmt_yr(ov$midpoint_err_hi), fmt_yr(ov$abs_midpoint_err_median),
                   if (length(mid_parts) > 0)
                     sprintf(", similar to previous within-cohort estimates (%s)",
                             paste(mid_parts, collapse = "; "))
                   else "")

  s3 <- sprintf(paste0("The 95%% bootstrapped EAOA interval overlapped the observed ",
                       "conversion window in %d of %d converters, %s, reflecting that the ",
                       "bootstrapped interval captures uncertainty in the population ",
                       "trajectory rather than individual variation in amyloid ",
                       "accumulation rates."),
                ov$n_interval_overlap, ov$n_converters,
                fmt_ci(ov$pct_interval_overlap, ov$pct_interval_overlap_lo,
                       ov$pct_interval_overlap_hi))

  grp <- s %>% filter(grouping %in% c("Tracer", "Cohort"),
                      n_converters >= MIN_N_FOR_RANGE)
  s4 <- if (nrow(grp) >= 2) {
    lo_r <- grp[which.min(grp$pct_point_in), ]
    hi_r <- grp[which.max(grp$pct_point_in), ]
    sprintf(paste0("Point-estimate concordance ranged from %.0f%% (%s, n = %d) to ",
                   "%.0f%% (%s, n = %d) across cohorts and tracers with at least %d ",
                   "converters (Supplementary Figure X)."),
            lo_r$pct_point_in, lo_r$level, lo_r$n_converters,
            hi_r$pct_point_in, hi_r$level, hi_r$n_converters, MIN_N_FOR_RANGE)
  } else ""

  parts <- c(s1, s_scans, s2, s_mid, s3, s4)
  paste(parts[nzchar(parts)], collapse = " ")
}

sensitivity_sentence <- function(s_all, s_norev) {
  a <- get_row(s_all,   "Overall", "All")
  b <- get_row(s_norev, "Overall", "All")
  sprintf(paste0("Excluding the %d converters who later returned below %d CL ",
                 "(n = %d remaining), point-estimate concordance was %s, ",
                 "interval overlap was %s and mean midpoint error was %s years ",
                 "(vs. %.0f%%, %.0f%% and %s years in all converters)."),
          a$n_converters - b$n_converters, POS_THRESHOLD, b$n_converters,
          fmt_ci(b$pct_point_in, b$pct_point_in_lo, b$pct_point_in_hi),
          fmt_ci(b$pct_interval_overlap, b$pct_interval_overlap_lo,
                 b$pct_interval_overlap_hi),
          fmt_yr(b$midpoint_err_mean),
          a$pct_point_in, a$pct_interval_overlap, fmt_yr(a$midpoint_err_mean))
}

# =============================================================================
# 9. RUN BOTH SAMPLES
# =============================================================================
SAMPLES <- list(
  list(tag = "all_converters",
       lab = "All converters",
       sel = function(d) d %>% filter(converter)),
  list(tag = "no_reverters",
       lab = "Converters who remained A+ (reverters excluded)",
       sel = function(d) d %>% filter(converter, !reverter))
)

res_list  <- list()
para_list <- list()
for (smp in SAMPLES) {
  s <- run_sample(smp$sel(conv_all), file.path(out_root, smp$tag), smp$lab)
  res_list[[smp$tag]]  <- s
  para_list[[smp$tag]] <- results_paragraph(s, smp$tag)
  writeLines(c(sprintf("[%s]", smp$lab), "", para_list[[smp$tag]]),
             file.path(out_root, smp$tag, "results_text.txt"), useBytes = TRUE)
}

both <- bind_rows(res_list)
write.csv(both, file.path(out_root, "concordance_summary_both_samples.csv"),
          row.names = FALSE)

results_lines <- c(
  "DRAFT RESULTS TEXT (auto-generated; check before use)",
  "",
  "== Primary: converters who remained A+ (matches Betthauser et al., 2022 definition) ==",
  "",
  para_list[["no_reverters"]],
  "",
  "== Alternative: all converters, including reverters ==",
  "",
  para_list[["all_converters"]],
  "",
  "== Sensitivity sentence (use with the all-converters paragraph) ==",
  "",
  sensitivity_sentence(res_list[["all_converters"]], res_list[["no_reverters"]])
)
writeLines(results_lines, file.path(out_root, "results_text.txt"), useBytes = TRUE)
cat("\n", paste(results_lines, collapse = "\n"), "\n", sep = "")

# =============================================================================
# 10. COMPARISON FOREST: both samples side by side
# =============================================================================
sample_labs <- vapply(SAMPLES, `[[`, character(1), "lab")
cmp <- bind_rows(
  both %>% transmute(sample, grouping, level, n_converters,
                     metric = "Point estimate in window",
                     pct = pct_point_in, lo = pct_point_in_lo, hi = pct_point_in_hi),
  both %>% transmute(sample, grouping, level, n_converters,
                     metric = "95% CI overlaps window",
                     pct = pct_interval_overlap, lo = pct_interval_overlap_lo,
                     hi = pct_interval_overlap_hi)
) %>%
  mutate(metric   = factor(metric, levels = c("Point estimate in window",
                                              "95% CI overlaps window")),
         grouping = factor(grouping, levels = c("Overall", "Tracer", "Cohort")),
         level    = factor(level, levels = rev(unique(level))),
         sample   = factor(sample, levels = sample_labs))

SAMPLE_COLS <- setNames(c("#0072B2", "#E69F00"), sample_labs)
nudge       <- setNames(c(0.18, -0.18), sample_labs)

p_cmp <- ggplot(cmp, aes(x = pct, y = level, colour = sample))
for (sl in sample_labs) {
  d_s <- cmp %>% filter(sample == sl)
  pn  <- position_nudge(y = nudge[[sl]])
  p_cmp <- p_cmp +
    geom_errorbarh(data = d_s, aes(xmin = lo, xmax = hi), height = 0.15, position = pn) +
    geom_point(data = d_s, size = 2, position = pn) +
    geom_text(data = d_s, aes(x = hi, label = sprintf(" %.0f%% (n=%d)", pct, n_converters)),
              hjust = 0, size = 2.7, position = pn, show.legend = FALSE)
}
p_cmp <- p_cmp +
  facet_grid(grouping ~ metric, scales = "free_y", space = "free_y") +
  scale_colour_manual(values = SAMPLE_COLS, name = NULL) +
  scale_x_continuous(limits = c(0, 125), breaks = seq(0, 100, 25)) +
  labs(title = "Concordance of model EAOA with observed conversion window",
       subtitle = "All converters vs. reverters excluded; bars = Wilson 95% CI",
       x = "Concordance (%)", y = NULL) +
  theme_bw(base_size = 11) +
  theme(plot.title       = element_text(face = "bold"),
        plot.subtitle    = element_text(colour = "grey40", size = 9),
        strip.background = element_rect(fill = "grey92"),
        strip.text.y     = element_text(face = "bold", angle = 0),
        panel.grid.minor = element_blank(),
        legend.position  = "bottom")

ggsave(file.path(out_root, "concordance_forest_both_samples.png"), p_cmp,
       width = 11, height = 1.5 + 0.6 * n_distinct(cmp$level) + 1, dpi = 200)
cat("wrote concordance_forest_both_samples.png\n")

cat(sprintf("\nDone. Outputs in: %s\n", out_root))
