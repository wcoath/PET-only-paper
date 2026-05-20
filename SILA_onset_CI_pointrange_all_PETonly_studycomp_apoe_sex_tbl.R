###########################################################
# SILA Bootstrap — Subject-level onset age + 95% CI : Sex & APOE e4
#                   (combined figure: rows = scheme, cols = proc)
#
# Companion to
#   SILA_onset_CI_pointrange_all_PETonly_studycomp_tbl.R
# but driven by the APOE/sex-stratified combined files produced by
#   load_bootstrap_datasets_manuscript_studycomp_apoe_sex.R
#
# A SINGLE combined figure set is produced:
#   facet_grid(scheme ~ proc)
#     rows    = stratification scheme  (Sex / APOE e4 status)
#     columns = processing method      (TEMPOS-WC / TEMPOS-COMP /
#                                        Study-specific)
#   colour  = group  (Female, Male, Carrier, Non-carrier) — one
#             combined 4-level palette so the single legend reads
#             cleanly with both schemes present. Within any given row
#             only that scheme's two groups appear.
#
# Per run:
#   1. Per-participant pointrange of full-sample onset age (estaget0)
#      with 95% bootstrap CI bars.
#   2. Distribution panel: violin/box of onset age and CI-width by
#      group (faceted scheme x proc), plus CI-width vs n_obs scatter.
#   3. Per-(scheme, proc, group) summary stats CSV.
#
# Onset age is only interpretable for amyloid-positive participants. A
# participant is treated as A+ if their last observation in the
# full-onsets file with estpos == 1 (equivalently val >= valt0).
#
# Inputs:
#   studycomp_apoe_sex_combined_ci_table.csv
#   studycomp_apoe_sex_combined_full_onsets.csv
#
# Output:
#   SILA_onset_ci_pointrange_studycomp_apoe_sex_combined.pdf/.png
#   SILA_onset_ci_distribution_studycomp_apoe_sex_combined.pdf/.png
#   SILA_onset_ci_summary_studycomp_apoe_sex_combined.csv
#
# Author: Will Coath
# Date:   2026-05-17
###########################################################

library(dplyr)
library(purrr)
library(ggplot2)
library(patchwork)
library(tidyr)

# =========================================================================
# 0.  USER SETTINGS
# =========================================================================

base_dir <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output"

ci_table    <- read.csv(paste0(base_dir, "/studycomp_apoe_sex_combined_ci_table.csv"))
full_onsets <- read.csv(paste0(base_dir, "/studycomp_apoe_sex_combined_full_onsets.csv"))

# ---- Constants ----------------------------------------------------------
MIN_N_PER_GROUP <- 5    # skip a group if fewer than this many A+ participants

# When TRUE, restrict each plot to participants who are amyloid-positive
# under every processing method (proc) they appear in within their
# scheme/group context, giving a stable participant set when comparing
# across processing methods. Set FALSE for per-measure A+ filtering.
APOS_ALL_MEASURES <- TRUE

# Plausible biological range for onset age (years).
ONSET_AGE_MIN <- 10
ONSET_AGE_MAX <- 105

# CI-width distribution plots cap their y-axis at this value (years).
MAX_CI_LENGTH <- 30

message(sprintf(
  "Cross-measure A+ filter: %s%s",
  if (isTRUE(APOS_ALL_MEASURES)) "STRICT" else "OFF",
  if (isTRUE(APOS_ALL_MEASURES))
    " — keeping only participants A+ in every proc compared. Output files use '_aposAll' suffix."
  else
    " — per-measure A+ filtering (each participant judged within their own proc)."
))

# ---- Combined colour palette (Okabe-Ito colourblind-friendly) -----------
GROUP_COLS <- c("Female"      = "#CC79A7",  # reddish-purple
                "Male"        = "#0072B2",  # blue
                "Carrier"     = "#D55E00",  # vermillion
                "Non-carrier" = "#009E73")  # green

GROUP_LEVELS <- c("Female", "Male", "Carrier", "Non-carrier")

SCHEME_LEVELS <- c("sex", "apoe")
SCHEME_LABELS <- c(sex  = "Sex",
                   apoe = "APOE \u03b54 status")

PROC_LABELS <- c(wc    = "TEMPOS-WC",
                 wcwm  = "TEMPOS-COMP",
                 study = "Study-specific")

PROC_LEVELS <- c("wc", "wcwm", "study")

# =========================================================================
# 1.  HELPERS
# =========================================================================

#' Build a per-participant A+ flag + full-sample onset age.
build_apos_flag <- function(full_df, group_vars) {
  if (is.null(full_df) || nrow(full_df) == 0) return(NULL)

  subid_col <- if ("orig_subid" %in% names(full_df)) "orig_subid" else "subid"

  full_df %>%
    group_by(across(all_of(c(group_vars, subid_col)))) %>%
    summarise(
      apos = any(
        estpos == 1 &
          age == max(age[estpos == 1], na.rm = TRUE),
        na.rm = TRUE
      ),
      estaget0_full = dplyr::first(na.omit(estaget0)),
      .groups = "drop"
    ) %>%
    rename(orig_subid = !!subid_col)
}

#' Restrict the per-(group, subid) A+ flag to participants who are A+
#' across every processing method (proc) present in the data being
#' compared, within their non-proc group context.
restrict_apos_to_all_measures <- function(apos_df, group_vars,
                                          measure_var = "proc") {

  if (!measure_var %in% group_vars) return(apos_df)

  within_cols <- setdiff(group_vars, measure_var)
  key_cols    <- c(within_cols, "orig_subid")

  if (length(within_cols) > 0) {
    n_measures_by_within <- apos_df %>%
      group_by(across(all_of(within_cols))) %>%
      summarise(n_measures = n_distinct(.data[[measure_var]]),
                .groups = "drop")
    apos_df <- apos_df %>%
      left_join(n_measures_by_within, by = within_cols)
  } else {
    apos_df <- apos_df %>%
      mutate(n_measures = n_distinct(.data[[measure_var]]))
  }

  apos_df %>%
    group_by(across(all_of(key_cols))) %>%
    mutate(
      n_subj_measures = n_distinct(.data[[measure_var]]),
      apos = all(apos, na.rm = FALSE) & (n_subj_measures == n_measures[1])
    ) %>%
    ungroup() %>%
    select(-n_measures, -n_subj_measures)
}

#' Restrict a CI table to A+ participants and attach estaget0_full.
restrict_to_apos <- function(ci_df, apos_df, group_vars) {
  if (is.null(apos_df) || nrow(apos_df) == 0) {
    warning("No A+ flag table available — returning empty CI table.")
    return(ci_df[0, ])
  }

  if (isTRUE(APOS_ALL_MEASURES)) {
    apos_df <- restrict_apos_to_all_measures(apos_df, group_vars)
  }

  ci_df %>%
    inner_join(apos_df, by = c(group_vars, "orig_subid")) %>%
    filter(apos) %>%
    select(-apos)
}

drop_sparse_groups <- function(df, group_vars, min_n = MIN_N_PER_GROUP) {
  df %>%
    group_by(across(all_of(group_vars))) %>%
    filter(n() >= min_n) %>%
    ungroup()
}

apos_mode_subtitle <- function() {
  if (isTRUE(APOS_ALL_MEASURES))
    " | A+ in every proc compared (strict cohort)"
  else
    ""
}

#' Classify and prepare pointrange data for outlier handling.
prep_pointrange_data <- function(df, group_vars,
                                 y_col      = "estaget0_full",
                                 lower_col  = "lower",
                                 upper_col  = "upper",
                                 y_min      = ONSET_AGE_MIN,
                                 y_max      = ONSET_AGE_MAX) {

  in_range <- df[[y_col]] >= y_min & df[[y_col]] <= y_max
  in_range[is.na(in_range)] <- FALSE

  excluded_df <- df[!in_range, , drop = FALSE]
  kept_df     <- df[ in_range, , drop = FALSE]

  excluded_summary <- excluded_df %>%
    group_by(across(all_of(group_vars))) %>%
    summarise(n_excluded = n(), .groups = "drop")

  if (nrow(kept_df) == 0) {
    return(list(data = kept_df, excluded = excluded_summary))
  }

  yhat <- kept_df[[y_col]]
  lo   <- kept_df[[lower_col]]
  hi   <- kept_df[[upper_col]]

  lower_clipped <- !is.na(lo) & lo < y_min
  upper_clipped <- !is.na(hi) & hi > y_max

  ymin_plot <- pmax(lo, y_min)
  ymax_plot <- pmin(hi, y_max)

  ymin_plot[is.na(ymin_plot)] <- yhat[is.na(ymin_plot)]
  ymax_plot[is.na(ymax_plot)] <- yhat[is.na(ymax_plot)]

  kept_df$ymin_plot     <- ymin_plot
  kept_df$ymax_plot     <- ymax_plot
  kept_df$lower_clipped <- lower_clipped
  kept_df$upper_clipped <- upper_clipped

  list(data = kept_df, excluded = excluded_summary)
}

#' Add pointrange geoms (segment + arrows + central point) + excluded
#' count annotation. Designed to be added to a base ggplot via `+`.
add_pointrange_geoms <- function(prep, x_var, y_var, colour_var,
                                 group_vars, excluded_label_y) {

  d  <- prep$data
  ex <- prep$excluded

  d_neither <- d %>% filter(!lower_clipped & !upper_clipped)
  d_lower   <- d %>% filter( lower_clipped & !upper_clipped)
  d_upper   <- d %>% filter(!lower_clipped &  upper_clipped)
  d_both    <- d %>% filter( lower_clipped &  upper_clipped)

  arrow_style <- arrow(length = unit(0.06, "inches"), type = "closed")
  seg_lw      <- 0.4

  layers <- list()

  if (nrow(d_neither) > 0) {
    layers <- c(layers, list(geom_segment(
      data = d_neither,
      aes(x = .data[[x_var]], xend = .data[[x_var]],
          y = ymin_plot,      yend = ymax_plot,
          colour = .data[[colour_var]]),
      linewidth = seg_lw, alpha = 0.85,
      inherit.aes = FALSE
    )))
  }

  if (nrow(d_lower) > 0) {
    layers <- c(layers, list(geom_segment(
      data = d_lower,
      aes(x = .data[[x_var]], xend = .data[[x_var]],
          y = ymax_plot,      yend = ymin_plot,
          colour = .data[[colour_var]]),
      linewidth = seg_lw, alpha = 0.85,
      arrow = arrow_style, lineend = "butt",
      inherit.aes = FALSE
    )))
  }

  if (nrow(d_upper) > 0) {
    layers <- c(layers, list(geom_segment(
      data = d_upper,
      aes(x = .data[[x_var]], xend = .data[[x_var]],
          y = ymin_plot,      yend = ymax_plot,
          colour = .data[[colour_var]]),
      linewidth = seg_lw, alpha = 0.85,
      arrow = arrow_style, lineend = "butt",
      inherit.aes = FALSE
    )))
  }

  if (nrow(d_both) > 0) {
    layers <- c(layers, list(geom_segment(
      data = d_both,
      aes(x = .data[[x_var]], xend = .data[[x_var]],
          y = .data[[y_var]], yend = ymin_plot,
          colour = .data[[colour_var]]),
      linewidth = seg_lw, alpha = 0.85,
      arrow = arrow_style, lineend = "butt",
      inherit.aes = FALSE
    )))
    layers <- c(layers, list(geom_segment(
      data = d_both,
      aes(x = .data[[x_var]], xend = .data[[x_var]],
          y = .data[[y_var]], yend = ymax_plot,
          colour = .data[[colour_var]]),
      linewidth = seg_lw, alpha = 0.85,
      arrow = arrow_style, lineend = "butt",
      inherit.aes = FALSE
    )))
  }

  layers <- c(layers, list(geom_point(
    data = d,
    aes(x = .data[[x_var]], y = .data[[y_var]],
        colour = .data[[colour_var]]),
    size = 1.0, alpha = 0.9,
    inherit.aes = FALSE
  )))

  if (!is.null(ex) && nrow(ex) > 0 && any(ex$n_excluded > 0)) {
    ex_lab <- ex %>%
      filter(n_excluded > 0) %>%
      mutate(label = paste0(n_excluded, " excluded\n(estimate outside [",
                            ONSET_AGE_MIN, ", ", ONSET_AGE_MAX, "])"))
    layers <- c(layers, list(geom_text(
      data = ex_lab,
      aes(x = -Inf, label = label),
      y = excluded_label_y,
      hjust = -0.05, vjust = 1.1, size = 3,
      colour = "grey30", inherit.aes = FALSE
    )))
  }

  layers
}

# =========================================================================
# 2.  SHARED PLOT THEME
# =========================================================================

theme_sila <- function(legend_pos = "bottom") {
  theme_bw(base_size = 12) +
    theme(
      plot.title       = element_text(face = "bold", size = 12),
      plot.subtitle    = element_text(colour = "grey50", size = 9),
      legend.position  = legend_pos,
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey92"),
      strip.text       = element_text(face = "bold")
    )
}

# =========================================================================
# 3.  COMBINED FACET LAYER  (rows = scheme, cols = proc)
# =========================================================================

combined_facet_layer <- function() {
  facet_grid(scheme ~ proc,
             labeller = labeller(scheme = SCHEME_LABELS,
                                 proc   = PROC_LABELS))
}

# =========================================================================
# 4.  SUMMARY STATISTICS
# =========================================================================

compute_onset_summary <- function(ci_apos, group_vars) {
  ci_apos %>%
    group_by(across(all_of(group_vars))) %>%
    summarise(
      n_subjects           = n(),
      n_estimate_excluded  = sum(estaget0_full < ONSET_AGE_MIN |
                                 estaget0_full > ONSET_AGE_MAX,
                                 na.rm = TRUE),
      n_ci_lower_outside   = sum(lower < ONSET_AGE_MIN, na.rm = TRUE),
      n_ci_upper_outside   = sum(upper > ONSET_AGE_MAX, na.rm = TRUE),
      n_ci_length_over_max = sum(ci_length > MAX_CI_LENGTH, na.rm = TRUE),
      onset_mean        = mean(estaget0_full, na.rm = TRUE),
      onset_median      = median(estaget0_full, na.rm = TRUE),
      onset_sd          = sd(estaget0_full, na.rm = TRUE),
      onset_q025        = quantile(estaget0_full, 0.025, na.rm = TRUE),
      onset_q975        = quantile(estaget0_full, 0.975, na.rm = TRUE),
      onset_min         = min(estaget0_full, na.rm = TRUE),
      onset_max         = max(estaget0_full, na.rm = TRUE),
      boot_mean_avg     = mean(mean, na.rm = TRUE),
      ci_length_mean    = mean(ci_length, na.rm = TRUE),
      ci_length_median  = median(ci_length, na.rm = TRUE),
      ci_length_sd      = sd(ci_length, na.rm = TRUE),
      n_obs_mean        = mean(n_obs, na.rm = TRUE),
      n_obs_median      = median(n_obs, na.rm = TRUE),
      .groups = "drop"
    )
}

# =========================================================================
# 5.  EXPORT HELPERS
# =========================================================================

apos_mode_filename_suffix <- function() {
  if (isTRUE(APOS_ALL_MEASURES)) "_aposAll" else ""
}

export_plot <- function(p, file_tag, base_dir,
                        width = 16, height = 9) {
  out_stem <- file.path(base_dir,
    paste0("SILA_onset_ci_", file_tag, "_studycomp_apoe_sex_combined",
           apos_mode_filename_suffix()))
  print(p)
  pdf(paste0(out_stem, ".pdf"), width = width, height = height)
  print(p); dev.off()
  ggsave(paste0(out_stem, ".png"), p,
         width = width, height = height, dpi = 300)
  message("  Saved: ", basename(out_stem), ".pdf/.png")
}

export_summary_csv <- function(summary_df, base_dir) {
  if (is.null(summary_df) || nrow(summary_df) == 0) return(invisible(NULL))
  out_path <- file.path(base_dir,
    paste0("SILA_onset_ci_summary_studycomp_apoe_sex_combined",
           apos_mode_filename_suffix(), ".csv"))
  write.csv(summary_df, out_path, row.names = FALSE)
  message("  Saved: ", basename(out_path))
}

# =========================================================================
# 6.  COMBINED FIGURE BUILDER
#     group_vars = c("scheme", "proc", "group"): facet_grid(scheme~proc),
#     colour by group.
# =========================================================================

build_combined_figures <- function(ci_table, full_onsets) {

  group_vars <- c("scheme", "proc", "group")

  if (nrow(ci_table) == 0) {
    message("  No CI data — skipping."); return(invisible(NULL))
  }

  apos_df <- build_apos_flag(full_onsets, group_vars)
  ci_apos <- restrict_to_apos(ci_table, apos_df, group_vars)
  ci_apos <- drop_sparse_groups(ci_apos, group_vars)

  if (nrow(ci_apos) == 0) {
    message("  No A+ participants (after group >= ", MIN_N_PER_GROUP,
            ") — skipping.")
    return(invisible(NULL))
  }

  # Stable factor ordering for facets + colour legend.
  ci_apos <- ci_apos %>%
    mutate(scheme = factor(scheme, levels = SCHEME_LEVELS),
           proc   = factor(proc,   levels = PROC_LEVELS),
           group  = factor(group,  levels = GROUP_LEVELS))

  message("  Combined: ",
          length(unique(ci_apos$orig_subid)), " unique A+ participants, ",
          nrow(ci_apos), " group-rows.")

  facet_lyr <- combined_facet_layer()

  # ---- 6a. Per-participant pointrange ------------------------------------
  prep <- prep_pointrange_data(ci_apos, group_vars)

  if (nrow(prep$data) > 0) {
    ci_ranked <- prep$data %>%
      group_by(across(all_of(group_vars))) %>%
      arrange(estaget0_full, .by_group = TRUE) %>%
      mutate(rank = row_number()) %>%
      ungroup()
    prep$data <- ci_ranked

    fig_pr <- ggplot() +
      add_pointrange_geoms(
        prep             = prep,
        x_var            = "rank",
        y_var            = "estaget0_full",
        colour_var       = "group",
        group_vars       = group_vars,
        excluded_label_y = ONSET_AGE_MAX
      ) +
      facet_lyr +
      coord_cartesian(ylim = c(ONSET_AGE_MIN, ONSET_AGE_MAX), clip = "on") +
      scale_colour_manual(values = GROUP_COLS, name = "Group") +
      labs(x        = "A+ participants (ranked by onset age)",
           y        = "Estimated onset age (years)",
           title    = "Subject-level onset age + 95% CI: Sex & APOE \u03b54",
           subtitle = paste0(sprintf(
             "A+ participants only; full-sample point estimate \u00b1 95%% bootstrap CI. CIs clipped at [%g, %g] yr; arrows indicate the clipped end.",
             ONSET_AGE_MIN, ONSET_AGE_MAX), apos_mode_subtitle())) +
      theme_sila("bottom")

    export_plot(fig_pr, "pointrange", base_dir, width = 16, height = 9)
  } else {
    message("  All participants excluded as outliers — skipping pointrange.")
  }

  # ---- 6b. Distribution panel --------------------------------------------
  p_onset <- ggplot(ci_apos,
                    aes(x = group, y = estaget0_full,
                        fill = group, colour = group)) +
    geom_violin(alpha = 0.30, colour = NA, width = 0.8) +
    geom_boxplot(width = 0.2, alpha = 0.6, outlier.size = 0.6) +
    facet_lyr +
    coord_cartesian(ylim = c(ONSET_AGE_MIN, ONSET_AGE_MAX)) +
    scale_fill_manual(  values = GROUP_COLS, name = "Group") +
    scale_colour_manual(values = GROUP_COLS, name = "Group") +
    labs(x = "Group", y = "Estimated onset age (years)",
         title = "Onset age distribution: Sex & APOE \u03b54") +
    theme_sila("bottom")

  p_ci <- ggplot(ci_apos,
                 aes(x = group, y = ci_length,
                     fill = group, colour = group)) +
    geom_violin(alpha = 0.30, colour = NA, width = 0.8) +
    geom_boxplot(width = 0.2, alpha = 0.6, outlier.size = 0.6) +
    geom_hline(yintercept = MAX_CI_LENGTH, linetype = "dashed",
               colour = "grey40", linewidth = 0.4) +
    facet_lyr +
    coord_cartesian(ylim = c(0, MAX_CI_LENGTH * 1.05)) +
    scale_fill_manual(  values = GROUP_COLS, name = "Group") +
    scale_colour_manual(values = GROUP_COLS, name = "Group") +
    labs(x = "Group", y = "95% CI width (years)",
         title = "CI width distribution: Sex & APOE \u03b54",
         subtitle = sprintf("y-axis capped at %g yr (dashed line); CIs wider than this are visually truncated",
                            MAX_CI_LENGTH)) +
    theme_sila("bottom")

  p_sc <- ggplot(ci_apos,
                 aes(x = n_obs, y = ci_length, colour = group)) +
    geom_point(alpha = 0.55, size = 1.2) +
    geom_smooth(aes(group = group), method = "loess", se = FALSE,
                linewidth = 0.7, formula = y ~ x) +
    geom_hline(yintercept = MAX_CI_LENGTH, linetype = "dashed",
               colour = "grey40", linewidth = 0.4) +
    facet_lyr +
    coord_cartesian(ylim = c(0, MAX_CI_LENGTH * 1.05)) +
    scale_x_continuous(breaks = seq(1, max(ci_apos$n_obs), 1)) +
    scale_colour_manual(values = GROUP_COLS, name = "Group") +
    labs(x = "n observations (original data)",
         y = "95% CI width (years)",
         title = "CI width vs. observation count: Sex & APOE \u03b54",
         subtitle = sprintf("y-axis capped at %g yr (dashed line); wider CIs are expected for participants with fewer observations",
                            MAX_CI_LENGTH)) +
    theme_sila("bottom")

  fig_d <- (p_onset / p_ci / p_sc) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")

  export_plot(fig_d, "distribution", base_dir, width = 16, height = 18)

  # ---- 6c. Summary CSV ---------------------------------------------------
  summary_df <- compute_onset_summary(ci_apos, group_vars)
  export_summary_csv(summary_df, base_dir)

  invisible(NULL)
}

# =========================================================================
# 7.  RUN
# =========================================================================

message("\n=== Combined sex + APOE onset figures (scheme x proc) ===")
build_combined_figures(ci_table, full_onsets)

# =========================================================================
# 12. STRATIFIED-vs-POOLED PER-PARTICIPANT AGREEMENT
#
# Purpose: for each amyloid-positive participant, compare the estimated
# onset age (and its 95% bootstrap CI) obtained from a STRATIFIED model
# (e.g. cohort-, tracer-, APOE-, or sex-specific) against the estimate
# from the POOLED model (fit on all data), within the same processing
# method (proc). Onset estimates are proc-dependent, so the stratified
# and pooled rows are matched on (proc, orig_subid).
#
# Produces, per comparison context:
#   * Scatter of pooled vs stratified onset age, with y = x identity
#     line  -> per-participant agreement at a glance.
#   * Bland-Altman plot: (stratified - pooled) vs mean of the two, with
#     global mean-difference and +/- 1.96 SD limits-of-agreement lines.
#   * Paired CI-width scatter: pooled vs stratified 95% CI width, with
#     y = x line -> does stratification inflate per-participant
#     uncertainty?
#   * CI-overlap proportion bar: fraction of participants whose
#     stratified and pooled 95% CIs overlap, per group (and per facet
#     cell when a facet layer is supplied).
#   * Per-participant CSV with both estimates, the signed difference,
#     both CI widths, a CI-overlap flag and the signed CI gap.
#
# This block is self-contained: it reuses build_apos_flag(),
# restrict_to_apos(), drop_sparse_groups(), theme_sila(), the export
# helpers and the colour constants already defined above.
# =========================================================================

#' Build the paired stratified-vs-pooled per-participant table.
#'
#' ci_strat_apos : A+-restricted stratified CI rows. Must contain
#'                 orig_subid, proc, estaget0_full, lower, upper,
#'                 ci_length, and every column in group_vars.
#' pooled_ci     : raw pooled CI table (one row per proc x participant).
#' pooled_full   : raw pooled full_onsets (for the pooled A+ flag).
#' group_vars    : grouping columns of the stratified side. "proc" must
#'                 be one of them (the within-participant match axis).
#'
#' Returns one row per (group_vars, orig_subid) that is A+ and present
#' in BOTH the stratified and pooled models, with *_strat / *_pooled
#' columns plus derived diff / overlap fields. NULL if nothing matches.
build_vs_pooled_table <- function(ci_strat_apos, pooled_ci, pooled_full,
                                  group_vars) {

  if (is.null(ci_strat_apos) || nrow(ci_strat_apos) == 0) return(NULL)
  if (is.null(pooled_ci) || nrow(pooled_ci) == 0) {
    message("    No pooled CI data — skipping vs-pooled comparison.")
    return(NULL)
  }
  if (!"proc" %in% group_vars) {
    message("    'proc' not in group_vars — vs-pooled comparison needs ",
            "a within-participant match axis; skipping.")
    return(NULL)
  }

  # Pooled A+ set, matched on proc only (pooled model is not stratified).
  pooled_apos_flag <- build_apos_flag(pooled_full, "proc")
  pooled_apos <- restrict_to_apos(pooled_ci, pooled_apos_flag, "proc")
  if (is.null(pooled_apos) || nrow(pooled_apos) == 0) {
    message("    No A+ pooled participants — skipping vs-pooled.")
    return(NULL)
  }

  strat <- ci_strat_apos %>%
    dplyr::select(dplyr::all_of(c(group_vars, "orig_subid")),
                  estaget0_strat  = estaget0_full,
                  lower_strat     = lower,
                  upper_strat     = upper,
                  ci_length_strat = ci_length)

  pooled <- pooled_apos %>%
    dplyr::select(proc, orig_subid,
                  estaget0_pooled  = estaget0_full,
                  lower_pooled     = lower,
                  upper_pooled     = upper,
                  ci_length_pooled = ci_length)

  paired <- strat %>%
    dplyr::inner_join(pooled, by = c("proc", "orig_subid")) %>%
    dplyr::mutate(
      onset_diff = estaget0_strat - estaget0_pooled,   # strat - pooled
      onset_mean = (estaget0_strat + estaget0_pooled) / 2,
      ci_overlap = pmin(upper_strat, upper_pooled) >=
                   pmax(lower_strat, lower_pooled),
      # Signed gap between the two CIs: 0 if they overlap, otherwise the
      # size of the gap (positive => the intervals are disjoint).
      ci_gap = pmax(0,
                    pmax(lower_strat, lower_pooled) -
                    pmin(upper_strat, upper_pooled))
    )

  if (nrow(paired) == 0) {
    message("    No participants present in BOTH stratified and pooled ",
            "models — skipping vs-pooled.")
    return(NULL)
  }
  paired
}

#' Safe numeric range: returns c(lo, hi) ignoring NA/Inf, with a sane
#' fallback if nothing usable is present and a small pad if degenerate.
.safe_range <- function(x, fallback = c(0, 1)) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(fallback)
  r <- range(x)
  if (r[1] == r[2]) r <- r + c(-0.5, 0.5)
  r
}

#' Four-panel stratified-vs-pooled figure + overlap summary.
#'
#' colour_var  must be one of group_vars (drives colour + the overlap
#'             bar x-axis).
#' group_vars  full grouping of the stratified side; the overlap bar is
#'             aggregated over these so it is correct under faceting.
#' facet_layer may be NULL.
#' colour_labels optional named vector / function passed to the colour &
#'             fill scales (e.g. a PIB->PiB relabeller); NULL => identity.
build_vs_pooled_figure <- function(paired, colour_var, group_vars,
                                    colour_pal, colour_name, facet_layer,
                                    title_extra, colour_labels = NULL) {

  lab_arg <- if (!is.null(colour_labels)) colour_labels else waiver()

  scale_col <- scale_colour_manual(values = colour_pal,
                                   labels = lab_arg,
                                   name   = colour_name)
  scale_fil <- scale_fill_manual(values = colour_pal,
                                  labels = lab_arg,
                                  name   = colour_name)

  rng   <- .safe_range(c(paired$estaget0_strat, paired$estaget0_pooled),
                        fallback = c(ONSET_AGE_MIN, ONSET_AGE_MAX))
  rng_w <- .safe_range(c(paired$ci_length_strat, paired$ci_length_pooled),
                        fallback = c(0, MAX_CI_LENGTH))

  # ---- (a) pooled vs stratified onset, identity line --------------------
  # coord_fixed keeps a true 45-degree reference while remaining
  # compatible with facets.
  p_scatter <- ggplot(paired,
                       aes(x = estaget0_pooled, y = estaget0_strat,
                           colour = .data[[colour_var]])) +
    geom_abline(slope = 1, intercept = 0,
                linetype = "dashed", colour = "grey40") +
    geom_point(alpha = 0.55, size = 1.2) +
    { if (!is.null(facet_layer)) facet_layer } +
    coord_fixed(ratio = 1, xlim = rng, ylim = rng) +
    scale_col +
    labs(x = "Pooled-model onset age (years)",
         y = "Stratified-model onset age (years)",
         title = paste0("Per-participant onset: stratified vs pooled — ",
                        title_extra),
         subtitle = "Each point one A+ participant; dashed line is y = x (perfect agreement)") +
    theme_sila("bottom")

  # ---- (b) Bland-Altman (global bias + limits of agreement) -------------
  ba_stats <- paired %>%
    dplyr::summarise(bias = mean(onset_diff, na.rm = TRUE),
                     sdv  = sd(onset_diff,  na.rm = TRUE))
  bias   <- ba_stats$bias
  sdv    <- if (is.na(ba_stats$sdv)) 0 else ba_stats$sdv
  loa_lo <- bias - 1.96 * sdv
  loa_hi <- bias + 1.96 * sdv

  p_ba <- ggplot(paired,
                  aes(x = onset_mean, y = onset_diff,
                      colour = .data[[colour_var]])) +
    geom_hline(yintercept = 0, colour = "grey70") +
    geom_hline(yintercept = bias, linetype = "solid", colour = "grey30") +
    geom_hline(yintercept = c(loa_lo, loa_hi),
               linetype = "dashed", colour = "grey30") +
    geom_point(alpha = 0.55, size = 1.2) +
    { if (!is.null(facet_layer)) facet_layer } +
    scale_col +
    labs(x = "Mean of stratified & pooled onset age (years)",
         y = "Stratified \u2212 pooled onset age (years)",
         title = paste0("Bland\u2013Altman: stratified vs pooled — ",
                        title_extra),
         subtitle = sprintf(
           "Global mean difference %.2f yr; 95%% limits of agreement [%.2f, %.2f] yr",
           bias, loa_lo, loa_hi)) +
    theme_sila("bottom")

  # ---- (c) paired CI-width scatter --------------------------------------
  p_ciw <- ggplot(paired,
                   aes(x = ci_length_pooled, y = ci_length_strat,
                       colour = .data[[colour_var]])) +
    geom_abline(slope = 1, intercept = 0,
                linetype = "dashed", colour = "grey40") +
    geom_point(alpha = 0.55, size = 1.2) +
    { if (!is.null(facet_layer)) facet_layer } +
    coord_fixed(ratio = 1, xlim = rng_w, ylim = rng_w) +
    scale_col +
    labs(x = "Pooled-model 95% CI width (years)",
         y = "Stratified-model 95% CI width (years)",
         title = paste0("Per-participant CI width: stratified vs pooled — ",
                        title_extra),
         subtitle = "Points above y = x: stratification widens that participant's CI") +
    theme_sila("bottom")

  # ---- (d) CI-overlap proportion bar ------------------------------------
  # Aggregated over the FULL grouping so the bar is correct inside each
  # facet cell (grouping only by colour_var would recycle one value
  # across all facets).
  overlap_summary <- paired %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) %>%
    dplyr::summarise(
      n            = dplyr::n(),
      n_overlap    = sum(ci_overlap, na.rm = TRUE),
      prop_overlap = n_overlap / n,
      .groups = "drop"
    )

  p_ov <- ggplot(overlap_summary,
                  aes(x = .data[[colour_var]], y = prop_overlap,
                      fill = .data[[colour_var]])) +
    geom_col(alpha = 0.85, width = 0.65) +
    geom_text(aes(label = sprintf("%.0f%%\n(%d/%d)",
                                  100 * prop_overlap, n_overlap, n)),
              vjust = -0.25, size = 2.8, colour = "grey20") +
    { if (!is.null(facet_layer)) facet_layer } +
    scale_fil +
    coord_cartesian(ylim = c(0, 1.15)) +
    scale_y_continuous(labels = function(z) paste0(round(100 * z), "%")) +
    labs(x = colour_name,
         y = "Participants with overlapping 95% CIs",
         title = paste0("Stratified vs pooled 95% CI overlap — ",
                        title_extra),
         subtitle = "Fraction of A+ participants whose stratified and pooled 95% CIs intersect") +
    theme_sila("none")

  fig <- (p_scatter / p_ba / p_ciw / p_ov) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")

  list(figure = fig, overlap_summary = overlap_summary)
}

# =========================================================================
# 8. STRATIFIED-vs-POOLED PER-PARTICIPANT AGREEMENT
#
# The APOE/sex-stratified estimates are compared against the POOLED
# model (fit on all data, NOT stratified by APOE/sex/cohort). The
# pooled reference is the same studycomp pooled-model output used by
# SILA_onset_CI_pointrange_all_PETonly_studycomp_tbl.R, i.e. the
# studycomp_{proc}_fulldata_pooled_*.csv files (procs: wc, wcwm,
# study). Participants are matched on (proc, orig_subid); the
# stratified side additionally carries (scheme, group) so each APOE/sex
# cell is compared against that participant's single pooled estimate
# for the same processing method.
#
# If the pooled files are absent this block warns and is skipped; the
# rest of the script is unaffected.
# =========================================================================

procs_pooled_vp <- PROC_LEVELS   # c("wc", "wcwm", "study")

read_pooled_file_vp <- function(proc, file_type, base_dir) {
  fname <- paste0("studycomp_", proc, "_fulldata_pooled_",
                  file_type, ".csv")
  fpath <- file.path(base_dir, fname)
  if (!file.exists(fpath)) {
    warning(sprintf("Pooled file not found, skipping: %s", fname))
    return(NULL)
  }
  read.csv(fpath) %>% mutate(proc = proc)
}

pooled_ci_table_vp <- map_dfr(procs_pooled_vp, read_pooled_file_vp,
                              file_type = "ci_table",    base_dir = base_dir)
pooled_full_onsets_vp <- map_dfr(procs_pooled_vp, read_pooled_file_vp,
                              file_type = "full_onsets", base_dir = base_dir)

export_vs_pooled_csv <- function(paired, base_dir) {
  if (is.null(paired) || nrow(paired) == 0) return(invisible(NULL))
  out_path <- file.path(base_dir,
    paste0("SILA_onset_ci_vs_pooled_studycomp_apoe_sex_combined",
           apos_mode_filename_suffix(), ".csv"))
  write.csv(paired, out_path, row.names = FALSE)
  message("  Saved: ", basename(out_path))
}

run_vs_pooled_apoe_sex <- function(ci_table, full_onsets,
                                   pooled_ci, pooled_full) {

  group_vars <- c("scheme", "proc", "group")

  if (nrow(ci_table) == 0) {
    message("  vs-pooled: no CI data — skipping."); return(invisible(NULL))
  }
  if (is.null(pooled_ci) || nrow(pooled_ci) == 0) {
    message("  vs-pooled: no pooled CI files loaded — skipping.")
    return(invisible(NULL))
  }

  apos_df <- build_apos_flag(full_onsets, group_vars)
  ci_apos <- restrict_to_apos(ci_table, apos_df, group_vars)
  ci_apos <- drop_sparse_groups(ci_apos, group_vars)
  if (nrow(ci_apos) == 0) {
    message("  vs-pooled: no A+ participants — skipping.")
    return(invisible(NULL))
  }

  ci_apos <- ci_apos %>%
    mutate(scheme = factor(scheme, levels = SCHEME_LEVELS),
           proc   = factor(proc,   levels = PROC_LEVELS),
           group  = factor(group,  levels = GROUP_LEVELS))

  paired <- build_vs_pooled_table(ci_apos, pooled_ci, pooled_full,
                                  group_vars)
  if (is.null(paired)) return(invisible(NULL))

  res <- build_vs_pooled_figure(
    paired       = paired,
    colour_var   = "group",
    group_vars   = group_vars,
    colour_pal   = GROUP_COLS,
    colour_name  = "Group",
    facet_layer  = combined_facet_layer(),
    title_extra  = "Sex & APOE \u03b54"
  )

  export_plot(res$figure, "vs_pooled", base_dir,
              width = 16, height = 22)
  export_vs_pooled_csv(paired, base_dir)

  invisible(NULL)
}

message("\n=== Stratified vs pooled comparison (Sex & APOE) ===")
run_vs_pooled_apoe_sex(ci_table, full_onsets,
                       pooled_ci_table_vp, pooled_full_onsets_vp)
message("\nStratified-vs-pooled comparison done.")
message("\nAll done. Output written to: ", base_dir)
