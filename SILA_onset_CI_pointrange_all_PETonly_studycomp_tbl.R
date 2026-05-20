###########################################################
# SILA Bootstrap — Subject-level onset age estimates + 95% CI
#
# For each stratification scheme produces:
#   1. Per-participant pointrange figures: one point per A+ participant showing
#      the full-sample onset age estimate (estaget0) with 95% bootstrap
#      CI bars, faceted/coloured according to the scheme.
#   2. Distribution-style summary figures: density / boxplot of onset
#      age and CI-width by group, plus a CI-width vs. n_obs scatter.
#   3. Summary stats tables (one row per group) saved as CSVs.
#
# Schemes (mirroring SILA_tdrs_rates_pointrange_all_PETonly_studycomp_tbl.R):
#   1. "cohort"        — facet by proc, colour by cohort
#   2. "tracer"        — facet by proc, colour by tracer
#   3. "cohort_tracer" — facet by proc x cohort, colour by tracer
#   pooled            — wcwm vs wc vs study on a single panel
#   noadni_comparison and cohort_comparison — pooled vs cohort subsets
#
# Onset age is only interpretable for amyloid-positive participants. A
# participant is treated as A+ if their last observation in the
# full-onsets file with estpos == 1 (equivalently val >= valt0). This
# A+ flag is then joined onto the CI table so we restrict the plots
# to A+ participants only.
#
# Inputs:
#   ci_table     — studycomp_combined_ci_table.csv
#                  cols: proc, cohort, tracer, scheme, source_file,
#                        orig_subid, n_obs, mean, median, lower, upper,
#                        ci_length
#   full_onsets  — studycomp_combined_full_onsets.csv
#                  cols include: proc, cohort, tracer, scheme,
#                        subid, val, age, valt0, estaget0, estdtt0,
#                        estresid, estpos, ...
#   {proc}_fulldata_pooled_ci_table.csv     (one per proc)
#   {proc}_fulldata_pooled_full_onsets.csv  (one per proc)
#
# Output (per scheme x figure type):
#   SILA_onset_ci_pointrange_studycomp_<scheme>.pdf/.png
#   SILA_onset_ci_distribution_studycomp_<scheme>.pdf/.png
#   SILA_onset_ci_summary_studycomp_<scheme>.csv
#
# Author: Will Coath
# Date:   2026-05-06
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

ci_table    <- read.csv(paste0(base_dir, "/studycomp_combined_ci_table.csv"))
full_onsets <- read.csv(paste0(base_dir, "/studycomp_combined_full_onsets.csv"))

# ---- Pooled files — one per proc ----------------------------------------
procs_pooled <- c("wcwm", "wc", "study")

read_pooled_file <- function(proc, file_type, base_dir) {
  fname <- paste0("studycomp_", proc, "_fulldata_pooled_", file_type, ".csv")
  fpath <- file.path(base_dir, fname)
  if (!file.exists(fpath)) {
    warning(sprintf("Pooled file not found, skipping: %s", fname))
    return(NULL)
  }
  read.csv(fpath) %>% mutate(proc = proc)
}

pooled_ci_table    <- map_dfr(procs_pooled, read_pooled_file,
                              file_type = "ci_table",    base_dir = base_dir)
pooled_full_onsets <- map_dfr(procs_pooled, read_pooled_file,
                              file_type = "full_onsets", base_dir = base_dir)

if (nrow(pooled_ci_table) == 0)
  warning("No pooled ci_table files loaded — pooled plots will be skipped.")
if (nrow(pooled_full_onsets) == 0)
  warning("No pooled full_onsets files loaded — A+ flag for pooled cannot be derived.")

# ---- Constants ----------------------------------------------------------
MIN_N_PER_GROUP <- 5    # skip a group if fewer than this many A+ participants

# When TRUE, restrict each plot to participants who are amyloid-positive
# under every processing method (proc) they appear in within their
# group context. This gives a stable participant set when comparing across
# measures (e.g., comparing onset estimates from the same participants
# under WC vs WCWM, vs comparing potentially different participant sets
# that each measure independently flagged as A+). Set FALSE to keep
# the per-measure A+ filter (a participant is included for a given proc
# whenever they are A+ under that specific proc).
APOS_ALL_MEASURES <- TRUE

# Plausible biological range for onset age (years). Subjects whose
# point estimate falls outside this range are excluded from the
# pointrange plots and the count noted on-plot. CI bounds that fall
# outside are clipped and drawn with an arrow indicating they extend
# further.
ONSET_AGE_MIN <- 10
ONSET_AGE_MAX <- 105

# CI-width distribution plots cap their y-axis at this value (years)
# so a few wide CIs don't compress the rest of the distribution. The
# pointrange plots are NOT affected by this — wide CIs there are drawn
# at full length as long as both bounds fall within the biological
# range above.
MAX_CI_LENGTH <- 30

message(sprintf(
  "Cross-measure A+ filter: %s%s",
  if (isTRUE(APOS_ALL_MEASURES)) "STRICT" else "OFF",
  if (isTRUE(APOS_ALL_MEASURES))
    " — keeping only participants A+ in every proc compared. Output files use '_aposAll' suffix."
  else
    " — per-measure A+ filtering (each participant judged within their own proc)."
))

# ---- Colour palettes ----------------------------------------------------
COHORT_COLS <- c(ADNI   = "#0072B2",
                 OASIS  = "#D55E00",
                 WISC   = "#009E73",
                 NOADNI = "#E69F00")

TRACER_COLS <- c(FBP = "#CC79A7",
                 PIB = "#E69F00",
                 FBB = "#009E73")

PROC_LABELS <- c(wcwm  = "TEMPOS-COMP",
                 wc    = "TEMPOS-WC",
                 study = "Study-specific")

PROC_COLS <- c(wcwm = "#CC79A7",
               wc   = "#009E73",
               study = "#E69F00")

POOLED_LABEL <- "pooled"
POOLED_COL   <- "#4D4D4D"

# =========================================================================
# 1.  HELPERS
# =========================================================================

#' Build a per-participant summary from full_onsets:
#'   apos      — TRUE if last observation has estpos == 1
#'   estaget0  — full-sample onset age (constant within a participant for the
#'               'last' alignment event used here, but we take first non-NA
#'               defensively).
#'
#' Returns one row per (group, orig_subid).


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
#'
#' This is the strict cross-measure filter: a participant is only retained
#' if they have data AND are A+ in every proc level visible in the
#' figure. Subjects who appear in some procs but not others are dropped
#' (they would otherwise show up only in some panels, defeating the
#' purpose of a stable comparison cohort).
#'
#' If 'proc' is not one of the group_vars (e.g., the comparison-figure
#' proc-filtered case), this function is a no-op — there's nothing to
#' cross-cut on. The within-axis is everything in group_vars except
#' 'proc'; for the pooled case (group_vars = "proc") the within-axis
#' is empty and the filter requires presence + A+ in every proc across
#' the whole dataset.
restrict_apos_to_all_measures <- function(apos_df, group_vars,
                                          measure_var = "proc") {

  if (is.null(apos_df) || nrow(apos_df) == 0) return(apos_df)
  if (!measure_var %in% group_vars) return(apos_df)

  within_cols <- setdiff(group_vars, measure_var)
  key_cols    <- c(within_cols, "orig_subid")

  # For each within-context, count the number of unique proc levels in
  # the data. A participant is "A+ across all measures" iff they appear in
  # every one of those proc levels AND apos is TRUE for each.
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

#' Restrict a CI table to A+ participants by joining on the A+ flag, and
#' attach the full-sample onset age (estaget0_full) as the point estimate.
#' The bootstrap mean and median from the CI table are preserved for
#' reference but the plots and summaries below default to estaget0_full.
#'
#' If APOS_ALL_MEASURES is TRUE, the A+ flag is first tightened so that
#' a participant is only retained if they are A+ across every processing
#' method they appear in within their group context. See
#' restrict_apos_to_all_measures().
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

#' Drop groups with fewer than MIN_N_PER_GROUP A+ participants.
drop_sparse_groups <- function(df, group_vars, min_n = MIN_N_PER_GROUP) {
  df %>%
    group_by(across(all_of(group_vars))) %>%
    filter(n() >= min_n) %>%
    ungroup()
}

#' Subtitle fragment indicating the cross-measure A+ restriction is
#' active. Returns "" when APOS_ALL_MEASURES is FALSE so default
#' subtitles are unaffected.
apos_mode_subtitle <- function() {
  if (isTRUE(APOS_ALL_MEASURES))
    " | A+ in every proc compared (strict cohort)"
  else
    ""
}

#' Classify and prepare pointrange data for outlier handling.
#'
#' Splits participants into:
#'   keep     — full row included (point estimate inside the plausible
#'              biological range); rendered as a normal pointrange.
#'   excluded — point estimate outside [ONSET_AGE_MIN, ONSET_AGE_MAX];
#'              dropped from the plot, count returned for annotation.
#'
#' For kept participants, two further flags drive arrow rendering:
#'   lower_clipped — CI lower bound was below ONSET_AGE_MIN; plotted
#'                   bound is replaced with ONSET_AGE_MIN and an arrow
#'                   is drawn pointing down/off-plot.
#'   upper_clipped — CI upper bound was above ONSET_AGE_MAX; plotted
#'                   bound is replaced with ONSET_AGE_MAX and an arrow
#'                   is drawn pointing up/off-plot.
#'
#' Note: CI width is NOT abbreviated here. Wide CIs that stay within
#' [ONSET_AGE_MIN, ONSET_AGE_MAX] are drawn at full length. Width-based
#' abbreviation only applies to the distribution-style CI-width plots.
#'
#' Returns a list with:
#'   data       — kept rows, with columns ymin_plot, ymax_plot,
#'                lower_clipped, upper_clipped added.
#'   excluded   — per-group count of excluded participants.
prep_pointrange_data <- function(df, group_vars,
                                 y_col      = "estaget0_full",
                                 lower_col  = "lower",
                                 upper_col  = "upper",
                                 y_min      = ONSET_AGE_MIN,
                                 y_max      = ONSET_AGE_MAX) {

  # 1. Exclude participants whose point estimate is biologically implausible.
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

  # 2. Clip CI bounds to biological range. Arrows are added in the
  #    rendering step for ends that have been clipped.
  yhat <- kept_df[[y_col]]
  lo   <- kept_df[[lower_col]]
  hi   <- kept_df[[upper_col]]

  lower_clipped <- !is.na(lo) & lo < y_min
  upper_clipped <- !is.na(hi) & hi > y_max

  ymin_plot <- pmax(lo, y_min)
  ymax_plot <- pmin(hi, y_max)

  # Guard against NA bounds — fall back to the point estimate so the
  # row still renders as a bare point.
  ymin_plot[is.na(ymin_plot)] <- yhat[is.na(ymin_plot)]
  ymax_plot[is.na(ymax_plot)] <- yhat[is.na(ymax_plot)]

  kept_df$ymin_plot     <- ymin_plot
  kept_df$ymax_plot     <- ymax_plot
  kept_df$lower_clipped <- lower_clipped
  kept_df$upper_clipped <- upper_clipped

  list(data = kept_df, excluded = excluded_summary)
}

#' Add the pointrange geoms (segment + arrows + central point) plus an
#' annotation layer reporting excluded-participant counts. Designed to be
#' added onto a base ggplot via `+`.
#'
#' Arrow ends use absolute positioning at the clipped y, so they appear
#' to "fly off" the plot panel in the appropriate direction.
add_pointrange_geoms <- function(prep, x_var, y_var, colour_var,
                                  group_vars, excluded_label_y) {

  d <- prep$data
  ex <- prep$excluded

  # Split the data by which ends are clipped so we can give each set
  # the right arrow geometry. geom_segment with arrow=arrow() draws
  # arrows only at the ends specified by `ends`.
  d_neither <- d %>% filter(!lower_clipped & !upper_clipped)
  d_lower   <- d %>% filter( lower_clipped & !upper_clipped)
  d_upper   <- d %>% filter(!lower_clipped &  upper_clipped)
  d_both    <- d %>% filter( lower_clipped &  upper_clipped)

  arrow_style <- arrow(length = unit(0.06, "inches"), type = "closed")
  seg_lw      <- 0.4

  layers <- list()

  # Plain segments (no arrow either end)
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

  # Lower clipped only — arrow points down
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

  # Upper clipped only — arrow points up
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

  # Both ends clipped — two segments meeting at the point estimate,
  # each with its own arrow at the destination end.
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

  # Central point estimate
  layers <- c(layers, list(geom_point(
    data = d,
    aes(x = .data[[x_var]], y = .data[[y_var]],
        colour = .data[[colour_var]]),
    size = 1.0, alpha = 0.9,
    inherit.aes = FALSE
  )))

  # Excluded-count annotation per facet (top-left of panel).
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
# 3.  SCHEME DEFINITIONS  (mirror of tdrs script)
# =========================================================================

scheme_defs <- list(

  cohort = list(
    scheme_name    = "cohort",
    group_vars     = c("proc", "cohort"),
    colour_var     = "cohort",
    colour_pal     = COHORT_COLS,
    colour_name    = "Cohort",
    facet_formula  = "~ proc",
    facet_labeller = PROC_LABELS,
    fig_suffix     = "cohort",
    title_extra    = "by Cohort"
  ),

  tracer = list(
    scheme_name    = "tracer",
    group_vars     = c("proc", "tracer"),
    colour_var     = "tracer",
    colour_pal     = TRACER_COLS,
    colour_name    = "Tracer",
    facet_formula  = "~ proc",
    facet_labeller = PROC_LABELS,
    fig_suffix     = "tracer",
    title_extra    = "by Tracer"
  ),

  cohort_tracer = list(
    scheme_name    = "cohort_tracer",
    group_vars     = c("proc", "cohort", "tracer"),
    colour_var     = "tracer",
    colour_pal     = TRACER_COLS,
    colour_name    = "Tracer",
    facet_formula  = "proc ~ cohort",
    facet_labeller = NULL,
    fig_suffix     = "cohort_tracer",
    title_extra    = "by Cohort \u00d7 Tracer"
  )
)

# =========================================================================
# 4.  FACET LAYER HELPER
# =========================================================================

make_facet_layer <- function(sd) {
  if (sd$facet_formula == "proc ~ cohort") {
    facet_grid(proc ~ cohort,
               labeller = labeller(proc = PROC_LABELS, cohort = label_value))
  } else {
    facet_wrap(as.formula(sd$facet_formula),
               labeller = if (!is.null(sd$facet_labeller))
                 labeller(proc = sd$facet_labeller)
               else
                 label_value)
  }
}

# =========================================================================
# 5.  SUMMARY STATISTICS
# =========================================================================

#' Compute per-group summary stats over A+ participants.
#' The per-participant point estimate is the full-sample onset age
#' (estaget0_full); the bootstrap mean from the CI table is reported
#' separately so the two can be compared.
#'
#' Outlier diagnostics are also reported:
#'   n_estimate_excluded   — participants with estaget0_full outside
#'                           [ONSET_AGE_MIN, ONSET_AGE_MAX]; excluded
#'                           from pointrange plots.
#'   n_ci_lower_outside    — participants whose CI lower bound was below
#'                           ONSET_AGE_MIN; CI clipped (with arrow) on
#'                           pointrange plots.
#'   n_ci_upper_outside    — participants whose CI upper bound was above
#'                           ONSET_AGE_MAX; CI clipped (with arrow) on
#'                           pointrange plots.
#'   n_ci_length_over_max  — participants with ci_length > MAX_CI_LENGTH;
#'                           visually truncated by the y-axis cap on
#'                           the CI-width distribution plots (does NOT
#'                           affect pointrange plots).
compute_onset_summary <- function(ci_apos, group_vars) {
  ci_apos %>%
    group_by(across(all_of(group_vars))) %>%
    summarise(
      n_subjects        = n(),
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
      boot_mean_avg     = mean(mean, na.rm = TRUE),    # bootstrap mean (for reference)
      ci_length_mean    = mean(ci_length, na.rm = TRUE),
      ci_length_median  = median(ci_length, na.rm = TRUE),
      ci_length_sd      = sd(ci_length, na.rm = TRUE),
      n_obs_mean        = mean(n_obs, na.rm = TRUE),
      n_obs_median      = median(n_obs, na.rm = TRUE),
      .groups = "drop"
    )
}

# =========================================================================
# 6.  PLOT BUILDERS
# =========================================================================

#' Per-participant pointrange of onset estimate + 95% CI.
#'
#' Subjects are sorted by their full-sample mean onset age within each
#' facet; the x-axis is a sequential rank rather than the participant ID
#' itself so the plot stays readable when there are many participants.
build_pointrange_panel <- function(ci_apos, sd) {

  # Classify outliers and clip CI bounds before ranking. Excluded
  # participants don't take up rank slots on the x-axis.
  prep <- prep_pointrange_data(ci_apos, sd$group_vars)

  if (nrow(prep$data) == 0) {
    message("    All participants excluded as outliers — skipping pointrange.")
    return(NULL)
  }

  # Within each facet, rank kept participants by full-sample onset age.
  ci_ranked <- prep$data %>%
    group_by(across(all_of(sd$group_vars))) %>%
    arrange(estaget0_full, .by_group = TRUE) %>%
    mutate(rank = row_number()) %>%
    ungroup()

  prep$data <- ci_ranked

  facet_lyr <- make_facet_layer(sd)

  p <- ggplot() +
    add_pointrange_geoms(
      prep             = prep,
      x_var            = "rank",
      y_var            = "estaget0_full",
      colour_var       = sd$colour_var,
      group_vars       = sd$group_vars,
      excluded_label_y = ONSET_AGE_MAX
    ) +
    facet_lyr +
    coord_cartesian(ylim = c(ONSET_AGE_MIN, ONSET_AGE_MAX), clip = "on") +
    scale_colour_manual(values = sd$colour_pal, name = sd$colour_name) +
    labs(x        = "A+ participants (ranked by onset age)",
         y        = "Estimated onset age (years)",
         title    = paste0("Subject-level onset age + 95% CI: ", sd$title_extra),
         subtitle = paste0(sprintf(
           "A+ participants only; full-sample point estimate \u00b1 95%% bootstrap CI. CIs clipped at [%g, %g] yr; arrows indicate the clipped end.",
           ONSET_AGE_MIN, ONSET_AGE_MAX), apos_mode_subtitle())) +
    theme_sila("bottom")

  p
}

#' Distribution panel: violin/boxplot of onset age and CI-width by group,
#' plus a CI-width vs. n_obs scatter.
build_distribution_panel <- function(ci_apos, sd) {

  facet_lyr <- make_facet_layer(sd)

  # Build a single x-axis grouping factor for the violin/boxplot; for
  # cohort_tracer this is tracer (within proc x cohort facet).
  x_var <- sd$colour_var

  p_onset <- ggplot(ci_apos,
                    aes(x      = .data[[x_var]],
                        y      = estaget0_full,
                        fill   = .data[[sd$colour_var]],
                        colour = .data[[sd$colour_var]])) +
    geom_violin(alpha = 0.30, colour = NA, width = 0.8) +
    geom_boxplot(width = 0.2, alpha = 0.6, outlier.size = 0.6) +
    facet_lyr +
    coord_cartesian(ylim = c(ONSET_AGE_MIN, ONSET_AGE_MAX)) +
    scale_fill_manual(  values = sd$colour_pal, name = sd$colour_name) +
    scale_colour_manual(values = sd$colour_pal, name = sd$colour_name) +
    labs(x = sd$colour_name,
         y = "Estimated onset age (years)",
         title = paste0("Onset age distribution: ", sd$title_extra)) +
    theme_sila("bottom")

  p_ci <- ggplot(ci_apos,
                 aes(x      = .data[[x_var]],
                     y      = ci_length,
                     fill   = .data[[sd$colour_var]],
                     colour = .data[[sd$colour_var]])) +
    geom_violin(alpha = 0.30, colour = NA, width = 0.8) +
    geom_boxplot(width = 0.2, alpha = 0.6, outlier.size = 0.6) +
    geom_hline(yintercept = MAX_CI_LENGTH, linetype = "dashed",
               colour = "grey40", linewidth = 0.4) +
    facet_lyr +
    coord_cartesian(ylim = c(0, MAX_CI_LENGTH * 1.05)) +
    scale_fill_manual(  values = sd$colour_pal, name = sd$colour_name) +
    scale_colour_manual(values = sd$colour_pal, name = sd$colour_name) +
    labs(x = sd$colour_name,
         y = "95% CI width (years)",
         title = paste0("CI width distribution: ", sd$title_extra),
         subtitle = sprintf("y-axis capped at %g yr (dashed line); CIs wider than this are visually truncated",
                            MAX_CI_LENGTH)) +
    theme_sila("bottom")

  p_scatter <- ggplot(ci_apos,
                      aes(x      = n_obs,
                          y      = ci_length,
                          colour = .data[[sd$colour_var]])) +
    geom_point(alpha = 0.55, size = 1.2) +
    geom_smooth(aes(group = .data[[sd$colour_var]]),
                method = "loess", se = FALSE, linewidth = 0.7,
                formula = y ~ x) +
    geom_hline(yintercept = MAX_CI_LENGTH, linetype = "dashed",
               colour = "grey40", linewidth = 0.4) +
    facet_lyr +
    coord_cartesian(ylim = c(0, MAX_CI_LENGTH * 1.05)) +
    scale_x_continuous(breaks = seq(1,max(ci_apos$n_obs),1)) +
    scale_colour_manual(values = sd$colour_pal, name = sd$colour_name) +
    labs(x = "n observations (original data)",
         y = "95% CI width (years)",
         title = paste0("CI width vs. observation count: ", sd$title_extra),
         subtitle = sprintf("y-axis capped at %g yr (dashed line); wider CIs are expected for participants with fewer observations",
                            MAX_CI_LENGTH)) +
    theme_sila("bottom")

  (p_onset / p_ci / p_scatter) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
}

# =========================================================================
# 7.  EXPORT HELPERS
# =========================================================================

#' Filename suffix appended when APOS_ALL_MEASURES is TRUE so strict
#' plots/CSVs don't overwrite the default per-measure ones.
apos_mode_filename_suffix <- function() {
  if (isTRUE(APOS_ALL_MEASURES)) "_aposAll" else ""
}

#' Write a plot to PDF and PNG with a consistent stem.
export_plot <- function(p, fig_suffix, file_tag, base_dir,
                        width = 14, height = 7) {
  out_stem <- file.path(base_dir,
    paste0("SILA_onset_ci_", file_tag, "_studycomp_", fig_suffix,
           apos_mode_filename_suffix()))
  print(p)
  pdf(paste0(out_stem, ".pdf"), width = width, height = height)
  print(p); dev.off()
  ggsave(paste0(out_stem, ".png"), p,
         width = width, height = height, dpi = 300)
  message("  Saved: ", basename(out_stem), ".pdf/.png")
}

export_summary_csv <- function(summary_df, fig_suffix, base_dir) {
  if (is.null(summary_df) || nrow(summary_df) == 0) return(invisible(NULL))
  out_path <- file.path(base_dir,
    paste0("SILA_onset_ci_summary_studycomp_", fig_suffix,
           apos_mode_filename_suffix(), ".csv"))
  write.csv(summary_df, out_path, row.names = FALSE)
  message("  Saved: ", basename(out_path))
}

# =========================================================================
# 8.  SCHEME FIGURE BUILDER
# =========================================================================

build_scheme_figures <- function(sd, ci_table, full_onsets) {

  # 8a. Filter to scheme and merge A+ flag.
  ci_df <- ci_table %>% filter(scheme == sd$scheme_name)
  if (nrow(ci_df) == 0) {
    message("  No CI data for scheme '", sd$fig_suffix, "' — skipping.")
    return(invisible(NULL))
  }

  full_df <- full_onsets %>% filter(scheme == sd$scheme_name)
  apos_df <- build_apos_flag(full_df, sd$group_vars)

  ci_apos <- restrict_to_apos(ci_df, apos_df, sd$group_vars)
  ci_apos <- drop_sparse_groups(ci_apos, sd$group_vars)

  if (nrow(ci_apos) == 0) {
    message("  No A+ participants (after group >= ", MIN_N_PER_GROUP,
            ") for scheme '", sd$fig_suffix, "' — skipping.")
    return(invisible(NULL))
  }

  message("  Scheme '", sd$fig_suffix, "': ",
          length(unique(ci_apos$orig_subid)), " unique A+ participants, ",
          nrow(ci_apos), " group-rows.")

  # 8b. Per-participant pointrange.
  fig_pr <- build_pointrange_panel(ci_apos, sd)
  if (!is.null(fig_pr)) {
    pr_w <- if (sd$fig_suffix == "cohort_tracer") 18 else 14
    pr_h <- if (sd$fig_suffix == "cohort_tracer") 10 else  7
    export_plot(fig_pr, sd$fig_suffix, "pointrange", base_dir,
                width = pr_w, height = pr_h)
  }

  # 8c. Distribution panel.
  fig_d <- build_distribution_panel(ci_apos, sd)
  d_w <- if (sd$fig_suffix == "cohort_tracer") 18 else 12
  d_h <- if (sd$fig_suffix == "cohort_tracer") 14 else 12
  export_plot(fig_d, sd$fig_suffix, "distribution", base_dir,
              width = d_w, height = d_h)

  # 8d. Summary stats CSV.
  summary_df <- compute_onset_summary(ci_apos, sd$group_vars)
  export_summary_csv(summary_df, sd$fig_suffix, base_dir)

  invisible(NULL)
}

# =========================================================================
# 9.  LOOP OVER ALL SCHEMES
# =========================================================================

for (scheme_name in names(scheme_defs)) {
  message("\n=== Scheme: ", scheme_name, " ===")
  build_scheme_figures(scheme_defs[[scheme_name]], ci_table, full_onsets)
}
message("\nAll scheme figures done.")

# =========================================================================
# 10. POOLED FIGURES  (wcwm vs wc vs study on a single panel)
# =========================================================================

build_pooled_figures <- function(pooled_ci, pooled_full,
                                 proc_cols, proc_labels, base_dir) {

  if (is.null(pooled_ci) || nrow(pooled_ci) == 0) {
    message("  No pooled CI data — skipping pooled figures.")
    return(invisible(NULL))
  }

  apos_df <- build_apos_flag(pooled_full, "proc")
  ci_apos <- restrict_to_apos(pooled_ci, apos_df, "proc")
  ci_apos <- drop_sparse_groups(ci_apos, "proc")

  if (nrow(ci_apos) == 0) {
    message("  No A+ participants for pooled — skipping.")
    return(invisible(NULL))
  }

  # Lock proc to a known factor order.
  ci_apos$proc <- factor(ci_apos$proc, levels = names(proc_cols))

  # Pointrange (faceted by proc, coloured by proc).
  prep <- prep_pointrange_data(ci_apos, "proc")

  if (nrow(prep$data) > 0) {
    ci_ranked <- prep$data %>%
      group_by(proc) %>%
      arrange(estaget0_full, .by_group = TRUE) %>%
      mutate(rank = row_number()) %>%
      ungroup()
    prep$data <- ci_ranked

    fig_pr <- ggplot() +
      add_pointrange_geoms(
        prep             = prep,
        x_var            = "rank",
        y_var            = "estaget0_full",
        colour_var       = "proc",
        group_vars       = "proc",
        excluded_label_y = ONSET_AGE_MAX
      ) +
      facet_wrap(~ proc, labeller = labeller(proc = proc_labels)) +
      coord_cartesian(ylim = c(ONSET_AGE_MIN, ONSET_AGE_MAX), clip = "on") +
      scale_colour_manual(values = proc_cols, labels = proc_labels,
                          name = "Processing") +
      labs(x        = "A+ participants (ranked by onset age)",
           y        = "Estimated onset age (years)",
           title    = "Subject-level onset age + 95% CI: All Data Pooled",
           subtitle = paste0(sprintf(
             "A+ participants only; full-sample point estimate \u00b1 95%% bootstrap CI. CIs clipped at [%g, %g] yr; arrows indicate the clipped end.",
             ONSET_AGE_MIN, ONSET_AGE_MAX), apos_mode_subtitle())) +
      theme_sila("bottom")

    export_plot(fig_pr, "pooled", "pointrange", base_dir,
                width = 14, height = 7)
  } else {
    message("  All pooled participants excluded as outliers — skipping pointrange.")
  }

  # Distribution (violin/box per proc, plus CI vs n_obs scatter).
  p_onset <- ggplot(ci_apos,
                    aes(x = proc, y = estaget0_full, fill = proc, colour = proc)) +
    geom_violin(alpha = 0.30, colour = NA, width = 0.8) +
    geom_boxplot(width = 0.2, alpha = 0.6, outlier.size = 0.6) +
    coord_cartesian(ylim = c(ONSET_AGE_MIN, ONSET_AGE_MAX)) +
    scale_fill_manual(  values = proc_cols, labels = proc_labels,
                        name = "Processing") +
    scale_colour_manual(values = proc_cols, labels = proc_labels,
                        name = "Processing") +
    scale_x_discrete(labels = proc_labels) +
    labs(x = "Processing", y = "Estimated onset age (years)",
         title = "Onset age distribution: All Data Pooled") +
    theme_sila("bottom")

  p_ci <- ggplot(ci_apos,
                 aes(x = proc, y = ci_length, fill = proc, colour = proc)) +
    geom_violin(alpha = 0.30, colour = NA, width = 0.8) +
    geom_boxplot(width = 0.2, alpha = 0.6, outlier.size = 0.6) +
    geom_hline(yintercept = MAX_CI_LENGTH, linetype = "dashed",
               colour = "grey40", linewidth = 0.4) +
    coord_cartesian(ylim = c(0, MAX_CI_LENGTH * 1.05)) +
    scale_fill_manual(  values = proc_cols, labels = proc_labels,
                        name = "Processing") +
    scale_colour_manual(values = proc_cols, labels = proc_labels,
                        name = "Processing") +
    scale_x_discrete(labels = proc_labels) +
    labs(x = "Processing", y = "95% CI width (years)",
         title = "CI width distribution: All Data Pooled",
         subtitle = sprintf("y-axis capped at %g yr (dashed line); CIs wider than this are visually truncated",
                            MAX_CI_LENGTH)) +
    theme_sila("bottom")

  p_sc <- ggplot(ci_apos,
                 aes(x = n_obs, y = ci_length, colour = proc)) +
    geom_point(alpha = 0.55, size = 1.2) +
    geom_smooth(aes(group = proc), method = "loess", se = FALSE,
                linewidth = 0.7, formula = y ~ x) +
    geom_hline(yintercept = MAX_CI_LENGTH, linetype = "dashed",
               colour = "grey40", linewidth = 0.4) +
    coord_cartesian(ylim = c(0, MAX_CI_LENGTH * 1.05)) +
    scale_x_continuous(breaks = seq(1,max(ci_apos$n_obs),1)) +
    scale_colour_manual(values = proc_cols, labels = proc_labels,
                        name = "Processing") +
    labs(x = "n observations (original data)",
         y = "95% CI width (years)",
         title = "CI width vs. observation count: All Data Pooled",
         subtitle = sprintf("y-axis capped at %g yr (dashed line); wider CIs are expected for participants with fewer observations",
                            MAX_CI_LENGTH)) +
    theme_sila("bottom")

  fig_d <- (p_onset / p_ci / p_sc) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")

  export_plot(fig_d, "pooled", "distribution", base_dir,
              width = 12, height = 12)

  # Summary CSV.
  summary_df <- compute_onset_summary(ci_apos, "proc")
  export_summary_csv(summary_df, "pooled", base_dir)

  invisible(NULL)
}

message("\n=== Pooled ===")
build_pooled_figures(pooled_ci_table, pooled_full_onsets,
                     PROC_COLS, PROC_LABELS, base_dir)

# =========================================================================
# 11. CUSTOM COMPARISON FIGURES (pooled vs cohort subsets)
#
# For each spec: build a combined CI table that joins the cohort-stratified
# ci_table to the pooled ci_table, with a 'group_label' column that takes
# values from the cohort_subset OR "pooled". Run for proc_filter in
# {wcwm, wc, study, NULL}, mirroring SILA_tdrs script.
# =========================================================================

build_comparison_figure <- function(cohort_subset,
                                    colour_pal, colour_labels,
                                    fig_name, title_frag_extra,
                                    proc_filter,
                                    ci_table, full_onsets,
                                    pooled_ci, pooled_full,
                                    base_dir) {

  # ---- Cohort-stratified rows for the requested cohorts ------------------
  ci_cohort <- ci_table %>%
    filter(scheme == "cohort",
           cohort %in% cohort_subset,
           if (!is.null(proc_filter)) proc == proc_filter else TRUE) %>%
    mutate(group_label = cohort)

  full_cohort <- full_onsets %>%
    filter(scheme == "cohort",
           cohort %in% cohort_subset,
           if (!is.null(proc_filter)) proc == proc_filter else TRUE) %>%
    mutate(group_label = cohort)

  # ---- Pooled rows -------------------------------------------------------
  ci_pool <- pooled_ci %>%
    filter(if (!is.null(proc_filter)) proc == proc_filter else TRUE) %>%
    mutate(group_label = POOLED_LABEL,
           cohort = NA_character_,
           tracer = NA_character_,
           scheme = NA_character_)

  full_pool <- pooled_full %>%
    filter(if (!is.null(proc_filter)) proc == proc_filter else TRUE) %>%
    mutate(group_label = POOLED_LABEL,
           cohort = NA_character_,
           tracer = NA_character_,
           scheme = NA_character_)

  ci_combined   <- bind_rows(ci_cohort, ci_pool)
  full_combined <- bind_rows(full_cohort, full_pool)

  if (nrow(ci_combined) == 0) {
    message("  No data for '", fig_name, "' — skipping.")
    return(invisible(NULL))
  }

  # Group on proc + group_label when not filtering by proc; else group_label only.
  group_vars <- if (is.null(proc_filter)) c("proc", "group_label") else "group_label"

  apos_df <- build_apos_flag(full_combined, group_vars)
  ci_apos <- restrict_to_apos(ci_combined, apos_df, group_vars)
  ci_apos <- drop_sparse_groups(ci_apos, group_vars)

  if (nrow(ci_apos) == 0) {
    message("  No A+ participants for '", fig_name, "' — skipping.")
    return(invisible(NULL))
  }

  # Enforce group order: pooled first, then cohorts as listed in colour_pal.
  group_levels <- names(colour_pal)
  ci_apos$group_label <- factor(ci_apos$group_label, levels = group_levels)

  facet_lyr <- if (is.null(proc_filter))
    facet_wrap(~ proc, labeller = labeller(proc = PROC_LABELS))
  else
    NULL

  # ---- Per-participant pointrange ------------------------------------------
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
        colour_var       = "group_label",
        group_vars       = group_vars,
        excluded_label_y = ONSET_AGE_MAX
      ) +
      { if (!is.null(facet_lyr)) facet_lyr } +
      coord_cartesian(ylim = c(ONSET_AGE_MIN, ONSET_AGE_MAX), clip = "on") +
      scale_colour_manual(values = colour_pal, labels = colour_labels,
                          name = "Group") +
      labs(x        = "A+ participants (ranked by onset age)",
           y        = "Estimated onset age (years)",
           title    = paste0("Subject-level onset age + 95% CI: ",
                             title_frag_extra),
           subtitle = paste0(sprintf(
             "A+ participants only; full-sample point estimate \u00b1 95%% bootstrap CI. CIs clipped at [%g, %g] yr; arrows indicate the clipped end.",
             ONSET_AGE_MIN, ONSET_AGE_MAX), apos_mode_subtitle())) +
      theme_sila("bottom")

    export_plot(fig_pr, fig_name, "pointrange", base_dir,
                width = 14, height = 7)
  } else {
    message("  All participants excluded as outliers for '", fig_name,
            "' — skipping pointrange.")
  }

  # ---- Distribution panel ----------------------------------------------
  p_onset <- ggplot(ci_apos,
                    aes(x = group_label, y = estaget0_full,
                        fill = group_label, colour = group_label)) +
    geom_violin(alpha = 0.30, colour = NA, width = 0.8) +
    geom_boxplot(width = 0.2, alpha = 0.6, outlier.size = 0.6) +
    { if (!is.null(facet_lyr)) facet_lyr } +
    coord_cartesian(ylim = c(ONSET_AGE_MIN, ONSET_AGE_MAX)) +
    scale_fill_manual(  values = colour_pal, labels = colour_labels,
                        name = "Group") +
    scale_colour_manual(values = colour_pal, labels = colour_labels,
                        name = "Group") +
    scale_x_discrete(labels = colour_labels) +
    labs(x = "Group", y = "Estimated onset age (years)",
         title = paste0("Onset age distribution: ", title_frag_extra)) +
    theme_sila("bottom")

  p_ci <- ggplot(ci_apos,
                 aes(x = group_label, y = ci_length,
                     fill = group_label, colour = group_label)) +
    geom_violin(alpha = 0.30, colour = NA, width = 0.8) +
    geom_boxplot(width = 0.2, alpha = 0.6, outlier.size = 0.6) +
    geom_hline(yintercept = MAX_CI_LENGTH, linetype = "dashed",
               colour = "grey40", linewidth = 0.4) +
    { if (!is.null(facet_lyr)) facet_lyr } +
    coord_cartesian(ylim = c(0, MAX_CI_LENGTH * 1.05)) +
    scale_fill_manual(  values = colour_pal, labels = colour_labels,
                        name = "Group") +
    scale_colour_manual(values = colour_pal, labels = colour_labels,
                        name = "Group") +
    scale_x_discrete(labels = colour_labels) +
    labs(x = "Group", y = "95% CI width (years)",
         title = paste0("CI width distribution: ", title_frag_extra),
         subtitle = sprintf("y-axis capped at %g yr (dashed line); CIs wider than this are visually truncated",
                            MAX_CI_LENGTH)) +
    theme_sila("bottom")

  p_sc <- ggplot(ci_apos,
                 aes(x = n_obs, y = ci_length, colour = group_label)) +
    geom_point(alpha = 0.55, size = 1.2) +
    geom_smooth(aes(group = group_label), method = "loess", se = FALSE,
                linewidth = 0.7, formula = y ~ x) +
    geom_hline(yintercept = MAX_CI_LENGTH, linetype = "dashed",
               colour = "grey40", linewidth = 0.4) +
    { if (!is.null(facet_lyr)) facet_lyr } +
    coord_cartesian(ylim = c(0, MAX_CI_LENGTH * 1.05)) +
    scale_x_continuous(breaks = seq(1,max(ci_apos$n_obs),1)) +
    scale_colour_manual(values = colour_pal, labels = colour_labels,
                        name = "Group") +
    labs(x = "n observations (original data)",
         y = "95% CI width (years)",
         title = paste0("CI width vs. observation count: ",
                        title_frag_extra),
         subtitle = sprintf("y-axis capped at %g yr (dashed line); wider CIs are expected for participants with fewer observations",
                            MAX_CI_LENGTH)) +
    theme_sila("bottom")

  fig_d <- (p_onset / p_ci / p_sc) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")

  export_plot(fig_d, fig_name, "distribution", base_dir,
              width = 14, height = 14)

  # ---- Summary CSV ------------------------------------------------------
  summary_df <- compute_onset_summary(ci_apos, group_vars)
  export_summary_csv(summary_df, fig_name, base_dir)

  invisible(NULL)
}

run_comparison <- function(cohort_subset, colour_pal, colour_labels,
                           fig_base, title_frag_extra) {
  for (pf in list("wcwm", "wc", "study", NULL)) {
    suffix <- if (is.null(pf)) "proc_comparison" else pf
    message("\n  --- ", fig_base, " [", suffix, "] ---")
    build_comparison_figure(
      cohort_subset    = cohort_subset,
      colour_pal       = colour_pal,
      colour_labels    = colour_labels,
      fig_name         = paste0(fig_base, "_", suffix),
      title_frag_extra = title_frag_extra,
      proc_filter      = pf,
      ci_table         = ci_table,
      full_onsets      = full_onsets,
      pooled_ci        = pooled_ci_table,
      pooled_full      = pooled_full_onsets,
      base_dir         = base_dir
    )
  }
}

# =========================================================================
# 11a. NOADNI comparison
# =========================================================================

NOADNI_COLS <- c(
  pooled = POOLED_COL,
  NOADNI = "#2166AC"
)
NOADNI_LABELS <- c(
  pooled = "Pooled",
  NOADNI = "WISC/OASIS"
)

message("\n=== Figure 11a: noadni comparison ===")
run_comparison(
  cohort_subset    = c("NOADNI"),
  colour_pal       = NOADNI_COLS,
  colour_labels    = NOADNI_LABELS,
  fig_base         = "noadni_comparison",
  title_frag_extra = "Pooled vs. Cohort Combinations"
)

# =========================================================================
# 11b. Individual-cohort comparison
# =========================================================================

COHORT_COMP_COLS <- c(
  pooled = POOLED_COL,
  WISC   = "#009E73",
  ADNI   = "#0072B2",
  OASIS  = "#D55E00"
)
COHORT_COMP_LABELS <- c(
  pooled = "Pooled",
  WISC   = "WISC",
  ADNI   = "ADNI",
  OASIS  = "OASIS"
)

message("\n=== Figure 11b: individual cohort comparison ===")
run_comparison(
  cohort_subset    = c("WISC", "ADNI", "OASIS"),
  colour_pal       = COHORT_COMP_COLS,
  colour_labels    = COHORT_COMP_LABELS,
  fig_base         = "cohort_comparison",
  title_frag_extra = "Pooled vs. Individual Cohorts"
)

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
# 13. RUN STRATIFIED-vs-POOLED COMPARISON (all schemes)
#
# Re-derives the same A+-restricted stratified CI table that
# build_scheme_figures() uses, then matches each participant to their
# pooled-model estimate (within proc) and emits the agreement figures
# and a per-participant CSV. Append-only: existing functions unchanged.
# =========================================================================

export_vs_pooled_csv <- function(paired, fig_suffix, base_dir) {
  if (is.null(paired) || nrow(paired) == 0) return(invisible(NULL))
  out_path <- file.path(base_dir,
    paste0("SILA_onset_ci_vs_pooled_studycomp_", fig_suffix,
           apos_mode_filename_suffix(), ".csv"))
  write.csv(paired, out_path, row.names = FALSE)
  message("  Saved: ", basename(out_path))
}

run_vs_pooled_for_scheme <- function(sd, ci_table, full_onsets,
                                     pooled_ci, pooled_full) {

  ci_df <- ci_table %>% filter(scheme == sd$scheme_name)
  if (nrow(ci_df) == 0) return(invisible(NULL))

  full_df <- full_onsets %>% filter(scheme == sd$scheme_name)
  apos_df <- build_apos_flag(full_df, sd$group_vars)

  ci_apos <- restrict_to_apos(ci_df, apos_df, sd$group_vars)
  ci_apos <- drop_sparse_groups(ci_apos, sd$group_vars)
  if (nrow(ci_apos) == 0) {
    message("  vs-pooled '", sd$fig_suffix,
            "': no A+ participants — skipping.")
    return(invisible(NULL))
  }

  paired <- build_vs_pooled_table(ci_apos, pooled_ci, pooled_full,
                                  sd$group_vars)
  if (is.null(paired)) return(invisible(NULL))

  facet_lyr <- make_facet_layer(sd)

  res <- build_vs_pooled_figure(
    paired       = paired,
    colour_var   = sd$colour_var,
    group_vars   = sd$group_vars,
    colour_pal   = sd$colour_pal,
    colour_name  = sd$colour_name,
    facet_layer  = facet_lyr,
    title_extra  = sd$title_extra
  )

  vw <- if (sd$fig_suffix == "cohort_tracer") 18 else 12
  vh <- if (sd$fig_suffix == "cohort_tracer") 22 else 18
  export_plot(res$figure, sd$fig_suffix, "vs_pooled", base_dir,
              width = vw, height = vh)
  export_vs_pooled_csv(paired, sd$fig_suffix, base_dir)

  invisible(NULL)
}

message("\n=== Stratified vs pooled comparison (per scheme) ===")
for (scheme_name in names(scheme_defs)) {
  message("\n  --- vs-pooled: ", scheme_name, " ---")
  run_vs_pooled_for_scheme(scheme_defs[[scheme_name]],
                           ci_table, full_onsets,
                           pooled_ci_table, pooled_full_onsets)
}
message("\nStratified-vs-pooled comparison done.")
message("\nAll done. Output written to: ", base_dir)
