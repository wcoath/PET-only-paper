###############################################################################
# analyse_strata_paired_bootstrap_cohort_tracer_realign_byAstatus.R
#
# A-STATUS-STRATIFIED PLOTS (companion to
# analyse_strata_paired_bootstrap_cohort_tracer_realign.R)
# ---------------------------------------------------------------------
# The main realign analysis EXCLUDES A- participants from every plot,
# because SILA only produces interpretable onset estimates for
# participants who reached the positivity threshold; A- onset estimates
# are extrapolation-driven and their stratified-vs-pooled differences
# are not meaningful as inference.
#
# This companion script does NOT exclude A- participants. Instead it
# produces the same per-comparison distribution / relationship plots
# but FACETED by A status (A+ vs A-), so you can SEE the A- behaviour
# alongside the A+ behaviour rather than dropping it. Treat the A-
# panels as exploratory / diagnostic (e.g. "how far off do the
# extrapolated A- diffs run, and do they differ by stratum?"), not as
# inference.
#
# A-STATUS DEFINITION
# ---------------------------------------------------------------------
# Uses ONLY the per-proc A status (apos_label): a participant is A+ if
# their value at the alignment scan (most recent scan, since the MATLAB
# runner used align_event = 'last') is >= the positivity threshold UNDER
# THE PIPELINE being analysed. The all-procs-intersection definition
# (apos_in_all_procs) used by the main script's inference pass is
# intentionally NOT used here - the request was for per-proc A status.
#
# INPUT
# ---------------------------------------------------------------------
# Reads the per-comparison enriched per-participant tables written by the
# main realign analysis:
#   <analysis_dir>/<proc>_<strata>/diff_summary_enriched.csv
# Run analyse_strata_paired_bootstrap_cohort_tracer_realign.R FIRST so
# those files exist. Each row is one participant and already carries
# apos_label, stratum, the three metric diff columns (mean_diff /
# median_diff / diff_single), the matching pooled/strat onset columns,
# materially_different, diff_lo/diff_hi, align_val, and the is_outlier
# screen. No re-loading of demographics or bootstrap CSVs is needed.
#
# OUTPUT
# ---------------------------------------------------------------------
#   <analysis_dir>/by_A_status/<proc>_<strata>/
#       00_counts_by_A_status.png            group sizes per stratum x A status
#       09_pct_materially_by_A_status.png    % materially different, faceted by A
#       <metric>/01_diff_density_byA_<metric>.png
#       <metric>/01b_diff_histogram_byA_<metric>.png
#       <metric>/02_pooled_vs_strat_scatter_byA_<metric>.png
#       <metric>/05_bland_altman_byA_<metric>.png
#       <metric>/06_diff_vs_cl_byA_<metric>.png
#       <metric>/07_diff_vs_ciwidth_byA_<metric>.png
#       <metric>/08_stratum_box_byA_<metric>.png
#
# Outlier handling, palettes, shape encodings, axis labels and the
# metric column mapping all mirror the main script so the A-status
# panels read consistently against the A+-only figures.
#
# Author: William Coath
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(scales)
})

# =============================================================================
# 0.  CONFIGURATION  (mirror the main realign analysis)
# =============================================================================

# Where the main realign analysis wrote its per-comparison outputs
# (this is the main script's out_dir). The enriched per-participant CSVs
# live one level down, under <analysis_dir>/<proc>_<strata>/.
analysis_dir <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/stratified_paired_bootstrap_cohort_tracer_trunc/realign_R_analysis"

# Where to write the A-status-stratified plots. Sibling-style subfolder
# of the main analysis output so it sits alongside the A+-only figures.
out_dir <- file.path(analysis_dir, "by_A_status")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# A+ threshold (matches MATLAB cp = 20). Used only to draw the threshold
# guide line on the diff-vs-CL plot.
pos_threshold <- 20

# Which metric(s) to plot. The main per-comparison loop only renders the
# single-run point estimate ("single"), so we default to that for
# consistency. Add "mean" and/or "median" here to also render the
# bootstrap-summary variants (those columns are always present; "single"
# requires the realigned single onsets to have been generated).
metrics <- c("single")

# Comparison grid (must match the main script's proc / strata tags).
proc_tags    <- c("study", "wc", "wcwm")
proc_labels  <- c(study = "Study-specific", wc = "TEMPOS-WC", wcwm = "TEMPOS-COMP")
strata_tags  <- c("cohort", "tracer")
strata_labels <- c(cohort = "Cohort", tracer = "Tracer")

# Okabe-Ito palettes - identical to the main script.
COHORT_COLS <- c(ADNI = "#0072B2", OASIS = "#D55E00", WISC = "#009E73")
TRACER_COLS <- c(FBP = "#CC79A7", PIB = "#E69F00", FBB = "#56B4E9")
STRATA_PALETTES <- list(cohort = COHORT_COLS, tracer = TRACER_COLS)

# Outlier screen text (the is_outlier flag itself is already in the CSV;
# these constants only reproduce the subtitle wording).
ONSET_REALISTIC_RANGE  <- c(0, 150)
DIFF_OUTLIER_THRESHOLD <- 40

# Facet order: A+ on the left, A- on the right.
APOS_LEVELS <- c("A+", "A-")

# =============================================================================
# 1.  SHARED HELPERS  (copied / adapted from the main script)
# =============================================================================

# Resolve the strata palette, case-insensitively, for the levels present.
resolve_palette <- function(strata_tag, levels_present) {
  pal <- STRATA_PALETTES[[strata_tag]]
  if (is.null(pal)) return(NULL)
  matched <- pal[match(tolower(levels_present), tolower(names(pal)))]
  names(matched) <- levels_present
  matched
}

# Metric -> per-participant diff column.
metric_col <- function(metric) {
  stopifnot(metric %in% c("mean", "median", "single"))
  switch(metric, mean = "mean_diff", median = "median_diff", single = "diff_single")
}

# Metric -> (pooled, strat) onset columns for the scatter / Bland-Altman.
pooled_strat_cols <- function(metric) {
  switch(metric,
         mean   = c("mean_pooled",            "mean_strat"),
         median = c("median_pooled",          "median_strat"),
         single = c("estaget0_pooled_single", "estaget0_strat_single"))
}

# Short axis label for the metric.
metric_axis_label <- function(metric) {
  switch(metric, mean = "Mean", median = "Median", single = "Single-run")
}

# Theme fragment: legend inside the panel (bottom-right by default).
inside_legend_theme <- function(pos = c(0.98, 0.02),
                                just = c("right", "bottom")) {
  theme(
    legend.position        = "inside",
    legend.position.inside = pos,
    legend.justification   = just,
    legend.background      = element_rect(fill = alpha("white", 0.75),
                                           colour = "grey75", linewidth = 0.3),
    legend.key.size        = unit(0.4, "cm"),
    legend.text            = element_text(size = 9),
    legend.title           = element_text(size = 9),
    legend.margin          = margin(2, 4, 2, 4)
  )
}

# Build an apos_label labeller with per-group n, e.g. "A+ (n=812)".
apos_labeller <- function(d) {
  counts <- d %>% count(apos_label)
  lab <- setNames(
    sprintf("%s (n=%d)", counts$apos_label, counts$n),
    as.character(counts$apos_label))
  ggplot2::as_labeller(lab)
}

# Standard subtitle: outliers hidden (counted across both A groups).
outlier_subtitle <- function(d_all) {
  n_out <- sum(d_all$is_outlier %in% TRUE, na.rm = TRUE)
  if (n_out == 0) return(NULL)
  sprintf("%d outlier participant(s) hidden (onset outside [%d, %d] or |diff| > %d yr)",
          n_out, ONSET_REALISTIC_RANGE[1], ONSET_REALISTIC_RANGE[2],
          DIFF_OUTLIER_THRESHOLD)
}

# Common prep: keep both A statuses, order the facet factor, drop
# outliers, attach the metric diff column. Returns NULL if the metric
# column is absent or no finite rows remain.
prep_metric <- function(ds, metric) {
  d_all <- ds %>% filter(!is.na(apos_label))
  if (nrow(d_all) == 0) return(NULL)
  dcol <- metric_col(metric)
  if (!dcol %in% names(d_all) || all(!is.finite(d_all[[dcol]]))) return(NULL)
  d <- d_all %>%
    filter(!(is_outlier %in% TRUE)) %>%
    mutate(plot_diff = .data[[dcol]]) %>%
    filter(is.finite(plot_diff))
  if (nrow(d) == 0) return(NULL)
  list(d = d, d_all = d_all)
}

strata_levels_present <- function(d) {
  if (is.factor(d$stratum))
    intersect(levels(d$stratum), unique(as.character(d$stratum)))
  else sort(unique(as.character(d$stratum)))
}

# Shape scale shared by the scatter-style plots (CI includes zero vs
# materially different). Returns a list of ggplot layers/scales.
materially_shape <- function() {
  list(
    aes(shape = factor(materially_different,
                       levels = c(FALSE, TRUE),
                       labels = c("CI includes zero", "Materially different"))),
    scale_shape_manual(values = c("CI includes zero" = 1,
                                  "Materially different" = 19),
                       name = "95% CI")
  )
}

# =============================================================================
# 2.  PLOT BUILDERS  (each faceted by A status)
# =============================================================================

# 2a. Density of the paired difference, by stratum, faceted by A status.
plot_diff_density_byA <- function(ds, title, strata_tag, metric) {
  pr <- prep_metric(ds, metric); if (is.null(pr)) return(NULL)
  d <- pr$d
  lev <- strata_levels_present(d); pal <- resolve_palette(strata_tag, lev)
  x_lim <- range(d$plot_diff, na.rm = TRUE)

  p <- ggplot(d, aes(x = plot_diff, fill = stratum, colour = stratum)) +
    geom_density(alpha = 0.30, linewidth = 0.6) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
    facet_wrap(~ apos_label, nrow = 1, labeller = apos_labeller(d)) +
    coord_cartesian(xlim = x_lim) +
    labs(title = title, subtitle = outlier_subtitle(pr$d_all),
         x = sprintf("%s paired difference in EAOA (years)", metric_axis_label(metric)),
         y = "Density", fill = "Stratum level", colour = "Stratum level") +
    theme_bw(base_size = 11) +
    inside_legend_theme(c(0.98, 0.98), c("right", "top")) +
    theme(plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9),
          strip.background = element_rect(fill = "grey92"),
          strip.text = element_text(face = "bold"))
  if (!is.null(pal))
    p <- p + scale_fill_manual(values = pal, breaks = lev) +
             scale_colour_manual(values = pal, breaks = lev)
  p
}

# 2b. Histogram (overlapping counts) of the paired difference.
plot_diff_histogram_byA <- function(ds, title, strata_tag, metric, bins = 40) {
  pr <- prep_metric(ds, metric); if (is.null(pr)) return(NULL)
  d <- pr$d
  lev <- strata_levels_present(d); pal <- resolve_palette(strata_tag, lev)
  x_lim <- range(d$plot_diff, na.rm = TRUE)
  step <- diff(x_lim) / bins
  brks <- seq(x_lim[1], x_lim[2] + step, by = step)

  p <- ggplot(d, aes(x = plot_diff, fill = stratum, colour = stratum)) +
    geom_histogram(breaks = brks, position = "identity",
                   alpha = 0.40, linewidth = 0.25) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
    facet_wrap(~ apos_label, nrow = 1, labeller = apos_labeller(d)) +
    coord_cartesian(xlim = x_lim) +
    labs(title = title, subtitle = outlier_subtitle(pr$d_all),
         x = sprintf("%s paired difference in EAOA (years)", metric_axis_label(metric)),
         y = "Count", fill = "Stratum level", colour = "Stratum level") +
    theme_bw(base_size = 11) +
    inside_legend_theme(c(0.98, 0.98), c("right", "top")) +
    theme(plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9),
          strip.background = element_rect(fill = "grey92"),
          strip.text = element_text(face = "bold"))
  if (!is.null(pal))
    p <- p + scale_fill_manual(values = pal, breaks = lev) +
             scale_colour_manual(values = pal, breaks = lev)
  p
}

# 2c. Pooled vs stratified onset scatter (1:1 line), faceted by A status.
plot_pooled_vs_strat_byA <- function(ds, title, strata_tag, metric) {
  d_all <- ds %>% filter(!is.na(apos_label)); if (nrow(d_all) == 0) return(NULL)
  cc <- pooled_strat_cols(metric)
  if (!all(cc %in% names(d_all))) return(NULL)
  d <- d_all %>%
    filter(!(is_outlier %in% TRUE)) %>%
    mutate(x_val = .data[[cc[1]]], y_val = .data[[cc[2]]]) %>%
    filter(is.finite(x_val), is.finite(y_val))
  if (nrow(d) == 0) return(NULL)
  lim <- range(c(d$x_val, d$y_val), na.rm = TRUE)
  lev <- strata_levels_present(d); pal <- resolve_palette(strata_tag, lev)
  shp <- materially_shape()

  p <- ggplot(d, aes(x = x_val, y = y_val, colour = stratum)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey30") +
    geom_point(shp[[1]], alpha = 0.55, size = 1.4) + shp[[2]] +
    facet_wrap(~ apos_label, nrow = 1, labeller = apos_labeller(d)) +
    coord_fixed(xlim = lim, ylim = lim) +
    labs(title = title, subtitle = outlier_subtitle(d_all),
         x = sprintf("%s EAOA (years), pooled model", metric_axis_label(metric)),
         y = sprintf("%s EAOA (years), stratified model", metric_axis_label(metric)),
         colour = "Stratum level") +
    theme_bw(base_size = 11) + inside_legend_theme() +
    theme(plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9),
          strip.background = element_rect(fill = "grey92"),
          strip.text = element_text(face = "bold"))
  if (!is.null(pal)) p <- p + scale_colour_manual(values = pal, breaks = lev)
  p
}

# 2d. Bland-Altman (diff vs mean of the two methods), faceted by A status.
plot_bland_altman_byA <- function(ds, title, strata_tag, metric) {
  pr <- prep_metric(ds, metric); if (is.null(pr)) return(NULL)
  d <- pr$d %>%
    mutate(ba_mean = (mean_pooled + mean_strat) / 2) %>%
    filter(is.finite(ba_mean))
  if (nrow(d) == 0) return(NULL)
  lev <- strata_levels_present(d); pal <- resolve_palette(strata_tag, lev)
  shp <- materially_shape()

  # Robust limits-of-agreement computed per A group so the bands describe
  # each group's own spread (the whole point of stratifying here).
  loa <- d %>% group_by(apos_label) %>%
    summarise(mid = median(plot_diff, na.rm = TRUE),
              lo  = median(plot_diff, na.rm = TRUE) -
                    1.96 * 1.4826 * mad(plot_diff, na.rm = TRUE),
              hi  = median(plot_diff, na.rm = TRUE) +
                    1.96 * 1.4826 * mad(plot_diff, na.rm = TRUE),
              .groups = "drop")

  p <- ggplot(d, aes(x = ba_mean, y = plot_diff, colour = stratum)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30") +
    geom_hline(data = loa, aes(yintercept = mid),
               colour = "grey20", linewidth = 0.5, inherit.aes = FALSE) +
    geom_hline(data = loa, aes(yintercept = lo),
               linetype = "dashed", colour = "grey20", linewidth = 0.5,
               inherit.aes = FALSE) +
    geom_hline(data = loa, aes(yintercept = hi),
               linetype = "dashed", colour = "grey20", linewidth = 0.5,
               inherit.aes = FALSE) +
    geom_point(shp[[1]], alpha = 0.55, size = 1.4) + shp[[2]] +
    facet_wrap(~ apos_label, nrow = 1, labeller = apos_labeller(d)) +
    labs(title = title,
         subtitle = paste0(c("median +/- 1.96*1.4826*MAD band, per A group",
                             outlier_subtitle(pr$d_all)), collapse = " | "),
         x = "Mean EAOA of the two methods (years)",
         y = sprintf("%s paired difference (stratified - pooled, years)",
                     metric_axis_label(metric)),
         colour = "Stratum level") +
    theme_bw(base_size = 11) + inside_legend_theme() +
    theme(plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9),
          strip.background = element_rect(fill = "grey92"),
          strip.text = element_text(face = "bold"))
  if (!is.null(pal)) p <- p + scale_colour_manual(values = pal, breaks = lev)
  p
}

# 2e. Paired difference vs centiloid at the alignment scan.
plot_diff_vs_cl_byA <- function(ds, title, strata_tag, metric) {
  pr <- prep_metric(ds, metric); if (is.null(pr)) return(NULL)
  d <- pr$d %>% filter(is.finite(align_val))
  if (nrow(d) == 0) return(NULL)
  lev <- strata_levels_present(d); pal <- resolve_palette(strata_tag, lev)
  shp <- materially_shape()

  p <- ggplot(d, aes(x = align_val, y = plot_diff, colour = stratum)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30") +
    geom_vline(xintercept = pos_threshold, linetype = "dotted",
               colour = "grey45", linewidth = 0.4) +
    geom_point(shp[[1]], alpha = 0.55, size = 1.0) + shp[[2]] +
    facet_wrap(~ apos_label, nrow = 1, scales = "free_x",
               labeller = apos_labeller(d)) +
    labs(title = title, subtitle = outlier_subtitle(pr$d_all),
         x = "Centiloid at last scan",
         y = sprintf("%s paired difference (stratified - pooled, years)",
                     metric_axis_label(metric)),
         colour = "Stratum level") +
    theme_bw(base_size = 11) + inside_legend_theme() +
    theme(plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9),
          strip.background = element_rect(fill = "grey92"),
          strip.text = element_text(face = "bold"))
  if (!is.null(pal)) p <- p + scale_colour_manual(values = pal, breaks = lev)
  p
}

# 2f. Paired difference vs per-participant 95% CI width.
plot_diff_vs_ciwidth_byA <- function(ds, title, strata_tag, metric) {
  pr <- prep_metric(ds, metric); if (is.null(pr)) return(NULL)
  d <- pr$d %>%
    filter(is.finite(diff_lo), is.finite(diff_hi)) %>%
    mutate(ci_width = diff_hi - diff_lo) %>%
    filter(is.finite(ci_width))
  if (nrow(d) == 0) return(NULL)
  lev <- strata_levels_present(d); pal <- resolve_palette(strata_tag, lev)
  shp <- materially_shape()

  p <- ggplot(d, aes(x = ci_width, y = plot_diff, colour = stratum)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30") +
    geom_point(shp[[1]], alpha = 0.55, size = 1.4) + shp[[2]] +
    facet_wrap(~ apos_label, nrow = 1, scales = "free_x",
               labeller = apos_labeller(d)) +
    labs(title = title, subtitle = outlier_subtitle(pr$d_all),
         x = "95% bootstrap CI width (years)",
         y = sprintf("%s paired difference (stratified - pooled, years)",
                     metric_axis_label(metric)),
         colour = "Stratum level") +
    theme_bw(base_size = 11) + inside_legend_theme() +
    theme(plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9),
          strip.background = element_rect(fill = "grey92"),
          strip.text = element_text(face = "bold"))
  if (!is.null(pal)) p <- p + scale_colour_manual(values = pal, breaks = lev)
  p
}

# 2g. Stratum-level box/violin of the paired difference, faceted by A status.
plot_stratum_box_byA <- function(ds, title, strata_tag, metric) {
  pr <- prep_metric(ds, metric); if (is.null(pr)) return(NULL)
  d <- pr$d %>% filter(!is.na(stratum))
  if (nrow(d) == 0) return(NULL)
  lev <- strata_levels_present(d); pal <- resolve_palette(strata_tag, lev)

  p <- ggplot(d, aes(x = stratum, y = plot_diff, fill = stratum)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30") +
    geom_violin(alpha = 0.30, colour = NA) +
    geom_boxplot(width = 0.18, outlier.shape = NA, colour = "grey20", alpha = 0.85) +
    facet_wrap(~ apos_label, nrow = 1, labeller = apos_labeller(d)) +
    labs(title = title, subtitle = outlier_subtitle(pr$d_all),
         x = "Stratum level",
         y = sprintf("%s paired difference (stratified - pooled, years)",
                     metric_axis_label(metric))) +
    theme_bw(base_size = 11) +
    theme(legend.position = "none",
          plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9),
          strip.background = element_rect(fill = "grey92"),
          strip.text = element_text(face = "bold"))
  if (!is.null(pal)) p <- p + scale_fill_manual(values = pal, breaks = lev)
  p
}

# 2h. Group sizes: n participants per stratum x A status (metric-agnostic).
plot_counts_byA <- function(ds, title, strata_tag) {
  d <- ds %>% filter(!is.na(apos_label), !is.na(stratum)) %>%
    count(apos_label, stratum)
  if (nrow(d) == 0) return(NULL)
  lev <- strata_levels_present(d); pal <- resolve_palette(strata_tag, lev)

  p <- ggplot(d, aes(x = stratum, y = n, fill = stratum)) +
    geom_col(width = 0.65, colour = "grey30") +
    geom_text(aes(label = n), vjust = -0.3, size = 3) +
    facet_wrap(~ apos_label, nrow = 1, labeller = apos_labeller(ds %>% filter(!is.na(apos_label)))) +
    expand_limits(y = max(d$n) * 1.12) +
    labs(title = title, x = "Stratum level", y = "Participants") +
    theme_bw(base_size = 11) +
    theme(legend.position = "none",
          plot.title = element_text(face = "bold"),
          strip.background = element_rect(fill = "grey92"),
          strip.text = element_text(face = "bold"))
  if (!is.null(pal)) p <- p + scale_fill_manual(values = pal, breaks = lev)
  p
}

# 2i. % materially different per stratum, faceted by A status
#     (metric-agnostic; "materially different" is always the bootstrap
#     95% CI excluding zero). Computed over non-outlier participants for
#     visual consistency with the other panels in this script.
plot_pct_materially_byA <- function(ds, title, strata_tag) {
  d <- ds %>%
    filter(!is.na(apos_label), !is.na(stratum), !(is_outlier %in% TRUE)) %>%
    group_by(apos_label, stratum) %>%
    summarise(n = n(),
              n_mat = sum(materially_different, na.rm = TRUE),
              pct = 100 * n_mat / n, .groups = "drop")
  if (nrow(d) == 0) return(NULL)
  lev <- strata_levels_present(d); pal <- resolve_palette(strata_tag, lev)

  p <- ggplot(d, aes(x = stratum, y = pct, fill = stratum)) +
    geom_col(width = 0.65, colour = "grey30") +
    geom_text(aes(label = sprintf("%.1f%%\n(n=%d)", pct, n)),
              vjust = -0.3, size = 2.8) +
    facet_wrap(~ apos_label, nrow = 1) +
    scale_y_continuous(limits = c(0, 100)) +
    labs(title = title, x = "Stratum level", y = "Materially different (%)") +
    theme_bw(base_size = 11) +
    theme(legend.position = "none",
          plot.title = element_text(face = "bold"),
          strip.background = element_rect(fill = "grey92"),
          strip.text = element_text(face = "bold"))
  if (!is.null(pal)) p <- p + scale_fill_manual(values = pal, breaks = lev)
  p
}

# =============================================================================
# 3.  READ ONE COMPARISON'S ENRICHED CSV
# =============================================================================
read_enriched <- function(proc_tag, strata_tag) {
  fp <- file.path(analysis_dir, sprintf("%s_%s", proc_tag, strata_tag),
                  "diff_summary_enriched.csv")
  if (!file.exists(fp)) {
    message(sprintf("  Missing enriched CSV (%s) -- run the main realign analysis first; skipping.",
                    basename(dirname(fp))))
    return(NULL)
  }
  ds <- read_csv(fp, show_col_types = FALSE) %>%
    mutate(
      # Round-trip coercions: CSV loses factor/logical typing.
      apos_label = factor(as.character(apos_label), levels = APOS_LEVELS),
      stratum    = factor(as.character(stratum)),
      materially_different = as.logical(materially_different),
      is_outlier           = as.logical(is_outlier)
    )
  ds
}

# =============================================================================
# 4.  RUN: per comparison, render the A-status-faceted plots
# =============================================================================
cat("\nGenerating A-status-stratified plots (per-proc A status)...\n\n")

for (pt in proc_tags) {
  for (st in strata_tags) {
    label <- sprintf("%s | %s", pt, st)
    cat(sprintf("--- %s ---\n", label))

    ds <- read_enriched(pt, st)
    if (is.null(ds)) next

    n_pos <- sum(ds$apos_label == "A+", na.rm = TRUE)
    n_neg <- sum(ds$apos_label == "A-", na.rm = TRUE)
    cat(sprintf("  participants: %d A+, %d A-\n", n_pos, n_neg))
    if (n_neg == 0)
      cat("  NOTE: no A- participants in this comparison; A- panels will be empty.\n")

    comp_dir <- file.path(out_dir, sprintf("%s_%s", pt, st))
    dir.create(comp_dir, showWarnings = FALSE, recursive = TRUE)

    plot_title <- sprintf("%s | stratified by %s (by A status)",
                          proc_labels[[pt]], strata_labels[[st]])

    # ---- Metric-agnostic panels ----
    p_counts <- plot_counts_byA(ds, plot_title, st)
    if (!is.null(p_counts))
      ggsave(file.path(comp_dir, "00_counts_by_A_status.png"),
             p_counts, width = 8, height = 4.5, dpi = 200)

    p_pct <- plot_pct_materially_byA(ds, plot_title, st)
    if (!is.null(p_pct))
      ggsave(file.path(comp_dir, "09_pct_materially_by_A_status.png"),
             p_pct, width = 8, height = 4.5, dpi = 200)

    # ---- Metric-variant panels ----
    for (metric in metrics) {
      metric_dir <- file.path(comp_dir, metric)
      dir.create(metric_dir, showWarnings = FALSE, recursive = TRUE)

      builders <- list(
        list(fn = plot_diff_density_byA,    f = "01_diff_density_byA",        w = 10, h = 4.5),
        list(fn = plot_diff_histogram_byA,  f = "01b_diff_histogram_byA",     w = 10, h = 4.5),
        list(fn = plot_pooled_vs_strat_byA, f = "02_pooled_vs_strat_scatter_byA", w = 10, h = 5.5),
        list(fn = plot_bland_altman_byA,    f = "05_bland_altman_byA",        w = 10, h = 5),
        list(fn = plot_diff_vs_cl_byA,      f = "06_diff_vs_cl_byA",          w = 10, h = 5),
        list(fn = plot_diff_vs_ciwidth_byA, f = "07_diff_vs_ciwidth_byA",     w = 10, h = 5),
        list(fn = plot_stratum_box_byA,     f = "08_stratum_box_byA",         w = 8,  h = 5)
      )

      for (b in builders) {
        p <- tryCatch(b$fn(ds, plot_title, st, metric),
                      error = function(e) {
                        message(sprintf("    %s (%s) failed: %s", b$f, metric, e$message))
                        NULL
                      })
        if (!is.null(p))
          ggsave(file.path(metric_dir, sprintf("%s_%s.png", b$f, metric)),
                 p, width = b$w, height = b$h, dpi = 200)
      }
    }

    cat(sprintf("  A-status plots written to: %s\n\n", comp_dir))
  }
}

cat("All A-status-stratified plots complete. Outputs in:\n  ", out_dir, "\n")
