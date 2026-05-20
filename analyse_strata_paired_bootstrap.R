###############################################################################
# analyse_strata_paired_bootstrap.R
#
# Reads the per-job outputs of sila_studycomp_strata_paired_bootstrap.m
# (paired pooled-vs-stratified SILA bootstrap) and produces:
#
#   (1) Tidy per-subject summary tables joined to original demographics +
#       A+ status at the alignment scan (the most recent scan per subject,
#       since the MATLAB function was run with align_event = 'last').
#   (2) Per-comparison ("comparison" = one processing pipeline x one
#       stratifying variable) summary statistics, stratified by A+ status.
#   (3) Plots: per-subject paired-difference forest plot, distribution of
#       paired differences across all subjects, mean-pooled vs mean-strat
#       scatter, and percent-materially-different bar charts.
#
# All summaries and plots are computed and rendered separately for A+ and
# A- subjects (definition: max observed value across all scans, taken to
# be the alignment scan under align_event='last'), so each comparison has
# both groups available for inspection.
#
# Author: William Coath (R port from MATLAB pipeline)
# Date:   2026-05-20
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(forcats)
  library(scales)
})

# =============================================================================
# 0.  CONFIGURATION
# =============================================================================

# Directory containing the per-job CSV outputs from the MATLAB runner.
# Adjust if your output_dir in MATLAB differs.
boot_dir <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/stratified_paired_bootstrap"

# Original demographics CSV - the same file the MATLAB runner reads.
demog_file <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_studycomparison_demog.csv"

# Where to write plots and summary CSVs from this R analysis.
out_dir <- file.path(boot_dir, "R_analysis")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Threshold for A+ status (matches MATLAB cp = 20).
pos_threshold <- 20

# Filename conventions in boot_dir (mirrors the MATLAB stem):
#   <proc_tag>_<strata_tag>_studycomp_fulldata_paired_diff_summary.csv
#   <proc_tag>_<strata_tag>_studycomp_fulldata_paired_boot_diffs.csv
#   <proc_tag>_<strata_tag>_studycomp_fulldata_paired_boot_onsets.csv
# These vectors define which combinations to look for.
proc_tags <- c("wc", "wcwm", "study")
proc_labels <- c(wc = "TEMPOS-WC", wcwm = "TEMPOS-COMP", study = "Study-specific")

strata_tags <- c("sex", "apoe4", "cohort", "tracer", "age", "education")
strata_labels <- c(sex     = "Sex",
                   apoe4   = "APOE e4 status",
                   cohort  = "Cohort",
                   tracer  = "Tracer",
                   age = "Scan age",
                   education = "Education")

# ---- Okabe-Ito colourblind-friendly palette --------------------------------
# Matches the cohort / tracer palette in
# SILA_tsila_trajectory_pointrange_all_PETonly_studycomp_cb_bands_tbl.R, so
# figures across the project are visually consistent. Sex and APOE use the
# remaining OI colours that haven't been claimed by cohort or tracer.
#   black  #000000 | orange       #E69F00 | sky blue        #56B4E9
#   green  #009E73 | yellow       #F0E442 | blue            #0072B2
#   verm.  #D55E00 | reddish-pur. #CC79A7
COHORT_COLS <- c(ADNI   = "#0072B2",
                 OASIS  = "#D55E00",
                 WISC   = "#009E73",
                 NOADNI = "#E69F00")
TRACER_COLS <- c(FBP = "#CC79A7",
                 PIB = "#E69F00",
                 FBB = "#009E73")
# Sex and APOE palettes use OI colours not already taken by cohort/tracer.
SEX_COLS    <- c(Female = "#D55E00",
                 Male   = "#0072B2")
APOE_COLS   <- c(carrier    = "#CC79A7",
                 noncarrier = "#56B4E9")

# Map strata_tag -> colour palette for plotting.
STRATA_PALETTES <- list(
  sex    = SEX_COLS,
  apoe4  = APOE_COLS,
  cohort = COHORT_COLS,
  tracer = TRACER_COLS
)

# ---- Outlier handling for plots --------------------------------------------
# A small number of subjects can have very extreme mean_diff values (model
# extrapolation tails on rare cases). Including them on a free axis crushes
# the visible range for the rest. For each plot's x-axis (mean_diff), we
# clip to the [outlier_lo_q, outlier_hi_q] quantiles computed within the
# plotted data, and annotate the plot with how many subjects fell outside.
# Set outlier_lo_q <- 0 and outlier_hi_q <- 1 to disable clipping.
outlier_lo_q <- 0
outlier_hi_q <- 1

# =============================================================================
# 1.  LOAD ORIGINAL DATA AND DERIVE A+ STATUS AT ALIGNMENT SCAN
# =============================================================================

cat("Reading original demographics CSV...\n")
demog <- read_csv(demog_file, show_col_types = FALSE) %>%
  rename(age = pet_age, val = cl)

# The MATLAB runner used align_event = 'last', so each subject was aligned
# to their MOST RECENT scan. Compute A+ status at that scan within each
# processing pipeline, since the cl value depends on the pipeline.
# We also keep the alignment-scan age for later plotting.
alignment_status <- demog %>%
  group_by(proc, subid) %>%
  slice_max(age, n = 1, with_ties = FALSE) %>%   # most recent scan
  ungroup() %>%
  transmute(
    proc,
    subid,
    align_age       = age,
    align_val       = val,
    apos_at_align   = val >= pos_threshold
  )

# Subject-level demographics (assumed constant within a subject within a
# processing pipeline). Pulling sex / apoe4 / cohort / tracer here lets us
# enrich the per-subject results without rejoining repeatedly.
subj_demog <- demog %>%
  group_by(proc, subid) %>%
  summarise(
    sex          = first(na.omit(sex)),
    apoe4_status = first(na.omit(apoe4_status)),
    cohort       = first(na.omit(cohort)),
    tracer       = first(na.omit(tracer)),
    n_scans      = n(),
    .groups      = "drop"
  )

# =============================================================================
# 2.  HELPER: LOAD ONE COMPARISON
# =============================================================================
# Returns a list with diff_summary, boot_diffs, and (optionally) boot_onsets,
# each enriched with proc_tag, strata_tag, proc_label, strata_label, A+
# status, and demographics. NULL if the diff_summary file is missing.

load_comparison <- function(proc_tag, strata_tag) {

  stem <- sprintf("%s_%s_studycomp_fulldata_paired", proc_tag, strata_tag)

  fp_summary <- file.path(boot_dir, paste0(stem, "_diff_summary.csv"))
  fp_diffs   <- file.path(boot_dir, paste0(stem, "_boot_diffs.csv"))
  fp_onsets  <- file.path(boot_dir, paste0(stem, "_boot_onsets.csv"))

  if (!file.exists(fp_summary)) {
    message(sprintf("  Missing diff_summary: %s -- skipping.", basename(fp_summary)))
    return(NULL)
  }

  # Pre-compute scalar labels BEFORE entering mutate(). Inside a single
  # mutate(), assigning `proc_tag = proc_tag` rebinds the name to a column
  # (vector of length nrow), so a later `proc_labels[[proc_tag]]` in the
  # same call hits a vector with double-bracket subset and errors with
  # "attempt to select more than one element in vectorIndex".
  proc_label_val   <- unname(proc_labels[[proc_tag]])
  strata_label_val <- unname(strata_labels[[strata_tag]])

  align_status_proc <- alignment_status %>%
    filter(proc == proc_label_val) %>%
    select(-proc)
  subj_demog_proc <- subj_demog %>%
    filter(proc == proc_label_val) %>%
    select(-proc)

  ds <- read_csv(fp_summary, show_col_types = FALSE) %>%
    mutate(
      proc_tag     = proc_tag,
      strata_tag   = strata_tag,
      proc_label   = proc_label_val,
      strata_label = strata_label_val
    ) %>%
    left_join(align_status_proc, by = c("orig_subid" = "subid")) %>%
    left_join(subj_demog_proc,   by = c("orig_subid" = "subid")) %>%
    mutate(
      # CSV round-tripping reads logicals as 0/1 doubles. Coerce back so
      # downstream factor() calls that use levels = c(FALSE, TRUE) match.
      # Without this, factor(materially_different, levels = c(FALSE, TRUE))
      # produces all NA and any geom mapped to it (shape, colour) is
      # silently dropped, leaving plots with no points.
      materially_different = as.logical(materially_different),
      apos_label = factor(
        ifelse(is.na(apos_at_align), NA,
               ifelse(apos_at_align, "A+", "A-")),
        levels = c("A-", "A+")
      )
    )

  bd <- if (file.exists(fp_diffs)) {
    read_csv(fp_diffs, show_col_types = FALSE) %>%
      mutate(proc_tag = proc_tag, strata_tag = strata_tag) %>%
      left_join(align_status_proc, by = c("orig_subid" = "subid")) %>%
      mutate(
        apos_label = factor(
          ifelse(is.na(apos_at_align), NA,
                 ifelse(apos_at_align, "A+", "A-")),
          levels = c("A-", "A+")
        )
      )
  } else NULL

  bo <- if (file.exists(fp_onsets)) {
    read_csv(fp_onsets, show_col_types = FALSE) %>%
      mutate(proc_tag = proc_tag, strata_tag = strata_tag)
  } else NULL

  list(diff_summary = ds, boot_diffs = bd, boot_onsets = bo)
}

# =============================================================================
# 3.  HELPER: PER-COMPARISON SUMMARY STATS, STRATIFIED BY A+ STATUS
# =============================================================================

# Subject-level: across the diff_summary rows for this comparison, summarise
# the headline quantities by A+ status. mean_diff and CI width come from the
# per-subject MATLAB summary; this aggregates them across subjects.
comparison_summary_stats <- function(ds) {
  ds %>%
    filter(!is.na(apos_label)) %>%
    group_by(proc_label, strata_label, apos_label) %>%
    summarise(
      n_subjects        = n(),
      n_materially_diff = sum(materially_different, na.rm = TRUE),
      pct_materially    = 100 * n_materially_diff / n_subjects,
      # Aggregates of the per-subject MEAN paired difference
      median_mean_diff  = median(mean_diff,    na.rm = TRUE),
      mean_mean_diff    = mean(mean_diff,      na.rm = TRUE),
      sd_mean_diff      = sd(mean_diff,        na.rm = TRUE),
      mean_abs_mean_diff = mean(abs(mean_diff), na.rm = TRUE),
      # Aggregates of the per-subject MEDIAN paired difference
      # (more robust to per-subject replicate tails)
      median_median_diff  = median(median_diff,    na.rm = TRUE),
      mean_median_diff    = mean(median_diff,      na.rm = TRUE),
      sd_median_diff      = sd(median_diff,        na.rm = TRUE),
      mean_abs_median_diff = mean(abs(median_diff), na.rm = TRUE),
      # CI width and back-compat alias for previous column name
      median_ci_width   = median(diff_hi - diff_lo, na.rm = TRUE),
      mean_abs_diff     = mean(abs(mean_diff), na.rm = TRUE),  # back-compat
      .groups = "drop"
    ) %>%
    arrange(proc_label, strata_label, apos_label)
}

# Per-stratum-level within an A+ group: useful to see whether (say) the
# female-only model moves estimates more than the male-only model does.
per_level_summary_stats <- function(ds) {
  ds %>%
    filter(!is.na(apos_label), !is.na(stratum)) %>%
    group_by(proc_label, strata_label, apos_label, stratum) %>%
    summarise(
      n_subjects        = n(),
      n_materially_diff = sum(materially_different, na.rm = TRUE),
      pct_materially    = 100 * n_materially_diff / n_subjects,
      # Aggregates of the per-subject MEAN paired difference
      median_mean_diff  = median(mean_diff,    na.rm = TRUE),
      mean_mean_diff    = mean(mean_diff,      na.rm = TRUE),
      sd_mean_diff      = sd(mean_diff,        na.rm = TRUE),
      mean_abs_mean_diff = mean(abs(mean_diff), na.rm = TRUE),
      # Aggregates of the per-subject MEDIAN paired difference
      median_median_diff  = median(median_diff,    na.rm = TRUE),
      mean_median_diff    = mean(median_diff,      na.rm = TRUE),
      sd_median_diff      = sd(median_diff,        na.rm = TRUE),
      mean_abs_median_diff = mean(abs(median_diff), na.rm = TRUE),
      # CI width and back-compat alias for previous column name
      median_ci_width   = median(diff_hi - diff_lo, na.rm = TRUE),
      mean_abs_diff     = mean(abs(mean_diff), na.rm = TRUE),  # back-compat
      .groups = "drop"
    ) %>%
    arrange(proc_label, strata_label, apos_label, stratum)
}

# =============================================================================
# 4.  HELPER: PLOTS FOR ONE COMPARISON  (A+ subjects only)
# =============================================================================
# A- subjects are excluded from all plots because the SILA model only
# produces interpretable onset estimates for participants who reached the
# positivity threshold. A- onset estimates are extrapolation-driven and
# their stratified-vs-pooled differences are not meaningful.
#
# Each plot's x axis is clipped to [outlier_lo_q, outlier_hi_q] of the
# A+ mean_diff distribution; subjects outside that range are listed in
# an annotation rather than allowed to crush the visible scale.

# Compute clipping bounds and outlier counts for a given vector of
# mean_diff values. Returns a list usable in plot annotations.
compute_clip_info <- function(x, lo_q = outlier_lo_q, hi_q = outlier_hi_q) {
  x <- x[is.finite(x)]
  if (length(x) == 0)
    return(list(lo = NA_real_, hi = NA_real_, n_lo = 0, n_hi = 0))
  if (lo_q <= 0 && hi_q >= 1)
    return(list(lo = min(x), hi = max(x), n_lo = 0, n_hi = 0))
  lo <- quantile(x, lo_q, na.rm = TRUE)
  hi <- quantile(x, hi_q, na.rm = TRUE)
  list(
    lo   = unname(lo),
    hi   = unname(hi),
    n_lo = sum(x < lo, na.rm = TRUE),
    n_hi = sum(x > hi, na.rm = TRUE)
  )
}

# Build an outlier-annotation string for the subtitle.
outlier_annotation <- function(ci) {
  if (ci$n_lo + ci$n_hi == 0) return("")
  sprintf(" | %d low + %d high outliers clipped at [%.2f, %.2f]",
          ci$n_lo, ci$n_hi, ci$lo, ci$hi)
}

# Resolve the strata palette for a given strata_tag, only using levels
# actually present in the data. Falls back to ggplot defaults if no
# match (so an unexpected strata variable still plots).
resolve_palette <- function(strata_tag, levels_present) {
  pal <- STRATA_PALETTES[[strata_tag]]
  if (is.null(pal)) return(NULL)
  # Allow case-insensitive matching between palette names and data
  pal_names <- names(pal)
  matched   <- pal[match(tolower(levels_present), tolower(pal_names))]
  names(matched) <- levels_present
  matched
}

plot_diff_density <- function(ds, title, strata_tag, metric = "mean") {
  d <- ds %>% filter(!is.na(apos_label), apos_label == "A+")
  if (nrow(d) == 0) return(NULL)

  diff_col <- metric_col(metric)
  d <- d %>% mutate(plot_diff = .data[[diff_col]]) %>%
             filter(is.finite(plot_diff))
  if (nrow(d) == 0) return(NULL)

  ci  <- compute_clip_info(d$plot_diff)
  pal <- resolve_palette(strata_tag, sort(unique(as.character(d$stratum))))

  p <- ggplot(d, aes(x = plot_diff, fill = stratum, colour = stratum)) +
    geom_density(alpha = 0.30, linewidth = 0.6) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
    coord_cartesian(xlim = c(ci$lo, ci$hi)) +
    labs(
      title    = title,
      # subtitle = paste0(
      #   sprintf("A+ subjects | distribution of per-subject %s paired difference (stratified - pooled)",
      #           metric_label(metric)),
      #   outlier_annotation(ci)),
      x        = sprintf("%s paired difference in EAOA (years)",
                         tools::toTitleCase(metric_label(metric))),
      y        = "Density",
      fill     = "Stratum level",
      colour   = "Stratum level"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom",
          plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9))

  if (!is.null(pal)) {
    p <- p +
      scale_fill_manual(values = pal) +
      scale_colour_manual(values = pal)
  }
  p
}

plot_mean_pooled_vs_strat <- function(ds, title, strata_tag, metric = "mean") {
  d <- ds %>% filter(!is.na(apos_label), apos_label == "A+")
  if (nrow(d) == 0) return(NULL)

  # Column names: mean_pooled/mean_strat exist in diff_summary; the
  # median equivalents are precomputed in the main loop from boot_diffs
  # and attached to ds as median_pooled / median_strat. Fall back to NULL
  # if the requested metric's columns are absent.
  pooled_col <- if (metric == "mean") "mean_pooled"   else "median_pooled"
  strat_col  <- if (metric == "mean") "mean_strat"    else "median_strat"
  if (!all(c(pooled_col, strat_col) %in% names(d))) {
    message(sprintf("  plot_mean_pooled_vs_strat: %s columns missing, skipping (%s).",
                    metric, paste(setdiff(c(pooled_col, strat_col), names(d)),
                                  collapse = ", ")))
    return(NULL)
  }
  d <- d %>%
    mutate(x_val = .data[[pooled_col]], y_val = .data[[strat_col]]) %>%
    filter(is.finite(x_val), is.finite(y_val))
  if (nrow(d) == 0) return(NULL)

  # Clip both axes by the joint range of the two onset variables.
  joint <- c(d$x_val, d$y_val)
  joint <- joint[is.finite(joint)]
  if (outlier_lo_q > 0 || outlier_hi_q < 1) {
    ax_lo <- quantile(joint, outlier_lo_q, na.rm = TRUE)
    ax_hi <- quantile(joint, outlier_hi_q, na.rm = TRUE)
    n_excl <- sum(d$x_val < ax_lo | d$x_val > ax_hi |
                  d$y_val < ax_lo | d$y_val > ax_hi, na.rm = TRUE)
    ann <- if (n_excl == 0) "" else
      sprintf(" | %d subjects off-axis (axis clipped to %.1f-%.1f)",
              n_excl, ax_lo, ax_hi)
  } else {
    ax_lo <- min(joint); ax_hi <- max(joint); ann <- ""
  }

  pal <- resolve_palette(strata_tag, sort(unique(as.character(d$stratum))))

  p <- ggplot(d, aes(x = x_val, y = y_val, colour = stratum)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey30") +
    geom_point(alpha = 0.55, size = 1.3) +
    coord_fixed(xlim = c(ax_lo, ax_hi), ylim = c(ax_lo, ax_hi)) +
    labs(
      title    = title,
      # subtitle = paste0(
      #   sprintf("A+ subjects | per-subject %s EAOA: stratified vs pooled ",
      #           metric_label(metric)),
      #   "(diagonal = identical estimates)", ann),
      x        = sprintf("%s EAOA (years), pooled model",
                         tools::toTitleCase(metric_label(metric))),
      y        = sprintf("%s EAOA (years), stratified model",
                         tools::toTitleCase(metric_label(metric))),
      colour   = "Stratum level"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom",
          plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9))

  if (!is.null(pal)) p <- p + scale_colour_manual(values = pal)
  p
}

# Subject-level forest: A+ subjects only. We sample down to at most n_show
# subjects for readability; subjects flagged materially_different are
# preferentially retained. Extremes are reported in the subtitle.
plot_subject_forest <- function(ds, title, strata_tag, n_show = 60) {
  d <- ds %>% filter(!is.na(apos_label), apos_label == "A+")
  if (nrow(d) == 0) return(NULL)

  ci <- compute_clip_info(d$mean_diff)

  picked <- d %>%
    arrange(desc(materially_different), desc(abs(mean_diff))) %>%
    slice_head(n = n_show) %>%
    arrange(mean_diff) %>%
    mutate(row_id = factor(row_number()))

  # Colour points by stratum so the strata palette is used consistently
  # across plots; outline colour still marks materially_different.
  pal <- resolve_palette(strata_tag, sort(unique(as.character(picked$stratum))))

  p <- ggplot(picked,
              aes(x = mean_diff, y = row_id)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
    geom_errorbarh(aes(xmin = diff_lo, xmax = diff_hi, colour = stratum),
                   height = 0, linewidth = 0.4, alpha = 0.7) +
    geom_point(aes(colour = stratum,
                   shape  = factor(materially_different,
                                   levels = c(FALSE, TRUE),
                                   labels = c("CI includes zero",
                                              "Materially different"))),
               size = 1.6) +
    scale_shape_manual(values = c("CI includes zero" = 1,
                                  "Materially different" = 19),
                       name = "95% CI") +
    coord_cartesian(xlim = c(ci$lo, ci$hi)) +
    labs(
      title    = title,
      # subtitle = paste0(
      #   sprintf("A+ subjects | top %d most-shifted (95%% bootstrap CI shown)",
      #           nrow(picked)),
      #   outlier_annotation(ci)),
      x        = "Paired difference in EAOA (stratified - pooled, years)",
      y        = NULL,
      colour   = "Stratum level"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom",
          axis.text.y     = element_blank(),
          axis.ticks.y    = element_blank(),
          plot.title      = element_text(face = "bold"),
          plot.subtitle   = element_text(colour = "grey40", size = 9))

  if (!is.null(pal)) p <- p + scale_colour_manual(values = pal)
  p
}

# Percent materially different - A+ only, broken down BY STRATUM LEVEL so
# the bar chart shows which level of the stratifying variable drives the
# difference. Uses the strata-specific palette.
plot_pct_materially <- function(lvl_stats, title, strata_tag) {
  d <- lvl_stats %>% filter(apos_label == "A+")
  if (nrow(d) == 0) return(NULL)

  pal <- resolve_palette(strata_tag, sort(unique(as.character(d$stratum))))

  p <- ggplot(d, aes(x = stratum, y = pct_materially, fill = stratum)) +
    geom_col(width = 0.65, colour = "grey30") +
    geom_text(aes(label = sprintf("%.1f%%\n(n=%d)", pct_materially, n_subjects)),
              vjust = -0.3, size = 3) +
    expand_limits(y = max(d$pct_materially, na.rm = TRUE) * 1.18) +
    labs(
      title    = title,
      #subtitle = "A+ subjects | percent whose 95% CI of stratified - pooled excludes zero",
      x        = "Stratum level",
      y        = "Materially different (%)"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "none",
          plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9))

  if (!is.null(pal)) p <- p + scale_fill_manual(values = pal)
  p
}

# =============================================================================
# 4b. ADDITIONAL PLOT HELPERS
#
#     Each helper takes a `metric` argument:
#       "mean"   -> use mean_diff   (across the subject's B replicates)
#       "median" -> use median_diff (robust to per-subject replicate tails)
#
#     The "materially different" status (used for shape/highlighting) is
#     always anchored to the percentile interval from the MATLAB summary,
#     regardless of which point estimate is shown - the per-subject 95%
#     CI captures information no single point estimate does. So a subject
#     whose median_diff looks small but whose 2.5-97.5%% replicate
#     interval excludes zero is still flagged as materially different.
# =============================================================================

# Pick the column name for the chosen metric and return the appropriate
# axis label suffix.
metric_col <- function(metric) {
  stopifnot(metric %in% c("mean", "median"))
  if (metric == "mean") "mean_diff" else "median_diff"
}
metric_label <- function(metric) {
  if (metric == "mean") "mean" else "median"
}

# ---- Bland-Altman: difference vs mean of the two methods ----------------
# Conventional 95%% limits-of-agreement use mean +/- 1.96 * SD across
# subjects (sensitive to outliers). The MAD-based version uses
# median +/- 1.96 * 1.4826 * MAD, robust to heavy tails. We draw whichever
# the user picks as the headline band and add the other as a thin dashed
# annotation for reference.
plot_bland_altman <- function(ds, title, strata_tag,
                              metric = "median", spread = "mad") {
  d <- ds %>% filter(!is.na(apos_label), apos_label == "A+")
  if (nrow(d) == 0) return(NULL)

  diff_col <- metric_col(metric)
  d <- d %>%
    mutate(
      ba_diff = .data[[diff_col]],
      ba_mean = (mean_pooled + mean_strat) / 2
    ) %>%
    filter(is.finite(ba_diff), is.finite(ba_mean))
  if (nrow(d) == 0) return(NULL)

  # Compute both spread variants so we can draw the chosen one as the
  # headline band and the other as a reference annotation.
  ba_sd_mid  <- mean(d$ba_diff,   na.rm = TRUE)
  ba_sd_lo   <- ba_sd_mid - 1.96 * sd(d$ba_diff, na.rm = TRUE)
  ba_sd_hi   <- ba_sd_mid + 1.96 * sd(d$ba_diff, na.rm = TRUE)

  ba_mad_mid <- median(d$ba_diff, na.rm = TRUE)
  mad_const  <- 1.4826
  ba_mad_lo  <- ba_mad_mid - 1.96 * mad_const * mad(d$ba_diff, na.rm = TRUE)
  ba_mad_hi  <- ba_mad_mid + 1.96 * mad_const * mad(d$ba_diff, na.rm = TRUE)

  if (spread == "sd") {
    head_mid <- ba_sd_mid;  head_lo <- ba_sd_lo;  head_hi <- ba_sd_hi
    ref_mid  <- ba_mad_mid; ref_lo  <- ba_mad_lo; ref_hi  <- ba_mad_hi
    head_lab <- "mean +/- 1.96*SD";  ref_lab  <- "median +/- 1.96*1.4826*MAD"
  } else {
    head_mid <- ba_mad_mid; head_lo <- ba_mad_lo; head_hi <- ba_mad_hi
    ref_mid  <- ba_sd_mid;  ref_lo  <- ba_sd_lo;  ref_hi  <- ba_sd_hi
    head_lab <- "median +/- 1.96*1.4826*MAD"; ref_lab  <- "mean +/- 1.96*SD"
  }

  ci  <- compute_clip_info(d$ba_diff)
  pal <- resolve_palette(strata_tag, sort(unique(as.character(d$stratum))))

  p <- ggplot(d, aes(x = ba_mean, y = ba_diff, colour = stratum)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30") +
    # Reference (thin, dashed) spread band first so headline overlays it
    geom_hline(yintercept = c(ref_lo, ref_hi),
               linetype = "dotted", colour = "grey55", linewidth = 0.4) +
    # Headline band: bias line + LoA
    geom_hline(yintercept = head_mid, colour = "grey20", linewidth = 0.5) +
    geom_hline(yintercept = c(head_lo, head_hi),
               linetype = "dashed", colour = "grey20", linewidth = 0.5) +
    geom_point(aes(shape = factor(materially_different,
                                  levels = c(FALSE, TRUE),
                                  labels = c("CI includes zero",
                                             "Materially different"))),
               alpha = 0.55, size = 1.4) +
    scale_shape_manual(values = c("CI includes zero" = 1,
                                  "Materially different" = 19),
                       name = "95% CI") +
    coord_cartesian(ylim = c(ci$lo, ci$hi)) +
    labs(
      title    = title,
      # subtitle = paste0(
      #   sprintf("A+ subjects | Bland-Altman (%s diff) | bias %s = %.2f, LoA = [%.2f, %.2f]",
      #           metric_label(metric), head_lab, head_mid, head_lo, head_hi),
      #   outlier_annotation(ci),
      #   sprintf("\nReference (dotted): %s = [%.2f, %.2f]", ref_lab, ref_lo, ref_hi)),
      x        = "Mean EAOA of the two methods (years)",
      y        = sprintf("%s paired difference (stratified - pooled, years)",
                         metric_label(metric)),
      colour   = "Stratum level"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom",
          plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9))

  if (!is.null(pal)) p <- p + scale_colour_manual(values = pal)
  p
}

# ---- Paired difference vs centiloid value at the alignment scan ---------
# Reveals whether stratification's effect concentrates near the threshold
# (steepest part of the SILA curve, most sensitive to which subjects fit
# it) versus at high CL values (extrapolation-driven). LOESS overlay
# shows the general trend; per-stratum LOESS lines reveal asymmetry.
plot_diff_vs_cl <- function(ds, title, strata_tag, metric = "median") {
  d <- ds %>% filter(!is.na(apos_label), apos_label == "A+",
                     is.finite(align_val))
  if (nrow(d) == 0) return(NULL)

  diff_col <- metric_col(metric)
  d <- d %>% mutate(plot_diff = .data[[diff_col]]) %>%
             filter(is.finite(plot_diff))
  if (nrow(d) == 0) return(NULL)

  ci  <- compute_clip_info(d$plot_diff)
  pal <- resolve_palette(strata_tag, sort(unique(as.character(d$stratum))))

  p <- ggplot(d, aes(x = align_val, y = plot_diff, colour = stratum)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30") +
    geom_vline(xintercept = pos_threshold, linetype = "dotted",
               colour = "grey45", linewidth = 0.4) +
    geom_linerange(aes(ymin = diff_lo, ymax = diff_hi),
                   alpha = 0.10, linewidth = 0.5) +
    geom_point(alpha = 0.55, size = 1.0, aes(shape  = factor(materially_different,
                                                             levels = c(FALSE, TRUE),
                                                             labels = c("CI includes zero",
                                                                        "Materially different")))) +
    scale_shape_manual(values = c("CI includes zero" = 1,
                                  "Materially different" = 19),
                       name = "95% CI") +
    coord_cartesian(ylim = c(ci$lo, ci$hi)) +
    labs(
      title    = title,
      # subtitle = paste0(
      #   sprintf("A+ subjects | %s paired difference vs Centiloid at alignment scan",
      #           metric_label(metric)),
      #   outlier_annotation(ci),
      #   sprintf("\nVertical bars: per-subject 95%% bootstrap CI of difference (crossing zero dashed line = not materially different)"),
      #   sprintf("\nVertical dotted: A+ threshold (%g CL)", pos_threshold)),
      x        = "Centiloid at last scan",
      y        = sprintf("%s paired difference (stratified - pooled, years)",
                         metric_label(metric)),
      colour   = "Stratum level"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom",
          plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9))

  if (!is.null(pal)) p <- p + scale_colour_manual(values = pal)
  p
}

# ---- Paired difference vs per-subject CI width --------------------------
# The most diagnostic plot for distinguishing real stratification effects
# from noise. Points top-left (large |diff|, narrow CI) are convincingly
# shifted subjects. Top-right are noisy. Bottom-left are convincingly
# UNAFFECTED. Bottom-right is uninformative.
plot_diff_vs_ciwidth <- function(ds, title, strata_tag, metric = "median") {
  d <- ds %>% filter(!is.na(apos_label), apos_label == "A+",
                     is.finite(diff_lo), is.finite(diff_hi))
  if (nrow(d) == 0) return(NULL)

  diff_col <- metric_col(metric)
  d <- d %>%
    mutate(
      plot_diff = .data[[diff_col]],
      ci_width  = diff_hi - diff_lo
    ) %>%
    filter(is.finite(plot_diff), is.finite(ci_width))
  if (nrow(d) == 0) return(NULL)

  ci_y <- compute_clip_info(d$plot_diff)
  # Clip x (CI width) at top end only - the lower bound is always >= 0
  ci_w_hi <- if (outlier_hi_q < 1) quantile(d$ci_width, outlier_hi_q, na.rm = TRUE)
             else max(d$ci_width, na.rm = TRUE)
  n_x_excl <- sum(d$ci_width > ci_w_hi, na.rm = TRUE)
  x_ann <- if (n_x_excl == 0) "" else
    sprintf(" | %d subjects with CI width > %.2f clipped from x axis",
            n_x_excl, ci_w_hi)

  pal <- resolve_palette(strata_tag, sort(unique(as.character(d$stratum))))

  p <- ggplot(d, aes(x = ci_width, y = plot_diff, colour = stratum)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30") +
    geom_point(aes(shape = factor(materially_different,
                                  levels = c(FALSE, TRUE),
                                  labels = c("CI includes zero",
                                             "Materially different"))),
               alpha = 0.55, size = 1.4) +
    scale_shape_manual(values = c("CI includes zero" = 1,
                                  "Materially different" = 19),
                       name = "95% CI") +
    coord_cartesian(xlim = c(0, ci_w_hi), ylim = c(ci_y$lo, ci_y$hi)) +
    labs(
      title    = title,
      # subtitle = paste0(
      #   sprintf("A+ subjects | %s paired difference vs per-subject 95%% CI width",
      #           metric_label(metric)),
      #   outlier_annotation(ci_y), x_ann,
      #   "\nTop-left = convincingly shifted; bottom-left = convincingly unaffected"),
      x        = "95% bootstrap CI width (years)",
      y        = sprintf("%s paired difference (stratified - pooled, years)",
                         metric_label(metric)),
      colour   = "Stratum level"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom",
          plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9))

  if (!is.null(pal)) p <- p + scale_colour_manual(values = pal)
  p
}

# ---- Stratum-level magnitude: boxplot/violin of diff by stratum level ---
# Aggregate "materially different %" hides direction: the female-only
# model may push female onsets one way and male onsets the other, but
# the pooled count is the same. This makes the directional asymmetry
# visible. Median is shown by the boxplot's centre line regardless of
# which metric is selected; the metric only changes the per-subject
# point being summarised.
plot_stratum_box <- function(ds, title, strata_tag, metric = "median") {
  d <- ds %>% filter(!is.na(apos_label), apos_label == "A+",
                     !is.na(stratum))
  if (nrow(d) == 0) return(NULL)

  diff_col <- metric_col(metric)
  d <- d %>% mutate(plot_diff = .data[[diff_col]]) %>%
             filter(is.finite(plot_diff))
  if (nrow(d) == 0) return(NULL)

  ci  <- compute_clip_info(d$plot_diff)
  pal <- resolve_palette(strata_tag, sort(unique(as.character(d$stratum))))

  p <- ggplot(d, aes(x = stratum, y = plot_diff, fill = stratum)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30") +
    geom_violin(alpha = 0.30, colour = NA) +
    geom_boxplot(width = 0.18, outlier.shape = NA, colour = "grey20",
                 alpha = 0.85) +
    coord_cartesian(ylim = c(ci$lo, ci$hi)) +
    labs(
      title    = title,
      #subtitle = paste0(
      #  sprintf("A+ subjects | distribution of %s paired difference by stratum level",
      #          metric_label(metric)),
      #  outlier_annotation(ci),
      #  "\nViolin = density; boxplot = median + IQR + 1.5*IQR whiskers"),
      x        = "Stratum level",
      y        = sprintf("%s paired difference (stratified - pooled, years)",
                         metric_label(metric))
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "none",
          plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9))

  if (!is.null(pal)) p <- p + scale_fill_manual(values = pal)
  p
}

# =============================================================================
# 5.  RUN: LOAD EVERY COMPARISON AND PRODUCE OUTPUTS
# =============================================================================

cat("\nLoading comparison outputs and generating analyses...\n\n")

# Storage for cross-comparison roll-up
all_ds_list    <- list()
all_subj_stats <- list()
all_lvl_stats  <- list()

for (pt in proc_tags) {
  for (st in strata_tags) {

    label <- sprintf("%s | %s", pt, st)
    cat(sprintf("--- %s ---\n", label))

    comp <- load_comparison(pt, st)
    if (is.null(comp)) next

    ds <- comp$diff_summary

    # Sanity check
    n_with_apos <- sum(!is.na(ds$apos_label))
    if (n_with_apos == 0) {
      message("  No subjects matched to alignment status -- check proc label mapping.")
      next
    }
    cat(sprintf("  n subjects in diff_summary: %d  |  matched to A status: %d\n",
                nrow(ds), n_with_apos))

    # ------------------------------------------------------------------
    # Precompute per-subject median pooled/strat onsets from boot_diffs.
    # The MATLAB summary only stores mean_pooled / mean_strat per subject;
    # the median equivalents are needed for the median-variant scatter
    # plot and are derived once here from the boot_diffs table (subject
    # x replicate). For ~2700 subjects x 1000 replicates this is ~10M
    # rows of grouped median per comparison - measurable but not slow.
    # If boot_diffs was not loaded (file missing), median columns are
    # left absent and the median scatter will be skipped with a message.
    # ------------------------------------------------------------------
    if (!is.null(comp$boot_diffs) && nrow(comp$boot_diffs) > 0) {
      med_pooled_strat <- comp$boot_diffs %>%
        group_by(orig_subid) %>%
        summarise(
          median_pooled = median(estaget0_pooled, na.rm = TRUE),
          median_strat  = median(estaget0_strat,  na.rm = TRUE),
          .groups = "drop"
        )
      ds <- ds %>% left_join(med_pooled_strat, by = "orig_subid")
    }

    # Stash for cross-comparison summary
    all_ds_list[[label]] <- ds

    # Per-comparison summary stats
    subj_stats <- comparison_summary_stats(ds)
    lvl_stats  <- per_level_summary_stats(ds)
    all_subj_stats[[label]] <- subj_stats
    all_lvl_stats[[label]]  <- lvl_stats

    # Print headline numbers to the console
    cat("  Subject-level summary (by A+ status):\n")
    print(subj_stats, n = Inf)

    # Per-comparison output directory
    comp_dir <- file.path(out_dir, sprintf("%s_%s", pt, st))
    dir.create(comp_dir, showWarnings = FALSE, recursive = TRUE)

    write_csv(subj_stats, file.path(comp_dir, "summary_by_apos.csv"))
    write_csv(lvl_stats,  file.path(comp_dir, "summary_by_apos_and_level.csv"))
    write_csv(ds,         file.path(comp_dir, "diff_summary_enriched.csv"))

    # Title used in plots
    plot_title <- sprintf("%s | stratified by %s",
                          proc_labels[[pt]], strata_labels[[st]])

    # Forest plot and percent-materially bar chart are metric-agnostic
    # (the forest uses the mean_diff for ordering+placement by design;
    # adding a median variant adds noise without insight since the
    # ordering would change too).
    p_forest  <- plot_subject_forest(ds, plot_title, st, n_show = 60)
    p_pct     <- plot_pct_materially(lvl_stats, plot_title, st)

    if (!is.null(p_forest))
      ggsave(file.path(comp_dir, "03_subject_forest.png"),
             p_forest, width = 9, height = 7, dpi = 200)
    if (!is.null(p_pct))
      ggsave(file.path(comp_dir, "04_pct_materially_different.png"),
             p_pct, width = 5.5, height = 4.5, dpi = 200)

    # ------------------------------------------------------------------
    # Metric-variant plots in mean/ and median/ subfolders so reviewers
    # can compare the two summaries directly. Density and scatter join
    # the four newer plots in the metric loop. Bland-Altman defaults to
    # MAD limits as the headline band (robust); SD limits drawn dotted
    # for reference.
    # ------------------------------------------------------------------
    for (metric in c("mean", "median")) {

      metric_dir <- file.path(comp_dir, metric)
      dir.create(metric_dir, showWarnings = FALSE, recursive = TRUE)

      p_density <- plot_diff_density(ds, plot_title, st, metric = metric)
      p_scatter <- plot_mean_pooled_vs_strat(ds, plot_title, st, metric = metric)
      p_ba <- plot_bland_altman(ds, plot_title, st,
                                metric = metric, spread = "mad")
      p_cl <- plot_diff_vs_cl(ds, plot_title, st, metric = metric)
      p_cw <- plot_diff_vs_ciwidth(ds, plot_title, st, metric = metric)
      p_sb <- plot_stratum_box(ds, plot_title, st, metric = metric)

      if (!is.null(p_density))
        ggsave(file.path(metric_dir,
               sprintf("01_diff_density_%s.png", metric)),
               p_density, width = 9, height = 4.5, dpi = 200)
      if (!is.null(p_scatter))
        ggsave(file.path(metric_dir,
               sprintf("02_pooled_vs_strat_scatter_%s.png", metric)),
               p_scatter, width = 7, height = 6.5, dpi = 200)
      if (!is.null(p_ba))
        ggsave(file.path(metric_dir,
               sprintf("05_bland_altman_%s.png", metric)),
               p_ba, width = 8.5, height = 5.5, dpi = 200)
      if (!is.null(p_cl))
        ggsave(file.path(metric_dir,
               sprintf("06_diff_vs_cl_%s.png", metric)),
               p_cl, width = 8.5, height = 5.5, dpi = 200)
      if (!is.null(p_cw))
        ggsave(file.path(metric_dir,
               sprintf("07_diff_vs_ciwidth_%s.png", metric)),
               p_cw, width = 8.5, height = 5.5, dpi = 200)
      if (!is.null(p_sb))
        ggsave(file.path(metric_dir,
               sprintf("08_stratum_box_%s.png", metric)),
               p_sb, width = 6.5, height = 5, dpi = 200)
    }

    cat(sprintf("  Plots and CSVs written to: %s\n\n", comp_dir))
  }
}

# =============================================================================
# 6.  CROSS-COMPARISON ROLLUP
# =============================================================================

if (length(all_subj_stats) > 0) {
  rollup_subj <- bind_rows(all_subj_stats)
  rollup_lvl  <- bind_rows(all_lvl_stats)

  write_csv(rollup_subj, file.path(out_dir, "ALL_comparisons_subject_summary.csv"))
  write_csv(rollup_lvl,  file.path(out_dir, "ALL_comparisons_level_summary.csv"))

  # Cross-comparison overview - A+ subjects only, broken out by stratum
  # level within each comparison. A- excluded throughout (extrapolated
  # estimates are not interpretable). Using the level-level rollup makes
  # the overview considerably more informative than a single-column tile
  # since you see which level (e.g. female vs male) drives each shift.
  rollup_lvl_apos <- rollup_lvl %>%
    filter(apos_label == "A+") %>%
    mutate(comparison = paste0(proc_label, " | ", strata_label))

  p_overview <- ggplot(rollup_lvl_apos,
    aes(x = stratum, y = fct_rev(comparison), fill = pct_materially)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.1f%%\n(n=%d)", pct_materially, n_subjects)),
              size = 2.8) +
    scale_fill_gradient(low = "#F7F7F7", high = "#B2182B",
                        name = "Materially\ndifferent (%)") +
    facet_wrap(~ strata_label, scales = "free_x", nrow = 1) +
    labs(
      title    = "Overview: % of A+ subjects materially affected by stratification",
      #subtitle = "Per processing pipeline (rows) x stratum level (columns within each panel)",
      x        = NULL,
      y        = NULL
    ) +
    theme_bw(base_size = 11) +
    theme(plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9),
          panel.grid    = element_blank(),
          strip.background = element_rect(fill = "grey92"),
          strip.text       = element_text(face = "bold"),
          axis.text.x      = element_text(angle = 30, hjust = 1))

  n_comparisons <- nrow(distinct(rollup_lvl_apos, comparison))
  ggsave(file.path(out_dir, "00_OVERVIEW_pct_materially.png"),
         p_overview, width = 13,
         height = 0.45 * n_comparisons + 2.5,
         dpi = 200)

  cat("Cross-comparison rollup written to:\n",
      "  ", file.path(out_dir, "ALL_comparisons_subject_summary.csv"), "\n",
      "  ", file.path(out_dir, "ALL_comparisons_level_summary.csv"), "\n",
      "  ", file.path(out_dir, "00_OVERVIEW_pct_materially.png"), "\n")
}

cat("\nAll analyses complete. Outputs in:\n  ", out_dir, "\n")
