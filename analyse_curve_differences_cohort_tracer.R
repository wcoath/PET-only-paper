###############################################################################
# analyse_curve_differences.R
#
# Compares pooled vs stratified SILA curves WITHIN replicate, then aggregates
# the paired differences across replicates. Four analyses now run (was two):
#
#   tsila-based:
#     (A1) Diff in modelled biomarker VAL at fixed time-from-threshold
#          (stratified_val - pooled_val) at adtime t*. Units: Centiloid.
#          Answers: "given a subject is t* years past the threshold, how
#          much do the two models disagree about their CL?"
#     (A2) Diff in modelled time-from-threshold at fixed biomarker VAL
#          (stratified_adtime - pooled_adtime) at val v*, by inverting
#          each curve. Units: years. Answers: "at biomarker level v*, how
#          much do the two models disagree about how long ago the
#          subject crossed threshold?" Curve-level analogue of the
#          per-subject onset analysis.
#
#   tdrs-based:
#     (B1) Diff in modelled annual RATE at fixed biomarker VAL
#          (stratified_rate - pooled_rate) at val v*. Units: CL/yr.
#          Answers: "at biomarker level v*, do the two models disagree on
#          how fast it's changing?"
#     (B2) Diff in PROPORTION POSITIVE (npos/tot) at fixed biomarker VAL
#          (stratified_proppos - pooled_proppos) at val v*. Units:
#          proportion. Answers: "at biomarker level v*, do the two
#          models include the same fraction of accumulators?"  Rows
#          where tot < MIN_TOT are dropped before this is computed.
#
# CENTRAL LINE: every plot draws the paired difference from the SINGLE-RUN
# (full-sample) tsila/tdrs as the central trace, with the bootstrap 95%
# percentile band around it. This means the central line is the
# point-estimate difference on the actual data; the band shows resample
# variability around that point. If the single-run files are missing the
# plot falls back to the bootstrap median as the central line.
#
# Reads:
#   {proc}_{strata}_studycomp_fulldata_paired_boot_tsila.csv  (bootstrap)
#   {proc}_{strata}_studycomp_fulldata_paired_boot_tdrs.csv   (bootstrap)
#   {proc}_{strata}_studycomp_fulldata_single_tsila.csv       (single run)
#   {proc}_{strata}_studycomp_fulldata_single_tdrs.csv        (single run)
#
# Writes:
#   <comp_dir>/curve_diff_by_adtime.csv       (A1: tsila, fixed adtime)
#   <comp_dir>/curve_diff_by_value.csv        (A2: tsila, fixed val)
#   <comp_dir>/tdrs_diff_rate_by_value.csv    (B1: tdrs, fixed val)
#   <comp_dir>/tdrs_diff_proppos_by_value.csv (B2: tdrs, fixed val)
#   <comp_dir>/diff_at_fixed_adtime.png       (A1 plot)
#   <comp_dir>/diff_at_fixed_value.png        (A2 plot)
#   <comp_dir>/tdrs_rate_diff_at_fixed_value.png    (B1 plot)
#   <comp_dir>/tdrs_proppos_diff_at_fixed_value.png (B2 plot)
#   composites_by_analysis/composite_*_proc_by_strata.png  (one per
#       analysis: 3 procs x 2 strata grid)
#   ALL_*.csv rollups and KEY_curve_diff_summary.csv at the top level.
#
# Author: William Coath
# Date:   2026-05-21
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(purrr)
  library(stringr)
  library(ggplot2)
  library(patchwork)
})

# =============================================================================
# 0.  CONFIG  (mirrors analyse_strata_paired_bootstrap.R)
# =============================================================================

boot_dir <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/stratified_paired_bootstrap_cohort_tracer"
# Single-run (point-estimate) outputs from sila_studycomp_strata_paired_single.m.
# Defaults to the same directory as the bootstrap because the single-pass
# wrapper writes there by default; override if you point that wrapper at
# a different folder.
single_dir <- boot_dir
out_dir    <- file.path(boot_dir, "R_analysis", "curve_differences")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Original demographics CSV - same source the MATLAB runner uses. Read
# once up-front to derive per-(proc, subject) A+ status at the alignment
# (= most recent) scan, which is then used to count A+ subjects per
# stratum for the legend annotations.
demog_file <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_studycomparison_demog.csv"

# Threshold (matches MATLAB cp = 20).
pos_threshold <- 20

# Proc / strata combos to process.
proc_tags    <- c("wc", "wcwm", "study")
proc_labels  <- c(wc = "TEMPOS-WC", wcwm = "TEMPOS-COMP", study = "Study-specific")
strata_tags <- c("cohort", "tracer")
strata_labels <- c(cohort  = "Cohort",
                   tracer  = "Tracer")

# Query grids.
#   tsila A1: differences at fixed adtime (years from threshold).
#   tsila A2: differences at fixed value (Centiloid).
#   tdrs  B1: differences in rate at fixed value (Centiloid).
#   tdrs  B2: differences in proppos at fixed value (Centiloid).
adtime_grid <- seq(0, 30, by = 2)        # years from threshold
value_grid  <- seq(20,   200, by = 10)     # Centiloid - shared by A2/B1/B2

# Per-query coverage threshold: minimum fraction of replicates with a
# non-missing paired difference at that query point before the median/CI
# is reported. Below this, the point is masked.
min_coverage <- 0.1

# Minimum `tot` (per-replicate subject count contributing to that val
# bin in tdrs) before the row is allowed to feed into proppos. The same
# threshold the per-replicate tdrs plot script uses; keeps npos/tot
# stable in the tails.
min_tot <- 4

# Okabe-Ito palette mappings (same as analyse_strata_paired_bootstrap.R)
COHORT_COLS <- c(ADNI   = "#0072B2", OASIS  = "#D55E00",
                 WISC   = "#009E73")
TRACER_COLS <- c(FBP = "#CC79A7", PIB = "#E69F00", FBB = "#009E73")

STRATA_PALETTES <- list(cohort    = COHORT_COLS,
                        tracer    = TRACER_COLS)

# Display-label relabelling and ordering. The raw stratum strings as
# written by MATLAB are case- and order-arbitrary (e.g. "low"/"mid"/
# "high"); for the manuscript we want consistent capitalisation and a
# meaningful order (Low < Mid < High; Non-carrier first because it's
# the reference category in most prior literature).
#
# Returns the input as a factor with levels set in the desired order
# AND values relabelled to display strings. Strata not listed here are
# passed through unchanged.
relabel_stratum <- function(x, strata_tag) {
  # Cohort and tracer raw strings come from MATLAB as uppercase
  # abbreviations (ADNI / OASIS / WISC / FBP / PIB / FBB). Pass-through
  # via factor() with no `levels=` gives alphabetical ordering, which
  # matches the palette name order set above for both stratifiers.
  factor(as.character(x))
}

resolve_palette <- function(strata_tag, levels_present) {
  pal <- STRATA_PALETTES[[strata_tag]]
  if (is.null(pal)) return(NULL)
  matched <- pal[match(tolower(levels_present), tolower(names(pal)))]
  names(matched) <- levels_present
  matched
}

# =============================================================================
# 1.  HELPERS  (loaders + curve-diff machinery)
# =============================================================================

# ---- Loaders -----------------------------------------------------------------
# All four loaders are wrappers around a generic CSV reader. Each tags
# the resulting frame with proc_tag/strata_tag for downstream rollups
# but does NOT touch the model column; the diff-builders below filter
# on the raw "pooled" string to align with the MATLAB writer convention.
#
# Note the function-arg aliasing pattern: any column we add with
# `mutate(strata_tag = strata_tag)` would shadow the function argument
# inside subsequent mutate() data masks, so we route the scalar args
# through .strata_tag / .proc_tag locals to keep them distinguishable.

load_csv_tagged <- function(fp, proc_tag, strata_tag) {
  if (!file.exists(fp)) {
    message("Missing: ", basename(fp))
    return(NULL)
  }
  .strata_tag <- strata_tag
  .proc_tag   <- proc_tag
  read_csv(fp, show_col_types = FALSE) %>%
    mutate(proc_tag = .proc_tag, strata_tag = .strata_tag)
}

load_boot_tsila <- function(proc_tag, strata_tag) {
  fp <- file.path(boot_dir,
    sprintf("%s_%s_studycomp_fulldata_paired_boot_tsila.csv",
            proc_tag, strata_tag))
  load_csv_tagged(fp, proc_tag, strata_tag)
}

load_boot_tdrs <- function(proc_tag, strata_tag) {
  fp <- file.path(boot_dir,
    sprintf("%s_%s_studycomp_fulldata_paired_boot_tdrs.csv",
            proc_tag, strata_tag))
  load_csv_tagged(fp, proc_tag, strata_tag)
}

load_single_tsila <- function(proc_tag, strata_tag) {
  fp <- file.path(single_dir,
    sprintf("%s_%s_studycomp_fulldata_single_tsila.csv",
            proc_tag, strata_tag))
  load_csv_tagged(fp, proc_tag, strata_tag)
}

load_single_tdrs <- function(proc_tag, strata_tag) {
  fp <- file.path(single_dir,
    sprintf("%s_%s_studycomp_fulldata_single_tdrs.csv",
            proc_tag, strata_tag))
  load_csv_tagged(fp, proc_tag, strata_tag)
}

# Add proppos = npos/tot, with the same low-tot filter the tdrs plot
# script uses. Operates on either a boot_tdrs (which has a `bootstrap`
# column) or a single_tdrs (which doesn't); both have val/npos/tot.
add_proppos <- function(df, min_tot_thr = min_tot) {
  if (is.null(df) || nrow(df) == 0) return(df)
  df %>%
    filter(!is.na(tot), tot >= min_tot_thr) %>%
    mutate(proppos = ifelse(!is.na(tot) & tot > 0,
                            npos / tot, NA_real_))
}

# ---- Interpolation + per-replicate paired diff -------------------------------

# Linear interpolation of one curve onto a query grid. Returns NA outside
# the curve's modelled range (no extrapolation - covered downstream by
# the coverage statistic). x and y must be ascending in x.
interp_safe <- function(x, y, xout) {
  ok <- !is.na(x) & !is.na(y)
  x <- x[ok]; y <- y[ok]
  if (length(unique(x)) < 2) return(rep(NA_real_, length(xout)))
  approx(x = x, y = y, xout = xout, rule = 1, ties = "ordered")$y
}

# Generic paired-diff builder. Given a long-format curve table for one
# job (must contain `model` and `bootstrap` columns plus x_col / y_col),
# computes (stratified_y - pooled_y) at each grid point per replicate.
#
# The pooled rows are identified by model == "pooled" (raw MATLAB
# string); every other model value is treated as a stratum level.
#
#   x_col  - x-axis variable name (e.g. "adtime", "val")
#   y_col  - y-axis variable name (e.g. "val", "adtime", "rate", "proppos")
#   qgrid  - numeric vector of query points on the x_col axis
#
# Returns a long tibble with one row per (bootstrap, level, qpoint).
paired_diff_at_grid_generic <- function(bt, qgrid, x_col, y_col) {

  required_cols <- c("bootstrap", "model", x_col, y_col)
  missing_cols  <- setdiff(required_cols, names(bt))
  if (length(missing_cols) > 0)
    stop("paired_diff_at_grid_generic: missing columns: ",
         paste(missing_cols, collapse = ", "))

  curves <- bt %>%
    select(bootstrap, model, all_of(c(x_col, y_col))) %>%
    arrange(bootstrap, model, .data[[x_col]])

  per_replicate <- curves %>%
    group_by(bootstrap, model) %>%
    summarise(
      grid_x = list(qgrid),
      grid_y = list(interp_safe(.data[[x_col]], .data[[y_col]], qgrid)),
      .groups = "drop"
    ) %>%
    unnest(c(grid_x, grid_y)) %>%
    rename(qpoint = grid_x, value = grid_y)

  pooled <- per_replicate %>%
    filter(model == "pooled") %>%
    select(bootstrap, qpoint, y_pooled = value)

  stratified <- per_replicate %>%
    filter(model != "pooled") %>%
    rename(level = model, y_strat = value)

  inner_join(stratified, pooled, by = c("bootstrap", "qpoint")) %>%
    mutate(diff = y_strat - y_pooled) %>%
    select(bootstrap, level, qpoint, y_pooled, y_strat, diff)
}

# Single-run paired diff: same idea as the bootstrap version above but
# with no `bootstrap` column. We grab the pooled curve and each stratum
# level's curve from the single-run output, interpolate onto qgrid,
# subtract. Returns one row per (level, qpoint).
paired_diff_at_grid_single <- function(ss, qgrid, x_col, y_col) {
  if (is.null(ss) || nrow(ss) == 0) return(NULL)
  required_cols <- c("model", x_col, y_col)
  missing_cols  <- setdiff(required_cols, names(ss))
  if (length(missing_cols) > 0) {
    message("    single-run table missing columns ",
            paste(missing_cols, collapse = ", "), "; skipping single-run diff.")
    return(NULL)
  }

  pooled <- ss %>%
    filter(model == "pooled") %>%
    arrange(.data[[x_col]])
  if (nrow(pooled) < 2) {
    message("    single-run pooled curve has < 2 points; skipping single-run diff.")
    return(NULL)
  }
  pooled_y <- interp_safe(pooled[[x_col]], pooled[[y_col]], qgrid)

  strat_levels <- setdiff(unique(ss$model), "pooled")
  if (length(strat_levels) == 0) return(NULL)

  map_dfr(strat_levels, function(lv) {
    sub <- ss %>%
      filter(model == lv) %>%
      arrange(.data[[x_col]])
    if (nrow(sub) < 2)
      return(tibble(level = lv, qpoint = qgrid,
                    y_pooled_single = pooled_y,
                    y_strat_single  = NA_real_,
                    diff_single     = NA_real_))
    sy <- interp_safe(sub[[x_col]], sub[[y_col]], qgrid)
    tibble(level = lv, qpoint = qgrid,
           y_pooled_single = pooled_y,
           y_strat_single  = sy,
           diff_single     = sy - pooled_y)
  })
}

# Aggregate per-replicate paired differences across replicates, per level
# and qpoint. Coverage is the fraction of replicates with a non-NA diff
# at each qpoint; values where coverage < min_coverage are masked to NA.
# `y_pooled_col`/`y_strat_col` accept renamed columns so this function
# can be reused across analyses.
aggregate_paired_diff <- function(pd, min_cov = min_coverage) {
  pd %>%
    group_by(level, qpoint) %>%
    summarise(
      n_rep_total   = n(),
      n_rep_paired  = sum(!is.na(diff)),
      coverage      = n_rep_paired / n_rep_total,
      median_diff   = median(diff, na.rm = TRUE),
      mean_diff     = mean(diff,   na.rm = TRUE),
      lower_diff    = quantile(diff, 0.025, na.rm = TRUE),
      upper_diff    = quantile(diff, 0.975, na.rm = TRUE),
      median_pooled = median(y_pooled, na.rm = TRUE),
      median_strat  = median(y_strat,  na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      across(c(median_diff, mean_diff, lower_diff, upper_diff,
               median_pooled, median_strat),
             ~ if_else(coverage < min_cov, NA_real_, .x)),
      sig = !is.na(lower_diff) & !is.na(upper_diff) &
            (lower_diff > 0 | upper_diff < 0)
    )
}

# Merge bootstrap aggregate (with CI) and the single-run point estimate.
# Adds a `diff_single` column to the aggregate; if no single-run table
# is supplied or the join is empty, the column is filled with NA.
#
# WHEN `mask_to_single_run = TRUE` (the default):
# every bootstrap-derived column (median_diff, mean_diff, lower_diff,
# upper_diff, sig, median_pooled, median_strat) is set to NA at any
# grid point where the single-run paired difference is NA. This
# enforces the rule "the difference curve for a stratum cannot extend
# further on the x-axis than the single-run modelled curve allows."
#
# Why: SILA's single-run fit uses the full sample; a typical bootstrap
# replicate uses only ~63% of subjects (the rest being duplicates of
# the resampled ones). The single-run is therefore the wider footprint
# of where the model is reasonably supported. A small minority of
# bootstrap replicates can sometimes push beyond the single-run range
# (a resample happens to over-include high-value subjects, so the
# integrated curve extends further). Those replicates are exactly the
# unreliable ones, and they produce wildly different paired-diff
# values that swing the percentile CI by a factor of ~2 at the
# extrapolated qpoints while the single-run paired diff at that same
# qpoint is NA.
#
# Without this mask, the user observed an interpolated CL=170 row in
# the WISC tracer/cohort difference CSV showing a ~17 yr point
# estimate AND a 95% CI when the single-run WISC stratified value-vs
# -time curve only reaches ~150 CL and would show a ~7-8 yr difference
# at the maximum modelled CL.
attach_single_estimate <- function(agg, sd, mask_to_single_run = TRUE) {
  if (is.null(sd) || nrow(sd) == 0) {
    # No single-run table available - there's nothing to mask AGAINST,
    # so emit the bootstrap aggregate verbatim with NA placeholders
    # for the single-run columns and skip the mask entirely. The
    # bootstrap coverage threshold in aggregate_paired_diff remains
    # the only safeguard in this fall-through case.
    return(agg %>% mutate(diff_single     = NA_real_,
                          y_pooled_single = NA_real_,
                          y_strat_single  = NA_real_))
  }
  joined <- agg %>%
    left_join(sd %>% select(level, qpoint,
                            diff_single, y_pooled_single, y_strat_single),
              by = c("level", "qpoint"))

  if (!mask_to_single_run) return(joined)

  # Mask rows where single-run failed to reach. diff_single is NA iff
  # EITHER y_pooled_single OR y_strat_single is NA (interp_safe with
  # rule = 1 returns NA outside the modelled range), so a single NA
  # check is sufficient.
  n_masked <- sum(is.na(joined$diff_single) &
                  !is.na(joined$median_diff))
  if (n_masked > 0) {
    message(sprintf(
      "    single-run range mask: dropped %d / %d grid-level rows where bootstrap had data but single-run did not",
      n_masked, nrow(joined)))
  }

  joined %>%
    mutate(
      mask          = is.na(diff_single),
      median_diff   = if_else(mask, NA_real_, median_diff),
      mean_diff     = if_else(mask, NA_real_, mean_diff),
      lower_diff    = if_else(mask, NA_real_, lower_diff),
      upper_diff    = if_else(mask, NA_real_, upper_diff),
      median_pooled = if_else(mask, NA_real_, median_pooled),
      median_strat  = if_else(mask, NA_real_, median_strat),
      sig           = if_else(mask, NA,       sig)
    ) %>%
    select(-mask)
}

# Plot the aggregated diff curve with shaded 95% interval, central line
# from the single-run point estimate (falls back to bootstrap median if
# single-run is missing).
plot_diff_curve <- function(agg, strata_tag, title,
                            x_label, y_label, ref_x = NULL,
                            n_by_level = NULL,
                            x_lim = NULL,
                            y_lim = NULL) {
  d <- agg %>% filter(!is.na(lower_diff) | !is.na(upper_diff) |
                      !is.na(median_diff) | !is.na(diff_single))
  if (nrow(d) == 0) return(NULL)

  # Pick the central line: prefer single-run point estimate if present
  # at this qpoint, otherwise fall back to the bootstrap median. Storing
  # this as a separate column keeps the original median_diff intact in
  # the CSV outputs (so downstream users can still see what the
  # bootstrap median was at each qpoint, even when the plot used the
  # single-run line as the central trace).
  d <- d %>%
    mutate(central = if_else(!is.na(diff_single), diff_single, median_diff))

  # Preserve factor ordering set by relabel_stratum() upstream.
  if (is.factor(d$level)) {
    levels_present <- intersect(levels(d$level),
                                unique(as.character(d$level)))
  } else {
    levels_present <- sort(unique(as.character(d$level)))
  }
  pal <- resolve_palette(strata_tag, levels_present)

  # Build legend labels: "<level>" or "<level> (n=NN)" if n_by_level
  # provided.
  legend_labels <- levels_present
  if (!is.null(n_by_level) && nrow(n_by_level) > 0) {
    n_lookup <- setNames(n_by_level$n,
                         as.character(n_by_level$stratum))
    legend_labels <- vapply(levels_present, function(lv) {
      if (lv %in% names(n_lookup) && !is.na(n_lookup[lv]))
        sprintf("%s (A+ n=%d)", lv, unname(n_lookup[lv]))
      else lv
    }, character(1))
  }

  # "Significant" points: bootstrap CI excludes zero. This matches what
  # the `sig` column in the output CSV records, so the plot and CSV
  # agree. We additionally require a non-NA central value at that point
  # so a significant point always has a visible line going through it.
  d_sig <- d %>%
    filter(!is.na(sig), sig, !is.na(central))

  p <- ggplot(d, aes(x = qpoint, y = central,
                     colour = level, fill = level, group = level)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30") +
    geom_ribbon(data = d %>% filter(!is.na(lower_diff), !is.na(upper_diff)),
                aes(ymin = lower_diff, ymax = upper_diff),
                alpha = 0.18, colour = NA) +
    geom_line(data = d %>% filter(!is.na(central)),
              linewidth = 0.9) +
    geom_point(data = d_sig, size = 1.8) +
    coord_cartesian(xlim = x_lim, ylim = y_lim) +
    labs(title  = title,
         x      = x_label,
         y      = y_label,
         colour = "Stratum level",
         fill   = "Stratum level") +
    theme_bw(base_size = 11) +
    theme(
      legend.position         = "inside",
      legend.position.inside  = c(0.02, 0.02),
      legend.justification    = c("left", "bottom"),
      legend.background       = element_rect(fill = alpha("white", 0.75),
                                             colour = "grey75",
                                             linewidth = 0.3),
      legend.key.size         = unit(0.4, "cm"),
      legend.text             = element_text(size = 9),
      legend.title            = element_text(size = 9),
      legend.margin           = margin(2, 4, 2, 4),
      axis.text               = element_text(size = 13),
      axis.title              = element_text(size = 12),
      plot.title              = element_text(face = "bold")
    )
  if (!is.null(ref_x))
    p <- p + geom_vline(xintercept = ref_x, linetype = "dotted",
                        colour = "grey45", linewidth = 0.4)
  if (!is.null(pal)) {
    p <- p +
      scale_colour_manual(values = pal,
                          breaks = levels_present,
                          labels = legend_labels) +
      scale_fill_manual(values = pal,
                        breaks = levels_present,
                        labels = legend_labels)
  } else {
    p <- p +
      scale_colour_discrete(breaks = levels_present, labels = legend_labels) +
      scale_fill_discrete(  breaks = levels_present, labels = legend_labels)
  }
  p
}

# =============================================================================
# 2.  MAIN LOOP
# =============================================================================

# ---- Derive A+ status at the alignment (= most recent) scan per
#      (proc, subject) from the demographics CSV. Used inside the loop
#      to count A+ subjects per stratum for the legend annotations.
cat(sprintf("Reading demographics CSV for A+ status derivation:\n  %s\n",
            demog_file))
if (!file.exists(demog_file))
  stop("demog_file not found: ", demog_file)
demog <- read_csv(demog_file, show_col_types = FALSE) %>%
  rename(age = pet_age, val = cl) %>%
  filter(drop_flag==0)

alignment_status <- demog %>%
  group_by(proc, subid) %>%
  slice_max(age, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(
    proc,
    subid,
    align_val     = val,
    apos_at_align = val >= pos_threshold
  )

n_apos_check <- sum(alignment_status$apos_at_align, na.rm = TRUE)
cat(sprintf("  total A+ subjects across all processing methods: %d\n",
            n_apos_check))

# Cross-comparison rollups (one per analysis).
all_agg <- list(
  tsila_adtime = list(),  # A1: tsila val vs adtime
  tsila_value  = list(),  # A2: tsila adtime vs val
  tdrs_rate    = list(),  # B1: tdrs rate vs val
  tdrs_proppos = list()   # B2: tdrs proppos vs val
)

# Per-processing-pipeline panel collections (one list per analysis).
mk_panel_store <- function() setNames(vector("list", length(proc_tags)), proc_tags)
panels <- list(
  tsila_adtime = mk_panel_store(),
  tsila_value  = mk_panel_store(),
  tdrs_rate    = mk_panel_store(),
  tdrs_proppos = mk_panel_store()
)

# Per-analysis configuration. Each entry defines: which loader to use
# for the bootstrap and single-run inputs, what columns to interpolate
# on, what grid to use, and the labels/units for the output plots and
# CSVs.
analyses <- list(
  tsila_adtime = list(
    boot_loader   = load_boot_tsila,
    single_loader = load_single_tsila,
    preprocess    = function(df) df,        # no preprocess for tsila
    x_col   = "adtime",
    y_col   = "val",
    qgrid   = adtime_grid,
    csv     = "curve_diff_by_adtime.csv",
    png     = "diff_at_fixed_adtime.png",
    x_label = "Time from threshold (years)",
    y_label = "Centiloid difference (stratified - pooled)",
    units   = "Centiloid",
    ref_x   = 0,
    rollup  = "ALL_curve_diff_by_adtime.csv",
    axis_title    = "vs time from threshold",
    composite_png = "composite_%s_diff_vs_adtime.png"
  ),
  tsila_value = list(
    boot_loader   = load_boot_tsila,
    single_loader = load_single_tsila,
    preprocess    = function(df) df,
    x_col   = "val",
    y_col   = "adtime",
    qgrid   = value_grid,
    csv     = "curve_diff_by_value.csv",
    png     = "diff_at_fixed_value.png",
    x_label = "Centiloid value",
    y_label = "Time-from-threshold difference (stratified - pooled, years)",
    units   = "years",
    ref_x   = pos_threshold,
    rollup  = "ALL_curve_diff_by_value.csv",
    axis_title    = "vs Centiloid value",
    composite_png = "composite_%s_diff_vs_value.png"
  ),
  tdrs_rate = list(
    boot_loader   = load_boot_tdrs,
    single_loader = load_single_tdrs,
    preprocess    = function(df) df,        # rate is already a column
    x_col   = "val",
    y_col   = "rate",
    qgrid   = value_grid,
    csv     = "tdrs_diff_rate_by_value.csv",
    png     = "tdrs_rate_diff_at_fixed_value.png",
    x_label = "Centiloid value",
    y_label = "Annual rate difference (stratified - pooled, CL/yr)",
    units   = "CL/yr",
    ref_x   = pos_threshold,
    rollup  = "ALL_tdrs_diff_rate_by_value.csv",
    axis_title    = "vs Centiloid value  (rate)",
    composite_png = "composite_%s_tdrs_rate_diff_vs_value.png"
  ),
  tdrs_proppos = list(
    boot_loader   = load_boot_tdrs,
    single_loader = load_single_tdrs,
    preprocess    = add_proppos,            # build proppos col + tot filter
    x_col   = "val",
    y_col   = "proppos",
    qgrid   = value_grid,
    csv     = "tdrs_diff_proppos_by_value.csv",
    png     = "tdrs_proppos_diff_at_fixed_value.png",
    x_label = "Centiloid value",
    y_label = "Proportion-positive difference (stratified - pooled)",
    units   = "proportion",
    ref_x   = pos_threshold,
    rollup  = "ALL_tdrs_diff_proppos_by_value.csv",
    axis_title    = "vs Centiloid value  (proportion positive)",
    composite_png = "composite_%s_tdrs_proppos_diff_vs_value.png"
  )
)

#fixed axis
FIXED_Y_LIMITS <- list(
  Centiloid  = c(-40, 40),
  years      = c(-10, 10),
  `CL/yr`    = c(-15, 15),
  proportion = c(-0.4, 0.4)
)

# Runs one analysis on one (proc, strata) combination. Loads, computes
# bootstrap diffs, computes single-run diffs (if available), aggregates,
# joins, writes CSV, builds plot. Returns the plot object (or NULL).
run_one_analysis <- function(an, pt, st, label, comp_dir, n_by_level) {
  bt_raw <- an$boot_loader(pt, st)
  if (is.null(bt_raw) || nrow(bt_raw) == 0) {
    message("    skipping ", label, ": no bootstrap data.")
    return(list(plot = NULL, agg = NULL))
  }

  bt <- an$preprocess(bt_raw)
  if (is.null(bt) || nrow(bt) == 0) {
    message("    skipping ", label, ": preprocess returned empty table.")
    return(list(plot = NULL, agg = NULL))
  }

  models <- unique(bt$model)
  if (!"pooled" %in% models) {
    message("    No 'pooled' rows in bootstrap data for ", label, "; skipping.")
    return(list(plot = NULL, agg = NULL))
  }

  # Bootstrap paired diffs + CI
  pd  <- paired_diff_at_grid_generic(bt, an$qgrid, an$x_col, an$y_col)
  agg <- aggregate_paired_diff(pd)

  # Single-run point estimate at the same grid points
  ss_raw <- an$single_loader(pt, st)
  ss     <- if (!is.null(ss_raw)) an$preprocess(ss_raw) else NULL
  sd     <- paired_diff_at_grid_single(ss, an$qgrid, an$x_col, an$y_col)
  agg    <- attach_single_estimate(agg, sd)

  # Tag for rollup + relabel levels for plotting
  agg <- agg %>%
    mutate(proc_tag = pt, strata_tag = st,
           proc_label   = proc_labels[[pt]],
           strata_label = strata_labels[[st]],
           query_axis   = an$x_col,
           level        = relabel_stratum(level, st))

  # Save per-comparison CSV
  write_csv(agg, file.path(comp_dir, an$csv))

  # Build plot
  plot_title <- sprintf("%s | stratified by %s",
                        proc_labels[[pt]], strata_labels[[st]])
  y_lim <- FIXED_Y_LIMITS[[an$units]]
  
  p <- plot_diff_curve(agg, st, plot_title,
                       x_label = an$x_label,
                       y_label = an$y_label,
                       ref_x   = an$ref_x,
                       n_by_level = n_by_level,
                       y_lim = y_lim)
  if (!is.null(p))
    ggsave(file.path(comp_dir, an$png),
           p, width = 8.5, height = 5.5, dpi = 200)

  list(plot = p, agg = agg)
}

for (pt in proc_tags) {
  for (st in strata_tags) {

    label <- sprintf("%s | %s", pt, st)
    cat(sprintf("\n--- %s ---\n", label))

    # ----- Per-stratum A+ subject counts (shared across all 4 analyses) ---
    # Joins the per-comparison diff_summary with the per-(proc, subject)
    # alignment status derived from the demographics CSV, then filters
    # to A+ subjects (alignment-scan CL >= 20). Used for legend
    # annotations only.
    fp_ds <- file.path(boot_dir,
        sprintf("%s_%s_studycomp_fulldata_paired_diff_summary.csv",
                pt, st))
    n_by_level <- if (file.exists(fp_ds)) {
      ds <- read_csv(fp_ds, show_col_types = FALSE, progress = FALSE)
      align_proc <- alignment_status %>%
        filter(proc == proc_labels[[pt]]) %>%
        select(-proc)
      ds %>%
        filter(!is.na(stratum)) %>%
        left_join(align_proc, by = c("orig_subid" = "subid")) %>%
        filter(!is.na(apos_at_align), apos_at_align) %>%
        group_by(stratum) %>%
        summarise(n = n(), .groups = "drop")
    } else {
      tibble(stratum = character(), n = integer())
    }
    if (nrow(n_by_level) > 0) {
      n_by_level <- n_by_level %>%
        mutate(stratum = relabel_stratum(stratum, st))
      cat("  A+ n by level:\n")
      print(n_by_level)
    } else {
      message("  Warning: no A+ counts produced for ", label,
              " - legend will lack n annotations.")
    }

    comp_dir <- file.path(out_dir, sprintf("%s_%s", pt, st))
    dir.create(comp_dir, showWarnings = FALSE, recursive = TRUE)

    # ----- Run all four analyses on this combination ----------------------
    for (an_name in names(analyses)) {
      an <- analyses[[an_name]]
      res <- run_one_analysis(an, pt, st,
                              label = sprintf("%s | %s", label, an_name),
                              comp_dir = comp_dir,
                              n_by_level = n_by_level)
      if (!is.null(res$agg))
        all_agg[[an_name]][[label]] <- res$agg
      if (!is.null(res$plot))
        panels[[an_name]][[pt]][[st]] <- res$plot +
          ggtitle(strata_labels[[st]])
    }

    cat(sprintf("  wrote: %s\n", comp_dir))
  }
}

# =============================================================================
# 2b. CROSS-PIPELINE COMPOSITES  (one figure per analysis, 3 procs x 2 strata)
# =============================================================================
#
# Layout: 3 columns (proc: wc | wcwm | study) x 2 rows (stratifier:
# cohort top, tracer bottom). One composite per analysis (tsila_adtime,
# tsila_value, tdrs_rate, tdrs_proppos) lets you compare how cohort and
# tracer divergence behaves across the three processing pipelines in a
# single figure. The drill-down per-(proc, strata) PNGs and CSVs from
# the main loop above remain available for detail.

composite_dir <- file.path(out_dir, "composites_by_analysis")
dir.create(composite_dir, showWarnings = FALSE, recursive = TRUE)

# Output filename per analysis. Each composite is one PNG covering all
# procs and both stratifiers, so the proc no longer features in the
# filename (the per-analysis stem is enough).
analysis_composite_pngs <- c(
  tsila_adtime = "composite_diff_vs_adtime_proc_by_strata.png",
  tsila_value  = "composite_diff_vs_value_proc_by_strata.png",
  tdrs_rate    = "composite_tdrs_rate_diff_proc_by_strata.png",
  tdrs_proppos = "composite_tdrs_proppos_diff_proc_by_strata.png"
)

build_composite <- function(panel_grid, axis_title) {
  # panel_grid is a nested list keyed [[proc]][[strata]]. Flatten into
  # row-major order: cohort row first (all procs), then tracer row,
  # using the global proc_tags / strata_tags ordering. Cells missing
  # because of a load failure are simply omitted - the resulting grid
  # may have a gap, but won't crash.
  ordered_cells <- list()
  for (st in strata_tags) {
    for (pt in proc_tags) {
      pn <- panel_grid[[pt]][[st]]
      if (is.null(pn)) next
      cell_title <- sprintf("%s - %s",
                            strata_labels[[st]], proc_labels[[pt]])
      ordered_cells[[sprintf("%s_%s", st, pt)]] <-
        pn + ggtitle(cell_title)
    }
  }
  if (length(ordered_cells) == 0) return(NULL)

  wrap_plots(ordered_cells, ncol = 3) #+
    #plot_annotation(
    #  title = sprintf("paired (stratified - pooled) curve difference  -  %s",
    #                  axis_title),
    #  theme = theme(plot.title = element_text(face = "bold", size = 14))
    #)
}

for (an_name in names(analyses)) {
  an   <- analyses[[an_name]]
  comp <- build_composite(panels[[an_name]], an$axis_title)
  if (is.null(comp)) {
    message(sprintf("No panels for analysis '%s' - skipping composite.", an_name))
    next
  }
  out_file <- file.path(composite_dir, analysis_composite_pngs[[an_name]])
  ggsave(out_file, comp, width = 18, height = 10, dpi = 200)
  cat(sprintf("wrote composite for analysis %s -> %s\n",
              an_name, basename(out_file)))
}

# =============================================================================
# 3.  CROSS-COMPARISON ROLLUP
# =============================================================================

for (an_name in names(analyses)) {
  an <- analyses[[an_name]]
  rollup <- bind_rows(all_agg[[an_name]])
  if (nrow(rollup) == 0) next
  write_csv(rollup, file.path(out_dir, an$rollup))
}

# Compact summary at clinically meaningful query points:
#   - At threshold (adtime = 0 yr) for the tsila adtime-axis analysis
#   - At Centiloid 20 and 40 for the three val-axis analyses
#
# Each subsection is wrapped in a small helper that returns an empty
# tibble with the right column shape if the underlying rollup is empty,
# so bind_rows() doesn't trip on missing columns when an analysis
# produced zero successful runs.
empty_key_row <- function() {
  tibble(proc_label   = character(),
         strata_label = character(),
         level        = character(),
         analysis     = character(),
         query        = character(),
         median_diff  = numeric(),
         lower_diff   = numeric(),
         upper_diff   = numeric(),
         diff_single  = numeric(),
         coverage     = numeric(),
         units        = character())
}
build_key_block <- function(rollup_list, qpoints, analysis_label,
                            query_fn, units_label) {
  rolled <- bind_rows(rollup_list)
  if (nrow(rolled) == 0) return(empty_key_row())
  rolled %>%
    filter(qpoint %in% qpoints) %>%
    mutate(query = query_fn(qpoint)) %>%
    transmute(proc_label,
              strata_label,
              level       = as.character(level),
              analysis    = analysis_label,
              query,
              median_diff, lower_diff, upper_diff, diff_single, coverage,
              units = units_label)
}

key_summary <- bind_rows(
  build_key_block(all_agg$tsila_adtime, 0,
                  "tsila val vs adtime",
                  function(q) rep("adtime = 0 yr", length(q)),
                  "Centiloid"),
  build_key_block(all_agg$tsila_value, c(20, 40),
                  "tsila adtime vs val",
                  function(q) sprintf("val = %g CL", q),
                  "years"),
  build_key_block(all_agg$tdrs_rate, c(20, 40),
                  "tdrs rate vs val",
                  function(q) sprintf("val = %g CL", q),
                  "CL/yr"),
  build_key_block(all_agg$tdrs_proppos, c(20, 40),
                  "tdrs proppos vs val",
                  function(q) sprintf("val = %g CL", q),
                  "proportion")
) %>% arrange(proc_label, strata_label, level, analysis, query)

write_csv(key_summary,
          file.path(out_dir, "KEY_curve_diff_summary.csv"))

cat("\nAll done. Outputs in:\n  ", out_dir, "\n")
