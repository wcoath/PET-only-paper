###############################################################################
# analyse_strata_paired_bootstrap_cohort_tracer.R
#
# Reads the per-job outputs of sila_studycomp_strata_paired_bootstrap.m
# (paired pooled-vs-stratified SILA bootstrap) for the COHORT and TRACER
# stratifiers only, and produces:
#
#   (1) Tidy per-participant summary tables joined to original demographics +
#       A+ status at the alignment scan (the most recent scan per participant,
#       since the MATLAB function was run with align_event = 'last').
#   (2) Per-comparison ("comparison" = one processing pipeline x one
#       stratifying variable) summary statistics, stratified by A+ status.
#   (3) Plots: per-participant paired-difference forest plot, distribution of
#       paired differences across all participants, mean-pooled vs mean-strat
#       scatter, and percent-materially-different bar charts.
#
# Cross-pipeline composites are arranged as 3 (proc cols) x 2 (strata
# rows: cohort on top, tracer on bottom), mirroring the layout used by
# plot_tsila_tdrs_replicate_curves_studycomp_cohort_tracer.R and
# analyse_curve_differences_cohort_tracer.R so the manuscript figures
# read consistently across all three analyses.
#
# OUTLIERS: participants whose estimated onset age (pooled or stratified)
# falls outside ONSET_REALISTIC_RANGE or whose
# absolute paired diff exceeds DIFF_OUTLIER_THRESHOLD years are flagged
# via flag_outliers() at load time and excluded from every plot. The
# enriched per-participant CSV still contains every participant so the
# exclusion is auditable.
#
# SCALES: per-comparison PNGs use scales derived from the local
# non-outlier data. Composite panels share GLOBAL scales computed
# across all six cells (and across all comparisons in all_ds_list)
# from non-outlier A+ participants, so the six panels of a composite are
# directly comparable. Scales are driven by the single-run point
# estimate where available (the most stable axis driver) and fall
# back to median estimates when single-run data is missing.
#
# All summaries and plots are computed and rendered separately for A+ and
# A- participants (definition: max observed value across all scans, taken to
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
  library(patchwork)
  # ggrepel is used by the extreme-replicate curve diagnostic to keep
  # subject-ID labels from overlapping. Loaded quietly here so the
  # diagnostic doesn't have to requireNamespace() in the hot loop; if
  # ggrepel is missing the curve plot falls back to plain geom_text.
  if (requireNamespace("ggrepel", quietly = TRUE)) library(ggrepel)
})

# =============================================================================
# 0.  CONFIGURATION
# =============================================================================

# Directory containing the per-job CSV outputs from the MATLAB runner.
# Adjust if your output_dir in MATLAB differs.
boot_dir <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/stratified_paired_bootstrap_cohort_tracer_trunc"

# Original demographics CSV - the same file the MATLAB runner reads.
demog_file <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_studycomparison_demog.csv"

# Where to write plots and summary CSVs from this R analysis.
out_dir <- file.path(boot_dir, "R_analysis", "eaoa_differences")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Threshold for A+ status (matches MATLAB cp = 20).
pos_threshold <- 20

# Filename conventions in boot_dir (mirrors the MATLAB stem):
#   <proc_tag>_<strata_tag>_studycomp_fulldata_paired_diff_summary.csv
#   <proc_tag>_<strata_tag>_studycomp_fulldata_paired_boot_diffs.csv
#   <proc_tag>_<strata_tag>_studycomp_fulldata_paired_boot_onsets.csv
# These vectors define which combinations to look for.
proc_tags    <- c("study", "wc", "wcwm")
proc_labels  <- c(study = "Study-specific", wc = "TEMPOS-WC", wcwm = "TEMPOS-COMP")

# Suffix between <strata_tag> and "_single_onsets.csv" for the
# single-pass (full-sample) output. Empty string means files are
# named "<proc>_<strata>_single_onsets.csv"; if your single-pass
# wrapper writes a longer stem (e.g. matching the bootstrap stem so
# nothing overwrites) put the matching middle here. For the
# studycomp wrapper the single-pass output is
# "<proc>_<strata>_studycomp_fulldata_single_onsets.csv" so the
# suffix is "_studycomp_fulldata". Leave as "" if no single-pass
# output exists - the 'single' metric will then be skipped per
# comparison with a message.
single_stem_suffix <- "_studycomp_fulldata"

strata_tags <- c("cohort", "tracer")
strata_labels <- c(cohort = "Cohort",
                   tracer = "Tracer")

# ---- Okabe-Ito colourblind-friendly palette --------------------------------
# Matches the cohort / tracer palette in
# SILA_tsila_trajectory_pointrange_all_PETonly_studycomp_cb_bands_tbl.R, so
# figures across the project are visually consistent. The cohort_tracer
# variant of this pipeline only uses cohort and tracer, so the other
# stratifiers' palettes are dropped.
#   black  #000000 | orange       #E69F00 | sky blue        #56B4E9
#   green  #009E73 | yellow       #F0E442 | blue            #0072B2
#   verm.  #D55E00 | reddish-pur. #CC79A7
# Okabe-Ito palette mappings (same as analyse_strata_paired_bootstrap.R)
COHORT_COLS <- c(ADNI   = "#0072B2", OASIS  = "#D55E00", WISC   = "#009E73")
TRACER_COLS <- c(FBP = "#CC79A7", PIB = "#E69F00", FBB = "#56B4E9")

# Map strata_tag -> colour palette for plotting.
STRATA_PALETTES <- list(cohort = COHORT_COLS,
                        tracer = TRACER_COLS)

# Cohort and tracer raw strings come from MATLAB as uppercase
# abbreviations (ADNI / OASIS / WISC / FBP / PIB / FBB) so no
# case-fixing is needed; pass-through via factor() with no `levels=`
# arg gives stable alphabetical ordering, which matches the palette
# name order above for both stratifiers.
#
# Kept identical to the equivalent helper in
# analyse_curve_differences_cohort_tracer.R so the two analyses'
# figures share colour and label conventions.
relabel_stratum <- function(x, strata_tag) {
  factor(as.character(x))
}

# ---- Outlier handling for plots --------------------------------------------
# A participant is flagged as an outlier if EITHER:
#   * its estimated onset age (pooled OR stratified) falls outside the
#     ONSET_REALISTIC_RANGE (default 25..110 years), or
#   * the absolute paired difference |strat - pooled| exceeds
#     DIFF_OUTLIER_THRESHOLD years.
# These criteria are applied to the SINGLE-RUN point estimate where
# available; if no single-run output exists for a comparison we fall
# back to the bootstrap median (estaget0 median across replicates).
# Falling back to the mean is undesirable because the mean is sensitive
# to extrapolation-driven replicate tails - the same thing the outlier
# screen is meant to catch.
#
# Outlier rows are NOT removed from ds (so per-comparison summary CSVs
# still see every participant) - they're flagged via an is_outlier column,
# and per-plot helpers drop is_outlier == TRUE rows when building
# their geoms. Each plot's subtitle annotates the count.
#
# Per-comparison plots use the local non-outlier range to set their
# scale; composite plots use the GLOBAL non-outlier range across all
# six cells of the composite so panels are directly comparable.
ONSET_REALISTIC_RANGE <- c(0, 150)
DIFF_OUTLIER_THRESHOLD <- 40

# =============================================================================
# 1.  LOAD ORIGINAL DATA AND DERIVE A+ STATUS AT ALIGNMENT SCAN
# =============================================================================

cat("Reading original demographics CSV...\n")
demog <- read_csv(demog_file, show_col_types = FALSE) %>%
  rename(age = pet_age, val = cl) %>%
  filter(drop_flag==0)

# The MATLAB runner used align_event = 'last', so each participant was aligned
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

# Intersection A+ set: participants who are A+ at last scan under EVERY
# processing pipeline. This is the "common cohort" used by the
# all-procs-intersect variant of the paired-inference test, so the
# three procs are compared on the same fixed set of participants (any
# remaining differences between procs are then attributable to the
# model, not to which participants survived the A+ filter).
#
# A participant qualifies iff:
#   - they appear in alignment_status under EVERY proc (no missing
#     rows for any pipeline), AND
#   - apos_at_align is TRUE under every proc
n_procs_total <- n_distinct(alignment_status$proc)
apos_in_all_procs_ids <- alignment_status %>%
  group_by(subid) %>%
  summarise(
    n_procs_present = n_distinct(proc),
    n_procs_apos    = sum(apos_at_align %in% TRUE),
    .groups         = "drop"
  ) %>%
  filter(n_procs_present == n_procs_total,
         n_procs_apos    == n_procs_total) %>%
  pull(subid)
cat(sprintf("A+ intersection set: %d participants A+ under all %d procs.\n",
            length(apos_in_all_procs_ids), n_procs_total))

# participant-level demographics (assumed constant within a participant within a
# processing pipeline). Pulling cohort / tracer here lets us enrich the
# per-participant results without rejoining repeatedly; the other stratifiers
# are not used in the cohort_tracer variant so we don't extract them.
subj_demog <- demog %>%
  group_by(proc, subid) %>%
  summarise(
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
  # "attempt to select more than one element in vectorIndex". The same
  # trap can fire when a helper called downstream (e.g. relabel_stratum())
  # dispatches on the value with `if (strata_tag == ...)` - a length->1
  # condition triggers the if-error. To avoid that, we keep the raw
  # scalar values in `_val` aliases and pass them to anything that needs
  # a scalar argument.
  proc_label_val   <- unname(proc_labels[[proc_tag]])
  strata_label_val <- unname(strata_labels[[strata_tag]])
  proc_tag_val     <- proc_tag        # preserved scalar for use inside mutate()
  strata_tag_val   <- strata_tag      # preserved scalar for use inside mutate()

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
      # Relabel stratum to canonical display strings + factor ordering
      # ("carrier"/"noncarrier" -> "Carrier"/"Non-carrier" with
      # Non-carrier first; "low"/"mid"/"high" -> "Low"/"Mid"/"High" in
      # ordinal order; Q1..Q4 ordered). Done once at load so plot
      # helpers and CSV exports all share the same labels. Use the
      # scalar `_val` alias (not `strata_tag`) since the earlier mutate
      # rebound `strata_tag` to a column.
      stratum = relabel_stratum(stratum, strata_tag_val),
      apos_label = factor(
        ifelse(is.na(apos_at_align), NA,
               ifelse(apos_at_align, "A+", "A-")),
        levels = c("A-", "A+")
      ),
      # Boolean flag for the intersection set: TRUE iff this participant
      # is A+ at last scan under EVERY processing pipeline. Used by
      # the all-procs variant of the paired-inference test so the
      # three procs are compared on a fixed common participant set.
      apos_in_all_procs = orig_subid %in% apos_in_all_procs_ids
    )

  bd <- if (file.exists(fp_diffs)) {
    read_csv(fp_diffs, show_col_types = FALSE) %>%
      mutate(proc_tag = proc_tag_val, strata_tag = strata_tag_val,
             stratum  = relabel_stratum(stratum, strata_tag_val)) %>%
      left_join(align_status_proc, by = c("orig_subid" = "subid")) %>%
      mutate(
        apos_label = factor(
          ifelse(is.na(apos_at_align), NA,
                 ifelse(apos_at_align, "A+", "A-")),
          levels = c("A-", "A+")
        ),
        apos_in_all_procs = orig_subid %in% apos_in_all_procs_ids
      )
  } else NULL

  bo <- if (file.exists(fp_onsets)) {
    read_csv(fp_onsets, show_col_types = FALSE) %>%
      mutate(proc_tag = proc_tag, strata_tag = strata_tag)
  } else NULL

  # ---- Single-run (full-sample) point estimates -----------------------------
  # Optional companion table written by sila_studycomp_strata_paired_single.m.
  # Provides per-participant estaget0_pooled / estaget0_strat / diff on the
  # actual data (no bootstrap), which we attach to the diff_summary as
  # estaget0_pooled_single / estaget0_strat_single / diff_single so the
  # plot loop can pick those columns up as a third metric variant
  # ("single"). The bootstrap-derived materially_different flag is left
  # untouched - the single-run estimate is the POINT, the bootstrap CI
  # is still the uncertainty around it.
  #
  # File naming mirrors the bootstrap output, swapping "paired" for
  # "single". Missing file is a no-op: ds is returned without the
  # *_single columns, and the metric-variant loop will skip the
  # "single" variant for this comparison (with a message in plot_*).
  fp_single <- file.path(boot_dir,
    sprintf("%s_%s%s_single_onsets.csv",
            proc_tag, strata_tag, single_stem_suffix))
  if (file.exists(fp_single)) {
    so <- read_csv(fp_single, show_col_types = FALSE) %>%
      select(orig_subid,
             estaget0_pooled_single = estaget0_pooled,
             estaget0_strat_single  = estaget0_strat,
             diff_single            = diff)
    ds <- ds %>% left_join(so, by = "orig_subid")
  } else {
    message(sprintf("  Single-run onsets not found (%s); 'single' metric will be skipped.",
                    basename(fp_single)))
    # Fill the columns with NA so downstream summary stats and plot
    # helpers can reference them uniformly regardless of whether the
    # single-run file existed; plots gated on is.finite() drop the
    # rows and helpers see "no data" rather than "no column".
    ds <- ds %>%
      mutate(estaget0_pooled_single = NA_real_,
             estaget0_strat_single  = NA_real_,
             diff_single            = NA_real_)
  }

  list(diff_summary = ds, boot_diffs = bd, boot_onsets = bo)
}

# Flag per-participant outliers using realistic-range and large-diff criteria.
# Adds (or overwrites) an is_outlier logical column on ds, and records
# in attributes(ds)$outlier_breakdown the reasons each participant failed
# (handy for diagnostics; not used by plot helpers).
#
# Outlier rule:
#   * estaget0 (pooled OR strat) outside ONSET_REALISTIC_RANGE; or
#   * |strat - pooled| > DIFF_OUTLIER_THRESHOLD years
# Single-run values are preferred (they're the cleanest point estimate).
# When a single-run value is missing for a row we fall back to the
# bootstrap median (median_pooled / median_strat) - more robust than the
# mean for this purpose since extrapolated replicates produce heavy
# tails. If neither is available the participant's outlier status is NA
# (i.e. drop_outliers() will leave them in the plot).
#
# Assumes the median_pooled / median_strat columns have already been
# computed and joined onto ds (we do this in the main loop after
# reading boot_diffs). If they're absent, the function still runs but
# every participant without a single-run value gets NA outlier status.
flag_outliers <- function(ds,
                          onset_range = ONSET_REALISTIC_RANGE,
                          diff_thresh = DIFF_OUTLIER_THRESHOLD) {

  # Pick the best per-participant pooled / strat / diff for the screen,
  # preferring single-run, falling back to median.
  pooled_for_check <- if ("estaget0_pooled_single" %in% names(ds))
    ds$estaget0_pooled_single else rep(NA_real_, nrow(ds))
  strat_for_check  <- if ("estaget0_strat_single"  %in% names(ds))
    ds$estaget0_strat_single  else rep(NA_real_, nrow(ds))
  diff_for_check   <- if ("diff_single"            %in% names(ds))
    ds$diff_single            else rep(NA_real_, nrow(ds))

  # Fall back to median where single-run is NA. Only fills NAs - any
  # participant that has a single-run value uses it.
  if ("median_pooled" %in% names(ds))
    pooled_for_check[is.na(pooled_for_check)] <-
      ds$median_pooled[is.na(pooled_for_check)]
  if ("median_strat" %in% names(ds))
    strat_for_check[is.na(strat_for_check)] <-
      ds$median_strat[is.na(strat_for_check)]
  if ("median_diff" %in% names(ds))
    diff_for_check[is.na(diff_for_check)] <-
      ds$median_diff[is.na(diff_for_check)]

  # Compute each criterion - NA-aware. A participant is_outlier == TRUE
  # only if at least one criterion fires. If ALL criteria are NA the
  # outlier flag is NA (participant lacks the data to be screened, so we
  # don't drop them).
  out_onset_pool <- pooled_for_check < onset_range[1] |
                    pooled_for_check > onset_range[2]
  out_onset_strat <- strat_for_check  < onset_range[1] |
                     strat_for_check  > onset_range[2]
  out_big_diff   <- abs(diff_for_check) > diff_thresh

  # OR with NA-handling: any TRUE -> TRUE; all NA -> NA; otherwise FALSE.
  combined <- mapply(function(a, b, c) {
    any_true <- isTRUE(a) || isTRUE(b) || isTRUE(c)
    all_na   <- is.na(a)  && is.na(b)  && is.na(c)
    if (any_true)  TRUE
    else if (all_na) NA
    else FALSE
  }, out_onset_pool, out_onset_strat, out_big_diff)

  ds$is_outlier <- combined

  # Attach per-reason counts for diagnostics.
  attr(ds, "outlier_breakdown") <- list(
    n_onset_pool  = sum(out_onset_pool,  na.rm = TRUE),
    n_onset_strat = sum(out_onset_strat, na.rm = TRUE),
    n_big_diff    = sum(out_big_diff,    na.rm = TRUE),
    n_total       = sum(combined,        na.rm = TRUE)
  )
  ds
}

# Helper: build a one-line subtitle annotation reporting outlier counts
# alongside any other status text. Returns "" if no outliers flagged
# (so plot subtitles stay short).
outlier_subtitle <- function(ds_filtered, ds_full) {
  n_excl <- sum(ds_full$is_outlier %in% TRUE) -
            sum(ds_filtered$is_outlier %in% TRUE)
  # ds_filtered has already had outliers AND any other plot-specific
  # filters applied; ds_full is the comparison-level dataset before
  # plot-specific filters. So n_excl is the count due to is_outlier
  # alone, regardless of other filters (apos, finiteness etc.).
  n_out <- sum(ds_full$is_outlier %in% TRUE, na.rm = TRUE)
  if (n_out == 0) return("")
  sprintf(" | %d outlier participant(s) hidden (onset outside [%d, %d] or |diff| > %d yr)",
          n_out, ONSET_REALISTIC_RANGE[1], ONSET_REALISTIC_RANGE[2],
          DIFF_OUTLIER_THRESHOLD)
}

# =============================================================================
# 3.  HELPER: PER-COMPARISON SUMMARY STATS, STRATIFIED BY A+ STATUS
# =============================================================================

# participant-level: across the diff_summary rows for this comparison, summarise
# the headline quantities by A+ status. mean_diff and CI width come from the
# per-participant MATLAB summary; this aggregates them across participants.
comparison_summary_stats <- function(ds) {
  ds %>%
    filter(!is.na(apos_label)) %>%
    group_by(proc_label, strata_label, apos_label) %>%
    summarise(
      n_participants        = n(),
      n_materially_diff = sum(materially_different, na.rm = TRUE),
      pct_materially    = 100 * n_materially_diff / n_participants,
      # Aggregates of the per-participant MEAN paired difference
      median_mean_diff  = median(mean_diff,    na.rm = TRUE),
      mean_mean_diff    = mean(mean_diff,      na.rm = TRUE),
      sd_mean_diff      = sd(mean_diff,        na.rm = TRUE),
      mean_abs_mean_diff = mean(abs(mean_diff), na.rm = TRUE),
      # Aggregates of the per-participant MEDIAN paired difference
      # (more robust to per-participant replicate tails)
      median_median_diff  = median(median_diff,    na.rm = TRUE),
      mean_median_diff    = mean(median_diff,      na.rm = TRUE),
      sd_median_diff      = sd(median_diff,        na.rm = TRUE),
      mean_abs_median_diff = mean(abs(median_diff), na.rm = TRUE),
      # Aggregates of the per-participant SINGLE-RUN paired difference
      # (point estimate from the full-sample fit, no resampling)
      median_diff_single  = median(diff_single,    na.rm = TRUE),
      mean_diff_single    = mean(diff_single,      na.rm = TRUE),
      sd_diff_single      = sd(diff_single,        na.rm = TRUE),
      mean_abs_diff_single = mean(abs(diff_single), na.rm = TRUE),
      n_diff_single_present = sum(!is.na(diff_single)),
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
      n_participants        = n(),
      n_materially_diff = sum(materially_different, na.rm = TRUE),
      pct_materially    = 100 * n_materially_diff / n_participants,
      # Aggregates of the per-participant MEAN paired difference
      median_mean_diff  = median(mean_diff,    na.rm = TRUE),
      mean_mean_diff    = mean(mean_diff,      na.rm = TRUE),
      sd_mean_diff      = sd(mean_diff,        na.rm = TRUE),
      mean_abs_mean_diff = mean(abs(mean_diff), na.rm = TRUE),
      # Aggregates of the per-participant MEDIAN paired difference
      median_median_diff  = median(median_diff,    na.rm = TRUE),
      mean_median_diff    = mean(median_diff,      na.rm = TRUE),
      sd_median_diff      = sd(median_diff,        na.rm = TRUE),
      mean_abs_median_diff = mean(abs(median_diff), na.rm = TRUE),
      # Aggregates of the per-participant SINGLE-RUN paired difference
      median_diff_single  = median(diff_single,    na.rm = TRUE),
      mean_diff_single    = mean(diff_single,      na.rm = TRUE),
      sd_diff_single      = sd(diff_single,        na.rm = TRUE),
      mean_abs_diff_single = mean(abs(diff_single), na.rm = TRUE),
      n_diff_single_present = sum(!is.na(diff_single)),
      # CI width and back-compat alias for previous column name
      median_ci_width   = median(diff_hi - diff_lo, na.rm = TRUE),
      mean_abs_diff     = mean(abs(mean_diff), na.rm = TRUE),  # back-compat
      .groups = "drop"
    ) %>%
    arrange(proc_label, strata_label, apos_label, stratum)
}

# =============================================================================
# 4.  HELPER: PLOTS FOR ONE COMPARISON  (A+ participants only)
# =============================================================================
# A- participants are excluded from all plots because the SILA model only
# produces interpretable onset estimates for participants who reached the
# positivity threshold. A- onset estimates are extrapolation-driven and
# their stratified-vs-pooled differences are not meaningful.
#
# Each plot helper accepts an optional `x_lim` / `y_lim` to override
# automatic scale computation. This is used by the composite-build pass
# at the bottom of the script to enforce a GLOBAL scale across the six
# panels of one composite (otherwise each panel's range is whatever its
# own non-outlier data happens to span, which makes side-by-side
# comparison hard). When x_lim / y_lim are NULL, the helper computes
# its scale locally from the non-outlier data it actually plots.

# Theme fragment placing the legend inside the panel area. Default
# anchor is the bottom-right corner of the plot; pass alternative
# coordinates if a plot's data crowds that area (e.g. density plots
# typically benefit from top-right). Coordinates are panel-relative
# (0=left/bottom, 1=right/top); justification picks which corner of
# the legend box the anchor refers to. ggplot2 3.5+ syntax.
inside_legend_theme <- function(pos = c(0.98, 0.02),
                                just = c("right", "bottom")) {
  theme(
    legend.position         = "inside",
    legend.position.inside  = pos,
    legend.justification    = just,
    legend.background       = element_rect(fill = alpha("white", 0.75),
                                           colour = "grey75",
                                           linewidth = 0.3),
    legend.key.size         = unit(0.4, "cm"),
    legend.text             = element_text(size = 9),
    legend.title            = element_text(size = 9),
    legend.margin           = margin(2, 4, 2, 4),
    legend.box              = "vertical",
    legend.spacing.y        = unit(0.1, "cm")
  )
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

plot_diff_density <- function(ds, title, strata_tag, metric = "mean",
                              x_lim = NULL) {
  d_all <- ds %>% filter(!is.na(apos_label), apos_label == "A+")
  if (nrow(d_all) == 0) return(NULL)

  diff_col <- metric_col(metric)
  if (!diff_col %in% names(d_all)) {
    message(sprintf("  plot_diff_density: column %s missing, skipping (%s).",
                    diff_col, metric))
    return(NULL)
  }
  d <- d_all %>%
    filter(!(is_outlier %in% TRUE)) %>%
    mutate(plot_diff = .data[[diff_col]]) %>%
    filter(is.finite(plot_diff))
  if (nrow(d) == 0) return(NULL)

  # Axis: use supplied global limits if provided (composite mode);
  # otherwise local data range from the non-outlier filtered data.
  if (is.null(x_lim)) x_lim <- range(d$plot_diff, na.rm = TRUE)
  n_outliers <- sum(d_all$is_outlier %in% TRUE)

  levels_present <- if (is.factor(d$stratum))
                      intersect(levels(d$stratum), unique(as.character(d$stratum)))
                    else sort(unique(as.character(d$stratum)))
  pal <- resolve_palette(strata_tag, levels_present)

  subtitle_str <- if (n_outliers > 0)
    sprintf("%d outlier participant(s) hidden", n_outliers)
  else NULL

  p <- ggplot(d, aes(x = plot_diff, fill = stratum, colour = stratum)) +
    geom_density(alpha = 0.30, linewidth = 0.6) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
    coord_cartesian(xlim = x_lim) +
    labs(
      title    = title,
      subtitle = subtitle_str,
      x        = sprintf("%s paired difference in EAOA (years)",
                         metric_axis_label(metric)),
      y        = "Density",
      fill     = "Stratum level",
      colour   = "Stratum level"
    ) +
    theme_bw(base_size = 11) +
    # Densities peak centrally; top-right corner has most whitespace.
    inside_legend_theme(pos = c(0.98, 0.98), just = c("right", "top")) +
    theme(plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9))

  if (!is.null(pal)) {
    p <- p +
      scale_fill_manual(  values = pal, breaks = levels_present) +
      scale_colour_manual(values = pal, breaks = levels_present)
  }
  p
}

# Count-scale companion to plot_diff_density. Same data, same axis,
# same outlier filtering, but uses geom_histogram with overlapping
# bars (position = "identity", alpha = 0.4) so absolute counts per
# stratum can be read directly. Densities normalise away the n
# difference between strata, which is sometimes exactly what you
# DON'T want when comparing, say, a stratum of 30 participants to a
# stratum of 800 - the histogram makes that imbalance visible.
plot_diff_histogram <- function(ds, title, strata_tag, metric = "single",
                                x_lim = NULL, bins = 40) {
  d_all <- ds %>% filter(!is.na(apos_label), apos_label == "A+")
  if (nrow(d_all) == 0) return(NULL)

  diff_col <- metric_col(metric)
  if (!diff_col %in% names(d_all)) {
    message(sprintf("  plot_diff_histogram: column %s missing, skipping (%s).",
                    diff_col, metric))
    return(NULL)
  }
  d <- d_all %>%
    filter(!(is_outlier %in% TRUE)) %>%
    mutate(plot_diff = .data[[diff_col]]) %>%
    filter(is.finite(plot_diff))
  if (nrow(d) == 0) return(NULL)

  # Axis: composite supplies global x_lim; local mode reads the
  # non-outlier data range.
  if (is.null(x_lim)) x_lim <- range(d$plot_diff, na.rm = TRUE)
  n_outliers <- sum(d_all$is_outlier %in% TRUE)

  levels_present <- if (is.factor(d$stratum))
                      intersect(levels(d$stratum), unique(as.character(d$stratum)))
                    else sort(unique(as.character(d$stratum)))
  pal <- resolve_palette(strata_tag, levels_present)

  subtitle_str <- if (n_outliers > 0)
    sprintf("%d outlier participant(s) hidden", n_outliers)
  else NULL

  # Bin breaks anchored to x_lim so per-comparison PNGs and
  # composite cells (which share the same global x_lim) get bins
  # of the same width. Without an explicit breaks vector ggplot
  # picks its own per panel and the cells of a composite end up
  # with subtly different bin widths, which makes side-by-side
  # comparison harder. seq(...) plus an extra step below ensures
  # the largest value still falls inside the rightmost bin.
  step <- diff(x_lim) / bins
  brks <- seq(x_lim[1], x_lim[2] + step, by = step)

  p <- ggplot(d, aes(x = plot_diff, fill = stratum, colour = stratum)) +
    geom_histogram(breaks = brks, position = "identity",
                   alpha = 0.40, linewidth = 0.25) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
    coord_cartesian(xlim = x_lim) +
    labs(
      title    = title,
      subtitle = subtitle_str,
      x        = sprintf("%s paired difference in EAOA (years)",
                         metric_axis_label(metric)),
      y        = "Count",
      fill     = "Stratum level",
      colour   = "Stratum level"
    ) +
    theme_bw(base_size = 11) +
    # Histograms also peak centrally so the top-right corner is the
    # least-cluttered place for the legend, matching plot_diff_density.
    inside_legend_theme(pos = c(0.98, 0.98), just = c("right", "top")) +
    theme(plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9))

  if (!is.null(pal)) {
    p <- p +
      scale_fill_manual(  values = pal, breaks = levels_present) +
      scale_colour_manual(values = pal, breaks = levels_present)
  }
  p
}

plot_mean_pooled_vs_strat <- function(ds, title, strata_tag, metric = "mean",
                                       x_lim = NULL, y_lim = NULL) {
  d_all <- ds %>% filter(!is.na(apos_label), apos_label == "A+")
  if (nrow(d_all) == 0) return(NULL)

  # Column names: mean_pooled/mean_strat exist in diff_summary; the
  # median equivalents are precomputed in the main loop from boot_diffs
  # and attached to ds as median_pooled / median_strat; the single-run
  # equivalents come from the single-pass output and are joined onto ds
  # in load_comparison() as estaget0_pooled_single / estaget0_strat_single.
  # Fall back to NULL if the requested metric's columns are absent.
  pooled_col <- switch(metric,
                       mean   = "mean_pooled",
                       median = "median_pooled",
                       single = "estaget0_pooled_single")
  strat_col  <- switch(metric,
                       mean   = "mean_strat",
                       median = "median_strat",
                       single = "estaget0_strat_single")
  if (!all(c(pooled_col, strat_col) %in% names(d_all))) {
    message(sprintf("  plot_mean_pooled_vs_strat: %s columns missing, skipping (%s).",
                    metric, paste(setdiff(c(pooled_col, strat_col), names(d_all)),
                                  collapse = ", ")))
    return(NULL)
  }
  d <- d_all %>%
    filter(!(is_outlier %in% TRUE)) %>%
    mutate(x_val = .data[[pooled_col]], y_val = .data[[strat_col]]) %>%
    filter(is.finite(x_val), is.finite(y_val))
  if (nrow(d) == 0) return(NULL)

  # Axis range: composite mode supplies a global xy range via x_lim
  # (we mirror it onto y_lim for the 1:1 identity scatter). Local
  # mode derives the joint range from the non-outlier data.
  if (is.null(x_lim)) {
    joint <- c(d$x_val, d$y_val)
    joint <- joint[is.finite(joint)]
    x_lim <- range(joint)
  }
  if (is.null(y_lim)) y_lim <- x_lim
  n_outliers <- sum(d_all$is_outlier %in% TRUE)

  levels_present <- if (is.factor(d$stratum))
                      intersect(levels(d$stratum), unique(as.character(d$stratum)))
                    else sort(unique(as.character(d$stratum)))
  pal <- resolve_palette(strata_tag, levels_present)

  subtitle_str <- if (n_outliers > 0)
    sprintf("%d outlier participant(s) hidden", n_outliers)
  else NULL

  # Map shape to the materially-different flag so the per-participant
  # certainty (95% bootstrap CI excludes zero) is visible at a glance.
  # Open circles = CI includes zero; filled = materially different.
  # Same pattern used by plot_bland_altman, plot_diff_vs_cl, etc., so
  # reviewers see a consistent encoding across the scatter-style figures.
  p <- ggplot(d, aes(x = x_val, y = y_val, colour = stratum)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey30") +
    geom_point(aes(shape = factor(materially_different,
                                  levels = c(FALSE, TRUE),
                                  labels = c("CI includes zero",
                                             "Materially different"))),
               alpha = 0.55, size = 1.4) +
    scale_shape_manual(values = c("CI includes zero" = 1,
                                  "Materially different" = 19),
                       name = "95% CI") +
    coord_fixed(xlim = x_lim, ylim = y_lim) +
    labs(
      title    = title,
      subtitle = subtitle_str,
      x        = sprintf("%s EAOA (years), pooled model",
                         metric_axis_label(metric)),
      y        = sprintf("%s EAOA (years), stratified model",
                         metric_axis_label(metric)),
      colour   = "Stratum level"
    ) +
    theme_bw(base_size = 11) +
    inside_legend_theme() +
    theme(plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9))

  if (!is.null(pal))
    p <- p + scale_colour_manual(values = pal, breaks = levels_present)
  p
}

# participant-level forest: A+ participants only. We sample down to at most n_show
# participants for readability; participants flagged materially_different are
# preferentially retained. Outliers are dropped before picking - the
# whole point of the forest is to read genuine participant-level
# disagreements, not the few extrapolation tails.
plot_participant_forest <- function(ds, title, strata_tag, n_show = 60,
                                 x_lim = NULL) {
  d_all <- ds %>% filter(!is.na(apos_label), apos_label == "A+")
  if (nrow(d_all) == 0) return(NULL)
  d <- d_all %>% filter(!(is_outlier %in% TRUE))
  if (nrow(d) == 0) return(NULL)

  picked <- d %>%
    arrange(desc(materially_different), desc(abs(mean_diff))) %>%
    slice_head(n = n_show) %>%
    arrange(mean_diff) %>%
    mutate(row_id = factor(row_number()))

  # Axis: composite supplies global x_lim; local mode uses non-outlier
  # range of mean_diff across the n_show picked participants (the visual
  # bookends the displayed points naturally that way).
  if (is.null(x_lim))
    x_lim <- range(c(picked$diff_lo, picked$diff_hi, picked$mean_diff),
                   na.rm = TRUE, finite = TRUE)
  n_outliers <- sum(d_all$is_outlier %in% TRUE)
  subtitle_str <- if (n_outliers > 0)
    sprintf("%d outlier participant(s) hidden", n_outliers)
  else NULL

  # Colour points by stratum so the strata palette is used consistently
  # across plots; outline colour still marks materially_different.
  levels_present <- if (is.factor(picked$stratum))
                      intersect(levels(picked$stratum), unique(as.character(picked$stratum)))
                    else sort(unique(as.character(picked$stratum)))
  pal <- resolve_palette(strata_tag, levels_present)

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
    coord_cartesian(xlim = x_lim) +
    labs(
      title    = title,
      subtitle = subtitle_str,
      x        = "Paired difference in EAOA (stratified - pooled, years)",
      y        = NULL,
      colour   = "Stratum level"
    ) +
    theme_bw(base_size = 11) +
    inside_legend_theme() +
    theme(axis.text.y     = element_blank(),
          axis.ticks.y    = element_blank(),
          plot.title      = element_text(face = "bold"),
          plot.subtitle   = element_text(colour = "grey40", size = 9))

  if (!is.null(pal))
    p <- p + scale_colour_manual(values = pal, breaks = levels_present)
  p
}

# Percent materially different - A+ only, broken down BY STRATUM LEVEL so
# the bar chart shows which level of the stratifying variable drives the
# difference. Uses the strata-specific palette.
plot_pct_materially <- function(lvl_stats, title, strata_tag) {
  d <- lvl_stats %>% filter(apos_label == "A+")
  if (nrow(d) == 0) return(NULL)

  levels_present <- if (is.factor(d$stratum))
                      intersect(levels(d$stratum), unique(as.character(d$stratum)))
                    else sort(unique(as.character(d$stratum)))
  pal <- resolve_palette(strata_tag, levels_present)

  p <- ggplot(d, aes(x = stratum, y = pct_materially, fill = stratum)) +
    geom_col(width = 0.65, colour = "grey30") +
    geom_text(aes(label = sprintf("%.1f%%\n(n=%d)", pct_materially, n_participants)),
              vjust = -0.3, size = 3) +
    #expand_limits(y = max(d$pct_materially, na.rm = TRUE) * 1.18) +
    scale_y_continuous(limits = c(0,100)) +
    labs(
      title    = title,
      x        = "Stratum level",
      y        = "Materially different (%)"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "none",
          plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9))

  if (!is.null(pal))
    p <- p + scale_fill_manual(values = pal, breaks = levels_present)
  p
}

# =============================================================================
# 4b. ADDITIONAL PLOT HELPERS
#
#     Each helper takes a `metric` argument:
#       "mean"   -> use mean_diff   (across the participant's B replicates)
#       "median" -> use median_diff (robust to per-participant replicate tails)
#
#     The "materially different" status (used for shape/highlighting) is
#     always anchored to the percentile interval from the MATLAB summary,
#     regardless of which point estimate is shown - the per-participant 95%
#     CI captures information no single point estimate does. So a participant
#     whose median_diff looks small but whose 2.5-97.5%% replicate
#     interval excludes zero is still flagged as materially different.
# =============================================================================

# Pick the column name for the chosen metric and return the appropriate
# axis label suffix.
metric_col <- function(metric) {
  stopifnot(metric %in% c("mean", "median", "single"))
  switch(metric,
         mean   = "mean_diff",
         median = "median_diff",
         single = "diff_single")
}
metric_label <- function(metric) {
  switch(metric,
         mean   = "mean",
         median = "median",
         single = "single-run point estimate")
}

# Short label suitable for axis text and concise plot annotations. Falls
# back to metric_label() for axis-heavy plots that need the long form
# in their subtitle.
metric_axis_label <- function(metric) {
  switch(metric,
         mean   = "Mean",
         median = "Median",
         single = "Single-run")
}

# ---- Bland-Altman: difference vs mean of the two methods ----------------
# Conventional 95%% limits-of-agreement use mean +/- 1.96 * SD across
# participants (sensitive to outliers). The MAD-based version uses
# median +/- 1.96 * 1.4826 * MAD, robust to heavy tails. We draw whichever
# the user picks as the headline band and add the other as a thin dashed
# annotation for reference.
plot_bland_altman <- function(ds, title, strata_tag,
                              metric = "median", spread = "mad",
                              x_lim = NULL, y_lim = NULL) {
  d_all <- ds %>% filter(!is.na(apos_label), apos_label == "A+")
  if (nrow(d_all) == 0) return(NULL)

  diff_col <- metric_col(metric)
  if (!diff_col %in% names(d_all)) {
    message(sprintf("  plot_bland_altman: column %s missing, skipping (%s).",
                    diff_col, metric))
    return(NULL)
  }
  d <- d_all %>%
    filter(!(is_outlier %in% TRUE)) %>%
    mutate(
      ba_diff = .data[[diff_col]],
      ba_mean = (mean_pooled + mean_strat) / 2
    ) %>%
    filter(is.finite(ba_diff), is.finite(ba_mean))
  if (nrow(d) == 0) return(NULL)

  # Compute both spread variants so we can draw the chosen one as the
  # headline band and the other as a reference annotation. Spread is
  # computed on the non-outlier data so the LoA bands aren't blown out
  # by the extrapolation tails we already excluded.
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

  # Axis: composite supplies global limits; local mode reads from the
  # filtered non-outlier data.
  if (is.null(x_lim)) x_lim <- range(d$ba_mean, na.rm = TRUE)
  if (is.null(y_lim)) y_lim <- range(d$ba_diff, na.rm = TRUE)
  n_outliers <- sum(d_all$is_outlier %in% TRUE)
  subtitle_str <- if (n_outliers > 0)
    sprintf("%d outlier participant(s) hidden", n_outliers)
  else NULL

  levels_present <- if (is.factor(d$stratum))
                      intersect(levels(d$stratum), unique(as.character(d$stratum)))
                    else sort(unique(as.character(d$stratum)))
  pal <- resolve_palette(strata_tag, levels_present)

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
    coord_cartesian(xlim = x_lim, ylim = y_lim) +
    labs(
      title    = title,
      subtitle = subtitle_str,
      x        = "Mean EAOA of the two methods (years)",
      y        = sprintf("%s paired difference (stratified - pooled, years)",
                         metric_axis_label(metric)),
      colour   = "Stratum level"
    ) +
    theme_bw(base_size = 11) +
    inside_legend_theme() +
    theme(plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9))

  if (!is.null(pal))
    p <- p + scale_colour_manual(values = pal, breaks = levels_present)
  p
}

# ---- Paired difference vs centiloid value at the alignment scan ---------
# Reveals whether stratification's effect concentrates near the threshold
# (steepest part of the SILA curve, most sensitive to which participants fit
# it) versus at high CL values (extrapolation-driven). LOESS overlay
# shows the general trend; per-stratum LOESS lines reveal asymmetry.
plot_diff_vs_cl <- function(ds, title, strata_tag, metric = "median",
                            x_lim = NULL, y_lim = NULL) {
  d_all <- ds %>% filter(!is.na(apos_label), apos_label == "A+",
                          is.finite(align_val))
  if (nrow(d_all) == 0) return(NULL)

  diff_col <- metric_col(metric)
  if (!diff_col %in% names(d_all)) {
    message(sprintf("  plot_diff_vs_cl: column %s missing, skipping (%s).",
                    diff_col, metric))
    return(NULL)
  }
  d <- d_all %>%
    filter(!(is_outlier %in% TRUE)) %>%
    mutate(plot_diff = .data[[diff_col]]) %>%
    filter(is.finite(plot_diff))
  if (nrow(d) == 0) return(NULL)

  # Axis: composite supplies globals; local uses non-outlier ranges.
  if (is.null(x_lim)) x_lim <- range(d$align_val, na.rm = TRUE)
  if (is.null(y_lim)) y_lim <- range(d$plot_diff, na.rm = TRUE)
  n_outliers <- sum(d_all$is_outlier %in% TRUE)
  subtitle_str <- if (n_outliers > 0)
    sprintf("%d outlier participant(s) hidden", n_outliers)
  else NULL

  levels_present <- if (is.factor(d$stratum))
                      intersect(levels(d$stratum), unique(as.character(d$stratum)))
                    else sort(unique(as.character(d$stratum)))
  pal <- resolve_palette(strata_tag, levels_present)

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
    coord_cartesian(xlim = x_lim, ylim = y_lim) +
    labs(
      title    = title,
      subtitle = subtitle_str,
      x        = "Centiloid at last scan",
      y        = sprintf("%s paired difference (stratified - pooled, years)",
                         metric_axis_label(metric)),
      colour   = "Stratum level"
    ) +
    theme_bw(base_size = 11) +
    inside_legend_theme() +
    theme(plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9))

  if (!is.null(pal))
    p <- p + scale_colour_manual(values = pal, breaks = levels_present)
  p
}

# ---- Paired difference vs per-participant CI width --------------------------
# The most diagnostic plot for distinguishing real stratification effects
# from noise. Points top-left (large |diff|, narrow CI) are convincingly
# shifted participants. Top-right are noisy. Bottom-left are convincingly
# UNAFFECTED. Bottom-right is uninformative.
plot_diff_vs_ciwidth <- function(ds, title, strata_tag, metric = "median",
                                  x_lim = NULL, y_lim = NULL) {
  d_all <- ds %>% filter(!is.na(apos_label), apos_label == "A+",
                          is.finite(diff_lo), is.finite(diff_hi))
  if (nrow(d_all) == 0) return(NULL)

  diff_col <- metric_col(metric)
  if (!diff_col %in% names(d_all)) {
    message(sprintf("  plot_diff_vs_ciwidth: column %s missing, skipping (%s).",
                    diff_col, metric))
    return(NULL)
  }
  d <- d_all %>%
    filter(!(is_outlier %in% TRUE)) %>%
    mutate(
      plot_diff = .data[[diff_col]],
      ci_width  = diff_hi - diff_lo
    ) %>%
    filter(is.finite(plot_diff), is.finite(ci_width))
  if (nrow(d) == 0) return(NULL)

  # Axes: composite supplies global limits; local mode derives ranges
  # from the non-outlier data. The x lower bound is always anchored at
  # 0 since CI width >= 0; the x upper bound is the local max in
  # non-outlier data (which should already be reasonable since we
  # excluded the |diff| > threshold participants whose CIs tend to be
  # enormous).
  if (is.null(x_lim)) x_lim <- c(0, max(d$ci_width, na.rm = TRUE))
  if (is.null(y_lim)) y_lim <- range(d$plot_diff, na.rm = TRUE)
  n_outliers <- sum(d_all$is_outlier %in% TRUE)
  subtitle_str <- if (n_outliers > 0)
    sprintf("%d outlier participant(s) hidden", n_outliers)
  else NULL

  levels_present <- if (is.factor(d$stratum))
                      intersect(levels(d$stratum), unique(as.character(d$stratum)))
                    else sort(unique(as.character(d$stratum)))
  pal <- resolve_palette(strata_tag, levels_present)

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
    coord_cartesian(xlim = x_lim, ylim = y_lim) +
    labs(
      title    = title,
      subtitle = subtitle_str,
      x        = "95% bootstrap CI width (years)",
      y        = sprintf("%s paired difference (stratified - pooled, years)",
                         metric_axis_label(metric)),
      colour   = "Stratum level"
    ) +
    theme_bw(base_size = 11) +
    inside_legend_theme() +
    theme(plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9))

  if (!is.null(pal))
    p <- p + scale_colour_manual(values = pal, breaks = levels_present)
  p
}

# ---- Stratum-level magnitude: boxplot/violin of diff by stratum level ---
# Aggregate "materially different %" hides direction: the female-only
# model may push female onsets one way and male onsets the other, but
# the pooled count is the same. This makes the directional asymmetry
# visible. Median is shown by the boxplot's centre line regardless of
# which metric is selected; the metric only changes the per-participant
# point being summarised.
plot_stratum_box <- function(ds, title, strata_tag, metric = "median",
                              y_lim = NULL) {
  d_all <- ds %>% filter(!is.na(apos_label), apos_label == "A+",
                          !is.na(stratum))
  if (nrow(d_all) == 0) return(NULL)

  diff_col <- metric_col(metric)
  if (!diff_col %in% names(d_all)) {
    message(sprintf("  plot_stratum_box: column %s missing, skipping (%s).",
                    diff_col, metric))
    return(NULL)
  }
  d <- d_all %>%
    filter(!(is_outlier %in% TRUE)) %>%
    mutate(plot_diff = .data[[diff_col]]) %>%
    filter(is.finite(plot_diff))
  if (nrow(d) == 0) return(NULL)

  if (is.null(y_lim)) y_lim <- range(d$plot_diff, na.rm = TRUE)
  n_outliers <- sum(d_all$is_outlier %in% TRUE)
  subtitle_str <- if (n_outliers > 0)
    sprintf("%d outlier participant(s) hidden", n_outliers)
  else NULL

  levels_present <- if (is.factor(d$stratum))
                      intersect(levels(d$stratum), unique(as.character(d$stratum)))
                    else sort(unique(as.character(d$stratum)))
  pal <- resolve_palette(strata_tag, levels_present)

  p <- ggplot(d, aes(x = stratum, y = plot_diff, fill = stratum)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30") +
    geom_violin(alpha = 0.30, colour = NA) +
    geom_boxplot(width = 0.18, outlier.shape = NA, colour = "grey20",
                 alpha = 0.85) +
    coord_cartesian(ylim = y_lim) +
    labs(
      title    = title,
      subtitle = subtitle_str,
      x        = "Stratum level",
      y        = sprintf("%s paired difference (stratified - pooled, years)",
                         metric_axis_label(metric))
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "none",
          plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9))

  if (!is.null(pal))
    p <- p + scale_fill_manual(values = pal, breaks = levels_present)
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
# Slim per-replicate boot_diffs (orig_subid, bootstrap, diff, apos_label,
# is_outlier) cached per (proc, strata). Used downstream by the
# paired-inference pass to build the bootstrap distribution of the
# per-replicate mean diff. We store only the columns the inference
# pass needs since boot_diffs is the largest table loaded (~participants
# x 1000 replicates per comparison) and the full thing would balloon
# memory for the 6 comparisons.
all_boot_diffs_slim <- list()

# Plot-type taxonomy: metric-variant plots use a different per-participant
# diff column for each of mean / median / single; metric-agnostic
# plots (forest, pct_materially) reuse the same data regardless of
# metric so they're rebuilt once with metric_keys collapsed to a
# single "agnostic" key. The names listed here drive both the per-
# comparison plot loop above AND the composite-build pass below.
plot_types_metric    <- c("density", "histogram", "scatter", "ba", "diff_cl",
                          "diff_ciwidth", "stratum_box")
plot_types_agnostic  <- c("forest", "pct_materially")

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
      message("  No participants matched to alignment status -- check proc label mapping.")
      next
    }
    cat(sprintf("  n participants in diff_summary: %d  |  matched to A status: %d\n",
                nrow(ds), n_with_apos))

    # ------------------------------------------------------------------
    # Precompute per-participant median pooled/strat onsets from boot_diffs.
    # The MATLAB summary only stores mean_pooled / mean_strat per participant;
    # the median equivalents are needed for the median-variant scatter
    # plot and are derived once here from the boot_diffs table (participant
    # x replicate). For ~2700 participants x 1000 replicates this is ~10M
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

    # Flag per-participant outliers. Single-run point estimates are
    # preferred for the screen; median pooled/strat (computed just
    # above) provide a fallback for participants that lack a single-run
    # row. Outliers are flagged not removed - the per-comparison
    # diff_summary_enriched.csv still includes every participant for
    # downstream auditing; plot helpers drop the flagged rows when
    # building their geoms.
    ds <- flag_outliers(ds)
    ob <- attr(ds, "outlier_breakdown")
    cat(sprintf("  outliers: %d (onset_pool=%d, onset_strat=%d, |diff|>%d=%d)\n",
                ob$n_total, ob$n_onset_pool, ob$n_onset_strat,
                DIFF_OUTLIER_THRESHOLD, ob$n_big_diff))

    # Stash for cross-comparison summary
    all_ds_list[[label]] <- ds

    # Stash slim boot_diffs for the paired-inference pass. We attach
    # the per-participant is_outlier flag from ds (boot_diffs only carries
    # the per-replicate per-participant diff, not the outlier screen) so
    # the inference pass can filter outliers consistently with the
    # plots. apos_label is already joined onto boot_diffs in
    # load_comparison(); is_outlier comes from flag_outliers(ds) above.
    # estaget0_pooled / estaget0_strat are also kept so the extreme-
    # replicate diagnostic (below) can place each subject on the
    # modelled curves; align_age / align_val (joined via align_status)
    # let the same diagnostic convert estaget0 to a curve-space
    # estdtt0 = align_age - estaget0.
    if (!is.null(comp$boot_diffs) && nrow(comp$boot_diffs) > 0) {
      outlier_lookup <- ds %>% select(orig_subid, is_outlier)
      all_boot_diffs_slim[[label]] <- comp$boot_diffs %>%
        select(orig_subid, bootstrap, diff,
               estaget0_pooled, estaget0_strat,
               align_age, align_val,
               stratum,
               apos_label, apos_in_all_procs) %>%
        left_join(outlier_lookup, by = "orig_subid")
    }

    # Per-comparison summary stats
    subj_stats <- comparison_summary_stats(ds)
    lvl_stats  <- per_level_summary_stats(ds)
    all_subj_stats[[label]] <- subj_stats
    all_lvl_stats[[label]]  <- lvl_stats

    # Print headline numbers to the console
    cat("  participant-level summary (by A+ status):\n")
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
    p_forest  <- plot_participant_forest(ds, plot_title, st, n_show = 60)
    p_pct     <- plot_pct_materially(lvl_stats, plot_title, st)

    if (!is.null(p_forest))
      ggsave(file.path(comp_dir, "03_participant_forest.png"),
             p_forest, width = 9, height = 7, dpi = 200)
    if (!is.null(p_pct))
      ggsave(file.path(comp_dir, "04_pct_materially_different.png"),
             p_pct, width = 5.5, height = 4.5, dpi = 200)

    # Composite panels are rebuilt downstream from all_ds_list using
    # globally-computed scale limits; we don't stash the per-comparison
    # panels here because they'd carry local scales and would need to be
    # discarded anyway.

    # ------------------------------------------------------------------
    # Metric-variant plots in mean/ median/ single/ subfolders so
    # reviewers can compare the three summaries directly:
    #   - mean: average paired diff across bootstrap replicates per participant
    #   - median: median paired diff across replicates (robust to tails)
    #   - single: paired diff from the single full-sample fit (no resampling)
    #
    # The "materially different" flag stays anchored to the bootstrap
    # CI in every variant: the single-run estimate is the POINT, the
    # bootstrap CI is the uncertainty around it. If a comparison's
    # single-run companion file is missing the variant is skipped per
    # plot with a message.
    # ------------------------------------------------------------------
    for (metric in c("single")) {

      metric_dir <- file.path(comp_dir, metric)
      dir.create(metric_dir, showWarnings = FALSE, recursive = TRUE)

      p_density   <- plot_diff_density(ds, plot_title, st, metric = metric)
      p_histogram <- plot_diff_histogram(ds, plot_title, st, metric = metric)
      p_scatter   <- plot_mean_pooled_vs_strat(ds, plot_title, st, metric = metric)
      p_ba <- plot_bland_altman(ds, plot_title, st,
                                metric = metric, spread = "mad")
      p_cl <- plot_diff_vs_cl(ds, plot_title, st, metric = metric)
      p_cw <- plot_diff_vs_ciwidth(ds, plot_title, st, metric = metric)
      p_sb <- plot_stratum_box(ds, plot_title, st, metric = metric)

      if (!is.null(p_density))
        ggsave(file.path(metric_dir,
               sprintf("01_diff_density_%s.png", metric)),
               p_density, width = 9, height = 4.5, dpi = 200)
      if (!is.null(p_histogram))
        ggsave(file.path(metric_dir,
               sprintf("01b_diff_histogram_%s.png", metric)),
               p_histogram, width = 9, height = 4.5, dpi = 200)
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
      # Composite panels for this (proc, strata, metric) are rebuilt
      # downstream using global scale limits computed across all six
      # composite cells.
    }

    cat(sprintf("  Plots and CSVs written to: %s\n\n", comp_dir))
  }
}

# =============================================================================
# 5b. CROSS-PIPELINE COMPOSITES  (one figure per plot_type x metric)
#
# Layout: 3 columns (proc: wc | wcwm | study) x 2 rows (stratifier:
# cohort top, tracer bottom). One composite per (plot_type, metric)
# lets you compare cohort and tracer divergence across all three
# processing pipelines on a single sheet, matching the layout used by
# plot_tsila_tdrs_replicate_curves_studycomp_cohort_tracer.R and
# analyse_curve_differences_cohort_tracer.R.
#
# IMPORTANT: composite panels are REBUILT here (not stashed from the
# per-comparison loop above) so they can share GLOBAL axis limits
# across all six cells. Per-comparison PNGs in the comp_dir/ folders
# use local limits because each is self-contained; composite cells
# need globally consistent scales for side-by-side comparison to
# read meaningfully. The global limits are computed from the
# non-outlier A+ participants across every (proc, strata) ds in
# all_ds_list, so participants flagged as outliers by flag_outliers()
# never drive the axis range of any panel.
#
# Each panel keeps its own inside legend because the A+ counts encoded
# in stratum-level labels are pipeline-specific (the same stratum has a
# different n in different procs), so collecting legends across the row
# would lose information.
#
# Total composites: 6 metric-variant plot types x 3 metrics
# (mean / median / single) + 2 metric-agnostic plot types = 20 files.
# =============================================================================

composite_dir <- file.path(out_dir, "composites_by_analysis")
dir.create(composite_dir, showWarnings = FALSE, recursive = TRUE)

# Human-friendly titles for each plot type, used in the composite
# plot_annotation. Kept separate from the file naming conventions below
# so titles can read more naturally than slugs.
composite_titles <- list(
  density        = "Distribution of paired difference",
  histogram      = "Count of paired difference (overlapping by stratum)",
  scatter        = "Per-participant estaget0: stratified vs pooled",
  ba             = "Bland-Altman (paired difference vs mean)",
  diff_cl        = "Paired difference vs Centiloid at alignment",
  diff_ciwidth   = "Paired difference vs per-participant CI width",
  stratum_box    = "Paired difference distribution by stratum",
  forest         = "participant forest of paired difference",
  pct_materially = "Percent materially different by stratum"
)
# File dimensions per plot type (width, height in inches). Tuned for a
# 3-col x 2-row layout where each cell renders comfortably. Widths are
# generally wider than the 2x3 originals because three procs side by
# side need more horizontal room than two stratifiers did.
composite_dims <- list(
  density        = c(18, 10),
  histogram      = c(18, 10),
  scatter        = c(17, 11),
  ba             = c(18, 10),
  diff_cl        = c(18, 10),
  diff_ciwidth   = c(18, 10),
  stratum_box    = c(16, 10),
  forest         = c(18, 12),
  pct_materially = c(15, 9)
)

# Map metric -> per-participant diff column name. Used to compute the
# global y-axis range for plot types that draw the metric diff on y.
diff_col_for_metric <- function(mk) {
  switch(mk,
         mean   = "mean_diff",
         median = "median_diff",
         single = "diff_single",
         NULL)
}

# Robust range helper: returns NULL if all values are non-finite, so
# downstream code can fall back to local scale computation when a
# (plot_type, metric_key) is empty across the whole composite.
finite_range <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NULL)
  range(x)
}

# Compute global axis limits for one (plot_type, metric_key) composite
# across every comparison in all_ds_list. Outliers are excluded at this
# step (their values are exactly what we don't want driving the scale).
# Returns list(x_lim, y_lim) - either may be NULL when the plot type
# computes that axis locally regardless.
compute_global_scales <- function(plot_type, metric_key) {
  # Build a single combined table of non-outlier A+ participants across
  # every loaded (proc, strata) comparison. dplyr::bind_rows() copes
  # with mismatched column sets via NA-fill which is fine here -
  # different stratifiers have different stratum levels but the
  # scale-relevant columns are identical.
  combined <- bind_rows(lapply(all_ds_list, function(d) {
    d %>% filter(!is.na(apos_label), apos_label == "A+",
                 !(is_outlier %in% TRUE))
  }))
  if (nrow(combined) == 0) return(list(x_lim = NULL, y_lim = NULL))

  diff_col <- diff_col_for_metric(metric_key)
  diff_vals <- if (!is.null(diff_col) && diff_col %in% names(combined))
    combined[[diff_col]] else NULL

  switch(plot_type,
    density = list(
      x_lim = finite_range(diff_vals),
      y_lim = NULL
    ),
    histogram = list(
      # Same x-axis source as density (the metric diff column); y
      # axis (count) is intentionally free per panel because absolute
      # counts can differ by 10x or more across procs / strata and
      # forcing a shared y would crush the smaller panel.
      x_lim = finite_range(diff_vals),
      y_lim = NULL
    ),
    scatter = {
      # 1:1 identity scatter: x and y need to share scale.
      pooled_col <- switch(metric_key,
                           mean   = "mean_pooled",
                           median = "median_pooled",
                           single = "estaget0_pooled_single")
      strat_col  <- switch(metric_key,
                           mean   = "mean_strat",
                           median = "median_strat",
                           single = "estaget0_strat_single")
      if (!all(c(pooled_col, strat_col) %in% names(combined)))
        return(list(x_lim = NULL, y_lim = NULL))
      joint <- c(combined[[pooled_col]], combined[[strat_col]])
      rng <- finite_range(joint)
      list(x_lim = rng, y_lim = rng)
    },
    ba = list(
      x_lim = finite_range((combined$mean_pooled + combined$mean_strat) / 2),
      y_lim = finite_range(diff_vals)
    ),
    diff_cl = list(
      x_lim = finite_range(combined$align_val),
      y_lim = finite_range(diff_vals)
    ),
    diff_ciwidth = {
      ci_w <- combined$diff_hi - combined$diff_lo
      ci_w_hi <- finite_range(ci_w)
      list(
        x_lim = if (is.null(ci_w_hi)) NULL else c(0, ci_w_hi[2]),
        y_lim = finite_range(diff_vals)
      )
    },
    stratum_box = list(
      x_lim = NULL,                       # x is categorical
      y_lim = finite_range(diff_vals)
    ),
    forest = list(
      # Forest x-axis: span of per-participant mean_diff plus CI edges.
      x_lim = finite_range(c(combined$mean_diff,
                              combined$diff_lo, combined$diff_hi)),
      y_lim = NULL
    ),
    pct_materially = list(
      x_lim = NULL,                       # bar chart, no shared range needed
      y_lim = NULL
    ),
    list(x_lim = NULL, y_lim = NULL)
  )
}

# Dispatch table: each plot_type's panel builder receives the (proc,
# strata) ds (or lvl_stats), the plot title, the strata tag, and the
# globally-computed limits. Returns a ggplot or NULL. The wrapper
# decouples panel construction from the composite-build pass below so
# all six cells share identical code paths regardless of plot type.
panel_for_composite <- function(plot_type, metric_key,
                                 ds, lvl_stats, plot_title, strata_tag,
                                 x_lim, y_lim) {
  switch(plot_type,
    density       = plot_diff_density(ds, plot_title, strata_tag,
                                       metric = metric_key,
                                       x_lim = x_lim),
    histogram     = plot_diff_histogram(ds, plot_title, strata_tag,
                                         metric = metric_key,
                                         x_lim = x_lim),
    scatter       = plot_mean_pooled_vs_strat(ds, plot_title, strata_tag,
                                               metric = metric_key,
                                               x_lim = x_lim, y_lim = y_lim),
    ba            = plot_bland_altman(ds, plot_title, strata_tag,
                                       metric = metric_key, spread = "mad",
                                       x_lim = x_lim, y_lim = y_lim),
    diff_cl       = plot_diff_vs_cl(ds, plot_title, strata_tag,
                                     metric = metric_key,
                                     x_lim = x_lim, y_lim = y_lim),
    diff_ciwidth  = plot_diff_vs_ciwidth(ds, plot_title, strata_tag,
                                          metric = metric_key,
                                          x_lim = x_lim, y_lim = y_lim),
    stratum_box   = plot_stratum_box(ds, plot_title, strata_tag,
                                      metric = metric_key,
                                      y_lim = y_lim),
    forest        = plot_participant_forest(ds, plot_title, strata_tag,
                                         n_show = 60, x_lim = x_lim),
    pct_materially = plot_pct_materially(lvl_stats, plot_title, strata_tag),
    NULL
  )
}

# Build the 3x2 composite for one (plot_type, metric_key). Walks
# strata_tags as outer (rows) and proc_tags as inner (cols) so
# wrap_plots(ncol = 3) places cohort across the top row and tracer
# across the bottom. Each cell calls panel_for_composite() with the
# global limits computed up-front.
build_composite_pass <- function(plot_type, metric_key) {
  gs <- compute_global_scales(plot_type, metric_key)

  ordered_cells <- list()
  for (st in strata_tags) {
    for (pt in proc_tags) {
      label <- sprintf("%s | %s", pt, st)
      ds    <- all_ds_list[[label]]
      lvl   <- all_lvl_stats[[label]]
      if (is.null(ds)) next

      plot_title <- sprintf("%s | stratified by %s",
                            proc_labels[[pt]], strata_labels[[st]])
      pn <- panel_for_composite(plot_type, metric_key,
                                ds, lvl, plot_title, st,
                                gs$x_lim, gs$y_lim)
      if (is.null(pn)) next
      cell_title <- sprintf("%s - %s",
                            strata_labels[[st]], proc_labels[[pt]])
      ordered_cells[[sprintf("%s_%s", st, pt)]] <- pn + ggtitle(cell_title)
    }
  }
  if (length(ordered_cells) == 0) return(NULL)

  metric_suffix <- switch(metric_key,
                          agnostic = "",
                          mean     = "  -  mean difference",
                          median   = "  -  median difference",
                          single   = "  -  single-run point estimate")

  wrap_plots(ordered_cells, ncol = 3) #+
    # plot_annotation(
    #   title = sprintf("%s%s",
    #                   composite_titles[[plot_type]],
    #                   metric_suffix),
    #   theme = theme(plot.title = element_text(face = "bold", size = 14))
    # )
}

for (pty in c(plot_types_metric, plot_types_agnostic)) {
  metric_keys <- if (pty %in% plot_types_metric) c("single")
                 else "agnostic"
  for (mk in metric_keys) {
    comp <- build_composite_pass(pty, mk)
    if (is.null(comp)) {
      message(sprintf("  no panels for %s%s - skipping composite.",
                      pty, if (mk == "agnostic") "" else paste0(" (", mk, ")")))
      next
    }
    dims <- composite_dims[[pty]]
    fname_metric <- if (mk == "agnostic") "" else paste0("_", mk)
    fname <- sprintf("composite_%s%s_proc_by_strata.png", pty, fname_metric)
    ggsave(file.path(composite_dir, fname),
           comp, width = dims[1], height = dims[2], dpi = 200)
    cat(sprintf("  wrote composite for %s%s -> %s\n",
                pty,
                if (mk == "agnostic") "" else paste0(" (", mk, ")"),
                fname))
  }
}

# =============================================================================
# 5c. PAIRED INFERENCE: BOOTSTRAP CI FOR THE MEAN PAIRED DIFFERENCE  (A+ only)
#
# Per (proc, strata), the question is: averaged across A+ participants, how
# does the stratified model differ from the pooled model? Two metrics
# answer different versions of this:
#
#   SIGNED   - mean of (strat - pooled). Tests whether the difference
#              is systematically up or down on average. Sign cancels
#              across participants, so a result near zero CAN MASK cases
#              where some participants shift up and others down by similar
#              magnitudes. "CI excludes zero" -> evidence of a
#              systematic directional shift.
#   ABSOLUTE - mean of |strat - pooled|. Tests the MAGNITUDE of
#              disagreement regardless of direction. Bounded below by 0
#              so CI-excludes-zero is essentially guaranteed whenever
#              any disagreement exists and is NOT informative; the CI
#              is read as a magnitude estimate plus its uncertainty.
#
# Procedure (same for both metrics):
#
#   1. For each bootstrap replicate b, compute the per-replicate mean of
#      metric_fn(diff) across all A+, non-outlier participants -> mean_b.
#      1000 replicates -> 1000 mean_b values, the bootstrap distribution
#      of the population mean.
#   2. The 2.5th / 97.5th percentiles of that distribution form the
#      bootstrap 95% CI.
#   3. The single-run reference point is the mean of metric_fn(diff_single)
#      across the same A+ non-outlier participant set; shown as a dashed
#      vertical line on the histogram.
#
# Outliers are filtered identically to the plots above so the inference
# is consistent with what the figures show. Skewness (mean - median in
# SD units) is reported so reviewers can spot asymmetric distributions
# where the mean-based CI may be misleading; the percentile CI is robust
# either way. The absolute-diff distribution is naturally right-skewed
# (bounded below by 0) so a positive skew_metric is expected there.
#
# TWO A+ DEFINITIONS ARE ALSO RUN, giving four total combinations.
# Outputs nest as:
#
#   inference_paired_mean_diff/
#     apos_per_proc/          - A+ defined per-pipeline (varies across
#                               procs because CL at last scan is
#                               proc-specific). Historical default.
#       signed/               - mean signed diff with CI
#       absolute/             - mean absolute diff with CI
#     apos_in_all_procs/      - A+ under EVERY pipeline. Fixed common
#                               cohort across the three procs.
#                               Strictly smaller cohort.
#       signed/
#       absolute/
#     paired_inference_mean_diff_BOTH_apos_definitions.csv
#                             - all four variants stacked in one CSV
#                               with apos_definition + metric columns.
# =============================================================================

inference_dir <- file.path(out_dir, "inference_paired_mean_diff")
dir.create(inference_dir, showWarnings = FALSE, recursive = TRUE)

# Compute the bootstrap distribution + summary stats for one (proc, strata)
# comparison. Takes the slim boot_diffs (with apos_label, apos_in_all_procs,
# and is_outlier already attached) and the diff_summary (for the single-run
# point estimate). The apos_filter_fn argument selects the A+ subset to
# inference on - this is what lets us run both the per-proc A+ definition
# (participant A+ under THIS proc only) and the all-procs A+ definition
# (participant A+ under EVERY proc) from the same function.
#
# Returns NULL if boot_diffs is missing or has no A+ rows under the
# requested definition.
compute_paired_inference <- function(boot_slim, ds, proc_tag, strata_tag,
                                      apos_filter_fn, apos_definition_lab,
                                      metric_fn = identity,
                                      metric_lab = "signed") {
  if (is.null(boot_slim) || nrow(boot_slim) == 0) {
    message(sprintf("  inference [%s | %s | %s | %s]: no boot_diffs available, skipping.",
                    proc_tag, strata_tag, apos_definition_lab, metric_lab))
    return(NULL)
  }

  # Filter to A+ (under the supplied definition) non-outlier participants
  # with finite diff. The outlier screen is at participant level (a
  # participant is either flagged or not); by joining is_outlier on
  # orig_subid above, every replicate of an outlier participant gets
  # dropped here.
  bs <- boot_slim %>%
    apos_filter_fn() %>%
    filter(!(is_outlier %in% TRUE),
           is.finite(diff))
  if (nrow(bs) == 0) {
    message(sprintf("  inference [%s | %s | %s | %s]: no A+ non-outlier rows, skipping.",
                    proc_tag, strata_tag, apos_definition_lab, metric_lab))
    return(NULL)
  }

  # Apply metric transform (identity for signed; abs() for absolute).
  # Done in-place so the downstream group_by sees one column.
  bs <- bs %>% mutate(diff = metric_fn(diff))

  # Per-replicate mean. For the signed variant this is the standard
  # mean paired diff per replicate (the bootstrap distribution of
  # which gives the CI on the population mean signed diff). For the
  # absolute variant it's the mean absolute diff per replicate; the
  # bootstrap distribution measures the typical MAGNITUDE of
  # disagreement and how stable that magnitude is across resamples.
  #
  # We also compute a per-replicate MEDIAN as a robust counterpart.
  # The bootstrap distribution of the per-replicate median is robust
  # to within-replicate cell outliers (a single subject in a replicate
  # whose diff is hundreds of years out will swing that replicate's
  # mean but not its median). Comparing the headline mean-based CI to
  # the robust median-based CI tells you whether within-replicate cell
  # outliers are driving the result.
  per_rep <- bs %>%
    group_by(bootstrap) %>%
    summarise(
      mean_diff_rep   = mean(diff,   na.rm = TRUE),
      median_diff_rep = median(diff, na.rm = TRUE),
      n_apos_rep      = sum(!is.na(diff)),
      .groups         = "drop"
    )
  if (nrow(per_rep) < 10) {
    # Too few replicates to construct a meaningful percentile CI.
    message(sprintf("  inference [%s | %s | %s | %s]: only %d valid replicates - skipping CI.",
                    proc_tag, strata_tag, apos_definition_lab, metric_lab,
                    nrow(per_rep)))
    return(NULL)
  }

  # Single-run reference point: mean of metric_fn(diff_single) across
  # the same A+ non-outlier participant set used in the bootstrap.
  point_participants <- ds %>%
    apos_filter_fn() %>%
    filter(!(is_outlier %in% TRUE),
           is.finite(diff_single))
  point_single <- if (nrow(point_participants) > 0)
    mean(metric_fn(point_participants$diff_single), na.rm = TRUE) else NA_real_
  n_apos_single <- nrow(point_participants)

  # Bootstrap summary statistics on the replicate-mean distribution.
  vals <- per_rep$mean_diff_rep
  boot_mean   <- mean(vals,   na.rm = TRUE)
  boot_median <- median(vals, na.rm = TRUE)
  boot_sd     <- sd(vals,     na.rm = TRUE)
  boot_lo     <- unname(quantile(vals, 0.025, na.rm = TRUE))
  boot_hi     <- unname(quantile(vals, 0.975, na.rm = TRUE))

  # Robust counterparts: bootstrap distribution of the per-replicate
  # MEDIAN. Same percentile-CI procedure but starting from a
  # within-replicate-robust statistic. If boot_lo_repmedian and
  # boot_hi_repmedian are markedly tighter than boot_lo and boot_hi,
  # the headline mean is being inflated by a small number of
  # within-replicate cell outliers and the robust CI is the more
  # defensible summary.
  vals_med <- per_rep$median_diff_rep
  boot_mean_repmedian   <- mean(vals_med,   na.rm = TRUE)
  boot_median_repmedian <- median(vals_med, na.rm = TRUE)
  boot_lo_repmedian     <- unname(quantile(vals_med, 0.025, na.rm = TRUE))
  boot_hi_repmedian     <- unname(quantile(vals_med, 0.975, na.rm = TRUE))
  # Skewness diagnostic in SD units: |mean - median|/sd. Roughly: < 0.10
  # is essentially symmetric, 0.10..0.25 is mildly skewed, > 0.25 is
  # worth a second look (median-based or trimmed alternatives may be
  # preferred). The absolute-diff distribution is naturally
  # right-skewed (bounded below by 0) so a positive skew_metric is
  # expected there.
  skew_metric <- if (is.finite(boot_sd) && boot_sd > 0)
    (boot_mean - boot_median) / boot_sd else NA_real_

  # CI-excludes-zero is the headline "different on average" check.
  # For the signed metric this is the test of interest. For the
  # absolute metric it's not informative (the absolute mean is bounded
  # below by 0 and a non-zero CI is essentially guaranteed whenever
  # participants disagree), but we compute it consistently so the column
  # exists in the CSV either way; downstream readers should ignore it
  # when metric_lab == "absolute".
  ci_excludes_zero <- !is.na(boot_lo) && !is.na(boot_hi) &&
                      (boot_lo > 0 || boot_hi < 0)

  list(
    summary = tibble::tibble(
      apos_definition  = apos_definition_lab,
      metric           = metric_lab,
      proc_tag         = proc_tag,
      strata_tag       = strata_tag,
      proc_label       = unname(proc_labels[[proc_tag]]),
      strata_label     = unname(strata_labels[[strata_tag]]),
      n_replicates     = nrow(per_rep),
      n_apos_single    = n_apos_single,
      mean_n_apos_rep  = mean(per_rep$n_apos_rep),
      point_single     = point_single,
      boot_mean        = boot_mean,
      boot_median      = boot_median,
      boot_sd          = boot_sd,
      boot_ci_lo       = boot_lo,
      boot_ci_hi       = boot_hi,
      ci_width         = boot_hi - boot_lo,
      # Robust counterparts: bootstrap of per-replicate medians.
      # Compare to the mean-based CIs above to assess sensitivity to
      # within-replicate cell outliers.
      boot_mean_repmedian   = boot_mean_repmedian,
      boot_median_repmedian = boot_median_repmedian,
      boot_ci_lo_repmedian  = boot_lo_repmedian,
      boot_ci_hi_repmedian  = boot_hi_repmedian,
      ci_width_repmedian    = boot_hi_repmedian - boot_lo_repmedian,
      skew_metric      = skew_metric,
      ci_excludes_zero = ci_excludes_zero
    ),
    per_rep = per_rep
  )
}

# Build a histogram of the per-replicate mean-diff distribution with the
# single-run point estimate marked as a dashed vertical line. x_lim
# optional for composite global scales.
plot_inference_histogram <- function(per_rep, summary_row, x_lim = NULL,
                                      bins = 30, metric_tag = "signed") {
  if (is.null(per_rep) || nrow(per_rep) == 0) return(NULL)
  if (is.null(x_lim))
    x_lim <- range(c(per_rep$mean_diff_rep, summary_row$point_single,
                     summary_row$boot_ci_lo, summary_row$boot_ci_hi),
                   na.rm = TRUE, finite = TRUE)

  step <- diff(x_lim) / bins
  brks <- seq(x_lim[1], x_lim[2] + step, by = step)

  # Star annotation only makes sense for the signed metric, where
  # "CI excludes zero" is the hypothesis check. For absolute the
  # distribution is bounded below by 0 so the test is vestigial.
  star <- if (metric_tag == "signed" && isTRUE(summary_row$ci_excludes_zero))
            " *" else ""
  subtitle_str <- sprintf(
    "Single-run point: %.3f  |  Bootstrap mean: %.3f  |  95%% CI: [%.3f, %.3f]%s  |  n=%d reps",
    summary_row$point_single, summary_row$boot_mean,
    summary_row$boot_ci_lo, summary_row$boot_ci_hi, star,
    summary_row$n_replicates)

  x_axis_lab <- if (metric_tag == "absolute")
    "Per-replicate mean absolute paired difference in EAOA (years)"
  else
    "Per-replicate mean paired difference in EAOA (years)"

  p <- ggplot(per_rep, aes(x = mean_diff_rep)) +
    geom_histogram(breaks = brks, fill = "#4D4D80", colour = "white",
                   linewidth = 0.2, alpha = 0.85)

  # x = 0 reference line is useful for signed (sign of effect); for
  # absolute the data is bounded above 0 anyway, so the line is just
  # visual clutter sitting at the left edge.
  if (metric_tag == "signed")
    p <- p + geom_vline(xintercept = 0, linetype = "dashed",
                        colour = "grey30", linewidth = 0.5)

  p <- p +
    # Dashed line at the single-run point estimate. Drawn in a
    # contrasting colour so it doesn't get lost against the histogram.
    geom_vline(xintercept = summary_row$point_single,
               linetype = "dashed", colour = "#D55E00", linewidth = 0.9) +
    # 95% CI bounds drawn as dotted grey verticals so the visual
    # supports the numerical subtitle.
    geom_vline(xintercept = c(summary_row$boot_ci_lo, summary_row$boot_ci_hi),
               linetype = "dotted", colour = "grey20", linewidth = 0.5) +
    coord_cartesian(xlim = x_lim) +
    labs(
      subtitle = subtitle_str,
      x        = x_axis_lab,
      y        = "Replicates"
    ) +
    theme_bw(base_size = 11) +
    theme(plot.subtitle = element_text(colour = "grey30", size = 9),
          plot.title    = element_text(face = "bold"))
  p
}

# Per-(A+ definition x metric) driver. Runs the full inference + outputs
# pipeline for one combination and writes everything to its own nested
# subdirectory of inference_dir so the four variants don't collide.
#
# definition_tag : short string used in directory + file names
#                  (e.g. "apos_per_proc", "apos_in_all_procs")
# definition_lab : human-readable label included in plot titles + the
#                  apos_definition column of the CSV
# apos_filter_fn : function(tibble) -> tibble that keeps only the A+
#                  rows under this definition. Used both on boot_diffs
#                  (per-replicate per-participant) and on ds (per-participant)
#                  to keep the bootstrap and single-run on the same
#                  participant footing.
# metric_tag     : short string used in directory + file names
#                  ("signed" or "absolute")
# metric_lab     : human-readable label included in plot titles + the
#                  metric column of the CSV
# metric_fn      : function(numeric) -> numeric applied to the diff
#                  column before computing per-replicate means.
#                  identity for signed, abs for absolute.
run_inference_pass <- function(definition_tag, definition_lab, apos_filter_fn,
                                metric_tag, metric_lab, metric_fn) {

  sub_dir <- file.path(inference_dir, definition_tag, metric_tag)
  dir.create(sub_dir, showWarnings = FALSE, recursive = TRUE)

  # Run across every (proc, strata) we have data for.
  inference_results <- list()    # named by label
  inference_per_rep  <- list()   # named by label, holds the replicate distribution
  for (pt in proc_tags) {
    for (st in strata_tags) {
      label <- sprintf("%s | %s", pt, st)
      bs <- all_boot_diffs_slim[[label]]
      ds <- all_ds_list[[label]]
      if (is.null(ds)) next
      res <- compute_paired_inference(bs, ds, pt, st,
                                       apos_filter_fn  = apos_filter_fn,
                                       apos_definition_lab = definition_lab,
                                       metric_fn  = metric_fn,
                                       metric_lab = metric_lab)
      if (is.null(res)) next
      inference_results[[label]] <- res$summary
      inference_per_rep[[label]] <- res$per_rep
    }
  }

  if (length(inference_results) == 0) {
    message(sprintf("  inference pass [%s | %s]: no results to write.",
                    definition_lab, metric_lab))
    return(invisible(NULL))
  }

  # ---- CSV summary --------------------------------------------------------
  # Filenames are intentionally short - the parent directory
  # (apos_<def>/<metric>/) already encodes which variant this is, so
  # repeating the tags in the filename only buys path-length pain on
  # Windows where the MAX_PATH default is 260 characters.
  inf_csv <- bind_rows(inference_results)
  write_csv(inf_csv, file.path(sub_dir,
    "paired_inference_mean_diff.csv"))
  cat(sprintf("\nPaired inference summary [%s | %s]:\n", definition_lab, metric_lab))
  print(inf_csv %>%
          mutate(across(c(point_single, boot_mean, boot_median, boot_sd,
                          boot_ci_lo, boot_ci_hi, ci_width,
                          boot_mean_repmedian, boot_median_repmedian,
                          boot_ci_lo_repmedian, boot_ci_hi_repmedian,
                          ci_width_repmedian,
                          skew_metric),
                        ~ round(.x, 3))),
        n = Inf)

  # ---- Histograms composite (3 procs cols x 2 strata rows) ----------------
  # Global x_lim across all 6 cells so the dashed point lines are
  # directly comparable left-to-right within a row. Includes the CI
  # endpoints in the range so they're never clipped off the edge of
  # any panel. For the absolute metric the lower bound is anchored to
  # 0 since negative absolute values are impossible.
  global_vals <- unlist(lapply(names(inference_per_rep), function(lab) {
    pr  <- inference_per_rep[[lab]]
    sr  <- inference_results[[lab]]
    c(pr$mean_diff_rep, sr$point_single, sr$boot_ci_lo, sr$boot_ci_hi)
  }))
  global_vals <- global_vals[is.finite(global_vals)]
  global_x_lim <- if (length(global_vals) > 0) range(global_vals) else NULL
  if (metric_tag == "absolute" && !is.null(global_x_lim))
    global_x_lim[1] <- min(global_x_lim[1], 0)

  hist_cells <- list()
  for (st in strata_tags) {
    for (pt in proc_tags) {
      label <- sprintf("%s | %s", pt, st)
      pr <- inference_per_rep[[label]]
      sr <- inference_results[[label]]
      if (is.null(pr) || is.null(sr)) next
      p <- plot_inference_histogram(pr, sr, x_lim = global_x_lim,
                                     metric_tag = metric_tag)
      if (is.null(p)) next
      cell_title <- sprintf("%s - %s",
                            strata_labels[[st]], proc_labels[[pt]])
      hist_cells[[sprintf("%s_%s", st, pt)]] <- p + ggtitle(cell_title)
    }
  }
  if (length(hist_cells) > 0) {
    # Annotation strings differ between the two metric variants: the
    # zero-exclusion check is meaningful for signed but not for
    # absolute (where the data is bounded below by 0).
    annot_subtitle <- if (metric_tag == "signed") paste0(
        "Dashed orange line: single-run point estimate.  ",
        "Dotted grey: 95% percentile CI bounds.  ",
        "Star on subtitle: CI excludes zero.")
      else paste0(
        "Dashed orange line: single-run point estimate.  ",
        "Dotted grey: 95% percentile CI bounds.  ",
        "Absolute differences: CI is informative for the MAGNITUDE of disagreement.")
    comp_hist <- wrap_plots(hist_cells, ncol = 3) +
      plot_annotation(
        title = sprintf("Bootstrap distribution of mean %s paired difference  [%s, outliers excluded]",
                        metric_lab, definition_lab),
        subtitle = annot_subtitle,
        theme = theme(plot.title    = element_text(face = "bold", size = 14),
                      plot.subtitle = element_text(colour = "grey30", size = 10))
      )
    ggsave(file.path(sub_dir,
                     "composite_histogram_proc_by_strata.png"),
           comp_hist, width = 18, height = 10, dpi = 200)
    cat(sprintf("wrote inference histogram composite [%s | %s]\n",
                definition_lab, metric_lab))
  }

  # ---- Forest plot --------------------------------------------------------
  # One row per (proc, strata) with the bootstrap point + 95% CI bar.
  # Two metrics overlaid: filled circle for the single-run point, open
  # diamond for the bootstrap mean. They typically sit very close to
  # each other; visible separation flags a skewed distribution. The
  # zero-exclusion star is only shown for the signed metric.
  inf_forest_df <- inf_csv %>%
    mutate(
      row_label = sprintf("%s | %s", proc_label, strata_label),
      row_order = match(strata_tag, strata_tags) * 10 +
                  match(proc_tag,   proc_tags),
      row_label = factor(row_label, levels = row_label[order(row_order)])
    )
  p_forest_inf <- ggplot(inf_forest_df, aes(y = fct_rev(row_label))) +
    geom_errorbarh(aes(xmin = boot_ci_lo, xmax = boot_ci_hi),
                   height = 0.2, linewidth = 0.6,
                   colour = "#4D4D80") +
    geom_point(aes(x = point_single, shape = "Single-run point"),
               size = 3.2, colour = "#D55E00") +
    geom_point(aes(x = boot_mean,    shape = "Bootstrap mean"),
               size = 3, colour = "#4D4D80", fill = NA, stroke = 1.0) +
    scale_shape_manual(
      values = c("Single-run point" = 16, "Bootstrap mean" = 5),
      name = NULL)

  # Zero reference only for signed metric (where it represents the
  # null hypothesis). The absolute metric is bounded above zero so
  # the line would always sit at the left edge.
  if (metric_tag == "signed") {
    p_forest_inf <- p_forest_inf +
      geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
      geom_text(aes(x = boot_ci_hi,
                    label = ifelse(ci_excludes_zero, " *", "")),
                hjust = 0, size = 5, colour = "#B2182B")
  }

  forest_x_lab <- if (metric_tag == "absolute")
    "Mean absolute paired difference in EAOA (years)"
  else
    "Mean paired difference in EAOA (years)"
  forest_subtitle <- if (metric_tag == "signed")
    "Bar = 95% bootstrap percentile CI.  Star: CI excludes zero."
  else
    "Bar = 95% bootstrap percentile CI.  Measures magnitude of disagreement."

  p_forest_inf <- p_forest_inf +
    labs(
      title    = sprintf("Paired inference: mean %s stratified - pooled EAOA  [%s, outliers excluded]",
                         metric_lab, definition_lab),
      subtitle = forest_subtitle,
      x        = forest_x_lab,
      y        = NULL
    ) +
    theme_bw(base_size = 12) +
    theme(plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey30", size = 10),
          legend.position = "top")
  ggsave(file.path(sub_dir,
                   "forest_paired_inference.png"),
         p_forest_inf, width = 10, height = 5.5, dpi = 200)
  cat(sprintf("wrote inference forest plot [%s | %s]\n", definition_lab, metric_lab))

  invisible(inf_csv)
}

# =============================================================================
# DIAGNOSTICS: WHERE DO THE BOOTSTRAP TAIL VALUES COME FROM?
#
# Motivation: with subject-level outliers already excluded (any participant
# whose single-run |diff_single| > 10 yr or whose pooled/strat estimated
# onset falls outside 25..110 yr is dropped from EVERY replicate), the
# replicate-level mean diff can still have a very long tail. The bootstrap
# mean ends up substantially different from the single-run point estimate
# for some procs, suggesting a small number of replicates are pulling the
# average around.
#
# The single-run outlier screen catches participants who are unstable
# under the full-sample fit. It does NOT catch participants who become
# unstable only in particular bootstrap replicates - e.g. a participant
# whose single-run EAOA looks fine but whose stratified EAOA in replicate
# 743 is hundreds of years out because that replicate's resampled
# subjects produced an unusual LOESS shape or a different optimal
# smoothing kernel. Even one such cell with |diff| ~ 500 yr can drag
# that replicate's mean diff to a wildly negative value, and through
# the bootstrap mean of replicate means, can pull the headline summary.
#
# The diagnostics here let us see where those tail values actually come
# from:
#
#   * per_replicate_summary.csv   - one row per replicate with mean,
#                                   median, n, max|diff|, count of
#                                   "extreme" (|diff| > 10) cells. The
#                                   replicate-level median is robust to
#                                   within-replicate cell outliers; if
#                                   per-replicate median is tight while
#                                   per-replicate mean is long-tailed,
#                                   it's a few extreme cells, not whole
#                                   bad replicates, driving the tail.
#
#   * extreme_replicates.csv      - top N replicates by |mean_diff_rep|.
#                                   Useful for picking a few replicates
#                                   to inspect in detail.
#
#   * extreme_cells.csv           - every (subject, replicate) cell where
#                                   |diff| exceeds the extreme threshold.
#                                   Sorted by |diff| descending. Lets
#                                   you see whether tail cells cluster
#                                   in specific subjects or specific
#                                   replicates.
#
#   * subject_diagnostics.csv     - per-subject summary across replicates
#                                   (median diff, IQR, min, max, count
#                                   of extreme replicates for that
#                                   subject). Catches "subjects who are
#                                   borderline in single-run but become
#                                   pathological in a noticeable fraction
#                                   of replicates."
#
#   * mean_vs_median_histograms.png - overlay of the per-replicate mean
#                                     distribution and the per-replicate
#                                     median distribution. If they have
#                                     similar shape but mean is shifted,
#                                     within-replicate skew is real and
#                                     consistent. If median is tight and
#                                     mean is long-tailed, the issue is
#                                     intra-replicate cell outliers.
#
#   * mean_vs_median_scatter.png   - per-replicate mean vs per-replicate
#                                    median, one point per replicate.
#                                    Off-diagonal points are replicates
#                                    with within-replicate skew; the
#                                    "long arm" of an off-diagonal cloud
#                                    identifies the worst replicates.
# =============================================================================

EXTREME_CELL_THRESHOLD <- DIFF_OUTLIER_THRESHOLD   # years; matches the single-run outlier rule
EXTREME_REP_TOP_N      <- 25   # report top-N replicates by |mean_diff_rep|

# Enable the (potentially slow) extreme-replicate curve diagnostic.
# Reading 100MB+ boot_tsila CSVs has noticeable cost; set FALSE to
# skip the curve plots entirely while keeping the per-replicate /
# extreme-cell / subject diagnostic CSVs and histogram/scatter PNGs.
ENABLE_EXTREME_REP_CURVES <- TRUE

# Compute the diagnostic table set for one (proc, strata, A+ def, metric)
# combination. Returns NULL when there's no usable data.
compute_inference_diagnostics <- function(boot_slim, ds, proc_tag, strata_tag,
                                           apos_filter_fn, metric_fn,
                                           metric_tag) {
  if (is.null(boot_slim) || nrow(boot_slim) == 0) return(NULL)

  # Use the SAME filter and transform as the inference: A+ subset,
  # non-outlier participants, finite diff, then metric_fn(diff).
  bs <- boot_slim %>%
    apos_filter_fn() %>%
    filter(!(is_outlier %in% TRUE), is.finite(diff)) %>%
    mutate(diff = metric_fn(diff))
  if (nrow(bs) == 0) return(NULL)

  # Per-replicate summary: mean, median, n, max |diff|, n_extreme cells.
  # The median is the within-replicate robust counterpart to the mean.
  per_rep <- bs %>%
    group_by(bootstrap) %>%
    summarise(
      mean_diff_rep   = mean(diff,   na.rm = TRUE),
      median_diff_rep = median(diff, na.rm = TRUE),
      sd_diff_rep     = sd(diff,     na.rm = TRUE),
      n_apos_rep      = sum(!is.na(diff)),
      max_abs_diff    = max(abs(diff), na.rm = TRUE),
      n_extreme_cells = sum(abs(diff) > EXTREME_CELL_THRESHOLD, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(desc(abs(mean_diff_rep)))   # most extreme replicates first

  # Top-N replicates by |mean_diff_rep|. Mostly a convenience view.
  extreme_reps <- per_rep %>% slice_head(n = EXTREME_REP_TOP_N)

  # Per-cell extremes. Anything with |diff| > threshold gets logged,
  # along with which subject and replicate. Sort by |diff| descending.
  extreme_cells <- bs %>%
    filter(abs(diff) > EXTREME_CELL_THRESHOLD) %>%
    arrange(desc(abs(diff))) %>%
    select(orig_subid, bootstrap, diff)

  # Per-subject across-replicates summary. Robust statistics (median,
  # IQR) plus min/max and a count of replicates in which this subject
  # had an extreme cell. Subjects with persistently extreme behaviour
  # across many replicates are candidates for a stricter single-run
  # outlier rule.
  subj_diag <- bs %>%
    group_by(orig_subid) %>%
    summarise(
      n_replicates_seen = n_distinct(bootstrap),
      median_diff       = median(diff, na.rm = TRUE),
      iqr_diff          = IQR(diff,    na.rm = TRUE),
      min_diff          = min(diff,    na.rm = TRUE),
      max_diff          = max(diff,    na.rm = TRUE),
      max_abs_diff      = max(abs(diff), na.rm = TRUE),
      n_extreme_reps    = sum(abs(diff) > EXTREME_CELL_THRESHOLD, na.rm = TRUE),
      pct_extreme_reps  = mean(abs(diff) > EXTREME_CELL_THRESHOLD, na.rm = TRUE) * 100,
      .groups = "drop"
    ) %>%
    arrange(desc(max_abs_diff))

  list(
    per_rep        = per_rep,
    extreme_reps   = extreme_reps,
    extreme_cells  = extreme_cells,
    subj_diag      = subj_diag,
    metric_tag     = metric_tag
  )
}

# Plot: histogram overlay of mean vs median per replicate. If the median
# distribution is tight while the mean distribution has a long tail, the
# tail is being driven by within-replicate cell outliers (one or two
# extreme subject cells per replicate); the per-replicate mean reacts
# to those while the per-replicate median doesn't.
plot_mean_vs_median_hist <- function(per_rep, title, metric_tag) {
  if (is.null(per_rep) || nrow(per_rep) == 0) return(NULL)
  long <- bind_rows(
    per_rep %>% transmute(stat = "Mean",   value = mean_diff_rep),
    per_rep %>% transmute(stat = "Median", value = median_diff_rep)
  )
  rng <- range(long$value, na.rm = TRUE, finite = TRUE)
  ggplot(long, aes(x = value, fill = stat)) +
    geom_histogram(bins = 40, alpha = 0.55, position = "identity") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
    scale_fill_manual(values = c(Mean = "#D55E00", Median = "#4D4D80"),
                      name = "Per-replicate stat") +
    labs(
      title    = title,
      subtitle = sprintf("Per-replicate %s diff: distribution of replicate-level mean vs replicate-level median",
                         metric_tag),
      x        = "Per-replicate statistic value (years)",
      y        = "Replicates"
    ) +
    theme_bw(base_size = 11) +
    theme(plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey30", size = 9),
          legend.position = "top")
}

# Plot: scatter of per-replicate mean vs per-replicate median. Points on
# the diagonal -> within-replicate distributions are symmetric (no
# within-replicate cell outliers). Points off diagonal -> within-
# replicate skew; the "long arm" of an off-diagonal cloud identifies
# the worst-behaved replicates. Sized by max |diff| so the points with
# the largest within-replicate cell outlier are also visually larger.
plot_mean_vs_median_scatter <- function(per_rep, title, metric_tag) {
  if (is.null(per_rep) || nrow(per_rep) == 0) return(NULL)
  ggplot(per_rep, aes(x = median_diff_rep, y = mean_diff_rep,
                       size = max_abs_diff, colour = max_abs_diff)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                colour = "grey30") +
    geom_hline(yintercept = 0, linetype = "dotted", colour = "grey50") +
    geom_vline(xintercept = 0, linetype = "dotted", colour = "grey50") +
    geom_point(alpha = 0.55) +
    scale_colour_viridis_c(name = "max |diff| in replicate", option = "C") +
    scale_size_continuous(name = "max |diff| in replicate", range = c(0.6, 4)) +
    guides(colour = guide_legend(), size = guide_legend()) +
    labs(
      title    = title,
      subtitle = sprintf("Per-replicate %s diff: mean vs median (points off-diagonal = within-replicate skew)",
                         metric_tag),
      x        = "Per-replicate MEDIAN diff (years)",
      y        = "Per-replicate MEAN diff (years)"
    ) +
    theme_bw(base_size = 11) +
    theme(plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey30", size = 9),
          legend.position = "right")
}

# ----------------------------------------------------------------------------
# EXTREME-REPLICATE CURVE PLOTTING
#
# For each (proc x strata x A+ def x metric) variant, the diagnostic
# scatter plot identifies a handful of replicates whose per-replicate
# MEAN diff is extreme (e.g. -25 yr) while the per-replicate MEDIAN diff
# is near zero. By construction this means a small number of cells
# inside that replicate had huge |diff| values - the diagnostic CSVs
# (extreme_cells.csv, subj_diag.csv) tell us WHICH subjects, but not
# WHY their estimates blew up.
#
# These helpers plot the actual modelled curves (pooled + each stratum)
# for one specific (proc, strata, replicate) and overlay the affected
# subjects' EAOA estimates on those curves. A subject whose last-scan
# val sits well outside the modelled val range of either curve will
# appear far off the curve, with the alignment relying entirely on the
# linear-window extrapolation that SILA does at curve ends. Comparing
# pooled vs strat positions on the same plot - connected by a line for
# the subject's |diff| - lets you see directly whether the disagreement
# comes from genuine model-shape differences or from the two curves
# extrapolating in different directions.
# ----------------------------------------------------------------------------

# Configuration. The threshold controls which replicates trigger a
# detailed curve plot; defaulted at 20 years (chosen against the
# scatter plots, where the "long arms" off-diagonal sit beyond ~20).
# Subject labels appear only for cells whose |diff| in this replicate
# exceeds the extreme-cell threshold, to keep plots readable.
EXTREME_REP_MEAN_THRESHOLD <- 5   # |mean_diff_rep| years to trigger plot
MAX_REPS_PER_VARIANT       <- 10   # cap plots per (proc x strata x def x metric)

# Cache for boot_tsila tables, keyed by file path. Avoids re-reading
# large CSVs (100MB+ for B=1000 with cohort/tracer levels) when
# different variants need the same comparison's curves.
.boot_tsila_cache <- new.env(parent = emptyenv())

load_boot_tsila <- function(proc_tag, strata_tag) {
  # Curves are written once by the bootstrap (and NOT regenerated by
  # the realign script), so they live in either boot_dir (original
  # variant) or single_dir (realign variant). Use single_dir if
  # defined; otherwise fall back to boot_dir.
  tsila_dir <- if (exists("single_dir", inherits = TRUE)) single_dir else boot_dir
  fp <- file.path(tsila_dir,
                  sprintf("%s_%s_studycomp_fulldata_paired_boot_tsila.csv",
                          proc_tag, strata_tag))
  key <- normalizePath(fp, mustWork = FALSE)
  if (!is.null(.boot_tsila_cache[[key]])) return(.boot_tsila_cache[[key]])
  if (!file.exists(fp)) {
    message(sprintf("  boot_tsila not found, extreme-replicate curve plots skipped: %s",
                    basename(fp)))
    return(NULL)
  }
  bt <- read_csv(fp, show_col_types = FALSE)
  # Defensive: the CSV stores 'model' as a character; ensure column
  # names exist as expected.
  required <- c("bootstrap", "model", "val", "adtime")
  miss <- setdiff(required, names(bt))
  if (length(miss) > 0) {
    warning(sprintf("boot_tsila missing columns: %s", paste(miss, collapse = ", ")))
    return(NULL)
  }
  .boot_tsila_cache[[key]] <- bt
  bt
}

# Plot one extreme replicate. bs_rep is the slice of the slim boot_diffs
# for THIS (proc, strata, replicate), already filtered to the relevant
# A+/non-outlier subset by the caller. The function:
#   - draws the pooled curve (val vs adtime) in one colour;
#   - draws each stratum's curve in its own colour;
#   - places each subject's POOLED point at (align_age - estaget0_pooled,
#     align_val) and STRAT point at (align_age - estaget0_strat,
#     align_val), connected by a thin line showing the disagreement;
#   - labels subjects whose |diff| > extreme_cell_threshold with their
#     subject ID via ggrepel.
plot_extreme_replicate_curves <- function(bs_rep, bt_rep, proc_lab, strata_lab,
                                           strata_tag,
                                           replicate_id, mean_diff_rep,
                                           median_diff_rep,
                                           cell_threshold = EXTREME_CELL_THRESHOLD) {

  # Tolerate missing data defensively
  if (is.null(bs_rep) || nrow(bs_rep) == 0) return(NULL)
  if (is.null(bt_rep) || nrow(bt_rep) == 0) return(NULL)

  # ---- Build per-subject point data ---------------------------------------
  # estdtt0 = align_age - estaget0  (curve-space x-coordinate; positive
  # means subject is past threshold, negative is pre-threshold). Each
  # subject's last-scan val is the y-coordinate; the alignment lookup
  # placed them at (estdtt0, last-scan val) on the curve. The subject's
  # stratum is carried through so the label can identify which
  # stratified curve they were aligned to.
  pts <- bs_rep %>%
    filter(is.finite(estaget0_pooled),
           is.finite(estaget0_strat),
           is.finite(align_age),
           is.finite(align_val)) %>%
    transmute(
      orig_subid,
      stratum = as.character(stratum),
      diff,
      align_val,
      pooled_dt = align_age - estaget0_pooled,
      strat_dt  = align_age - estaget0_strat,
      is_extreme = abs(diff) > cell_threshold,
      lab = sprintf("%s (%s)", orig_subid, stratum)
    )

  if (nrow(pts) == 0) return(NULL)

  # ---- Long-format curve data ---------------------------------------------
  # Treat 'pooled' specially with a fixed dark colour; stratum curves get
  # the project palette indexed by strata_tag ("cohort" or "tracer").
  # Sort by adtime so geom_line connects the points in curve order.
  curves <- bt_rep %>%
    select(model, val, adtime) %>%
    arrange(model, adtime) %>%
    mutate(model_lab = ifelse(model == "pooled", "Pooled", as.character(model)))

  stratum_levels <- setdiff(unique(curves$model_lab), "Pooled")

  # Curve colour palette: pooled dark grey; stratum colours pulled from
  # STRATA_PALETTES[[strata_tag]] (defined near the top of the script as
  # cohort/tracer palettes). Fall back to a fixed neutral if a level
  # name is missing from the palette so unexpected strata still render
  # in distinguishable colours rather than all-grey.
  palette_lookup <- if (!is.null(strata_tag) &&
                        strata_tag %in% names(STRATA_PALETTES))
                      STRATA_PALETTES[[strata_tag]] else NULL
  curve_cols <- c(Pooled = "#222222")
  for (lv in stratum_levels) {
    cc <- if (!is.null(palette_lookup) && lv %in% names(palette_lookup))
            unname(palette_lookup[[lv]]) else NA
    if (is.null(cc) || is.na(cc)) cc <- "#888888"
    curve_cols[lv] <- cc
  }

  # ---- Per-subject disagreement segments -----------------------------------
  # Each subject contributes a segment between pooled_dt and strat_dt at
  # the same align_val. Extreme subjects' segments are coloured to draw
  # the eye; non-extreme are pale.
  seg_data <- pts %>%
    transmute(orig_subid, align_val,
              x = pooled_dt, xend = strat_dt, is_extreme)

  # ---- Plot ---------------------------------------------------------------
  subtitle <- sprintf(
    "Replicate %s | mean_diff_rep = %+.2f yr | median_diff_rep = %+.3f yr | %d subjects (%d with |diff|>%g)",
    replicate_id, mean_diff_rep, median_diff_rep,
    nrow(pts), sum(pts$is_extreme), cell_threshold)

  # Plot extent. Set x-axis to the curves' adtime range with a small
  # pad. Subject points can have estdtt0 values far outside this range
  # (e.g. several hundred years if SILA extrapolated a near-threshold
  # subject via a tiny linear slope at the curve end) - those points
  # would compress the entire curve into a thin vertical strip if
  # plotted directly. Instead we clip the visible x-range to the
  # curve and emit a small text annotation listing clipped subjects.
  x_pad   <- 0.05 * diff(range(curves$adtime, na.rm = TRUE))
  x_lim   <- range(curves$adtime, na.rm = TRUE) + c(-x_pad, x_pad)
  y_pad   <- 0.05 * diff(range(curves$val, na.rm = TRUE))
  y_lim   <- range(curves$val, na.rm = TRUE) + c(-y_pad, y_pad)

  pts <- pts %>%
    mutate(
      pooled_off = pooled_dt < x_lim[1] | pooled_dt > x_lim[2],
      strat_off  = strat_dt  < x_lim[1] | strat_dt  > x_lim[2],
      any_off    = pooled_off | strat_off
    )
  seg_data <- seg_data %>%
    mutate(any_off = x < x_lim[1] | x > x_lim[2] |
                     xend < x_lim[1] | xend > x_lim[2])

  p <- ggplot() +
    # Curves
    geom_line(
      data = curves,
      aes(x = adtime, y = val, colour = model_lab, group = model_lab),
      linewidth = 0.9
    ) +
    scale_colour_manual(values = curve_cols, name = "Model",
                         breaks = c("Pooled", stratum_levels)) +
    # Disagreement segments. Non-extreme are pale grey; extreme are
    # orange to call them out. Drawn before points so points sit on
    # top.
    geom_segment(
      data = seg_data %>% filter(!is_extreme),
      aes(x = x, xend = xend, y = align_val, yend = align_val),
      colour = "grey70", linewidth = 0.25, alpha = 0.5,
      inherit.aes = FALSE
    ) +
    geom_segment(
      data = seg_data %>% filter(is_extreme),
      aes(x = x, xend = xend, y = align_val, yend = align_val),
      colour = "#D55E00", linewidth = 0.4, alpha = 0.7,
      inherit.aes = FALSE
    ) +
    # Pooled position: filled circle, white centre with thin black
    # outline. Extreme subjects get an orange fill.
    geom_point(
      data = pts %>% filter(!is_extreme),
      aes(x = pooled_dt, y = align_val),
      shape = 21, fill = "white", colour = "#444444",
      size = 1.6, stroke = 0.3, inherit.aes = FALSE
    ) +
    geom_point(
      data = pts %>% filter(is_extreme),
      aes(x = pooled_dt, y = align_val),
      shape = 21, fill = "#D55E00", colour = "#7A1A0E",
      size = 2.3, stroke = 0.4, inherit.aes = FALSE
    ) +
    # Strat position: hollow diamond. Same colour convention as the
    # pooled point so the eye reads them as one subject's two views.
    geom_point(
      data = pts %>% filter(!is_extreme),
      aes(x = strat_dt, y = align_val),
      shape = 5, colour = "#444444",
      size = 1.8, stroke = 0.35, inherit.aes = FALSE
    ) +
    geom_point(
      data = pts %>% filter(is_extreme),
      aes(x = strat_dt, y = align_val),
      shape = 5, colour = "#7A1A0E",
      size = 2.5, stroke = 0.6, inherit.aes = FALSE
    )

  # Subject labels for extreme cells. Labels include subid AND stratum
  # in the form "<subid> (<stratum>)" so the figure shows at a glance
  # which stratified curve each subject was aligned to - in a 3-stratum
  # job, extreme cells often cluster in one stratum (the one whose
  # curve diverged) and that pattern is easier to spot when stratum is
  # visible on the label rather than inferred from colour alone.
  # ggrepel if available; else plain geom_text.
  ext <- pts %>% filter(is_extreme)
  if (nrow(ext) > 0) {
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      p <- p + ggrepel::geom_text_repel(
        data = ext,
        aes(x = (pooled_dt + strat_dt) / 2, y = align_val,
            label = lab),
        size = 2.8, colour = "#7A1A0E",
        min.segment.length = 0,
        segment.size = 0.2, segment.colour = "grey50",
        max.overlaps = Inf,
        inherit.aes = FALSE
      )
    } else {
      p <- p + geom_text(
        data = ext,
        aes(x = (pooled_dt + strat_dt) / 2, y = align_val,
            label = lab),
        size = 2.8, colour = "#7A1A0E", vjust = -0.6,
        inherit.aes = FALSE
      )
    }
  }

  # Reference lines + labels
  p <- p +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
    coord_cartesian(xlim = x_lim, ylim = y_lim) +
    labs(
      title    = sprintf("%s | stratified by %s | replicate %s",
                         proc_lab, strata_lab, replicate_id),
      subtitle = subtitle,
      x        = "Time from threshold (years)",
      y        = "Centiloid (val at alignment scan)",
      caption  = "Filled circle = pooled position; hollow diamond = stratified position. Extreme (|diff|>threshold) subjects in orange."
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title    = element_text(face = "bold"),
      plot.subtitle = element_text(colour = "grey30", size = 9),
      plot.caption  = element_text(colour = "grey30", size = 8, hjust = 0),
      legend.position = "top"
    )

  # If any subjects' points fall outside the curve x-range, annotate
  # in the corner with a short list (capped) so the user can still see
  # which subjects produced the extreme |diff| even though their
  # points are off-screen. Format: "<subid> (<stratum>) (pooled_dt -> strat_dt)".
  # NOTE: we build a new column 'annot' here rather than overwriting
  # 'lab' (which is consumed above by the in-plot ggrepel labels).
  off <- pts %>% filter(any_off)
  if (nrow(off) > 0) {
    off <- off %>%
      arrange(desc(abs(diff))) %>%
      mutate(annot = sprintf("%s (%s) (%+.1f -> %+.1f)",
                              orig_subid, stratum, pooled_dt, strat_dt))
    note <- paste0(
      sprintf("%d subject point(s) outside the plotted curve range:\n",
              nrow(off)),
      paste(head(off$annot, 8), collapse = "\n"),
      if (nrow(off) > 8) sprintf("\n... and %d more", nrow(off) - 8) else ""
    )
    p <- p + annotate("text", x = x_lim[1] + x_pad, y = y_lim[2] - y_pad,
                       label = note, hjust = 0, vjust = 1,
                       size = 2.6, colour = "#7A1A0E")
  }

  p
}

# Driver: walk extreme replicates for one (proc, strata, A+ def, metric),
# produce one PNG per extreme replicate. Called from inside the existing
# run_diagnostics_pass loop.
write_extreme_replicate_curves <- function(per_rep, bs_filtered, bt, proc_lab,
                                            strata_lab, strata_tag,
                                            out_subdir, metric_tag) {

  if (is.null(per_rep) || nrow(per_rep) == 0) return(invisible(NULL))
  if (is.null(bt))                            return(invisible(NULL))

  # Identify replicates to plot: |mean_diff_rep| over threshold, capped
  # at MAX_REPS_PER_VARIANT (sorted by |mean_diff_rep| desc so we keep
  # the most extreme). For the absolute metric, the mean is bounded
  # above zero so the threshold catches "magnitude is large"; for
  # signed, it catches "signed mean shifted by more than the threshold".
  ext_reps <- per_rep %>%
    filter(abs(mean_diff_rep) > EXTREME_REP_MEAN_THRESHOLD) %>%
    arrange(desc(abs(mean_diff_rep))) %>%
    slice_head(n = MAX_REPS_PER_VARIANT)

  if (nrow(ext_reps) == 0) return(invisible(NULL))

  # Subfolder name kept SHORT so the deepest output path stays under
  # Windows MAX_PATH = 260 chars. The non-realign output tree
  # (.../R_analysis/eaoa_differences/...) is already 17 chars longer
  # than the realign tree (.../realign_R_analysis/...), and the
  # diagnostics/<proc>_<strata>/ nesting eats most of the remaining
  # headroom. Naming this folder 'curves/' (instead of e.g.
  # 'extreme_rep_curves/') saves 14 chars; with the file basename
  # 'r<id>.png' (saves 2 more) the worst-case path is ~246 chars on
  # the non-realign tree, leaving ~14 chars of margin.
  curves_dir <- file.path(out_subdir, "curves")
  dir.create(curves_dir, showWarnings = FALSE, recursive = TRUE)

  cat(sprintf("    plotting %d extreme-replicate curves (mean_diff > %g)\n",
              nrow(ext_reps), EXTREME_REP_MEAN_THRESHOLD))

  for (i in seq_len(nrow(ext_reps))) {
    rep_id   <- ext_reps$bootstrap[i]
    bs_rep   <- bs_filtered %>% filter(bootstrap == rep_id)
    bt_rep   <- bt %>% filter(bootstrap == rep_id)
    if (nrow(bs_rep) == 0 || nrow(bt_rep) == 0) next

    p <- plot_extreme_replicate_curves(
      bs_rep        = bs_rep,
      bt_rep        = bt_rep,
      proc_lab      = proc_lab,
      strata_lab    = strata_lab,
      strata_tag    = strata_tag,
      replicate_id  = rep_id,
      mean_diff_rep = ext_reps$mean_diff_rep[i],
      median_diff_rep = ext_reps$median_diff_rep[i]
    )
    if (is.null(p)) next

    # File basename: r<id>.png (kept short for Windows MAX_PATH;
    # the directory path identifies proc/strata/A+ def/metric).
    fname <- sprintf("r%s.png", as.character(rep_id))
    suppressWarnings(
      ggsave(file.path(curves_dir, fname), p,
             width = 10, height = 6, dpi = 200)
    )
  }
}


# Top-level driver: run diagnostics for one (apos_def, metric) variant.
# Walks every (proc, strata), produces CSVs and PNGs in
# inference_dir/<apos_def>/<metric>/diagnostics/<proc>_<strata>/.
run_diagnostics_pass <- function(definition_tag, definition_lab, apos_filter_fn,
                                  metric_tag, metric_lab, metric_fn) {

  diag_root <- file.path(inference_dir, definition_tag, metric_tag, "diagnostics")
  dir.create(diag_root, showWarnings = FALSE, recursive = TRUE)

  # Cross-comparison rollup of the per-replicate tables (one big table)
  # is useful for spotting global vs comparison-specific behaviour.
  all_per_rep <- list()
  all_extreme_cells <- list()
  all_subj_diag <- list()

  for (pt in proc_tags) {
    for (st in strata_tags) {
      label <- sprintf("%s | %s", pt, st)
      bs <- all_boot_diffs_slim[[label]]
      ds <- all_ds_list[[label]]
      if (is.null(ds) || is.null(bs)) next

      diag <- compute_inference_diagnostics(
        boot_slim = bs, ds = ds,
        proc_tag = pt, strata_tag = st,
        apos_filter_fn = apos_filter_fn,
        metric_fn      = metric_fn,
        metric_tag     = metric_tag)
      if (is.null(diag)) next

      sub_dir <- file.path(diag_root, sprintf("%s_%s", pt, st))
      dir.create(sub_dir, showWarnings = FALSE, recursive = TRUE)

      # Tag rollup-relevant tables with proc/strata so downstream
      # cross-comparison summaries can identify rows.
      tag_cols <- function(df) df %>% mutate(proc_tag = pt, strata_tag = st)

      write_csv(diag$per_rep        %>% tag_cols(),
                file.path(sub_dir, "per_rep.csv"))
      write_csv(diag$extreme_reps   %>% tag_cols(),
                file.path(sub_dir, "extreme_reps.csv"))
      write_csv(diag$extreme_cells  %>% tag_cols(),
                file.path(sub_dir, "extreme_cells.csv"))
      write_csv(diag$subj_diag      %>% tag_cols(),
                file.path(sub_dir, "subj_diag.csv"))

      # Stash for the cross-comparison rollups (skip per_rep if too big -
      # at 1000 reps x 6 comparisons = 6000 rows it's fine, keep it).
      all_per_rep[[label]]        <- diag$per_rep        %>% tag_cols()
      all_extreme_cells[[label]]  <- diag$extreme_cells  %>% tag_cols()
      all_subj_diag[[label]]      <- diag$subj_diag      %>% tag_cols()

      panel_title <- sprintf("%s | stratified by %s",
                             proc_labels[[pt]], strata_labels[[st]])
      p_hist <- plot_mean_vs_median_hist(diag$per_rep, panel_title, metric_tag)
      if (!is.null(p_hist))
        ggsave(file.path(sub_dir, "hist.png"),
               p_hist, width = 8, height = 5, dpi = 200)

      p_sc <- plot_mean_vs_median_scatter(diag$per_rep, panel_title, metric_tag)
      if (!is.null(p_sc))
        ggsave(file.path(sub_dir, "scatter.png"),
               p_sc, width = 8, height = 6, dpi = 200)

      # Extreme-replicate curve plots. We re-derive the same filtered
      # subset (A+ under this variant, non-outlier, finite diff) that
      # compute_inference_diagnostics() used internally so the points
      # plotted match the per_rep summary exactly. metric_fn is NOT
      # applied here - the curve plot wants the raw signed paired diff
      # (and individual pooled/strat estimates) regardless of metric;
      # the metric only affects which replicates the per_rep table
      # flagged as extreme.
      if (isTRUE(ENABLE_EXTREME_REP_CURVES)) {
        bt <- load_boot_tsila(pt, st)
        if (!is.null(bt)) {
          bs_filtered <- bs %>%
            apos_filter_fn() %>%
            filter(!(is_outlier %in% TRUE),
                   is.finite(diff),
                   is.finite(estaget0_pooled),
                   is.finite(estaget0_strat))
          write_extreme_replicate_curves(
            per_rep      = diag$per_rep,
            bs_filtered  = bs_filtered,
            bt           = bt,
            proc_lab     = proc_labels[[pt]],
            strata_lab   = strata_labels[[st]],
            strata_tag   = st,
            out_subdir   = sub_dir,
            metric_tag   = metric_tag
          )
        }
      }
    }
  }

  # Cross-comparison rollup CSVs at the diagnostics-root level. Same
  # structure as the per-comparison tables, with proc_tag and
  # strata_tag columns. Useful for "which (proc, strata) has the
  # worst tail across all replicates?"
  if (length(all_per_rep) > 0)
    write_csv(bind_rows(all_per_rep),
              file.path(diag_root, "ALL_per_rep.csv"))
  if (length(all_extreme_cells) > 0)
    write_csv(bind_rows(all_extreme_cells),
              file.path(diag_root, "ALL_extreme_cells.csv"))
  if (length(all_subj_diag) > 0)
    write_csv(bind_rows(all_subj_diag),
              file.path(diag_root, "ALL_subj_diag.csv"))

  cat(sprintf("wrote bootstrap diagnostics [%s | %s] -> %s\n",
              definition_lab, metric_lab, diag_root))
}

# Run all four combinations: 2 A+ definitions x 2 metrics (signed, absolute).
# Each writes to its own nested subdirectory of inference_dir.
#
# A+ definitions:
#  1. per_proc          - participant is A+ at last scan UNDER THE PIPELINE
#                         being analysed. Per-proc cohort differs
#                         between procs because CL at the last scan is
#                         proc-specific. Historical default.
#  2. in_all_procs      - participant is A+ at last scan UNDER EVERY PIPELINE.
#                         Fixed common cohort across the three procs;
#                         differences between procs are then attributable
#                         to the model, not to cohort composition.
#                         Strictly smaller cohort.
#
# Metrics:
#  - signed   - mean of (strat - pooled). Tests whether the difference is
#               systematically up or down, on average. Can mask cases
#               where some participants shift up and others down by similar
#               magnitudes (the means cancel).
#  - absolute - mean of |strat - pooled|. Tests the MAGNITUDE of
#               disagreement regardless of direction. Bounded below by
#               0; CI-excludes-zero is no longer a meaningful test
#               (the absolute mean is almost always > 0 whenever participants
#               disagree at all), so the CI is read as a magnitude
#               estimate plus its uncertainty.
apos_defs <- list(
  list(tag = "apos_per_proc",
       lab = "A+ per proc",
       fn  = function(d) d %>% filter(!is.na(apos_label), apos_label == "A+")),
  list(tag = "apos_in_all_procs",
       lab = "A+ under all procs (intersection set)",
       fn  = function(d) d %>% filter(apos_in_all_procs %in% TRUE))
)
metric_defs <- list(
  list(tag = "signed",   lab = "signed",   fn = identity),
  list(tag = "absolute", lab = "absolute", fn = abs)
)

# Collect all CSV outputs in a list for the combined summary.
all_inf_csvs <- list()
for (ad in apos_defs) {
  for (md in metric_defs) {
    res <- run_inference_pass(
      definition_tag = ad$tag, definition_lab = ad$lab, apos_filter_fn = ad$fn,
      metric_tag     = md$tag, metric_lab     = md$lab, metric_fn      = md$fn)
    if (!is.null(res))
      all_inf_csvs[[paste(ad$tag, md$tag, sep = "_")]] <- res

    # Diagnostics: where do the bootstrap tail values come from? Same
    # filtering/transform as the inference pass above, but emits the
    # per-replicate and per-(subject, replicate) diagnostic tables and
    # plots described in the helper definitions. Diagnostics are
    # computed for each (A+ def x metric) variant separately because
    # the metric transform (identity vs abs) changes which cells look
    # "extreme".
    run_diagnostics_pass(
      definition_tag = ad$tag, definition_lab = ad$lab, apos_filter_fn = ad$fn,
      metric_tag     = md$tag, metric_lab     = md$lab, metric_fn      = md$fn)
  }
}

# ---- Combined summary across all (A+ definition x metric) variants ------
# Single CSV at the top level of inference_dir making the four variants
# easy to diff side by side. apos_definition + metric columns key the rows.
combined <- bind_rows(all_inf_csvs)
if (nrow(combined) > 0) {
  write_csv(combined, file.path(inference_dir,
    "paired_inference_mean_diff_BOTH_apos_definitions.csv"))
  cat("wrote combined inference CSV across all A+ definitions x metrics\n")
}

# =============================================================================
# 6.  CROSS-COMPARISON ROLLUP
# =============================================================================

if (length(all_subj_stats) > 0) {
  rollup_subj <- bind_rows(all_subj_stats)
  rollup_lvl  <- bind_rows(all_lvl_stats)

  write_csv(rollup_subj, file.path(out_dir, "ALL_comparisons_participant_summary.csv"))
  write_csv(rollup_lvl,  file.path(out_dir, "ALL_comparisons_level_summary.csv"))

  # Cross-comparison overview - A+ participants only, broken out by stratum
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
    geom_text(aes(label = sprintf("%.1f%%\n(n=%d)", pct_materially, n_participants)),
              size = 2.8) +
    scale_fill_gradient(low = "#F7F7F7", high = "#B2182B",
                        name = "Materially\ndifferent (%)") +
    facet_wrap(~ strata_label, scales = "free_x", nrow = 1) +
    labs(
      title    = "Overview: % of A+ participants materially affected by stratification",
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
      "  ", file.path(out_dir, "ALL_comparisons_participant_summary.csv"), "\n",
      "  ", file.path(out_dir, "ALL_comparisons_level_summary.csv"), "\n",
      "  ", file.path(out_dir, "00_OVERVIEW_pct_materially.png"), "\n")
}

cat("\nAll analyses complete. Outputs in:\n  ", out_dir, "\n")
