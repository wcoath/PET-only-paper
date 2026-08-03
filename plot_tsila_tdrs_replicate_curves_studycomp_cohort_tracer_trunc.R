###############################################################################
# plot_tsila_replicate_curves.R
#
# Plots the SILA value-vs-time curves (tsila) AND the discrete rate-sampling
# curves (tdrs: rate-vs-val and proportion-positive-vs-val) from the paired
# bootstrap output, overlaying the pooled model and each stratum-level model
# on the same panel.
#
# For every plot the CENTRAL LINE per model is taken from the matching
# SINGLE-RUN (full-sample) output of sila_studycomp_strata_paired_single.m,
# NOT the bootstrap median. The bootstrap is only used for the 95%
# percentile band / spaghetti. This way the central trace is the point
# estimate on the actual data and the band shows resample variability around
# that point estimate, rather than a bootstrap-derived central tendency that
# can drift from the model-on-real-data fit.
#
# Three plot families, each produced as a single 3 x 2 composite
# covering all processing pipelines and both stratifiers:
#   - columns: processing pipeline (TEMPOS-WC, TEMPOS-COMP, Study-specific)
#   - rows:    stratifier (cohort on top, tracer on bottom)
#
#   tsila  (value vs time):
#     replicates  - thin replicate lines + single-run central line
#     band        - 95% percentile band + single-run central line
#
#   tdrs_rate    (rate vs val):
#     replicates  - thin replicate lines + single-run central line
#     band        - 95% percentile band + single-run central line
#
#   tdrs_proppos (npos/tot vs val):
#     replicates  - thin replicate lines + single-run central line
#     band        - 95% percentile band + single-run central line
#
# Outputs land in <boot_dir>/R_analysis/tsila_curves/<...>.
#
# Author: William Coath
# Date:   2026-05-21
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(purrr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

# =============================================================================
# 0.  CONFIG  (paths mirror analyse_curve_differences.R)
# =============================================================================

boot_dir   <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/stratified_paired_bootstrap_cohort_tracer_trunc"
# Single-run (point-estimate) outputs from sila_studycomp_strata_paired_single.m.
# By default the single-pass wrapper writes into the same directory as the
# bootstrap; if you point it elsewhere, change single_dir below.
single_dir <- boot_dir
out_dir    <- file.path(boot_dir, "R_analysis", "tsila_curves")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Demographics CSV - used for A+ counts in the legend (consistent with
# analyse_curve_differences.R).
demog_file <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_studycomparison_demog.csv"

# Threshold (matches MATLAB cp = 20).
pos_threshold <- 20

proc_tags    <- c("study", "wc", "wcwm")
proc_labels  <- c(study = "Study-specific", wc = "TEMPOS-WC", wcwm = "TEMPOS-COMP")
strata_tags  <- c("cohort", "tracer")
strata_labels <- c(cohort = "Cohort",
                   tracer = "Tracer")

# Plot range for adtime (years from threshold). The MATLAB integration
# terminates wherever rate sign flips or replicate counts fall below 2,
# so per-replicate ranges differ; clip the panels to this shared window
# so one outlier replicate doesn't stretch the x-axis.
adtime_xlim <- c(-20, 50)

# Plot range for val (Centiloid) on the tdrs panels. Snapped to integer
# Centiloid units; widen if your data extends beyond. Anything outside
# this is clipped at draw time (no extrapolation).
val_xlim <- c(-25, 210)

# Common adtime grid used for the median/band overlay. Slightly denser
# than the curve-difference script's grid since this overlay carries
# the visual weight of the "average curve".
grid_step    <- 0.25
adtime_grid  <- seq(adtime_xlim[1], adtime_xlim[2], by = grid_step)
# Val grid for the tdrs CI band. Step matches grid_step for a comparable
# visual density across the y vs val and y vs adtime panels.
val_grid     <- seq(val_xlim[1], val_xlim[2], by = grid_step)

# Rows with tot < min_tot are dropped from the proportion-positive
# computation - npos/tot is unstable on a handful of subjects.
min_tot <- 2

# Replicate thinning: at B = 1000 every panel becomes a black wall of
# overlapping lines that rasterises to a slow / huge PNG. Sample down to
# this many replicates per (proc x stratifier x model) for the replicate
# lines. The percentile band overlay is still computed on ALL replicates.
max_replicates_to_plot <- 1000

# Coverage masking on the percentile band overlay - replicates' modelled
# ranges differ, so query points near the edges of the modelled range
# may have only a handful of contributing replicates. Below this
# fraction of replicates we set the band to NA so the ribbon terminates
# naturally rather than wandering off into noise.
min_coverage <- 0.10

# =============================================================================
# 1.  PALETTE + RELABEL  (kept in sync with analyse_curve_differences.R)
# =============================================================================

COHORT_COLS <- c(ADNI   = "#0072B2", OASIS  = "#D55E00",
                 WISC   = "#009E73")
TRACER_COLS <- c(FBP = "#CC79A7", PIB = "#E69F00", FBB = "#56B4E9")
STRATA_PALETTES <- list(cohort = COHORT_COLS,
                        tracer = TRACER_COLS)
# Pooled model gets a neutral grey - distinguishes it visually from any
# of the stratum palettes (none of which uses pure greys).
POOLED_COL  <- "#4D4D4D"

# Cohort and tracer raw strings come from MATLAB as uppercase
# abbreviations (ADNI / OASIS / WISC / FBP / PIB / FBB); no case-fixing
# needed, just wrap in factor() so legends keep a stable alphabetical
# order that matches the palette name order above.
relabel_stratum <- function(x, strata_tag) {
  factor(as.character(x))
}

resolve_palette <- function(strata_tag, levels_present) {
  pal <- STRATA_PALETTES[[strata_tag]]
  if (is.null(pal)) return(NULL)
  matched <- pal[match(tolower(levels_present), tolower(names(pal)))]
  names(matched) <- levels_present
  matched
}

inside_legend_theme <- function(pos = c(0.02, 0.98),
                                just = c("left", "top")) {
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
    legend.spacing.y        = unit(0.05, "cm")
  )
}

# =============================================================================
# 2.  LOADERS  (bootstrap + single-run)
# =============================================================================

# Generic loader: read a CSV from a directory if it exists, relabel the
# stratum-model rows to canonical names, and tag with proc/strata. The
# bootstrap files contain a `bootstrap` column (1..B); the single-run
# files do not (one fit per model, no replicates).
load_csv_relabel <- function(dir, fname, proc_tag, strata_tag) {
  fp <- file.path(dir, fname)
  if (!file.exists(fp)) {
    message("Missing: ", basename(fp))
    return(NULL)
  }
  # Alias the function argument to a local scalar that can't be shadowed
  # by a column of the same name inside mutate()'s data mask. Adding
  # `strata_tag = strata_tag` as a COLUMN below means a subsequent
  # `relabel_stratum(model, strata_tag)` inside mutate() would resolve
  # `strata_tag` to that column (length = nrow), triggering
  # "the condition has length > 1" inside relabel_stratum's if(). Same
  # reasoning for proc_tag, kept for consistency.
  .strata_tag <- strata_tag
  .proc_tag   <- proc_tag

  bt <- read_csv(fp, show_col_types = FALSE) %>%
    mutate(proc_tag = .proc_tag, strata_tag = .strata_tag)
  if (!"model" %in% names(bt)) {
    message("No `model` column in: ", basename(fp))
    return(NULL)
  }
  bt %>%
    mutate(model = ifelse(model == "pooled",
                          "Pooled",
                          as.character(relabel_stratum(model, .strata_tag))))
}

# Bootstrap tsila (B replicates, value vs adtime).
load_boot_tsila <- function(proc_tag, strata_tag) {
  load_csv_relabel(
    boot_dir,
    sprintf("%s_%s_studycomp_fulldata_paired_boot_tsila.csv",
            proc_tag, strata_tag),
    proc_tag, strata_tag
  )
}

# Bootstrap tdrs (B replicates, rate / npos / tot vs val).
load_boot_tdrs <- function(proc_tag, strata_tag) {
  load_csv_relabel(
    boot_dir,
    sprintf("%s_%s_studycomp_fulldata_paired_boot_tdrs.csv",
            proc_tag, strata_tag),
    proc_tag, strata_tag
  )
}

# Single-run tsila (one fit per model, point estimate).
load_single_tsila <- function(proc_tag, strata_tag) {
  load_csv_relabel(
    single_dir,
    sprintf("%s_%s_studycomp_fulldata_single_tsila.csv",
            proc_tag, strata_tag),
    proc_tag, strata_tag
  )
}

# Single-run tdrs (one fit per model, point estimate).
load_single_tdrs <- function(proc_tag, strata_tag) {
  load_csv_relabel(
    single_dir,
    sprintf("%s_%s_studycomp_fulldata_single_tdrs.csv",
            proc_tag, strata_tag),
    proc_tag, strata_tag
  )
}

# =============================================================================
# 3.  HELPERS  (interpolation, banding, thinning, palette)
# =============================================================================

# Linear interpolation of one curve onto a query grid. Returns NA outside
# the modelled range (no extrapolation).
interp_safe <- function(x, y, xout) {
  ok <- !is.na(x) & !is.na(y)
  x <- x[ok]; y <- y[ok]
  if (length(unique(x)) < 2) return(rep(NA_real_, length(xout)))
  approx(x = x, y = y, xout = xout, rule = 1, ties = "ordered")$y
}

# Generic 95% percentile band builder. For each model + bootstrap pair,
# interpolate y_col onto x_grid; then per (model, x) compute the 2.5/97.5
# percentile of the replicate values. Coverage = fraction of replicates
# with a non-NA value at each grid point; values where coverage <
# min_cov are masked to NA so the ribbon terminates naturally in sparse
# regions. The bootstrap median is also returned for diagnostic use, but
# the central trace on the plot comes from the single-run data, not from
# this column.
build_band <- function(bt, x_col, y_col, xgrid, min_cov = min_coverage) {
  bt %>%
    select(bootstrap, model, all_of(c(x_col, y_col))) %>%
    rename(x_in = all_of(x_col), y_in = all_of(y_col)) %>%
    arrange(model, bootstrap, x_in) %>%
    group_by(model, bootstrap) %>%
    summarise(
      grid_x = list(xgrid),
      grid_y = list(interp_safe(x_in, y_in, xgrid)),
      .groups = "drop"
    ) %>%
    unnest(c(grid_x, grid_y)) %>%
    rename(x = grid_x, y = grid_y) %>%
    group_by(model, x) %>%
    summarise(
      n_rep_total  = n(),
      n_rep_paired = sum(!is.na(y)),
      coverage     = n_rep_paired / n_rep_total,
      median_y     = median(y, na.rm = TRUE),
      lower_y      = quantile(y, 0.025, na.rm = TRUE),
      upper_y      = quantile(y, 0.975, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(across(c(median_y, lower_y, upper_y),
                  ~ if_else(coverage < min_cov, NA_real_, .x)))
}

# Build a single-run "central line" data frame ready for plotting. Each
# row is (model, x, y) with NA where the model didn't reach. No grid
# resampling - we plot the raw single-run curve directly so the reader
# sees the actual model output, not a re-interpolated version.
build_single_line <- function(ss, x_col, y_col) {
  if (is.null(ss) || nrow(ss) == 0) return(NULL)
  ss %>%
    select(model, all_of(c(x_col, y_col))) %>%
    rename(x = all_of(x_col), y = all_of(y_col)) %>%
    filter(!is.na(x), !is.na(y))
}

# Thin replicates to plot. Samples up to max_replicates_to_plot per
# model without replacement. The original bootstrap index is kept so
# replicate lines retain their per-fit grouping.
thin_replicates <- function(bt, n_keep = max_replicates_to_plot) {
  bt %>%
    group_by(model) %>%
    group_modify(function(d, k) {
      reps <- unique(d$bootstrap)
      if (length(reps) <= n_keep) return(d)
      keep <- sample(reps, n_keep, replace = FALSE)
      d %>% filter(bootstrap %in% keep)
    }) %>%
    ungroup()
}

# Build colour vector for the panel. Pooled is grey; stratum levels use
# the canonical strata palette. Returned in factor order so legend reads
# pooled first, then stratum levels in their canonical order.
build_model_palette <- function(strata_tag, stratum_levels) {
  strat_cols <- resolve_palette(strata_tag, stratum_levels)
  c(Pooled = POOLED_COL, strat_cols)
}

# Stratum-level factor builder that puts "pooled" first and orders the
# stratum levels by their canonical relabel_stratum() ordering. Used to
# control colour-scale and legend order on the panel.
make_model_factor <- function(x, stratum_levels) {
  factor(x, levels = c("Pooled", stratum_levels))
}

# Format the legend labels with per-stratum A+ subject counts so group
# size is readable from the figure. Pooled is annotated with the total
# across all strata for the same comparison.
format_legend_labels <- function(levels_present, n_by_model) {
  if (is.null(n_by_model)) return(levels_present)
  n_lookup <- setNames(n_by_model$n, as.character(n_by_model$model))
  vapply(levels_present, function(lv) {
    if (lv %in% names(n_lookup) && !is.na(n_lookup[lv])) {
      sprintf("%s (A+ n=%d)", lv, unname(n_lookup[lv]))
    } else lv
  }, character(1))
}

# Centralised "what stratum levels are present and in what order?"
# computation - used in every panel builder so panel ordering is
# identical across the tsila / tdrs_rate / tdrs_proppos families.
resolve_stratum_order <- function(bt, strata_tag) {
  models_present <- unique(bt$model)
  stratum_levels <- setdiff(models_present, "Pooled")
  ref_levels     <- levels(relabel_stratum(stratum_levels, strata_tag))
  intersect(ref_levels, stratum_levels)
}

# =============================================================================
# 4.  A+ COUNTS BY MODEL  (from demographics)
# =============================================================================
# Derive per-(proc, subid) A+ status at the alignment scan (= most
# recent), then count per stratum level. Used to annotate the legend
# labels exactly like analyse_curve_differences.R does. Pooled counts
# = total A+ in that proc x stratifier comparison.

if (!file.exists(demog_file))
  stop("demog_file not found: ", demog_file)
demog <- read_csv(demog_file, show_col_types = FALSE) %>%
  rename(age = pet_age, val = cl) %>%
  filter(drop_flag==0)

alignment_status <- demog %>%
  group_by(proc, subid) %>%
  slice_max(age, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(proc, subid,
            apos_at_align = val >= pos_threshold)

build_n_by_model <- function(proc_tag, strata_tag) {
  proc_label_val <- proc_labels[[proc_tag]]
  apos_subjects <- alignment_status %>%
    filter(proc == proc_label_val, apos_at_align) %>%
    pull(subid)
  if (length(apos_subjects) == 0) return(NULL)

  proc_demog <- demog %>% filter(proc == proc_label_val)
  if (strata_tag == "tracer") {
    sub_strata <- proc_demog %>%
      group_by(subid) %>%
      slice_max(age, n = 1, with_ties = FALSE) %>%
      ungroup() %>%
      transmute(subid, stratum = tracer)
  } else {
    # Only cohort uses this generic path now (tracer handled above);
    # the col_candidates list is kept as a tiny lookup so adding a new
    # demographic stratifier later is a one-line change.
    col_candidates <- list(
      cohort    = c("cohort")
    )[[strata_tag]]
    col <- intersect(col_candidates, names(proc_demog))[1]
    if (is.na(col)) {
      message(sprintf(
        "  no demographic column for %s in proc %s (looked for: %s); skipping legend n",
        strata_tag, proc_label_val,
        paste(col_candidates, collapse = ", ")))
      return(NULL)
    }
    sub_strata <- proc_demog %>%
      group_by(subid) %>%
      summarise(stratum = first(na.omit(.data[[col]])), .groups = "drop")
  }

  n_by_lvl <- sub_strata %>%
    filter(subid %in% apos_subjects, !is.na(stratum)) %>%
    mutate(stratum = relabel_stratum(stratum, strata_tag)) %>%
    group_by(stratum) %>%
    summarise(n = n(), .groups = "drop") %>%
    rename(model = stratum) %>%
    mutate(model = as.character(model))

  bind_rows(
    tibble(model = "Pooled", n = length(apos_subjects)),
    n_by_lvl
  )
}

# =============================================================================
# 5.  PANEL BUILDERS  (one family per data source)
#
# Each family has two variants: replicates-spaghetti and percentile-band.
# In every variant the CENTRAL LINE comes from the single-run output, NOT
# the bootstrap median. The bootstrap provides only the spaghetti or the
# 95% band around the central trace.
# =============================================================================

# ---- Shared layer factories ------------------------------------------------

# Reference lines used across families. tsila panels get vline(0) +
# hline(pos_threshold); tdrs panels get vline(pos_threshold) and
# optionally hline(0) for rate or hline(0.5)/hline(1) bounds for
# proportion positive.
ref_lines_tsila <- function() {
  list(
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45",
               linewidth = 0.4),
    geom_hline(yintercept = pos_threshold, linetype = "dashed",
               colour = "grey45", linewidth = 0.4)
  )
}
ref_lines_tdrs_rate <- function() {
  list(
    geom_vline(xintercept = pos_threshold, linetype = "dashed",
               colour = "grey45", linewidth = 0.4),
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45",
               linewidth = 0.4)
  )
}
ref_lines_tdrs_proppos <- function() {
  list(
    geom_vline(xintercept = pos_threshold, linetype = "dashed",
               colour = "grey45", linewidth = 0.4),
    geom_hline(yintercept = 0.5, linetype = "dotted", colour = "grey60",
               linewidth = 0.4)
  )
}

# Pull together a panel from the standardised long-format inputs. Used
# by ALL six panel builders below so styling and legend behaviour stay
# locked across families.
#
#   bt_thin    - thinned replicate lines in (model, x, y) form, or NULL
#                if we don't want spaghetti.
#   band       - percentile band in (model, x, lower_y, upper_y) form,
#                or NULL if we don't want a ribbon.
#   single_line- single-run central line in (model, x, y) form. REQUIRED.
#                Pooled drawn slightly thicker on top.
#   pal        - named colour vector indexed by model factor level.
#   xlim       - 2-vector for coord_cartesian xlim.
#   x_lab/y_lab- axis labels.
#   ref_lines  - list of geoms (vline / hline) for reference markers.
#   legend_labels - named labels for the colour scale (with A+ counts).
assemble_panel <- function(bt_thin     = NULL,
                           band        = NULL,
                           single_line,
                           pal,
                           xlim, ylim   = NULL,
                           x_lab, y_lab,
                           ref_lines,
                           legend_labels) {

  levels_present <- levels(single_line$model)

  p <- ggplot()

  # Replicate spaghetti (optional)
  if (!is.null(bt_thin) && nrow(bt_thin) > 0) {
    p <- p + geom_line(
      data = bt_thin,
      aes(x = x, y = y,
          group = interaction(bootstrap, model),
          colour = model),
      alpha = 0.06, linewidth = 0.3
    )
  }

  # 95% percentile band (optional)
  if (!is.null(band) && nrow(band) > 0) {
    p <- p + geom_ribbon(
      data = band %>% filter(!is.na(lower_y), !is.na(upper_y)),
      aes(x = x, ymin = lower_y, ymax = upper_y,
          fill = model, group = model),
      alpha = 0.15, colour = NA
    )
  }

  # Reference lines BEFORE the single-run line so the line sits on top.
  for (g in ref_lines) p <- p + g

  # Single-run central line. Stratum levels drawn first, pooled drawn on
  # top so it never sits hidden behind a stratum line of the same value.
  p <- p +
    geom_line(
      data = single_line %>% filter(model != "Pooled"),
      aes(x = x, y = y, colour = model, group = model),
      linewidth = 1.0
    ) +
    geom_line(
      data = single_line %>% filter(model == "Pooled"),
      aes(x = x, y = y, colour = model, group = model),
      linewidth = 1.3
    )

  p <- p +
    scale_colour_manual(values = pal,
                        breaks = levels_present,
                        labels = legend_labels,
                        name   = "Model") +
    scale_fill_manual(values = pal,
                      breaks = levels_present,
                      labels = legend_labels,
                      name   = "Model",
                      guide  = "none") +
    coord_cartesian(xlim = xlim, ylim = ylim) +
    labs(x = x_lab, y = y_lab) +
    theme_bw(base_size = 11) +
    inside_legend_theme() +
    theme(plot.title = element_text(face = "bold", size = 12),
          axis.title = element_text(size = 11))
  p
}

# ---- tsila panels (value vs adtime) ----------------------------------------

panel_tsila_replicates <- function(bt, ss, strata_tag, n_by_model = NULL) {
  if (is.null(bt) || nrow(bt) == 0) return(NULL)
  if (is.null(ss) || nrow(ss) == 0) {
    message("    No single-run tsila for this combo - skipping central line.")
    return(NULL)
  }

  bt_thin <- thin_replicates(bt) %>% rename(x = adtime, y = val)

  stratum_levels <- resolve_stratum_order(bt, strata_tag)
  bt_thin   <- bt_thin %>% mutate(model = make_model_factor(model, stratum_levels))

  sline <- build_single_line(ss, "adtime", "val") %>%
    mutate(model = make_model_factor(model, stratum_levels))

  pal <- build_model_palette(strata_tag, stratum_levels)
  legend_labels <- format_legend_labels(levels(sline$model), n_by_model)

  assemble_panel(
    bt_thin     = bt_thin,
    band        = NULL,
    single_line = sline,
    pal         = pal,
    xlim        = adtime_xlim,
    x_lab       = "Time from threshold (years)",
    y_lab       = "Centiloid",
    ref_lines   = ref_lines_tsila(),
    legend_labels = legend_labels
  )
}

panel_tsila_band <- function(bt, ss, strata_tag, n_by_model = NULL) {
  if (is.null(bt) || nrow(bt) == 0) return(NULL)
  if (is.null(ss) || nrow(ss) == 0) {
    message("    No single-run tsila for this combo - skipping central line.")
    return(NULL)
  }

  band <- build_band(bt, "adtime", "val", adtime_grid)

  stratum_levels <- resolve_stratum_order(bt, strata_tag)
  band  <- band %>% mutate(model = make_model_factor(model, stratum_levels))

  sline <- build_single_line(ss, "adtime", "val") %>%
    mutate(model = make_model_factor(model, stratum_levels))

  pal <- build_model_palette(strata_tag, stratum_levels)
  legend_labels <- format_legend_labels(levels(sline$model), n_by_model)

  assemble_panel(
    bt_thin     = NULL,
    band        = band,
    single_line = sline,
    pal         = pal,
    xlim        = adtime_xlim,
    x_lab       = "Time from threshold (years)",
    y_lab       = "Centiloid",
    ref_lines   = ref_lines_tsila(),
    legend_labels = legend_labels
  )
}

# ---- tdrs rate panels (rate vs val) ----------------------------------------

panel_tdrs_rate_replicates <- function(bt, ss, strata_tag, n_by_model = NULL) {
  if (is.null(bt) || nrow(bt) == 0) return(NULL)
  if (is.null(ss) || nrow(ss) == 0) {
    message("    No single-run tdrs for this combo - skipping central line.")
    return(NULL)
  }

  bt_thin <- thin_replicates(bt) %>% rename(x = val, y = rate)

  stratum_levels <- resolve_stratum_order(bt, strata_tag)
  bt_thin <- bt_thin %>% mutate(model = make_model_factor(model, stratum_levels))

  sline <- build_single_line(ss, "val", "rate") %>%
    mutate(model = make_model_factor(model, stratum_levels))

  pal <- build_model_palette(strata_tag, stratum_levels)
  legend_labels <- format_legend_labels(levels(sline$model), n_by_model)

  assemble_panel(
    bt_thin     = bt_thin,
    band        = NULL,
    single_line = sline,
    pal         = pal,
    xlim        = val_xlim,
    x_lab       = "Centiloid",
    y_lab       = "Rate (Centiloid/yr)",
    ref_lines   = ref_lines_tdrs_rate(),
    legend_labels = legend_labels
  )
}

panel_tdrs_rate_band <- function(bt, ss, strata_tag, n_by_model = NULL) {
  if (is.null(bt) || nrow(bt) == 0) return(NULL)
  if (is.null(ss) || nrow(ss) == 0) {
    message("    No single-run tdrs for this combo - skipping central line.")
    return(NULL)
  }

  band <- build_band(bt, "val", "rate", val_grid)

  stratum_levels <- resolve_stratum_order(bt, strata_tag)
  band <- band %>% mutate(model = make_model_factor(model, stratum_levels))

  sline <- build_single_line(ss, "val", "rate") %>%
    mutate(model = make_model_factor(model, stratum_levels))

  pal <- build_model_palette(strata_tag, stratum_levels)
  legend_labels <- format_legend_labels(levels(sline$model), n_by_model)

  assemble_panel(
    bt_thin     = NULL,
    band        = band,
    single_line = sline,
    pal         = pal,
    xlim        = val_xlim,
    x_lab       = "Centiloid",
    y_lab       = "Rate (Centiloid/yr)",
    ref_lines   = ref_lines_tdrs_rate(),
    legend_labels = legend_labels
  )
}

# ---- tdrs proportion-positive panels (npos/tot vs val) ---------------------

# Proportion positive computed on the fly; tot must be >= min_tot or
# the row is dropped (single-subject points are not informative).
add_proppos <- function(df, drop_low_tot = TRUE) {
  if (is.null(df) || nrow(df) == 0) return(df)
  out <- df %>%
    mutate(proppos = ifelse(!is.na(tot) & tot > 0, npos / tot, NA_real_))
  if (drop_low_tot) {
    out <- out %>% filter(!is.na(tot), tot >= min_tot)
  }
  out
}

panel_tdrs_proppos_replicates <- function(bt, ss, strata_tag, n_by_model = NULL) {
  if (is.null(bt) || nrow(bt) == 0) return(NULL)
  if (is.null(ss) || nrow(ss) == 0) {
    message("    No single-run tdrs for this combo - skipping central line.")
    return(NULL)
  }

  bt_pp <- add_proppos(bt)
  ss_pp <- add_proppos(ss)

  if (nrow(bt_pp) == 0 || nrow(ss_pp) == 0) {
    message("    All rows dropped by tot >= ", min_tot, " filter; skipping proppos panel.")
    return(NULL)
  }

  bt_thin <- thin_replicates(bt_pp) %>% rename(x = val, y = proppos)

  stratum_levels <- resolve_stratum_order(bt_pp, strata_tag)
  bt_thin <- bt_thin %>% mutate(model = make_model_factor(model, stratum_levels))

  sline <- build_single_line(ss_pp, "val", "proppos") %>%
    mutate(model = make_model_factor(model, stratum_levels))

  pal <- build_model_palette(strata_tag, stratum_levels)
  legend_labels <- format_legend_labels(levels(sline$model), n_by_model)

  assemble_panel(
    bt_thin     = bt_thin,
    band        = NULL,
    single_line = sline,
    pal         = pal,
    xlim        = val_xlim,
    ylim        = c(0, 1),
    x_lab       = "Centiloid",
    y_lab       = "Proportion with positive slope (npos / tot)",
    ref_lines   = ref_lines_tdrs_proppos(),
    legend_labels = legend_labels
  )
}

panel_tdrs_proppos_band <- function(bt, ss, strata_tag, n_by_model = NULL) {
  if (is.null(bt) || nrow(bt) == 0) return(NULL)
  if (is.null(ss) || nrow(ss) == 0) {
    message("    No single-run tdrs for this combo - skipping central line.")
    return(NULL)
  }

  bt_pp <- add_proppos(bt)
  ss_pp <- add_proppos(ss)

  if (nrow(bt_pp) == 0 || nrow(ss_pp) == 0) {
    message("    All rows dropped by tot >= ", min_tot, " filter; skipping proppos panel.")
    return(NULL)
  }

  band <- build_band(bt_pp, "val", "proppos", val_grid)

  stratum_levels <- resolve_stratum_order(bt_pp, strata_tag)
  band <- band %>% mutate(model = make_model_factor(model, stratum_levels))

  sline <- build_single_line(ss_pp, "val", "proppos") %>%
    mutate(model = make_model_factor(model, stratum_levels))

  pal <- build_model_palette(strata_tag, stratum_levels)
  legend_labels <- format_legend_labels(levels(sline$model), n_by_model)

  assemble_panel(
    bt_thin     = NULL,
    band        = band,
    single_line = sline,
    pal         = pal,
    xlim        = val_xlim,
    ylim        = c(0, 1),
    x_lab       = "Centiloid",
    y_lab       = "Proportion with positive slope (npos / tot)",
    ref_lines   = ref_lines_tdrs_proppos(),
    legend_labels = legend_labels
  )
}

# =============================================================================
# 6.  MAIN LOOP - one 3x2 composite per (plot family x variant)
# =============================================================================
#
# Layout: 3 columns (proc: wc | wcwm | study) x 2 rows (stratifier:
# cohort on top, tracer on bottom). One composite per (family, variant)
# combination so you can compare cohort and tracer divergence across all
# three processing pipelines on a single sheet.
#
# Panel ordering: wrap_plots(ncol = 3) lays cells out row-major from the
# panel list, so we feed it in
# [cohort_wc, cohort_wcwm, cohort_study, tracer_wc, tracer_wcwm, tracer_study]
# order. Each panel keeps its inside legend because the A+ n annotations
# are pipeline-specific and not redundant across the row.

set.seed(20260520)  # reproducible thinning

# Driver table: each row defines one composite. boot_loader and
# single_loader return data in the same form (model + native columns);
# panel_fn is the panel builder; composite_title_frag is the descriptive
# text inserted into the patchwork annotation title.
families <- tibble::tribble(
  ~family,         ~variant,      ~boot_loader,        ~single_loader,        ~panel_fn,                     ~composite_title_frag,
  "tsila",         "replicates",  load_boot_tsila,     load_single_tsila,     panel_tsila_replicates,         "SILA value vs. time - replicate curves",
  "tsila",         "band",        load_boot_tsila,     load_single_tsila,     panel_tsila_band,               "SILA value vs. time - single-run + 95%% band",
  "tdrs_rate",     "replicates",  load_boot_tdrs,      load_single_tdrs,      panel_tdrs_rate_replicates,     "TDRS rate vs. value - replicate curves",
  "tdrs_rate",     "band",        load_boot_tdrs,      load_single_tdrs,      panel_tdrs_rate_band,           "TDRS rate vs. value - single-run + 95%% band",
  "tdrs_proppos",  "replicates",  load_boot_tdrs,      load_single_tdrs,      panel_tdrs_proppos_replicates,  "TDRS proportion positive vs. value - replicate curves",
  "tdrs_proppos",  "band",        load_boot_tdrs,      load_single_tdrs,      panel_tdrs_proppos_band,        "TDRS proportion positive vs. value - single-run + 95%% band"
)

for (i in seq_len(nrow(families))) {
  fam <- families$family[i]
  var <- families$variant[i]
  boot_loader   <- families$boot_loader[[i]]
  single_loader <- families$single_loader[[i]]
  panel_fn      <- families$panel_fn[[i]]
  title_frag    <- families$composite_title_frag[i]

  cat(sprintf("\n=== %s | %s ===\n", fam, var))

  # Build panels keyed by sprintf("%s_%s", strata, proc) so we can
  # order them deterministically before wrap_plots regardless of any
  # missing cells.
  panels <- list()
  for (st in strata_tags) {
    for (pt in proc_tags) {
      label <- sprintf("%s | %s | %s | %s", pt, fam, var, st)
      cat(sprintf("--- %s ---\n", label))

      bt <- boot_loader(pt, st)
      ss <- single_loader(pt, st)
      if (is.null(bt)) {
        cat("  bootstrap file missing - skipping panel.\n")
        next
      }

      n_rep <- length(unique(bt$bootstrap))
      n_mod <- length(unique(bt$model))
      cat(sprintf("  %d replicates | %d models (%s)\n",
                  n_rep, n_mod, paste(unique(bt$model), collapse = ", ")))

      n_by_model <- build_n_by_model(pt, st)
      pn <- panel_fn(bt, ss, st, n_by_model)
      if (!is.null(pn)) {
        # Compact per-cell title: stratifier (anchors the row) then
        # processing pipeline (varies along the column).
        cell_title <- sprintf("%s - %s",
                              strata_labels[[st]], proc_labels[[pt]])
        panels[[sprintf("%s_%s", st, pt)]] <- pn + ggtitle(cell_title)
      }
    }
  }

  if (length(panels) == 0) {
    cat("  no panels rendered for this composite - skipping write.\n")
    next
  }

  # Enforce row-major ordering for wrap_plots: cohort row first (all
  # 3 procs left-to-right), then tracer row. Missing cells (e.g. a
  # bootstrap file that wasn't on disk) are simply omitted; patchwork
  # will collapse the missing cell rather than crash, but the visual
  # result is a partial row.
  desired_order <- unlist(lapply(strata_tags, function(s) {
    sprintf("%s_%s", s, proc_tags)
  }))
  desired_order <- desired_order[desired_order %in% names(panels)]
  panels_ord <- panels[desired_order]

  comp <- wrap_plots(panels_ord, ncol = 3) #+
    # plot_annotation(
    #   title = sprintf(title_frag),
    #   theme = theme(plot.title = element_text(face = "bold", size = 14))
    # )

  out_file <- file.path(out_dir,
    sprintf("composite_%s_%s.png", fam, var))
  ggsave(out_file, comp, width = 18, height = 10, dpi = 200)
  cat(sprintf("  wrote: %s\n", basename(out_file)))
}

cat(sprintf("\nAll done. Outputs in:\n  %s\n", out_dir))
