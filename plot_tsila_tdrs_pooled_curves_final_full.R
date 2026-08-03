###############################################################################
# plot_tsila_tdrs_pooled_curves_final_full.R
#
# Pooled-only companion to
# plot_tsila_tdrs_replicate_curves_studycomp_cohort_tracer_trunc.R.
#
# Plots the SILA value-vs-time curve (tsila) and the discrete rate-sampling
# rate-vs-value curve (tdrs) for the two POOLED processing pipelines
# produced by the final-full-sample scripts:
#   - sila_final_full_pooled_single.m     -> point-estimate (central) curves
#   - sila_final_full_pooled_bootstrap.m  -> B replicate curves
#
# There is NO stratification here (no cohort/tracer models): each proc has a
# single pooled curve. As in the reference script, the CENTRAL LINE is taken
# from the SINGLE-RUN full-sample fit (the point estimate on the real data),
# and the bootstrap supplies only the 95% percentile band (or the replicate
# spaghetti). This keeps the central trace anchored to the model-on-real-data
# fit rather than a bootstrap-derived central tendency.
#
# Outputs (in <boot_dir>/R_analysis/pooled_curves/):
#
#   Per processing method (one figure each, tsila | tdrs side by side):
#     pooled_wc_band_tsila_tdrs.png          band      + single-run line
#     pooled_wc_replicates_tsila_tdrs.png    spaghetti + single-run line
#     pooled_wcwm_band_tsila_tdrs.png
#     pooled_wcwm_replicates_tsila_tdrs.png
#
#   Combined (both procs overlaid by colour, tsila | tdrs side by side):
#     pooled_combined_band_tsila_tdrs.png
#     pooled_combined_replicates_tsila_tdrs.png
#
# Author: William Coath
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
# 0.  CONFIG
# =============================================================================

# Bootstrap replicate curves from sila_final_full_pooled_bootstrap.m.
boot_dir   <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/final_full_pooled_bootstrap"
# Single-run (point-estimate) curves from sila_final_full_pooled_single.m.
single_dir <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/final_full_pooled_models"
out_dir    <- file.path(boot_dir, "R_analysis", "pooled_curves")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Demographics CSV - used only for optional A+ counts in the legend. If it is
# missing, the legend simply omits the counts. This is the same CSV the
# MATLAB drivers consumed.
demog_file <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_finalfull_demog.csv"

# Threshold (matches MATLAB cp = 20).
pos_threshold <- 20

# The two pooled processing pipelines. proc_tags are the filename stems used
# by the MATLAB drivers; proc_labels are the display names.
proc_tags   <- c("wc", "wcwm")
proc_labels <- c(wc = "TEMPOS-WC", wcwm = "TEMPOS-COMP")
PROC_LEVELS <- c("TEMPOS-WC", "TEMPOS-COMP")   # factor / legend order

# Colour per processing method (Okabe-Ito; colourblind-safe and distinct).
# Used for the single-proc figures (one colour) and the combined figure
# (both overlaid).
PROC_COLS <- c("TEMPOS-WC"   = "#0072B2",   # blue
               "TEMPOS-COMP" = "#D55E00")   # vermillion

# Plot ranges. The MATLAB integration terminates where the rate sign flips or
# replicate counts fall below 2, so per-replicate ranges differ; clip to a
# shared window so one outlier replicate does not stretch the axis. Widen if
# your data extends beyond these.
adtime_xlim <- c(-20, 50)    # tsila x (years from threshold)
val_xlim    <- c(-25, 210)   # tdrs  x (Centiloid)

# Common grids for the percentile band overlay.
grid_step   <- 0.25
adtime_grid <- seq(adtime_xlim[1], adtime_xlim[2], by = grid_step)
val_grid    <- seq(val_xlim[1],    val_xlim[2],    by = grid_step)

# Replicate thinning for the spaghetti variant (the band is always computed
# on ALL replicates). At B = 1000 a full spaghetti rasterises slowly and
# bloats the PNG; sample down to this many replicates per proc.
max_replicates_to_plot <- 500

# Coverage masking on the band: replicates' modelled ranges differ, so query
# points near the edges may be supported by only a few replicates. Below this
# fraction the band is set to NA so the ribbon terminates naturally.
min_coverage <- 0.10

# =============================================================================
# 1.  LOADERS
# =============================================================================

# Read a curve CSV and tag it with the proc display label. Bootstrap files
# carry a `bootstrap` column (1..B); single-run files do not.
load_one <- function(dir, fname, proc_tag) {
  fp <- file.path(dir, fname)
  if (!file.exists(fp)) {
    message("Missing: ", basename(fp))
    return(NULL)
  }
  read_csv(fp, show_col_types = FALSE) %>%
    mutate(proc = factor(proc_labels[[proc_tag]], levels = PROC_LEVELS))
}

load_boot_tsila   <- function(pt) load_one(boot_dir,   sprintf("%s_final_pooled_bootstrap_boot_tsila.csv", pt), pt)
load_boot_tdrs    <- function(pt) load_one(boot_dir,   sprintf("%s_final_pooled_bootstrap_boot_tdrs.csv",  pt), pt)
load_single_tsila <- function(pt) load_one(single_dir, sprintf("%s_final_pooled_single_tsila.csv",         pt), pt)
load_single_tdrs  <- function(pt) load_one(single_dir, sprintf("%s_final_pooled_single_tdrs.csv",          pt), pt)

# =============================================================================
# 2.  HELPERS  (interpolation, banding, thinning) - grouped by proc
# =============================================================================

# Linear interpolation of one curve onto a query grid; NA outside the
# modelled range (rule = 1, no extrapolation).
interp_safe <- function(x, y, xout) {
  ok <- !is.na(x) & !is.na(y)
  x <- x[ok]; y <- y[ok]
  if (length(unique(x)) < 2) return(rep(NA_real_, length(xout)))
  approx(x = x, y = y, xout = xout, rule = 1, ties = "ordered")$y
}

# 95% percentile band per proc. For each (proc, bootstrap), interpolate y_col
# onto x_grid; then per (proc, x) take the 2.5/97.5 percentile across
# replicates. coverage = fraction of replicates non-NA at each grid point;
# below min_cov the band is NA'd so the ribbon ends naturally. The bootstrap
# median is returned for diagnostics only - the plotted central line comes
# from the single-run data.
build_band <- function(bt, x_col, y_col, xgrid, min_cov = min_coverage) {
  if (is.null(bt) || nrow(bt) == 0) return(NULL)
  bt %>%
    dplyr::select(proc, bootstrap, all_of(c(x_col, y_col))) %>%
    rename(x_in = all_of(x_col), y_in = all_of(y_col)) %>%
    arrange(proc, bootstrap, x_in) %>%
    group_by(proc, bootstrap) %>%
    summarise(grid_x = list(xgrid),
              grid_y = list(interp_safe(x_in, y_in, xgrid)),
              .groups = "drop") %>%
    unnest(c(grid_x, grid_y)) %>%
    rename(x = grid_x, y = grid_y) %>%
    group_by(proc, x) %>%
    summarise(n_rep_total  = dplyr::n(),
              n_rep_paired = sum(!is.na(y)),
              coverage     = n_rep_paired / n_rep_total,
              median_y     = median(y, na.rm = TRUE),
              lower_y      = quantile(y, 0.025, na.rm = TRUE),
              upper_y      = quantile(y, 0.975, na.rm = TRUE),
              .groups = "drop") %>%
    mutate(across(c(median_y, lower_y, upper_y),
                  ~ if_else(coverage < min_cov, NA_real_, .x)))
}

# Summary table (point estimate + 95% CI) on a common grid, per proc, with
# the bootstrap CI CLIPPED to the range of the single-run model. The single
# curve is interpolated onto the grid (NA outside its modelled range); the
# bootstrap band is then dropped wherever the single curve does not reach, so
# the CI never extends past the point estimate's own range. This same table
# feeds both the ribbon on the plot and the saved CSV, so plot == file.
#
# Columns: proc, x, point_estimate, boot_median, boot_lower, boot_upper,
#          coverage, n_rep.
build_summary <- function(bt, ss, x_col, y_col, xgrid) {
  if (is.null(ss) || nrow(ss) == 0) return(NULL)

  # Single-run point estimate interpolated onto the grid, per proc.
  single_grid <- ss %>%
    group_by(proc) %>%
    group_modify(~ tibble(
      x = xgrid,
      point_estimate = interp_safe(.x[[x_col]], .x[[y_col]], xgrid)
    )) %>%
    ungroup()

  band <- build_band(bt, x_col, y_col, xgrid)

  if (is.null(band)) {
    # No bootstrap available: point estimate only, CI columns NA.
    out <- single_grid %>%
      mutate(boot_median = NA_real_, boot_lower = NA_real_,
             boot_upper = NA_real_, coverage = NA_real_, n_rep = NA_integer_)
  } else {
    out <- single_grid %>%
      full_join(band, by = c("proc", "x")) %>%
      rename(boot_median = median_y, boot_lower = lower_y,
             boot_upper = upper_y, n_rep = n_rep_paired) %>%
      # CLIP the CI to the single-run model range: drop band wherever the
      # single curve does not reach (point_estimate is NA outside its range).
      mutate(across(c(boot_median, boot_lower, boot_upper),
                    ~ if_else(is.na(point_estimate), NA_real_, .x)))
  }

  out %>%
    arrange(proc, x) %>%
    dplyr::select(proc, x, point_estimate, boot_median, boot_lower,
                  boot_upper, coverage, n_rep)
}

# Convert a build_summary() table to the (proc, x, lower_y, upper_y) shape the
# ribbon layer expects. Returns NULL if there is nothing to draw.
summ_to_band <- function(summ) {
  if (is.null(summ) || nrow(summ) == 0) return(NULL)
  summ %>% transmute(proc, x, lower_y = boot_lower, upper_y = boot_upper)
}

# Single-run central line in (proc, x, y) form. No grid resampling - the raw
# single-run curve is plotted so the reader sees the actual model output.
build_single_line <- function(ss, x_col, y_col) {
  if (is.null(ss) || nrow(ss) == 0) return(NULL)
  ss %>%
    dplyr::select(proc, all_of(c(x_col, y_col))) %>%
    rename(x = all_of(x_col), y = all_of(y_col)) %>%
    filter(!is.na(x), !is.na(y))
}

# Thin replicates per proc for the spaghetti variant (sampling without
# replacement). The per-fit grouping is preserved via the bootstrap index.
thin_replicates <- function(bt, n_keep = max_replicates_to_plot) {
  if (is.null(bt) || nrow(bt) == 0) return(bt)
  bt %>%
    group_by(proc) %>%
    group_modify(function(d, k) {
      reps <- unique(d$bootstrap)
      if (length(reps) <= n_keep) return(d)
      keep <- sample(reps, n_keep, replace = FALSE)
      d %>% filter(bootstrap %in% keep)
    }) %>%
    ungroup()
}

# =============================================================================
# 3.  A+ COUNTS PER PROC  (optional legend annotation)
# =============================================================================
# A+ at the alignment scan (= most recent observation) per proc, used to
# annotate legend labels. Skipped entirely if the demographics file is absent.

build_n_by_proc <- function() {
  if (!file.exists(demog_file)) {
    message("demog_file not found; legend A+ counts will be omitted.")
    return(NULL)
  }
  demog <- read_csv(demog_file, show_col_types = FALSE)
  if (!all(c("pet_age", "cl", "proc") %in% names(demog))) {
    message("demog_file missing expected columns; legend A+ counts omitted.")
    return(NULL)
  }
  demog <- demog %>% rename(age = pet_age, val = cl)
  if ("drop_flag" %in% names(demog)) demog <- demog %>% filter(drop_flag == 0)

  demog %>%
    filter(proc %in% PROC_LEVELS) %>%
    group_by(proc, subid) %>%
    slice_max(age, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    group_by(proc) %>%
    summarise(n = sum(val >= pos_threshold, na.rm = TRUE), .groups = "drop")
}

# Named vector of legend labels keyed by proc level, with "(A+ n=...)" if
# available.
format_legend_labels <- function(n_by_proc) {
  base <- setNames(PROC_LEVELS, PROC_LEVELS)
  if (is.null(n_by_proc)) return(base)
  n_lookup <- setNames(n_by_proc$n, as.character(n_by_proc$proc))
  for (lv in PROC_LEVELS) {
    if (lv %in% names(n_lookup) && !is.na(n_lookup[[lv]])) {
      base[lv] <- sprintf("%s (A+ n=%d)", lv, n_lookup[[lv]])
    }
  }
  base
}

# =============================================================================
# 4.  PANEL ASSEMBLY
# =============================================================================

inside_legend_theme <- function(pos = c(0.02, 0.98),
                                 just = c("left", "top")) {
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

# Assemble one panel from standardised long-format inputs. Colour/fill is the
# processing method. Exactly one of bt_thin (spaghetti) / band (ribbon) is
# supplied; single_line (the single-run central curve) is required.
assemble_panel <- function(bt_thin = NULL, band = NULL, single_line,
                           legend_labels, xlim, ylim = NULL,
                           x_lab, y_lab, ref_lines, show_legend = TRUE) {

  if (is.null(single_line) || nrow(single_line) == 0) return(NULL)

  levels_present <- levels(droplevels(single_line$proc))

  p <- ggplot()

  # Replicate spaghetti (optional)
  if (!is.null(bt_thin) && nrow(bt_thin) > 0) {
    p <- p + geom_line(
      data = bt_thin,
      aes(x = x, y = y, group = interaction(bootstrap, proc), colour = proc),
      alpha = 0.06, linewidth = 0.3
    )
  }

  # 95% percentile band (optional)
  if (!is.null(band) && nrow(band) > 0) {
    p <- p + geom_ribbon(
      data = band %>% filter(!is.na(lower_y), !is.na(upper_y)),
      aes(x = x, ymin = lower_y, ymax = upper_y, fill = proc, group = proc),
      alpha = 0.15, colour = NA
    )
  }

  # Reference lines under the central line.
  for (g in ref_lines) p <- p + g

  # Single-run central line on top.
  p <- p + geom_line(
    data = single_line,
    aes(x = x, y = y, colour = proc, group = proc),
    linewidth = 1.1
  )

  p +
    scale_colour_manual(values = PROC_COLS,
                        breaks = levels_present,
                        labels = legend_labels[levels_present],
                        name   = "Processing",
                        guide  = if (show_legend) "legend" else "none") +
    scale_fill_manual(values = PROC_COLS,
                      breaks = levels_present,
                      labels = legend_labels[levels_present],
                      name   = "Processing",
                      guide  = "none") +
    coord_cartesian(xlim = xlim, ylim = ylim) +
    labs(x = x_lab, y = y_lab) +
    theme_bw(base_size = 11) +
    inside_legend_theme() +
    theme(plot.title = element_text(face = "bold", size = 12),
          axis.title = element_text(size = 11))
}

# ---- tsila panel (value vs adtime) -----------------------------------------
panel_tsila <- function(bt, ss, variant, legend_labels, show_legend = TRUE) {
  sline <- build_single_line(ss, "adtime", "val")
  if (is.null(sline)) {
    message("    No single-run tsila - skipping tsila panel.")
    return(NULL)
  }
  band <- NULL; bt_thin <- NULL
  if (!is.null(bt) && nrow(bt) > 0) {
    if (variant == "band") {
      # Band clipped to the single-run model range via build_summary().
      band <- summ_to_band(build_summary(bt, ss, "adtime", "val", adtime_grid))
    } else if (variant == "replicates") {
      bt_thin <- thin_replicates(bt) %>% rename(x = adtime, y = val)
    }
  }

  assemble_panel(
    bt_thin = bt_thin, band = band, single_line = sline,
    legend_labels = legend_labels,
    xlim = adtime_xlim,
    x_lab = "Time from threshold (years)", y_lab = "Centiloid",
    ref_lines = ref_lines_tsila(), show_legend = show_legend
  )
}

# ---- tdrs panel (rate vs val) ----------------------------------------------
panel_tdrs <- function(bt, ss, variant, legend_labels, show_legend = TRUE) {
  sline <- build_single_line(ss, "val", "rate")
  if (is.null(sline)) {
    message("    No single-run tdrs - skipping tdrs panel.")
    return(NULL)
  }
  band <- NULL; bt_thin <- NULL
  if (!is.null(bt) && nrow(bt) > 0) {
    if (variant == "band") {
      # Band clipped to the single-run model range via build_summary().
      band <- summ_to_band(build_summary(bt, ss, "val", "rate", val_grid))
    } else if (variant == "replicates") {
      bt_thin <- thin_replicates(bt) %>% rename(x = val, y = rate)
    }
  }

  assemble_panel(
    bt_thin = bt_thin, band = band, single_line = sline,
    legend_labels = legend_labels,
    xlim = val_xlim,
    x_lab = "Centiloid", y_lab = "Rate (Centiloid/yr)",
    ref_lines = ref_lines_tdrs_rate(), show_legend = show_legend
  )
}

# Combine a tsila and tdrs panel into one side-by-side figure and save it.
save_pair <- function(p_tsila, p_tdrs, title, fname,
                      width = 12, height = 5, dpi = 200) {
  if (is.null(p_tsila) && is.null(p_tdrs)) {
    message("  both panels NULL - skipping ", fname)
    return(invisible(NULL))
  }
  comp <- (p_tsila | p_tdrs) +
    plot_annotation(title = title,
                    theme = theme(plot.title = element_text(face = "bold",
                                                            size = 14)))
  out_file <- file.path(out_dir, fname)
  ggsave(out_file, comp, width = width, height = height, dpi = dpi)
  message("  wrote: ", basename(out_file))
  invisible(comp)
}

# Build and write the per-curve summary CSV for one scope: the single-run
# point estimate plus the bootstrap 95% CI, on the common grid, CLIPPED to the
# single-run model range (rows outside the point estimate's domain are
# dropped). This is the exact data drawn on the plots, so file == figure.
#
# Columns: proc, curve, x_var, x, y_var, point_estimate, boot_median,
#          ci_lower, ci_upper, coverage, n_rep_paired.
write_summary_csv <- function(bt, ss, x_col, y_col, xgrid, curve, scope_tag) {
  summ <- build_summary(bt, ss, x_col, y_col, xgrid)
  if (is.null(summ) || nrow(summ) == 0) {
    message("  no summary to write for ", scope_tag, " / ", curve)
    return(invisible(NULL))
  }
  summ <- summ %>%
    filter(!is.na(point_estimate)) %>%             # single-run model domain only
    mutate(curve = curve, x_var = x_col, y_var = y_col) %>%
    rename(ci_lower = boot_lower, ci_upper = boot_upper, n_rep_paired = n_rep) %>%
    dplyr::select(proc, curve, x_var, x, y_var,
                  point_estimate, boot_median, ci_lower, ci_upper,
                  coverage, n_rep_paired)
  fpath <- file.path(out_dir, sprintf("pooled_%s_%s_summary.csv", scope_tag, curve))
  readr::write_csv(summ, fpath)
  message("  wrote: ", basename(fpath))
  invisible(summ)
}

# =============================================================================
# 5.  LOAD EVERYTHING ONCE
# =============================================================================

set.seed(20260610)  # reproducible replicate thinning

n_by_proc     <- build_n_by_proc()
legend_labels <- format_legend_labels(n_by_proc)

boot_tsila_all   <- map_dfr(proc_tags, load_boot_tsila)
boot_tdrs_all    <- map_dfr(proc_tags, load_boot_tdrs)
single_tsila_all <- map_dfr(proc_tags, load_single_tsila)
single_tdrs_all  <- map_dfr(proc_tags, load_single_tdrs)

if (is.null(single_tsila_all) || nrow(single_tsila_all) == 0)
  stop("No single-run tsila curves found in: ", single_dir)
if (is.null(boot_tsila_all) || nrow(boot_tsila_all) == 0)
  warning("No bootstrap tsila curves found in ", boot_dir,
          " - bands/spaghetti will be empty (central lines still drawn).")

variants <- c("band", "replicates")

# =============================================================================
# 6.  PER-PROC FIGURES  (tsila | tdrs), one per (proc x variant)
#     Single proc => single colour; legend suppressed (proc is in the title).
# =============================================================================
# Safe per-proc filter: returns NULL (rather than erroring) when a table is
# absent or empty (e.g. bootstrap files missing), so panels degrade to the
# single-run line only.
safe_filter_proc <- function(df, plab) {
  if (is.null(df) || nrow(df) == 0 || !("proc" %in% names(df))) return(NULL)
  df %>% filter(proc == plab)
}

for (pt in proc_tags) {
  plab <- proc_labels[[pt]]
  cat(sprintf("\n=== %s ===\n", plab))

  bt_ts <- safe_filter_proc(boot_tsila_all,   plab)
  ss_ts <- safe_filter_proc(single_tsila_all, plab)
  bt_td <- safe_filter_proc(boot_tdrs_all,    plab)
  ss_td <- safe_filter_proc(single_tdrs_all,  plab)

  # Summary CSVs (point estimate + 95% CI, clipped to the single-run range).
  write_summary_csv(bt_ts, ss_ts, "adtime", "val", adtime_grid, "tsila", pt)
  write_summary_csv(bt_td, ss_td, "val",    "rate", val_grid,   "tdrs",  pt)

  for (variant in variants) {
    p_ts <- panel_tsila(bt_ts, ss_ts, variant, legend_labels, show_legend = FALSE)
    p_td <- panel_tdrs(bt_td, ss_td, variant, legend_labels, show_legend = FALSE)

    title <- sprintf("Pooled SILA - %s  (%s)",
                     plab, ifelse(variant == "band",
                                  "single-run + 95% band",
                                  "single-run + replicates"))
    save_pair(p_ts, p_td, title,
              sprintf("pooled_%s_%s_tsila_tdrs.png", pt, variant))
  }
}

# =============================================================================
# 7.  COMBINED FIGURE  (both procs overlaid by colour), one per variant
#     Legend shown on the left (tsila) panel only.
# =============================================================================
cat("\n=== combined (TEMPOS-WC vs TEMPOS-COMP) ===\n")
for (variant in variants) {
  p_ts <- panel_tsila(boot_tsila_all, single_tsila_all, variant,
                      legend_labels, show_legend = TRUE)
  p_td <- panel_tdrs(boot_tdrs_all, single_tdrs_all, variant,
                     legend_labels, show_legend = FALSE)

  title <- sprintf("Pooled SILA - TEMPOS-WC vs TEMPOS-COMP  (%s)",
                   ifelse(variant == "band",
                          "single-run + 95% band",
                          "single-run + replicates"))
  save_pair(p_ts, p_td, title,
            sprintf("pooled_combined_%s_tsila_tdrs.png", variant))
}

# Summary CSVs for the combined scope (both procs stacked).
write_summary_csv(boot_tsila_all, single_tsila_all, "adtime", "val",
                  adtime_grid, "tsila", "combined")
write_summary_csv(boot_tdrs_all,  single_tdrs_all,  "val",    "rate",
                  val_grid,   "tdrs",  "combined")

cat(sprintf("\nAll done. Outputs in:\n  %s\n", out_dir))
