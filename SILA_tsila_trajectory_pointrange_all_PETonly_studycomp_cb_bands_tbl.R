###########################################################
# SILA Bootstrap — Trajectory + pointrange CI
# Generated for each stratification scheme:
#   1. "cohort"        — facet by proc, colour by cohort
#   2. "tracer"        — facet by proc, colour by tracer
#   3. "cohort_tracer" — facet by proc x cohort, colour by tracer
#
# Only the full-sample reference variant is produced (no bootstrap median).
#
# Two right-panel orientations per figure:
#   CL   — x = time from threshold (years), y = Centiloid + 95% CI
#           at fixed time snap points (SNAP_TIMES)
#   TIME — x = Centiloid, y = time from threshold (years) + 95% CI
#           at fixed Centiloid snap values (SNAP_VALS)
#
# Pooled figures compare wcwm vs wc on a single panel.
# Custom comparison figures are produced separately for wcwm, wc,
# and a proc-comparison version showing both faceted by proc.
#
# Output suffixes:
#   _fullref          — CL orientation, full-sample reference
#   _fullref_time     — TIME orientation, full-sample reference
#
# CSV companion tables (one per right-panel figure) are written alongside
# the .pdf/.png outputs with matching stems:
#   *_fullref.csv       columns: <group cols>, time_yr, cl_estimate, cl_lo95, cl_hi95
#   *_fullref_time.csv  columns: <group cols>, cl, time_estimate_yr, time_lo95_yr, time_hi95_yr
#
# VARIANT (_cb_bands_):
#   * Colour palettes replaced with the Okabe-Ito colourblind-friendly
#     set (semantic colour roles preserved where possible: ADNI=blue,
#     OASIS=vermillion, WISC=bluish-green, etc.). POOLED stays grey.
#   * Left panels show a 95% CI band (ribbon) behind the full-sample
#     line, instead of the bootstrap replicate trajectories.
#
# Inputs:
#   boot_tsila  — combined_boot_tsila.csv
#   full_tsila  — combined_full_tsila.csv
#   {proc}_fulldata_pooled_boot_tsila.csv  (one per proc)
#   {proc}_fulldata_pooled_full_tsila.csv  (one per proc)
#
# Author: Will Coath
# Date:   2026-04-17
###########################################################

library(dplyr)
library(purrr)
library(ggplot2)
library(patchwork)

# =========================================================================
# 0.  USER SETTINGS
# =========================================================================

base_dir   <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output"
boot_tsila <- read.csv(paste0(base_dir, "/studycomp_combined_boot_tsila.csv"))
full_tsila <- read.csv(paste0(base_dir, "/studycomp_combined_full_tsila.csv"))

# ---- Pooled files — one per proc ----------------------------------------
procs_pooled <- c("wcwm", "wc", "study")

read_pooled_file <- function(proc, file_type, base_dir) {
  fname <- paste0("studycomp_",proc, "_fulldata_pooled_", file_type, ".csv")
  fpath <- file.path(base_dir, fname)
  if (!file.exists(fpath)) {
    warning(sprintf("Pooled file not found, skipping: %s", fname))
    return(NULL)
  }
  read.csv(fpath) %>% mutate(proc = proc)
}

pooled_boot_tsila <- map_dfr(procs_pooled, read_pooled_file,
                              file_type = "boot_tsila", base_dir = base_dir)
pooled_full_tsila <- map_dfr(procs_pooled, read_pooled_file,
                              file_type = "full_tsila", base_dir = base_dir)

if (nrow(pooled_boot_tsila) == 0)
  warning("No pooled bootstrap tsila files loaded — pooled plots will be skipped.")
if (nrow(pooled_full_tsila) == 0)
  message("No pooled full-sample tsila files — pooled fullref plots will be skipped.")

# ---- Constants ----------------------------------------------------------
VAL0         <- 20
MIN_COVERAGE <- 0.1
N_GRID       <- 500
ALPHA_REP    <- 0.15

# Right-panel snap points
SNAP_TIMES <- seq(0, 25, by = 5)    # years A+  (for CL orientation)
SNAP_VALS  <- seq(20, 160, by = 20) # Centiloid  (for TIME orientation)

# ---- Colour palettes (Okabe-Ito colourblind-friendly) -------------------
# Okabe-Ito reference:
#   black  #000000 | orange       #E69F00 | sky blue        #56B4E9
#   green  #009E73 | yellow       #F0E442 | blue            #0072B2
#   verm.  #D55E00 | reddish-pur. #CC79A7
COHORT_COLS <- c(ADNI   = "#0072B2",  # blue       (was #2166AC)
                 OASIS  = "#D55E00",  # vermillion (was #D6604D)
                 WISC   = "#009E73",  # green      (was #1A9850)
                 NOADNI = "#E69F00")  # orange     (was #E6A817)

TRACER_COLS <- c(FBP = "#CC79A7",     # reddish-purple (was #7B3F9E)
                 PIB = "#E69F00",     # orange         (was #E6A817)
                 FBB = "#009E73")     # green          (was #2CA02C)

PROC_LABELS <- c(wcwm = "TEMPOS-COMP",
                 wc   = "TEMPOS-WC",
                 study = "Study-specific")

PROC_COLS <- c(wcwm  = "#CC79A7",     # reddish-purple (was #762A83)
               wc    = "#009E73",     # green          (was #1B7837)
               study = "#E69F00")     # orange         (was #E6A817)

POOLED_LABEL <- "pooled"
POOLED_COL   <- "#4D4D4D"             # neutral grey, CB-safe

# =========================================================================
# 1.  HELPERS
# =========================================================================

interp_replicate <- function(rep_df, x_grid, x_col, y_col) {
  xv <- rep_df[[x_col]]
  yv <- rep_df[[y_col]]
  if (length(unique(xv)) < 2) return(rep(NaN, length(x_grid)))
  approx(x = xv, y = yv, xout = x_grid, rule = 1)$y
}

#' Build coverage-trimmed CI grid from bootstrap replicates only.
#' Works for either val(time) or time(val) depending on x_col/y_col.
compute_ci_grid <- function(df, x_col, y_col,
                            n_grid  = N_GRID,
                            min_cov = MIN_COVERAGE) {
  reps    <- df %>% filter(bootstrap != 0)
  rep_ids <- unique(reps$bootstrap)
  if (length(rep_ids) < 2) {
    warning("Fewer than 2 replicates — CI grid skipped.")
    return(NULL)
  }

  x_range <- range(reps[[x_col]], na.rm = TRUE)
  x_grid  <- seq(x_range[1], x_range[2], length.out = n_grid)

  mat <- map(rep_ids, function(b) {
    sub <- reps %>% filter(bootstrap == b) %>% arrange(.data[[x_col]])
    interp_replicate(sub, x_grid, x_col, y_col)
  }) %>% do.call(rbind, .)

  coverage <- colMeans(!is.nan(mat) & !is.na(mat))
  lo_y     <- apply(mat, 2, quantile, probs = 0.025, na.rm = TRUE)
  hi_y     <- apply(mat, 2, quantile, probs = 0.975, na.rm = TRUE)

  mask <- coverage < min_cov
  lo_y[mask] <- NA
  hi_y[mask] <- NA

  data.frame(x = x_grid, lo = lo_y, hi = hi_y, coverage = coverage)
}

build_all_ci_grids <- function(df, x_col, y_col, group_vars) {
  df %>%
    group_by(across(all_of(group_vars))) %>%
    group_modify(~ {
      grid <- compute_ci_grid(.x, x_col, y_col)
      if (is.null(grid)) return(data.frame())
      grid
    }) %>%
    ungroup()
}

#' Interpolate full-sample val(time) curve onto a CI grid x-vector (x = time).
interp_full_val <- function(full_sub, x_grid) {
  if (is.null(full_sub) || nrow(full_sub) == 0)
    return(rep(NA_real_, length(x_grid)))
  full_sub <- full_sub %>% arrange(adtime)
  approx(x = full_sub$adtime, y = full_sub$val, xout = x_grid, rule = 1)$y
}

#' Interpolate full-sample time(val) curve onto a CI grid x-vector (x = val).
interp_full_time <- function(full_sub, x_grid) {
  if (is.null(full_sub) || nrow(full_sub) == 0)
    return(rep(NA_real_, length(x_grid)))
  full_sub <- full_sub %>% arrange(val)
  approx(x = full_sub$val, y = full_sub$adtime, xout = x_grid, rule = 1)$y
}

#' Join full-sample curve onto CI grid as 'fullsample' column.
#' interp_fn: one of interp_full_val or interp_full_time
join_full_to_ci <- function(ci_all, full_df, group_vars, interp_fn) {
  ci_all %>%
    group_by(across(all_of(group_vars))) %>%
    group_modify(~ {
      full_sub <- full_df
      for (gv in group_vars) {
        gval <- unique(.y[[gv]])
        if (!is.na(gval))
          full_sub <- full_sub %>% filter(.data[[gv]] == gval)
      }
      .x$fullsample <- interp_fn(full_sub, .x$x)
      .x
    }) %>%
    ungroup()
}

#' Extract snap-time estimates at fixed x snap points from a CI grid.
#' Uses 'fullsample' as the point estimate; lo/hi for CI bounds.
extract_snaps <- function(ci_full, group_vars, snap_points) {
  ci_full %>%
    group_by(across(all_of(group_vars))) %>%
    group_modify(~ {
      valid <- !is.na(.x$lo) & !is.na(.x$hi) & !is.na(.x$fullsample)
      if (sum(valid) < 2) return(data.frame())
      g     <- .x[valid, ]
      snaps <- snap_points[snap_points >= min(g$x) & snap_points <= max(g$x)]
      if (length(snaps) == 0) return(data.frame())
      data.frame(
        snap      = snaps,
        point_est = approx(g$x, g$fullsample, xout = snaps, rule = 1)$y,
        lo        = approx(g$x, g$lo,         xout = snaps, rule = 1)$y,
        hi        = approx(g$x, g$hi,         xout = snaps, rule = 1)$y
      )
    }) %>%
    ungroup()
}

# =========================================================================
# 2.  SHARED PLOT THEME
# =========================================================================

theme_sila <- function(legend_pos = "bottom") {
  theme_bw(base_size = 12) +
    theme(
      plot.title       = element_text(face = "bold", size = 12),
      #plot.subtitle    = element_text(colour = "grey50", size = 9),
      plot.subtitle    = element_blank(),
      legend.position  = legend_pos,
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey92"),
      strip.text       = element_text(face = "bold")
    )
}

# =========================================================================
# 3.  SCHEME DEFINITIONS
# =========================================================================

scheme_defs <- list(

  cohort = list(
    data_filter      = function(df) df %>% filter(scheme == "cohort"),
    group_vars       = c("proc", "cohort"),
    colour_var       = "cohort",
    colour_pal       = COHORT_COLS,
    colour_name      = "Cohort",
    facet_formula    = "~ proc",
    facet_labeller   = PROC_LABELS,
    fig_suffix       = "cohort",
    left_title       = "SILA Value vs. Time: by Cohort",
    right_title_cl   = "95% CI at 5-year Intervals: by Cohort",
    right_title_time = "Time from Threshold + 95% CI: by Cohort",
    has_full         = TRUE
  ),

  tracer = list(
    data_filter      = function(df) df %>% filter(scheme == "tracer"),
    group_vars       = c("proc", "tracer"),
    colour_var       = "tracer",
    colour_pal       = TRACER_COLS,
    colour_name      = "Tracer",
    facet_formula    = "~ proc",
    facet_labeller   = PROC_LABELS,
    fig_suffix       = "tracer",
    left_title       = "SILA Value vs. Time: by Tracer",
    right_title_cl   = "95% CI at 5-year Intervals: by Tracer",
    right_title_time = "Time from Threshold + 95% CI: by Tracer",
    has_full         = TRUE
  ),

  cohort_tracer = list(
    data_filter      = function(df) df %>% filter(scheme == "cohort_tracer"),
    group_vars       = c("proc", "cohort", "tracer"),
    colour_var       = "tracer",
    colour_pal       = TRACER_COLS,
    colour_name      = "Tracer",
    facet_formula    = "proc ~ cohort",
    facet_labeller   = NULL,
    fig_suffix       = "cohort_tracer",
    left_title       = "SILA Value vs. Time: by Cohort \u00d7 Tracer",
    right_title_cl   = "95% CI at 5-year Intervals: by Cohort \u00d7 Tracer",
    right_title_time = "Time from Threshold + 95% CI: by Cohort \u00d7 Tracer",
    has_full         = TRUE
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
# 5.  GENERIC PANEL BUILDERS
# =========================================================================

build_left_panel <- function(reps_traj, ci_val_full, group_vars,
                              colour_var, colour_pal, colour_name,
                              facet_layer, left_title) {
  # NOTE: reps_traj is accepted for signature compatibility with the
  # replicate-trajectory variant but is NOT drawn in this _cb_bands_ version.
  ggplot() +
    geom_ribbon(
      data    = ci_val_full %>% filter(!is.na(lo), !is.na(hi)),
      mapping = aes(x      = x,
                    ymin   = lo,
                    ymax   = hi,
                    fill   = .data[[colour_var]],
                    group  = .data[[colour_var]]),
      alpha = 0.25, colour = NA
    ) +
    geom_line(
      data    = ci_val_full %>% filter(!is.na(fullsample)),
      mapping = aes(x = x, y = fullsample, group = .data[[colour_var]]),
      colour = "white", linewidth = 1.25, lineend = "round"
    ) +
    geom_line(
      data    = ci_val_full %>% filter(!is.na(fullsample)),
      mapping = aes(x = x, y = fullsample,
                    colour = .data[[colour_var]],
                    group  = .data[[colour_var]]),
      linewidth = 1, lineend = "round"
    ) +
    geom_vline(xintercept = 0,    linetype = "dashed", col = "grey") +
    geom_hline(yintercept = VAL0, linetype = "dashed", col = "grey") +
    { if (!is.null(facet_layer)) facet_layer } +
    scale_colour_manual(values = colour_pal, name = colour_name) +
    scale_fill_manual(  values = colour_pal, name = colour_name) +
    labs(x        = "Time from threshold (years)",
         y        = "Centiloid"#,
         #title    = left_title,
         #subtitle = "Full-sample trajectory with 95% bootstrap CI band"
         ) +
    theme_sila("none")
}

build_right_cl <- function(snap_df, colour_var, colour_pal, colour_name,
                            facet_layer, right_title) {
  ggplot(snap_df,
         aes(x      = snap,
             y      = point_est,
             ymin   = lo,
             ymax   = hi,
             colour = .data[[colour_var]],
             group  = .data[[colour_var]])) +
    geom_hline(yintercept = VAL0, linetype = "dashed", col = "grey") +
    geom_pointrange(position  = position_dodge(width = 0.6),
                    linewidth = 0.7, size = 0.55, fatten = 3) +
    { if (!is.null(facet_layer)) facet_layer } +
    scale_colour_manual(values = colour_pal, name = colour_name) +
    scale_x_continuous(breaks = SNAP_TIMES, labels = SNAP_TIMES) +
    labs(x        = "Time from threshold (years)",
         y        = "Centiloid (estimate + 95% CI)"#,
         #title    = right_title,
         #subtitle = sprintf(
         #  "Estimate \u00b1 95%% bootstrap CI  |  intervals: %s yr A+",
         #  paste(SNAP_TIMES, collapse = ", "))
         ) +
    theme_sila("bottom")
}

build_right_time <- function(snap_df, colour_var, colour_pal, colour_name,
                              facet_layer, right_title) {
  ggplot(snap_df,
         aes(x      = snap,
             y      = point_est,
             ymin   = lo,
             ymax   = hi,
             colour = .data[[colour_var]],
             group  = .data[[colour_var]])) +
    geom_hline(yintercept = 0, linetype = "dashed", col = "grey") +
    geom_pointrange(position  = position_dodge(width = 3),
                    linewidth = 0.7, size = 0.55, fatten = 3) +
    { if (!is.null(facet_layer)) facet_layer } +
    scale_colour_manual(values = colour_pal, name = colour_name) +
    scale_x_continuous(breaks = SNAP_VALS, labels = SNAP_VALS) +
    labs(x        = "Centiloid",
         y        = "Time from threshold (years) + 95% CI"#,
         #title    = right_title,
         #subtitle = sprintf(
         #  "Estimate \u00b1 95%% bootstrap CI  |  at CL values: %s",
         #  paste(SNAP_VALS, collapse = ", "))
         ) +
    theme_sila("bottom")
}

# ---- Combine and export -------------------------------------------------
combine_and_export <- function(fig_left, fig_right, fig_suffix,
                                file_suffix, base_dir) {
  fig_width  <- if (grepl("cohort_tracer", fig_suffix)) 20 else 16
  fig_height <- if (grepl("cohort_tracer", fig_suffix)) 10 else 5

  fig      <- (fig_left + fig_right) + plot_layout(widths = c(2, 1))
  out_stem <- file.path(base_dir,
    paste0("SILA_tsila_trajectory_pointrange_studycomp_", fig_suffix, file_suffix))

  print(fig)
  pdf(paste0(out_stem, ".pdf"), width = fig_width, height = fig_height)
  print(fig); dev.off()
  ggsave(paste0(out_stem, ".png"), fig,
         width = fig_width, height = fig_height, dpi = 300)
  message("  Saved: ", basename(out_stem), ".pdf/.png")
}

# ---- Export snap-point table to CSV --------------------------------------
#' Save a snap-point dataframe as CSV with self-documenting column names.
#'
#' orientation:
#'   "cl"   — CL at fixed time snaps. Columns become:
#'              time_yr, cl_estimate, cl_lo95, cl_hi95
#'   "time" — time at fixed CL snaps. Columns become:
#'              cl, time_estimate_yr, time_lo95_yr, time_hi95_yr
#'
#' Group columns (proc, cohort, tracer, group_label, ...) carried in
#' from extract_snaps are preserved at the start of the table, snap and
#' estimate columns at the end.
export_snap_csv <- function(snap_df, fig_suffix, file_suffix,
                             orientation, base_dir) {
  if (is.null(snap_df) || nrow(snap_df) == 0) return(invisible(NULL))

  # Identify grouping columns (everything that isn't a snap/estimate column).
  snap_cols  <- c("snap", "point_est", "lo", "hi")
  group_cols <- setdiff(names(snap_df), snap_cols)

  out <- snap_df
  if (orientation == "cl") {
    out <- out %>%
      rename(time_yr     = snap,
             cl_estimate = point_est,
             cl_lo95     = lo,
             cl_hi95     = hi) %>%
      select(all_of(group_cols), time_yr, cl_estimate, cl_lo95, cl_hi95) %>%
      arrange(across(all_of(c(group_cols, "time_yr"))))
  } else if (orientation == "time") {
    out <- out %>%
      rename(cl               = snap,
             time_estimate_yr = point_est,
             time_lo95_yr     = lo,
             time_hi95_yr     = hi) %>%
      select(all_of(group_cols), cl, time_estimate_yr,
             time_lo95_yr, time_hi95_yr) %>%
      arrange(across(all_of(c(group_cols, "cl"))))
  } else {
    stop("orientation must be 'cl' or 'time'")
  }

  out_path <- file.path(base_dir,
    paste0("SILA_tsila_trajectory_pointrange_studycomp_",
           fig_suffix, file_suffix, ".csv"))
  write.csv(out, out_path, row.names = FALSE)
  message("  Saved: ", basename(out_path))
}

# =========================================================================
# 6.  SCHEME FIGURE BUILDER  (fullref only, both orientations)
# =========================================================================

build_scheme_figures <- function(sd, boot_tsila, full_tsila) {

  df <- sd$data_filter(boot_tsila)
  if (nrow(df) == 0) {
    message("  No data for '", sd$fig_suffix, "' — skipping.")
    return(invisible(NULL))
  }

  group_vars <- sd$group_vars
  full_df    <- full_tsila %>% filter(scheme == sd$fig_suffix)
  if (nrow(full_df) == 0) {
    message("  No full-sample data for '", sd$fig_suffix, "' — skipping.")
    return(invisible(NULL))
  }

  message("  CI grids (val): ", sd$fig_suffix)
  ci_val  <- build_all_ci_grids(df, "adtime", "val",    group_vars)
  message("  CI grids (time): ", sd$fig_suffix)
  ci_time <- build_all_ci_grids(df, "val",    "adtime", group_vars)
  if (nrow(ci_val) == 0) {
    message("  CI grid empty — skipping."); return(invisible(NULL))
  }

  ci_val_full  <- join_full_to_ci(ci_val,  full_df, group_vars, interp_full_val)
  ci_time_full <- join_full_to_ci(ci_time, full_df, group_vars, interp_full_time)

  snap_cl   <- extract_snaps(ci_val_full,  group_vars, SNAP_TIMES)
  snap_time <- extract_snaps(ci_time_full, group_vars, SNAP_VALS)

  reps_traj <- df %>% filter(bootstrap != 0)
  facet_lyr <- make_facet_layer(sd)

  fig_left <- build_left_panel(reps_traj, ci_val_full, group_vars,
                                sd$colour_var, sd$colour_pal, sd$colour_name,
                                facet_lyr, sd$left_title)

  if (nrow(snap_cl) > 0) {
    combine_and_export(
      fig_left,
      build_right_cl(snap_cl, sd$colour_var, sd$colour_pal, sd$colour_name,
                     facet_lyr, sd$right_title_cl),
      sd$fig_suffix, "_fullref", base_dir)
    export_snap_csv(snap_cl, sd$fig_suffix, "_fullref", "cl", base_dir)
  }

  if (nrow(snap_time) > 0) {
    combine_and_export(
      fig_left,
      build_right_time(snap_time, sd$colour_var, sd$colour_pal, sd$colour_name,
                       facet_lyr, sd$right_title_time),
      sd$fig_suffix, "_fullref_time", base_dir)
    export_snap_csv(snap_time, sd$fig_suffix, "_fullref_time", "time", base_dir)
  }

  invisible(NULL)
}

# =========================================================================
# 7.  LOOP OVER ALL SCHEMES
# =========================================================================

# for (scheme_name in names(scheme_defs)) {
#   message("\n=== Scheme: ", scheme_name, " ===")
#   build_scheme_figures(scheme_defs[[scheme_name]], boot_tsila, full_tsila)
# }
# message("\nAll scheme figures done.")

# =========================================================================
# 8.  POOLED TRAJECTORY FIGURES  (wcwm + wc on same panel)
# =========================================================================

build_pooled_figures <- function(pooled_boot, pooled_full,
                                 proc_cols, proc_labels,
                                 val0, snap_times, snap_vals,
                                 alpha_rep, min_coverage, base_dir) {

  if (nrow(pooled_boot) == 0) {
    message("  Pooled data empty — skipping."); return(invisible(NULL))
  }

  message("  Pooled CI grids (val)...")
  ci_val  <- build_all_ci_grids(pooled_boot, "adtime", "val",    "proc")
  message("  Pooled CI grids (time)...")
  ci_time <- build_all_ci_grids(pooled_boot, "val",    "adtime", "proc")
  if (nrow(ci_val) == 0) {
    message("  Pooled CI grid empty — skipping."); return(invisible(NULL))
  }

  if (nrow(pooled_full) == 0) {
    message("  No pooled full-sample data — skipping."); return(invisible(NULL))
  }

  ci_val_full  <- join_full_to_ci(ci_val,  pooled_full, "proc", interp_full_val)
  ci_time_full <- join_full_to_ci(ci_time, pooled_full, "proc", interp_full_time)

  snap_cl_df   <- extract_snaps(ci_val_full,  "proc", snap_times)
  snap_time_df <- extract_snaps(ci_time_full, "proc", snap_vals)

  reps_traj <- pooled_boot %>% filter(bootstrap != 0)

  # Left panel — proc is colour variable
  # NOTE: reps_traj is computed above for parity with the replicate variant
  # but is not drawn in this _cb_bands_ version.
  fig_left <- ggplot() +
    geom_ribbon(
      data    = ci_val_full %>% filter(!is.na(lo), !is.na(hi)),
      mapping = aes(x = x, ymin = lo, ymax = hi,
                    fill  = proc, group = proc),
      alpha = 0.25, colour = NA
    ) +
    geom_line(
      data    = ci_val_full %>% filter(!is.na(fullsample)),
      mapping = aes(x = x, y = fullsample, group = proc),
      colour = "white", linewidth = 1.25, lineend = "round"
    ) +
    geom_line(
      data    = ci_val_full %>% filter(!is.na(fullsample)),
      mapping = aes(x = x, y = fullsample, colour = proc, group = proc),
      linewidth = 1, lineend = "round"
    ) +
    geom_vline(xintercept = 0,    linetype = "dashed", col = "grey") +
    geom_hline(yintercept = val0, linetype = "dashed", col = "grey") +
    scale_colour_manual(values = proc_cols, labels = proc_labels, name = "Processing") +
    scale_fill_manual(  values = proc_cols, labels = proc_labels, name = "Processing") +
    labs(x = "Time from threshold (years)", y = "Centiloid"#,
         #title    = "SILA Value vs. Time: All Data Pooled",
         #subtitle = "Full-sample trajectory with 95% bootstrap CI band"
         ) +
    theme_sila("none")

  if (nrow(snap_cl_df) > 0) {
    fig_right_cl <- ggplot(snap_cl_df,
           aes(x = snap, y = point_est, ymin = lo, ymax = hi,
               colour = proc, group = proc)) +
      geom_hline(yintercept = val0, linetype = "dashed", col = "grey") +
      geom_pointrange(position  = position_dodge(width = 0.6),
                      linewidth = 0.7, size = 0.55, fatten = 3) +
      scale_colour_manual(values = proc_cols, labels = proc_labels, name = "Processing") +
      scale_x_continuous(breaks = snap_times, labels = snap_times) +
      labs(x = "Time from threshold (years)", y = "Centiloid (estimate + 95% CI)"#,
           #title    = "95% CI at 5-year Intervals: All Data Pooled",
           #subtitle = sprintf("Estimate \u00b1 95%% bootstrap CI  |  intervals: %s yr A+",
           #                   paste(snap_times, collapse = ", "))
           ) +
      theme_sila("bottom")
    combine_and_export(fig_left, fig_right_cl, "pooled", "_fullref", base_dir)
    export_snap_csv(snap_cl_df, "pooled", "_fullref", "cl", base_dir)
  }

  if (nrow(snap_time_df) > 0) {
    fig_right_time <- ggplot(snap_time_df,
           aes(x = snap, y = point_est, ymin = lo, ymax = hi,
               colour = proc, group = proc)) +
      geom_hline(yintercept = 0, linetype = "dashed", col = "grey") +
      geom_pointrange(position  = position_dodge(width = 3),
                      linewidth = 0.7, size = 0.55, fatten = 3) +
      scale_colour_manual(values = proc_cols, labels = proc_labels, name = "Processing") +
      scale_x_continuous(breaks = snap_vals, labels = snap_vals) +
      labs(x = "Centiloid", y = "Time from threshold (years) + 95% CI"#,
           #title    = "Time from Threshold + 95% CI: All Data Pooled",
           #subtitle = sprintf("Estimate \u00b1 95%% bootstrap CI  |  at CL values: %s",
           #                   paste(snap_vals, collapse = ", "))
           ) +
      theme_sila("bottom")
    combine_and_export(fig_left, fig_right_time, "pooled", "_fullref_time", base_dir)
    export_snap_csv(snap_time_df, "pooled", "_fullref_time", "time", base_dir)
  }

  invisible(NULL)
}

# message("\n=== Pooled ===")
# build_pooled_figures(pooled_boot_tsila, pooled_full_tsila,
#                      PROC_COLS, PROC_LABELS, VAL0,
#                      SNAP_TIMES, SNAP_VALS,
#                      ALPHA_REP, MIN_COVERAGE, base_dir)

# =========================================================================
# 9.  CUSTOM COMPARISON FIGURES
#     Each spec is produced three times:
#       proc_filter = "wcwm"  -> suffix _wcwm
#       proc_filter = "wc"    -> suffix _wc
#       proc_filter = NULL    -> suffix _proc_comparison (faceted by proc)
# =========================================================================

build_comparison_figure <- function(cohort_subset,
                                    colour_pal, colour_labels,
                                    fig_name,
                                    left_title, right_title_cl, right_title_time,
                                    proc_filter,
                                    boot_tsila, full_tsila,
                                    pooled_boot, pooled_full,
                                    val0, snap_times, snap_vals,
                                    alpha_rep, min_coverage, base_dir) {

  # ---- Assemble combined data ------------------------------------------
  boot_cohort <- boot_tsila %>%
    filter(scheme == "cohort",
           cohort %in% cohort_subset,
           if (!is.null(proc_filter)) proc == proc_filter else TRUE) %>%
    mutate(group_label = cohort)

  boot_pool <- pooled_boot %>%
    filter(if (!is.null(proc_filter)) proc == proc_filter else TRUE) %>%
    mutate(group_label = POOLED_LABEL)

  boot_combined <- bind_rows(boot_cohort, boot_pool)
  if (nrow(boot_combined) == 0) {
    message("  No data for '", fig_name, "' — skipping."); return(invisible(NULL))
  }

  full_cohort <- full_tsila %>%
    filter(scheme == "cohort",
           cohort %in% cohort_subset,
           if (!is.null(proc_filter)) proc == proc_filter else TRUE) %>%
    mutate(group_label = cohort)

  full_pool <- pooled_full %>%
    filter(if (!is.null(proc_filter)) proc == proc_filter else TRUE) %>%
    mutate(group_label = POOLED_LABEL)

  full_combined <- bind_rows(full_cohort, full_pool)

  # ---- Enforce group_label order: Pooled first, then other cohorts ------
  # Use the order of names in colour_pal (caller supplies "pooled" first).
  group_levels  <- names(colour_pal)
  boot_combined <- boot_combined %>%
    mutate(group_label = factor(group_label, levels = group_levels))
  full_combined <- full_combined %>%
    mutate(group_label = factor(group_label, levels = group_levels))

  # For proc-comparison, group by both proc and group_label so each proc
  # gets its own set of CI curves, enabling the facet to distinguish them.
  group_vars <- if (is.null(proc_filter)) c("proc", "group_label") else "group_label"

  message("  CI grids (val): ", fig_name)
  ci_val  <- build_all_ci_grids(boot_combined, "adtime", "val",    group_vars)
  message("  CI grids (time): ", fig_name)
  ci_time <- build_all_ci_grids(boot_combined, "val",    "adtime", group_vars)
  if (nrow(ci_val) == 0) {
    message("  CI empty — skipping."); return(invisible(NULL))
  }

  ci_val_full  <- join_full_to_ci(ci_val,  full_combined, group_vars, interp_full_val)
  ci_time_full <- join_full_to_ci(ci_time, full_combined, group_vars, interp_full_time)

  snap_cl   <- extract_snaps(ci_val_full,  group_vars, snap_times)
  snap_time <- extract_snaps(ci_time_full, group_vars, snap_vals)

  reps_traj <- boot_combined %>% filter(bootstrap != 0)

  # Facet only for proc-comparison version
  facet_lyr <- if (is.null(proc_filter))
    facet_wrap(~ proc, labeller = labeller(proc = PROC_LABELS))
  else
    NULL

  fig_left <- build_left_panel(reps_traj, ci_val_full, group_vars,
                                "group_label", colour_pal, "Cohort",
                                facet_lyr, left_title)
  # Override scale labels (build_left_panel uses colour_pal names directly).
  # Both colour and fill scales must be overridden so they merge into one
  # legend with the desired labels.
  fig_left <- fig_left +
    scale_colour_manual(values = colour_pal, labels = colour_labels, name = "Cohort") +
    scale_fill_manual(  values = colour_pal, labels = colour_labels, name = "Cohort")

  if (nrow(snap_cl) > 0) {
    fig_right_cl <- build_right_cl(snap_cl, "group_label",
                                    colour_pal, "Cohort",
                                    facet_lyr, right_title_cl) +
      scale_colour_manual(values = colour_pal, labels = colour_labels, name = "Cohort")
    combine_and_export(fig_left, fig_right_cl, fig_name, "_fullref", base_dir)
    export_snap_csv(snap_cl, fig_name, "_fullref", "cl", base_dir)
  }

  if (nrow(snap_time) > 0) {
    fig_right_time <- build_right_time(snap_time, "group_label",
                                        colour_pal, "Cohort",
                                        facet_lyr, right_title_time) +
      scale_colour_manual(values = colour_pal, labels = colour_labels, name = "Cohort")
    combine_and_export(fig_left, fig_right_time, fig_name, "_fullref_time", base_dir)
    export_snap_csv(snap_time, fig_name, "_fullref_time", "time", base_dir)
  }

  invisible(NULL)
}

# ---- Helper: run one comparison spec for all three proc variants --------
run_comparison <- function(cohort_subset, colour_pal, colour_labels,
                           fig_base, left_title, right_title_cl, right_title_time) {
  for (pf in list("wcwm", "wc", NULL)) {
    suffix <- if (is.null(pf)) "proc_comparison" else pf
    message("\n  --- ", fig_base, " [", suffix, "] ---")
    build_comparison_figure(
      cohort_subset    = cohort_subset,
      colour_pal       = colour_pal,
      colour_labels    = colour_labels,
      fig_name         = paste0(fig_base, "_", suffix),
      left_title       = left_title,
      right_title_cl   = right_title_cl,
      right_title_time = right_title_time,
      proc_filter      = pf,
      boot_tsila       = boot_tsila,
      full_tsila       = full_tsila,
      pooled_boot      = pooled_boot_tsila,
      pooled_full      = pooled_full_tsila,
      val0             = VAL0,
      snap_times       = SNAP_TIMES,
      snap_vals        = SNAP_VALS,
      alpha_rep        = ALPHA_REP,
      min_coverage     = MIN_COVERAGE,
      base_dir         = base_dir
    )
  }
}

# =========================================================================
# 9a. noadni comparison
# =========================================================================

# NOADNI_COLS <- c(
#   pooled     = POOLED_COL,
#   NOADNI     = "#0072B2"   # OI blue (was #2166AC)
# )
# NOADNI_LABELS <- c(
#   pooled     = "Pooled",
#   NOADNI = "WISC/OASIS"
# )
# 
# message("\n=== Figure 9a: noadni comparison ===")
# run_comparison(
#   cohort_subset    = c("NOADNI"),
#   colour_pal       = NOADNI_COLS,
#   colour_labels    = NOADNI_LABELS,
#   fig_base         = "noadni_comparison",
#   left_title       = "SILA Value vs. Time: Pooled vs. Cohort Combinations",
#   right_title_cl   = "95% CI at 5-year Intervals: Pooled vs. Cohort Combinations",
#   right_title_time = "Time from Threshold + 95% CI: Pooled vs. Cohort Combinations"
# )

# =========================================================================
# 9b. Individual cohort comparison
# =========================================================================

COHORT_COMP_COLS <- c(
  pooled = POOLED_COL,
  WISC   = "#009E73",   # OI green       (was #1A9850)
  ADNI   = "#0072B2",   # OI blue        (was #2166AC)
  OASIS  = "#D55E00"    # OI vermillion  (was #D6604D)
)
COHORT_COMP_LABELS <- c(
  pooled = "Pooled",
  WISC   = "WISC",
  ADNI   = "ADNI",
  OASIS  = "OASIS"
)

message("\n=== Figure 9b: individual cohort comparison ===")
run_comparison(
  cohort_subset    = c("WISC", "ADNI", "OASIS"),
  colour_pal       = COHORT_COMP_COLS,
  colour_labels    = COHORT_COMP_LABELS,
  fig_base         = "cohort_comparison",
  left_title       = "SILA Value vs. Time: Pooled vs. Individual Cohorts",
  right_title_cl   = "95% CI at 5-year Intervals: Pooled vs. Individual Cohorts",
  right_title_time = "Time from Threshold + 95% CI: Pooled vs. Individual Cohorts"
)

message("\nAll done. Output written to: ", base_dir)
