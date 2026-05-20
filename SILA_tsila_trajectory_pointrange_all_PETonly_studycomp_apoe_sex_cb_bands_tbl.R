###########################################################
# SILA Bootstrap — Trajectory + pointrange CI : Sex & APOE e4
#                   (combined figure: rows = scheme, cols = proc)
#
# Companion to
#   SILA_tsila_trajectory_pointrange_all_PETonly_studycomp_cb_bands_tbl.R
# but driven by the APOE/sex-stratified combined files produced by
#   load_bootstrap_datasets_manuscript_studycomp_apoe_sex.R
#
# A SINGLE combined figure is produced (per right-panel orientation):
#   facet_grid(scheme ~ proc)
#     rows    = stratification scheme  (Sex / APOE e4 status)
#     columns = processing method      (TEMPOS-WC / TEMPOS-COMP /
#                                        Study-specific)
#   colour  = group  (Female, Male, Carrier, Non-carrier) — one
#             combined 4-level palette so the single legend reads
#             cleanly with both schemes present. Within any given row
#             only that scheme's two groups appear.
#
# Two-panel layout preserved (left = trajectory + 95% CI band,
# right = pointrange at snap points). Two right-panel orientations:
#   CL   — x = time from threshold (years), y = Centiloid + 95% CI
#           at fixed time snap points (SNAP_TIMES)
#   TIME — x = Centiloid, y = time from threshold (years) + 95% CI
#           at fixed Centiloid snap values (SNAP_VALS)
#
# Left panels show a 95% CI band (ribbon) behind the full-sample line
# (the _cb_bands_ variant — bootstrap replicate trajectories are NOT
# drawn). Okabe-Ito colourblind-friendly palette.
#
# CSV companion tables (one per right-panel figure):
#   *_fullref.csv       <group cols>, time_yr, cl_estimate,
#                       cl_lo95, cl_hi95
#   *_fullref_time.csv  <group cols>, cl, time_estimate_yr,
#                       time_lo95_yr, time_hi95_yr
#
# Inputs:
#   studycomp_apoe_sex_combined_boot_tsila.csv
#   studycomp_apoe_sex_combined_full_tsila.csv
#
# Author: Will Coath
# Date:   2026-05-17
###########################################################

library(dplyr)
library(purrr)
library(ggplot2)
library(patchwork)

# =========================================================================
# 0.  USER SETTINGS
# =========================================================================

base_dir   <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output"
boot_tsila <- read.csv(paste0(base_dir, "/studycomp_apoe_sex_combined_boot_tsila.csv"))
full_tsila <- read.csv(paste0(base_dir, "/studycomp_apoe_sex_combined_full_tsila.csv"))

# ---- Constants ----------------------------------------------------------
VAL0         <- 20
MIN_COVERAGE <- 0.1
N_GRID       <- 500
ALPHA_REP    <- 0.15

# Right-panel snap points
SNAP_TIMES <- seq(0, 25, by = 5)    # years A+  (for CL orientation)
SNAP_VALS  <- seq(20, 160, by = 20) # Centiloid  (for TIME orientation)

# ---- Combined colour palette (Okabe-Ito colourblind-friendly) -----------
# Okabe-Ito reference:
#   black  #000000 | orange       #E69F00 | sky blue        #56B4E9
#   green  #009E73 | yellow       #F0E442 | blue            #0072B2
#   verm.  #D55E00 | reddish-pur. #CC79A7
# All four groups share one palette so the single combined legend is
# unambiguous. Sex groups: reddish-purple / blue.
# APOE groups: vermillion / green.
GROUP_COLS <- c("Female"      = "#CC79A7",  # reddish-purple
                "Male"        = "#0072B2",  # blue
                "Carrier"     = "#D55E00",  # vermillion
                "Non-carrier" = "#009E73")  # green

# Group display + factor order (Sex first, then APOE).
GROUP_LEVELS <- c("Female", "Male", "Carrier", "Non-carrier")

# Scheme row order + display labels for facet strips.
SCHEME_LEVELS <- c("sex", "apoe")
SCHEME_LABELS <- c(sex  = "Sex",
                   apoe = "APOE \u03b54 status")

PROC_LABELS <- c(wc    = "TEMPOS-WC",
                 wcwm  = "TEMPOS-COMP",
                 study = "Study-specific")

# Stable facet column order: WC, COMP, Study-specific
PROC_LEVELS <- c("wc", "wcwm", "study")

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

interp_full_val <- function(full_sub, x_grid) {
  if (is.null(full_sub) || nrow(full_sub) == 0)
    return(rep(NA_real_, length(x_grid)))
  full_sub <- full_sub %>% arrange(adtime)
  approx(x = full_sub$adtime, y = full_sub$val, xout = x_grid, rule = 1)$y
}

interp_full_time <- function(full_sub, x_grid) {
  if (is.null(full_sub) || nrow(full_sub) == 0)
    return(rep(NA_real_, length(x_grid)))
  full_sub <- full_sub %>% arrange(val)
  approx(x = full_sub$val, y = full_sub$adtime, xout = x_grid, rule = 1)$y
}

#' Join full-sample curve onto CI grid as 'fullsample' column.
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
      plot.subtitle    = element_blank(),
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
# 4.  PANEL BUILDERS  (colour by group; facet by scheme x proc)
# =========================================================================

build_left_panel <- function(ci_val_full, facet_layer) {
  ggplot() +
    geom_ribbon(
      data    = ci_val_full %>% filter(!is.na(lo), !is.na(hi)),
      mapping = aes(x = x, ymin = lo, ymax = hi,
                    fill = group, group = group),
      alpha = 0.25, colour = NA
    ) +
    geom_line(
      data    = ci_val_full %>% filter(!is.na(fullsample)),
      mapping = aes(x = x, y = fullsample, group = group),
      colour = "white", linewidth = 1.25, lineend = "round"
    ) +
    geom_line(
      data    = ci_val_full %>% filter(!is.na(fullsample)),
      mapping = aes(x = x, y = fullsample, colour = group, group = group),
      linewidth = 1, lineend = "round"
    ) +
    geom_vline(xintercept = 0,    linetype = "dashed", col = "grey") +
    geom_hline(yintercept = VAL0, linetype = "dashed", col = "grey") +
    facet_layer +
    scale_colour_manual(values = GROUP_COLS, name = "Group") +
    scale_fill_manual(  values = GROUP_COLS, name = "Group") +
    labs(x = "Time from threshold (years)",
         y = "Centiloid") +
    theme_sila("none")
}

build_right_cl <- function(snap_df, facet_layer) {
  ggplot(snap_df,
         aes(x = snap, y = point_est, ymin = lo, ymax = hi,
             colour = group, group = group)) +
    geom_hline(yintercept = VAL0, linetype = "dashed", col = "grey") +
    geom_pointrange(position  = position_dodge(width = 0.6),
                    linewidth = 0.7, size = 0.55, fatten = 3) +
    facet_layer +
    scale_colour_manual(values = GROUP_COLS, name = "Group") +
    scale_x_continuous(breaks = SNAP_TIMES, labels = SNAP_TIMES) +
    labs(x = "Time from threshold (years)",
         y = "Centiloid (estimate + 95% CI)") +
    theme_sila("bottom")
}

build_right_time <- function(snap_df, facet_layer) {
  ggplot(snap_df,
         aes(x = snap, y = point_est, ymin = lo, ymax = hi,
             colour = group, group = group)) +
    geom_hline(yintercept = 0, linetype = "dashed", col = "grey") +
    geom_pointrange(position  = position_dodge(width = 3),
                    linewidth = 0.7, size = 0.55, fatten = 3) +
    facet_layer +
    scale_colour_manual(values = GROUP_COLS, name = "Group") +
    scale_x_continuous(breaks = SNAP_VALS, labels = SNAP_VALS) +
    labs(x = "Centiloid",
         y = "Time from threshold (years) + 95% CI") +
    theme_sila("bottom")
}

# ---- Combine and export -------------------------------------------------
combine_and_export <- function(fig_left, fig_right, file_suffix, base_dir) {
  # Taller figure: 2 scheme rows x 3 proc cols.
  fig_width  <- 18
  fig_height <- 9

  fig      <- (fig_left + fig_right) + plot_layout(widths = c(2, 1))
  out_stem <- file.path(base_dir,
    paste0("SILA_tsila_trajectory_pointrange_studycomp_apoe_sex_combined",
           file_suffix))

  print(fig)
  pdf(paste0(out_stem, ".pdf"), width = fig_width, height = fig_height)
  print(fig); dev.off()
  ggsave(paste0(out_stem, ".png"), fig,
         width = fig_width, height = fig_height, dpi = 300)
  message("  Saved: ", basename(out_stem), ".pdf/.png")
}

# ---- Export snap-point table to CSV --------------------------------------
export_snap_csv <- function(snap_df, file_suffix, orientation, base_dir) {
  if (is.null(snap_df) || nrow(snap_df) == 0) return(invisible(NULL))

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
    paste0("SILA_tsila_trajectory_pointrange_studycomp_apoe_sex_combined",
           file_suffix, ".csv"))
  write.csv(out, out_path, row.names = FALSE)
  message("  Saved: ", basename(out_path))
}

# =========================================================================
# 5.  COMBINED FIGURE BUILDER
#     group_vars = c("scheme", "proc", "group"): one CI curve per
#     scheme x proc x group cell. facet_grid(scheme ~ proc) lays the
#     cells out; colour distinguishes groups within each panel.
# =========================================================================

build_combined_figure <- function(boot_tsila, full_tsila) {

  df      <- boot_tsila
  full_df <- full_tsila

  if (nrow(df) == 0) {
    message("  No bootstrap data — skipping."); return(invisible(NULL))
  }
  if (nrow(full_df) == 0) {
    message("  No full-sample data — skipping."); return(invisible(NULL))
  }

  # Stable factor ordering for facets + colour legend.
  df <- df %>%
    mutate(scheme = factor(scheme, levels = SCHEME_LEVELS),
           proc   = factor(proc,   levels = PROC_LEVELS),
           group  = factor(group,  levels = GROUP_LEVELS))
  full_df <- full_df %>%
    mutate(scheme = factor(scheme, levels = SCHEME_LEVELS),
           proc   = factor(proc,   levels = PROC_LEVELS),
           group  = factor(group,  levels = GROUP_LEVELS))

  group_vars <- c("scheme", "proc", "group")

  message("  CI grids (val)...")
  ci_val  <- build_all_ci_grids(df, "adtime", "val",    group_vars)
  message("  CI grids (time)...")
  ci_time <- build_all_ci_grids(df, "val",    "adtime", group_vars)
  if (nrow(ci_val) == 0) {
    message("  CI grid empty — skipping."); return(invisible(NULL))
  }

  ci_val_full  <- join_full_to_ci(ci_val,  full_df, group_vars, interp_full_val)
  ci_time_full <- join_full_to_ci(ci_time, full_df, group_vars, interp_full_time)

  snap_cl   <- extract_snaps(ci_val_full,  group_vars, SNAP_TIMES)
  snap_time <- extract_snaps(ci_time_full, group_vars, SNAP_VALS)

  facet_lyr <- combined_facet_layer()
  fig_left  <- build_left_panel(ci_val_full, facet_lyr)

  if (nrow(snap_cl) > 0) {
    combine_and_export(
      fig_left,
      build_right_cl(snap_cl, facet_lyr),
      "_fullref", base_dir)
    export_snap_csv(snap_cl, "_fullref", "cl", base_dir)
  }

  if (nrow(snap_time) > 0) {
    combine_and_export(
      fig_left,
      build_right_time(snap_time, facet_lyr),
      "_fullref_time", base_dir)
    export_snap_csv(snap_time, "_fullref_time", "time", base_dir)
  }

  invisible(NULL)
}

# =========================================================================
# 6.  RUN
# =========================================================================

message("\n=== Combined sex + APOE figure (scheme x proc) ===")
build_combined_figure(boot_tsila, full_tsila)

message("\nAll done. Output written to: ", base_dir)
