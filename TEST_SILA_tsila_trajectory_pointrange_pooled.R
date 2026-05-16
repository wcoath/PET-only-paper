###########################################################
# TEST version — pooled-only tsila trajectory + pointrange CI
#
# Quick-look script before running the full
# scheme/cohort/tracer combinations. Reads only the pooled
# per-proc tsila outputs from boot_gmm_run1/.
#
# Procs: wc, wcwm only.
#
# Two panels:
#   LEFT  — bootstrap replicate trajectories + full-sample reference line
#   RIGHT — pointrange of full-sample estimate + 95% bootstrap CI at:
#             * fixed time-from-threshold snap points (CL orientation)
#             * fixed Centiloid snap points (TIME orientation)
#
# Each orientation is exported as its own figure.
#
# Inputs (in {base_dir}/boot_gmm_run1/):
#   boot_studycomp_{proc}_fulldata_pooled_boot_tsila.csv
#   full_studycomp_{proc}_fulldata_pooled_full_tsila.csv
#   full_studycomp_{proc}_fulldata_pooled_full_gmm.csv  (for the val0 line)
#
# Author: Will Coath
# Date:   2026-04-30
###########################################################

library(dplyr)
library(purrr)
library(ggplot2)
library(patchwork)

# =========================================================================
# 0.  USER SETTINGS
# =========================================================================

base_dir   <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output"
run_dir    <- file.path(base_dir, "boot_gmm_run1")

procs_pooled <- c("wc", "wcwm","study")

# Right-panel snap points
SNAP_TIMES <- seq(0, 25, by = 5)    # years A+
SNAP_VALS  <- seq(20, 160, by = 20) # Centiloid

# CI grid constants (mirror the production script)
MIN_COVERAGE <- 0.10
N_GRID       <- 500
ALPHA_REP    <- 0.15

PROC_LABELS <- c(wcwm = "tWCWM",
                 wc   = "tWC",
                 study = "study-specific")

PROC_COLS <- c(wcwm = "#762A83",
               wc   = "#1B7837",
               study = "orange")

# =========================================================================
# 1.  LOAD POOLED FILES
# =========================================================================

read_pooled <- function(proc, prefix, file_type, run_dir) {
  fname <- paste0(prefix, "_studycomp_", proc, "_fulldata_pooled_", file_type, ".csv")
  fpath <- file.path(run_dir, fname)
  if (!file.exists(fpath)) {
    warning(sprintf("File not found, skipping: %s", fname))
    return(NULL)
  }
  read.csv(fpath) %>% mutate(proc = proc)
}

pooled_boot_tsila <- map_dfr(procs_pooled, read_pooled,
                             prefix = "boot", file_type = "boot_tsila",
                             run_dir = run_dir)
pooled_full_tsila <- map_dfr(procs_pooled, read_pooled,
                             prefix = "full", file_type = "full_tsila",
                             run_dir = run_dir)
pooled_full_gmm   <- map_dfr(procs_pooled, read_pooled,
                             prefix = "full", file_type = "full_gmm",
                             run_dir = run_dir)

if (nrow(pooled_boot_tsila) == 0)
  stop("No pooled bootstrap tsila files loaded from: ", run_dir)
if (nrow(pooled_full_tsila) == 0)
  stop("No pooled full-sample tsila files loaded from: ", run_dir)

cat(sprintf("Loaded boot_tsila: %d rows | full_tsila: %d rows | full_gmm: %d rows\n",
            nrow(pooled_boot_tsila), nrow(pooled_full_tsila), nrow(pooled_full_gmm)))

# =========================================================================
# 2.  HELPERS  (lifted from production script)
# =========================================================================

interp_replicate <- function(rep_df, x_grid, x_col, y_col) {
  xv <- rep_df[[x_col]]
  yv <- rep_df[[y_col]]
  if (length(unique(xv)) < 2) return(rep(NaN, length(x_grid)))
  approx(x = xv, y = yv, xout = x_grid, rule = 1)$y
}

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
# 3.  BUILD CI GRIDS
# =========================================================================

message("Computing CI grids (val vs adtime)...")
ci_val  <- build_all_ci_grids(pooled_boot_tsila, "adtime", "val",    "proc")

message("Computing CI grids (adtime vs val)...")
ci_time <- build_all_ci_grids(pooled_boot_tsila, "val",    "adtime", "proc")

ci_val_full  <- join_full_to_ci(ci_val,  pooled_full_tsila, "proc", interp_full_val)
ci_time_full <- join_full_to_ci(ci_time, pooled_full_tsila, "proc", interp_full_time)

snap_cl   <- extract_snaps(ci_val_full,  "proc", SNAP_TIMES)
snap_time <- extract_snaps(ci_time_full, "proc", SNAP_VALS)

reps_traj <- pooled_boot_tsila %>% filter(bootstrap != 0)

# Per-proc full-sample threshold (for the dashed horizontal reference line)
val0_by_proc <- if (nrow(pooled_full_gmm) > 0) {
  pooled_full_gmm %>% select(proc, val0 = threshold)
} else {
  message("No full_gmm available — left-panel y-axis threshold reference will be omitted.")
  NULL
}

# =========================================================================
# 4.  LEFT PANEL — replicate trajectories + full-sample mean
# =========================================================================

fig_left <- ggplot() +
  geom_line(
    data    = reps_traj %>% arrange(proc, bootstrap, adtime),
    mapping = aes(x = adtime, y = val,
                  group  = interaction(bootstrap, proc),
                  colour = proc),
    alpha = ALPHA_REP, linewidth = 0.25
  ) +
  # White halo behind the full-sample line for legibility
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
  geom_vline(xintercept = 0, linetype = "dashed", colour = "black", alpha = 0.4)

# Add per-proc threshold reference lines if available
if (!is.null(val0_by_proc)) {
  fig_left <- fig_left + geom_hline(
    data    = val0_by_proc,
    mapping = aes(yintercept = val0, colour = proc),
    linetype = "dashed", linewidth = 0.5, alpha = 0.5,
    inherit.aes = FALSE
  )
}

fig_left <- fig_left +
  scale_colour_manual(values = PROC_COLS, labels = PROC_LABELS,
                      name = "Processing") +
  labs(x = "Time from threshold (years)", y = "Centiloid",
       title    = "TEST: SILA Value vs. Time (pooled, wc vs wcwm)",
       subtitle = "Trajectory + bootstrap replicates  |  dashed h-lines = full-sample GMM threshold per proc") +
  theme_sila("none")

# =========================================================================
# 5.  RIGHT PANEL — pointrange (CL orientation: y = Centiloid at fixed times)
# =========================================================================

if (nrow(snap_cl) > 0) {
  fig_right_cl <- ggplot(snap_cl,
       aes(x = snap, y = point_est, ymin = lo, ymax = hi,
           colour = proc, group = proc)) +
    geom_pointrange(position  = position_dodge(width = 0.6),
                    linewidth = 0.7, size = 0.55, fatten = 3) +
    scale_colour_manual(values = PROC_COLS, labels = PROC_LABELS,
                        name = "Processing") +
    scale_x_continuous(breaks = SNAP_TIMES, labels = SNAP_TIMES) +
    labs(x = "Time from threshold (years)",
         y = "Centiloid (estimate + 95% CI)",
         title    = "TEST: 95% CI at 5-year Intervals",
         subtitle = sprintf("Estimate \u00b1 95%% bootstrap CI  |  intervals: %s yr A+",
                            paste(SNAP_TIMES, collapse = ", "))) +
    theme_sila("bottom")
} else {
  fig_right_cl <- NULL
  message("No CL snap points fell inside CI coverage — skipping CL right panel.")
}

# =========================================================================
# 6.  RIGHT PANEL — pointrange (TIME orientation: y = time at fixed CLs)
# =========================================================================

if (nrow(snap_time) > 0) {
  fig_right_time <- ggplot(snap_time,
       aes(x = snap, y = point_est, ymin = lo, ymax = hi,
           colour = proc, group = proc)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "black", alpha = 0.4) +
    geom_pointrange(position  = position_dodge(width = 3),
                    linewidth = 0.7, size = 0.55, fatten = 3) +
    scale_colour_manual(values = PROC_COLS, labels = PROC_LABELS,
                        name = "Processing") +
    scale_x_continuous(breaks = SNAP_VALS, labels = SNAP_VALS) +
    labs(x = "Centiloid",
         y = "Time from threshold (years) + 95% CI",
         title    = "TEST: Time from Threshold + 95% CI",
         subtitle = sprintf("Estimate \u00b1 95%% bootstrap CI  |  at CL values: %s",
                            paste(SNAP_VALS, collapse = ", "))) +
    theme_sila("bottom")
} else {
  fig_right_time <- NULL
  message("No TIME snap points fell inside CI coverage — skipping TIME right panel.")
}

# =========================================================================
# 7.  COMBINE AND EXPORT
# =========================================================================

export_combined <- function(fig_left, fig_right, file_suffix, run_dir,
                            fig_width = 14, fig_height = 6) {
  if (is.null(fig_right)) {
    message("  Skipping export of ", file_suffix, " (right panel empty).")
    return(invisible(NULL))
  }
  fig <- (fig_left + fig_right) + plot_layout(widths = c(2, 1))
  out_stem <- file.path(run_dir,
    paste0("TEST_SILA_tsila_trajectory_pointrange_pooled", file_suffix))
  print(fig)
  pdf(paste0(out_stem, ".pdf"), width = fig_width, height = fig_height)
  print(fig); dev.off()
  ggsave(paste0(out_stem, ".png"), fig,
         width = fig_width, height = fig_height, dpi = 300)
  message("Saved: ", basename(out_stem), ".pdf/.png in ", run_dir)
}

export_combined(fig_left, fig_right_cl,   "_fullref",      run_dir)
export_combined(fig_left, fig_right_time, "_fullref_time", run_dir)

# =========================================================================
# 8.  SUMMARY CSVs
#
#   Four tables, mirroring what each plot element draws:
#     1. CI grid (val vs adtime)  — the left-panel trajectory line + ribbon
#     2. CI grid (adtime vs val)  — same data, time-orientation
#     3. CL snap points           — right-panel pointranges, CL orientation
#     4. TIME snap points         — right-panel pointranges, TIME orientation
# =========================================================================

stem_grid <- file.path(run_dir, "TEST_SILA_tsila_trajectory_pointrange_pooled")

# CI grids: rename `x` to make the orientation explicit in the CSV header.
ci_val_export <- ci_val_full %>%
  rename(adtime = x, val_fullsample = fullsample, val_lo = lo, val_hi = hi)
ci_time_export <- ci_time_full %>%
  rename(val = x, time_fullsample = fullsample, time_lo = lo, time_hi = hi)

write.csv(ci_val_export,
          paste0(stem_grid, "_summary_CI_grid_val_vs_adtime.csv"),
          row.names = FALSE)
write.csv(ci_time_export,
          paste0(stem_grid, "_summary_CI_grid_adtime_vs_val.csv"),
          row.names = FALSE)

# Snap-point summaries: rename for clarity.
if (nrow(snap_cl) > 0) {
  snap_cl_export <- snap_cl %>%
    rename(adtime_yr = snap, val_estimate = point_est,
           val_lo = lo, val_hi = hi)
  write.csv(snap_cl_export,
            paste0(stem_grid, "_summary_snap_CL_at_times.csv"),
            row.names = FALSE)
}

if (nrow(snap_time) > 0) {
  snap_time_export <- snap_time %>%
    rename(val = snap, adtime_estimate = point_est,
           adtime_lo = lo, adtime_hi = hi)
  write.csv(snap_time_export,
            paste0(stem_grid, "_summary_snap_time_at_CLs.csv"),
            row.names = FALSE)
}

message("Saved summary CSVs:")
message("  ", basename(stem_grid), "_summary_CI_grid_val_vs_adtime.csv")
message("  ", basename(stem_grid), "_summary_CI_grid_adtime_vs_val.csv")
if (nrow(snap_cl) > 0)
  message("  ", basename(stem_grid), "_summary_snap_CL_at_times.csv")
if (nrow(snap_time) > 0)
  message("  ", basename(stem_grid), "_summary_snap_time_at_CLs.csv")

message("\nAll done. Output written to: ", run_dir)
