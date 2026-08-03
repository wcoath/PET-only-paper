###############################################################################
# plot_time_by_value_query_points_final_full.R
#
# Interpolated TIME-by-VALUE at fixed query Centiloid points for the two
# POOLED processing pipelines (final-full-sample outputs).
#
# For each query Centiloid value (e.g. 20, 30, ..., 150 CL) this reports the
# modelled TIME FROM THRESHOLD (adtime, years) it takes to reach that CL,
# i.e. the tsila curve inverted (val -> adtime), with a bootstrap 95% CI.
# This mirrors the snap-point / pointrange computation in
#   SILA_tdrs_rates_pointrange_all_PETonly_studycomp_apoe_sex_cb_bands_tbl.R
# (extract_snaps): interpolate the bootstrap CI grid and the full-sample
# curve at the query points, then draw point estimate + 95% CI.
#
# The CENTRAL value is the SINGLE-RUN full-sample estimate (the point
# estimate on the real data); the bootstrap supplies only the 95% CI. The CI
# is CLIPPED to the single-run model range (no estimate where the point
# estimate curve does not reach), consistent with the pooled-curves script.
#
# Inputs (same as plot_tsila_tdrs_pooled_curves_final_full.R):
#   <single_dir>/<proc>_final_pooled_single_tsila.csv      (point estimate)
#   <boot_dir>/<proc>_final_pooled_bootstrap_boot_tsila.csv (B replicates)
#       both with columns: val (Centiloid), adtime (years from threshold),
#       and (bootstrap files only) a `bootstrap` replicate id.
#
# Outputs (in <boot_dir>/R_analysis/pooled_curves/):
#   pooled_<proc>_time_by_value.png   - trajectory (time vs CL, single-run +
#                                       95% band) | pointrange at query CLs
#   pooled_combined_time_by_value.png - both procs overlaid by colour
#   pooled_<proc>_time_by_value.csv   - proc, cl, time_estimate,
#                                       time_lo95, time_hi95
#   pooled_combined_time_by_value.csv
#
# Author: William Coath
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

# =========================================================================
# 0.  CONFIG
# =========================================================================

boot_dir   <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/final_full_pooled_bootstrap"
single_dir <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/final_full_pooled_models"
out_dir    <- file.path(boot_dir, "R_analysis", "pooled_curves")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

pos_threshold <- 20    # Centiloid threshold (t = 0); matches MATLAB cp = 20

proc_tags   <- c("wc", "wcwm")
proc_labels <- c(wc = "TEMPOS-WC", wcwm = "TEMPOS-COMP")
PROC_LEVELS <- c("TEMPOS-WC", "TEMPOS-COMP")
PROC_COLS   <- c("TEMPOS-WC" = "#0072B2", "TEMPOS-COMP" = "#D55E00")

# Query Centiloid values at which to report time + 95% CI. Points outside a
# proc's modelled range are dropped automatically (clip to single-run range).
QUERY_LO <- 20
QUERY_HI <- 150
QUERY_BY <- 10
QUERY_CL <- seq(QUERY_LO, QUERY_HI, by = QUERY_BY)

# CI-grid settings for the trajectory band (mirrors the reference script).
N_GRID       <- 500
MIN_COVERAGE <- 0.10   # mask grid points supported by < 10% of replicates

# Pointrange horizontal dodge so the two procs don't overlap at each query CL.
DODGE_W <- 3

# =========================================================================
# 1.  LOADERS
# =========================================================================

load_one <- function(dir, fname, proc_tag) {
  fp <- file.path(dir, fname)
  if (!file.exists(fp)) {
    message("Missing: ", basename(fp))
    return(NULL)
  }
  read.csv(fp) %>%
    mutate(proc = factor(proc_labels[[proc_tag]], levels = PROC_LEVELS))
}

load_boot_tsila   <- function(pt) load_one(boot_dir,   sprintf("%s_final_pooled_bootstrap_boot_tsila.csv", pt), pt)
load_single_tsila <- function(pt) load_one(single_dir, sprintf("%s_final_pooled_single_tsila.csv",         pt), pt)

# =========================================================================
# 2.  HELPERS  (interpolation + banding, val -> adtime; grouped by proc)
# =========================================================================

# Interpolate y at x_grid for one replicate; NA outside the modelled range.
interp_replicate <- function(rep_df, x_grid, x_col, y_col) {
  xv <- rep_df[[x_col]]; yv <- rep_df[[y_col]]
  ok <- !is.na(xv) & !is.na(yv)
  xv <- xv[ok]; yv <- yv[ok]
  if (length(unique(xv)) < 2) return(rep(NA_real_, length(x_grid)))
  o <- order(xv); xv <- xv[o]; yv <- yv[o]
  approx(x = xv, y = yv, xout = x_grid, rule = 1, ties = "ordered")$y
}

# Bootstrap CI grid for one proc: x = val (CL) grid, y = adtime (time).
# For each replicate, interpolate adtime onto the val grid; per grid value,
# take 2.5/97.5 percentiles across replicates. Grid points supported by
# < min_cov of replicates are masked to NA.
compute_ci_grid <- function(df, x_col = "val", y_col = "adtime",
                            n_grid = N_GRID, min_cov = MIN_COVERAGE) {
  reps    <- df %>% filter(bootstrap != 0)
  rep_ids <- unique(reps$bootstrap)
  if (length(rep_ids) < 2) {
    warning("Fewer than 2 replicates - CI grid skipped.")
    return(NULL)
  }
  x_range <- range(reps[[x_col]], na.rm = TRUE)
  if (any(!is.finite(x_range))) return(NULL)
  x_grid <- seq(x_range[1], x_range[2], length.out = n_grid)

  mat <- map(rep_ids, function(b) {
    sub <- reps %>% filter(bootstrap == b)
    interp_replicate(sub, x_grid, x_col, y_col)
  }) %>% do.call(rbind, .)

  coverage <- colMeans(!is.na(mat))
  lo_y  <- apply(mat, 2, quantile, probs = 0.025, na.rm = TRUE)
  hi_y  <- apply(mat, 2, quantile, probs = 0.975, na.rm = TRUE)
  med_y <- apply(mat, 2, median,                  na.rm = TRUE)

  mask <- coverage < min_cov
  lo_y[mask] <- NA; hi_y[mask] <- NA; med_y[mask] <- NA

  data.frame(x = x_grid, lo = lo_y, hi = hi_y, median = med_y,
             coverage = coverage)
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

# Interpolate the single-run curve (point estimate) onto the val grid.
interp_full_y <- function(full_sub, x_grid, x_col, y_col) {
  if (is.null(full_sub) || nrow(full_sub) == 0)
    return(rep(NA_real_, length(x_grid)))
  full_sub <- full_sub %>%
    filter(!is.na(.data[[x_col]]), !is.na(.data[[y_col]])) %>%
    arrange(.data[[x_col]])
  if (nrow(full_sub) < 2) return(rep(NA_real_, length(x_grid)))
  approx(x = full_sub[[x_col]], y = full_sub[[y_col]],
         xout = x_grid, rule = 1, ties = "ordered")$y
}

# Attach the single-run point estimate (fullsample) to the CI grid, per proc,
# then CLIP the band to the single-run model range: drop the CI wherever the
# point estimate curve does not reach.
join_full_to_ci <- function(ci_all, full_df, group_vars, x_col, y_col) {
  ci_all %>%
    group_by(across(all_of(group_vars))) %>%
    group_modify(~ {
      full_sub <- full_df
      for (gv in group_vars) {
        gval <- unique(.y[[gv]])
        full_sub <- full_sub %>% filter(.data[[gv]] == gval)
      }
      .x$fullsample <- interp_full_y(full_sub, .x$x, x_col, y_col)
      .x
    }) %>%
    ungroup() %>%
    mutate(lo = if_else(is.na(fullsample), NA_real_, lo),
           hi = if_else(is.na(fullsample), NA_real_, hi))
}

# Interpolate point estimate + CI at the query CL values, per proc. Query
# points outside the valid (point estimate present, CI covered) range are
# dropped, so the table is clipped to the single-run model range.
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
# 3.  THEME + PANELS
# =========================================================================

theme_sila <- function(legend_pos = "bottom") {
  theme_bw(base_size = 12) +
    theme(
      plot.title       = element_text(face = "bold", size = 12),
      legend.position  = legend_pos,
      panel.grid.minor = element_blank(),
      axis.title       = element_text(size = 11)
    )
}

Y_LAB <- "Time from 20 CL threshold (years)"

# LEFT panel: continuous time-vs-CL with single-run line + 95% band.
build_traj_panel <- function(ci_full, show_legend = TRUE) {
  if (is.null(ci_full) || nrow(ci_full) == 0) return(NULL)
  ci_full        <- ci_full %>% arrange(proc, x)
  levels_present <- levels(droplevels(ci_full$proc))

  ggplot() +
    geom_ribbon(
      data    = ci_full %>% filter(!is.na(lo), !is.na(hi)),
      mapping = aes(x = x, ymin = lo, ymax = hi, fill = proc, group = proc),
      alpha = 0.18, colour = NA
    ) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45",
               linewidth = 0.4) +
    geom_vline(xintercept = pos_threshold, linetype = "dashed",
               colour = "grey45", linewidth = 0.4) +
    geom_line(
      data    = ci_full %>% filter(!is.na(fullsample)),
      mapping = aes(x = x, y = fullsample, colour = proc, group = proc),
      linewidth = 1.1
    ) +
    scale_colour_manual(values = PROC_COLS, breaks = levels_present,
                        name = "Processing",
                        guide = if (show_legend) "legend" else "none") +
    scale_fill_manual(values = PROC_COLS, breaks = levels_present,
                      name = "Processing", guide = "none") +
    labs(x = "Centiloid", y = Y_LAB, title = "Modelled time vs. Centiloid") +
    theme_sila(if (show_legend) "bottom" else "none")
}

# RIGHT panel: point estimate + 95% CI at the query CL values.
build_right_panel <- function(snap_df, show_legend = TRUE, dodge_w = DODGE_W) {
  if (is.null(snap_df) || nrow(snap_df) == 0) return(NULL)
  levels_present <- levels(droplevels(snap_df$proc))

  ggplot(snap_df,
         aes(x = snap, y = point_est, ymin = lo, ymax = hi,
             colour = proc, group = proc)) +
    geom_vline(xintercept = pos_threshold, linetype = "dashed",
               colour = "grey45", linewidth = 0.4) +
    geom_pointrange(position = position_dodge(width = dodge_w),
                    linewidth = 0.7, size = 0.5, fatten = 3) +
    scale_colour_manual(values = PROC_COLS, breaks = levels_present,
                        name = "Processing",
                        guide = if (show_legend) "legend" else "none") +
    scale_x_continuous(breaks = QUERY_CL) +
    labs(x = "Centiloid",
         y = paste0(Y_LAB, "\n(estimate + 95% CI)"),
         title = "Time at query Centiloid values") +
    theme_sila(if (show_legend) "bottom" else "none")
}

combine_and_export <- function(fig_left, fig_right, file_stem, title,
                               width = 12, height = 5, dpi = 200) {
  if (is.null(fig_left) && is.null(fig_right)) {
    message("  nothing to plot for ", file_stem)
    return(invisible(NULL))
  }
  if (is.null(fig_right)) {
    fig <- fig_left
  } else if (is.null(fig_left)) {
    fig <- fig_right
  } else {
    fig <- (fig_left | fig_right) +
      plot_layout(widths = c(2, 1), guides = "collect")
  }
  fig <- fig +
    plot_annotation(title = title,
                    theme = theme(plot.title = element_text(face = "bold",
                                                            size = 14))) &
    theme(legend.position = "bottom")
  out_file <- file.path(out_dir, sprintf("pooled_%s_time_by_value.png", file_stem))
  ggsave(out_file, fig, width = width, height = height, dpi = dpi)
  message("  wrote: ", basename(out_file))
  invisible(fig)
}

export_snap_csv <- function(snap_df, file_stem) {
  if (is.null(snap_df) || nrow(snap_df) == 0) {
    message("  no query-point estimates for ", file_stem)
    return(invisible(NULL))
  }
  out <- snap_df %>%
    rename(cl = snap, time_estimate = point_est,
           time_lo95 = lo, time_hi95 = hi) %>%
    dplyr::select(proc, cl, time_estimate, time_lo95, time_hi95) %>%
    arrange(proc, cl)
  out_path <- file.path(out_dir, sprintf("pooled_%s_time_by_value.csv", file_stem))
  write.csv(out, out_path, row.names = FALSE)
  message("  wrote: ", basename(out_path))
  invisible(out)
}

# =========================================================================
# 4.  LOAD + COMPUTE  (once, both procs)
# =========================================================================

boot_tsila_all   <- map_dfr(proc_tags, load_boot_tsila)
single_tsila_all <- map_dfr(proc_tags, load_single_tsila)

if (is.null(single_tsila_all) || nrow(single_tsila_all) == 0)
  stop("No single-run tsila curves found in: ", single_dir)
if (is.null(boot_tsila_all) || nrow(boot_tsila_all) == 0)
  stop("No bootstrap tsila curves found in: ", boot_dir,
       " (needed for the 95% CI).")

group_vars <- c("proc")

# CI grid (time vs CL) + single-run point estimate, clipped to single range.
ci      <- build_all_ci_grids(boot_tsila_all, "val", "adtime", group_vars)
ci_full <- join_full_to_ci(ci, single_tsila_all, group_vars, "val", "adtime")

# Point estimate + 95% CI at the query Centiloid values.
snap_all <- extract_snaps(ci_full, group_vars, QUERY_CL)

# =========================================================================
# 5.  COMBINED FIGURE + CSV  (both procs overlaid by colour)
# =========================================================================
cat("\n=== combined (TEMPOS-WC vs TEMPOS-COMP) ===\n")
combine_and_export(
  build_traj_panel(ci_full,  show_legend = TRUE),
  build_right_panel(snap_all, show_legend = TRUE),
  file_stem = "combined",
  title     = "Time by value at query Centiloids - TEMPOS-WC vs TEMPOS-COMP"
)
export_snap_csv(snap_all, "combined")

# =========================================================================
# 6.  PER-PROC FIGURES + CSVs
# =========================================================================
for (pt in proc_tags) {
  plab <- proc_labels[[pt]]
  cat(sprintf("\n=== %s ===\n", plab))

  cf <- ci_full  %>% filter(proc == plab)
  sn <- snap_all %>% filter(proc == plab)
  if (nrow(cf) == 0) {
    message("  no data for ", plab, " - skipping.")
    next
  }

  combine_and_export(
    build_traj_panel(cf,  show_legend = FALSE),
    build_right_panel(sn, show_legend = FALSE),
    file_stem = pt,
    title     = sprintf("Time by value at query Centiloids - %s", plab)
  )
  export_snap_csv(sn, pt)
}

cat(sprintf("\nAll done. Outputs in:\n  %s\n", out_dir))
