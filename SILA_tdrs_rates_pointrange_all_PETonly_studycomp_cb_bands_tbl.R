###########################################################
# SILA Bootstrap — TDRS Rates + Proportion Positive trajectories
# Each figure is two-panel:
#   LEFT  — bootstrap replicates + full-sample reference + 95% CI ribbon,
#           y vs val (Centiloid) across the full range.
#   RIGHT — pointrange of full-sample estimate + 95% bootstrap CI, snapped
#           to fixed Centiloid values (SNAP_VALS_TDRS, defaults 0..50 by 5).
#
# Generated for each stratification scheme:
#   1. "cohort"        — facet by proc, colour by cohort
#   2. "tracer"        — facet by proc, colour by tracer
#   3. "cohort_tracer" — facet by proc x cohort, colour by tracer
#
# Two y-axis quantities are produced per scheme:
#   RATE    — y = rate           (Centiloid/yr or equivalent)
#   PROPPOS — y = npos / tot     (proportion positive)
# Both plotted vs x = val (Centiloid).
#
# Pooled figures compare wcwm vs wc on a single panel.
# Custom comparison figures are produced separately for wcwm, wc,
# and a proc-comparison version showing both faceted by proc.
#
# Rows with tot < MIN_TOT are filtered out so curves are based on
# enough datapoints.
#
# Output suffixes:
#   _rate     — rate vs val
#   _proppos  — proportion positive vs val
#
# CSV companion tables (one per right-panel figure) are written alongside
# the .pdf/.png outputs with matching stems:
#   *_rate.csv     columns: <group cols>, cl, rate_estimate, rate_lo95, rate_hi95
#   *_proppos.csv  columns: <group cols>, cl, proppos_estimate, proppos_lo95, proppos_hi95
#
# VARIANT (_cb_bands_):
#   * Colour palettes replaced with the Okabe-Ito colourblind-friendly
#     set (semantic colour roles preserved where possible: ADNI=blue,
#     OASIS=vermillion, WISC=bluish-green, etc.). POOLED stays grey.
#   * Left panels show the 95% CI band (ribbon) only — the bootstrap
#     replicate trajectories are no longer drawn.
#
# Inputs:
#   boot_tdrs   — combined_boot_tdrs.csv
#   full_tdrs   — combined_full_tdrs.csv
#   {proc}_fulldata_pooled_boot_tdrs.csv  (one per proc)
#   {proc}_fulldata_pooled_full_tdrs.csv  (one per proc)
#
# Author: Will Coath
# Date:   2026-04-29
###########################################################

library(dplyr)
library(purrr)
library(ggplot2)
library(patchwork)

# =========================================================================
# 0.  USER SETTINGS
# =========================================================================

base_dir   <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output"
boot_tdrs  <- read.csv(paste0(base_dir, "/studycomp_combined_boot_tdrs.csv"))
full_tdrs  <- read.csv(paste0(base_dir, "/studycomp_combined_full_tdrs.csv"))

# ---- Pooled files — one per proc (boot only; no full-pooled file) -------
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

pooled_boot_tdrs <- map_dfr(procs_pooled, read_pooled_file,
                            file_type = "boot_tdrs", base_dir = base_dir)
pooled_full_tdrs <- map_dfr(procs_pooled, read_pooled_file,
                            file_type = "full_tdrs", base_dir = base_dir)

if (nrow(pooled_boot_tdrs) == 0)
  warning("No pooled bootstrap tdrs files loaded — pooled plots will be skipped.")
if (nrow(pooled_full_tdrs) == 0)
  message("No pooled full-sample tdrs files — pooled plots will fall back to bootstrap median.")

# ---- Constants ----------------------------------------------------------
MIN_COVERAGE <- 0.1
N_GRID       <- 500
ALPHA_REP    <- 0.15
MIN_TOT      <- 3   # filter rows where tot < MIN_TOT
SNAP_LO <- 0
SNAP_HI <- 35
SNAP_BY <- 5
# Right-panel snap points on the val (Centiloid) axis
SNAP_VALS_TDRS <- seq(SNAP_LO, SNAP_HI, by = SNAP_BY)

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

# Display-only relabelling for tracer legends. The data column and the
# names of TRACER_COLS stay "PIB" (so colour matching is unaffected);
# only the printed legend text is changed to "PiB". Any value other than
# the exact string "PIB" is passed through unchanged, so this is safe to
# apply to non-tracer scales (cohort/proc) too — they contain no "PIB".
relabel_tracers <- function(x) ifelse(x == "PIB", "PiB", x)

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

#' Add proportion-positive column (npos/tot) safely.
add_proppos <- function(df) {
  df %>% mutate(proppos = ifelse(tot > 0, npos / tot, NA_real_))
}

#' Filter rows where tot is below the minimum threshold.
filter_min_tot <- function(df, min_tot = MIN_TOT) {
  df %>% filter(!is.na(tot), tot >= min_tot)
}

interp_replicate <- function(rep_df, x_grid, x_col, y_col) {
  xv <- rep_df[[x_col]]
  yv <- rep_df[[y_col]]
  ok <- !is.na(xv) & !is.na(yv)
  xv <- xv[ok]; yv <- yv[ok]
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
  if (any(!is.finite(x_range))) return(NULL)
  x_grid  <- seq(x_range[1], x_range[2], length.out = n_grid)

  mat <- map(rep_ids, function(b) {
    sub <- reps %>% filter(bootstrap == b) %>% arrange(.data[[x_col]])
    interp_replicate(sub, x_grid, x_col, y_col)
  }) %>% do.call(rbind, .)

  coverage <- colMeans(!is.nan(mat) & !is.na(mat))
  lo_y     <- apply(mat, 2, quantile, probs = 0.025, na.rm = TRUE)
  hi_y     <- apply(mat, 2, quantile, probs = 0.975, na.rm = TRUE)
  med_y    <- apply(mat, 2, median,                 na.rm = TRUE)

  mask <- coverage < min_cov
  lo_y[mask]  <- NA
  hi_y[mask]  <- NA
  med_y[mask] <- NA

  data.frame(x = x_grid, lo = lo_y, hi = hi_y, median = med_y, coverage = coverage)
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

#' Interpolate a full-sample y(x) curve onto a CI grid x-vector.
interp_full_y <- function(full_sub, x_grid, x_col, y_col) {
  if (is.null(full_sub) || nrow(full_sub) == 0)
    return(rep(NA_real_, length(x_grid)))
  full_sub <- full_sub %>%
    arrange(.data[[x_col]]) %>%
    filter(!is.na(.data[[x_col]]), !is.na(.data[[y_col]]))
  if (nrow(full_sub) < 2) return(rep(NA_real_, length(x_grid)))
  approx(x = full_sub[[x_col]], y = full_sub[[y_col]],
         xout = x_grid, rule = 1)$y
}

#' Join full-sample curve onto CI grid as 'fullsample' column.
join_full_to_ci <- function(ci_all, full_df, group_vars, x_col, y_col) {
  ci_all %>%
    group_by(across(all_of(group_vars))) %>%
    group_modify(~ {
      full_sub <- full_df
      for (gv in group_vars) {
        gval <- unique(.y[[gv]])
        if (!is.na(gval))
          full_sub <- full_sub %>% filter(.data[[gv]] == gval)
      }
      .x$fullsample <- interp_full_y(full_sub, .x$x, x_col, y_col)
      .x
    }) %>%
    ungroup()
}

#' Extract snap-point estimates at fixed x snap values from a CI grid.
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
      plot.subtitle    = element_blank(),
      legend.position  = legend_pos,
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey92"),
      strip.text       = element_text(face = "bold")
    )
}

# =========================================================================
# 3.  Y-QUANTITY DEFINITIONS
#     Each defines: y-column name, axis label, file suffix, title fragment.
# =========================================================================

y_quantities <- list(
  rate = list(
    y_col      = "rate",
    y_label    = "Rate (Centiloid/yr)",
    file_tag   = "rate",
    title_frag = "Rate vs. Centiloid"
  ),
  proppos = list(
    y_col      = "proppos",
    y_label    = "Proportion positive slopes",
    file_tag   = "proppos",
    title_frag = "Proportion Positive vs. Centiloid",
    y_limits   = c(0, 1)
  )
)

# =========================================================================
# 4.  SCHEME DEFINITIONS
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
    title_extra      = "by Cohort"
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
    title_extra      = "by Tracer"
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
    title_extra      = "by Cohort \u00d7 Tracer"
  )
)

# =========================================================================
# 5.  FACET LAYER HELPER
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
# 6.  GENERIC TRAJECTORY PANEL BUILDER
#     reps_traj  : bootstrap replicate rows (long form, has bootstrap col)
#     ci_full    : CI grid with optional 'fullsample' column; otherwise
#                  the bootstrap median is used as the point estimate.
# =========================================================================

build_traj_panel <- function(reps_traj, ci_full,
                             y_col, y_label, y_limits,
                             colour_var, colour_pal, colour_name,
                             facet_layer, plot_title,
                             group_vars,
                             use_full_reference = TRUE) {

  # NOTE: reps_traj and group_vars are accepted for signature compatibility
  # with the replicate-trajectory variant but reps_traj is NOT drawn in this
  # _cb_bands_ version (only the CI band and point-estimate line are shown).

  # Decide the point-estimate column on the CI grid.
  ci_full <- ci_full %>%
    mutate(point_est = if (use_full_reference && "fullsample" %in% names(.))
             fullsample else median)

  p <- ggplot() +
    #area of snap vals
    annotate("rect", xmin = SNAP_LO, xmax = SNAP_HI, ymin = -Inf, ymax = Inf, alpha = 0.1
    ) +
    # CI ribbon
    geom_ribbon(
      data    = ci_full %>% filter(!is.na(lo), !is.na(hi)),
      mapping = aes(x = x, ymin = lo, ymax = hi,
                    fill  = .data[[colour_var]],
                    group = .data[[colour_var]]),
      alpha = 0.25, colour = NA
    ) +
    # White halo behind the point-estimate line for legibility
    geom_line(
      data    = ci_full %>% filter(!is.na(point_est)),
      mapping = aes(x = x, y = point_est, group = .data[[colour_var]]),
      colour = "white", linewidth = 1.25, lineend = "round"
    ) +
    geom_vline(xintercept = 20, linetype = "dashed", col = "grey") +
    # Point-estimate line (full-sample reference, or bootstrap median)
    geom_line(
      data    = ci_full %>% filter(!is.na(point_est)),
      mapping = aes(x = x, y = point_est,
                    colour = .data[[colour_var]],
                    group  = .data[[colour_var]]),
      linewidth = 1, lineend = "round"
    ) +
    { if (!is.null(facet_layer)) facet_layer } +
    scale_colour_manual(values = colour_pal, name = colour_name,
                         labels = relabel_tracers) +
    scale_fill_manual(  values = colour_pal, name = colour_name,
                         labels = relabel_tracers) +
    labs(x        = "Centiloid",
         y        = y_label#,
         #title    = plot_title,
         #subtitle = "Full-sample trajectory with 95% bootstrap CI band"
         ) +
    theme_sila("bottom")

  if (!is.null(y_limits))
    p <- p + coord_cartesian(ylim = y_limits)

  p
}

# =========================================================================
# 6b. RIGHT-PANEL BUILDER  (pointrange at snap vals)
# =========================================================================

build_right_panel <- function(snap_df,
                              y_label, y_limits,
                              colour_var, colour_pal, colour_name,
                              facet_layer, plot_title,
                              snap_points) {
  p <- ggplot(snap_df,
              aes(x      = snap,
                  y      = point_est,
                  ymin   = lo,
                  ymax   = hi,
                  colour = .data[[colour_var]],
                  group  = .data[[colour_var]])) +
    geom_vline(xintercept = 20, linetype = "dashed", col = "grey") +
    geom_pointrange(position  = position_dodge(width = 3),
                    linewidth = 0.7, size = 0.55, fatten = 3) +
    { if (!is.null(facet_layer)) facet_layer } +
    scale_colour_manual(values = colour_pal, name = colour_name,
                         labels = relabel_tracers) +
    scale_x_continuous(breaks = snap_points, labels = snap_points) +
    labs(x        = "Centiloid",
         y        = paste0(y_label, " (estimate + 95% CI)")#,
         #title    = plot_title,
         #subtitle = sprintf(
         #  "Estimate \u00b1 95%% bootstrap CI  |  at CL values: %s",
         #  paste(snap_points, collapse = ", "))
         ) +
    theme_sila("bottom")

  if (!is.null(y_limits))
    p <- p + coord_cartesian(ylim = y_limits)

  p
}

# ---- Combine and export -------------------------------------------------
combine_and_export <- function(fig_left, fig_right, fig_suffix,
                                file_suffix, base_dir) {
  fig_width  <- if (grepl("cohort_tracer", fig_suffix)) 20 else 16
  fig_height <- if (grepl("cohort_tracer", fig_suffix)) 10 else 5

  fig      <- (fig_left + fig_right) + plot_layout(widths = c(2, 1))
  out_stem <- file.path(base_dir,
    paste0("SILA_tdrs_rates_pointrange_studycomp_", fig_suffix, file_suffix))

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
#' y_kind:
#'   "rate"    — rate at fixed CL snaps. Columns become:
#'                 cl, rate_estimate, rate_lo95, rate_hi95
#'   "proppos" — proportion-positive at fixed CL snaps. Columns become:
#'                 cl, proppos_estimate, proppos_lo95, proppos_hi95
#'
#' Group columns (proc, cohort, tracer, group_label, ...) carried in
#' from extract_snaps are preserved at the start of the table, snap and
#' estimate columns at the end.
export_snap_csv <- function(snap_df, fig_suffix, file_suffix,
                             y_kind, base_dir) {
  if (is.null(snap_df) || nrow(snap_df) == 0) return(invisible(NULL))

  # Identify grouping columns (everything that isn't a snap/estimate column).
  snap_cols  <- c("snap", "point_est", "lo", "hi")
  group_cols <- setdiff(names(snap_df), snap_cols)

  out <- snap_df
  if (y_kind == "rate") {
    out <- out %>%
      rename(cl            = snap,
             rate_estimate = point_est,
             rate_lo95     = lo,
             rate_hi95     = hi) %>%
      select(all_of(group_cols), cl, rate_estimate, rate_lo95, rate_hi95) %>%
      arrange(across(all_of(c(group_cols, "cl"))))
  } else if (y_kind == "proppos") {
    out <- out %>%
      rename(cl               = snap,
             proppos_estimate = point_est,
             proppos_lo95     = lo,
             proppos_hi95     = hi) %>%
      select(all_of(group_cols), cl, proppos_estimate,
             proppos_lo95, proppos_hi95) %>%
      arrange(across(all_of(c(group_cols, "cl"))))
  } else {
    stop("y_kind must be 'rate' or 'proppos'")
  }

  out_path <- file.path(base_dir,
    paste0("SILA_tdrs_rates_pointrange_studycomp_",
           fig_suffix, file_suffix, ".csv"))
  write.csv(out, out_path, row.names = FALSE)
  message("  Saved: ", basename(out_path))
}

# =========================================================================
# 7.  SCHEME FIGURE BUILDER  (one figure per scheme x y-quantity)
# =========================================================================

build_scheme_figures <- function(sd, boot_tdrs, full_tdrs) {

  df <- sd$data_filter(boot_tdrs) %>%
    filter_min_tot() %>%
    add_proppos()
  if (nrow(df) == 0) {
    message("  No data for '", sd$fig_suffix, "' (after tot >= ", MIN_TOT,
            ") — skipping.")
    return(invisible(NULL))
  }

  full_df <- full_tdrs %>%
    filter(scheme == sd$fig_suffix) %>%
    filter_min_tot() %>%
    add_proppos()

  group_vars <- sd$group_vars
  facet_lyr  <- make_facet_layer(sd)
  reps_traj  <- df %>% filter(bootstrap != 0)

  for (yq_name in names(y_quantities)) {
    yq <- y_quantities[[yq_name]]
    message("  Scheme '", sd$fig_suffix, "' :: y = ", yq$y_col)

    ci <- build_all_ci_grids(df, "val", yq$y_col, group_vars)
    if (nrow(ci) == 0) {
      message("    CI grid empty — skipping ", yq$y_col, ".")
      next
    }

    # Use full-sample reference when present; else fall back to bootstrap median.
    use_full <- nrow(full_df) > 0
    if (use_full) {
      ci_full <- join_full_to_ci(ci, full_df, group_vars, "val", yq$y_col)
    } else {
      ci_full <- ci %>% mutate(fullsample = median)
    }

    plot_title_left  <- paste0(yq$title_frag, ": ", sd$title_extra)
    plot_title_right <- paste0("95% CI at CL Snap Points: ", sd$title_extra)

    fig_left <- build_traj_panel(
      reps_traj, ci_full,
      y_col       = yq$y_col,
      y_label     = yq$y_label,
      y_limits    = yq$y_limits,
      colour_var  = sd$colour_var,
      colour_pal  = sd$colour_pal,
      colour_name = sd$colour_name,
      facet_layer = facet_lyr,
      plot_title  = plot_title_left,
      group_vars  = group_vars,
      use_full_reference = use_full
    )

    snap_df <- extract_snaps(ci_full, group_vars, SNAP_VALS_TDRS)
    if (nrow(snap_df) == 0) {
      message("    No snap points fell inside CI coverage — skipping right panel.")
      next
    }

    fig_right <- build_right_panel(
      snap_df,
      y_label     = yq$y_label,
      y_limits    = yq$y_limits,
      colour_var  = sd$colour_var,
      colour_pal  = sd$colour_pal,
      colour_name = sd$colour_name,
      facet_layer = facet_lyr,
      plot_title  = plot_title_right,
      snap_points = SNAP_VALS_TDRS
    )

    combine_and_export(fig_left, fig_right,
                       sd$fig_suffix, paste0("_", yq$file_tag), base_dir)
    export_snap_csv(snap_df, sd$fig_suffix, paste0("_", yq$file_tag),
                    yq$file_tag, base_dir)
  }

  invisible(NULL)
}

# =========================================================================
# 8.  LOOP OVER ALL SCHEMES
# =========================================================================

for (scheme_name in names(scheme_defs)) {
  message("\n=== Scheme: ", scheme_name, " ===")
  build_scheme_figures(scheme_defs[[scheme_name]], boot_tdrs, full_tdrs)
}
message("\nAll scheme figures done.")

# =========================================================================
# 9.  POOLED TRAJECTORY FIGURES  (wcwm + wc on same panel)
# =========================================================================

build_pooled_figures <- function(pooled_boot, pooled_full,
                                 proc_cols, proc_labels,
                                 base_dir) {

  pooled_boot <- pooled_boot %>%
    filter_min_tot() %>%
    add_proppos()

  if (nrow(pooled_boot) == 0) {
    message("  Pooled data empty (after tot >= ", MIN_TOT, ") — skipping.")
    return(invisible(NULL))
  }

  pooled_full <- pooled_full %>%
    filter_min_tot() %>%
    add_proppos()
  has_full <- nrow(pooled_full) > 0
  if (!has_full)
    message("  No pooled full-sample data — using bootstrap median as point estimate.")

  reps_traj <- pooled_boot %>% filter(bootstrap != 0)

  for (yq_name in names(y_quantities)) {
    yq <- y_quantities[[yq_name]]
    message("  Pooled :: y = ", yq$y_col)

    ci <- build_all_ci_grids(pooled_boot, "val", yq$y_col, "proc")
    if (nrow(ci) == 0) {
      message("    Pooled CI grid empty — skipping ", yq$y_col, ".")
      next
    }

    if (has_full) {
      ci_full <- join_full_to_ci(ci, pooled_full, "proc", "val", yq$y_col)
    } else {
      ci_full <- ci %>% mutate(fullsample = median)
    }

    plot_title_left  <- paste0(yq$title_frag, ": All Data Pooled")
    plot_title_right <- paste0("95% CI at CL Snap Points: All Data Pooled")

    fig_left <- build_traj_panel(
      reps_traj, ci_full,
      y_col       = yq$y_col,
      y_label     = yq$y_label,
      y_limits    = yq$y_limits,
      colour_var  = "proc",
      colour_pal  = proc_cols,
      colour_name = "Processing",
      facet_layer = NULL,
      plot_title  = plot_title_left,
      group_vars  = "proc",
      use_full_reference = TRUE
    ) +
      scale_colour_manual(values = proc_cols, labels = proc_labels,
                          name = "Processing") +
      scale_fill_manual(  values = proc_cols, labels = proc_labels,
                          name = "Processing")

    snap_df <- extract_snaps(ci_full, "proc", SNAP_VALS_TDRS)
    if (nrow(snap_df) == 0) {
      message("    No snap points fell inside CI coverage — skipping right panel.")
      next
    }

    fig_right <- build_right_panel(
      snap_df,
      y_label     = yq$y_label,
      y_limits    = yq$y_limits,
      colour_var  = "proc",
      colour_pal  = proc_cols,
      colour_name = "Processing",
      facet_layer = NULL,
      plot_title  = plot_title_right,
      snap_points = SNAP_VALS_TDRS
    ) +
      scale_colour_manual(values = proc_cols, labels = proc_labels,
                          name = "Processing")

    combine_and_export(fig_left, fig_right,
                       "pooled", paste0("_", yq$file_tag), base_dir)
    export_snap_csv(snap_df, "pooled", paste0("_", yq$file_tag),
                    yq$file_tag, base_dir)
  }

  invisible(NULL)
}

message("\n=== Pooled ===")
build_pooled_figures(pooled_boot_tdrs, pooled_full_tdrs,
                     PROC_COLS, PROC_LABELS, base_dir)

# =========================================================================
# 10. CUSTOM COMPARISON FIGURES
#     Each spec is produced three times:
#       proc_filter = "wcwm"  -> suffix _wcwm
#       proc_filter = "wc"    -> suffix _wc
#       proc_filter = "study"    -> suffix _study
#       proc_filter = NULL    -> suffix _proc_comparison (faceted by proc)
# =========================================================================

build_comparison_figure <- function(cohort_subset,
                                    colour_pal, colour_labels,
                                    fig_name,
                                    title_frag_extra,
                                    proc_filter,
                                    boot_tdrs, full_tdrs,
                                    pooled_boot, pooled_full,
                                    base_dir) {

  # ---- Assemble combined data ------------------------------------------
  boot_cohort <- boot_tdrs %>%
    filter(scheme == "cohort",
           cohort %in% cohort_subset,
           if (!is.null(proc_filter)) proc == proc_filter else TRUE) %>%
    mutate(group_label = cohort)

  boot_pool <- pooled_boot %>%
    filter(if (!is.null(proc_filter)) proc == proc_filter else TRUE) %>%
    mutate(group_label = POOLED_LABEL,
           # cohort/tracer/scheme columns may be missing in pooled file
           cohort = NA_character_,
           tracer = NA_character_,
           scheme = NA_character_)

  boot_combined <- bind_rows(boot_cohort, boot_pool) %>%
    filter_min_tot() %>%
    add_proppos()

  if (nrow(boot_combined) == 0) {
    message("  No data for '", fig_name, "' — skipping."); return(invisible(NULL))
  }

  full_cohort <- full_tdrs %>%
    filter(scheme == "cohort",
           cohort %in% cohort_subset,
           if (!is.null(proc_filter)) proc == proc_filter else TRUE) %>%
    mutate(group_label = cohort)

  full_pool <- pooled_full %>%
    filter(if (!is.null(proc_filter)) proc == proc_filter else TRUE) %>%
    mutate(group_label = POOLED_LABEL,
           cohort = NA_character_,
           tracer = NA_character_,
           scheme = NA_character_)

  full_combined <- bind_rows(full_cohort, full_pool) %>%
    filter_min_tot() %>%
    add_proppos()

  # ---- Enforce group_label order: Pooled first, then other cohorts ------
  group_levels  <- names(colour_pal)
  boot_combined <- boot_combined %>%
    mutate(group_label = factor(group_label, levels = group_levels))
  if (nrow(full_combined) > 0)
    full_combined <- full_combined %>%
      mutate(group_label = factor(group_label, levels = group_levels))

  # For proc-comparison, group by both proc and group_label.
  group_vars <- if (is.null(proc_filter)) c("proc", "group_label") else "group_label"

  facet_lyr <- if (is.null(proc_filter))
    facet_wrap(~ proc, labeller = labeller(proc = PROC_LABELS))
  else
    NULL

  reps_traj <- boot_combined %>% filter(bootstrap != 0)

  for (yq_name in names(y_quantities)) {
    yq <- y_quantities[[yq_name]]
    message("    ", fig_name, " :: y = ", yq$y_col)

    ci <- build_all_ci_grids(boot_combined, "val", yq$y_col, group_vars)
    if (nrow(ci) == 0) {
      message("      CI grid empty — skipping ", yq$y_col, ".")
      next
    }

    # Full-sample reference exists for both pooled and cohort groups.
    has_full <- nrow(full_combined) > 0
    if (has_full) {
      ci_full <- join_full_to_ci(ci, full_combined, group_vars, "val", yq$y_col)
      # Defensive: if any group has no matching full row, fall back to median.
      ci_full <- ci_full %>%
        mutate(fullsample = ifelse(is.na(fullsample), median, fullsample))
    } else {
      ci_full <- ci %>% mutate(fullsample = median)
    }

    plot_title_left  <- paste0(yq$title_frag, ": ", title_frag_extra)
    plot_title_right <- paste0("95% CI at CL Snap Points: ", title_frag_extra)

    fig_left <- build_traj_panel(
      reps_traj, ci_full,
      y_col       = yq$y_col,
      y_label     = yq$y_label,
      y_limits    = yq$y_limits,
      colour_var  = "group_label",
      colour_pal  = colour_pal,
      colour_name = "Cohort",
      facet_layer = facet_lyr,
      plot_title  = plot_title_left,
      group_vars  = group_vars,
      use_full_reference = TRUE
    ) +
      scale_colour_manual(values = colour_pal, labels = colour_labels,
                          name = "Cohort") +
      scale_fill_manual(  values = colour_pal, labels = colour_labels,
                          name = "Cohort")

    snap_df <- extract_snaps(ci_full, group_vars, SNAP_VALS_TDRS)
    if (nrow(snap_df) == 0) {
      message("      No snap points fell inside CI coverage — skipping right panel.")
      next
    }

    fig_right <- build_right_panel(
      snap_df,
      y_label     = yq$y_label,
      y_limits    = yq$y_limits,
      colour_var  = "group_label",
      colour_pal  = colour_pal,
      colour_name = "Cohort",
      facet_layer = facet_lyr,
      plot_title  = plot_title_right,
      snap_points = SNAP_VALS_TDRS
    ) +
      scale_colour_manual(values = colour_pal, labels = colour_labels,
                          name = "Cohort")

    combine_and_export(fig_left, fig_right,
                       fig_name, paste0("_", yq$file_tag), base_dir)
    export_snap_csv(snap_df, fig_name, paste0("_", yq$file_tag),
                    yq$file_tag, base_dir)
  }

  invisible(NULL)
}

# ---- Helper: run one comparison spec for all three proc variants --------
run_comparison <- function(cohort_subset, colour_pal, colour_labels,
                           fig_base, title_frag_extra) {
  for (pf in list("wcwm", "wc", "study", NULL)) {
    suffix <- if (is.null(pf)) "proc_comparison" else pf
    message("\n  --- ", fig_base, " [", suffix, "] ---")
    build_comparison_figure(
      cohort_subset    = cohort_subset,
      colour_pal       = colour_pal,
      colour_labels    = colour_labels,
      fig_name         = paste0(fig_base, "_", suffix),
      title_frag_extra = title_frag_extra,
      proc_filter      = pf,
      boot_tdrs        = boot_tdrs,
      full_tdrs        = full_tdrs,
      pooled_boot      = pooled_boot_tdrs,
      pooled_full      = pooled_full_tdrs,
      base_dir         = base_dir
    )
  }
}

# =========================================================================
# 10a. noadni comparison
# =========================================================================

NOADNI_COLS <- c(
  pooled = POOLED_COL,
  NOADNI = "#0072B2"   # OI blue (was #2166AC)
)
NOADNI_LABELS <- c(
  pooled = "Pooled",
  NOADNI = "WISC/OASIS"
)

message("\n=== Figure 10a: noadni comparison ===")
run_comparison(
  cohort_subset    = c("NOADNI"),
  colour_pal       = NOADNI_COLS,
  colour_labels    = NOADNI_LABELS,
  fig_base         = "noadni_comparison",
  title_frag_extra = "Pooled vs. Cohort Combinations"
)

# =========================================================================
# 10b. Individual cohort comparison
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

message("\n=== Figure 10b: individual cohort comparison ===")
run_comparison(
  cohort_subset    = c("WISC", "ADNI", "OASIS"),
  colour_pal       = COHORT_COMP_COLS,
  colour_labels    = COHORT_COMP_LABELS,
  fig_base         = "cohort_comparison",
  title_frag_extra = "Pooled vs. Individual Cohorts"
)

message("\nAll done. Output written to: ", base_dir)
