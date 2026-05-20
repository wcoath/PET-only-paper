###########################################################
# SILA Bootstrap — TDRS Rates + Proportion Positive : Sex & APOE e4
#                   (combined figure: rows = scheme, cols = proc)
#
# Companion to
#   SILA_tdrs_rates_pointrange_all_PETonly_studycomp_cb_bands_tbl.R
# but driven by the APOE/sex-stratified combined files produced by
#   load_bootstrap_datasets_manuscript_studycomp_apoe_sex.R
#
# A SINGLE combined figure is produced per y-quantity:
#   facet_grid(scheme ~ proc)
#     rows    = stratification scheme  (Sex / APOE e4 status)
#     columns = processing method      (TEMPOS-WC / TEMPOS-COMP /
#                                        Study-specific)
#   colour  = group  (Female, Male, Carrier, Non-carrier) — one
#             combined 4-level palette so the single legend reads
#             cleanly with both schemes present. Within any given row
#             only that scheme's two groups appear.
#
# Each figure is two-panel:
#   LEFT  — full-sample reference line + 95% CI ribbon, y vs val (CL).
#   RIGHT — pointrange of full-sample estimate + 95% bootstrap CI,
#           snapped to fixed Centiloid values (SNAP_VALS_TDRS).
#
# Two y-quantities are produced:
#   RATE    — y = rate           (Centiloid/yr or equivalent)
#   PROPPOS — y = npos / tot     (proportion positive)
#
# Rows with tot < MIN_TOT are filtered out so curves are based on
# enough datapoints. Okabe-Ito colourblind-friendly palette; the
# bootstrap replicate trajectories are NOT drawn (CI band only).
#
# CSV companion tables (one per right-panel figure):
#   *_rate.csv     <group cols>, cl, rate_estimate, rate_lo95, rate_hi95
#   *_proppos.csv  <group cols>, cl, proppos_estimate,
#                  proppos_lo95, proppos_hi95
#
# Inputs:
#   studycomp_apoe_sex_combined_boot_tdrs.csv
#   studycomp_apoe_sex_combined_full_tdrs.csv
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

base_dir  <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output"
boot_tdrs <- read.csv(paste0(base_dir, "/studycomp_apoe_sex_combined_boot_tdrs.csv"))
full_tdrs <- read.csv(paste0(base_dir, "/studycomp_apoe_sex_combined_full_tdrs.csv"))

# ---- Constants ----------------------------------------------------------
MIN_COVERAGE <- 0.1
N_GRID       <- 500
ALPHA_REP    <- 0.15
MIN_TOT      <- 10   # filter rows where tot < MIN_TOT
SNAP_LO <- 0
SNAP_HI <- 35
SNAP_BY <- 5
SNAP_VALS_TDRS <- seq(SNAP_LO, SNAP_HI, by = SNAP_BY)

# ---- Combined colour palette (Okabe-Ito colourblind-friendly) -----------
GROUP_COLS <- c("Female"      = "#CC79A7",  # reddish-purple
                "Male"        = "#0072B2",  # blue
                "Carrier"     = "#D55E00",  # vermillion
                "Non-carrier" = "#009E73")  # green

GROUP_LEVELS <- c("Female", "Male", "Carrier", "Non-carrier")

SCHEME_LEVELS <- c("sex", "apoe")
SCHEME_LABELS <- c(sex  = "Sex",
                   apoe = "APOE \u03b54 status")

PROC_LABELS <- c(wc    = "TEMPOS-WC",
                 wcwm  = "TEMPOS-COMP",
                 study = "Study-specific")

PROC_LEVELS <- c("wc", "wcwm", "study")

# =========================================================================
# 1.  HELPERS
# =========================================================================

add_proppos <- function(df) {
  df %>% mutate(proppos = ifelse(tot > 0, npos / tot, NA_real_))
}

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
# 4.  COMBINED FACET LAYER  (rows = scheme, cols = proc)
# =========================================================================

combined_facet_layer <- function() {
  facet_grid(scheme ~ proc,
             labeller = labeller(scheme = SCHEME_LABELS,
                                 proc   = PROC_LABELS))
}

# =========================================================================
# 5.  GENERIC TRAJECTORY PANEL BUILDER  (CI band + point-estimate line)
# =========================================================================

build_traj_panel <- function(ci_full,
                             y_col, y_label, y_limits,
                             facet_layer,
                             use_full_reference = TRUE) {

  ci_full <- ci_full %>%
    mutate(point_est = if (use_full_reference && "fullsample" %in% names(.))
             fullsample else median)

  p <- ggplot() +
    annotate("rect", xmin = SNAP_LO, xmax = SNAP_HI,
             ymin = -Inf, ymax = Inf, alpha = 0.1) +
    geom_ribbon(
      data    = ci_full %>% filter(!is.na(lo), !is.na(hi)),
      mapping = aes(x = x, ymin = lo, ymax = hi,
                    fill = group, group = group),
      alpha = 0.25, colour = NA
    ) +
    geom_line(
      data    = ci_full %>% filter(!is.na(point_est)),
      mapping = aes(x = x, y = point_est, group = group),
      colour = "white", linewidth = 1.25, lineend = "round"
    ) +
    geom_vline(xintercept = 20, linetype = "dashed", col = "grey") +
    geom_line(
      data    = ci_full %>% filter(!is.na(point_est)),
      mapping = aes(x = x, y = point_est, colour = group, group = group),
      linewidth = 1, lineend = "round"
    ) +
    facet_layer +
    scale_colour_manual(values = GROUP_COLS, name = "Group") +
    scale_fill_manual(  values = GROUP_COLS, name = "Group") +
    labs(x = "Centiloid",
         y = y_label) +
    theme_sila("bottom")

  if (!is.null(y_limits))
    p <- p + coord_cartesian(ylim = y_limits)

  p
}

# =========================================================================
# 5b. RIGHT-PANEL BUILDER  (pointrange at snap vals)
# =========================================================================

build_right_panel <- function(snap_df,
                              y_label, y_limits,
                              facet_layer,
                              snap_points) {
  p <- ggplot(snap_df,
              aes(x = snap, y = point_est, ymin = lo, ymax = hi,
                  colour = group, group = group)) +
    geom_vline(xintercept = 20, linetype = "dashed", col = "grey") +
    geom_pointrange(position  = position_dodge(width = 3),
                    linewidth = 0.7, size = 0.55, fatten = 3) +
    facet_layer +
    scale_colour_manual(values = GROUP_COLS, name = "Group") +
    scale_x_continuous(breaks = snap_points, labels = snap_points) +
    labs(x = "Centiloid",
         y = paste0(y_label, " (estimate + 95% CI)")) +
    theme_sila("bottom")

  if (!is.null(y_limits))
    p <- p + coord_cartesian(ylim = y_limits)

  p
}

# ---- Combine and export -------------------------------------------------
combine_and_export <- function(fig_left, fig_right, file_suffix, base_dir) {
  # Taller figure: 2 scheme rows x 3 proc cols.
  fig_width  <- 18
  fig_height <- 9

  fig      <- (fig_left + fig_right) + plot_layout(widths = c(2, 1))
  out_stem <- file.path(base_dir,
    paste0("SILA_tdrs_rates_pointrange_studycomp_apoe_sex_combined",
           file_suffix))

  print(fig)
  pdf(paste0(out_stem, ".pdf"), width = fig_width, height = fig_height)
  print(fig); dev.off()
  ggsave(paste0(out_stem, ".png"), fig,
         width = fig_width, height = fig_height, dpi = 300)
  message("  Saved: ", basename(out_stem), ".pdf/.png")
}

# ---- Export snap-point table to CSV --------------------------------------
export_snap_csv <- function(snap_df, file_suffix, y_kind, base_dir) {
  if (is.null(snap_df) || nrow(snap_df) == 0) return(invisible(NULL))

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
    paste0("SILA_tdrs_rates_pointrange_studycomp_apoe_sex_combined",
           file_suffix, ".csv"))
  write.csv(out, out_path, row.names = FALSE)
  message("  Saved: ", basename(out_path))
}

# =========================================================================
# 6.  COMBINED FIGURE BUILDER  (one figure per y-quantity)
#     group_vars = c("scheme", "proc", "group").
# =========================================================================

build_combined_figure <- function(boot_tdrs, full_tdrs) {

  df <- boot_tdrs %>%
    filter_min_tot() %>%
    add_proppos()
  if (nrow(df) == 0) {
    message("  No bootstrap data (after tot >= ", MIN_TOT,
            ") — skipping.")
    return(invisible(NULL))
  }

  full_df <- full_tdrs %>%
    filter_min_tot() %>%
    add_proppos()

  # Stable factor ordering for facets + colour legend.
  df <- df %>%
    mutate(scheme = factor(scheme, levels = SCHEME_LEVELS),
           proc   = factor(proc,   levels = PROC_LEVELS),
           group  = factor(group,  levels = GROUP_LEVELS))
  if (nrow(full_df) > 0)
    full_df <- full_df %>%
      mutate(scheme = factor(scheme, levels = SCHEME_LEVELS),
             proc   = factor(proc,   levels = PROC_LEVELS),
             group  = factor(group,  levels = GROUP_LEVELS))

  group_vars <- c("scheme", "proc", "group")
  facet_lyr  <- combined_facet_layer()

  for (yq_name in names(y_quantities)) {
    yq <- y_quantities[[yq_name]]
    message("  Combined :: y = ", yq$y_col)

    ci <- build_all_ci_grids(df, "val", yq$y_col, group_vars)
    if (nrow(ci) == 0) {
      message("    CI grid empty — skipping ", yq$y_col, ".")
      next
    }

    use_full <- nrow(full_df) > 0
    if (use_full) {
      ci_full <- join_full_to_ci(ci, full_df, group_vars, "val", yq$y_col)
      ci_full <- ci_full %>%
        mutate(fullsample = ifelse(is.na(fullsample), median, fullsample))
    } else {
      ci_full <- ci %>% mutate(fullsample = median)
    }

    fig_left <- build_traj_panel(
      ci_full,
      y_col       = yq$y_col,
      y_label     = yq$y_label,
      y_limits    = yq$y_limits,
      facet_layer = facet_lyr,
      use_full_reference = use_full
    )

    snap_df <- extract_snaps(ci_full, group_vars, SNAP_VALS_TDRS)
    if (nrow(snap_df) == 0) {
      message("    No snap points fell inside CI coverage — skipping.")
      next
    }

    fig_right <- build_right_panel(
      snap_df,
      y_label     = yq$y_label,
      y_limits    = yq$y_limits,
      facet_layer = facet_lyr,
      snap_points = SNAP_VALS_TDRS
    )

    combine_and_export(fig_left, fig_right,
                       paste0("_", yq$file_tag), base_dir)
    export_snap_csv(snap_df, paste0("_", yq$file_tag),
                    yq$file_tag, base_dir)
  }

  invisible(NULL)
}

# =========================================================================
# 7.  RUN
# =========================================================================

message("\n=== Combined sex + APOE figure (scheme x proc) ===")
build_combined_figure(boot_tdrs, full_tdrs)

message("\nAll done. Output written to: ", base_dir)
