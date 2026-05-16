###########################################################
# SILA Bootstrap — Original-data baseline distribution
#                  with GMM threshold + bootstrap 95% CI band
#
# For each stratum, plot:
#   1. Density of the original-data per-subject "baseline" value
#      (lowest-age visit per subject by default — controlled by GMM_INPUT).
#   2. Vertical dashed line = full-sample GMM threshold.
#   3. Shaded vertical band = 95% bootstrap CI of the threshold,
#      taken from quantiles of boot_gmm$threshold across replicates.
#   4. Light tick marks for the GMM component means (mu_low, mu_high)
#      from the full-sample fit, as a quick diagnostic.
#
# Scheme structure mirrors the trajectory / tdrs scripts:
#   - "cohort"        — facet by proc, colour by cohort
#   - "tracer"        — facet by proc, colour by tracer
#   - "cohort_tracer" — facet by proc x cohort, colour by tracer
# Plus a pooled figure (one density per proc, all subjects).
#
# Inputs:
#   boot_gmm    — combined_boot_gmm.csv  (per-replicate GMM params)
#   full_gmm    — combined_full_gmm.csv  (full-sample GMM params)
#   {INPUT_CSV} — original (non-bootstrap) input data fed to MATLAB
#                 with columns subid, age (or pet_age), val (or cl),
#                 tracer, cohort, proc.
#   {proc}_fulldata_pooled_boot_gmm.csv  (one per proc) — pooled bootstrap GMM
#   {proc}_fulldata_pooled_full_gmm.csv  (one per proc) — pooled full GMM
#
# Author: Will Coath
# Date:   2026-04-30
###########################################################

library(dplyr)
library(purrr)
library(tidyr)
library(ggplot2)
library(patchwork)

# =========================================================================
# 0.  USER SETTINGS
# =========================================================================

base_dir   <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output"

# ---- Original input data fed to the MATLAB pipeline ---------------------
# Adjust this path to wherever the source CSV lives. Expected columns
# (case-insensitive): subid, age (or pet_age), val (or cl), tracer, cohort, proc.
INPUT_CSV  <- file.path(
  "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper",
  "input/processing_comparison_studycomp.csv"
)

# ---- Combined bootstrap and full-sample GMM tables ----------------------
boot_gmm <- read.csv(file.path(base_dir, "studycomp_combined_boot_gmm.csv"))
full_gmm <- read.csv(file.path(base_dir, "studycomp_combined_full_gmm.csv"))

# ---- Pooled per-proc GMM files ------------------------------------------
procs_pooled <- c("wcwm", "wc", "study")

read_pooled_file <- function(proc, file_type, base_dir) {
  fname <- paste0("studycomp_", proc, "_fulldata_pooled_", file_type, ".csv")
  fpath <- file.path(base_dir, fname)
  if (!file.exists(fpath)) {
    warning(sprintf("Pooled file not found, skipping: %s", fname))
    return(NULL)
  }
  read.csv(fpath) %>% mutate(proc = proc)
}

pooled_boot_gmm <- map_dfr(procs_pooled, read_pooled_file,
                           file_type = "boot_gmm", base_dir = base_dir)
pooled_full_gmm <- map_dfr(procs_pooled, read_pooled_file,
                           file_type = "full_gmm", base_dir = base_dir)

if (nrow(pooled_boot_gmm) == 0)
  warning("No pooled bootstrap GMM files loaded — pooled CI bands will be skipped.")
if (nrow(pooled_full_gmm) == 0)
  message("No pooled full-sample GMM files — pooled threshold lines will be skipped.")

# ---- Constants ----------------------------------------------------------
# Which observation per subject feeds the GMM. MUST match the MATLAB run's
# 'gmm_input' parameter so the density visualised matches the threshold.
# Options: "baseline", "last", "average", "all".
GMM_INPUT     <- "baseline"

X_LIM         <- c(-30, 100)   # Centiloid plotting range; adjust as needed
DENSITY_BW    <- "nrd0"        # bandwidth selector for stat_density
RIBBON_ALPHA  <- 0.18
THRESH_LTY    <- "dashed"
COMP_TICK_LTY <- "dotted"

# ---- Colour palettes ----------------------------------------------------
COHORT_COLS <- c(ADNI       = "#2166AC",
                 OASIS      = "#D6604D",
                 WISC       = "#1A9850",
                 NOADNI     = "#E6A817")

TRACER_COLS <- c(FBP = "#7B3F9E",
                 PIB = "#E6A817",
                 FBB = "#2CA02C")

PROC_LABELS <- c(wcwm = "tWCWM",
                 wc   = "tWC",
                 study = "Study.spec")

PROC_COLS <- c(wcwm = "#762A83",
               wc   = "#1B7837",
               study = "#E6A817")

POOLED_LABEL <- "pooled"
POOLED_COL   <- "#4D4D4D"

# =========================================================================
# 1.  LOAD AND NORMALISE THE ORIGINAL INPUT DATA
# =========================================================================

if (!file.exists(INPUT_CSV)) {
  stop("Input CSV not found: ", INPUT_CSV,
       "\nUpdate INPUT_CSV at the top of this script.")
}

input_raw <- read.csv(INPUT_CSV)

# Tolerate alternative column naming in the source file.
if (!"age" %in% names(input_raw) && "pet_age" %in% names(input_raw))
  input_raw <- input_raw %>% rename(age = pet_age)
if (!"val" %in% names(input_raw) && "cl"      %in% names(input_raw))
  input_raw <- input_raw %>% rename(val = cl)

req_cols <- c("subid", "age", "val", "proc")
missing  <- setdiff(req_cols, names(input_raw))
if (length(missing) > 0)
  stop("Input CSV missing required columns: ",
       paste(missing, collapse = ", "))

# Cohort and tracer may be uppercase or lowercase in source file — match
# downstream convention (uppercase as used by load_bootstrap_datasets).
if ("cohort" %in% names(input_raw))
  input_raw <- input_raw %>% mutate(cohort = toupper(cohort))
if ("tracer" %in% names(input_raw))
  input_raw <- input_raw %>% mutate(tracer = toupper(tracer))

# =========================================================================
# 2.  REDUCE INPUT DATA TO ONE-VALUE-PER-SUBJECT PER GMM_INPUT
# =========================================================================

#' Reduce a per-observation data frame to one-value-per-subject, matching
#' the MATLAB SILA_hybrid_bootstrap gmm_input options exactly.
reduce_to_gmm_input <- function(df, mode = "baseline") {
  switch(mode,
    "baseline" = df %>%
      filter(!is.na(val)) %>%
      group_by(subid) %>%
      slice_min(order_by = age, n = 1, with_ties = FALSE) %>%
      ungroup(),
    "last" = df %>%
      filter(!is.na(val)) %>%
      group_by(subid) %>%
      slice_max(order_by = age, n = 1, with_ties = FALSE) %>%
      ungroup(),
    "average" = df %>%
      group_by(subid) %>%
      summarise(val = mean(val, na.rm = TRUE),
                # keep one row of stratifying vars per subject
                across(any_of(c("proc", "cohort", "tracer")), dplyr::first),
                .groups = "drop"),
    "all" = df %>% filter(!is.na(val)),
    stop("Unknown GMM_INPUT mode: ", mode)
  )
}

input_reduced <- reduce_to_gmm_input(input_raw, GMM_INPUT)

cat(sprintf("Input rows: %d  ->  reduced (mode '%s'): %d\n",
            nrow(input_raw), GMM_INPUT, nrow(input_reduced)))

# Sanity check: the gmm_input column in boot_gmm/full_gmm should agree.
if ("gmm_input" %in% names(boot_gmm) && nrow(boot_gmm) > 0) {
  used_modes <- unique(boot_gmm$gmm_input)
  if (!all(used_modes == GMM_INPUT))
    warning("boot_gmm$gmm_input contains modes other than '", GMM_INPUT, "': ",
            paste(used_modes, collapse = ", "),
            ". The density may not match the threshold input.")
}

# =========================================================================
# 3.  HELPERS
# =========================================================================

#' Compute a per-stratum summary of the bootstrap threshold distribution
#' (median + 2.5/97.5 percentiles).
summarise_thresholds <- function(boot_df, group_vars) {
  if (nrow(boot_df) == 0) return(dplyr::tibble())
  boot_df %>%
    group_by(across(all_of(group_vars))) %>%
    summarise(
      thresh_median = median(threshold,   na.rm = TRUE),
      thresh_lo     = quantile(threshold, 0.025, na.rm = TRUE),
      thresh_hi     = quantile(threshold, 0.975, na.rm = TRUE),
      n_replicates  = sum(!is.na(threshold)),
      .groups       = "drop"
    )
}

#' Pull full-sample GMM rows for a given stratum keyset.
extract_full_gmm <- function(full_df, group_vars) {
  if (nrow(full_df) == 0) return(dplyr::tibble())
  full_df %>%
    select(all_of(c(group_vars, "threshold")),
           any_of(c("mu_low", "mu_high", "sigma_low", "sigma_high",
                    "weight_low", "weight_high"))) %>%
    distinct()
}

#' Shared theme.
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

#' Build one density panel.
#' input_df    : reduced (one-row-per-subject) input data, already filtered
#'               to the rows that should appear on the plot (e.g. one cohort).
#' thresh_df   : per-stratum threshold summary (lo/median/hi).
#' full_df     : per-stratum full-sample GMM params (one row per stratum).
#' colour_var  : stratifying variable for density colour (e.g. "cohort")
#' facet_layer : optional ggplot facet layer
build_density_panel <- function(input_df, thresh_df, full_df,
                                colour_var, colour_pal, colour_name,
                                facet_layer, plot_title, x_lim,
                                ribbon_alpha = RIBBON_ALPHA) {

  has_colour <- !is.null(colour_var) && colour_var %in% names(input_df)

  p <- ggplot()

  # ---- Bootstrap 95% CI band on the threshold -------------------------
  if (nrow(thresh_df) > 0) {
    if (has_colour) {
      p <- p + geom_rect(
        data    = thresh_df,
        mapping = aes(xmin = thresh_lo, xmax = thresh_hi,
                      ymin = -Inf,      ymax = Inf,
                      fill = .data[[colour_var]]),
        alpha = ribbon_alpha, colour = NA, inherit.aes = FALSE
      )
    } else {
      p <- p + geom_rect(
        data    = thresh_df,
        mapping = aes(xmin = thresh_lo, xmax = thresh_hi,
                      ymin = -Inf,      ymax = Inf),
        fill = "grey60", alpha = ribbon_alpha,
        colour = NA, inherit.aes = FALSE
      )
    }
  }

  # ---- Density of the per-subject input ------------------------------
  if (has_colour) {
    p <- p + geom_density(
      data    = input_df,
      mapping = aes(x = val, colour = .data[[colour_var]],
                    fill = .data[[colour_var]]),
      bw = DENSITY_BW, alpha = 0.0, linewidth = 0.8
    )
  } else {
    p <- p + geom_density(
      data    = input_df,
      mapping = aes(x = val),
      bw = DENSITY_BW, alpha = 0.0, linewidth = 0.8,
      colour = "black"
    )
  }

  # ---- Full-sample threshold (vertical line) -------------------------
  if (nrow(full_df) > 0) {
    if (has_colour) {
      p <- p + geom_vline(
        data    = full_df,
        mapping = aes(xintercept = threshold,
                      colour     = .data[[colour_var]]),
        linetype = THRESH_LTY, linewidth = 0.8, inherit.aes = FALSE
      )
    } else {
      p <- p + geom_vline(
        data    = full_df,
        mapping = aes(xintercept = threshold),
        colour = "black", linetype = THRESH_LTY,
        linewidth = 0.8, inherit.aes = FALSE
      )
    }
  }

  # ---- Component means as small ticks at top of plot -----------------
  if (nrow(full_df) > 0 &&
      all(c("mu_low", "mu_high") %in% names(full_df))) {
    comp_long <- full_df %>%
      tidyr::pivot_longer(cols = c(mu_low, mu_high),
                          names_to  = "component",
                          values_to = "mu_val")
    if (has_colour) {
      p <- p + geom_vline(
        data    = comp_long,
        mapping = aes(xintercept = mu_val,
                      colour     = .data[[colour_var]]),
        linetype = COMP_TICK_LTY, linewidth = 0.4, alpha = 0.7,
        inherit.aes = FALSE
      )
    } else {
      p <- p + geom_vline(
        data    = comp_long,
        mapping = aes(xintercept = mu_val),
        colour = "grey30", linetype = COMP_TICK_LTY,
        linewidth = 0.4, alpha = 0.7, inherit.aes = FALSE
      )
    }
  }

  if (has_colour) {
    p <- p +
      scale_colour_manual(values = colour_pal, name = colour_name) +
      scale_fill_manual(  values = colour_pal, name = colour_name)
  }

  p +
    coord_cartesian(xlim = x_lim) +
    { if (!is.null(facet_layer)) facet_layer } +
    labs(x        = "Centiloid (per-subject input value)",
         y        = "Density",
         title    = plot_title,
         subtitle = sprintf(
           "Density: %s value per subject | dashed = GMM threshold | shaded = 95%% bootstrap CI",
           GMM_INPUT)) +
    theme_sila("bottom")
}

# ---- Combine and export -------------------------------------------------
export_fig <- function(fig, fig_suffix, base_dir,
                       fig_width = 14, fig_height = 7) {
  out_stem <- file.path(base_dir,
    paste0("SILA_threshold_density_studycomp_", fig_suffix))
  print(fig)
  pdf(paste0(out_stem, ".pdf"), width = fig_width, height = fig_height)
  print(fig); dev.off()
  ggsave(paste0(out_stem, ".png"), fig,
         width = fig_width, height = fig_height, dpi = 300)
  message("  Saved: ", basename(out_stem), ".pdf/.png")
}

# =========================================================================
# 4.  SCHEME DEFINITIONS  (mirror the trajectory/tdrs scripts)
# =========================================================================

scheme_defs <- list(

  cohort = list(
    boot_filter = function(df) df %>% filter(scheme == "cohort"),
    full_filter = function(df) df %>% filter(scheme == "cohort"),
    group_vars  = c("proc", "cohort"),
    colour_var  = "cohort",
    colour_pal  = COHORT_COLS,
    colour_name = "Cohort",
    facet_layer = function() facet_wrap(~ proc,
                                        labeller = labeller(proc = PROC_LABELS)),
    fig_suffix  = "cohort",
    title       = "Baseline density and GMM threshold: by Cohort"
  ),

  tracer = list(
    boot_filter = function(df) df %>% filter(scheme == "tracer"),
    full_filter = function(df) df %>% filter(scheme == "tracer"),
    group_vars  = c("proc", "tracer"),
    colour_var  = "tracer",
    colour_pal  = TRACER_COLS,
    colour_name = "Tracer",
    facet_layer = function() facet_wrap(~ proc,
                                        labeller = labeller(proc = PROC_LABELS)),
    fig_suffix  = "tracer",
    title       = "Baseline density and GMM threshold: by Tracer"
  ),

  cohort_tracer = list(
    boot_filter = function(df) df %>% filter(scheme == "cohort_tracer"),
    full_filter = function(df) df %>% filter(scheme == "cohort_tracer"),
    group_vars  = c("proc", "cohort", "tracer"),
    colour_var  = "tracer",
    colour_pal  = TRACER_COLS,
    colour_name = "Tracer",
    facet_layer = function() facet_grid(proc ~ cohort,
                                        labeller = labeller(proc = PROC_LABELS,
                                                            cohort = label_value)),
    fig_suffix  = "cohort_tracer",
    title       = "Baseline density and GMM threshold: by Cohort \u00d7 Tracer"
  )
)

# =========================================================================
# 5.  PER-SCHEME FIGURE BUILDER
# =========================================================================

build_scheme_figure <- function(sd, boot_gmm, full_gmm, input_reduced) {

  boot_df <- sd$boot_filter(boot_gmm)
  full_df <- sd$full_filter(full_gmm)

  if (nrow(boot_df) == 0 && nrow(full_df) == 0) {
    message("  No GMM data for '", sd$fig_suffix, "' — skipping.")
    return(invisible(NULL))
  }

  # Stratum keys present in the GMM tables
  strata_keys <- bind_rows(
    boot_df %>% select(any_of(sd$group_vars)),
    full_df %>% select(any_of(sd$group_vars))
  ) %>% distinct()

  if (nrow(strata_keys) == 0) {
    message("  No strata for '", sd$fig_suffix, "' — skipping.")
    return(invisible(NULL))
  }

  # Filter input_reduced to those strata. The input file has proc/cohort/tracer
  # columns; we semi-join to keep only the ones with GMM output.
  input_strata <- input_reduced %>%
    dplyr::semi_join(strata_keys, by = intersect(sd$group_vars,
                                                 names(input_reduced)))

  if (nrow(input_strata) == 0) {
    message("  Input data has no rows matching '", sd$fig_suffix,
            "' strata — skipping.")
    return(invisible(NULL))
  }

  thresh_df <- summarise_thresholds(boot_df, sd$group_vars)
  full_summ <- extract_full_gmm(full_df,    sd$group_vars)

  fig <- build_density_panel(
    input_df    = input_strata,
    thresh_df   = thresh_df,
    full_df     = full_summ,
    colour_var  = sd$colour_var,
    colour_pal  = sd$colour_pal,
    colour_name = sd$colour_name,
    facet_layer = sd$facet_layer(),
    plot_title  = sd$title,
    x_lim       = X_LIM
  )

  # Make cohort_tracer figures wider/taller to accommodate the grid.
  if (sd$fig_suffix == "cohort_tracer") {
    export_fig(fig, sd$fig_suffix, base_dir,
               fig_width = 18, fig_height = 10)
  } else {
    export_fig(fig, sd$fig_suffix, base_dir)
  }

  invisible(NULL)
}

# =========================================================================
# 6.  LOOP OVER SCHEMES
# =========================================================================

for (scheme_name in names(scheme_defs)) {
  message("\n=== Scheme: ", scheme_name, " ===")
  build_scheme_figure(scheme_defs[[scheme_name]],
                      boot_gmm, full_gmm, input_reduced)
}

# =========================================================================
# 7.  POOLED FIGURE  (one density per proc, all subjects)
# =========================================================================

build_pooled_figure <- function(pooled_boot, pooled_full, input_reduced,
                                proc_cols, proc_labels, base_dir) {

  if (nrow(pooled_boot) == 0 && nrow(pooled_full) == 0) {
    message("  Pooled GMM data empty — skipping.")
    return(invisible(NULL))
  }

  group_vars <- "proc"
  thresh_df  <- summarise_thresholds(pooled_boot, group_vars)
  full_summ  <- extract_full_gmm(pooled_full,    group_vars)

  # Pooled input = all subjects regardless of cohort/tracer, restricted to
  # procs present in the pooled GMM tables.
  procs_present <- unique(c(thresh_df$proc, full_summ$proc))
  input_pooled  <- input_reduced %>% filter(proc %in% procs_present)

  if (nrow(input_pooled) == 0) {
    message("  Pooled: input has no rows for procs ",
            paste(procs_present, collapse = ", "), " — skipping.")
    return(invisible(NULL))
  }

  fig <- build_density_panel(
    input_df    = input_pooled,
    thresh_df   = thresh_df,
    full_df     = full_summ,
    colour_var  = "proc",
    colour_pal  = proc_cols,
    colour_name = "Processing",
    facet_layer = NULL,
    plot_title  = "Baseline density and GMM threshold: All Data Pooled",
    x_lim       = X_LIM
  ) +
    scale_colour_manual(values = proc_cols, labels = proc_labels,
                        name = "Processing") +
    scale_fill_manual(  values = proc_cols, labels = proc_labels,
                        name = "Processing")

  export_fig(fig, "pooled", base_dir)
  invisible(NULL)
}

message("\n=== Pooled ===")
build_pooled_figure(pooled_boot_gmm, pooled_full_gmm, input_reduced,
                    PROC_COLS, PROC_LABELS, base_dir)

message("\nAll done. Output written to: ", base_dir)
