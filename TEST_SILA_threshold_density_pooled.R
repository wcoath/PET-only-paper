###########################################################
# TEST version — pooled-only threshold density plot
#
# Quick-look script before running the full
# scheme/cohort/tracer combinations. Reads only the pooled
# per-proc GMM outputs from boot_gmm_run1/ and plots the
# original-data baseline density alongside the full-sample
# GMM threshold and the bootstrap 95% CI of the threshold.
#
# Procs: wc, wcwm only.
#
# Inputs (in {base_dir}/boot_gmm_run1/):
#   boot_studycomp_{proc}_fulldata_pooled_boot_gmm.csv
#   full_studycomp_{proc}_fulldata_pooled_full_gmm.csv
#
# Plus the original PET CSV used by the MATLAB pipeline
# (path set by INPUT_CSV).
#
# Author: Will Coath
# Date:   2026-04-30
###########################################################

library(dplyr)
library(purrr)
library(tidyr)
library(ggplot2)

# =========================================================================
# 0.  USER SETTINGS
# =========================================================================

base_dir   <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output"
run_dir    <- file.path(base_dir, "boot_gmm_run1")

# Original input CSV (same as MATLAB pipeline expects)
INPUT_CSV  <- file.path(
  "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper",
  "data/MR-free_suvr_cl_combined_full_adjustment_studycomparison.csv"
)

procs_pooled <- c("wc", "wcwm","study")

# GMM input mode used in the MATLAB run (must match)
GMM_INPUT     <- "baseline"

# Plot constants
X_PAD         <- 5         # Centiloid padding either side of the data/CI range
DENSITY_BW    <- "nrd0"
RIBBON_ALPHA  <- 0.35      # darker shaded threshold band (was 0.18)
THRESH_LTY    <- "dashed"
COMP_TICK_LTY <- "dotted"

PROC_LABELS <- c(wcwm = "tWCWM",
                 wc   = "tWC",
                 study = "study-specific")

PROC_COLS <- c(wcwm = "#762A83",
               wc   = "#1B7837",
               study = "orange")

# =========================================================================
# 1.  LOAD POOLED GMM FILES
# =========================================================================

read_pooled_gmm <- function(proc, prefix, file_type, run_dir) {
  fname <- paste0(prefix, "_studycomp_", proc, "_fulldata_pooled_", file_type, ".csv")
  fpath <- file.path(run_dir, fname)
  if (!file.exists(fpath)) {
    warning(sprintf("File not found, skipping: %s", fname))
    return(NULL)
  }
  read.csv(fpath) %>% mutate(proc = proc)
}

pooled_boot_gmm <- map_dfr(procs_pooled, read_pooled_gmm,
                           prefix    = "boot",
                           file_type = "boot_gmm",
                           run_dir   = run_dir)

pooled_full_gmm <- map_dfr(procs_pooled, read_pooled_gmm,
                           prefix    = "full",
                           file_type = "full_gmm",
                           run_dir   = run_dir)

if (nrow(pooled_boot_gmm) == 0)
  stop("No pooled bootstrap GMM files loaded from: ", run_dir)
if (nrow(pooled_full_gmm) == 0)
  warning("No pooled full-sample GMM files — threshold lines will be missing.")

cat(sprintf("Loaded %d boot_gmm rows | %d full_gmm rows\n",
            nrow(pooled_boot_gmm), nrow(pooled_full_gmm)))

# =========================================================================
# 2.  LOAD AND REDUCE THE ORIGINAL INPUT DATA
# =========================================================================

if (!file.exists(INPUT_CSV))
  stop("Input CSV not found: ", INPUT_CSV)

input_raw <- read.csv(INPUT_CSV) %>%
  mutate(proc = ifelse(proc=="SITE",'study',proc))

# Tolerate alternative column naming
if (!"age" %in% names(input_raw) && "pet_age" %in% names(input_raw))
  input_raw <- input_raw %>% rename(age = pet_age)
if (!"val" %in% names(input_raw) && "cl"      %in% names(input_raw))
  input_raw <- input_raw %>% rename(val = cl)

# Match MATLAB proc filtering: WC -> wc, WCWM -> wcwm
input_raw <- input_raw %>%
  mutate(proc = tolower(proc)) %>%
  filter(proc %in% procs_pooled)

# Reduce to one value per subject — baseline (lowest-age non-NA visit)
reduce_to_baseline <- function(df) {
  df %>%
    filter(!is.na(val)) %>%
    group_by(proc, subid) %>%
    slice_min(order_by = age, n = 1, with_ties = FALSE) %>%
    ungroup()
}

input_reduced <- switch(GMM_INPUT,
  "baseline" = reduce_to_baseline(input_raw),
  "last"     = input_raw %>%
                 filter(!is.na(val)) %>%
                 group_by(proc, subid) %>%
                 slice_max(order_by = age, n = 1, with_ties = FALSE) %>%
                 ungroup(),
  "average"  = input_raw %>%
                 group_by(proc, subid) %>%
                 summarise(val = mean(val, na.rm = TRUE), .groups = "drop"),
  "all"      = input_raw %>% filter(!is.na(val)),
  stop("Unknown GMM_INPUT: ", GMM_INPUT)
)

cat(sprintf("Input rows: %d  ->  reduced (mode '%s'): %d\n",
            nrow(input_raw), GMM_INPUT, nrow(input_reduced)))

# Sanity: gmm_input column in boot_gmm should match
if ("gmm_input" %in% names(pooled_boot_gmm)) {
  used_modes <- unique(pooled_boot_gmm$gmm_input)
  if (!all(used_modes == GMM_INPUT))
    warning("boot_gmm$gmm_input contains modes other than '", GMM_INPUT, "': ",
            paste(used_modes, collapse = ", "))
}

# =========================================================================
# 3.  BUILD PLOT
# =========================================================================

# Per-proc bootstrap threshold summary
thresh_df <- pooled_boot_gmm %>%
  group_by(proc) %>%
  summarise(
    thresh_median = median(threshold,   na.rm = TRUE),
    thresh_lo     = quantile(threshold, 0.025, na.rm = TRUE),
    thresh_hi     = quantile(threshold, 0.975, na.rm = TRUE),
    n_replicates  = sum(!is.na(threshold)),
    .groups       = "drop"
  )

cat("\nBootstrap threshold summary:\n")
print(thresh_df)

if (nrow(pooled_full_gmm) > 0) {
  cat("\nFull-sample GMM thresholds:\n")
  print(pooled_full_gmm %>% select(proc, threshold, mu_low, mu_high,
                                   sigma_low, weight_low, weight_high))
}

# Component means (long form for geom_vline ticks)
if (nrow(pooled_full_gmm) > 0 &&
    all(c("mu_low", "mu_high") %in% names(pooled_full_gmm))) {
  comp_long <- pooled_full_gmm %>%
    select(proc, mu_low, mu_high) %>%
    pivot_longer(cols = c(mu_low, mu_high),
                 names_to  = "component",
                 values_to = "mu_val")
} else {
  comp_long <- NULL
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

# -------------------------------------------------------------------------
# Compute x-axis limits from the data + CI band, with padding.
# -------------------------------------------------------------------------
x_min <- min(c(input_reduced$val,
               thresh_df$thresh_lo,
               pooled_full_gmm$threshold), na.rm = TRUE) - X_PAD
x_max <- max(c(input_reduced$val,
               thresh_df$thresh_hi,
               pooled_full_gmm$threshold), na.rm = TRUE) + X_PAD
X_LIM <- c(x_min, x_max)
cat(sprintf("Plot x-range: [%.1f, %.1f]\n", x_min, x_max))

# -------------------------------------------------------------------------
# Gaussian component overlay (mixtools-style)
#
#   plot_mix_comps(x, mu, sigma, lam) returns the weighted density of one
#   component:  lam * dnorm(x, mu, sigma).
#   We use one stat_function per component per proc-facet, with args pulled
#   from pooled_full_gmm.
# -------------------------------------------------------------------------
plot_mix_comps <- function(x, mu, sigma, lam) {
  lam * dnorm(x, mu, sigma)
}

# Histogram bin width — fixed so panels are comparable. Adjust if needed.
HIST_BINWIDTH <- 5
HIST_OUTLINE  <- "grey25"
COMP_LOW_COL  <- "red"
COMP_HIGH_COL <- "blue"
BAND_FILL     <- "grey25"   # darker than before
BAND_EDGE     <- "grey15"

# Build the figure faceted by proc. Each panel gets its own histogram and
# its own pair of Gaussian overlays — pulled from pooled_full_gmm via a
# small per-facet construction loop, since stat_function takes scalar args.
p <- ggplot() +
  geom_rect(
    data    = thresh_df,
    mapping = aes(xmin = thresh_lo, xmax = thresh_hi,
                  ymin = -Inf,      ymax = Inf),
    fill   = BAND_FILL, alpha = RIBBON_ALPHA,
    colour = BAND_EDGE, linewidth = 0.3,
    inherit.aes = FALSE
  ) +
  geom_histogram(
    data    = input_reduced,
    mapping = aes(x = val, y = after_stat(density)),
    binwidth = HIST_BINWIDTH,
    fill = NA, colour = HIST_OUTLINE, linewidth = 0.3,
    boundary = 0
  )

# Add Gaussian component overlays per proc. stat_function only accepts
# scalar args, so we add two stat_function layers per proc-row of
# pooled_full_gmm. Faceting by proc means each layer is restricted to its
# own panel via the `data` argument (one row of pooled_full_gmm).
if (nrow(pooled_full_gmm) > 0) {
  for (i in seq_len(nrow(pooled_full_gmm))) {
    row_i <- pooled_full_gmm[i, , drop = FALSE]
    p <- p +
      stat_function(
        data = row_i,
        geom = "line", fun = plot_mix_comps,
        args = list(mu = row_i$mu_low, sigma = row_i$sigma_low,
                    lam = row_i$weight_low),
        colour = COMP_LOW_COL, linewidth = 1.2
      ) +
      stat_function(
        data = row_i,
        geom = "line", fun = plot_mix_comps,
        args = list(mu = row_i$mu_high, sigma = row_i$sigma_high,
                    lam = row_i$weight_high),
        colour = COMP_HIGH_COL, linewidth = 1.2
      )
  }
}

# Full-sample threshold (vertical dashed line) — one per facet.
if (nrow(pooled_full_gmm) > 0) {
  p <- p + geom_vline(
    data    = pooled_full_gmm,
    mapping = aes(xintercept = threshold),
    colour = "black", linetype = THRESH_LTY, linewidth = 0.8,
    inherit.aes = FALSE
  )
}

# Component-mean ticks (low + high) — kept faint as a sanity reference.
if (!is.null(comp_long)) {
  p <- p + geom_vline(
    data    = comp_long,
    mapping = aes(xintercept = mu_val),
    colour = "grey30", linetype = COMP_TICK_LTY, linewidth = 0.4, alpha = 0.7,
    inherit.aes = FALSE
  )
}

p <- p +
  facet_wrap(~ proc, labeller = labeller(proc = PROC_LABELS),
             scales = "fixed") +
  coord_cartesian(xlim = X_LIM) +
  labs(x        = "Centiloid (per-subject baseline value)",
       y        = "Density",
       title    = "TEST: Baseline histogram + GMM components (pooled, wc vs wcwm)",
       subtitle = sprintf(
         paste0("Histogram of %s value per subject  |  red = lower component, blue = upper component  |  ",
                "dashed line = full-sample GMM threshold  |  shaded band = 95%% bootstrap CI"),
         GMM_INPUT)) +
  theme_sila("bottom")

# =========================================================================
# 4.  EXPORT
# =========================================================================

out_stem <- file.path(run_dir, "TEST_SILA_threshold_density_pooled")
print(p)
pdf(paste0(out_stem, ".pdf"), width = 10, height = 6)
print(p); dev.off()
ggsave(paste0(out_stem, ".png"), p, width = 10, height = 6, dpi = 300)
message("Saved: ", basename(out_stem), ".pdf/.png in ", run_dir)

# ---- Summary CSVs --------------------------------------------------------
# 1) Bootstrap threshold quantiles per proc (drives the shaded CI band).
# 2) Full-sample GMM parameters per proc, with 95% bootstrap CIs from
#    pooled_boot_gmm for each parameter (threshold, mu_low, mu_high,
#    sigma_low, sigma_high, weight_low, weight_high). Diagnostic fields
#    (n_input, converged, AIC/BIC, etc.) are kept as point values only —
#    those aren't really estimates you'd put a CI around.

write.csv(thresh_df,
          paste0(out_stem, "_summary_boot_threshold_CI.csv"),
          row.names = FALSE)

if (nrow(pooled_full_gmm) > 0) {

  # Parameters we want bootstrap CIs for
  ci_params <- c("threshold",
                 "mu_low",  "mu_high",
                 "sigma_low", "sigma_high",
                 "weight_low", "weight_high")

  # Compute per-proc 95% CI for each parameter from pooled_boot_gmm
  ci_params_present <- intersect(ci_params, names(pooled_boot_gmm))

  if (length(ci_params_present) == 0 || nrow(pooled_boot_gmm) == 0) {
    warning("No bootstrap GMM rows available — CI columns omitted from summary.")
    full_summary <- pooled_full_gmm %>%
      select(proc, all_of(ci_params),
             any_of(c("n_sd", "low_is_larger", "n_input", "converged",
                      "negloglik", "aic", "bic", "gmm_input")))
  } else {
    boot_ci <- pooled_boot_gmm %>%
      select(proc, all_of(ci_params_present)) %>%
      pivot_longer(cols = -proc,
                   names_to = "param",
                   values_to = "value") %>%
      group_by(proc, param) %>%
      summarise(
        lo     = quantile(value, 0.025, na.rm = TRUE),
        hi     = quantile(value, 0.975, na.rm = TRUE),
        median = median(value,         na.rm = TRUE),
        .groups = "drop"
      ) %>%
      pivot_wider(names_from = param,
                  values_from = c(lo, hi, median),
                  names_glue  = "{param}_{.value}")

    # Reorder so each parameter's columns sit together: param, param_lo,
    # param_hi, param_median.
    ordered_cols <- "proc"
    for (pn in ci_params_present) {
      ordered_cols <- c(ordered_cols, pn,
                        paste0(pn, "_lo"),
                        paste0(pn, "_hi"),
                        paste0(pn, "_median"))
    }
    diag_cols <- c("n_sd", "low_is_larger", "n_input", "converged",
                   "negloglik", "aic", "bic", "gmm_input")
    diag_cols_present <- intersect(diag_cols, names(pooled_full_gmm))
    ordered_cols <- c(ordered_cols, diag_cols_present)

    full_summary <- pooled_full_gmm %>%
      select(proc, all_of(ci_params_present),
             any_of(diag_cols)) %>%
      left_join(boot_ci, by = "proc") %>%
      select(any_of(ordered_cols))
  }

  write.csv(full_summary,
            paste0(out_stem, "_summary_full_GMM_params.csv"),
            row.names = FALSE)
}

message("Saved summary CSVs:")
message("  ", basename(out_stem), "_summary_boot_threshold_CI.csv")
if (nrow(pooled_full_gmm) > 0)
  message("  ", basename(out_stem), "_summary_full_GMM_params.csv")
