###############################################################################
# eaoa_observed_conversion_concordance.R
#
# Compares model-estimated amyloid onset age (EAOA; estaget0 + 95% bootstrap
# CI, estimated from each participant's FINAL scan with the trajectory model)
# against the OBSERVED conversion window from the longitudinal PET data.
#
# Observed conversion window (per participant):
#   lower = age at the last scan < 20 CL before the first positive crossing
#   upper = age at the first scan >= 20 CL that follows a scan < 20 CL
#   Converter = at least one < 20 CL scan followed later by a >= 20 CL scan.
#   Baseline-positive and never-positive participants are excluded.
#   Reverters (a scan < 20 CL after the crossing) are kept and flagged.
#   CROSSING = "first" (default) uses the first A- -> A+ crossing; set to
#   "last" to use the final crossing instead, as a sensitivity check.
#
# Concordance (as % of converters), per group (Overall, each tracer, each cohort):
#   point    : estaget0 within [lower, upper] (window ends inclusive)
#   interval : 95% CI [boot_lower, boot_upper] overlaps [lower, upper]
#   (also reported, secondary) interval_within: 95% CI lies entirely inside
#   the observed window.
#   Wilson 95% CIs are given for each percentage.
#
# Data sources (same as the existing pipeline):
#   * Longitudinal PET  : MR-free_suvr_cl_combined_full_adjustment_finalfull_demog.csv
#                         (TEMPOS-COMP, drop_flag == 0 -> one tracer per participant)
#   * Model estimates   : wcwm_pooled_survival_dataset_ADI_CDR.csv
#                         (estaget0, boot_lower_estaget0, boot_upper_estaget0)
#
# Outputs (out_dir):
#   converter_concordance_detail.csv      one row per converter
#   concordance_summary.csv               Overall / tracer / cohort
#   concordance_summary_cohort_x_tracer.csv
#   converter_window_flags.csv            all participants with conversion flags
#   caterpillar_overall.png
#   caterpillar_by_tracer.png
#   caterpillar_by_cohort.png
#   concordance_forest.png
#   spaghetti_by_status.png
#   spaghetti_by_status_x_tracer.png / spaghetti_by_status_x_cohort.png
#   spaghetti_by_status_aligned_to_estaget0.png
#   (each spaghetti plot also written as *_untrimmed.png with full axis ranges)
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# =============================================================================
# 0. CONFIGURATION
# =============================================================================
root_dir <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper"
data_dir <- file.path(root_dir, "data")
out_dir  <- file.path(root_dir, "output", "eaoa_observed_concordance")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

pet_file   <- file.path(data_dir, "MR-free_suvr_cl_combined_full_adjustment_finalfull_demog.csv")
model_file <- file.path(data_dir, "wcwm_pooled_survival_dataset_ADI_CDR.csv")

POS_THRESHOLD <- 20        # Centiloid positivity threshold
CROSSING      <- "first"   # "first" or "last" A- -> A+ crossing

COHORT_LEVELS <- c("ADNI", "OASIS", "WISC")
TRACER_LEVELS <- c("FBP", "PiB", "FBB", "NAV4694")

# Okabe-Ito, matching the rest of the project
STATUS_COLS <- c("Point in window"            = "#009E73",
                 "CI overlaps, point outside" = "#E69F00",
                 "No overlap"                 = "#D55E00")
WINDOW_COL  <- "grey10"

# =============================================================================
# 1. LOAD DATA
# =============================================================================
df.full <- read.csv(pet_file) %>%
  filter(proc == "TEMPOS-COMP", drop_flag == 0) %>%
  select(participant_id, pet_age, cl, cohort, tracer) %>%
  filter(!is.na(pet_age), !is.na(cl)) %>%
  arrange(participant_id, pet_age)

model.df <- read.csv(model_file) %>%
  select(participant_id, estaget0, boot_lower_estaget0, boot_upper_estaget0,
         model_cohort = cohort, model_tracer = tracer,
         any_of(c("amy_status_last", "last_age"))) %>%
  distinct(participant_id, .keep_all = TRUE)

# Sanity check: with drop_flag == 0 each participant should have one tracer.
multi_tracer <- df.full %>%
  group_by(participant_id) %>%
  summarise(n_tracers = n_distinct(tracer), .groups = "drop") %>%
  filter(n_tracers > 1)
if (nrow(multi_tracer) > 0)
  warning(sprintf("%d participants have >1 tracer after drop_flag == 0; first tracer used.",
                  nrow(multi_tracer)))

# =============================================================================
# 2. OBSERVED CONVERSION WINDOW
# =============================================================================
# For each participant, a "crossing" is a scan >= threshold whose immediately
# preceding scan is < threshold. The window runs from that preceding scan's age
# to the crossing scan's age.
conv_all <- df.full %>%
  group_by(participant_id) %>%
  arrange(pet_age, .by_group = TRUE) %>%
  mutate(pos       = cl >= POS_THRESHOLD,
         prev_pos  = lag(pos),
         prev_age  = lag(pet_age),
         crossing  = pos & !is.na(prev_pos) & !prev_pos) %>%
  summarise(
    cohort          = first(cohort),
    tracer          = first(tracer),
    n_scans         = n(),
    baseline_pos    = first(pos),
    final_pos       = last(pos),
    final_age       = last(pet_age),
    final_cl        = last(cl),
    n_crossings     = sum(crossing),
    win_lo_first    = if (any(crossing)) prev_age[min(which(crossing))] else NA_real_,
    win_hi_first    = if (any(crossing)) pet_age[min(which(crossing))]  else NA_real_,
    win_lo_last     = if (any(crossing)) prev_age[max(which(crossing))] else NA_real_,
    win_hi_last     = if (any(crossing)) pet_age[max(which(crossing))]  else NA_real_,
    # Reverter: any scan < threshold after the first crossing
    reverter        = if (any(crossing))
                        any(!pos[seq_along(pos) > min(which(crossing))])
                      else FALSE,
    .groups = "drop"
  ) %>%
  mutate(
    converter = n_crossings > 0,
    obs_lo    = if (CROSSING == "last") win_lo_last else win_lo_first,
    obs_hi    = if (CROSSING == "last") win_hi_last else win_hi_first,
    group_status = case_when(
      converter               ~ "Converter",
      baseline_pos            ~ "Baseline A+ (excluded)",
      n_scans == 1            ~ "Single scan, A- (excluded)",
      TRUE                    ~ "Stable A- (excluded)"
    )
  )

write.csv(conv_all, file.path(out_dir, "converter_window_flags.csv"), row.names = FALSE)

cat("\nParticipant classification (longitudinal PET):\n")
print(table(conv_all$group_status))
cat(sprintf("Converters flagged as reverters: %d\n",
            sum(conv_all$converter & conv_all$reverter)))
cat(sprintf("Converters with >1 crossing: %d\n",
            sum(conv_all$n_crossings > 1)))

# =============================================================================
# 3. JOIN MODEL ESTIMATES AND SCORE CONCORDANCE
# =============================================================================
conv <- conv_all %>%
  filter(converter) %>%
  left_join(model.df, by = "participant_id")

n_no_est <- sum(!is.finite(conv$estaget0))
if (n_no_est > 0)
  cat(sprintf("Converters without a model estimate (excluded from concordance): %d\n", n_no_est))

# Cohort / tracer labels come from the longitudinal data; report disagreement.
n_coh_mismatch <- sum(!is.na(conv$model_cohort) & conv$model_cohort != conv$cohort)
n_trc_mismatch <- sum(!is.na(conv$model_tracer) & conv$model_tracer != conv$tracer)
if (n_coh_mismatch + n_trc_mismatch > 0)
  cat(sprintf("Label mismatch vs model file: cohort = %d, tracer = %d\n",
              n_coh_mismatch, n_trc_mismatch))

conv <- conv %>%
  filter(is.finite(estaget0),
         is.finite(boot_lower_estaget0), is.finite(boot_upper_estaget0)) %>%
  mutate(
    cohort = factor(cohort, levels = intersect(COHORT_LEVELS, unique(cohort))),
    tracer = factor(tracer, levels = c(intersect(TRACER_LEVELS, unique(tracer)),
                                       setdiff(unique(tracer), TRACER_LEVELS))),
    obs_width   = obs_hi - obs_lo,
    obs_mid     = (obs_lo + obs_hi) / 2,
    ci_width    = boot_upper_estaget0 - boot_lower_estaget0,

    point_in        = estaget0 >= obs_lo & estaget0 <= obs_hi,
    interval_overlap = boot_lower_estaget0 <= obs_hi & boot_upper_estaget0 >= obs_lo,
    interval_within = boot_lower_estaget0 >= obs_lo & boot_upper_estaget0 <= obs_hi,

    # Signed distance from the point estimate to the window (0 if inside;
    # negative = estimate earlier than window, positive = later).
    point_dist = case_when(estaget0 < obs_lo ~ estaget0 - obs_lo,
                           estaget0 > obs_hi ~ estaget0 - obs_hi,
                           TRUE              ~ 0),
    point_side = case_when(estaget0 < obs_lo ~ "Early",
                           estaget0 > obs_hi ~ "Late",
                           TRUE              ~ "Within"),
    status = factor(case_when(point_in         ~ "Point in window",
                              interval_overlap ~ "CI overlaps, point outside",
                              TRUE             ~ "No overlap"),
                    levels = names(STATUS_COLS))
  )

write.csv(conv %>%
            select(participant_id, cohort, tracer, n_scans, n_crossings, reverter,
                   final_age, final_cl, obs_lo, obs_hi, obs_width,
                   estaget0, boot_lower_estaget0, boot_upper_estaget0, ci_width,
                   point_in, interval_overlap, interval_within,
                   point_side, point_dist, status,
                   any_of(c("model_cohort", "model_tracer", "amy_status_last"))),
          file.path(out_dir, "converter_concordance_detail.csv"), row.names = FALSE)

# =============================================================================
# 4. CONCORDANCE SUMMARIES
# =============================================================================
wilson <- function(x, n, z = qnorm(0.975)) {
  if (n == 0) return(c(NA_real_, NA_real_))
  p      <- x / n
  denom  <- 1 + z^2 / n
  centre <- (p + z^2 / (2 * n)) / denom
  half   <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / denom
  100 * c(centre - half, centre + half)
}

summarise_conc <- function(df) {
  n   <- nrow(df)
  out <- tibble(
    n_converters        = n,
    n_reverters         = sum(df$reverter),
    median_obs_width    = median(df$obs_width),
    median_ci_width     = median(df$ci_width),
    n_point_in          = sum(df$point_in),
    pct_point_in        = 100 * mean(df$point_in),
    n_interval_overlap  = sum(df$interval_overlap),
    pct_interval_overlap = 100 * mean(df$interval_overlap),
    n_interval_within   = sum(df$interval_within),
    pct_interval_within = 100 * mean(df$interval_within),
    n_point_early       = sum(df$point_side == "Early"),
    n_point_late        = sum(df$point_side == "Late"),
    median_abs_dist_outside = if (any(!df$point_in))
                                median(abs(df$point_dist[!df$point_in])) else NA_real_
  )
  w_pt <- wilson(out$n_point_in, n)
  w_iv <- wilson(out$n_interval_overlap, n)
  w_wi <- wilson(out$n_interval_within, n)
  out %>% mutate(pct_point_in_lo         = w_pt[1], pct_point_in_hi         = w_pt[2],
                 pct_interval_overlap_lo = w_iv[1], pct_interval_overlap_hi = w_iv[2],
                 pct_interval_within_lo  = w_wi[1], pct_interval_within_hi  = w_wi[2])
}

by_group <- function(df, var, label) {
  df %>%
    group_by(level = .data[[var]]) %>%
    group_modify(~ summarise_conc(.x)) %>%
    ungroup() %>%
    mutate(grouping = label, level = as.character(level), .before = 1)
}

summary_tbl <- bind_rows(
  summarise_conc(conv) %>% mutate(grouping = "Overall", level = "All", .before = 1),
  by_group(conv, "tracer", "Tracer"),
  by_group(conv, "cohort", "Cohort")
)
write.csv(summary_tbl, file.path(out_dir, "concordance_summary.csv"), row.names = FALSE)

summary_cxt <- conv %>%
  group_by(cohort, tracer) %>%
  group_modify(~ summarise_conc(.x)) %>%
  ungroup()
write.csv(summary_cxt, file.path(out_dir, "concordance_summary_cohort_x_tracer.csv"),
          row.names = FALSE)

cat(sprintf("\nConcordance (crossing = '%s'):\n", CROSSING))
print(summary_tbl %>%
        transmute(grouping, level, n = n_converters,
                  point    = sprintf("%.1f%% [%.1f, %.1f]", pct_point_in,
                                     pct_point_in_lo, pct_point_in_hi),
                  interval = sprintf("%.1f%% [%.1f, %.1f]", pct_interval_overlap,
                                     pct_interval_overlap_lo, pct_interval_overlap_hi)),
      row.names = FALSE)

# =============================================================================
# 5. CATERPILLAR PLOTS
# =============================================================================
# One row per converter, ordered by observed window (lower bound, then upper).
# Black = observed [last A-, first A+] window; coloured segment = model 95% CI,
# drawn just below the window; dot = estaget0. Colour = concordance status.
Y_NUDGE <- 0.3

make_caterpillar <- function(df, facet_var = NULL, title) {
  d <- df
  if (!is.null(facet_var)) {
    d <- d %>% mutate(fv = droplevels(as.factor(.data[[facet_var]])))
    n_lab <- d %>%
      group_by(fv) %>%
      summarise(facet_lab = sprintf("%s (n = %d; point %.0f%%, CI %.0f%%)",
                                    as.character(fv[1]), n(),
                                    100 * mean(point_in), 100 * mean(interval_overlap)),
                .groups = "drop")
    d <- d %>%
      left_join(n_lab, by = "fv") %>%
      mutate(facet_lab = factor(facet_lab, levels = n_lab$facet_lab)) %>%
      group_by(fv)
  } else {
    d <- d %>% mutate(facet_lab = sprintf("All converters (n = %d; point %.0f%%, CI %.0f%%)",
                                          n(), 100 * mean(point_in),
                                          100 * mean(interval_overlap)))
  }
  d <- d %>%
    arrange(obs_lo, obs_hi, .by_group = TRUE) %>%
    mutate(yrank = row_number()) %>%
    ungroup()

  # Robust x-range: 0.5-99.5th percentile of everything drawn, so a few very
  # wide CIs don't squash the axis (segments are clipped, not dropped).
  x_vals <- c(d$obs_lo, d$obs_hi, d$boot_lower_estaget0, d$boot_upper_estaget0, d$estaget0)
  x_lim  <- quantile(x_vals, c(0.005, 0.995), na.rm = TRUE, names = FALSE)
  x_lim  <- x_lim + c(-1, 1)

  n_facets <- if (is.null(facet_var)) 1 else n_distinct(d$facet_lab)
  ncol_f   <- min(2, n_facets)
  max_rows <- max(d$yrank)

  p <- ggplot(d) +
    geom_segment(aes(x = obs_lo, xend = obs_hi, y = yrank, yend = yrank),
                 colour = WINDOW_COL, linewidth = 0.6) +
    geom_segment(aes(x = boot_lower_estaget0, xend = boot_upper_estaget0,
                     y = yrank - Y_NUDGE, yend = yrank - Y_NUDGE, colour = status),
                 linewidth = 0.5, alpha = 0.8) +
    geom_point(aes(x = estaget0, y = yrank - Y_NUDGE, colour = status),
               size = 0.8) +
    facet_wrap(vars(facet_lab), scales = "free_y", ncol = ncol_f) +
    scale_colour_manual(values = STATUS_COLS, name = NULL, drop = FALSE) +
    coord_cartesian(xlim = x_lim) +
    labs(title = title,
         subtitle = paste0("Black = observed window [last scan < ", POS_THRESHOLD,
                           " CL, first scan >= ", POS_THRESHOLD,
                           " CL]; coloured = model 95% CI with point estimate (from final scan)."),
         x = "Age (years)", y = "Converters (ordered by observed window)") +
    theme_bw(base_size = 11) +
    theme(plot.title         = element_text(face = "bold"),
          plot.subtitle      = element_text(colour = "grey40", size = 8.5),
          axis.text.y        = element_blank(),
          axis.ticks.y       = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.grid.minor   = element_blank(),
          strip.background   = element_rect(fill = "grey92"),
          strip.text         = element_text(face = "bold"),
          legend.position    = "bottom")

  n_panel_rows <- ceiling(n_facets / ncol_f)
  attr(p, "fig_h") <- max(5, n_panel_rows * (0.04 * max_rows + 1.2) + 1)
  attr(p, "fig_w") <- if (ncol_f == 1) 9 else 14
  p
}

save_cat <- function(p, fname) {
  ggsave(file.path(out_dir, fname), p,
         width = attr(p, "fig_w"), height = attr(p, "fig_h"),
         dpi = 200, limitsize = FALSE)
  cat(sprintf("  wrote %s\n", fname))
}

cat("\nWriting figures:\n")
save_cat(make_caterpillar(conv, NULL,     "Model EAOA vs observed conversion window"),
         "caterpillar_overall.png")
save_cat(make_caterpillar(conv, "tracer", "Model EAOA vs observed conversion window, by tracer"),
         "caterpillar_by_tracer.png")
save_cat(make_caterpillar(conv, "cohort", "Model EAOA vs observed conversion window, by cohort"),
         "caterpillar_by_cohort.png")

# =============================================================================
# 6. CONCORDANCE FOREST (point vs interval, with Wilson 95% CI)
# =============================================================================
forest_df <- bind_rows(
  summary_tbl %>% transmute(grouping, level, n_converters,
                            metric = "Point estimate in window",
                            pct = pct_point_in, lo = pct_point_in_lo, hi = pct_point_in_hi),
  summary_tbl %>% transmute(grouping, level, n_converters,
                            metric = "95% CI overlaps window",
                            pct = pct_interval_overlap, lo = pct_interval_overlap_lo,
                            hi = pct_interval_overlap_hi)
) %>%
  mutate(metric   = factor(metric, levels = c("Point estimate in window",
                                              "95% CI overlaps window")),
         grouping = factor(grouping, levels = c("Overall", "Tracer", "Cohort")),
         row_lab  = sprintf("%s (n = %d)", level, n_converters),
         row_lab  = factor(row_lab, levels = rev(unique(row_lab))))

p_forest <- ggplot(forest_df, aes(x = pct, y = row_lab, colour = metric)) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25) +
  geom_point(size = 2.2) +
  geom_text(aes(x = hi, label = sprintf(" %.0f%%", pct)),
            hjust = 0, size = 3, show.legend = FALSE) +
  facet_grid(grouping ~ metric, scales = "free_y", space = "free_y") +
  scale_colour_manual(values = c("Point estimate in window" = "#0072B2",
                                 "95% CI overlaps window"   = "#D55E00"),
                      name = NULL) +
  scale_x_continuous(limits = c(0, 112), breaks = seq(0, 100, 25)) +
  labs(title = "Concordance of model EAOA with observed conversion window",
       subtitle = "% of converters; bars = Wilson 95% CI",
       x = "Concordance (%)", y = NULL) +
  theme_bw(base_size = 11) +
  theme(plot.title       = element_text(face = "bold"),
        plot.subtitle    = element_text(colour = "grey40", size = 9),
        strip.background = element_rect(fill = "grey92"),
        strip.text.y     = element_text(face = "bold", angle = 0),
        panel.grid.minor = element_blank(),
        legend.position  = "none")

ggsave(file.path(out_dir, "concordance_forest.png"), p_forest,
       width = 10, height = 1.2 + 0.45 * n_distinct(forest_df$row_lab) + 1, dpi = 200)
cat("  wrote concordance_forest.png\n")

# =============================================================================
# 7. SPAGHETTI PLOTS: longitudinal CL for converters, by concordance status
# =============================================================================
# One line per converter (all their scans), faceted and coloured by status.
#   (a) CL vs age, with each converter's estaget0 marked as an x on the
#       20 CL line. Overall, and as a grid by tracer / by cohort.
#   (b) CL vs time from estimated onset (pet_age - estaget0). If the model
#       is accurate, trajectories should cross 20 CL close to x = 0.
spag <- df.full %>%
  select(participant_id, pet_age, cl) %>%
  inner_join(conv %>% select(participant_id, status, estaget0, cohort, tracer),
             by = "participant_id") %>%
  mutate(t_from_est = pet_age - estaget0) %>%
  arrange(participant_id, pet_age)

onset_pts <- spag %>% distinct(participant_id, status, estaget0, cohort, tracer)

make_spaghetti <- function(d, x_var, x_lab, row_var = NULL, title, trim = TRUE) {
  # Per-panel n, shown top-left of each panel
  n_df <- onset_pts %>%
    count(across(all_of(c(row_var, "status"))), name = "n") %>%
    mutate(lab = sprintf("n = %d", n))

  # trim = TRUE clips axes to the central data range; FALSE shows everything,
  # including the onset markers (x) and the 20 CL line.
  if (trim) {
    x_lim <- quantile(d[[x_var]], c(0.005, 0.995), na.rm = TRUE, names = FALSE)
    y_lim <- quantile(d$cl,       c(0.002, 0.998), na.rm = TRUE, names = FALSE)
  } else {
    x_all <- c(d[[x_var]], if (x_var == "pet_age") onset_pts$estaget0 else 0)
    x_lim <- range(x_all,                 na.rm = TRUE, finite = TRUE)
    y_lim <- range(c(d$cl, POS_THRESHOLD), na.rm = TRUE, finite = TRUE)
  }

  p <- ggplot(d, aes(x = .data[[x_var]], y = cl, group = participant_id, colour = status)) +
    geom_hline(yintercept = POS_THRESHOLD, linetype = "dashed", colour = "grey30") +
    geom_line(alpha = 0.35, linewidth = 0.3) +
    geom_point(alpha = 0.5, size = 0.5)

  if (x_var == "pet_age") {
    p <- p + geom_point(data = onset_pts,
                        aes(x = estaget0, y = POS_THRESHOLD),
                        inherit.aes = FALSE, shape = 4, size = 0.9,
                        colour = "grey10", alpha = 0.6)
  } else {
    p <- p + geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30")
  }

  facet <- if (is.null(row_var)) facet_wrap(~ status, nrow = 1)
           else facet_grid(reformulate("status", row_var))

  p +
    geom_text(data = n_df, aes(x = -Inf, y = Inf, label = lab),
              inherit.aes = FALSE, hjust = -0.15, vjust = 1.5,
              size = 3, colour = "grey20") +
    facet +
    scale_colour_manual(values = STATUS_COLS, guide = "none") +
    coord_cartesian(xlim = x_lim, ylim = y_lim) +
    labs(title = title, x = x_lab, y = "Centiloid") +
    theme_bw(base_size = 11) +
    theme(plot.title       = element_text(face = "bold"),
          plot.subtitle    = element_text(colour = "grey40", size = 8.5),
          strip.background = element_rect(fill = "grey92"),
          strip.text       = element_text(face = "bold"),
          panel.grid.minor = element_blank())
}

age_sub <- sprintf("Dashed line = %d CL; x = model point estimate of onset age (estaget0).",
                   POS_THRESHOLD)

aligned_sub <- sprintf(paste0("Dashed lines = %d CL and estimated onset (x = 0). ",
                              "Accurate estimates cross %d CL near x = 0."),
                       POS_THRESHOLD, POS_THRESHOLD)

# Each figure is written twice: trimmed (axes clipped to the central data
# range) and untrimmed (full range, suffix _untrimmed).
for (trim in c(TRUE, FALSE)) {
  sfx       <- if (trim) "" else "_untrimmed"
  trim_note <- if (trim) "" else " (untrimmed axes)"

  p_sp <- make_spaghetti(spag, "pet_age", "Age (years)", NULL,
                         paste0("Converter Centiloid trajectories by concordance status", trim_note),
                         trim = trim) +
    labs(subtitle = age_sub)
  fname <- sprintf("spaghetti_by_status%s.png", sfx)
  ggsave(file.path(out_dir, fname), p_sp, width = 14, height = 5, dpi = 200)
  cat(sprintf("  wrote %s\n", fname))

  for (rv in c("tracer", "cohort")) {
    n_rows <- n_distinct(spag[[rv]])
    p_sp_g <- make_spaghetti(spag, "pet_age", "Age (years)", rv,
                             sprintf("Converter Centiloid trajectories by concordance status and %s%s",
                                     rv, trim_note),
                             trim = trim) +
      labs(subtitle = age_sub)
    fname <- sprintf("spaghetti_by_status_x_%s%s.png", rv, sfx)
    ggsave(file.path(out_dir, fname), p_sp_g,
           width = 14, height = 1 + 3.2 * n_rows, dpi = 200)
    cat(sprintf("  wrote %s\n", fname))
  }

  p_sp_t <- make_spaghetti(spag, "t_from_est",
                           "Time from estimated onset (years; age - estaget0)", NULL,
                           paste0("Converter Centiloid trajectories aligned to model-estimated onset",
                                  trim_note),
                           trim = trim) +
    labs(subtitle = aligned_sub)
  fname <- sprintf("spaghetti_by_status_aligned_to_estaget0%s.png", sfx)
  ggsave(file.path(out_dir, fname), p_sp_t, width = 14, height = 5, dpi = 200)
  cat(sprintf("  wrote %s\n", fname))
}

cat(sprintf("\nDone. Outputs in: %s\n", out_dir))
