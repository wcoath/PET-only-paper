## =============================================================================
## Data representation at high Centiloid levels, by cohort and tracer
## Uses the same dataset and filtering as the MATLAB SILA script:
##   drop_flag == 0; columns subid, pet_age (-> age), cl (-> val), tracer, cohort, proc
##
## Purpose: check whether each cohort / tracer has enough longitudinal data at
## ~100, 120 and 140 CL to support reporting trajectory differences there.
## =============================================================================
library(dplyr)
library(tidyr)

in_file <- paste0("G:/Team/Betthauser_LAB/Analyses/wcoath/projects/",
                  "PETonly_clock_paper/data/",
                  "MR-free_suvr_cl_combined_full_adjustment_studycomparison_demog.csv")
out_dir <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/cl_representation"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

thresholds <- c(50, 80, 100, 120, 140, 170, 200)   # CL levels to check
window     <- 10                                   # +/- CL window for local scan density
min_n      <- 10                                   # "sparse" = fewer than this many participants

## -----------------------------------------------------------------------
## Load (mirrors the MATLAB script)
## -----------------------------------------------------------------------
t <- read.csv(in_file) %>%
  filter(drop_flag == 0) %>%
  select(subid, pet_age, cl, tracer, cohort, proc) %>%
  rename(age = pet_age, val = cl) %>%
  filter(!is.na(val), !is.na(age))

cat("Scans:", nrow(t), "| participants:", n_distinct(t$subid), "\n")
cat("Processing streams:", paste(unique(t$proc), collapse = ", "), "\n\n")

## -----------------------------------------------------------------------
## Longitudinal series: one participant x tracer within each processing stream,
## with >= 2 scans. Treating each tracer separately approximates the
## single-tracer-per-trajectory rule in the methods (the exact rule that dropped
## 196 scans is not applied here, so counts may differ slightly).
## -----------------------------------------------------------------------
series <- t %>%
  arrange(proc, subid, tracer, age) %>%
  group_by(proc, subid, tracer) %>%
  filter(n() >= 2) %>%
  mutate(val_prev = lag(val)) %>%
  ungroup()

## consecutive-scan intervals (what SILA uses to estimate rate at each CL)
intervals <- series %>%
  filter(!is.na(val_prev)) %>%
  mutate(lo = pmin(val_prev, val), hi = pmax(val_prev, val))

## -----------------------------------------------------------------------
## Counts at each threshold, by processing stream x grouping variable
## -----------------------------------------------------------------------
count_at <- function(group_var) {
  bind_rows(lapply(thresholds, function(th) {
    scans <- series %>%
      group_by(proc, group = .data[[group_var]]) %>%
      summarise(
        n_participants_total     = n_distinct(subid),
        n_participants_scan_ge   = n_distinct(subid[val >= th]),
        n_scans_ge               = sum(val >= th),
        n_scans_within_window    = sum(abs(val - th) <= window),
        n_participants_window    = n_distinct(subid[abs(val - th) <= window]),
        .groups = "drop"
      )
    spans <- intervals %>%
      group_by(proc, group = .data[[group_var]]) %>%
      summarise(
        n_intervals_spanning     = sum(lo <= th & hi >= th),
        n_participants_spanning  = n_distinct(subid[lo <= th & hi >= th]),
        .groups = "drop"
      )
    scans %>%
      left_join(spans, by = c("proc", "group")) %>%
      mutate(threshold_cl = th, .after = group)
  })) %>%
    mutate(grouping = group_var, .before = 1,
           sparse = n_participants_window < min_n) %>%
    arrange(proc, group, threshold_cl)
}

counts <- bind_rows(count_at("cohort"), count_at("tracer"))

## -----------------------------------------------------------------------
## Overall CL coverage per stratum (for "curves span up to ~X CL")
## -----------------------------------------------------------------------
coverage_of <- function(group_var) {
  series %>%
    group_by(proc, group = .data[[group_var]]) %>%
    summarise(
      n_participants = n_distinct(subid),
      n_scans        = n(),
      cl_p95         = round(quantile(val, 0.95), 1),
      cl_p99         = round(quantile(val, 0.99), 1),
      cl_max         = round(max(val), 1),
      ## highest CL at which at least `min_n` participants still have a scan at or above it
      cl_with_min_n  = {
        per_sub_max <- tapply(val, subid, max)
        if (length(per_sub_max) >= min_n) round(sort(per_sub_max, decreasing = TRUE)[min_n], 1) else NA_real_
      },
      .groups = "drop"
    ) %>%
    mutate(grouping = group_var, .before = 1)
}

coverage <- bind_rows(coverage_of("cohort"), coverage_of("tracer"))

## -----------------------------------------------------------------------
## Compact view: participants with an interval spanning each threshold
## -----------------------------------------------------------------------
spanning_wide <- counts %>%
  select(grouping, proc, group, threshold_cl, n_participants_spanning) %>%
  pivot_wider(names_from = threshold_cl, values_from = n_participants_spanning,
              names_prefix = "span_")

window_wide <- counts %>%
  select(grouping, proc, group, threshold_cl, n_participants_window) %>%
  pivot_wider(names_from = threshold_cl, values_from = n_participants_window,
              names_prefix = "win_")

## -----------------------------------------------------------------------
## Output
## -----------------------------------------------------------------------
write.csv(counts,        file.path(out_dir, "cl_representation_by_threshold_long.csv"), row.names = FALSE)
write.csv(coverage,      file.path(out_dir, "cl_coverage_by_stratum.csv"), row.names = FALSE)
write.csv(spanning_wide, file.path(out_dir, "participants_spanning_threshold_wide.csv"), row.names = FALSE)
write.csv(window_wide,   file.path(out_dir, "participants_within_window_wide.csv"), row.names = FALSE)

options(width = 200)
cat("=== CL coverage by stratum (longitudinal series, >= 2 scans) ===\n")
print(as.data.frame(coverage), row.names = FALSE)

cat("\n=== Participants with a consecutive-scan interval spanning each CL ===\n")
print(as.data.frame(spanning_wide), row.names = FALSE)

cat("\n=== Participants with a scan within +/-", window, "CL of each threshold ===\n")
print(as.data.frame(window_wide), row.names = FALSE)

cat("\nStrata with fewer than", min_n, "participants within +/-", window, "CL:\n")
print(as.data.frame(counts %>% filter(sparse) %>%
                      select(grouping, proc, group, threshold_cl, n_participants_window)),
      row.names = FALSE)

## =============================================================================
## Plots: longitudinal data representation across the CL range
## =============================================================================
library(ggplot2)

cl_grid      <- seq(0, 200, by = 5)          # CL points at which representation is evaluated
mark_cl      <- c(100, 120, 140)             # reference lines
cohort_cols  <- c(ADNI = "#0072B2", OASIS = "#D55E00", WISC = "#009E73")
tracer_cols  <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00")

## representation at every grid point, by processing stream x stratum
grid_counts <- function(group_var) {
  span <- bind_rows(lapply(cl_grid, function(th) {
    intervals %>%
      group_by(proc, group = .data[[group_var]]) %>%
      summarise(n_participants_spanning = n_distinct(subid[lo <= th & hi >= th]),
                .groups = "drop") %>%
      mutate(cl = th)
  }))
  win <- bind_rows(lapply(cl_grid, function(th) {
    series %>%
      group_by(proc, group = .data[[group_var]]) %>%
      summarise(n_participants_window = n_distinct(subid[abs(val - th) <= window]),
                .groups = "drop") %>%
      mutate(cl = th)
  }))
  span %>%
    full_join(win, by = c("proc", "group", "cl")) %>%
    mutate(grouping = group_var, .before = 1)
}

rep_grid <- bind_rows(grid_counts("cohort"), grid_counts("tracer"))
write.csv(rep_grid, file.path(out_dir, "cl_representation_grid.csv"), row.names = FALSE)

plot_representation <- function(group_var, metric, y_lab, title) {
  d <- rep_grid %>% filter(grouping == group_var)
  cols <- if (group_var == "cohort") cohort_cols else
    setNames(tracer_cols[seq_along(unique(d$group))], sort(unique(d$group)))

  ggplot(d, aes(x = cl, y = .data[[metric]], colour = group)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0, ymax = min_n,
             fill = "grey85", alpha = 0.5) +
    geom_vline(xintercept = mark_cl, linetype = "dotted", colour = "grey40") +
    geom_line(linewidth = 1) +
    facet_wrap(~ proc, nrow = 1) +
    scale_colour_manual(values = cols) +
    scale_x_continuous(breaks = seq(0, 200, by = 50)) +
    scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 1, base = 10),
                       breaks = c(0, 1, 3, 10, 30, 100, 300, 1000)) +
    labs(x = "Centiloid", y = y_lab, title = title,
         caption = paste0("Shaded band: fewer than ", min_n, " participants. ",
                          "Dotted lines: ", paste(mark_cl, collapse = ", "), " CL.")) +
    theme_bw() +
    theme(legend.title     = element_blank(),
          legend.position  = "bottom",
          strip.background = element_rect(fill = "grey95"),
          strip.text       = element_text(size = 11),
          axis.title       = element_text(size = 12),
          plot.title       = element_text(size = 13, face = "bold"),
          panel.grid.minor = element_blank())
}

plots <- list(
  cohort_spanning = plot_representation("cohort", "n_participants_spanning",
                                        "Participants with consecutive scans spanning CL",
                                        "Longitudinal data spanning each CL level, by cohort"),
  tracer_spanning = plot_representation("tracer", "n_participants_spanning",
                                        "Participants with consecutive scans spanning CL",
                                        "Longitudinal data spanning each CL level, by tracer"),
  cohort_window   = plot_representation("cohort", "n_participants_window",
                                        paste0("Participants with a scan within ±", window, " CL"),
                                        "Scans near each CL level, by cohort"),
  tracer_window   = plot_representation("tracer", "n_participants_window",
                                        paste0("Participants with a scan within ±", window, " CL"),
                                        "Scans near each CL level, by tracer")
)

for (nm in names(plots)) {
  print(plots[[nm]])
  ggsave(file.path(out_dir, paste0("cl_representation_", nm, ".png")),
         plots[[nm]], width = 11, height = 4.5, dpi = 300)
}
