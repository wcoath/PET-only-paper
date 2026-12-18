# =============================================================================
# Cross-tracer EAOA using ALL scans of each tracer (SILA align_event = 'all')
# vs the LAST scan of each tracer (align_event = 'last')  —  R2.4 follow-up
#
# Participants with >= 2 scans on BOTH tracers. For each participant, EAOA is
# estimated separately from each tracer's scan series:
#   'last' : aligned on the last scan of that tracer (main-analysis setting;
#            existing tracer_series outputs of the realign scripts)
#   'all'  : all scans of that tracer fitted to the pooled curve together
#            (least-squares time shift; run the realign scripts with 'all')
# Question: does using all scans reduce the within-person difference between
# tracers?
#
# Run first (MATLAB):
#   sila_realign_crosstracer_single('all')
#   sila_realign_crosstracer_bootstrap('all')
#
# Difference = less common - more common tracer (PiB - FBP, FBB - FBP), as in
# crosstracer_eaoa_analysis.R. Both methods use the same participants and the
# same pooled curves (single-pass for point estimates; the 1,000 bootstrap
# curves for CIs), so replicate b of 'last' and of 'all' share a curve.
# CIs: two-level bootstrap (participants resampled once within each model
# replicate, the same resample for both methods, so method differences are
# paired).
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ---- 0. Settings -------------------------------------------------------------
root_dir   <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper"
data_dir   <- file.path(root_dir, "data")
single_dir <- file.path(root_dir, "output", "final_full_pooled_models", "crosstracer")
boot_dir   <- file.path(root_dir, "output", "final_full_pooled_bootstrap", "crosstracer")
out_dir    <- file.path(root_dir, "output", "dual_tracer", "eaoa_all_vs_last")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

procs   <- c(wcwm = "TEMPOS-COMP", wc = "TEMPOS-WC")
methods <- c(last = "", all = "_all")      # file suffix for each alignment
cl_pos  <- 20
set.seed(2026)

method_cols <- c(last = "#999999", all = "#D55E00")
method_labs <- c(last = "Last scan of each tracer", all = "All scans of each tracer")

q   <- function(x, p) unname(quantile(x, p, na.rm = TRUE))
ccc <- function(x, y) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]
  if (length(x) < 3) return(NA_real_)
  mx <- mean(x); my <- mean(y)
  2 * mean((x - mx) * (y - my)) / (mean((x - mx)^2) + mean((y - my)^2) + (mx - my)^2)
}
save_csv  <- function(x, name) write.csv(x, file.path(out_dir, name), row.names = FALSE)
save_plot <- function(p, name, w, h)
  ggsave(file.path(out_dir, name), p, width = w, height = h, dpi = 300, bg = "white")
theme_pub <- function(base = 18) {
  theme_bw(base_size = base) +
    theme(axis.text  = element_text(size = base - 2, colour = "black"),
          plot.title = element_text(size = base + 1, face = "bold"),
          legend.position = "bottom")
}

# ---- 1. Key and input (tracer_series set only) -------------------------------
key <- read.csv(file.path(data_dir, "crosstracer_sila_key.csv"), stringsAsFactors = FALSE) %>%
  filter(set == "tracer_series") %>%
  mutate(ref  = ifelse(grepl("FBP", combo), "FBP", "PiB"),   # more common tracer
         role = ifelse(tracer == ref, "ref", "other"))
inp <- read.csv(file.path(data_dir, "crosstracer_sila_input.csv"), stringsAsFactors = FALSE) %>%
  filter(set == "tracer_series")

read_single <- function(tag, sfx)
  read.csv(file.path(single_dir, paste0(tag, "_crosstracer", sfx, "_onsets_realigned.csv"))) %>%
    transmute(subid = orig_subid, est = estaget0)
read_boot <- function(tag, sfx)
  read.csv(file.path(boot_dir, paste0(tag, "_crosstracer", sfx, "_boot_onsets.csv"))) %>%
    transmute(subid = orig_subid, bootstrap, est_b = estaget0)

# ---- 2. Summaries --------------------------------------------------------------
# w: one row per participant with diff_last and diff_all (single-run)
# bw: participant x replicate with diff_b_last and diff_b_all
summarise_methods <- function(w, bw, label) {
  n <- nrow(w)
  if (n < 3) return(NULL)
  bm <- bw %>% filter(participant_id %in% w$participant_id)
  split_b <- split(bm, bm$bootstrap)
  bs <- t(vapply(split_b, function(r) {
    r <- r[sample(nrow(r), replace = TRUE), , drop = FALSE]      # one resample, both methods
    c(mean_last    = mean(r$diff_b_last),          mean_all    = mean(r$diff_b_all),
      mabs_last    = mean(abs(r$diff_b_last)),     mabs_all    = mean(abs(r$diff_b_all)),
      sd_last      = sd(r$diff_b_last),            sd_all      = sd(r$diff_b_all),
      d_mabs       = mean(abs(r$diff_b_all)) - mean(abs(r$diff_b_last)),
      d_sd         = sd(r$diff_b_all) - sd(r$diff_b_last),
      ccc_last     = ccc(r$ref_b_last, r$other_b_last),
      ccc_all      = ccc(r$ref_b_all,  r$other_b_all))
  }, numeric(10)))
  one <- function(m) {
    d <- w[[paste0("diff_", m)]]
    tibble(method = m,
           mean_diff = mean(d),
           mean_lo = q(bs[, paste0("mean_", m)], 0.025), mean_hi = q(bs[, paste0("mean_", m)], 0.975),
           sd_diff = sd(d),
           sd_lo = q(bs[, paste0("sd_", m)], 0.025), sd_hi = q(bs[, paste0("sd_", m)], 0.975),
           loa_lo = mean(d) - 1.96 * sd(d), loa_hi = mean(d) + 1.96 * sd(d),
           mean_abs = mean(abs(d)),
           mabs_lo = q(bs[, paste0("mabs_", m)], 0.025), mabs_hi = q(bs[, paste0("mabs_", m)], 0.975),
           median_abs = median(abs(d)), q25_abs = q(abs(d), 0.25), q75_abs = q(abs(d), 0.75),
           r   = cor(w[[paste0("ref_", m)]], w[[paste0("other_", m)]]),
           ccc = ccc(w[[paste0("ref_", m)]], w[[paste0("other_", m)]]),
           ccc_lo = q(bs[, paste0("ccc_", m)], 0.025), ccc_hi = q(bs[, paste0("ccc_", m)], 0.975))
  }
  bind_rows(one("last"), one("all")) %>%
    mutate(analysis = label, n = n, .before = 1) %>%
    mutate(
      # paired change, all - last (negative = 'all' agrees better)
      change_mean_abs    = mean(abs(w$diff_all)) - mean(abs(w$diff_last)),
      change_mean_abs_lo = q(bs[, "d_mabs"], 0.025), change_mean_abs_hi = q(bs[, "d_mabs"], 0.975),
      change_sd          = sd(w$diff_all) - sd(w$diff_last),
      change_sd_lo       = q(bs[, "d_sd"], 0.025), change_sd_hi = q(bs[, "d_sd"], 0.975),
      n_smaller_abs_with_all = sum(abs(w$diff_all) < abs(w$diff_last)))
}

# ---- 3. Run for each processing method ------------------------------------------
all_res <- list()
for (tag in names(procs)) {
  lab <- procs[[tag]]
  cat("\n==================== ", lab, " ====================\n", sep = "")
  if (!file.exists(file.path(single_dir, paste0(tag, "_crosstracer_all_onsets_realigned.csv")))) {
    cat("No 'all' outputs for ", tag, "; run the MATLAB scripts with 'all' first.\n", sep = "")
    next
  }

  # A+ at the last scan of each tracer series, for this processing method
  last_p <- inp %>% filter(proc == lab) %>%
    group_by(subid) %>% slice_max(pet_age, n = 1, with_ties = FALSE) %>% ungroup() %>%
    transmute(subid, last_cl_p = cl, apos_last_p = cl >= cl_pos)

  s_all <- read_single(tag, methods[["all"]])
  ids   <- unique(s_all$subid)                       # the >= 2-scans-on-both subset
  k <- key %>% filter(subid %in% ids) %>%
    select(subid, participant_id, cohort, combo, tracer, role, n_scans, first_age, last_age) %>%
    left_join(last_p, by = "subid") %>%
    group_by(participant_id) %>%
    mutate(apos_both = all(apos_last_p), n_tr = n()) %>% ungroup()
  stopifnot(all(k$n_tr == 2))
  cat("Participants:", n_distinct(k$participant_id), "| A+ at the last scan of both tracers:",
      n_distinct(k$participant_id[k$apos_both]), "\n")
  print(k %>% distinct(participant_id, cohort, combo, apos_both) %>% count(cohort, combo, apos_both))

  # Single-run estimates, wide by role, for each method
  wide_m <- function(m) {
    k %>% left_join(read_single(tag, methods[[m]]), by = "subid") %>%
      select(participant_id, role, est) %>%
      pivot_wider(names_from = role, values_from = est) %>%
      transmute(participant_id, !!paste0("ref_", m) := ref, !!paste0("other_", m) := other,
                !!paste0("diff_", m) := other - ref)
  }
  w <- k %>%
    select(participant_id, cohort, combo, apos_both, role, tracer, n_scans, first_age, last_age, last_cl_p) %>%
    pivot_wider(names_from = role, values_from = c(tracer, n_scans, first_age, last_age, last_cl_p)) %>%
    mutate(comparison = paste(tracer_other, "-", tracer_ref)) %>%
    left_join(wide_m("last"), by = "participant_id") %>%
    left_join(wide_m("all"),  by = "participant_id")

  # Replicate estimates, wide by role and method (paired by bootstrap index)
  boot_m <- function(m) {
    read_boot(tag, methods[[m]]) %>%
      inner_join(k %>% select(subid, participant_id, role), by = "subid") %>%
      select(-subid) %>%
      pivot_wider(names_from = role, values_from = est_b) %>%
      transmute(participant_id, bootstrap,
                !!paste0("ref_b_", m) := ref, !!paste0("other_b_", m) := other,
                !!paste0("diff_b_", m) := other - ref)
  }
  bw <- inner_join(boot_m("last"), boot_m("all"), by = c("participant_id", "bootstrap")) %>%
    filter(is.finite(diff_b_last), is.finite(diff_b_all))

  res <- bind_rows(
    summarise_methods(w %>% filter(apos_both), bw, "A+ at the last scan of both tracers"),
    summarise_methods(w, bw, "All participants with >= 2 scans on both tracers")
  ) %>% mutate(proc = lab, .before = 1)
  print(as.data.frame(res %>% select(analysis, n, method, mean_diff, mean_lo, mean_hi, sd_diff,
                                     mean_abs, median_abs, ccc, change_mean_abs,
                                     change_mean_abs_lo, change_mean_abs_hi,
                                     change_sd, change_sd_lo, change_sd_hi,
                                     n_smaller_abs_with_all)), digits = 3)
  all_res[[tag]] <- res
  save_csv(w, paste0(tag, "_all_vs_last_wide.csv"))

  # ---- Plots (TEMPOS-COMP) -----------------------------------------------------
  if (tag == "wcwm") {
    wp <- w %>% filter(apos_both)
    long <- bind_rows(
      wp %>% transmute(participant_id, cohort, comparison, method = "last", ref = ref_last, other = other_last),
      wp %>% transmute(participant_id, cohort, comparison, method = "all",  ref = ref_all,  other = other_all)) %>%
      mutate(method = factor(method_labs[method], levels = method_labs))
    lims <- range(c(long$ref, long$other), na.rm = TRUE)
    stat_lab <- res %>% filter(analysis == "A+ at the last scan of both tracers") %>%
      transmute(method = factor(method_labs[method], levels = method_labs),
                lab = sprintf("n = %d\nCCC = %.2f\nMean |difference| = %.1f y", n, ccc, mean_abs))
    p_a <- ggplot(long, aes(ref, other)) +
      geom_abline(linetype = "dashed", colour = "grey40") +
      geom_point(aes(colour = cohort, shape = comparison), size = 3) +
      geom_label(data = stat_lab, aes(label = lab), x = lims[1], y = lims[2],
                 hjust = 0, vjust = 1, size = 5, label.size = 0.25, inherit.aes = FALSE) +
      facet_wrap(~ method) +
      coord_cartesian(xlim = lims, ylim = lims) +
      labs(x = "EAOA from the more common tracer (years)",
           y = "EAOA from the less common tracer (years)",
           colour = NULL, shape = NULL, title = "A. EAOA by tracer, A+ on both") +
      theme_pub()
    p_b <- ggplot(wp %>% select(participant_id, cohort, diff_last, diff_all) %>%
                    pivot_longer(c(diff_last, diff_all), names_to = "method", values_to = "diff") %>%
                    mutate(method = factor(method_labs[sub("diff_", "", method)], levels = method_labs)),
                  aes(method, abs(diff), group = participant_id)) +
      geom_line(colour = "grey60") +
      geom_point(aes(colour = cohort), size = 3) +
      labs(x = NULL, y = "|EAOA difference| between tracers (years)", colour = NULL,
           title = "B. Per participant") +
      theme_pub()
    if (requireNamespace("patchwork", quietly = TRUE)) {
      save_plot(patchwork::wrap_plots(p_a, p_b, nrow = 1, widths = c(2, 1)) +
                  patchwork::plot_layout(guides = "collect") & theme(legend.position = "bottom"),
                "eaoa_all_vs_last.png", w = 16, h = 7.5)
    } else {
      save_plot(p_a, "eaoa_all_vs_last_scatter.png", w = 11, h = 7)
      save_plot(p_b, "eaoa_all_vs_last_paired.png",  w = 6,  h = 7)
    }
  }
}

if (length(all_res)) save_csv(bind_rows(all_res), "eaoa_all_vs_last_summary.csv")
cat("\nOutputs written to ", out_dir, "\n", sep = "")
