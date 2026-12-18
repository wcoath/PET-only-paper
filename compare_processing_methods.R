# =============================================================================
# BETWEEN-METHOD COMPARISON of pooled-vs-stratified differences
# (study-specific vs TEMPOS-WC and TEMPOS-COMP)
#
# Reads the outputs of:
#   sila_realign_full_sample_cohort_tracer.m          (bootstrap EAOA)
#   sila_realign_full_sample_single_cohort_tracer.m   (full-sample EAOA)
#   sila_studycomp_strata_paired_bootstrap_cohort_tracer_trunc.m
#                                                     (boot_tsila curves)
#   + the single-pass driver's _single_tsila.csv      (full-sample curves)
#
# Logic
# -----
# For each stratum, D_m = stratified - pooled difference under processing
# method m (stratum mean EAOA difference in A+ participants, or time-from-
# threshold difference at a CL grid point).
#
# Each processing method was bootstrapped with its own seed, so replicates are
# independent ACROSS methods. The bootstrap distribution of the contrast
# D_ref - D_comp is therefore the distribution of X - Y with X and Y drawn
# independently from each method's replicates. We use ALL B_ref x B_comp
# pairwise combinations (~1e6), the exact convolution of the two empirical
# bootstrap distributions, rather than an arbitrary replicate pairing.
#
# Shared participants would induce positive correlation between methods,
# which this ignores, so the CIs are CONSERVATIVE.
#
# With the shared-resample run (paired_replicates = TRUE below), replicate b
# of every method used the same participants and noise, so the contrast is
# computed replicate-by-replicate and the CIs are no longer conservative.
#
# Contrasts reported:
#   signed   : D_ref - D_comp
#   absolute : |D_ref| - |D_comp|   (> 0 = more disagreement under ref).
#              |mean| is biased upward near zero; read with the signed one.
#
# Point estimates come from the full-sample (non-resampled) fits.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# -----------------------------------------------------------------------------
# CONFIGURATION
# -----------------------------------------------------------------------------
base_dir    <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/stratified_shared_bootstrap_cohort_tracer_trunc"
realign_dir <- file.path(base_dir, "realign_full_sample")
data_csv    <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_studycomparison_demog.csv"
out_dir     <- file.path(base_dir, "between_method_comparison")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# File tag -> label (tags match the MATLAB filenames; labels match `proc`
# in the data CSV)
procs <- c(study = "Study-specific", wc = "TEMPOS-WC", wcwm = "TEMPOS-COMP")
ref_tag     <- "study"
comp_tags   <- c("wc", "wcwm")
strata_vars <- c("cohort", "tracer")

# Replicate design:
#   FALSE = independent replicates per processing method (original run):
#           contrast distribution from all B x B combinations (conservative)
#   TRUE  = shared resamples (sila_studycomp_strata_shared_bootstrap_...):
#           replicate b of each method used the same participants and noise,
#           so the contrast is computed replicate-by-replicate (paired).
#           Point base_dir at the shared-resample output folder.
paired_replicates <- TRUE

threshold <- 20          # CL positivity threshold (A+ = last-scan CL >= this)
apos_mode <- "per_method" # "per_method": A+ under that method (main analysis)
                          # "all_methods": A+ under all three (sensitivity)
conf      <- 0.95

run_trajectory <- TRUE
grid_cl  <- seq(30, 200, by = 10)  # 20 CL omitted: difference is 0 by construction

# -----------------------------------------------------------------------------
# HELPERS
# -----------------------------------------------------------------------------
stem <- function(tag, sv, kind) {
  sprintf("%s_%s_studycomp_fulldata_%s.csv", tag, sv, kind)
}

# Core comparison. dt needs: proc_tag, is_full (TRUE = full-sample fit),
# value, and the grouping columns in `by`.
compare_methods <- function(dt, by, ref = ref_tag, comps = comp_tags,
                            conf_level = conf) {
  a <- (1 - conf_level) / 2
  summ <- function(d, est, type) {
    data.table(contrast = type,
               estimate = est,
               lwr      = quantile(d, a, names = FALSE),
               upr      = quantile(d, 1 - a, names = FALSE),
               p_boot   = min(1, 2 * min(mean(d <= 0), mean(d >= 0))))
  }

  groups <- split(dt, by = by, keep.by = TRUE)
  res <- rbindlist(lapply(groups, function(g) {
    rbindlist(lapply(comps, function(cm) {
      fr <- g[proc_tag == ref & is_full, value]
      fc <- g[proc_tag == cm  & is_full, value]
      xr <- g[proc_tag == ref & !is_full & is.finite(value), .(replicate, x = value)]
      yr <- g[proc_tag == cm  & !is_full & is.finite(value), .(replicate, y = value)]

      if (paired_replicates) {
        # Same participants/noise in replicate b of each method: pair by b,
        # keeping only replicates where both methods produced a value.
        xy <- xr[yr, on = "replicate", nomatch = NULL]
        x <- xy$x; y <- xy$y
        d_signed <- x - y
        d_abs    <- abs(x) - abs(y)
      } else {
        # Independent replicates: all pairwise combinations
        x <- xr$x; y <- yr$y
        d_signed <- as.vector(outer(x, y, "-"))
        d_abs    <- as.vector(outer(abs(x), abs(y), "-"))
      }
      if (length(fr) != 1 || length(fc) != 1 || !is.finite(fr) ||
          !is.finite(fc) || length(x) < 2 || length(y) < 2) return(NULL)

      out <- rbind(
        summ(d_signed, fr - fc, "signed"),
        summ(d_abs, abs(fr) - abs(fc), "absolute")
      )
      out[, `:=`(comparison = paste(procs[[ref]], "vs", procs[[cm]]),
                 D_ref = fr, D_comp = fc,
                 n_rep_ref = length(x), n_rep_comp = length(y))]
      for (b in by) set(out, j = b, value = g[[b]][1])
      setcolorder(out, c(by, "comparison", "contrast"))
      out
    }))
  }))

  # Holm adjustment within each stratifying variable x comparison x contrast
  # (for trajectories this adjusts across strata AND grid points together)
  res[, p_holm := p.adjust(p_boot, method = "holm"),
      by = .(strata_var, comparison, contrast)]
  res[, ci_excludes_zero := lwr > 0 | upr < 0]
  res[]
}

# Per-method summary (stratified - pooled, with percentile CI). Use this to
# check the inputs reproduce the existing forest plot.
per_method_summary <- function(dt, by) {
  a <- (1 - conf) / 2
  dt[, .(estimate = value[is_full][1],
         lwr      = quantile(value[!is_full], a, na.rm = TRUE, names = FALSE),
         upr      = quantile(value[!is_full], 1 - a, na.rm = TRUE, names = FALSE),
         n_rep    = sum(!is_full & is.finite(value))),
     by = c("proc_tag", by)][, proc := procs[proc_tag]][]
}

# -----------------------------------------------------------------------------
# A+ STATUS  (last-scan CL >= threshold, per processing method)
# -----------------------------------------------------------------------------
dat <- fread(data_csv, select = c("subid", "pet_age", "cl", "proc", "drop_flag"))
dat <- dat[drop_flag == 0]
dat[, subid := as.character(subid)]

last_scan <- dat[, .(last_cl = cl[which.max(pet_age)]), by = .(subid, proc)]
last_scan[, proc_tag := names(procs)[match(proc, procs)]]
last_scan[, apos := last_cl >= threshold]

if (apos_mode == "all_methods") {
  ids_all <- last_scan[, .(all_pos = all(apos) && .N == length(procs)),
                       by = subid][all_pos == TRUE, subid]
  apos_tbl <- CJ(proc_tag = names(procs), subid = ids_all)
} else {
  apos_tbl <- last_scan[apos == TRUE, .(proc_tag, subid)]
}

# -----------------------------------------------------------------------------
# 1. EAOA
# -----------------------------------------------------------------------------
read_eaoa <- function(tag, sv) {
  fb <- file.path(realign_dir, stem(tag, sv, "paired_boot_diffs"))
  fs <- file.path(realign_dir, stem(tag, sv, "single_onsets"))
  if (!file.exists(fb) || !file.exists(fs)) {
    warning("Missing EAOA file(s) for ", tag, " | ", sv); return(NULL)
  }
  b <- fread(fb, select = c("bootstrap", "orig_subid", "stratum", "diff"))
  s <- fread(fs, select = c("orig_subid", "stratum", "diff"))
  rbind(
    s[, .(is_full = TRUE,  replicate = 0L, subid = as.character(orig_subid),
          stratum = as.character(stratum), diff)],
    b[, .(is_full = FALSE, replicate = as.integer(bootstrap),
          subid = as.character(orig_subid),
          stratum = as.character(stratum), diff)]
  )[, `:=`(proc_tag = tag, strata_var = sv)][]
}

eaoa <- rbindlist(lapply(names(procs), function(tag)
  rbindlist(lapply(strata_vars, function(sv) read_eaoa(tag, sv)))))

# Keep A+ participants with a valid pooled AND stratified estimate
eaoa <- eaoa[apos_tbl, on = .(proc_tag, subid), nomatch = NULL]
eaoa <- eaoa[is.finite(diff)]

# Stratum mean difference per replicate (what the forest plot shows)
eaoa_means <- eaoa[, .(value = mean(diff), n = .N),
                   by = .(proc_tag, strata_var, stratum, is_full, replicate)]

# n A+ per stratum in the full-sample fit (should match figure labels)
eaoa_n <- eaoa_means[is_full == TRUE, .(proc = procs[proc_tag], strata_var,
                                        stratum, n_apos = n)]

eaoa_per_method <- per_method_summary(eaoa_means, c("strata_var", "stratum"))
eaoa_cmp        <- compare_methods(eaoa_means, by = c("strata_var", "stratum"))

sfx <- paste0(if (apos_mode == "all_methods") "_apos_all_methods" else "",
              if (paired_replicates) "_paired" else "")
fwrite(eaoa_n,          file.path(out_dir, paste0("eaoa_n_apos", sfx, ".csv")))
fwrite(eaoa_per_method, file.path(out_dir, paste0("eaoa_per_method", sfx, ".csv")))
fwrite(eaoa_cmp,        file.path(out_dir, paste0("eaoa_between_method", sfx, ".csv")))

cat("\n=== EAOA: per-method stratified - pooled (check vs forest plot) ===\n")
print(eaoa_per_method[, .(proc, strata_var, stratum,
                          estimate = round(estimate, 2),
                          lwr = round(lwr, 2), upr = round(upr, 2), n_rep)])

cat("\n=== EAOA: between-method contrasts ===\n")
print(eaoa_cmp[, .(strata_var, stratum, comparison, contrast,
                   estimate = round(estimate, 2), lwr = round(lwr, 2),
                   upr = round(upr, 2), p_boot = signif(p_boot, 2),
                   p_holm = signif(p_holm, 2), ci_excludes_zero)])

# Forest plot of the contrasts
p_eaoa <- ggplot(eaoa_cmp,
                 aes(estimate, paste(stratum, "|", comparison))) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_errorbar(aes(xmin = lwr, xmax = upr), width = 0.2, orientation = "y") +
  geom_point(aes(shape = ci_excludes_zero), size = 2.5) +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16),
                     name = "95% CI excludes 0") +
  facet_grid(strata_var ~ contrast, scales = "free",
             labeller = labeller(contrast = c(
               signed   = "Signed: D(study) - D(TEMPOS)",
               absolute = "Absolute: |D(study)| - |D(TEMPOS)|"))) +
  labs(x = "Between-method contrast in stratified - pooled EAOA (years)",
       y = NULL) +
  theme_bw()
ggsave(file.path(out_dir, paste0("eaoa_between_method", sfx, ".png")),
       p_eaoa, width = 11, height = 6, dpi = 300)

# -----------------------------------------------------------------------------
# 2. TRAJECTORIES  (time-from-threshold difference on the CL grid)
# -----------------------------------------------------------------------------
# Curves are interpolated (val -> adtime) onto grid_cl. Grid points outside a
# curve's modelled CL range are set to NA for that replicate (no
# extrapolation); n_rep_ref / n_rep_comp in the output show how many
# replicates contributed at each point.
if (run_trajectory) {

  interp_grid <- function(val, adtime) {
    ok <- is.finite(val) & is.finite(adtime)
    if (sum(ok) < 2) return(rep(NA_real_, length(grid_cl)))
    approx(val[ok], adtime[ok], xout = grid_cl, ties = mean, rule = 1)$y
  }

  read_curves <- function(tag, sv) {
    fb <- file.path(base_dir, stem(tag, sv, "paired_boot_tsila"))
    fs <- file.path(base_dir, stem(tag, sv, "single_tsila"))
    if (!file.exists(fb) || !file.exists(fs)) {
      warning("Missing tsila file(s) for ", tag, " | ", sv); return(NULL)
    }
    b <- fread(fb, select = c("bootstrap", "model", "val", "adtime"))
    s <- fread(fs, select = c("model", "val", "adtime"))
    tsila <- rbind(
      s[, .(is_full = TRUE,  replicate = 0L, model = as.character(model), val, adtime)],
      b[, .(is_full = FALSE, replicate = as.integer(bootstrap),
            model = as.character(model), val, adtime)]
    )
    curves <- tsila[, .(grid_cl = grid_cl, t = interp_grid(val, adtime)),
                    by = .(is_full, replicate, model)]
    pooled <- curves[model == "pooled", .(is_full, replicate, grid_cl, t_pooled = t)]
    strat  <- curves[model != "pooled"]
    d <- strat[pooled, on = .(is_full, replicate, grid_cl), nomatch = NULL]
    d[, .(proc_tag = tag, strata_var = sv, stratum = model, is_full,
          replicate, grid_cl, value = t - t_pooled)]
  }

  traj <- rbindlist(lapply(names(procs), function(tag)
    rbindlist(lapply(strata_vars, function(sv) read_curves(tag, sv)))))

  traj_per_method <- per_method_summary(traj, c("strata_var", "stratum", "grid_cl"))
  traj_cmp        <- compare_methods(traj, by = c("strata_var", "stratum", "grid_cl"))

  fwrite(traj_per_method, file.path(out_dir, paste0("trajectory_per_method", sfx, ".csv")))
  fwrite(traj_cmp,        file.path(out_dir, paste0("trajectory_between_method", sfx, ".csv")))

  p_traj <- ggplot(traj_cmp[contrast == "signed"],
                   aes(grid_cl, estimate, colour = comparison, fill = comparison)) +
    geom_hline(yintercept = 0, linetype = 2) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.2, colour = NA) +
    geom_line() +
    facet_grid(strata_var ~ stratum) +
    labs(x = "Centiloid", y = "D(study) - D(TEMPOS), years from threshold",
         title = "Between-method contrast in stratified - pooled time difference (pointwise 95% CI)") +
    theme_bw() + theme(legend.position = "bottom")
  ggsave(file.path(out_dir, paste0("trajectory_between_method", sfx, ".png")),
         p_traj, width = 12, height = 7, dpi = 300)
}

cat("\nOutputs written to:", out_dir, "\n")
