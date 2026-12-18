# =============================================================================
# Trajectories of participants scanned with two tracers: are the Centiloid
# trajectories from the two tracers continuous or disjointed?   (R2.4 follow-up)
#
# Data: tracer_series rows of crosstracer_sila_input.csv (every scan of each
# tracer, including the OASIS FBP scans acquired within 6 months of a PiB scan),
# TEMPOS-COMP.
#
# Figures
#   traj_01_cl_by_age.png         CL vs age, one line per participant through all
#                                 scans in age order; dashed black segments mark a
#                                 switch of tracer. Faceted by tracer pair.
#   traj_02_cl_by_amyloid_time.png
#                                 CL vs amyloid time with the pooled curve. ONE time
#                                 shift per participant from SILA_estimate with
#                                 align_event = 'all' on all scans of BOTH tracers
#                                 (sila_align_joint_crosstracer.m; run it first), so
#                                 a tracer offset shows up as one tracer's scans
#                                 lying above the curve and the other's below.
#                                 (Aligning each tracer to its own EAOA would put
#                                 both on the curve and hide any discontinuity.)
#                                 Participants with at least one scan >= 20 CL only:
#                                 for A- participants the curve is flat and the
#                                 shift is not determined.
#   traj_03_individual_pN.png     One panel per participant (CL vs age, both tracers,
#                                 the jointly fitted pooled curve), same participants
#                                 as traj_02.
#   traj_residuals_by_tracer.csv  Per participant: mean residual (observed CL - curve
#                                 CL at the fitted time) for each tracer, and the
#                                 difference (less common - more common tracer).
#
# Participants: two tracers and >= MIN_SCANS_TOTAL scans in total. Set
# REQUIRE_LONG_BOTH = TRUE to keep only those with >= 2 scans on BOTH tracers
# (the align_event = 'all' subset). No NAV4694 participant had repeat NAV4694
# scans, so NAV4694 + PiB appears only with REQUIRE_LONG_BOTH = FALSE.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ---- 0. Settings -------------------------------------------------------------
root_dir  <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper"
data_dir  <- file.path(root_dir, "data")
traj_file <- file.path(root_dir, "output", "final_full_pooled_models", "wcwm_final_pooled_single_tsila.csv")
joint_file <- file.path(root_dir, "output", "final_full_pooled_models", "crosstracer",
                        "wcwm_crosstracer_joint_all_scans.csv")   # from sila_align_joint_crosstracer.m
out_dir   <- file.path(root_dir, "output", "dual_tracer", "trajectories")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

PROC              <- "TEMPOS-COMP"
cl_pos            <- 20
MIN_SCANS_TOTAL   <- 3       # scans across both tracers
REQUIRE_LONG_BOTH <- FALSE   # TRUE: >= 2 scans on each tracer
PANELS_PER_PAGE   <- 30
N_PIB_FBP_PANELS  <- 7       # PiB + FBP split at random into this many panels;
                             # 7 + FBB + FBP + NAV4694 + PiB fills a 3 x 3 grid
                             # (4 gives a 2 x 3 grid)
GRID_NCOL         <- 3

tracer_cols <- c(FBB = "#E69F00", FBP = "#56B4E9", NAV4694 = "#CC79A7", PiB = "#009E73")
rarity      <- c(NAV4694 = 1, FBB = 2, PiB = 3, FBP = 4)   # tracer-selection order
pair_levels <- c("PiB + FBP", "FBB + FBP", "NAV4694 + PiB")

save_plot <- function(p, name, w, h)
  ggsave(file.path(out_dir, name), p, width = w, height = h, dpi = 300, bg = "white")
theme_traj <- function(base = 14)
  theme_bw(base_size = base) +
  theme(axis.text = element_text(colour = "black"), legend.position = "bottom",
        strip.text = element_text(face = "bold"))

# ---- 1. Scans ------------------------------------------------------------------
sc <- read.csv(file.path(data_dir, "crosstracer_sila_input.csv"), stringsAsFactors = FALSE) %>%
  filter(set == "tracer_series", proc == PROC) %>%
  select(participant_id, cohort, tracer, age = pet_age, cl, source) %>%
  distinct()

ppt <- sc %>%
  group_by(participant_id) %>%
  summarise(cohort   = first(cohort),
            tracers  = list(sort(unique(tracer))),
            n_total  = n(),
            n_min_tr = min(table(tracer)),
            max_cl   = max(cl), .groups = "drop") %>%
  mutate(pair = vapply(tracers, function(tr) {
           tr <- tr[order(rarity[tr])]                     # less common first
           paste(tr[1], "+", tr[2]) }, character(1)),
         pair = factor(pair, levels = pair_levels)) %>%
  select(-tracers)

keep <- ppt %>%
  filter(n_total >= MIN_SCANS_TOTAL, !REQUIRE_LONG_BOTH | n_min_tr >= 2)
cat("Participants kept (", MIN_SCANS_TOTAL, "+ scans", if (REQUIRE_LONG_BOTH) ", >= 2 on each tracer", "):\n", sep = "")
print(keep %>% count(pair, cohort, any_apos = max_cl >= cl_pos))

# Panels: PiB + FBP split at random (same split in traj_01 and traj_02); the
# other tracer pairs one panel each
set.seed(11)
panels <- keep %>%
  select(participant_id, pair) %>%
  group_by(pair) %>%
  mutate(grp = if (first(pair) == "PiB + FBP") sample(rep_len(seq_len(N_PIB_FBP_PANELS), n())) else 1L) %>%
  ungroup() %>%
  mutate(panel = ifelse(pair == "PiB + FBP",
                        sprintf("PiB + FBP, random group %d", grp), as.character(pair)))
panel_levels <- c(sprintf("PiB + FBP, random group %d", seq_len(N_PIB_FBP_PANELS)),
                  "FBB + FBP", "NAV4694 + PiB")

sc <- sc %>% inner_join(keep %>% select(participant_id, pair, n_min_tr, max_cl), by = "participant_id") %>%
  left_join(panels %>% select(participant_id, panel), by = "participant_id") %>%
  arrange(participant_id, age)

# Facet label with the number of participants plotted in that panel
add_panel_lab <- function(d, ref) {
  lab <- ref %>% group_by(panel) %>% summarise(n = n_distinct(participant_id), .groups = "drop") %>%
    mutate(panel = factor(panel, levels = panel_levels)) %>% arrange(panel) %>%
    mutate(panel_lab = sprintf("%s (n = %d)", panel, n),
           panel_lab = factor(panel_lab, levels = panel_lab)) %>%
    mutate(panel = as.character(panel)) %>% select(panel, panel_lab)
  d %>% left_join(lab, by = "panel")
}

# ---- 2. Plot 1: CL by age -------------------------------------------------------
seg <- sc %>%
  group_by(participant_id) %>%
  mutate(age2 = lead(age), cl2 = lead(cl), tracer2 = lead(tracer)) %>%
  ungroup() %>%
  filter(!is.na(age2)) %>%
  mutate(seg = ifelse(tracer == tracer2, "Same tracer", "Tracer switch"))
seg  <- add_panel_lab(seg, sc)
sc_p <- add_panel_lab(sc, sc)

p1 <- ggplot() +
  geom_hline(yintercept = cl_pos, linetype = "dotted", colour = "grey50") +
  geom_segment(data = seg %>% filter(seg == "Same tracer"),
               aes(x = age, y = cl, xend = age2, yend = cl2), colour = "grey65", linewidth = 0.4) +
  geom_segment(data = seg %>% filter(seg == "Tracer switch"),
               aes(x = age, y = cl, xend = age2, yend = cl2), colour = "black",
               linetype = "dashed", linewidth = 0.4) +
  geom_point(data = sc_p, aes(age, cl, colour = tracer), size = 1.6, alpha = 0.85) +
  scale_colour_manual(values = tracer_cols, name = "Tracer") +
  facet_wrap(~ panel_lab, ncol = GRID_NCOL) +
  labs(x = "Age at scan (years)", y = "Centiloid (TEMPOS-COMP)",
       title = "Centiloid by age in participants scanned with two tracers",
       subtitle = "Grey: consecutive scans with the same tracer; black dashed: consecutive scans with different tracers") +
  theme_traj()
n_rows <- ceiling(nlevels(droplevels(sc_p$panel_lab)) / GRID_NCOL)
save_plot(p1, "traj_01_cl_by_age.png", w = 15, h = 2 + 4.2 * n_rows)

# ---- 3. Joint SILA alignment (align_event = 'all' on both tracers) ------------
# The pooled curve is used here only to DRAW it and to compute residuals; the
# alignment itself comes from SILA_estimate.
traj <- read.csv(traj_file) %>% select(adtime, val) %>% arrange(adtime)
t_end <- max(traj$adtime); v_end <- traj$val[which.max(traj$adtime)]
sl    <- unname(coef(lm(val ~ adtime, data = traj %>% filter(adtime >= 0)))[2])
# Curve with a linear extension above its top (slope of the suprathreshold
# part, as SILA's extrapolation) and clamped below its bottom
curve_cl <- function(t) {
  out <- approx(traj$adtime, traj$val, xout = pmin(t, t_end), rule = 2)$y
  ifelse(t > t_end, v_end + sl * (t - t_end), out)
}

joint <- read.csv(joint_file, stringsAsFactors = FALSE)
stopifnot(all(c("participant_id", "tracer", "age", "val", "estaget0", "estdtt0") %in% names(joint)))
joint <- joint %>%
  mutate(participant_id = as.character(participant_id)) %>%
  select(participant_id, tracer, age, cl = val, eaoa_joint = estaget0, t_amy = estdtt0,
         any_of(c("estval", "truncated")))

# Join on rounded age and CL (values pass through MATLAB, so avoid exact float matching)
fit_set <- sc %>%
  filter(max_cl >= cl_pos) %>%
  mutate(participant_id = as.character(participant_id),
         age_r = round(age, 4), cl_r = round(cl, 4)) %>%
  inner_join(joint %>% mutate(age_r = round(age, 4), cl_r = round(cl, 4)) %>% select(-age, -cl),
             by = c("participant_id", "tracer", "age_r", "cl_r")) %>%
  select(-age_r, -cl_r)
cat("\nScans matched to the joint SILA output:", nrow(fit_set), "of",
    sum(sc$max_cl >= cl_pos), "(participants with a scan >= 20 CL)\n")
fit_set <- fit_set %>% mutate(cl_fit = curve_cl(t_amy), resid = cl - cl_fit)
if ("estval" %in% names(fit_set))
  cat("Check: max |SILA estval - curve value at estdtt0| =",
      signif(max(abs(fit_set$estval - fit_set$cl_fit), na.rm = TRUE), 3), "CL\n")

# Per participant: mean residual for each tracer, and the difference
res_tr <- fit_set %>%
  group_by(participant_id, pair, cohort, tracer) %>%
  summarise(n = n(), mean_resid = mean(resid), mean_cl = mean(cl), .groups = "drop") %>%
  mutate(role = ifelse(rarity[tracer] == ave(rarity[tracer], participant_id, FUN = min), "less", "more")) %>%
  pivot_wider(id_cols = c(participant_id, pair, cohort),
              names_from = role, values_from = c(tracer, n, mean_resid, mean_cl)) %>%
  mutate(resid_diff = mean_resid_less - mean_resid_more)
write.csv(res_tr, file.path(out_dir, "traj_residuals_by_tracer.csv"), row.names = FALSE)
cat("\nMean residual from the jointly fitted pooled curve, less common - more common tracer (CL):\n")
print(res_tr %>% group_by(pair) %>%
        summarise(n = n(), median = median(resid_diff), q25 = quantile(resid_diff, 0.25),
                  q75 = quantile(resid_diff, 0.75), mean = mean(resid_diff), .groups = "drop"),
      digits = 3)

# ---- 4. Plot 2: CL by amyloid time ------------------------------------------------
seg_t <- fit_set %>%
  arrange(participant_id, age) %>%
  group_by(participant_id) %>%
  mutate(t2 = lead(t_amy), cl2 = lead(cl), tracer2 = lead(tracer)) %>%
  ungroup() %>% filter(!is.na(t2)) %>%
  mutate(seg = ifelse(tracer == tracer2, "Same tracer", "Tracer switch"))
seg_t  <- add_panel_lab(seg_t, fit_set)
fit_p  <- add_panel_lab(fit_set, fit_set)
t_rng <- range(fit_set$t_amy)
curve_df <- tibble(t = seq(t_rng[1] - 1, t_rng[2] + 1, by = 0.1)) %>% mutate(cl = curve_cl(t))

p2 <- ggplot() +
  geom_hline(yintercept = cl_pos, linetype = "dotted", colour = "grey50") +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey50") +
  geom_line(data = curve_df, aes(t, cl), colour = "black", linewidth = 1) +
  geom_segment(data = seg_t %>% filter(seg == "Same tracer"),
               aes(x = t_amy, y = cl, xend = t2, yend = cl2), colour = "grey65", linewidth = 0.4) +
  geom_segment(data = seg_t %>% filter(seg == "Tracer switch"),
               aes(x = t_amy, y = cl, xend = t2, yend = cl2), colour = "grey20",
               linetype = "dashed", linewidth = 0.4) +
  geom_point(data = fit_p, aes(t_amy, cl, colour = tracer), size = 1.6, alpha = 0.85) +
  scale_colour_manual(values = tracer_cols, name = "Tracer") +
  facet_wrap(~ panel_lab, ncol = GRID_NCOL) +
  labs(x = "Amyloid time (years from 20 CL; one shift per participant fitted to all scans of both tracers)",
       y = "Centiloid (TEMPOS-COMP)",
       title = "Centiloid by amyloid time, participants with at least one scan >= 20 CL",
       subtitle = "Black: pooled TEMPOS-COMP trajectory. A tracer offset appears as one tracer's scans above the curve and the other's below.") +
  theme_traj()
n_rows <- ceiling(nlevels(droplevels(fit_p$panel_lab)) / GRID_NCOL)
save_plot(p2, "traj_02_cl_by_amyloid_time.png", w = 15, h = 2 + 4.2 * n_rows)

# ---- 5. Plot 3: one panel per participant ------------------------------------------
ids <- fit_set %>% distinct(participant_id, pair, cohort) %>%
  left_join(res_tr %>% select(participant_id, resid_diff), by = "participant_id") %>%
  arrange(pair, resid_diff) %>%
  mutate(lab = sprintf("%s | %s\nresid diff %.1f CL", pair, cohort, resid_diff),
         lab = factor(lab, levels = unique(lab)),
         page = (row_number() - 1) %/% PANELS_PER_PAGE + 1)
ind <- fit_set %>% left_join(ids %>% select(participant_id, lab, page), by = "participant_id")
rng_i <- ind %>%
  group_by(participant_id, lab, page, eaoa_joint) %>%
  summarise(a0 = min(age) - 1, a1 = max(age) + 1, .groups = "drop")
ind_curve <- bind_rows(lapply(seq_len(nrow(rng_i)), function(i) {
  a <- seq(rng_i$a0[i], rng_i$a1[i], by = 0.1)
  tibble(participant_id = rng_i$participant_id[i], lab = rng_i$lab[i], page = rng_i$page[i],
         age = a, cl = curve_cl(a - rng_i$eaoa_joint[i]))
}))

for (pg in sort(unique(ids$page))) {
  p3 <- ggplot(ind %>% filter(page == pg), aes(age, cl)) +
    geom_hline(yintercept = cl_pos, linetype = "dotted", colour = "grey60") +
    geom_line(data = ind_curve %>% filter(page == pg), colour = "black", linewidth = 0.6) +
    geom_line(aes(group = tracer, colour = tracer), linewidth = 0.5) +
    geom_point(aes(colour = tracer), size = 1.8) +
    scale_colour_manual(values = tracer_cols, name = "Tracer") +
    facet_wrap(~ lab, ncol = 6, scales = "free") +
    labs(x = "Age at scan (years)", y = "Centiloid (TEMPOS-COMP)",
         title = sprintf("Individual participants (page %d): pooled curve fitted jointly to both tracers", pg),
         subtitle = "resid diff = mean residual of the less common minus the more common tracer (CL); ordered within tracer pair") +
    theme_traj(base = 11) +
    theme(strip.text = element_text(size = 8))
  save_plot(p3, sprintf("traj_03_individual_p%d.png", pg), w = 16, h = 13)
}

cat("\nOutputs written to ", out_dir, "\n", sep = "")
