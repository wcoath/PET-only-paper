# =============================================================================
# Dual-tracer participants: reconciliation + exploratory plots
# Reviewer points R1.1 / R2.4 (within-person tracer comparison)
#
# What this script does
#   1. Loads the SAME TEMPOS-COMP file as the demographics table, but WITHOUT
#      the drop_flag == 0 filter, so the alternate-tracer scans are visible.
#   2. Reconciles counts: scans vs participants, by cohort x tracer combination,
#      drop_flag and flag_age, and checks drop_flag against a tracer mix derived
#      directly from the data.
#   3. (Optional) Rebuilds the Aim 2 "processing comparison" subset (scans with
#      matched study-specific CLs) to check the manuscript's 181 OASIS
#      FBP+PiB / 8 ADNI FBB+FBP participants. Set `ss_proc` below.
#   4. Per-participant tables: which tracer was kept, n scans per tracer,
#      A+ status per tracer, gap between tracers -> sizes for the EAOA analysis.
#   5. Plots: scan timelines, CL trajectories, gap between tracers,
#      within-person slopes.
#   6. Short-interval scans removed upstream (needs an export from the QC
#      script): FBP vs PiB head-to-head agreement within 6 months, with
#      same-tracer repeats as a test-retest reference.
#
# Exploratory only: EAOA estimation (SILA) is a later step.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ---- 0. Settings -------------------------------------------------------------
root_dir <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper"
data_dir <- file.path(root_dir, "data")
out_dir  <- file.path(root_dir, "output", "dual_tracer")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

pet_file <- file.path(data_dir, "MR-free_suvr_cl_combined_full_adjustment_finalfull_demog.csv")

cl_pos          <- 20    # A+ threshold (Centiloid)
short_gap_years <- 0.5   # "near-simultaneous" cross-tracer pair (6 months)

# Label of the study-specific (MR-guided) rows in `proc`, if they are in this
# file. Run section 1, look at the printed table(raw$proc), then set it, e.g.
# ss_proc <- "study-specific". Leave NA to skip section 3.
ss_proc <- NA_character_

tracer_cols <- c(FBB = "#E69F00", FBP = "#56B4E9", NAV4694 = "#CC79A7", PiB = "#009E73")

save_plot <- function(p, name, w = 9, h = 6) {
  ggsave(file.path(out_dir, name), p, width = w, height = h, dpi = 300, bg = "white")
}
save_csv <- function(x, name) write.csv(x, file.path(out_dir, name), row.names = FALSE)

# ---- 1. Load (no drop_flag filter) -------------------------------------------
raw <- read.csv(pet_file, stringsAsFactors = FALSE)

cat("\n== proc values in file ==\n")
print(table(raw$proc, useNA = "ifany"))

needed <- c("participant_id", "pet_age", "cl", "cohort", "tracer", "proc",
            "drop_flag", "flag_age", "tracer_combo")
miss <- setdiff(needed, names(raw))
if (length(miss) > 0) stop("Missing columns: ", paste(miss, collapse = ", "))

pet <- raw %>%
  filter(proc == "TEMPOS-COMP") %>%
  select(all_of(needed)) %>%
  mutate(
    dropped      = drop_flag %in% 1,
    flag_age     = ifelse(is.na(flag_age) | flag_age == "", NA_character_, flag_age),
    tracer_combo = ifelse(is.na(tracer_combo) | tracer_combo == "", NA_character_, tracer_combo)
  ) %>%
  arrange(participant_id, pet_age)

cat(sprintf("\nTEMPOS-COMP rows: %d scans, %d participants  (manuscript full dataset: 7,058 scans / 3,588 participants)\n",
            nrow(pet), n_distinct(pet$participant_id)))
cat(sprintf("drop_flag == 0:   %d scans, %d participants\n",
            sum(!pet$dropped), n_distinct(pet$participant_id[!pet$dropped])))
cat(sprintf("drop_flag == 1:   %d scans, %d participants\n",
            sum(pet$dropped), n_distinct(pet$participant_id[pet$dropped])))

cat("\n== drop_flag x flag_age (scans) ==\n")
print(table(drop_flag = pet$drop_flag, flag_age = pet$flag_age, useNA = "ifany"))

# Basic integrity checks
dup_scans <- pet %>% count(participant_id, pet_age, tracer) %>% filter(n > 1)
same_age_two_tracers <- pet %>% distinct(participant_id, pet_age, tracer) %>%
  count(participant_id, pet_age) %>% filter(n > 1)
multi_cohort <- pet %>% distinct(participant_id, cohort) %>% count(participant_id) %>% filter(n > 1)
cat(sprintf("\nDuplicate participant/age/tracer rows: %d | same age, two tracers: %d | participants in >1 cohort: %d\n",
            nrow(dup_scans), nrow(same_age_two_tracers), nrow(multi_cohort)))

# ---- 2. Participant-level tracer mix, derived from the data ------------------
ptr <- pet %>%
  group_by(participant_id, cohort) %>%
  summarise(
    n_scans       = n(),
    n_tracers     = n_distinct(tracer),
    combo         = paste(sort(unique(tracer)), collapse = "-"),
    combo_file    = if (all(is.na(tracer_combo))) NA_character_ else tracer_combo[!is.na(tracer_combo)][1],
    n_dropped     = sum(dropped),
    n_drop_lt6m   = sum(dropped & flag_age %in% "<6 month interval"),
    n_drop_gt6m   = sum(dropped & flag_age %in% ">6 month interval"),
    .groups = "drop"
  )

cat("\n== Consistency: derived multi-tracer status vs drop_flag (participants) ==\n")
print(ptr %>% count(cohort, multi_tracer = n_tracers > 1, any_dropped = n_dropped > 0))
cat("Expect: multi_tracer TRUE <-> any_dropped TRUE. Anything else is worth a look.\n")

mismatch_combo <- ptr %>% filter(n_tracers > 1, !is.na(combo_file), combo != combo_file)
cat(sprintf("Participants whose tracer_combo column differs from the derived combo: %d\n", nrow(mismatch_combo)))
cat(sprintf("Participants with >2 tracers: %d\n", sum(ptr$n_tracers > 2)))

dual_ids  <- ptr$participant_id[ptr$n_tracers > 1]
dual2_ids <- ptr$participant_id[ptr$n_tracers == 2]

# ---- 2b. Reconciliation table: participants AND scans ------------------------
recon <- ptr %>%
  filter(n_tracers > 1) %>%
  group_by(cohort, combo) %>%
  summarise(
    participants              = n(),
    scans_total               = sum(n_scans),
    scans_dropped             = sum(n_dropped),
    scans_dropped_lt6m        = sum(n_drop_lt6m),
    scans_dropped_gt6m        = sum(n_drop_gt6m),
    participants_any_lt6m     = sum(n_drop_lt6m > 0),
    participants_only_lt6m    = sum(n_drop_lt6m > 0 & n_drop_gt6m == 0),
    .groups = "drop"
  ) %>%
  arrange(cohort, desc(participants))

cat("\n== Dual-tracer reconciliation (full TEMPOS-COMP dataset) ==\n")
print(as.data.frame(recon))
cat("Note: 181 in the manuscript is PARTICIPANTS in the Aim 2 matched subset; 424 is SCANS in the full dataset.\n")
save_csv(recon, "recon_by_cohort_combo.csv")

drop_by_tracer <- pet %>% filter(dropped) %>% count(cohort, tracer, flag_age, name = "scans_dropped")
cat("\n== Dropped scans by cohort x tracer x flag_age ==\n")
print(as.data.frame(drop_by_tracer))
cat("Manuscript (Aim 2 subset only): 5 FBB, 13 PiB, 178 FBP scans dropped (196 total).\n")
save_csv(drop_by_tracer, "dropped_scans_by_tracer.csv")

# ---- 3. (Optional) Rebuild Aim 2 matched subset ------------------------------
if (!is.na(ss_proc)) {
  ss_keys <- raw %>%
    filter(proc == ss_proc) %>%
    transmute(participant_id, age_key = round(pet_age, 2)) %>%
    distinct()
  pet_ss <- pet %>%
    mutate(age_key = round(pet_age, 2)) %>%
    semi_join(ss_keys, by = c("participant_id", "age_key"))

  cat(sprintf("\n== Matched subset: %d scans, %d participants (manuscript: 5,163 scans before tracer selection) ==\n",
              nrow(pet_ss), n_distinct(pet_ss$participant_id)))

  ss_dual <- pet_ss %>%
    group_by(participant_id, cohort) %>%
    summarise(combo = paste(sort(unique(tracer)), collapse = "-"),
              n_tr  = n_distinct(tracer), .groups = "drop") %>%
    filter(n_tr > 1) %>%
    count(cohort, combo, name = "participants")
  cat("Dual-tracer participants within the matched subset (manuscript: OASIS FBP-PiB 181, ADNI FBB-FBP 8):\n")
  print(as.data.frame(ss_dual))
  save_csv(ss_dual, "matched_subset_dual_tracer.csv")

  # Dual-tracer participants in the full data who drop out of the matched subset
  extra <- ptr %>%
    filter(n_tracers > 1) %>%
    mutate(in_matched_dual = participant_id %in%
             (pet_ss %>% group_by(participant_id) %>% filter(n_distinct(tracer) > 1) %>% pull(participant_id))) %>%
    count(cohort, combo, in_matched_dual)
  cat("\nFull-data dual-tracer participants, split by whether they are also dual-tracer in the matched subset:\n")
  print(as.data.frame(extra))
  # If age rounding fails to match, try a different rounding or a scan ID column.
}

# ---- 4. Per participant x tracer ---------------------------------------------
pt_tr <- pet %>%
  filter(participant_id %in% dual_ids) %>%
  group_by(participant_id, cohort, tracer) %>%
  summarise(
    n_scans   = n_distinct(pet_age),
    first_age = min(pet_age),
    last_age  = max(pet_age),
    first_cl  = cl[which.min(pet_age)],
    last_cl   = cl[which.max(pet_age)],
    apos_last = cl[which.max(pet_age)] >= cl_pos,
    apos_any  = any(cl >= cl_pos),
    n_kept    = sum(!dropped),
    n_drop    = sum(dropped),
    .groups = "drop"
  ) %>%
  mutate(role = case_when(n_kept > 0 & n_drop == 0 ~ "retained",
                          n_kept == 0 & n_drop > 0 ~ "dropped",
                          TRUE                     ~ "mixed"))

cat("\n== Tracer role within participant (expect no 'mixed') ==\n")
print(pt_tr %>% count(cohort, tracer, role))

# Clean 2-tracer participants: exactly one retained and one dropped tracer
clean_ids <- pt_tr %>%
  filter(participant_id %in% dual2_ids) %>%
  group_by(participant_id) %>%
  filter(sum(role == "retained") == 1, sum(role == "dropped") == 1) %>%
  pull(participant_id) %>% unique()
cat(sprintf("Clean 2-tracer participants (one retained, one dropped tracer): %d of %d\n",
            length(clean_ids), length(dual2_ids)))

pw <- pt_tr %>%
  filter(participant_id %in% clean_ids) %>%
  select(participant_id, cohort, role, tracer, n_scans, first_age, last_age,
         last_cl, apos_last, apos_any) %>%
  pivot_wider(names_from = role,
              values_from = c(tracer, n_scans, first_age, last_age, last_cl, apos_last, apos_any)) %>%
  left_join(ptr %>% select(participant_id, combo, n_drop_lt6m, n_drop_gt6m), by = "participant_id") %>%
  mutate(
    long_retained = n_scans_retained >= 2,
    long_dropped  = n_scans_dropped  >= 2,
    order         = ifelse(first_age_retained <= first_age_dropped,
                           "retained tracer first", "dropped tracer first")
  )
save_csv(pw, "dual_tracer_participants_wide.csv")

# Empirical selection rule: which tracer was kept, given longitudinal status?
rule_tab <- pw %>%
  count(cohort, combo, tracer_retained, long_retained, long_dropped, order, name = "participants") %>%
  arrange(cohort, combo, desc(participants))
cat("\n== Empirical tracer-selection rule ==\n")
print(as.data.frame(rule_tab))
cat("Methods 2.3.3: if only one tracer is longitudinal, keep it; otherwise keep the rarest tracer\n",
    "(FBB > PiB > FBP). Check: neither-longitudinal rows and NAV4694 (Aim 3 only) follow the same order?\n")
save_csv(rule_tab, "selection_rule_check.csv")

# Tracer rarity in the whole sample (before tracer selection) -> priority order
tracer_rarity <- pet %>%
  group_by(tracer) %>%
  summarise(scans = n(), participants = n_distinct(participant_id), .groups = "drop") %>%
  arrange(participants)
cat("\n== Tracer representation, full dataset before tracer selection (rarest first) ==\n")
print(as.data.frame(tracer_rarity))

# ---- 4b. Gap between tracers; check what flag_age means ----------------------
dropped_gap <- pet %>%
  filter(dropped) %>%
  select(participant_id, cohort, tracer_d = tracer, age_d = pet_age, flag_age) %>%
  inner_join(pet %>% filter(!dropped) %>% select(participant_id, tracer_k = tracer, age_k = pet_age),
             by = "participant_id", relationship = "many-to-many") %>%
  mutate(gap_years = age_d - age_k) %>%
  group_by(participant_id, tracer_d, age_d) %>%
  slice_min(abs(gap_years), n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(derived_lt6m = abs(gap_years) < short_gap_years)

cat("\n== flag_age vs derived 'dropped scan within 6 months of a retained-tracer scan' ==\n")
print(table(flag_age = dropped_gap$flag_age, derived_lt6m = dropped_gap$derived_lt6m, useNA = "ifany"))
cat("If these agree, flag_age = distance from the dropped scan to the nearest kept scan.\n")

# ---- 4c. Sizing table for the EAOA comparison --------------------------------
# Closest cross-tracer pair per participant (orientation: tracer_1 < tracer_2 alphabetically)
xs <- pet %>% filter(participant_id %in% dual2_ids) %>%
  select(participant_id, cohort, tracer, pet_age, cl, dropped)
pairs <- inner_join(xs, xs, by = c("participant_id", "cohort"),
                    suffix = c("_1", "_2"), relationship = "many-to-many") %>%
  filter(tracer_1 < tracer_2) %>%
  mutate(combo = paste(tracer_1, tracer_2, sep = "-"),
         gap_years = pet_age_2 - pet_age_1)
closest_pair <- pairs %>%
  group_by(participant_id) %>%
  slice_min(abs(gap_years), n = 1, with_ties = FALSE) %>%
  ungroup()
# (No cross-tracer pairs < 6 months remain in the analysis file: they were
#  removed upstream. See section 6.)

per_tr_status <- pt_tr %>%
  filter(participant_id %in% dual2_ids) %>%
  group_by(participant_id) %>%
  summarise(
    both_long      = all(n_scans >= 2),
    apos_last_both = all(apos_last),
    apos_last_none = !any(apos_last),
    apos_any_both  = all(apos_any),
    .groups = "drop"
  )

sizing <- ptr %>%
  filter(n_tracers == 2) %>%
  select(participant_id, cohort, combo) %>%
  left_join(per_tr_status, by = "participant_id") %>%
  group_by(cohort, combo) %>%
  summarise(
    participants                  = n(),
    longitudinal_both_tracers     = sum(both_long, na.rm = TRUE),
    Apos_last_scan_both           = sum(apos_last_both, na.rm = TRUE),
    Aneg_last_scan_both           = sum(apos_last_none, na.rm = TRUE),
    discordant_last_scan          = sum(!apos_last_both & !apos_last_none, na.rm = TRUE),
    Apos_any_scan_both            = sum(apos_any_both, na.rm = TRUE),
    Apos_both_and_long_both       = sum(apos_last_both & both_long, na.rm = TRUE),
    .groups = "drop"
  )
cat("\n== Sizing for within-person EAOA comparison ==\n")
print(as.data.frame(sizing))
cat("Discordant = A+ at last scan of one tracer but not the other (often just different ages).\n")
save_csv(sizing, "eaoa_sizing_by_cohort_combo.csv")

# ---- 5. Plots ----------------------------------------------------------------
dual_scans <- pet %>%
  filter(participant_id %in% dual_ids) %>%
  left_join(ptr %>% select(participant_id, combo), by = "participant_id") %>%
  mutate(panel  = paste(cohort, combo, sep = "\n"),
         status = ifelse(dropped, "dropped (drop_flag = 1)", "kept")) %>%
  group_by(participant_id) %>%
  mutate(t0 = pet_age - min(pet_age)) %>%
  ungroup()

# 5a. Scan timeline: one row per participant, years since first scan
ord <- dual_scans %>%
  group_by(participant_id, panel) %>%
  summarise(first_tr = tracer[which.min(pet_age)], span = max(t0), .groups = "drop") %>%
  arrange(panel, first_tr, span)
dual_scans$pid_f <- factor(dual_scans$participant_id, levels = ord$participant_id)

p_timeline <- ggplot(dual_scans, aes(t0, pid_f)) +
  geom_line(aes(group = participant_id), colour = "grey80", linewidth = 0.3) +
  geom_point(aes(colour = tracer, shape = status), size = 1.2) +
  scale_colour_manual(values = tracer_cols) +
  scale_shape_manual(values = c("kept" = 16, "dropped (drop_flag = 1)" = 1)) +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
  labs(x = "Years since first amyloid PET", y = NULL, colour = "Tracer", shape = NULL,
       title = "Scan sequence in multi-tracer participants") +
  theme_bw(base_size = 9) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid.major.y = element_blank(), strip.text.y = element_text(angle = 0),
        legend.position = "top")
save_plot(p_timeline, "01_scan_timeline.png", w = 8,
          h = max(6, 2 + 0.03 * length(dual_ids)))

# 5b. CL trajectories by tracer within person
p_traj <- ggplot(dual_scans, aes(pet_age, cl)) +
  geom_hline(yintercept = cl_pos, linetype = "dashed", colour = "grey50") +
  geom_line(aes(group = interaction(participant_id, tracer), colour = tracer),
            alpha = 0.5, linewidth = 0.4) +
  geom_point(aes(colour = tracer, shape = status), size = 1.2, alpha = 0.8) +
  scale_colour_manual(values = tracer_cols) +
  scale_shape_manual(values = c("kept" = 16, "dropped (drop_flag = 1)" = 1)) +
  facet_wrap(~ panel) +
  labs(x = "Age at PET (years)", y = "TEMPOS-COMP Centiloid", colour = "Tracer", shape = NULL,
       title = "Within-person CL trajectories, by tracer") +
  theme_bw(base_size = 10) + theme(legend.position = "top")
save_plot(p_traj, "02_cl_trajectories.png", w = 10, h = 7)

# 5c. Gap to nearest cross-tracer scan
p_gap <- ggplot(closest_pair, aes(abs(gap_years))) +
  geom_histogram(binwidth = 0.25, boundary = 0, fill = "grey60", colour = "white") +
  geom_vline(xintercept = short_gap_years, linetype = "dashed", colour = "red") +
  facet_wrap(~ paste(cohort, combo), scales = "free_y") +
  labs(x = "Years between closest scans of the two tracers", y = "Participants",
       title = "Interval between tracers within person (red = 6 months)") +
  theme_bw(base_size = 10)
save_plot(p_gap, "03_cross_tracer_gap.png", w = 9, h = 5)

# 5d. Within-person CL slopes per tracer (>= 2 scans on both tracers)
slopes <- pet %>%
  filter(participant_id %in% dual2_ids) %>%
  group_by(participant_id, cohort, tracer) %>%
  filter(n_distinct(pet_age) >= 2) %>%
  summarise(slope = unname(coef(lm(cl ~ pet_age))[2]),
            span  = max(pet_age) - min(pet_age),
            n     = n(), .groups = "drop")

slopes_w <- slopes %>%
  group_by(participant_id) %>%
  filter(n() == 2) %>%
  arrange(tracer, .by_group = TRUE) %>%
  mutate(pos = c("1", "2")) %>%
  ungroup() %>%
  pivot_wider(id_cols = c(participant_id, cohort), names_from = pos,
              values_from = c(tracer, slope, span, n)) %>%
  mutate(combo = paste(tracer_1, tracer_2, sep = "-"))

cat(sprintf("\nParticipants with >= 2 scans on BOTH tracers (slope comparison possible): %d\n",
            nrow(slopes_w)))
if (nrow(slopes_w) > 0) {
  print(slopes_w %>% count(cohort, combo))
  save_csv(slopes_w, "within_person_slopes.csv")
  p_slopes <- ggplot(slopes_w, aes(slope_1, slope_2)) +
    geom_abline(linetype = "dashed", colour = "grey40") +
    geom_point(aes(colour = cohort, size = pmin(span_1, span_2)), alpha = 0.7) +
    facet_wrap(~ combo) +
    scale_size_continuous(range = c(1, 4), name = "Shorter span (y)") +
    labs(x = "CL slope (CL/yr), first tracer", y = "CL slope (CL/yr), second tracer",
         title = "Within-person rate of CL change by tracer (exploratory, linear)") +
    theme_bw(base_size = 10)
  save_plot(p_slopes, "04_within_person_slopes.png", w = 8, h = 5)
}

# ---- 6. Short-interval scans removed upstream --------------------------------
# The QC script removed every non-PiB scan within 0.5 y of ANY other scan of the
# same participant (in_close_diff_pair & tracer != "PiB"), so near-simultaneous
# FBP/PiB pairs are not in the analysis file. Export them from that script,
# straight after test.retest.df is created:
#
#   write.csv(test.retest.df,
#             file.path(data_dir, "short_interval_scans_prefilter.csv"), row.names = FALSE)
#
# test.retest.df is long format: each scan appears once per proc (WC, WCWM).
tr_file   <- file.path(data_dir, "short_interval_scans_prefilter.csv")
comp_proc <- "WCWM"   # proc label assumed to correspond to TEMPOS-COMP: CHECK map_chk below

kappa2 <- function(a, b) {
  po <- mean(a == b); pe <- mean(a) * mean(b) + mean(!a) * mean(!b)
  if (pe == 1) NA_real_ else (po - pe) / (1 - pe)
}

if (!file.exists(tr_file)) {
  cat("\n[Section 6 skipped] Export test.retest.df to ", tr_file, " first.\n", sep = "")
} else {
  trr_all <- read.csv(tr_file, stringsAsFactors = FALSE)
  if (!"cohort" %in% names(trr_all)) {
    trr_all <- trr_all %>% left_join(pet %>% distinct(participant_id, cohort), by = "participant_id")
  }
  trr_all <- trr_all %>% select(participant_id, cohort, proc, tracer, pet_age, cl)

  cat("\n== Short-interval scans (in_close_diff_pair) by proc x cohort x tracer ==\n")
  print(trr_all %>% count(proc, cohort, tracer))

  # Which proc matches the analysis file? Kept PiB scans should be identical.
  map_chk <- trr_all %>%
    filter(tracer == "PiB") %>%
    mutate(age_key = round(pet_age, 3)) %>%
    inner_join(pet %>% transmute(participant_id, age_key = round(pet_age, 3), tracer, cl_comp = cl),
               by = c("participant_id", "age_key", "tracer")) %>%
    group_by(proc) %>%
    summarise(n_matched = n(),
              median_abs_diff = median(abs(cl - cl_comp)),
              max_abs_diff    = max(abs(cl - cl_comp)), .groups = "drop")
  cat("\n== proc mapping check: kept PiB scans vs TEMPOS-COMP in the analysis file ==\n")
  print(as.data.frame(map_chk))
  cat("The proc with ~0 difference is TEMPOS-COMP; set comp_proc to it.\n")

  # What the upstream filter removed (flowchart: 135 'short-interval follow-up')
  removed_up <- trr_all %>% filter(proc == comp_proc, tracer != "PiB") %>%
    count(cohort, tracer, name = "scans_removed")
  cat(sprintf("\nScans removed upstream (non-PiB scans in a short-interval pair), %s: %d\n",
              comp_proc, sum(removed_up$scans_removed)))
  print(as.data.frame(removed_up))

  # All short-interval pairs, each unordered pair once:
  #   cross-tracer -> tracer_1 < tracer_2 (alphabetical: FBP then PiB)
  #   same tracer  -> chronological
  sp <- inner_join(trr_all, trr_all, by = c("participant_id", "cohort", "proc"),
                   suffix = c("_1", "_2"), relationship = "many-to-many") %>%
    filter(tracer_1 < tracer_2 | (tracer_1 == tracer_2 & pet_age_1 < pet_age_2)) %>%
    mutate(gap_years = abs(pet_age_2 - pet_age_1)) %>%
    filter(gap_years <= short_gap_years) %>%   # upstream used <= 0.5
    mutate(pair_type = ifelse(tracer_1 == tracer_2,
                              paste(tracer_1, "repeat"),
                              paste(tracer_1, tracer_2, sep = " vs ")))

  cat("\n== Short-interval pairs by type (participants) ==\n")
  print(sp %>% filter(proc == comp_proc) %>%
          group_by(cohort, pair_type) %>%
          summarise(participants = n_distinct(participant_id), pairs = n(),
                    participants_multi_pair = sum(table(participant_id) > 1),
                    .groups = "drop"))

  # One pair per participant per type: the closest in time
  sp1 <- sp %>%
    filter(proc == comp_proc) %>%
    group_by(participant_id, pair_type) %>%
    slice_min(gap_years, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(diff = cl_2 - cl_1, mean_cl = (cl_1 + cl_2) / 2,
           dual_tracer_in_final = participant_id %in% dual_ids)

  agree <- sp1 %>%
    group_by(pair_type) %>%
    summarise(
      n               = n(),
      gap_months_mean = mean(gap_years) * 12,
      gap_months_max  = max(gap_years) * 12,
      mean_diff       = mean(diff),
      ci_lo           = if (n() > 1) t.test(diff)$conf.int[1] else NA_real_,
      ci_hi           = if (n() > 1) t.test(diff)$conf.int[2] else NA_real_,
      sd_diff         = sd(diff),
      loa_lo          = mean(diff) - 1.96 * sd(diff),
      loa_hi          = mean(diff) + 1.96 * sd(diff),
      prop_bias_slope = if (n() > 2) unname(coef(lm(diff ~ mean_cl))[2]) else NA_real_,
      r               = if (n() > 2) cor(cl_1, cl_2) else NA_real_,
      Apos_either     = sum(cl_1 >= cl_pos | cl_2 >= cl_pos),
      status_agree_pct = 100 * mean((cl_1 >= cl_pos) == (cl_2 >= cl_pos)),
      kappa           = kappa2(cl_1 >= cl_pos, cl_2 >= cl_pos),
      still_dual_in_final = sum(dual_tracer_in_final),
      .groups = "drop")
  cat(sprintf("\n== Agreement in short-interval pairs (%s; diff = second - first) ==\n", comp_proc))
  cat("Cross-tracer rows = FBP vs PiB head-to-head; 'repeat' rows = same-tracer test-retest for reference.\n")
  print(as.data.frame(agree))
  save_csv(agree, "short_interval_pair_agreement.csv")
  save_csv(sp1,   "short_interval_pairs.csv")

  xp <- sp1 %>% filter(tracer_1 != tracer_2)
  if (nrow(xp) > 0) {
    agree_x <- agree %>% filter(pair_type %in% xp$pair_type)

    p_x_scatter <- ggplot(xp, aes(cl_1, cl_2)) +
      geom_abline(linetype = "dashed", colour = "grey40") +
      geom_hline(yintercept = cl_pos, colour = "grey70") +
      geom_vline(xintercept = cl_pos, colour = "grey70") +
      geom_point(aes(colour = cohort), alpha = 0.7) +
      facet_wrap(~ pair_type) + coord_equal() +
      labs(x = "CL, first tracer (e.g. FBP)", y = "CL, second tracer (e.g. PiB)",
           title = "Cross-tracer CL, scans <= 6 months apart (removed from main analysis)") +
      theme_bw(base_size = 10)

    p_x_ba <- ggplot(xp, aes(mean_cl, diff)) +
      geom_hline(data = agree_x, aes(yintercept = mean_diff)) +
      geom_hline(data = agree_x, aes(yintercept = loa_lo), linetype = "dotted") +
      geom_hline(data = agree_x, aes(yintercept = loa_hi), linetype = "dotted") +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
      geom_point(aes(colour = gap_years * 12), alpha = 0.8) +
      scale_colour_viridis_c(name = "Gap (months)") +
      facet_wrap(~ pair_type) +
      labs(x = "Mean CL of pair", y = "Difference (second - first tracer)",
           title = "Bland-Altman, cross-tracer pairs <= 6 months apart") +
      theme_bw(base_size = 10)

    save_plot(p_x_scatter, "05a_cross_tracer_pairs_scatter.png", w = 7, h = 6)
    save_plot(p_x_ba,      "05b_cross_tracer_pairs_bland_altman.png", w = 8, h = 5)
  }
}

# ---- 6b. Reporting statistics for the head-to-head FBP vs PiB comparison -----
# Included in R1.1/R2.4 (author decision, 11 Dec). Adds what the write-up needs:
# bootstrap CI for the mean difference, CI for proportional bias, TEMPOS-WC
# alongside TEMPOS-COMP, status cross-tab, bias by amyloid status, an all-pairs
# sensitivity analysis (cluster bootstrap) and the discordant pairs.
# Orientation: tracer_1 = FBP, tracer_2 = PiB, diff = PiB - FBP.
if (exists("sp") && is.data.frame(sp) && any(sp$tracer_1 != sp$tracer_2)) {
  set.seed(2026)
  B <- 5000

  xpairs <- sp %>%
    filter(tracer_1 != tracer_2) %>%
    mutate(diff = cl_2 - cl_1, mean_cl = (cl_1 + cl_2) / 2)

  closest <- xpairs %>%
    group_by(proc, participant_id) %>%
    slice_min(gap_years, n = 1, with_ties = FALSE) %>%
    ungroup()

  h2h_summary <- function(d) {
    fit     <- lm(diff ~ mean_cl, data = d)
    ci_sl   <- unname(confint(fit)["mean_cl", ])
    boot_md <- replicate(B, mean(sample(d$diff, replace = TRUE)))
    a1 <- d$cl_1 >= cl_pos; a2 <- d$cl_2 >= cl_pos
    tibble(
      n_participants   = nrow(d),
      gap_days_median  = median(d$gap_years) * 365.25,
      gap_days_q1      = unname(quantile(d$gap_years, 0.25)) * 365.25,
      gap_days_q3      = unname(quantile(d$gap_years, 0.75)) * 365.25,
      gap_days_max     = max(d$gap_years) * 365.25,
      mean_diff        = mean(d$diff),
      boot_ci_lo       = unname(quantile(boot_md, 0.025)),
      boot_ci_hi       = unname(quantile(boot_md, 0.975)),
      sd_diff          = sd(d$diff),
      loa_lo           = mean(d$diff) - 1.96 * sd(d$diff),
      loa_hi           = mean(d$diff) + 1.96 * sd(d$diff),
      prop_slope       = unname(coef(fit)[2]),
      prop_slope_lo    = ci_sl[1],
      prop_slope_hi    = ci_sl[2],
      prop_slope_p     = summary(fit)$coefficients["mean_cl", 4],
      r                = cor(d$cl_1, d$cl_2),
      Apos_both        = sum(a1 & a2),
      Aneg_both        = sum(!a1 & !a2),
      first_pos_only   = sum(a1 & !a2),   # FBP A+, PiB A-
      second_pos_only  = sum(!a1 & a2),   # FBP A-, PiB A+
      kappa            = kappa2(a1, a2)
    )
  }

  h2h_tab <- closest %>%
    group_by(proc, pair_type) %>%
    group_modify(~ h2h_summary(.x)) %>%
    ungroup()
  cat("\n== Head-to-head FBP vs PiB, closest pair per participant (diff = PiB - FBP) ==\n")
  cat("proc: WCWM = TEMPOS-COMP, WC = TEMPOS-WC\n")
  print(as.data.frame(h2h_tab), digits = 3)
  save_csv(h2h_tab, "h2h_summary_by_proc.csv")

  # Bias by amyloid status (as Figure S9 reports A- and A+ separately)
  h2h_status <- closest %>%
    mutate(status = ifelse(cl_1 >= cl_pos | cl_2 >= cl_pos, "A+ on either tracer", "A- on both")) %>%
    group_by(proc, status) %>%
    summarise(n = n(), mean_diff = mean(diff), sd_diff = sd(diff),
              median_diff = median(diff), .groups = "drop")
  cat("\n== Difference (PiB - FBP) by amyloid status ==\n")
  print(as.data.frame(h2h_status), digits = 3)
  save_csv(h2h_status, "h2h_by_status.csv")

  # Sensitivity: all pairs, participant-level (cluster) bootstrap
  allp <- xpairs %>% filter(proc == comp_proc)
  idx  <- split(seq_len(nrow(allp)), allp$participant_id)
  boot_all <- replicate(B, {
    s <- sample(names(idx), replace = TRUE)
    mean(allp$diff[unlist(idx[s], use.names = FALSE)])
  })
  cat(sprintf("\nAll pairs (%s): %d pairs from %d participants; mean diff %.2f CL (cluster bootstrap 95%% CI %.2f to %.2f)\n",
              comp_proc, nrow(allp), length(idx), mean(allp$diff),
              quantile(boot_all, 0.025), quantile(boot_all, 0.975)))

  # Discordant pairs at 20 CL
  disc <- closest %>%
    filter(proc == comp_proc, (cl_1 >= cl_pos) != (cl_2 >= cl_pos)) %>%
    transmute(participant_id, age_FBP = pet_age_1, cl_FBP = cl_1,
              age_PiB = pet_age_2, cl_PiB = cl_2, gap_days = gap_years * 365.25)
  cat("\n== Discordant pairs at 20 CL (TEMPOS-COMP) ==\n")
  print(as.data.frame(disc), digits = 3)
  save_csv(disc, "h2h_discordant_pairs.csv")
}

# ---- 6c. Is the proportional bias a scale difference or measurement noise? ---
# In Bland-Altman, the slope of (PiB - FBP) on the mean is negative whenever FBP
# CLs vary more than PiB CLs, which happens if FBP is simply noisier, even with
# no true scale difference. Checks:
#   - SD of CL for each tracer in the pairs;
#   - slope of PiB on FBP: ordinary least squares (biased low by FBP noise) and
#     inverse OLS (biased high by PiB noise) bracket the true slope; orthogonal
#     regression assumes equal noise. If the bracket includes 1, the data do not
#     show a scale difference.
#   - mean difference by band of the pair mean (not by "A+ on either", which
#     selects pairs where the noisier scan happened to be high).
if (exists("closest") && is.data.frame(closest)) {
  d6c <- closest %>% filter(proc == comp_proc)
  tls_slope <- function(x, y) { pc <- prcomp(cbind(x, y)); pc$rotation[2, 1] / pc$rotation[1, 1] }

  ols     <- unname(coef(lm(cl_2 ~ cl_1, data = d6c))[2])
  inv_ols <- 1 / unname(coef(lm(cl_1 ~ cl_2, data = d6c))[2])
  tls     <- tls_slope(d6c$cl_1, d6c$cl_2)
  boot_sl <- replicate(B, {
    i <- sample(nrow(d6c), replace = TRUE)
    c(ols = unname(coef(lm(d6c$cl_2[i] ~ d6c$cl_1[i]))[2]),
      inv = 1 / unname(coef(lm(d6c$cl_1[i] ~ d6c$cl_2[i]))[2]),
      tls = tls_slope(d6c$cl_1[i], d6c$cl_2[i]))
  })
  ci <- apply(boot_sl, 1, quantile, probs = c(0.025, 0.975))

  cat(sprintf("\n== 6c. Scale check (%s), n = %d ==\n", comp_proc, nrow(d6c)))
  cat(sprintf("SD of CL in pairs: FBP %.1f, PiB %.1f\n", sd(d6c$cl_1), sd(d6c$cl_2)))
  cat(sprintf("Slope of PiB on FBP: OLS %.3f (%.3f to %.3f); inverse OLS %.3f (%.3f to %.3f); orthogonal %.3f (%.3f to %.3f)\n",
              ols, ci[1, "ols"], ci[2, "ols"], inv_ols, ci[1, "inv"], ci[2, "inv"],
              tls, ci[1, "tls"], ci[2, "tls"]))

  bands <- d6c %>%
    mutate(band = cut(mean_cl, c(-Inf, 10, 20, 40, Inf), right = FALSE,
                      labels = c("<10", "10-20", "20-40", ">=40"))) %>%
    group_by(band) %>%
    summarise(n = n(), mean_diff = mean(diff), sd_diff = sd(diff),
              median_diff = median(diff), .groups = "drop")
  cat("Difference (PiB - FBP) by band of the pair mean CL:\n")
  print(as.data.frame(bands), digits = 3)
  save_csv(bands, "h2h_diff_by_mean_band.csv")
}

# ---- 6d. Supplement figure: head-to-head FBP vs PiB (TEMPOS-COMP) -----------
# Two panels in the style of eaoa_03b_scatter_and_pseudo_BA.png:
#   A  PiB vs FBP Centiloid, identity line, 20 CL lines, agreement statistics
#   B  Bland-Altman: PiB - FBP against the mean of the two scans, mean difference
#      with bootstrapped 95% CI, 95% limits of agreement, proportional bias
# One pair per participant (closest in time; `closest` from 6b), points coloured
# by amyloid status at 20 CL (same colours as panel C of eaoa_03b).
# CIs: mean difference from 6b (bootstrap, B resamples); r and Lin's CCC
# bootstrapped here with the same B; proportional-bias slope from lm (6b).
if (exists("closest") && is.data.frame(closest) && exists("h2h_tab")) {
  ccc_fn <- function(x, y) {          # Lin's concordance correlation coefficient
    mx <- mean(x); my <- mean(y)
    2 * mean((x - mx) * (y - my)) / (mean((x - mx)^2) + mean((y - my)^2) + (mx - my)^2)
  }
  theme_pub <- function(base = 20) {
    theme_bw(base_size = base) +
      theme(axis.text    = element_text(size = base - 2, colour = "black"),
            axis.title   = element_text(size = base),
            plot.title   = element_text(size = base + 1, face = "bold"),
            legend.text  = element_text(size = base - 2),
            legend.title = element_text(size = base - 1),
            legend.position = "bottom")
  }
  status_cols <- c("A- on both" = "#999999", "A+ on one tracer" = "#CC79A7", "A+ on both" = "#009E73")

  d6d <- closest %>% filter(proc == comp_proc)
  stopifnot(all(d6d$tracer_1 == "FBP"), all(d6d$tracer_2 == "PiB"))   # diff = PiB - FBP
  d6d <- d6d %>%
    transmute(participant_id, fbp = cl_1, pib = cl_2, diff, mean_cl,
              status = factor(case_when(fbp >= cl_pos & pib >= cl_pos ~ "A+ on both",
                                        fbp <  cl_pos & pib <  cl_pos ~ "A- on both",
                                        TRUE                          ~ "A+ on one tracer"),
                              levels = names(status_cols)))
  st <- h2h_tab %>% filter(proc == comp_proc)

  set.seed(2026)
  bs6d <- t(replicate(B, {
    i <- sample(nrow(d6d), replace = TRUE)
    c(r = cor(d6d$fbp[i], d6d$pib[i]), ccc = ccc_fn(d6d$fbp[i], d6d$pib[i]))
  }))
  r_ci   <- unname(quantile(bs6d[, "r"],   c(0.025, 0.975)))
  ccc_ci <- unname(quantile(bs6d[, "ccc"], c(0.025, 0.975)))
  absd   <- abs(d6d$diff)
  n_agree <- sum((d6d$fbp >= cl_pos) == (d6d$pib >= cl_pos))

  stats6d <- tibble(n = nrow(d6d),
                    r = cor(d6d$fbp, d6d$pib), r_lo = r_ci[1], r_hi = r_ci[2],
                    ccc = ccc_fn(d6d$fbp, d6d$pib), ccc_lo = ccc_ci[1], ccc_hi = ccc_ci[2],
                    mean_diff = st$mean_diff, mean_lo = st$boot_ci_lo, mean_hi = st$boot_ci_hi,
                    loa_lo = st$loa_lo, loa_hi = st$loa_hi,
                    median_abs = median(absd), q25_abs = unname(quantile(absd, 0.25)),
                    q75_abs = unname(quantile(absd, 0.75)),
                    prop_slope = st$prop_slope, prop_lo = st$prop_slope_lo, prop_hi = st$prop_slope_hi,
                    n_agree = n_agree, kappa = st$kappa)
  cat("\n== 6d. Supplement figure statistics (", comp_proc, ") ==\n", sep = "")
  print(as.data.frame(stats6d), digits = 3)
  print(d6d %>% count(status))
  save_csv(stats6d, "h2h_supplement_figure_stats.csv")

  # (A) PiB vs FBP
  stats_lab <- with(stats6d, sprintf(paste(
    "n = %d",
    "Pearson r = %.2f [%.2f, %.2f]",
    "Lin's CCC = %.2f [%.2f, %.2f]",
    "Median |difference| = %.1f CL (IQR %.1f-%.1f)",
    "Status agreement at 20 CL = %d/%d (kappa = %.2f)",
    sep = "\n"),
    n, r, r_lo, r_hi, ccc, ccc_lo, ccc_hi, median_abs, q25_abs, q75_abs, n_agree, n, kappa))
  lims6d <- range(c(d6d$fbp, d6d$pib, cl_pos))
  p6d_a <- ggplot(d6d, aes(fbp, pib)) +
    geom_hline(yintercept = cl_pos, linetype = "dotted", colour = "grey50") +
    geom_vline(xintercept = cl_pos, linetype = "dotted", colour = "grey50") +
    geom_abline(linetype = "dashed", colour = "grey40") +
    geom_point(aes(colour = status), size = 3, alpha = 0.8) +
    # Statistics as plain text in the top-left corner of the panel:
    # coord_cartesian pads each axis by 5% of its range, so place it 1% of the
    # range in from the panel edges.
    annotate("text",
             x = lims6d[1] - 0.04 * diff(lims6d), y = lims6d[2] + 0.04 * diff(lims6d),
             hjust = 0, vjust = 1, label = stats_lab,
             size = 5.5, lineheight = 1.1) +
    scale_colour_manual(values = status_cols, drop = FALSE, name = "Amyloid status at the two scans") +
    coord_cartesian(xlim = lims6d, ylim = lims6d) +     # same limits: identity line at 45 degrees
    labs(x = "FBP Centiloid (TEMPOS-COMP)", y = "PiB Centiloid (TEMPOS-COMP)",
         title = "A. PiB vs FBP Centiloid") +
    theme_pub()

  # (B) Bland-Altman
  ann6d <- function(y, lab) annotate("text", x = Inf, y = y, hjust = 1.03, vjust = -0.4,
                                     label = lab, size = 6, colour = "black")
  p6d_b <- ggplot(d6d, aes(mean_cl, diff)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_vline(xintercept = cl_pos, linetype = "dotted", colour = "grey50") +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = stats6d$mean_lo, ymax = stats6d$mean_hi,
             fill = "grey40", alpha = 0.12) +
    geom_hline(yintercept = stats6d$mean_diff, colour = "grey20") +
    geom_hline(yintercept = c(stats6d$loa_lo, stats6d$loa_hi), linetype = "dotted", colour = "grey20") +
    geom_point(aes(colour = status), size = 3, alpha = 0.8) +
    ann6d(stats6d$mean_diff, sprintf("Mean %.1f CL [%.1f, %.1f]", stats6d$mean_diff, stats6d$mean_lo, stats6d$mean_hi)) +
    ann6d(stats6d$loa_hi, sprintf("+1.96 SD %.1f CL", stats6d$loa_hi)) +
    ann6d(stats6d$loa_lo, sprintf("-1.96 SD %.1f CL", stats6d$loa_lo)) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.04, vjust = 1.5, size = 5.5,
             label = sprintf("Proportional bias: slope %.2f [%.2f, %.2f]",
                             stats6d$prop_slope, stats6d$prop_lo, stats6d$prop_hi)) +
    scale_colour_manual(values = status_cols, drop = FALSE, name = "Amyloid status at the two scans") +
    labs(x = "Mean Centiloid of the two scans (TEMPOS-COMP)",
         y = "Centiloid difference, PiB - FBP",
         title = "B. Difference by Centiloid") +
    theme_pub()

  if (requireNamespace("patchwork", quietly = TRUE)) {
    fig6d <- patchwork::wrap_plots(p6d_a, p6d_b, nrow = 1) +
      patchwork::plot_layout(guides = "collect") &
      theme(legend.position = "bottom", plot.margin = margin(4, 6, 4, 6))
    save_plot(fig6d, "05c_h2h_fbp_pib_supplement.png", w = 16, h = 8.5)
  } else {
    save_plot(p6d_a, "05c_h2h_fbp_pib_supplement_A.png", w = 8.5, h = 9)
    save_plot(p6d_b, "05c_h2h_fbp_pib_supplement_B.png", w = 8.5, h = 9)
  }
}

# ---- 7. Export for the cross-tracer EAOA comparison (SILA realign) -----------
# Writes the input for sila_realign_crosstracer_single.m / _bootstrap.m.
#
# Pseudo-subjects: SILA aligns on the LAST scan of each subid
# (align_event = 'last'), so every participant x tracer gets its own numeric
# pseudo-subid and each tracer is aligned independently. The same pseudo-subid
# is used for the TEMPOS-WC and TEMPOS-COMP rows of a scan.
#
# Participants: every participant with two tracers - the 356 in the analysis
# file (kept and drop_flag == 1 scans) plus the OASIS FBP scans removed
# upstream because a PiB scan was within 6 months (this adds back 51
# participants who became PiB-only). A- scans included.
#
# Two sets (column `set`):
#   closest_pair  (PRIMARY) - for each participant, the two scans (one per
#                   tracer) closest in time, each as its own single-scan
#                   pseudo-subject. Short-interval participants contribute their
#                   near-simultaneous pair; the gap is a continuous moderator.
#   tracer_series (sensitivity) - all scans of each tracer; SILA aligns on each
#                   tracer's last scan, as in the main analysis.
#
# Key column gap_last_scans_yrs = gap between the two scans of the pair
# (closest_pair) or between the two tracers' last scans (tracer_series).
# Needs `raw`, `pet`, `dual_ids` (sections 1-2) and, for the short-interval
# scans, `trr_all` (section 6).
pseudo_base <- 9000000          # pseudo-subids start above this value
stopifnot("subid" %in% names(raw))
stopifnot(pseudo_base > max(raw$subid, na.rm = TRUE))

sid_map <- raw %>% distinct(participant_id, orig_subid = subid)
stopifnot(!any(duplicated(sid_map$participant_id)))

# Scans in the analysis file (kept + dropped), both processing methods
xt_main <- raw %>%
  filter(proc %in% c("TEMPOS-WC", "TEMPOS-COMP")) %>%
  transmute(participant_id, orig_subid = subid, cohort, tracer, pet_age, cl, proc,
            drop_flag,
            source = ifelse(drop_flag %in% 1, "dropped_alt_tracer", "analysis"))

# FBP scans removed upstream (short-interval pairs); their PiB partners are
# already in the analysis file
have_short <- exists("trr_all") && is.data.frame(trr_all)
if (have_short) {
  # guard: drop any scan already present in the analysis file (same age)
  xt_short <- trr_all %>%
    filter(tracer != "PiB") %>%
    mutate(proc = dplyr::recode(proc, WC = "TEMPOS-WC", WCWM = "TEMPOS-COMP"),
           k = round(pet_age, 3)) %>%
    anti_join(xt_main %>% transmute(participant_id, tracer, proc, k = round(pet_age, 3)),
              by = c("participant_id", "tracer", "proc", "k")) %>%
    left_join(sid_map, by = "participant_id") %>%
    transmute(participant_id, orig_subid, cohort, tracer, pet_age, cl, proc,
              drop_flag = NA_integer_, source = "short_interval_removed")
  stopifnot(!any(is.na(xt_short$orig_subid)))
} else {
  warning("trr_all not found: exporting without the short-interval FBP scans (run section 6 first).")
  xt_short <- xt_main[0, ]
}

xt_ids   <- union(dual_ids, unique(xt_short$participant_id))
xt_scans <- bind_rows(xt_main %>% filter(participant_id %in% xt_ids), xt_short)

# Every exported participant must now have exactly two tracers
n_tr <- xt_scans %>% group_by(participant_id) %>% summarise(n = n_distinct(tracer), .groups = "drop")
stopifnot(all(n_tr$n == 2))
# Every scan must have both processing methods
n_proc <- xt_scans %>% count(participant_id, tracer, k = round(pet_age, 3)) %>% filter(n != 2)
if (nrow(n_proc) > 0) warning(nrow(n_proc), " scans do not have exactly 2 processing methods; check.")

# --- Set 1: tracer series ----------------------------------------------------
series_key <- xt_scans %>%
  distinct(participant_id, orig_subid, cohort, tracer) %>%
  arrange(participant_id, tracer) %>%
  mutate(set = "tracer_series", subid = pseudo_base + row_number())
series_rows <- xt_scans %>%
  inner_join(series_key %>% select(participant_id, tracer, set, subid),
             by = c("participant_id", "tracer"))

# --- Set 2 (PRIMARY): closest cross-tracer pair, every participant -------------
# For each participant, the two scans (one per tracer) closest in time, each as
# its own single-scan pseudo-subject. For the 117 OASIS short-interval
# participants this is the near-simultaneous pair; for everyone else it is the
# closest pair (> 6 months apart). The gap is a continuous moderator.
cp_ages <- xt_scans %>%
  filter(proc == "TEMPOS-COMP") %>%
  distinct(participant_id, tracer, pet_age)
closest_xt <- inner_join(cp_ages, cp_ages, by = "participant_id",
                         suffix = c("_1", "_2"), relationship = "many-to-many") %>%
  filter(tracer_1 < tracer_2) %>%                       # one orientation per pair
  mutate(gap = abs(pet_age_2 - pet_age_1)) %>%
  group_by(participant_id) %>%
  slice_min(gap, n = 1, with_ties = FALSE) %>%
  ungroup()
stopifnot(nrow(closest_xt) == n_distinct(xt_scans$participant_id))
pair_ages <- bind_rows(
  closest_xt %>% transmute(participant_id, tracer = tracer_1, k = round(pet_age_1, 3)),
  closest_xt %>% transmute(participant_id, tracer = tracer_2, k = round(pet_age_2, 3)))
pair_scans <- xt_scans %>%
  mutate(k = round(pet_age, 3)) %>%
  semi_join(pair_ages, by = c("participant_id", "tracer", "k")) %>%
  select(-k)
pair_key <- pair_scans %>%
  distinct(participant_id, orig_subid, cohort, tracer) %>%
  arrange(participant_id, tracer) %>%
  mutate(set = "closest_pair",
         subid = pseudo_base + nrow(series_key) + row_number())
pair_rows <- pair_scans %>%
  inner_join(pair_key %>% select(participant_id, tracer, set, subid),
             by = c("participant_id", "tracer"))
stopifnot(all(table(pair_rows$subid) == 2))   # one scan x two procs per pseudo-subject
stopifnot(all(table(pair_key$participant_id) == 2))
cat(sprintf("Closest cross-tracer pairs: %d participants; gap < 0.5 y: %d\n",
            nrow(closest_xt), sum(closest_xt$gap < 0.5)))

xt_export <- bind_rows(series_rows, pair_rows) %>%
  select(subid, pet_age, cl, tracer, cohort, proc,          # columns the MATLAB scripts use
         set, participant_id, orig_subid, source, drop_flag) %>%
  arrange(set, subid, proc, pet_age)
stopifnot(all(xt_export %>% group_by(subid) %>% summarise(n = n_distinct(tracer)) %>% pull(n) == 1))

# --- Key: one row per pseudo-subject (TEMPOS-COMP values) ---------------------
xt_key <- xt_export %>%
  filter(proc == "TEMPOS-COMP") %>%
  group_by(set, subid, participant_id, orig_subid, cohort, tracer) %>%
  summarise(
    n_scans            = n(),
    first_age          = min(pet_age),
    last_age           = max(pet_age),
    last_cl            = cl[which.max(pet_age)],
    apos_last          = cl[which.max(pet_age)] >= cl_pos,
    in_main_analysis   = any(source == "analysis"),
    n_short_interval   = sum(source == "short_interval_removed"),
    .groups = "drop") %>%
  group_by(set, participant_id) %>%
  mutate(
    combo               = paste(sort(unique(tracer)), collapse = "-"),
    gap_last_scans_yrs  = max(last_age) - min(last_age),   # between the two tracers' last scans
    apos_both_last      = all(apos_last),
    short_interval_ppt  = participant_id %in% xt_short$participant_id) %>%
  ungroup() %>%
  arrange(set, participant_id, tracer)

cat("\n== Cross-tracer SILA export ==\n")
print(xt_key %>% count(set, cohort, combo, tracer, name = "pseudo_subjects"))
print(xt_key %>% distinct(set, participant_id, cohort, combo, apos_both_last) %>%
        count(set, cohort, combo, apos_both_last, name = "participants"))
cat(sprintf("Rows: %d (%d pseudo-subjects; %d participants)\n",
            nrow(xt_export), n_distinct(xt_export$subid), n_distinct(xt_export$participant_id)))

write.csv(xt_export, file.path(data_dir, "crosstracer_sila_input.csv"), row.names = FALSE)
write.csv(xt_key,    file.path(data_dir, "crosstracer_sila_key.csv"),   row.names = FALSE)
cat("Written: crosstracer_sila_input.csv and crosstracer_sila_key.csv in ", data_dir, "\n", sep = "")

cat("\nOutputs written to: ", out_dir, "\n", sep = "")
