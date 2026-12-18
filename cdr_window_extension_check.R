# =============================================================================
# R2.2 check: accepting a CDR of 0 taken more than 2 years AFTER the final scan
# -----------------------------------------------------------------------------
# Reviewer 2, point 2: the cognitively unimpaired (CU) subset requires a CDR
# within 2 years of the final amyloid PET. A CDR of 0 taken later than that,
# after the scan, could also be accepted. This script counts how many
# participants that would add, by cohort and for several post-scan windows.
#
# Uses the same data and rules as demographics_table_full_sample_compact.Rmd:
#   - TEMPOS-COMP rows, drop_flag == 0 (single tracer per participant)
#   - final scan = latest pet_age; A+ = CL >= 20 at the final scan
#   - CDR used = the assessment nearest the final scan (before or after),
#     kept only if |gap| < 2 years; CU = that CDR == 0
#
# Extended rule tested here (only for participants with no usable CDR within
# 2 years): CU if their FIRST valid CDR after the final scan is 0 and was taken
# within W years of the scan (W = 3, 4, 5 years, or any time).
# Using the first post-scan CDR means no CDR > 0 was recorded between the scan
# and the CDR of 0 that is accepted.
# =============================================================================

library(dplyr)
library(tidyr)

# ---- Paths (as in the demographics Rmd) -------------------------------------
root_dir <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper"
data_dir <- file.path(root_dir, "data")
out_dir  <- file.path(root_dir, "output")

# ---- Settings ---------------------------------------------------------------
cdr_window_years <- 2                 # current rule: |CDR age - final scan age| < 2
post_windows     <- c(3, 4, 5, Inf)   # extended rule: first post-scan CDR within W years
cohort_levels    <- c("ADNI", "OASIS", "WISC")

# ---- Data (same files and filters as the Rmd) --------------------------------
df.full <- read.csv(file.path(data_dir, "MR-free_suvr_cl_combined_full_adjustment_finalfull_demog.csv")) %>%
  filter(proc == "TEMPOS-COMP", drop_flag == 0) %>%
  select(participant_id, pet_age, cl, cohort, tracer)

demog.df <- read.csv(file.path(data_dir, "demographics_20260501.csv"))
cdr.df   <- read.csv(file.path(data_dir, "cdr_20260501.csv"))

# ---- Final scan per participant ----------------------------------------------
final_scan <- df.full %>%
  group_by(participant_id) %>%
  slice_max(pet_age, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(participant_id,
            cohort        = factor(cohort, levels = cohort_levels),
            last_age      = pet_age,
            amy_pos_final = cl >= 20)

apoe_ok <- demog.df %>%
  distinct(participant_id, .keep_all = TRUE) %>%
  transmute(participant_id,
            has_apoe = !is.na(apoe_geno) & apoe_geno != "" & tolower(apoe_geno) != "missing")

# ---- All CDR assessments relative to the final scan --------------------------
cdr_all <- cdr.df %>%
  filter(!is.na(age_at_appointment)) %>%
  transmute(participant_id,
            age_at_appointment,
            cdr_raw = global_cdr,
            cdr     = suppressWarnings(as.numeric(as.character(global_cdr)))) %>%
  inner_join(final_scan %>% select(participant_id, last_age), by = "participant_id") %>%
  mutate(age_diff = age_at_appointment - last_age)   # > 0 = after the final scan

cat("\n== Global CDR values recorded for participants with PET ==\n")
cat("(look for missing codes such as -4 or -1, or blanks shown as NA)\n")
print(table(cdr_all$cdr_raw, useNA = "ifany"))

# ---- 1. Current rule, reproduced exactly as in the Rmd -----------------------
# The Rmd takes the nearest CDR row even if its value is missing, so the same is
# done here; such cases are given their own category below.
cdr_nearest <- cdr_all %>%
  group_by(participant_id) %>%
  slice_min(abs(age_diff), n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(participant_id, nearest_cdr = cdr, nearest_gap = age_diff)

status <- final_scan %>%
  left_join(cdr_nearest, by = "participant_id") %>%
  left_join(apoe_ok,     by = "participant_id") %>%
  mutate(
    has_apoe = coalesce(has_apoe, FALSE),
    reason = case_when(
      is.na(nearest_gap)                   ~ "no_cdr",            # no CDR at all
      abs(nearest_gap) >= cdr_window_years ~ "gap_2y",            # nearest CDR >= 2 y away
      is.na(nearest_cdr)                   ~ "nearest_cdr_value_missing",
      nearest_cdr == 0                     ~ "cu",
      TRUE                                 ~ "cdr_pos"
    )
  )

cat("\n== Current rule: participants by cohort and reason ==\n")
print(status %>%
        count(cohort, reason) %>%
        pivot_wider(names_from = reason, values_from = n, values_fill = 0) %>%
        mutate(total = rowSums(across(where(is.numeric)))))
cat("Compare with Table S7: CU n = ADNI 651, OASIS 819, WISC 638;",
    "no CDR within 2y (no_cdr + gap_2y) = 9, 4, 80; CDR>0 = 995, 223, 157.\n")
cat("Figure S5 baseline participants: ADNI 1667, OASIS 1046, WISC 875.\n")
cat("Note: the Rmd counts 'nearest_cdr_value_missing' as neither removed nor CU,",
    "which would leave participants unaccounted for in the Table S7 footnote",
    "(ADNI currently has 12 unaccounted for).\n")

# ---- 2. Participants whose nearest CDR row has a missing value ---------------
na_group <- status %>% filter(reason == "nearest_cdr_value_missing")
if (nrow(na_group) > 0) {
  nearest_valid <- cdr_all %>%
    filter(!is.na(cdr), participant_id %in% na_group$participant_id) %>%
    group_by(participant_id) %>%
    slice_min(abs(age_diff), n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    select(participant_id, valid_cdr = cdr, valid_gap = age_diff)

  cat("\n== Nearest CDR row has a missing value: what the nearest VALID CDR shows ==\n")
  print(na_group %>%
          left_join(nearest_valid, by = "participant_id") %>%
          mutate(nearest_valid = case_when(
            is.na(valid_gap)                   ~ "no valid CDR",
            abs(valid_gap) >= cdr_window_years ~ "valid CDR >= 2 y away",
            valid_cdr == 0                     ~ "valid CDR 0 within 2 y",
            TRUE                               ~ "valid CDR > 0 within 2 y"
          )) %>%
          count(cohort, nearest_valid) %>%
          pivot_wider(names_from = nearest_valid, values_from = n, values_fill = 0))
}

# ---- 3. Extended rule for participants with no usable CDR within 2 years -----
first_post <- cdr_all %>%
  filter(!is.na(cdr), age_diff > 0) %>%
  group_by(participant_id) %>%
  slice_min(age_diff, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(participant_id, post_cdr = cdr, post_gap = age_diff)

prior_pos <- cdr_all %>%
  filter(!is.na(cdr), age_diff < 0) %>%
  group_by(participant_id) %>%
  summarise(prior_cdr_pos = any(cdr > 0), .groups = "drop")

cand <- status %>%
  filter(reason %in% c("no_cdr", "gap_2y")) %>%
  left_join(first_post, by = "participant_id") %>%
  left_join(prior_pos,  by = "participant_id") %>%
  mutate(prior_cdr_pos = coalesce(prior_cdr_pos, FALSE),
         post_outcome = case_when(
           is.na(post_cdr) ~ "no CDR after scan",
           post_cdr == 0   ~ "first CDR after scan = 0",
           TRUE            ~ "first CDR after scan > 0"
         ))

cat("\n== Participants with no usable CDR within 2 years: first CDR after the scan ==\n")
print(cand %>%
        count(cohort, post_outcome, .drop = FALSE) %>%
        pivot_wider(names_from = post_outcome, values_from = n, values_fill = 0) %>%
        mutate(total = rowSums(across(where(is.numeric)))))

cat("\nYears from final scan to the first CDR after it, when that CDR = 0:\n")
print(cand %>%
        filter(post_outcome == "first CDR after scan = 0") %>%
        group_by(cohort, .drop = FALSE) %>%
        summarise(n = n(),
                  median_years = if (n() > 0) median(post_gap) else NA_real_,
                  min_years    = if (n() > 0) min(post_gap)    else NA_real_,
                  max_years    = if (n() > 0) max(post_gap)    else NA_real_,
                  .groups = "drop"))

cu_n <- status %>%
  group_by(cohort, .drop = FALSE) %>%
  summarise(cu_current = sum(reason == "cu"), .groups = "drop")

window_labels <- ifelse(is.finite(post_windows),
                        paste0("first post-scan CDR within ", post_windows, " y"),
                        "first post-scan CDR, any time")

ext <- bind_rows(lapply(seq_along(post_windows), function(i) {
  w <- post_windows[i]
  cand %>%
    mutate(is_added = post_outcome == "first CDR after scan = 0" & post_gap <= w) %>%
    group_by(cohort, .drop = FALSE) %>%
    # Note: the per-participant flag is 'is_added' so that the count 'added'
    # does not overwrite it before the columns that depend on it are computed.
    summarise(window          = window_labels[i],
              candidates      = n(),
              added           = sum(is_added, na.rm = TRUE),
              added_A_pos     = sum(is_added & amy_pos_final, na.rm = TRUE),
              added_with_APOE = sum(is_added & has_apoe, na.rm = TRUE),
              added_prior_CDR_pos = sum(is_added & prior_cdr_pos, na.rm = TRUE),  # CDR > 0 before the scan, then 0 after
              .groups = "drop")
})) %>%
  mutate(window = factor(window, levels = window_labels)) %>%
  left_join(cu_n, by = "cohort") %>%
  mutate(cu_extended = cu_current + added)

stopifnot(all(ext$added_A_pos <= ext$added),
          all(ext$added_with_APOE <= ext$added),
          all(ext$added_prior_CDR_pos <= ext$added))

ext_total <- ext %>%
  group_by(window) %>%
  summarise(across(c(candidates, added, added_A_pos, added_with_APOE,
                     added_prior_CDR_pos, cu_current, cu_extended), sum),
            .groups = "drop") %>%
  mutate(cohort = "Total", pct_increase = round(100 * added / cu_current, 1))

ext_out <- bind_rows(ext %>% mutate(cohort = as.character(cohort),
                                    pct_increase = round(100 * added / cu_current, 1)),
                     ext_total) %>%
  arrange(window, factor(cohort, levels = c(cohort_levels, "Total")))

cat("\n== Extended rule: participants added to the CU subset ==\n")
print(as.data.frame(ext_out), row.names = FALSE)

write.csv(ext_out, file.path(out_dir, "cdr_window_extension_check.csv"), row.names = FALSE)

# ---- 4. Draft sentence for the response (any-time window) ---------------------
tot_any <- ext_total %>% filter(as.character(window) == "first post-scan CDR, any time")
n_cand  <- tot_any$candidates
cat("\n== Draft sentence (fill-in from the any-time row; adjust if a window is chosen) ==\n")
cat(sprintf(paste0(
  "%d participants had no CDR within two years of their final scan and were therefore ",
  "excluded from the cognitively unimpaired analyses; %d of these had a CDR of 0 at their ",
  "first assessment after the scan (%d A+ at the final scan), which would increase the ",
  "cognitively unimpaired sample by %.1f%% (from %d to %d).\n"),
  n_cand, tot_any$added, tot_any$added_A_pos, tot_any$pct_increase,
  tot_any$cu_current, tot_any$cu_extended))
