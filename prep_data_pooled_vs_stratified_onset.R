# prep data for pooled_vs_stratified_onset.Rmd
library(tidyverse)

demog.df <- read.csv("G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_studycomparison_demog.csv") %>%
  select(subid,participant_id,pet_age,cohort,tracer,proc,cl)


alignment_status <- demog.df %>%
  group_by(proc, subid) %>%
  slice_max(pet_age, n = 1, with_ties = FALSE) %>%   # most recent scan
  ungroup() %>%
  transmute(
    proc,
    subid,
    align_age       = pet_age,
    align_val       = cl,
    apos_at_align   = cl >= 20
  )



root_dir <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/stratified_paired_bootstrap_cohort_tracer_trunc/realign_full_sample"

df_study <- read.csv(paste0(root_dir,"/study_cohort_studycomp_fulldata_single_onsets.csv")) %>%
  mutate(proc = "Study-specific", stratifier = "cohort")
df_wc <- read.csv(paste0(root_dir,"/wc_cohort_studycomp_fulldata_single_onsets.csv")) %>%
  mutate(proc = "TEMPOS-WC", stratifier = "cohort")
df_wcwm <- read.csv(paste0(root_dir,"/wcwm_cohort_studycomp_fulldata_single_onsets.csv")) %>%
  mutate(proc = "TEMPOS-COMP", stratifier = "cohort")

df_cohort <- rbind(df_study,df_wc,df_wcwm)


df_study <- read.csv(paste0(root_dir,"/study_tracer_studycomp_fulldata_single_onsets.csv")) %>%
  mutate(proc = "Study-specific", stratifier = "tracer")
df_wc <- read.csv(paste0(root_dir,"/wc_tracer_studycomp_fulldata_single_onsets.csv")) %>%
  mutate(proc = "TEMPOS-WC", stratifier = "tracer")
df_wcwm <- read.csv(paste0(root_dir,"/wcwm_tracer_studycomp_fulldata_single_onsets.csv")) %>%
  mutate(proc = "TEMPOS-COMP", stratifier = "tracer")

df_tracer <- rbind(df_study,df_wc,df_wcwm)

combined.df <- rbind(df_cohort,df_tracer) 

cohort.out <- combined.df %>%
  filter(stratifier == "cohort") %>%
  rename(subid = orig_subid, cohort = stratum, est_onset_age_pooled = estaget0_pooled, est_onset_age_stratified = estaget0_strat) %>%
  left_join(.,alignment_status)

write.csv(cohort.out,paste0(root_dir,"/all_cohort_fulldata_single_onsets.csv"),row.names = F)
