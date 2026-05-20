###########################################################
# Load and merge SILA outputs — APOE e4 status & Sex strata
#
# Companion to load_bootstrap_datasets_manuscript_studycomp.R, but for
# the APOE/sex-stratified MATLAB scripts:
#
#   1. sila_studycomp_fullsample_pooled_apoe_sex.m   (full-sample fits)
#   2. sila_studycomp_pooled_apoe_sex_bootstrap.m    (bootstrap + CI table)
#
# Those scripts write, for every combination of
#   stratum  in {female, male, carrier, noncarrier}
#   proc     in {wc, wcwm, study}
# files named:
#
#   FULL  : {stratum}_studycomp_{proc}_fulldata_pooled_full_tsila.csv
#           {stratum}_studycomp_{proc}_fulldata_pooled_full_tdrs.csv
#           {stratum}_studycomp_{proc}_fulldata_pooled_full_onsets.csv
#   BOOT  : {stratum}_studycomp_{proc}_fulldata_pooled_boot_tsila.csv
#           {stratum}_studycomp_{proc}_fulldata_pooled_boot_tdrs.csv
#   CI    : {stratum}_studycomp_{proc}_fulldata_pooled_ci_table.csv
#
# This loader stacks them into combined long tables with two added
# stratification columns:
#
#   scheme : "sex"  (female vs male)   or  "apoe" (carrier vs noncarrier)
#   group  : "Female" / "Male"  or  "Carrier" / "Non-carrier"
#
# plus the usual `proc` column. Combined outputs are written with an
# `_apoe_sex` infix so they never collide with the cohort/tracer
# combined files produced by the sibling loader.
#
# Combined outputs:
#   studycomp_apoe_sex_combined_boot_tsila.csv
#   studycomp_apoe_sex_combined_boot_tdrs.csv
#   studycomp_apoe_sex_combined_ci_table.csv
#   studycomp_apoe_sex_combined_full_tsila.csv
#   studycomp_apoe_sex_combined_full_tdrs.csv
#   studycomp_apoe_sex_combined_full_onsets.csv
#
# Author: Will Coath
# Date:   2026-05-17
###########################################################

library(dplyr)
library(readr)
library(purrr)
library(tidyr)

# =========================================================================
# 0.  BASE DIRECTORY
# =========================================================================
base_dir <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output"

# =========================================================================
# 1.  SHARED DIMENSION VECTORS
# =========================================================================
procs <- c("wc", "wcwm", "study")

# Map each MATLAB stratum prefix onto a scheme + a display group label.
# The MATLAB scripts write 'female', 'male', 'carrier', 'noncarrier'
# as the leading token of every filename.
strata_defs <- tibble::tribble(
  ~stratum,      ~scheme, ~group,
  "female",      "sex",   "Female",
  "male",        "sex",   "Male",
  "carrier",     "apoe",  "Carrier",
  "noncarrier",  "apoe",  "Non-carrier"
)

boot_file_types <- c("boot_tsila", "boot_tdrs", "ci_table")
full_file_types <- c("full_tsila", "full_tdrs", "full_onsets")

# =========================================================================
# 2.  BUILD FILE GRID
#     Filename pattern (note the leading stratum token):
#       {stratum}_studycomp_{proc}_fulldata_pooled_{file_type}.csv
# =========================================================================
build_grid <- function(file_types) {
  expand.grid(
    stratum   = strata_defs$stratum,
    proc      = procs,
    file_type = file_types,
    stringsAsFactors = FALSE
  ) %>%
    left_join(strata_defs, by = "stratum") %>%
    mutate(
      filename = paste0(stratum, "_studycomp_", proc,
                        "_fulldata_pooled_", file_type, ".csv"),
      filepath = file.path(base_dir, filename)
    )
}

boot_file_grid <- build_grid(boot_file_types)
full_file_grid <- build_grid(full_file_types)

cat(sprintf("Bootstrap/CI files expected: %d\n", nrow(boot_file_grid)))
cat(sprintf("Full-sample files expected:  %d\n", nrow(full_file_grid)))

# =========================================================================
# 3.  SHARED READER HELPER
# =========================================================================
read_sila_file <- function(filepath, proc, scheme, group, stratum, file_type) {
  if (!file.exists(filepath)) {
    warning(sprintf("File not found, skipping: %s", basename(filepath)))
    return(NULL)
  }
  read_csv(filepath, show_col_types = FALSE) %>%
    mutate(
      proc        = proc,
      scheme      = scheme,
      group       = group,
      stratum     = stratum,
      file_type   = file_type,
      source_file = basename(filepath)
    )
}

# =========================================================================
# 4.  READ ALL BOOT / CI FILES
# =========================================================================
all_boot_data <- pmap_dfr(
  list(
    filepath  = boot_file_grid$filepath,
    proc      = boot_file_grid$proc,
    scheme    = boot_file_grid$scheme,
    group     = boot_file_grid$group,
    stratum   = boot_file_grid$stratum,
    file_type = boot_file_grid$file_type
  ),
  read_sila_file
)

cat("\nBoot/CI files successfully loaded:\n")
all_boot_data %>%
  count(scheme, group, proc, file_type) %>%
  arrange(scheme, group, proc, file_type) %>%
  print(n = Inf)

# =========================================================================
# 5.  READ ALL FULL-SAMPLE FILES
# =========================================================================
all_full_data <- pmap_dfr(
  list(
    filepath  = full_file_grid$filepath,
    proc      = full_file_grid$proc,
    scheme    = full_file_grid$scheme,
    group     = full_file_grid$group,
    stratum   = full_file_grid$stratum,
    file_type = full_file_grid$file_type
  ),
  read_sila_file
)

cat("\nFull-sample files successfully loaded:\n")
all_full_data %>%
  count(scheme, group, proc, file_type) %>%
  arrange(scheme, group, proc, file_type) %>%
  print(n = Inf)

# =========================================================================
# 6.  SEPARATE INTO NAMED OUTPUT OBJECTS BY FILE TYPE
# =========================================================================
drop_all_na_cols <- function(df) {
  if (is.null(df) || nrow(df) == 0) return(df)
  df[, !sapply(df, function(x) all(is.na(x))), drop = FALSE]
}

split_by_type <- function(all_df, type) {
  all_df %>%
    filter(file_type == type) %>%
    select(-file_type) %>%
    drop_all_na_cols()
}

# ---- Bootstrap / CI objects --------------------------------------------
boot_tsila <- split_by_type(all_boot_data, "boot_tsila")
boot_tdrs  <- split_by_type(all_boot_data, "boot_tdrs")
ci_table   <- split_by_type(all_boot_data, "ci_table")

# ---- Full-sample objects ------------------------------------------------
full_tsila   <- split_by_type(all_full_data, "full_tsila")
full_tdrs    <- split_by_type(all_full_data, "full_tdrs")
full_onsets  <- split_by_type(all_full_data, "full_onsets")

# =========================================================================
# 7.  SAVE COMBINED OUTPUTS
# =========================================================================
write_csv(boot_tsila, file.path(base_dir, "studycomp_apoe_sex_combined_boot_tsila.csv"))
write_csv(boot_tdrs,  file.path(base_dir, "studycomp_apoe_sex_combined_boot_tdrs.csv"))
write_csv(ci_table,   file.path(base_dir, "studycomp_apoe_sex_combined_ci_table.csv"))

write_csv(full_tsila,  file.path(base_dir, "studycomp_apoe_sex_combined_full_tsila.csv"))
write_csv(full_tdrs,   file.path(base_dir, "studycomp_apoe_sex_combined_full_tdrs.csv"))
write_csv(full_onsets, file.path(base_dir, "studycomp_apoe_sex_combined_full_onsets.csv"))

cat("\nDone. APOE/sex combined files written to:\n", base_dir, "\n")
