###########################################################
# Load and merge SILA Bootstrap outputs
# Covers three stratification schemes from three MATLAB scripts:
#
#   1. sila_central_local_bootstrap_cohort.m
#      Naming: {proc}_{cohort}_{file_type}.csv
#      e.g.   central_adni_boot_tsila.csv
#
#   2. sila_central_local_bootstrap_tracer.m
#      Naming: {proc}_{tracer}_{file_type}.csv
#      e.g.   central_fbp_boot_tsila.csv
#
#   3. sila_central_local_bootstrap_cohort_tracer.m
#      Naming: {proc}_{cohort}_{tracer}_{file_type}.csv
#      e.g.   central_oasis_pib_boot_tsila.csv
#
# Also loads full-sample (non-bootstrapped) SILA fits.
# Naming mirrors the bootstrap convention but uses "full" file types:
#
#   4. cohort full-sample
#      Naming: {proc}_{cohort}_full_{file_type}.csv
#      e.g.   central_adni_full_tsila.csv
#
#   5. tracer full-sample
#      Naming: {proc}_{tracer}_full_{file_type}.csv
#      e.g.   central_fbp_full_tsila.csv
#
#   6. cohort_tracer full-sample
#      Naming: {proc}_{cohort}_{tracer}_full_{file_type}.csv
#      e.g.   central_oasis_pib_full_tsila.csv
#
# File types loaded:
#   Bootstrap : boot_tsila, boot_tdrs, boot_onsets, boot_data, ci_table, boot_gmm
#   Full      : full_tsila, full_tdrs, full_onsets, full_gmm
#
# boot_gmm / full_gmm are produced when the MATLAB pipeline runs with
# use_gmm = true, and store the per-replicate (or full-sample) GMM
# parameters and the derived threshold.
#
# Load flags
# ----------
# LOAD_BOOT_DATA / LOAD_BOOT_ONSETS allow skipping the two bulky tables
# when SILA_hybrid_bootstrap was run with save_boot_data=false /
# save_boot_onsets=false (manuscript-scale runs at B = 500-1000).
# Defaults are TRUE to preserve previous behaviour.
#
# Author: Will Coath
# Date:   2026-04-30
###########################################################

library(dplyr)
library(readr)
library(purrr)
library(tidyr)

# =========================================================================
# 0.  BASE DIRECTORY
# =========================================================================
base_dir <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/boot_gmm_run1"

# =========================================================================
# 1.  SHARED DIMENSION VECTORS
# =========================================================================
prefix <- "studycomp"
procs      <- c("wc","wcwm")
cohorts    <- c("adni", "oasis", "wisc", "noadni")
tracers    <- c("fbp", "pib", "fbb")

cohort_tracer_combos <- c(
  "adni_fbp",
  "adni_fbb",
  "oasis_pib",
  "oasis_fbp",
  "wisc_pib"
)

# ---- Load flags ---------------------------------------------------------
# Skip bulky outputs from manuscript-scale bootstraps (save_boot_data=false
# / save_boot_onsets=false in MATLAB). Defaults preserve original behaviour.
LOAD_BOOT_DATA   <- TRUE
LOAD_BOOT_ONSETS <- TRUE

boot_file_types <- c("boot_tsila", "boot_tdrs", "ci_table", "boot_gmm")
if (LOAD_BOOT_ONSETS) boot_file_types <- c(boot_file_types, "boot_onsets")
if (LOAD_BOOT_DATA)   boot_file_types <- c(boot_file_types, "boot_data")

full_file_types <- c("full_tsila", "full_tdrs", "full_onsets", "full_gmm")

# =========================================================================
# 2.  BUILD BOOTSTRAP FILE GRIDS
#     strat_label = the middle portion of the filename between {proc}_ and
#     _{file_type}, so the constructor is always:
#       paste0(proc, "_", strat_label, "_", file_type, ".csv")
# =========================================================================

# ---- Scheme 1: by cohort ------------------------------------------------
grid_boot_cohort <- expand.grid(
  proc        = procs,
  strat_label = cohorts,
  file_type   = boot_file_types,
  stringsAsFactors = FALSE
) %>%
  mutate(
    scheme = "cohort",
    cohort = toupper(strat_label),
    tracer = NA_character_
  )

# ---- Scheme 2: by tracer ------------------------------------------------
grid_boot_tracer <- expand.grid(
  proc        = procs,
  strat_label = tracers,
  file_type   = boot_file_types,
  stringsAsFactors = FALSE
) %>%
  mutate(
    scheme = "tracer",
    cohort = NA_character_,
    tracer = toupper(strat_label)
  )

# ---- Scheme 3: by cohort x tracer ---------------------------------------
grid_boot_cohort_tracer <- expand.grid(
  proc        = procs,
  strat_label = cohort_tracer_combos,
  file_type   = boot_file_types,
  stringsAsFactors = FALSE
) %>%
  mutate(
    scheme = "cohort_tracer",
    cohort = toupper(sub("_.*", "", strat_label)),
    tracer = toupper(sub(".*_", "", strat_label))
  )

# ---- Combine and build filepaths ----------------------------------------
boot_file_grid <- bind_rows(
  grid_boot_cohort,
  grid_boot_tracer,
  grid_boot_cohort_tracer
) %>%
  mutate(
    filename = paste0(prefix,"_",proc, "_", strat_label, "_", file_type, ".csv"),
    filepath = file.path(base_dir, filename)
  )

cat(sprintf("Total bootstrap files expected: %d\n", nrow(boot_file_grid)))

# =========================================================================
# 3.  BUILD FULL-SAMPLE FILE GRIDS
#     Same strat_label logic as bootstrap; file_type is full_tsila etc.
# =========================================================================

# ---- Cohort full-sample -------------------------------------------------
grid_full_cohort <- expand.grid(
  proc        = procs,
  strat_label = cohorts,
  file_type   = full_file_types,
  stringsAsFactors = FALSE
) %>%
  mutate(
    scheme = "cohort",
    cohort = toupper(strat_label),
    tracer = NA_character_
  )

# ---- Tracer full-sample -------------------------------------------------
grid_full_tracer <- expand.grid(
  proc        = procs,
  strat_label = tracers,
  file_type   = full_file_types,
  stringsAsFactors = FALSE
) %>%
  mutate(
    scheme = "tracer",
    cohort = NA_character_,
    tracer = toupper(strat_label)
  )

# ---- Cohort x tracer full-sample ----------------------------------------
grid_full_cohort_tracer <- expand.grid(
  proc        = procs,
  strat_label = cohort_tracer_combos,
  file_type   = full_file_types,
  stringsAsFactors = FALSE
) %>%
  mutate(
    scheme = "cohort_tracer",
    cohort = toupper(sub("_.*", "", strat_label)),
    tracer = toupper(sub(".*_", "", strat_label))
  )

# ---- Combine and build filepaths ----------------------------------------
full_file_grid <- bind_rows(
  grid_full_cohort,
  grid_full_tracer,
  grid_full_cohort_tracer
) %>%
  mutate(
    filename = paste0(prefix,"_",proc, "_", strat_label, "_", file_type, ".csv"),
    filepath = file.path(base_dir, filename)
  )

cat(sprintf("Total full-sample files expected: %d\n", nrow(full_file_grid)))

# =========================================================================
# 4.  SHARED READER HELPER
#     Works for both bootstrap and full-sample files — the only difference
#     is which file_type strings are expected, handled by the grids above.
# =========================================================================
read_sila_file <- function(filepath, proc, cohort, tracer, scheme, file_type) {
  if (!file.exists(filepath)) {
    warning(sprintf("File not found, skipping: %s", basename(filepath)))
    return(NULL)
  }
  read_csv(filepath, show_col_types = FALSE) %>%
    mutate(
      proc        = proc,
      cohort      = cohort,
      tracer      = tracer,
      scheme      = scheme,
      file_type   = file_type,
      source_file = basename(filepath)
    )
}

# =========================================================================
# 5.  READ ALL BOOTSTRAP FILES
# =========================================================================
all_boot_data <- pmap_dfr(
  list(
    filepath  = boot_file_grid$filepath,
    proc      = boot_file_grid$proc,
    cohort    = boot_file_grid$cohort,
    tracer    = boot_file_grid$tracer,
    scheme    = boot_file_grid$scheme,
    file_type = boot_file_grid$file_type
  ),
  read_sila_file
)

cat("\nBootstrap files successfully loaded:\n")
all_boot_data %>%
  count(scheme, proc, cohort, tracer, file_type) %>%
  arrange(scheme, proc, cohort, tracer, file_type) %>%
  print(n = Inf)

# =========================================================================
# 6.  READ ALL FULL-SAMPLE FILES
# =========================================================================
all_full_data <- pmap_dfr(
  list(
    filepath  = full_file_grid$filepath,
    proc      = full_file_grid$proc,
    cohort    = full_file_grid$cohort,
    tracer    = full_file_grid$tracer,
    scheme    = full_file_grid$scheme,
    file_type = full_file_grid$file_type
  ),
  read_sila_file
)

cat("\nFull-sample files successfully loaded:\n")
all_full_data %>%
  count(scheme, proc, cohort, tracer, file_type) %>%
  arrange(scheme, proc, cohort, tracer, file_type) %>%
  print(n = Inf)

# =========================================================================
# 7.  SEPARATE INTO NAMED OUTPUT OBJECTS BY FILE TYPE
# =========================================================================
drop_all_na_cols <- function(df) {
  df[, !sapply(df, function(x) all(is.na(x))), drop = FALSE]
}

# ---- Bootstrap objects --------------------------------------------------
boot_tsila <- all_boot_data %>%
  filter(file_type == "boot_tsila") %>%
  select(-file_type) %>%
  drop_all_na_cols()

boot_tdrs <- all_boot_data %>%
  filter(file_type == "boot_tdrs") %>%
  select(-file_type) %>%
  drop_all_na_cols()

ci_table <- all_boot_data %>%
  filter(file_type == "ci_table") %>%
  select(-file_type) %>%
  drop_all_na_cols()

# Per-replicate GMM parameters (empty tibble if MATLAB ran with use_gmm = false).
boot_gmm <- all_boot_data %>%
  filter(file_type == "boot_gmm") %>%
  select(-file_type) %>%
  drop_all_na_cols()

# boot_onsets / boot_data only loaded when their respective LOAD_* flag is on.
boot_onsets <- if (LOAD_BOOT_ONSETS) {
  all_boot_data %>%
    filter(file_type == "boot_onsets") %>%
    select(-file_type) %>%
    drop_all_na_cols()
} else {
  tibble()
}

boot_data <- if (LOAD_BOOT_DATA) {
  all_boot_data %>%
    filter(file_type == "boot_data") %>%
    select(-file_type) %>%
    drop_all_na_cols()
} else {
  tibble()
}

# ---- Full-sample objects ------------------------------------------------
full_tsila <- all_full_data %>%
  filter(file_type == "full_tsila") %>%
  select(-file_type) %>%
  drop_all_na_cols()

full_tdrs <- all_full_data %>%
  filter(file_type == "full_tdrs") %>%
  select(-file_type) %>%
  drop_all_na_cols()

full_onsets <- all_full_data %>%
  filter(file_type == "full_onsets") %>%
  select(-file_type) %>%
  drop_all_na_cols()

full_gmm <- all_full_data %>%
  filter(file_type == "full_gmm") %>%
  select(-file_type) %>%
  drop_all_na_cols()

# =========================================================================
# 8.  SAVE COMBINED OUTPUTS
# =========================================================================
write_csv(boot_tsila,  file.path(base_dir, "studycomp_combined_boot_tsila.csv"))
write_csv(boot_tdrs,   file.path(base_dir, "studycomp_combined_boot_tdrs.csv"))
write_csv(ci_table,    file.path(base_dir, "studycomp_combined_ci_table.csv"))
if (nrow(boot_gmm) > 0)
  write_csv(boot_gmm,  file.path(base_dir, "studycomp_combined_boot_gmm.csv"))

if (LOAD_BOOT_ONSETS && nrow(boot_onsets) > 0)
  write_csv(boot_onsets, file.path(base_dir, "studycomp_combined_boot_onsets.csv"))
if (LOAD_BOOT_DATA && nrow(boot_data) > 0)
  write_csv(boot_data,   file.path(base_dir, "studycomp_combined_boot_data.csv"))

write_csv(full_tsila,  file.path(base_dir, "studycomp_combined_full_tsila.csv"))
write_csv(full_tdrs,   file.path(base_dir, "studycomp_combined_full_tdrs.csv"))
write_csv(full_onsets, file.path(base_dir, "studycomp_combined_full_onsets.csv"))
if (nrow(full_gmm) > 0)
  write_csv(full_gmm,  file.path(base_dir, "studycomp_combined_full_gmm.csv"))

cat("\nDone. Combined files written to:\n", base_dir, "\n")
