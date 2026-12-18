# amytempos_runtime_summary.R
#
# Run-time summary for AMY-TEMPOS (for the Results): preprocessing, processing
# (SPM PET-only pipeline) and the full pipeline (preprocessing + processing, per
# scan), overall and by tracer.
#
# Note for interpretation: preprocessing time depends mainly on the input
# format: dynamic scans with more frames need more frame-wise steps (e.g.
# inter-frame realignment and summing), whereas scans supplied already summed
# (3D) or with few frames are quicker. Differences between tracers and cohorts
# therefore largely reflect acquisition and sharing formats, not the pipeline.
#
# Inputs (read only):
#   preproc / proc logs: participant_id, tracer, pet_age, processing_time (min), status
#   analysis dataset (optional matching): participant_id, tracer, pet_age
# Outputs: console tables, runtime_summary.csv, and a draft Results sentence.

library(tidyverse)

# ---- paths & settings --------------------------------------------------------
preproc_file  <- "R:/ResearchProjects/BetthauserR01-MultiBiomarkerTime/data/tables/derived/process/pet/all_pet_preproc_out_20261030.csv"
# Processing (proc) times: from the per-scan logs, collected by collect_proc_times.py
# (the processing_time column in all_pet_mrf_proc_out_*.csv repeats the
# preprocessing time, so it is not used)
proc_times_file <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/proc_times.csv"
analysis_file <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_finalfull_demog.csv"
out_dir       <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output"

MATCH_TO_ANALYSIS <- TRUE   # keep only scans in the analysis dataset (consistency)
AGE_TOL <- 0.01             # years; ages within this count as the same scan
TRACER_LEVELS <- c("FBB", "FBP", "FMM", "NAV4694", "PiB")

# ---- helpers -----------------------------------------------------------------
norm_tracer <- function(x) {
  u <- toupper(trimws(as.character(x)))
  case_when(grepl("1451|MK6240|MK-6240|PI2620|PI-2620|FTP|TAU|RO948|RO-948", u) ~ NA_character_,  # tau
            grepl("NAV|AZD4694", u)                       ~ "NAV4694",
            grepl("FMM|FLUTE", u)                         ~ "FMM",
            grepl("FBB|FLORBETABEN", u)                   ~ "FBB",
            grepl("FBP|AV45|AV-45|FLORBETAPIR", u)        ~ "FBP",
            grepl("PIB", u)                               ~ "PiB",
            TRUE                                          ~ NA_character_)
}

read_log <- function(path, step) {
  d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                fileEncoding = "UTF-8-BOM")
  names(d) <- tolower(trimws(names(d)))
  # Status column: "status" in the processing log, "status_pre_process" in the
  # preprocessing log; use whichever is present.
  status_col <- intersect(c("status", "status_pre_process"), names(d))[1]
  if (is.na(status_col))
    stop(path, ": no status column (looked for 'status' and 'status_pre_process')")
  d$status <- d[[status_col]]
  need <- c("participant_id", "tracer", "pet_age", "processing_time")
  if (length(setdiff(need, names(d))))
    stop(path, " is missing: ", paste(setdiff(need, names(d)), collapse = ", "))
  n_all <- nrow(d)
  d <- d %>%
    mutate(status = tolower(trimws(status)),
           tracer_raw = tracer,
           tracer = norm_tracer(tracer),
           pet_age = suppressWarnings(as.numeric(pet_age)),
           processing_time = suppressWarnings(as.numeric(processing_time)),
           participant_id = trimws(as.character(participant_id)))
  cat(sprintf("\n[%s] status column '%s': %s\n", step, status_col,
              paste(names(table(d$status)), table(d$status), sep = " = ", collapse = ", ")))
  cat(sprintf("[%s] %d rows; %d status = success; %d of those amyloid tracers\n", step,
              n_all, sum(d$status == "success"),
              sum(d$status == "success" & !is.na(d$tracer))))
  other <- unique(d$tracer_raw[d$status == "success" & is.na(d$tracer)])
  if (length(other)) cat("  excluded tracer labels:", paste(other, collapse = ", "), "\n")
  d <- d %>% filter(status == "success", !is.na(tracer), !is.na(pet_age),
                    !is.na(processing_time))
  # One row per scan: if a scan was run successfully more than once (e.g. a
  # rerun after QC), keep the last row in the log and report how many.
  d <- d %>% mutate(age_key = round(pet_age, 2), row = row_number())
  dup <- d %>% count(participant_id, tracer, age_key) %>% filter(n > 1)
  if (nrow(dup)) cat(sprintf("  %d scans with more than one successful run: last row kept\n", nrow(dup)))
  d %>% group_by(participant_id, tracer, age_key) %>% slice_max(row, n = 1) %>% ungroup() %>%
    select(participant_id, tracer, pet_age, age_key, minutes = processing_time)
}

# Processing times from collect_proc_times.py (completed logs only)
read_proc_times <- function(path) {
  d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                colClasses = c(participant_id = "character", age_dir = "character"))
  cat(sprintf("\n[processing] %d logs; %d completed; %d completed with amyloid tracers\n",
              nrow(d), sum(d$completed %in% c(TRUE, "True")),
              sum(d$completed %in% c(TRUE, "True") & !is.na(norm_tracer(d$tracer)))))
  other <- unique(d$tracer[d$completed %in% c(TRUE, "True") & is.na(norm_tracer(d$tracer))])
  if (length(other)) cat("  excluded tracer labels:", paste(other, collapse = ", "), "\n")
  d %>%
    filter(completed %in% c(TRUE, "True")) %>%
    transmute(participant_id = trimws(participant_id),
              tracer = norm_tracer(tracer),
              pet_age = as.numeric(pet_age),
              minutes = as.numeric(minutes)) %>%
    filter(!is.na(tracer), !is.na(pet_age), !is.na(minutes)) %>%
    mutate(age_key = round(pet_age, 2)) %>%
    distinct(participant_id, tracer, age_key, .keep_all = TRUE) %>%
    select(participant_id, tracer, pet_age, age_key, minutes)
}

# Match two scan tables on participant + tracer + age (within AGE_TOL)
match_scans <- function(a, b, suffix = c("_a", "_b")) {
  inner_join(a, b, by = c("participant_id", "tracer"), suffix = suffix,
             relationship = "many-to-many") %>%
    filter(abs(.data[[paste0("pet_age", suffix[1])]] - .data[[paste0("pet_age", suffix[2])]]) <= AGE_TOL)
}

summ <- function(x) {
  tibble(n = length(x), mean = mean(x), sd = sd(x), median = median(x),
         q1 = quantile(x, 0.25, names = FALSE), q3 = quantile(x, 0.75, names = FALSE),
         min = min(x), max = max(x))
}

# ---- data --------------------------------------------------------------------
pre  <- read_log(preproc_file, "preprocessing")
proc <- read_proc_times(proc_times_file)

if (MATCH_TO_ANALYSIS) {
  ana <- read.csv(analysis_file, stringsAsFactors = FALSE, check.names = FALSE,
                  fileEncoding = "UTF-8-BOM")
  names(ana) <- tolower(trimws(names(ana)))
  ana <- ana %>%
    transmute(participant_id = trimws(as.character(participant_id)),
              tracer = norm_tracer(tracer),
              pet_age = suppressWarnings(as.numeric(pet_age))) %>%
    filter(!is.na(tracer), !is.na(pet_age)) %>%
    distinct(participant_id, tracer, age_key = round(pet_age, 2), .keep_all = TRUE)
  cat(sprintf("\n[analysis dataset] %d unique amyloid scans\n", nrow(ana)))
  keep_in <- function(d, step) {
    m <- match_scans(d, ana %>% select(-age_key), suffix = c("", "_ana")) %>%
      distinct(participant_id, tracer, age_key, .keep_all = TRUE) %>%
      select(names(d))
    cat(sprintf("  %s: %d of %d scans matched to the analysis dataset\n",
                step, nrow(m), nrow(d)))
    m
  }
  pre  <- keep_in(pre, "preprocessing")
  proc <- keep_in(proc, "processing")
}

full <- match_scans(pre, proc, suffix = c("_pre", "_proc")) %>%
  distinct(participant_id, tracer, age_key_pre, .keep_all = TRUE) %>%
  transmute(participant_id, tracer, minutes = minutes_pre + minutes_proc)
cat(sprintf("\n[full pipeline] %d scans with both preprocessing and processing times\n", nrow(full)))

# ---- summaries ---------------------------------------------------------------
steps <- bind_rows(pre  %>% mutate(step = "Preprocessing"),
                   proc %>% mutate(step = "Processing (SPM PET-only)"),
                   full %>% mutate(step = "Full pipeline")) %>%
  mutate(step = factor(step, levels = c("Preprocessing", "Processing (SPM PET-only)", "Full pipeline")),
         tracer = factor(tracer, levels = TRACER_LEVELS))

overall <- steps %>% group_by(step) %>% reframe(summ(minutes)) %>% mutate(tracer = "All")
by_tracer <- steps %>% group_by(step, tracer) %>% reframe(summ(minutes)) %>%
  mutate(tracer = as.character(tracer))
res <- bind_rows(overall, by_tracer) %>%
  arrange(step, factor(tracer, levels = c("All", TRACER_LEVELS))) %>%
  relocate(step, tracer)

show <- res %>%
  mutate(`mean (SD)`      = sprintf("%.1f (%.1f)", mean, sd),
         `median [IQR]`   = sprintf("%.1f [%.1f-%.1f]", median, q1, q3),
         range            = sprintf("%.1f-%.1f", min, max)) %>%
  select(step, tracer, n, `mean (SD)`, `median [IQR]`, range)
cat("\nRun time per scan (minutes)\n")
print(as.data.frame(show), row.names = FALSE)

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(res, file.path(out_dir, "runtime_summary.csv"), row.names = FALSE)

# ---- draft Results sentence ----------------------------------------------------
fmt <- function(s) {
  r <- filter(res, step == s, tracer == "All")
  sprintf("median %.1f min (IQR %.1f-%.1f; range %.1f-%.1f; mean %.1f, SD %.1f)",
          r$median, r$q1, r$q3, r$min, r$max, r$mean, r$sd)
}
cat("\nDraft sentence (add hardware: CPU, cores/threads, and whether scans ran in parallel):\n")
cat(sprintf(paste0(
  "Per scan, preprocessing took a %s, and PET-only processing a %s, ",
  "giving a %s for the full pipeline. Preprocessing time depended mainly on the input ",
  "format, with dynamic scans with more frames taking longer than scans supplied as ",
  "summed or few-frame images.\n"),
  fmt("Preprocessing"), fmt("Processing (SPM PET-only)"), fmt("Full pipeline")))
