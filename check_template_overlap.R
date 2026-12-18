# check_template_overlap.R
#
# Checks whether scans in the registration test set (R1.6 / R1.1) were also
# used to build the AMY-TEMPOS templates.
#
# Reads (never modifies):
#   templates : pet_templates_sampled.csv  (participant_id, pet_age, tracer)
#   test set  : scan_metrics.csv           (scan_id = {participant_id}_{age6}, tracer)
#               age6 = round(pet_age * 1000), zero-padded to 6 digits
#
# Writes (to a new output folder, default ./template_overlap_check):
#   overlap_summary_by_tracer.csv  counts per tracer
#   overlap_same_scan.csv          test scans that are template scans
#   overlap_same_participant.csv   test scans whose participant is in the
#                                  templates via a different scan
#   test_scans_parsed.csv          every test scan with parsed ID/age (for checking)
#
# Usage (base R only, no packages):
#   Rscript check_template_overlap.R
#   Rscript check_template_overlap.R <templates.csv> <scan_metrics.csv> <out_dir> [age_tol_years]

args <- commandArgs(trailingOnly = TRUE)
templates_path <- if (length(args) >= 1) args[1] else
  "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PET_templates/output_updated/pet_templates_sampled.csv"
test_path <- if (length(args) >= 2) args[2] else
  "S:/analyses/wcoath/evaluation_full/scan_metrics.csv"
out_dir <- if (length(args) >= 3) args[3] else "template_overlap_check"
# Two scans of the same participant and tracer count as the same scan if their
# ages differ by no more than this (years). age6 has 0.001-year resolution; the
# template CSV may store age with fewer decimals, so allow a little slack
# (0.01 y = ~3.7 days). Every match is reported with its age difference.
age_tol <- if (length(args) >= 4) as.numeric(args[4]) else 0.01

# ---- helpers ---------------------------------------------------------------

read_table <- function(path) {
  if (!file.exists(path)) stop("File not found: ", path)
  d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                fileEncoding = "UTF-8-BOM", na.strings = c("", "NA"))
  names(d) <- tolower(trimws(gsub("\ufeff", "", names(d))))
  d <- d[rowSums(!is.na(d) & d != "") > 0, , drop = FALSE]  # drop blank rows
  d
}

pick_col <- function(d, candidates, what, file) {
  hit <- candidates[candidates %in% names(d)]
  if (length(hit) == 0)
    stop("No ", what, " column in ", file, ". Columns found: ",
         paste(names(d), collapse = ", "))
  hit[1]
}

# Map tracer labels to FBB / FBP / FMM / NAV4694 / PiB (loose matching).
norm_tracer <- function(x) {
  u <- toupper(trimws(as.character(x)))
  out <- rep(NA_character_, length(u))
  out[grepl("NAV|AZD4694", u)]                    <- "NAV4694"
  out[grepl("FMM|FLUTE|VIZAMYL|GE067", u)]        <- "FMM"
  out[grepl("FBB|FLORBETABEN|NEURACEQ|AV1", u) &
      !grepl("AV1451", u)]                        <- "FBB"
  out[grepl("FBP|AV45|AV-45|FLORBETAPIR|AMYVID", u)] <- "FBP"
  out[grepl("PIB", u)]                            <- "PiB"
  out
}

norm_pid <- function(x) toupper(trimws(as.character(x)))

# ---- read templates --------------------------------------------------------

tmpl <- read_table(templates_path)
c_pid <- pick_col(tmpl, c("participant_id", "subject", "subject_id", "id"),
                  "participant ID", templates_path)
c_age <- pick_col(tmpl, c("pet_age", "age"), "age", templates_path)
c_trc <- pick_col(tmpl, c("tracer", "radiotracer"), "tracer", templates_path)

tmpl$pid_n    <- norm_pid(tmpl[[c_pid]])
tmpl$age_n    <- suppressWarnings(as.numeric(tmpl[[c_age]]))
tmpl$tracer_n <- norm_tracer(tmpl[[c_trc]])

cat("Templates file:", templates_path, "\n")
cat("  rows:", nrow(tmpl), "\n")
if (any(is.na(tmpl$tracer_n)))
  cat("  WARNING: unrecognized tracer labels (ignored):",
      paste(unique(tmpl[[c_trc]][is.na(tmpl$tracer_n)]), collapse = ", "), "\n")
if (any(is.na(tmpl$age_n)))
  cat("  WARNING:", sum(is.na(tmpl$age_n)), "rows with missing/non-numeric age\n")
cat("  template scans by tracer (compare with Table S1):\n")
print(table(tmpl$tracer_n, useNA = "ifany"))
cohort_col <- intersect(c("cohort", "study", "source", "dataset"), names(tmpl))
if (length(cohort_col) > 0) {
  cat("  by tracer x", cohort_col[1], ":\n")
  print(table(tmpl$tracer_n, tmpl[[cohort_col[1]]], useNA = "ifany"))
}

# ---- read test set ---------------------------------------------------------

tst <- read_table(test_path)
c_sid  <- pick_col(tst, c("scan_id", "subject", "scan"), "scan ID", test_path)
c_ttrc <- pick_col(tst, c("tracer", "group"), "tracer", test_path)

# scan_metrics has one row per scan x method: keep one row per scan.
tst <- unique(data.frame(scan_id = trimws(as.character(tst[[c_sid]])),
                         tracer_raw = tst[[c_ttrc]],
                         stringsAsFactors = FALSE))
tst$tracer_n <- norm_tracer(tst$tracer_raw)

# Split scan_id at the LAST underscore: participant IDs can contain
# underscores (e.g. ADNI 002_S_0413), the age part cannot.
ok <- grepl("^.+_[0-9]+$", tst$scan_id)
if (any(!ok)) {
  cat("WARNING: scan_id not of the form <participant>_<digits> (not matched):\n  ",
      paste(head(tst$scan_id[!ok], 10), collapse = ", "),
      if (sum(!ok) > 10) " ..." else "", "\n")
}
tst$pid_n <- ifelse(ok, norm_pid(sub("_[0-9]+$", "", tst$scan_id)), NA)
tst$age_n <- ifelse(ok, suppressWarnings(
  as.numeric(sub("^.*_([0-9]+)$", "\\1", tst$scan_id))) / 1000, NA)

cat("\nTest set file:", test_path, "\n")
cat("  unique scans:", nrow(tst), "\n")
print(table(tst$tracer_n, useNA = "ifany"))
dup <- duplicated(tst$scan_id)
if (any(dup)) cat("  WARNING: scan_id with more than one tracer label:",
                  paste(unique(tst$scan_id[dup]), collapse = ", "), "\n")

# ---- match -----------------------------------------------------------------

same_scan <- list()
same_pid  <- list()
for (i in seq_len(nrow(tst))) {
  if (is.na(tst$pid_n[i])) next
  cand <- tmpl[!is.na(tmpl$pid_n) & tmpl$pid_n == tst$pid_n[i], , drop = FALSE]
  if (nrow(cand) == 0) next
  d_age <- abs(cand$age_n - tst$age_n[i])
  is_same <- !is.na(cand$tracer_n) & cand$tracer_n == tst$tracer_n[i] &
             !is.na(d_age) & d_age <= age_tol
  if (any(is_same)) {
    j <- which(is_same)[which.min(d_age[is_same])]
    same_scan[[length(same_scan) + 1]] <- data.frame(
      scan_id = tst$scan_id[i], tracer = tst$tracer_n[i],
      test_age = tst$age_n[i], template_age = cand$age_n[j],
      age_diff_years = round(cand$age_n[j] - tst$age_n[i], 4),
      template_tracer_label = cand[[c_trc]][j], stringsAsFactors = FALSE)
  } else {
    same_pid[[length(same_pid) + 1]] <- data.frame(
      scan_id = tst$scan_id[i], tracer = tst$tracer_n[i], test_age = tst$age_n[i],
      template_scans = paste0(cand$tracer_n, "@", round(cand$age_n, 3),
                              collapse = "; "),
      min_abs_age_diff_years = suppressWarnings(round(min(d_age, na.rm = TRUE), 3)),
      stringsAsFactors = FALSE)
  }
}
same_scan <- if (length(same_scan)) do.call(rbind, same_scan) else
  data.frame(scan_id = character(), tracer = character())
same_pid <- if (length(same_pid)) do.call(rbind, same_pid) else
  data.frame(scan_id = character(), tracer = character())

# ---- summarise -------------------------------------------------------------

tracers <- sort(unique(na.omit(tst$tracer_n)))
summ <- data.frame(
  tracer = tracers,
  n_test_scans = sapply(tracers, function(t) sum(tst$tracer_n == t, na.rm = TRUE)),
  n_same_scan_in_templates = sapply(tracers, function(t) sum(same_scan$tracer == t)),
  n_same_participant_other_scan = sapply(tracers, function(t) sum(same_pid$tracer == t)),
  stringsAsFactors = FALSE)
summ$n_not_in_templates <- summ$n_test_scans - summ$n_same_scan_in_templates -
  summ$n_same_participant_other_scan
summ <- rbind(summ, data.frame(tracer = "all",
  n_test_scans = sum(summ$n_test_scans),
  n_same_scan_in_templates = sum(summ$n_same_scan_in_templates),
  n_same_participant_other_scan = sum(summ$n_same_participant_other_scan),
  n_not_in_templates = sum(summ$n_not_in_templates)))

cat("\n=== Overlap with template scans (age tolerance", age_tol, "years) ===\n")
print(summ, row.names = FALSE)
cat("\nn_same_scan_in_templates: same participant, same tracer, same age (within tolerance)\n")
cat("n_same_participant_other_scan: participant contributed a different scan to the templates\n")

# Near misses: same participant + tracer just outside the tolerance may be the
# same scan with a different age convention. Check these by eye.
if (nrow(same_pid) > 0) {
  near <- same_pid[!is.na(same_pid$min_abs_age_diff_years) &
                   same_pid$min_abs_age_diff_years <= 0.1, ]
  if (nrow(near) > 0) {
    cat("\nCHECK: same participant with a template scan within 0.1 years",
        "(could be the same scan if ages are recorded differently):\n")
    print(near, row.names = FALSE)
  }
}

# ---- write -----------------------------------------------------------------

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(summ, file.path(out_dir, "overlap_summary_by_tracer.csv"), row.names = FALSE)
write.csv(same_scan, file.path(out_dir, "overlap_same_scan.csv"), row.names = FALSE)
write.csv(same_pid, file.path(out_dir, "overlap_same_participant.csv"), row.names = FALSE)
write.csv(tst[, c("scan_id", "tracer_raw", "tracer_n", "pid_n", "age_n")],
          file.path(out_dir, "test_scans_parsed.csv"), row.names = FALSE)
cat("\nWrote results to:", normalizePath(out_dir), "\n")
