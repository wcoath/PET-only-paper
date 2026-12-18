# template_overlap_sensitivity.R
#
# Repeats the Centiloid agreement statistics with MR-guided processing after
# excluding test-set scans that were used to build the AMY-TEMPOS templates.
#
# Reads (never modifies):
#   regional_values.csv          from compare_petonly_methods.py (one row per
#                                scan x method; reference method = "mrg")
#   overlap_same_scan.csv        from check_template_overlap.R
#   overlap_same_participant.csv from check_template_overlap.R
#
# Three subsets:
#   all             all 150 scans (should reproduce regional_agreement.csv)
#   excl_scan       template scans removed
#   excl_scan_pid   template scans and other scans of template participants removed
#
# Writes to out_dir (default ./template_overlap_check):
#   overlap_sensitivity_agreement.csv
#
# Usage (base R only):
#   Rscript template_overlap_sensitivity.R
#   Rscript template_overlap_sensitivity.R <regional_values.csv> <overlap_dir> <out_dir>

args <- commandArgs(trailingOnly = TRUE)
rv_path     <- if (length(args) >= 1) args[1] else "S:/analyses/wcoath/evaluation_full/regional_values.csv"
overlap_dir <- if (length(args) >= 2) args[2] else "template_overlap_check"
out_dir     <- if (length(args) >= 3) args[3] else overlap_dir
REF <- "mrg"; THR <- 20; MARGIN <- 5; MARGIN_PCT <- 3
measures <- c("suvr_wc", "suvr_comp", "cl_wc", "cl_comp")
# SUVR measures are compared as in compare_petonly_methods.py: log ratio
# (method / MR-guided), reported in %, equivalence margin +/-3%; no status rows.

read_tab <- function(p) {
  if (!file.exists(p)) stop("File not found: ", p)
  d <- read.csv(p, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  names(d) <- tolower(trimws(names(d)))
  d
}

rv <- read_tab(rv_path)
need <- c("scan_id", "tracer", "method", measures)
miss <- setdiff(need, names(rv))
if (length(miss)) stop("Missing columns in ", rv_path, ": ", paste(miss, collapse = ", "))
rv$scan_id <- trimws(rv$scan_id)

ov_scan <- read_tab(file.path(overlap_dir, "overlap_same_scan.csv"))
ov_pid  <- read_tab(file.path(overlap_dir, "overlap_same_participant.csv"))
ids_scan <- trimws(ov_scan$scan_id)
ids_pid  <- trimws(ov_pid$scan_id)

all_ids <- unique(rv$scan_id)
cat("Scans in regional_values:", length(all_ids), "\n")
cat("Template scans found in regional_values:", sum(ids_scan %in% all_ids), "of", length(ids_scan), "\n")
cat("Same-participant scans found:", sum(ids_pid %in% all_ids), "of", length(ids_pid), "\n")
if (any(!ids_scan %in% all_ids) || any(!ids_pid %in% all_ids))
  warning("Some overlap scan_ids are not in regional_values.csv: check ID formats.")

subsets <- list(all = character(0),
                excl_scan = ids_scan,
                excl_scan_pid = c(ids_scan, ids_pid))

ccc <- function(x, y) {                     # same definition as the Python script
  mx <- mean(x); my <- mean(y)
  vx <- mean((x - mx)^2); vy <- mean((y - my)^2)
  2 * mean((x - mx) * (y - my)) / (vx + vy + (mx - my)^2)
}
kappa <- function(a, b) {
  po <- mean(a == b); pe <- mean(a) * mean(b) + (1 - mean(a)) * (1 - mean(b))
  if (pe < 1) (po - pe) / (1 - pe) else NA
}

methods <- setdiff(unique(rv$method), REF)
rows <- list()
for (sub_name in names(subsets)) {
  keep_ids <- setdiff(all_ids, subsets[[sub_name]])
  for (meas in measures) {
    ref <- rv[rv$method == REF & rv$scan_id %in% keep_ids, c("scan_id", "tracer", meas)]
    names(ref)[3] <- "x"
    for (m in methods) {
      mm <- rv[rv$method == m & rv$scan_id %in% keep_ids, c("scan_id", meas)]
      names(mm)[2] <- "y"
      w <- merge(ref, mm, by = "scan_id")
      w <- w[!is.na(w$x) & !is.na(w$y), ]
      for (g in c("all", sort(unique(w$tracer)))) {
        s <- if (g == "all") w else w[w$tracer == g, ]
        n <- nrow(s); if (n < 3) next
        is_suvr <- startsWith(meas, "suvr")
        d <- if (is_suvr) log(s$y / s$x) else s$y - s$x
        mg <- if (is_suvr) log(1 + MARGIN_PCT / 100) else MARGIN
        tf <- if (is_suvr) function(v) 100 * (exp(v) - 1) else identity
        b <- mean(d); sdd <- sd(d)
        tq <- qt(0.95, n - 1); se <- sdd / sqrt(n)
        p_tost <- max(pt((b + mg) / se, n - 1, lower.tail = FALSE),
                      pt((b - mg) / se, n - 1))
        pm <- s$x >= THR; pp <- s$y >= THR
        rows[[length(rows) + 1]] <- data.frame(
          subset = sub_name, measure = meas, group = g, method = m, n = n,
          unit = if (is_suvr) "%" else "CL",
          mean_ref = mean(s$x), bias = tf(b), sd_diff = sdd,
          loa_lower = tf(b - 1.96 * sdd), loa_upper = tf(b + 1.96 * sdd),
          ci90_low = tf(b - tq * se), ci90_high = tf(b + tq * se), tost_p = p_tost,
          equivalent = (b - tq * se > -mg) & (b + tq * se < mg),
          mae = if (is_suvr) mean(abs(100 * (s$y - s$x) / ((s$x + s$y) / 2))) else mean(abs(d)),
          pct_within_margin = if (is_suvr) 100 * mean(abs(exp(d) - 1) <= 0.05) else 100 * mean(abs(d) <= 5),
          ccc = ccc(s$x, s$y),
          n_pos_mr = if (is_suvr) NA else sum(pm), n_pos_method = if (is_suvr) NA else sum(pp),
          n_agree_20cl = if (is_suvr) NA else sum(pm == pp),
          pct_agree_20cl = if (is_suvr) NA else 100 * mean(pm == pp),
          kappa_20cl = if (is_suvr) NA else kappa(pm, pp), stringsAsFactors = FALSE)
      }
    }
  }
}
res <- do.call(rbind, rows)

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
outf <- file.path(out_dir, "overlap_sensitivity_agreement.csv")
write.csv(res, outf, row.names = FALSE)

# ---- console summary -------------------------------------------------------
show <- function(d) {
  d$bias_loa <- sprintf("%.1f (%.1f to %.1f)", d$bias, d$loa_lower, d$loa_upper)
  d$ci90 <- sprintf("%.1f to %.1f", d$ci90_low, d$ci90_high)
  d$status <- ifelse(is.na(d$n_agree_20cl), "",
                     sprintf("%d/%d (k=%.2f)", d$n_agree_20cl, d$n, d$kappa_20cl))
  print(d[, c("subset", "measure", "unit", "method", "n", "bias_loa", "ci90", "equivalent",
              "ccc", "mae", "status")], row.names = FALSE, digits = 3)
}
cat("\n=== Check: 'all' rows should match equivalence.csv / regional_agreement.csv for FMM spm ===\n")
show(res[res$subset == "all" & res$group == "FMM" & res$method == "spm", ])

cat("\n=== FMM and NAV4694, AMY-TEMPOS (spm) ===\n")
for (g in c("FMM", "NAV4694")) {
  cat("\n--", g, "--\n")
  show(res[res$group == g & res$method == "spm", ])
}
cat("\n=== All tracers pooled, all methods (R1.6 sensitivity) ===\n")
show(res[res$group == "all", ])
cat("\nWrote", normalizePath(outf), "\n")
