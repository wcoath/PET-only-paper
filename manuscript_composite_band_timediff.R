###############################################################################
# manuscript_composite_band_timediff.R
#
# Builds ONE manuscript figure: a 3 (processing pipeline) x 4 (row) grid.
#
#   Columns : Study-specific | TEMPOS-WC | TEMPOS-COMP
#   Row 1   : SILA value-vs-time band              (stratified by COHORT)
#   Row 2   : time difference at fixed value        (stratified by COHORT)
#   Row 3   : SILA value-vs-time band              (stratified by TRACER)
#   Row 4   : time difference at fixed value        (stratified by TRACER)
#
# Rows 1/3 (bands)  reproduce plot_tsila_tdrs_replicate_curves_*.R:
#     single-run central line + 95% paired-bootstrap percentile band.
#
# Rows 2/4 (diffs)  reproduce the "tsila_value" (A2) analysis from
#     analyse_curve_differences_cohort_tracer.R VERBATIM: each stratum curve
#     is inverted to time(value); the SAME-replicate pooled curve is
#     subtracted at each Centiloid; the band is the 2.5/97.5 percentile of
#     those paired differences. The central line is the single-run point
#     estimate (falling back to the bootstrap median), and every grid point
#     beyond the single-run modelled range is masked (attach_single_estimate).
#     Points mark where the bootstrap 95% CI excludes zero.
#
# Both row families read the SAME tsila files, so nothing new is computed
# relative to the source scripts:
#   <proc>_<strata>_studycomp_fulldata_paired_boot_tsila.csv   (bootstrap)
#   <proc>_<strata>_studycomp_fulldata_single_tsila.csv        (point estimate)
#
# Everything you would normally tweak lives in section 1 (CONFIG).
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(purrr)
  library(ggplot2); library(patchwork); library(scales); library(grid)
})

# ============================ 1. CONFIG ======================================

boot_dir   <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/stratified_paired_bootstrap_cohort_tracer_trunc"
single_dir <- boot_dir   # single-run files live alongside the bootstrap output
out_file   <- file.path(boot_dir, "R_analysis", "composite_band_timediff.png")

pos_threshold <- 20      # A+ threshold in Centiloid; t = 0 on the SILA curve

# Column order (left -> right) and their display labels.
proc_tags   <- c("study", "wc", "wcwm")
proc_labels <- c(study = "Study-specific", wc = "TEMPOS-WC", wcwm = "TEMPOS-COMP")

# Okabe-Ito palettes. COHORT matches both source scripts; for TRACER we use
# the sky-blue FBB from the tsila-curves script (#56B4E9) rather than the
# green FBB in the curve-differences script (#009E73), so FBB never collides
# with WISC's green and the band/diff rows share one legend per stratifier.
COHORT_COLS <- c(ADNI = "#0072B2", OASIS = "#D55E00", WISC = "#009E73")
TRACER_COLS <- c(FBP  = "#CC79A7", PiB   = "#E69F00", FBB  = "#56B4E9")
STRATA_PALETTES <- list(cohort = COHORT_COLS, tracer = TRACER_COLS)
STRATA_NAMES    <- c(cohort = "Cohort", tracer = "Tracer")
POOLED_COL      <- "#4D4D4D"

# --- band rows (1/3) axis windows + grid ------------------------------------
band_xlim   <- c(-20, 40)    # x: time from threshold (years)
band_ylim   <- c(-10, 220)   # y: Centiloid
adtime_step <- 0.25          # interpolation step for the value-vs-time band

# --- diff rows (2/4): from analyse_curve_differences_cohort_tracer.R --------
# Canonical value grid there was seq(20, 200, by = 10). A finer step only
# densifies the ribbon; the difference values at the shared 10-CL points are
# identical, so "the result doesn't change".
value_grid   <- seq(20, 200, by = 10)   # Centiloid query grid
diff_xlim    <- c(20, 200)             # plotted x window (mask trims the tail)
diff_ylim    <- c(-10, 10)             # = FIXED_Y_LIMITS[["years"]] in source
SHOW_SIG_POINTS <- TRUE                # dot where bootstrap 95% CI excludes 0

# --- shared ------------------------------------------------------------------
min_coverage <- 0.10       # mask a query point below this replicate fraction
adtime_grid  <- seq(band_xlim[1], band_xlim[2], by = adtime_step)

fig_size <- c(width = 12, height = 13)   # inches
fig_dpi  <- 300

# Left-hand vertical row-group labels: first spans rows 1-2, second spans rows
# 3-4. row_label_width is the label column's width relative to one panel column
# (increase if the rotated text looks clipped); row_label_size is its font size.
row_group_labels <- c("By Cohort", "By Tracer")
row_label_width  <- 0.08
row_label_size   <- 15

# Bold block letters shown in the top-left of each block ("A" over the cohort
# block, "B" over the tracer block).
panel_tags     <- c("A", "B")
panel_tag_size <- 18

# ============================ 2. LOADERS =====================================
# Return the raw tsila table (model column left as-is: "pooled" + strata).

load_tsila <- function(dir, fname) {
  fp <- file.path(dir, fname)
  if (!file.exists(fp)) { message("Missing: ", basename(fp)); return(NULL) }
  df <- read_csv(fp, show_col_types = FALSE)
  if (!"model" %in% names(df)) { message("No model column: ", basename(fp)); return(NULL) }
  df
}
load_boot   <- function(pt, st) load_tsila(boot_dir,
  sprintf("%s_%s_studycomp_fulldata_paired_boot_tsila.csv", pt, st))
load_single <- function(pt, st) load_tsila(single_dir,
  sprintf("%s_%s_studycomp_fulldata_single_tsila.csv", pt, st))

# ============================ 3. SHARED HELPERS ==============================

# Linear interpolation; NA outside the modelled range (no extrapolation).
interp_safe <- function(x, y, xout) {
  ok <- !is.na(x) & !is.na(y); x <- x[ok]; y <- y[ok]
  if (length(unique(x)) < 2) return(rep(NA_real_, length(xout)))
  approx(x, y, xout = xout, rule = 1, ties = "ordered")$y
}

# Stratum levels present in a raw tsila table, in palette order.
strata_levels_of <- function(df, st) {
  present <- setdiff(unique(df$model), c("pooled", "Pooled"))
  intersect(names(STRATA_PALETTES[[st]]), present)
}

# ============================ 4. BAND ROWS (1/3) =============================
# Value-vs-time 95% band, one ribbon per model, from the paired bootstrap.

band_val_time <- function(bt) {
  bt <- bt %>% mutate(model = ifelse(model == "pooled", "Pooled", as.character(model)))
  B  <- dplyr::n_distinct(bt$bootstrap)
  bt %>%
    select(bootstrap, model, adtime, val) %>%
    arrange(model, bootstrap, adtime) %>%
    group_by(model, bootstrap) %>%
    summarise(x = list(adtime_grid),
              y = list(interp_safe(adtime, val, adtime_grid)), .groups = "drop") %>%
    unnest(c(x, y)) %>%
    group_by(model, x) %>%
    summarise(cov     = sum(!is.na(y)) / B,
              lower_y = quantile(y, 0.025, na.rm = TRUE),
              upper_y = quantile(y, 0.975, na.rm = TRUE), .groups = "drop") %>%
    mutate(across(c(lower_y, upper_y), ~ if_else(cov < min_coverage, NA_real_, .x)))
}
single_val_time <- function(ss) {
  ss %>%
    mutate(model = ifelse(model == "pooled", "Pooled", as.character(model))) %>%
    transmute(model, x = adtime, y = val) %>%
    filter(!is.na(x), !is.na(y))
}

# ============================ 5. DIFF ROWS (2/4) =============================
# Ported verbatim (trimmed to the tsila_value / A2 case) from
# analyse_curve_differences_cohort_tracer.R.

# Bootstrap paired diff (stratified - pooled) at each grid point per replicate.
paired_diff_at_grid_generic <- function(bt, qgrid, x_col, y_col) {
  per_replicate <- bt %>%
    select(bootstrap, model, all_of(c(x_col, y_col))) %>%
    arrange(bootstrap, model, .data[[x_col]]) %>%
    group_by(bootstrap, model) %>%
    summarise(grid_x = list(qgrid),
              grid_y = list(interp_safe(.data[[x_col]], .data[[y_col]], qgrid)),
              .groups = "drop") %>%
    unnest(c(grid_x, grid_y)) %>%
    rename(qpoint = grid_x, value = grid_y)

  pooled     <- per_replicate %>% filter(model == "pooled") %>%
    select(bootstrap, qpoint, y_pooled = value)
  stratified <- per_replicate %>% filter(model != "pooled") %>%
    rename(level = model, y_strat = value)

  inner_join(stratified, pooled, by = c("bootstrap", "qpoint")) %>%
    mutate(diff = y_strat - y_pooled) %>%
    select(bootstrap, level, qpoint, y_pooled, y_strat, diff)
}

# Single-run paired diff (no bootstrap column): the point estimate.
paired_diff_at_grid_single <- function(ss, qgrid, x_col, y_col) {
  if (is.null(ss) || nrow(ss) == 0) return(NULL)
  pooled <- ss %>% filter(model == "pooled") %>% arrange(.data[[x_col]])
  if (nrow(pooled) < 2) return(NULL)
  pooled_y <- interp_safe(pooled[[x_col]], pooled[[y_col]], qgrid)
  strat_levels <- setdiff(unique(ss$model), "pooled")
  if (length(strat_levels) == 0) return(NULL)
  map_dfr(strat_levels, function(lv) {
    sub <- ss %>% filter(model == lv) %>% arrange(.data[[x_col]])
    sy  <- if (nrow(sub) < 2) NA_real_ else interp_safe(sub[[x_col]], sub[[y_col]], qgrid)
    tibble(level = lv, qpoint = qgrid,
           y_pooled_single = pooled_y, y_strat_single = sy,
           diff_single = sy - pooled_y)
  })
}

# Aggregate paired diffs across replicates; coverage-mask + CI-excludes-zero.
aggregate_paired_diff <- function(pd, min_cov = min_coverage) {
  pd %>%
    group_by(level, qpoint) %>%
    summarise(n_rep_total  = n(),
              n_rep_paired = sum(!is.na(diff)),
              coverage     = n_rep_paired / n_rep_total,
              median_diff  = median(diff, na.rm = TRUE),
              lower_diff   = quantile(diff, 0.025, na.rm = TRUE),
              upper_diff   = quantile(diff, 0.975, na.rm = TRUE), .groups = "drop") %>%
    mutate(across(c(median_diff, lower_diff, upper_diff),
                  ~ if_else(coverage < min_cov, NA_real_, .x)),
           sig = !is.na(lower_diff) & !is.na(upper_diff) &
                 (lower_diff > 0 | upper_diff < 0))
}

# Attach single-run point estimate AND mask every bootstrap column wherever
# the single-run curve did not reach (prevents spurious extrapolated CIs).
attach_single_estimate <- function(agg, sd) {
  if (is.null(sd) || nrow(sd) == 0)
    return(agg %>% mutate(diff_single = NA_real_))
  joined <- agg %>%
    left_join(sd %>% select(level, qpoint, diff_single), by = c("level", "qpoint"))
  joined %>%
    mutate(mask        = is.na(diff_single),
           median_diff = if_else(mask, NA_real_, median_diff),
           lower_diff  = if_else(mask, NA_real_, lower_diff),
           upper_diff  = if_else(mask, NA_real_, upper_diff),
           sig         = if_else(mask, NA, sig)) %>%
    select(-mask)
}

# ============================ 6. PANEL BUILDER ===============================
# One generic panel: optional ribbon band + central line(s) + optional points.
# The colour scale ALWAYS spans Pooled + stratum levels so band-rows and
# diff-rows of the same stratifier collapse into one collected legend.
make_panel <- function(band, sline, st, strat_lv, xlim, ylim,
                       x_lab, y_lab, ref, draw_pooled_line, points = NULL) {
  full_lv <- c("Pooled", strat_lv)
  pal     <- c(Pooled = POOLED_COL, STRATA_PALETTES[[st]][strat_lv])

  p <- ggplot()
  if (!is.null(band))
    p <- p + geom_ribbon(
      data = band %>% filter(!is.na(lower_y), !is.na(upper_y)),
      aes(x, ymin = lower_y, ymax = upper_y, fill = model, group = model),
      alpha = 0.15, colour = NA)
  for (g in ref) p <- p + g
  p <- p + geom_line(
      data = sline %>% filter(model != "Pooled"),
      aes(x, y, colour = model, group = model), linewidth = 1)
  if (draw_pooled_line)
    p <- p + geom_line(
      data = sline %>% filter(model == "Pooled"),
      aes(x, y, colour = model, group = model), linewidth = 1)
  if (!is.null(points) && nrow(points) > 0)
    p <- p + geom_point(data = points, aes(x, y, colour = model), size = 1.5,
                        show.legend = FALSE)   # dots must not add a legend key

  p +
    scale_colour_manual(values = pal, breaks = full_lv, limits = full_lv,
                        drop = FALSE, name = STRATA_NAMES[[st]]) +
    scale_fill_manual(values = pal, breaks = full_lv, limits = full_lv,
                      drop = FALSE, guide = "none") +
    coord_cartesian(xlim = xlim, ylim = ylim) +
    labs(x = x_lab, y = y_lab) +
    theme_bw(base_size = 13) +
    theme(legend.key.size = unit(0.35, "cm"),
          legend.text     = element_text(size = 13),
          legend.title    = element_text(size = 13, face = "bold"),
          panel.grid.minor = element_blank())
}

# Row wrappers -----------------------------------------------------------------
panel_band <- function(bt, ss, st) {
  if (is.null(bt) || is.null(ss)) return(NULL)
  lv  <- strata_levels_of(bt, st)
  fac <- function(d) mutate(d, model = factor(model, levels = c("Pooled", lv)))
  make_panel(
    band = fac(band_val_time(bt)), sline = fac(single_val_time(ss)),
    st = st, strat_lv = lv, xlim = band_xlim, ylim = band_ylim,
    x_lab = "Time from threshold (years)", y_lab = "Centiloid",
    ref = list(
      geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 1),
      geom_hline(yintercept = pos_threshold, linetype = "dashed", colour = "grey45", linewidth = 1)),
    draw_pooled_line = TRUE)
}

panel_diff <- function(bt, ss, st) {
  if (is.null(bt) || !"pooled" %in% unique(bt$model)) return(NULL)
  pd  <- paired_diff_at_grid_generic(bt, value_grid, "val", "adtime")
  agg <- aggregate_paired_diff(pd)
  sd  <- paired_diff_at_grid_single(ss, value_grid, "val", "adtime")
  agg <- attach_single_estimate(agg, sd) %>%
    mutate(central = if_else(!is.na(diff_single), diff_single, median_diff),
           model   = as.character(level))

  lv  <- strata_levels_of(bt, st)
  fac <- function(v) factor(v, levels = c("Pooled", lv))
  band  <- agg %>% filter(!is.na(lower_diff), !is.na(upper_diff)) %>%
    transmute(model = fac(model), x = qpoint, lower_y = lower_diff, upper_y = upper_diff)
  sline <- agg %>% filter(!is.na(central)) %>%
    transmute(model = fac(model), x = qpoint, y = central)
  pts   <- if (SHOW_SIG_POINTS)
    agg %>% filter(!is.na(sig), sig, !is.na(central)) %>%
      transmute(model = fac(model), x = qpoint, y = central) else NULL
  if (nrow(sline) == 0) return(NULL)

  # Pooled is the reference in (stratum - pooled), so its curve IS the y = 0
  # line. Drawing it as a real grey "Pooled" line (instead of a plain hline)
  # gives the diff panels the SAME colour legend key as the band panels, so
  # the collected legend merges to one per stratifier instead of duplicating.
  sline <- bind_rows(sline,
                     tibble(model = fac("Pooled"), x = diff_xlim, y = c(0, 0)))

  make_panel(
    band = band, sline = sline, st = st, strat_lv = lv,
    xlim = diff_xlim, ylim = diff_ylim,
    x_lab = "Centiloid", y_lab = "Time difference vs pooled (years)",
    ref = list(
      geom_vline(xintercept = pos_threshold, linetype = "dashed", colour = "grey45", linewidth = 1)),
    draw_pooled_line = TRUE, points = pts)
}

# ============================ 7. BUILD 4 x 3 GRID ===========================
rows <- list(
  list(st = "cohort", fn = panel_band),
  list(st = "cohort", fn = panel_diff),
  list(st = "tracer", fn = panel_band),
  list(st = "tracer", fn = panel_diff)
)

# Trim redundant labels: column title only on the top row, x-title only on the
# bottom row, y-title only on the left column. Missing panels become spacers.
style_cell <- function(p, r, c, nr) {
  if (is.null(p)) return(patchwork::plot_spacer())
  if (r == 1)  p <- p + ggtitle(proc_labels[[proc_tags[c]]]) +
      theme(plot.title = element_text(face = "bold", size = 14, hjust = 0.5))
  #if (r != nr) p <- p + theme(axis.title.x = element_blank())
  if (c != 1)  p <- p + theme(axis.title.y = element_blank())
  p
}

cells <- list()
for (r in seq_along(rows)) {
  for (ci in seq_along(proc_tags)) {
    st <- rows[[r]]$st
    bt <- load_boot(proc_tags[ci], st)
    ss <- load_single(proc_tags[ci], st)
    pn <- rows[[r]]$fn(bt, ss, st)
    cells[[length(cells) + 1]] <- style_cell(pn, r, ci, length(rows))
  }
}

# --- Assemble as TWO stacked blocks, each with its own bottom legend ---------
# Rows 1-2 (cohort) form one block, rows 3-4 (tracer) another. Collecting guides
# WITHIN each block places the Cohort legend under the cohort block and the
# Tracer legend under the tracer block; that mid-figure legend also opens up
# space between the two blocks. Each block carries its vertical row label in a
# narrow left-hand column that spans the block's two rows.
n_row <- length(rows)
n_col <- length(proc_tags)

row_label <- function(txt)
  wrap_elements(full = textGrob(txt, rot = 90,
                                gp = gpar(fontsize = row_label_size, fontface = "bold")))

# One 2-row block: label column (spanning both rows) + 2 x n_col panels, with
# its own collected legend along the bottom. `tag` prints a bold block letter
# in the top-left of the block's first (top-left) panel.
build_block <- function(label_txt, block_cells, tag = NULL) {
  if (!is.null(tag) && inherits(block_cells[[1]], "ggplot"))
    block_cells[[1]] <- block_cells[[1]] +
      labs(tag = tag) +
      theme(plot.tag = element_text(face = "bold", size = panel_tag_size))
  design <- do.call("c", c(
    list(area(1, 1, 2, 1)),                       # row label over both block rows
    unlist(lapply(1:2, function(r)
      lapply(seq_len(n_col), function(cc) area(r, cc + 1))), recursive = FALSE)))
  wrap_plots(c(list(row_label(label_txt)), block_cells),
             design = design,
             widths = c(row_label_width, rep(1, n_col)),
             guides = "collect") &
    theme(legend.position = "bottom")
}

# cells is row-major over 4 x 3: [1 : 2*n_col] = cohort rows, rest = tracer rows.
block_size   <- 2 * n_col
block_cohort <- build_block(row_group_labels[1], cells[1:block_size], panel_tags[1])
block_tracer <- build_block(row_group_labels[2], cells[(block_size + 1):(2 * block_size)], panel_tags[2])

# Stack the blocks; NO guide collection here so each legend stays under its
# block. block_gap adds a little breathing room between blocks A and B.
block_gap <- 0.04
composite <- wrap_plots(list(block_cohort, plot_spacer(), block_tracer),
                        ncol = 1, heights = c(1, block_gap, 1))

dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)

# PNG (unchanged)
ggsave(out_file, composite,
       width = fig_size["width"], height = fig_size["height"], dpi = fig_dpi)
cat("Wrote:", out_file, "\n")

# TIFF for submission
tiff_file <- file.path(dirname(out_file), "Figure2.tiff")
ggsave(tiff_file, composite,
       device = "tiff",
       width = fig_size["width"], height = fig_size["height"], units = "in",
       dpi = fig_dpi,
       compression = "lzw",
       type = "cairo",
       bg = "white")
cat("Wrote:", tiff_file, "\n")