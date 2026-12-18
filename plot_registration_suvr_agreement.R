# plot_registration_suvr_agreement.R
#
# Supplementary figure for R1.6: agreement of cortical SUVR from three PET-only
# spatial normalization methods (SPM old normalise, ANTs SyN, SynthMorph) with
# MR-guided processing, for the whole cerebellum (A) and composite (B) reference
# regions. In each panel: scatter plots (method vs MR-guided SUVR, top row) and
# Bland-Altman plots (bottom row), one column per method.
#
# Bland-Altman differences are percentages of MR-guided SUVR, and bias / 95%
# limits of agreement are computed on the log ratio and back-transformed, exactly
# as in compare_petonly_methods.py (equivalence.csv), so the numbers on the plot
# match the supplementary table.
#
# Input (read only): regional_values.csv from compare_petonly_methods.py
#   (one row per scan x method; reference method "mrg"; columns scan_id, tracer,
#   method, suvr_wc, suvr_comp)
# Output: <out_dir>/suvr_agreement_wc_comp.png (600 dpi) and .pdf

library(tidyverse)
library(patchwork)

# ---- paths & settings --------------------------------------------------------
in_file <- "S:/analyses/wcoath/evaluation_clean/regional_values.csv"
out_dir <- "S:/analyses/wcoath/evaluation_clean/figures"
REF     <- "mrg"

METHOD_LABELS <- c(spm = "SPM old normalise", ants = "ANTs SyN", synthmorph = "SynthMorph")
MEASURES      <- c(suvr_wc = "whole cerebellum", suvr_comp = "composite")

# Tracer colours and shapes: same as the Python comparison figures
# (compare_petonly_methods.py TRACER_STYLE). Swap here if the paper uses others.
TRACER_LEVELS <- c("FBB", "FBP", "FMM", "NAV4694", "PiB")
TRACER_COLS   <- c(FBB = "#257de0", FBP = "#00b894", FMM = "#f2a600",
                   NAV4694 = "#008a17", PiB = "#ec4647")
TRACER_SHAPES <- c(FBB = 21, FBP = 22, FMM = 24, NAV4694 = 23, PiB = 25)

# Bias / LoA line colours. Neutral so they don't clash with the tracer colours;
# use cbbPalette[7] ("#0072B2") and cbbPalette[5] ("#D55E00") to match the
# study-specific comparison figures exactly.
BIAS_COL <- "black"
LOA_COL  <- "grey35"

# ---- data --------------------------------------------------------------------
norm_tracer <- function(x) {
  u <- toupper(trimws(x))
  case_when(grepl("NAV", u)          ~ "NAV4694",
            grepl("FMM", u)          ~ "FMM",
            grepl("FBB", u)          ~ "FBB",
            grepl("FBP|AV45", u)     ~ "FBP",
            grepl("PIB", u)          ~ "PiB",
            TRUE                     ~ x)
}

rv <- read.csv(in_file, stringsAsFactors = FALSE, check.names = FALSE)
need <- c("scan_id", "tracer", "method", names(MEASURES))
if (length(setdiff(need, names(rv))))
  stop("Missing columns in ", in_file, ": ", paste(setdiff(need, names(rv)), collapse = ", "))
rv$tracer <- norm_tracer(rv$tracer)
if (any(!rv$tracer %in% TRACER_LEVELS))
  stop("Tracer labels not in TRACER_LEVELS: ",
       paste(unique(rv$tracer[!rv$tracer %in% TRACER_LEVELS]), collapse = ", "))

long <- rv %>%
  select(all_of(need)) %>%
  pivot_longer(all_of(names(MEASURES)), names_to = "measure", values_to = "suvr")

ref <- long %>% filter(method == REF) %>% select(scan_id, measure, ref = suvr)

dat <- long %>%
  filter(method %in% names(METHOD_LABELS)) %>%
  inner_join(ref, by = c("scan_id", "measure")) %>%
  filter(!is.na(suvr), !is.na(ref), suvr > 0, ref > 0) %>%
  mutate(pct_diff   = 100 * (suvr / ref - 1),
         mean_suvr  = (suvr + ref) / 2,
         method_lab = factor(unname(METHOD_LABELS[method]), levels = unname(METHOD_LABELS)),
         tracer     = factor(tracer, levels = TRACER_LEVELS))

# ---- test-set composition: cohort x tracer -------------------------------------
# Cohort from the scan_id prefix; WADRC and WRAP are both WISC. Anything that
# matches none of the patterns is shown as "Unknown" so it can be checked.
composition <- rv %>%
  filter(method == REF) %>%
  distinct(scan_id, tracer) %>%
  mutate(id = toupper(scan_id),
         cohort = case_when(grepl("WADRC|WRAP", id) ~ "WISC",
                            grepl("AIBL", id)       ~ "AIBL",
                            grepl("ADNI", id)       ~ "ADNI",
                            grepl("OAS", id)        ~ "OASIS",
                            TRUE                    ~ "Unknown"),
         tracer = factor(tracer, levels = TRACER_LEVELS))
print(addmargins(table(Tracer = composition$tracer, Cohort = composition$cohort)))

# ---- statistics (same definitions as compare_petonly_methods.py) -----------------
ccc <- function(x, y) {
  mx <- mean(x); my <- mean(y)
  2 * mean((x - mx) * (y - my)) / (mean((x - mx)^2) + mean((y - my)^2) + (mx - my)^2)
}

ba_stats <- dat %>%
  group_by(measure, method_lab) %>%
  summarise(n     = n(),
            lr_m  = mean(log(suvr / ref)),
            lr_sd = sd(log(suvr / ref)),
            ccc   = ccc(ref, suvr),
            .groups = "drop") %>%
  mutate(bias     = 100 * (exp(lr_m) - 1),
         loa_lo   = 100 * (exp(lr_m - 1.96 * lr_sd) - 1),
         loa_hi   = 100 * (exp(lr_m + 1.96 * lr_sd) - 1),
         ba_label = sprintf("bias = %.1f%%\nLoA: %.1f, %.1f%%\nn = %d", bias, loa_lo, loa_hi, n),
         sc_label = sprintf("CCC = %.3f\nn = %d", ccc, n))

# Check against equivalence.csv / the supplementary table
# (e.g. SPM WC bias -1.7%, LoA -9.7 to 6.9%; CCC 0.986)
print(ba_stats %>% select(measure, method_lab, n, bias, loa_lo, loa_hi, ccc), n = Inf)

# ---- plot helpers ------------------------------------------------------------
base_theme <- theme_bw() +
  theme(axis.text        = element_text(size = 11),
        axis.title       = element_text(size = 12),
        plot.title       = element_text(size = 13, hjust = 0.5, face = "bold"),
        panel.grid.minor = element_blank(),
        panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.5),
        legend.text      = element_text(size = 12),
        legend.title     = element_text(size = 12, face = "bold"),
        plot.tag         = element_text(size = 18, face = "bold"),
        plot.margin      = margin(t = 2, r = 6, b = 2, l = 2))

tracer_points <- list(
  geom_point(aes(fill = tracer, shape = tracer), colour = "white", stroke = 0.3,
             size = 2, alpha = 0.9),
  scale_fill_manual(values = TRACER_COLS, name = "Tracer", drop = FALSE),
  scale_shape_manual(values = TRACER_SHAPES, name = "Tracer", drop = FALSE)
)

make_scatter <- function(m, k, lims, tag = NULL, ylab = TRUE) {
  d <- filter(dat, measure == m, method_lab == k)
  s <- filter(ba_stats, measure == m, method_lab == k)
  ggplot(d, aes(x = ref, y = suvr)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
    tracer_points +
    annotate("text", x = -Inf, y = Inf, label = s$sc_label,
             hjust = -0.08, vjust = 1.2, size = 3.3) +
    coord_cartesian(xlim = lims, ylim = lims) +
    labs(title = k, tag = tag,
         x = "MR-guided SUVR",
         y = if (ylab) paste0("Method SUVR\n(", MEASURES[[m]], " reference)") else NULL) +
    base_theme
}

make_ba <- function(m, k, x_lims, y_lims, ylab = TRUE) {
  d <- filter(dat, measure == m, method_lab == k)
  s <- filter(ba_stats, measure == m, method_lab == k)
  ggplot(d, aes(x = mean_suvr, y = pct_diff)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_hline(yintercept = s$bias, colour = BIAS_COL, linewidth = 0.6) +
    geom_hline(yintercept = c(s$loa_lo, s$loa_hi), colour = LOA_COL,
               linetype = "dotted", linewidth = 0.6) +
    tracer_points +
    annotate("text", x = -Inf, y = Inf, label = s$ba_label,
             hjust = -0.08, vjust = 1.2, size = 3.3) +
    coord_cartesian(xlim = x_lims, ylim = y_lims) +
    labs(x = "Mean SUVR (method, MR-guided)",
         y = if (ylab) "Method \u2212 MR-guided\n(% of MR-guided SUVR)" else NULL) +
    base_theme
}

# One block (2 rows x 3 methods) per reference region, with shared axes within it
make_block <- function(m, tag) {
  dm   <- filter(dat, measure == m)
  lims <- range(c(dm$ref, dm$suvr));  lims <- lims + c(-1, 1) * 0.03 * diff(lims)
  xl   <- range(dm$mean_suvr);        xl   <- xl + c(-1, 1) * 0.03 * diff(xl)
  yr   <- range(dm$pct_diff)
  yl   <- c(yr[1] - 0.08 * diff(yr), yr[2] + 0.35 * diff(yr))   # room for the label
  ks   <- levels(dat$method_lab)
  sc <- lapply(seq_along(ks), function(i)
    make_scatter(m, ks[i], lims, tag = if (i == 1) tag else NULL, ylab = i == 1))
  ba <- lapply(seq_along(ks), function(i)
    make_ba(m, ks[i], xl, yl, ylab = i == 1))
  wrap_plots(c(sc, ba), ncol = 3)
}

p <- (make_block("suvr_wc", "A") / make_block("suvr_comp", "B")) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

# ---- save --------------------------------------------------------------------
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
png(file.path(out_dir, "suvr_agreement_wc_comp.png"), res = 600, units = "in",
    width = 10.5, height = 13)
print(p)
dev.off()
tryCatch(   # cairo_pdf keeps the minus sign; fall back to pdf() if Cairo is unavailable
  ggsave(file.path(out_dir, "suvr_agreement_wc_comp.pdf"), p, width = 10.5, height = 13,
         device = cairo_pdf),
  error = function(e) ggsave(file.path(out_dir, "suvr_agreement_wc_comp.pdf"), p,
                             width = 10.5, height = 13))
p
