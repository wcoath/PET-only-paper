###########################################################
# Per-participant amyloid onset-age intervals (caterpillar plots)
#   One horizontal segment per participant spanning
#   [boot_lower_estaget0, boot_upper_estaget0], with a point at estaget0.
#   Participants stacked on the y-axis, ordered high -> low by last_cl.
#   Four colourings: cohort, cohort (CDR 0 only), APOE genotype, sex.
#
# Author: Will Coath
###########################################################

library(tidyverse)

# =========================================================================
# CONFIG
# =========================================================================
data_file <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/wcwm_pooled_survival_dataset_ADI_CDR.csv"
fig_dir   <- "G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/survival"
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

# =========================================================================
# LOAD + FILTER
# =========================================================================
dat <- read.csv(data_file, stringsAsFactors = FALSE) %>%
  filter(processing == "TEMPOS-COMP") %>%
  mutate(cohort = factor(cohort, levels = c("ADNI", "OASIS", "WISC")))

# Fixed x-range (age) shared by ALL plots: min to the highest age used anywhere
# (onset-age CI bounds, the point estimate, and last_age for A- crosses)
x_min <- min(c(dat$boot_lower_estaget0[dat$amy_status_last=="positive"],
               dat$first_age[dat$amy_status_last=="negative"]), na.rm = TRUE)
x_max <- max(c(dat$boot_upper_estaget0[dat$amy_status_last=="positive"],
               dat$last_age[dat$amy_status_last=="negative"]), na.rm = TRUE)

# =========================================================================
# THEME + SCALES
# =========================================================================
base_theme_cat <- theme_minimal(base_size = 12) +
  theme(axis.text.y        = element_blank(),
        axis.ticks.y       = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor   = element_blank(),
        panel.border       = element_rect(colour = "black", fill = NA, linewidth = 0.5),
        plot.title         = element_text(size = 12),
        legend.position    = "none")

scale_cohort <- scale_colour_manual(
  labels = c("ADNI", "OASIS", "WISC"),
  values = c("#0072B2", "#D55E00", "#009E73"),
  name   = "Cohort")

scale_apoe <- scale_colour_manual(
  values = c("apoe_geno=e2e2" = "hotpink", "apoe_geno=e2e3" = "orange2",
             "apoe_geno=e3e3" = "red2",    "apoe_geno=e2e4" = "purple4",
             "apoe_geno=e3e4" = "green4",  "apoe_geno=e4e4" = "steelblue"),
  labels = c("e2e2", "e2e3", "e3e3", "e2e4", "e3e4", "e4e4"),
  breaks = c("apoe_geno=e2e2", "apoe_geno=e2e3", "apoe_geno=e3e3",
             "apoe_geno=e2e4", "apoe_geno=e3e4", "apoe_geno=e4e4"),
  name   = "APOE genotype")

scale_sex <- scale_colour_manual(
  values = c("red4","blue3"),
  name   = "Sex")

# =========================================================================
# PLOT BUILDER
#   colour_expr : bare expression for the colour aesthetic
#   colour_scale: a scale_colour_* object
# =========================================================================
make_interval_plot <- function(data, colour_expr, colour_scale, title,
                               show_point = TRUE) {
  d <- data %>%
    filter(!is.na(last_cl),
           !is.na(boot_lower_estaget0), !is.na(boot_upper_estaget0)) %>%
    arrange(desc(last_cl)) %>%
    mutate(y = row_number())

  p <- ggplot(d, aes(y = y, colour = {{ colour_expr }})) +
    geom_segment(aes(x = boot_lower_estaget0, xend = boot_upper_estaget0, yend = y),
                 linewidth = 0.4, alpha = 0.85)

  if (show_point)
    p <- p + geom_point(aes(x = estaget0), size = 0.5, alpha = 0.9)

  p +
    colour_scale +
    scale_y_reverse(expand = expansion(mult = 0.01)) +  # highest last_cl at top
    coord_cartesian(xlim = c(x_min, x_max)) +
    labs(x = "Estimated amyloid onset age (years)",
         y = "Participants (ordered by last CL, low \u2192 high)",
         title = title) +
    base_theme_cat +
    guides(colour = guide_legend(override.aes = list(linewidth = 2, size = 2, alpha = 1)))
}

# =========================================================================
# BUILD THE FOUR PLOTS
# =========================================================================
p_cohort <- make_interval_plot(
  dat, cohort, scale_cohort,
  title = sprintf("Onset-age intervals by cohort (n = %d)",
                  sum(!is.na(dat$last_cl))))

dat_cdr0 <- dat %>% filter(!is.na(last_global_cdr), last_global_cdr == 0)
p_cohort_cdr0 <- make_interval_plot(
  dat_cdr0, cohort, scale_cohort,
  title = sprintf("Onset-age intervals by cohort, CDR 0 (n = %d)",
                  sum(!is.na(dat_cdr0$last_cl))))

dat_apoe <- dat %>% 
  filter(apoe_geno != "")

p_apoe <- make_interval_plot(
  dat_apoe, paste0("apoe_geno=", apoe_geno), scale_apoe,
  title = sprintf("Onset-age intervals by APOE genotype (n = %d)", 
                  sum(!is.na(dat_apoe$last_cl))))

dat_sex <- dat %>% 
  filter(sex != "")

p_sex <- make_interval_plot(
  dat_sex, sex, scale_sex,
  title = sprintf("Onset-age intervals by sex (n = %d)", 
                  sum(!is.na(dat_sex$last_cl))))

# =========================================================================
# SAVE
# =========================================================================
save_plot <- function(p, name, h = 5, w = 4.5)
  ggsave(file.path(fig_dir, name), p, width = w, height = h, dpi = 600, limitsize = FALSE)

# save_plot(p_cohort,      "onset_intervals_by_cohort.png")
# save_plot(p_cohort_cdr0, "onset_intervals_by_cohort_cdr0.png")
# save_plot(p_apoe,        "onset_intervals_by_apoe.png")
# save_plot(p_sex,         "onset_intervals_by_sex.png")
# 
# print(p_cohort); print(p_cohort_cdr0); print(p_apoe); print(p_sex)
# cat("\nFigures written to:\n", fig_dir, "\n")


###########################################################
# BELOW: same caterpillar pattern, now distinguishing censoring type
#   A+ (interval censored) : solid segment = [boot_lower, boot_upper]
#   A- (right censored)    : cross (x) at last_age
#   Dashed line splits last_cl >= 20 (above) from < 20 (below).
###########################################################

# A- detection: amy_status_last is 'negative' / 'Negative' / 'A-'
is_negative <- function(x) grepl("neg", tolower(as.character(x))) |
                           tolower(trimws(as.character(x))) == "a-"

make_censor_plot <- function(data, colour_expr, colour_scale, title) {
  d <- data %>%
    mutate(is_neg = is_negative(amy_status_last)) %>%
    filter(!is.na(last_cl),
           (!is_neg & !is.na(boot_lower_estaget0) & !is.na(boot_upper_estaget0)) |
           ( is_neg & !is.na(last_age))) %>%
    arrange(desc(last_cl)) %>%
    mutate(y = row_number())

  pos_d <- d %>% filter(!is_neg)   # interval censored (A+)
  neg_d <- d %>% filter(is_neg)    # right censored   (A-)

  # boundary between last_cl >= 20 (top) and < 20 (bottom)
  n_above <- sum(d$last_cl >= 20)
  y_line  <- if (n_above > 0 && n_above < nrow(d)) n_above + 0.5 else NA_real_

  p <- ggplot() +
    geom_segment(data = pos_d,
                 aes(x = boot_lower_estaget0, xend = boot_upper_estaget0,
                     y = y, yend = y, colour = {{ colour_expr }},
                     linetype = "interval censored"),
                 linewidth = 0.4, alpha = 0.85) +
    geom_point(data = neg_d,
               aes(x = last_age, y = y, colour = {{ colour_expr }},
                   shape = "right censored (A- at final scan)"),
               size = 1.1, stroke = 0.5, alpha = 0.9)

  if (!is.na(y_line))
    p <- p +
      geom_hline(yintercept = y_line, linetype = "dashed",
                 colour = "grey30", linewidth = 0.5) +
      annotate("text", x = 35, y = y_line, label = "CL = 20",
               hjust = 0, vjust = -1, size = 4, colour = "grey30")

  p +
    colour_scale +
    scale_linetype_manual(values = c("interval censored" = "solid"), name = NULL) +
    scale_shape_manual(values = c("right censored (A- at final scan)" = 4), name = NULL) +
    scale_y_reverse(expand = expansion(mult = 0.01)) +
    coord_cartesian(xlim = c(x_min, x_max)) +
    labs(x = "Estimated onset age (A+) or last scan age (A-) (years)",
         y = "Participants (ordered by last CL, low \u2192 high)",
         title = title) +
    base_theme_cat +
    guides(
      colour   = guide_legend(order = 1, override.aes = list(linewidth = 2, alpha = 1)),
      linetype = guide_legend(order = 2, override.aes = list(colour = "black")),
      shape    = guide_legend(order = 3, override.aes = list(colour = "black", size = 2.5))
    )
}

# ---- build the four censoring plots ----
p_cohort_c <- make_censor_plot(
  dat, cohort, scale_cohort,
  title = "EAOA intervals by cohort (with right-censored A-)")

dat_cdr0_c <- dat %>% filter(!is.na(last_global_cdr), last_global_cdr == 0)
p_cohort_cdr0_c <- make_censor_plot(
  dat_cdr0_c, cohort, scale_cohort,
  title = "EAOA intervals by cohort, CDR 0 (with right-censored A-)")

p_apoe_c <- make_censor_plot(
  dat_apoe, paste0("apoe_geno=", apoe_geno), scale_apoe,
  title = "EAOA intervals by APOE geno (with right-censored A-)")

p_sex_c <- make_censor_plot(
  dat_sex, sex, scale_sex,
  title = "EAOA intervals by sex (with right-censored A-)")

save_plot(p_cohort_c,      "onset_intervals_by_cohort_censored.png")
save_plot(p_cohort_cdr0_c, "onset_intervals_by_cohort_cdr0_censored.png")
save_plot(p_apoe_c,        "onset_intervals_by_apoe_censored.png")
save_plot(p_sex_c,         "onset_intervals_by_sex_censored.png")

print(p_cohort_c); print(p_cohort_cdr0_c); print(p_apoe_c); print(p_sex_c)
cat("\nCensoring-version figures written to:\n", fig_dir, "\n")
