args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop('Usage: Rscript rebuild_original_figures_v4.R INPUT_DIR ANALYSIS_DIR OUTPUT_DIR')
input_dir <- args[1]
analysis_dir <- args[2]
suppressPackageStartupMessages({library(dplyr); library(readr); library(nlme); library(ggplot2); library(patchwork)})
out <- args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
fit <- readRDS(file.path(analysis_dir, 'median_profile.rds'))
dat <- fit$data
participant <- dat %>% distinct(bid, .keep_all = TRUE)
baseline <- dat %>% filter(time_years == 0) %>% select(bid, pacc) %>% distinct()
stopifnot(!anyDuplicated(baseline$bid), nrow(participant) == 1111, nrow(baseline) == 831)
participant <- participant %>% select(-pacc) %>% left_join(baseline, by = 'bid')
learn <- read_csv(file.path(input_dir, '01_dual_axis_master_raw.csv'), show_col_types = FALSE) %>%
  filter(substudy == 'LEARN', is.finite(ptau217), ptau217 > 0, is.finite(hoc))
stopifnot(nrow(learn) == 521)
profiles <- levels(dat$profile)
cols <- setNames(c('#0072B2', '#009E73', '#E69F00', '#CC79A7'), profiles)
short <- c('Low tau / High HOC', 'High tau / High HOC', 'Low tau / Low HOC', 'High tau / Low HOC')
sty <- theme_classic(base_size = 10, base_family = 'Helvetica') +
  theme(legend.position = 'bottom', legend.text = element_text(size = 8),
        axis.line = element_line(linewidth = .36), axis.ticks = element_line(linewidth = .36),
        plot.tag = element_text(face = 'bold'))
save_figure <- function(p, name, w = 7.2, h = 4.5) {
  ggsave(file.path(out, paste0(name, '.pdf')), p, width = w, height = h)
  ggsave(file.path(out, paste0(name, '.png')), p, width = w, height = h, dpi = 600)
  ggsave(file.path(out, paste0(name, '.tiff')), p, width = w, height = h, dpi = 600, compression = 'lzw')
}
common <- bind_rows(participant %>% transmute(ptau217, hoc, cohort = 'A4'), learn %>% transmute(ptau217, hoc, cohort = 'LEARN'))
p1 <- ggplot(common, aes(ptau217, hoc, color = cohort, shape = cohort)) +
  geom_point(size = .65, alpha = .4) + scale_x_log10() +
  scale_color_manual(values = c(A4 = '#0072B2', LEARN = '#E69F00')) +
  labs(x = 'Plasma p-tau217 (U/mL; log10 scale)', y = 'Hippocampal occupancy', color = NULL, shape = NULL) + sty
p2 <- ggplot(participant, aes(ptau217, hoc, color = profile, shape = profile)) +
  geom_point(size = .65, alpha = .5) + scale_x_log10() +
  geom_vline(xintercept = .138, linetype = 2, linewidth = .36) +
  geom_hline(yintercept = .761972125, linetype = 2, linewidth = .36) +
  scale_color_manual(values = cols, labels = short) + scale_shape_manual(values = c(16, 17, 15, 18), labels = short) +
  labs(x = 'Plasma p-tau217 (U/mL; log10 scale)', y = 'Hippocampal occupancy', color = NULL, shape = NULL) + sty +
  guides(color = guide_legend(ncol = 2), shape = guide_legend(ncol = 2))
save_figure(p1 + p2 + plot_annotation(tag_levels = 'a', tag_suffix = ')'), 'Figure1', 9.2, 4.8)
counts <- participant %>% count(profile)
counts$display <- factor(short[match(counts$profile, profiles)], levels = short)
p1 <- ggplot(counts, aes(display, n, color = profile)) + geom_point(size = 2) +
  geom_text(aes(label = n), vjust = -1, size = 3, show.legend = FALSE) +
  scale_color_manual(values = cols, guide = 'none') +
  scale_y_continuous(limits = c(0, 620)) + labs(x = NULL, y = 'Participants') + sty + coord_flip()
bd <- participant %>% filter(!is.na(pacc)) %>% mutate(display = factor(short[match(profile, profiles)], levels = short))
p2 <- ggplot(bd, aes(display, pacc, color = profile)) +
  geom_boxplot(outlier.shape = NA, linewidth = .36, width = .55) +
  geom_jitter(width = .14, height = 0, size = .55, alpha = .35) +
  scale_color_manual(values = cols, guide = 'none') + labs(x = NULL, y = 'Time-zero PACC') + sty + coord_flip()
set.seed(20261009)
save_figure(p1 + p2 + plot_annotation(tag_levels = 'a', tag_suffix = ')'), 'Figure2', 9.2, 4.5)
write_csv(bd %>% count(profile), file.path(out, 'baseline_profile_counts.csv'))
curve <- read_csv(file.path(analysis_dir, 'Figure2_source_data.csv'), show_col_types = FALSE)
curve_cols <- c('p-tau217 -1 SD / HOC +1 SD' = '#0072B2', 'p-tau217 +1 SD / HOC +1 SD' = '#009E73',
                'p-tau217 -1 SD / HOC -1 SD' = '#E69F00', 'p-tau217 +1 SD / HOC -1 SD' = '#CC79A7')
plot_curve <- function(d) ggplot(d, aes(time_years, estimate, color = profile, fill = profile, linetype = profile)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .12, color = NA) + geom_line(linewidth = .6) +
  scale_color_manual(values = curve_cols) + scale_fill_manual(values = curve_cols) +
  labs(x = 'Years since baseline', y = 'Model-estimated PACC', color = NULL, fill = NULL, linetype = NULL) + sty +
  guides(color = guide_legend(ncol = 2), fill = guide_legend(ncol = 2), linetype = guide_legend(ncol = 2))
save_figure(plot_curve(curve), 'Figure3')
high <- curve %>% filter(ptau217_z == 1)
save_figure(plot_curve(high), 'Figure4')
for (name in c('FigureS2', 'FigureS3', 'FigureS4')) {
  d <- read_csv(file.path(analysis_dir, paste0(name, '_source_data.csv')), show_col_types = FALSE)
  if (name == 'FigureS4') {
    d$profile <- factor(d$profile, levels = profiles)
    p <- ggplot(d, aes(time_years, estimate, color = profile, fill = profile, linetype = profile)) +
      geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .12, color = NA) + geom_line(linewidth = .6) +
      scale_color_manual(values = cols, labels = short) + scale_fill_manual(values = cols, labels = short) +
      scale_linetype_discrete(labels = short) +
      labs(x = 'Years since baseline', y = 'Model-estimated PACC', color = NULL, fill = NULL, linetype = NULL) + sty +
      guides(color = guide_legend(ncol = 2), fill = guide_legend(ncol = 2), linetype = guide_legend(ncol = 2))
  } else p <- plot_curve(d)
  save_figure(p, name)
}
write_csv(curve, file.path(out, 'Figure3_source_data.csv'))
write_csv(high, file.path(out, 'Figure4_source_data.csv'))
stats <- function(d, total = FALSE) {
  stats_num <- function(v, digits = 2) ifelse(length(v) == 0, 'NA', sprintf(paste0('%.', digits, 'f (%.', digits, 'f)'), mean(v), sd(v)))
  med <- function(v, digits = 2) ifelse(length(v) == 0, 'NA', sprintf(paste0('%.', digits, 'f [%.', digits, 'f, %.', digits, 'f]'), median(v), min(v), max(v)))
  pct <- function(n) sprintf('%d (%.1f%%)', n, 100 * n / nrow(d))
  bp <- d$pacc[!is.na(d$pacc)]
  c(n = nrow(d), female = pct(sum(d$sex == 'Female')), male = pct(sum(d$sex == 'Male')),
    apoe_carrier = pct(sum(d$apoe4 == '1')), apoe_noncarrier = pct(sum(d$apoe4 == '0')),
    age_mean = stats_num(d$age), age_median = med(d$age), education_mean = stats_num(d$education), education_median = med(d$education),
    amyloid_mean = stats_num(d$amyloid_cont), amyloid_median = med(d$amyloid_cont),
    hoc_mean = stats_num(d$hoc, 3), hoc_median = med(d$hoc, 3), ptau_mean = stats_num(d$ptau217, 3), ptau_median = med(d$ptau217, 3),
    pacc_n = length(bp), pacc_mean = stats_num(bp), pacc_median = med(bp))
}
tab <- as.data.frame(cbind(Overall = stats(participant), sapply(profiles, function(g) stats(filter(participant, profile == g)))), stringsAsFactors = FALSE)
tab$metric <- rownames(tab)
write_csv(tab %>% select(metric, everything()), file.path(out, 'Table1_grouped.csv'))
visits <- dat %>% count(bid, name = 'visits') %>% count(visits, name = 'participants') %>% mutate(percent = 100 * participants / 1111)
write_csv(visits, file.path(out, 'visit_distribution.csv'))
write_csv(participant %>% group_by(profile) %>% summarise(participants = n(), baseline_pacc_n = sum(!is.na(pacc)), baseline_pacc_mean = mean(pacc, na.rm = TRUE), baseline_pacc_sd = sd(pacc, na.rm = TRUE), .groups = 'drop'), file.path(out, 'profile_descriptives.csv'))
message('V4 figures and table aggregates generated; participant records remain local.')
