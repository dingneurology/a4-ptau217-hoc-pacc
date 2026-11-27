#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(nlme)
  library(ggplot2)
  library(patchwork)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript natural_spline_analysis.R INPUT_DIR OUTPUT_DIR")
input_dir <- args[1]
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
master <- read_csv(file.path(input_dir, "01_dual_axis_master_raw.csv"), show_col_types = FALSE)
long <- read_csv(file.path(input_dir, "02_pacc_long.csv"), show_col_types = FALSE) %>%
  select(bid, pacc, time_years)
stopifnot(!anyDuplicated(master$bid))
base <- master %>% filter(substudy == "A4") %>%
  mutate(included = complete.cases(age, sex, education, apoe4, amyloid_cont, hoc, ptau217) & ptau217 > 0)
dat <- long %>% inner_join(base %>% filter(included), by = "bid") %>%
  filter(is.finite(pacc), is.finite(time_years), time_years >= 0) %>%
  mutate(bid = factor(bid), sex = factor(sex), apoe4 = factor(apoe4))
# Freeze all transformations across sensitivity and participant-deletion fits.
transforms <- data.frame(variable = c("log10_ptau217", "hoc", "age", "education", "amyloid_cont"),
                         mean = sapply(list(log10(dat$ptau217), dat$hoc, dat$age, dat$education, dat$amyloid_cont), mean),
                         sd = sapply(list(log10(dat$ptau217), dat$hoc, dat$age, dat$education, dat$amyloid_cont), sd))
z <- function(x, i) (x - transforms$mean[i]) / transforms$sd[i]
dat <- dat %>% mutate(ptau217_z = z(log10(ptau217), 1), hoc_z = z(hoc, 2),
                       age_z = z(age, 3), education_z = z(education, 4), amyloid_z = z(amyloid_cont, 5))
basis <- splines::ns(dat$time_years, df = 3)
dat <- bind_cols(dat, as.data.frame(basis) %>% setNames(c("time_s1", "time_s2", "time_s3")))
write_csv(transforms, file.path(out, "standardization.csv"))
write_csv(tibble(kind = c(rep("internal", length(attr(basis, "knots"))), rep("boundary", 2)),
                 knot_years = c(attr(basis, "knots"), attr(basis, "Boundary.knots"))), file.path(out, "spline_knots.csv"))
f <- pacc ~ (time_s1 + time_s2 + time_s3) * ptau217_z * hoc_z + age_z + sex + education_z + apoe4
ctrl <- lmeControl(maxIter = 100, msMaxIter = 200, opt = "optim", returnObject = FALSE)
fit_model <- function(d, formula = f) lme(fixed = formula, random = ~time_years | bid,
                                       data = d, method = "ML", na.action = na.fail, control = ctrl)
export_fit <- function(fit, name) {
  saveRDS(fit, file.path(out, paste0(name, ".rds")))
  capture.output(summary(fit), file = file.path(out, paste0(name, "_summary.txt")))
  tt <- as.data.frame(summary(fit)$tTable)
  tt$term <- rownames(tt)
  ci <- intervals(fit, which = "fixed")$fixed
  tt$lower <- ci[tt$term, "lower"]; tt$upper <- ci[tt$term, "upper"]
  names(tt)[1:5] <- c("estimate", "se", "df", "t", "p")
  write_csv(tt %>% select(term, everything()), file.path(out, paste0(name, "_coefficients.csv")))
  write_csv(tibble(model = name, participants = n_distinct(fit$data$bid), observations = nrow(fit$data),
                   min_year = min(fit$data$time_years), max_year = max(fit$data$time_years)),
            file.path(out, paste0(name, "_sample.csv")))
  message(name, " complete")
}
primary <- fit_model(dat); export_fit(primary, "primary")
amyloid <- fit_model(dat, update(f, . ~ . + amyloid_z)); export_fit(amyloid, "amyloid")
mitt_dat <- dat %>% filter(toupper(as.character(mittfl)) %in% c("Y", "1", "YES", "TRUE"))
mitt <- fit_model(mitt_dat); export_fit(mitt, "mitt")
learn <- master %>% filter(substudy == "LEARN", is.finite(ptau217), ptau217 > 0, is.finite(hoc))
ptau_cut <- median(learn$ptau217); hoc_cut <- median(learn$hoc)
write_csv(tibble(reference_n = nrow(learn), ptau_cutoff = ptau_cut, hoc_cutoff = hoc_cut),
          file.path(out, "learn_reference.csv"))
group_levels <- c("Low p-tau217 / High HOC", "High p-tau217 / High HOC", "Low p-tau217 / Low HOC", "High p-tau217 / Low HOC")
dat <- dat %>% mutate(profile = factor(paste(ifelse(ptau217 >= ptau_cut, "High p-tau217", "Low p-tau217"),
                                            ifelse(hoc <= hoc_cut, "Low HOC", "High HOC"), sep = " / "), levels = group_levels))
profile_formula <- pacc ~ (time_s1 + time_s2 + time_s3) * profile + age_z + sex + education_z + apoe4 + amyloid_z
profile <- fit_model(dat, profile_formula); export_fit(profile, "median_profile")

palette <- c("p-tau217 -1 SD / HOC +1 SD" = "#2475A6", "p-tau217 +1 SD / HOC +1 SD" = "#3C8D59",
             "p-tau217 -1 SD / HOC -1 SD" = "#B57C29", "p-tau217 +1 SD / HOC -1 SD" = "#BA3D4A")
predict_grid <- function(fit, grouped = FALSE, times = seq(0, max(dat$time_years), length.out = 240)) {
  if (grouped) g <- expand.grid(time_years = times, profile = group_levels, KEEP.OUT.ATTRS = FALSE)
  else g <- expand.grid(time_years = times, ptau217_z = c(-1, 1), hoc_z = c(-1, 1), KEEP.OUT.ATTRS = FALSE)
  sb <- predict(basis, newx = g$time_years)
  g$time_s1 <- sb[, 1]; g$time_s2 <- sb[, 2]; g$time_s3 <- sb[, 3]
  g$age_z <- 0; g$education_z <- 0; g$amyloid_z <- 0
  g$sex <- factor(levels(dat$sex)[1], levels = levels(dat$sex))
  g$apoe4 <- factor(levels(dat$apoe4)[1], levels = levels(dat$apoe4))
  if (grouped) g$profile <- factor(g$profile, levels = group_levels)
  else g$profile <- paste0("p-tau217 ", ifelse(g$ptau217_z > 0, "+1", "-1"), " SD / HOC ", ifelse(g$hoc_z > 0, "+1", "-1"), " SD")
  X <- model.matrix(delete.response(terms(formula(fit))), g)
  X <- X[, names(fixef(fit)), drop = FALSE]
  g$estimate <- as.numeric(X %*% fixef(fit))
  g$se <- sqrt(pmax(0, rowSums((X %*% vcov(fit)) * X)))
  g$lower <- g$estimate - 1.96 * g$se; g$upper <- g$estimate + 1.96 * g$se
  attr(g, "design") <- X
  g
}
plot_trajectories <- function(fit, name, grouped = FALSE) {
  g <- predict_grid(fit, grouped)
  write_csv(g, file.path(out, paste0(name, "_source_data.csv")))
  cols <- if (grouped) setNames(unname(palette), group_levels) else palette
  p <- ggplot(g, aes(time_years, estimate, color = profile, fill = profile)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .12, color = NA) + geom_line(linewidth = .8) +
    scale_color_manual(values = cols) + scale_fill_manual(values = cols) +
    labs(x = "Years since baseline", y = "Model-estimated PACC", color = NULL, fill = NULL) +
    theme_classic(base_size = 10) + theme(legend.position = "bottom", legend.text = element_text(size = 8)) +
    guides(color = guide_legend(ncol = 2, byrow = TRUE), fill = guide_legend(ncol = 2, byrow = TRUE))
  ggsave(file.path(out, paste0(name, ".pdf")), p, width = 7.2, height = 4.7)
  ggsave(file.path(out, paste0(name, ".png")), p, width = 7.2, height = 4.7, dpi = 600)
  ggsave(file.path(out, paste0(name, ".tiff")), p, width = 7.2, height = 4.7, dpi = 600, compression = "lzw")
}
plot_trajectories(primary, "Figure2")
plot_trajectories(amyloid, "FigureS2")
plot_trajectories(mitt, "FigureS3")
plot_trajectories(profile, "FigureS4", TRUE)

# Contrasts in mean cognitive change: compare the same two profiles at time t and baseline.
g <- predict_grid(primary, times = c(0, 2, 4, 6, 8))
X <- attr(g, "design"); V <- vcov(primary); b <- fixef(primary)
contrasts <- list()
for (t in c(2, 4, 6, 8)) for (biomarker in c("ptau217", "hoc")) {
  if (biomarker == "ptau217") rows <- which(g$hoc_z == 1)
  else rows <- which(g$ptau217_z == 1)
  variable <- paste0(biomarker, "_z")
  find <- function(year, level) rows[g$time_years[rows] == year & g[[variable]][rows] == level]
  cvec <- X[find(t, 1), ] - X[find(t, -1), ] - X[find(0, 1), ] + X[find(0, -1), ]
  est <- sum(cvec * b); se <- sqrt(drop(cvec %*% V %*% cvec))
  contrasts[[length(contrasts) + 1]] <- tibble(biomarker = biomarker, year = t,
    held_other_biomarker_z = 1, comparison = "+1 SD versus -1 SD in change from baseline",
    estimate = est, se = se, lower = est - 1.96 * se, upper = est + 1.96 * se,
    p = 2 * pnorm(-abs(est / se)))
}
write_csv(bind_rows(contrasts), file.path(out, "change_contrasts.csv"))

participant <- dat %>% distinct(bid, .keep_all = TRUE)
baseline_pacc <- dat %>% filter(time_years == 0) %>% group_by(bid) %>% summarise(baseline_pacc = mean(pacc), .groups = "drop")
participant <- participant %>% left_join(baseline_pacc, by = "bid")
num_summary <- function(x) sprintf("%.2f (%.2f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
cat_summary <- function(x, value) sprintf("%d (%.1f%%)", sum(x == value, na.rm = TRUE), 100 * mean(x == value, na.rm = TRUE))
tab1 <- tibble(characteristic = c("Participants", "Age, years", "Female", "Education, years", "APOE epsilon4 carrier", "Amyloid PET SUVR", "Plasma p-tau217, U/mL", "Hippocampal occupancy", paste0("Baseline PACC (n=", sum(is.finite(participant$baseline_pacc)), ")")),
               value = c(as.character(nrow(participant)), num_summary(participant$age), cat_summary(participant$sex, "Female"), num_summary(participant$education), cat_summary(participant$apoe4, "1"), num_summary(participant$amyloid_cont), num_summary(participant$ptau217), num_summary(participant$hoc), num_summary(participant$baseline_pacc)))
write_csv(tab1, file.path(out, "Table1.csv"))
miss <- tibble(variable = c("age", "sex", "education", "apoe4", "amyloid_cont", "hoc", "ptau217"),
              n_missing = sapply(c("age", "sex", "education", "apoe4", "amyloid_cont", "hoc", "ptau217"), function(v) sum(is.na(base[[v]]))), total = nrow(base))
write_csv(miss, file.path(out, "missingness.csv"))
comparison <- lapply(c("age", "education", "amyloid_cont", "hoc", "ptau217"), function(v) {
  tibble(variable = v, included_mean_sd = num_summary(base[[v]][base$included]), excluded_mean_sd = num_summary(base[[v]][!base$included]))
}) %>% bind_rows()
write_csv(comparison, file.path(out, "included_excluded.csv"))
visits <- dat %>% group_by(bid) %>% summarise(n = n(), max_year = max(time_years), .groups = "drop")
write_csv(tibble(metric = c("Eligible A4", "Complete baseline", "Contributing PACC", "PACC observations", "Minimum visits", "Median visits", "Maximum visits", "Median participant follow-up", "Maximum follow-up", "LEARN joint observed reference"),
                 value = c(nrow(base), sum(base$included), nrow(visits), nrow(dat), min(visits$n), median(visits$n), max(visits$n), median(visits$max_year), max(visits$max_year), nrow(learn))), file.path(out, "flow_followup.csv"))
write_csv(participant %>% count(profile), file.path(out, "profile_counts.csv"))
write_csv(dat %>% mutate(year_bin = floor(time_years)) %>% group_by(year_bin) %>%
            summarise(observations = n(), participants = n_distinct(bid), .groups = "drop"), file.path(out, "followup_support.csv"))
res <- tibble(fitted = fitted(primary), residual = residuals(primary, type = "normalized"))
p1 <- ggplot(res, aes(fitted, residual)) + geom_point(size = .3, alpha = .10) + geom_hline(yintercept = 0, linetype = 2) + theme_classic(base_size = 10) + labs(x = "Conditional fitted PACC", y = "Normalized residual")
p2 <- ggplot(res, aes(sample = residual)) + stat_qq(size = .3, alpha = .15) + stat_qq_line() + theme_classic(base_size = 10) + labs(x = "Normal theoretical quantile", y = "Residual quantile")
diagnostics <- p1 + p2 + plot_annotation(tag_levels = "a", tag_suffix = ")") & theme(plot.tag = element_text(face = "bold"))
ggsave(file.path(out, "FigureS1.pdf"), diagnostics, width = 7.2, height = 3.8)
ggsave(file.path(out, "FigureS1.png"), diagnostics, width = 7.2, height = 3.8, dpi = 600)
p <- ggplot(participant, aes(ptau217, hoc)) + geom_point(size = 1, alpha = .35, color = "#2475A6") +
  scale_x_log10() + theme_classic(base_size = 11) + labs(x = "Observed plasma p-tau217 (U/mL; log10 scale)", y = "Hippocampal occupancy")
ggsave(file.path(out, "Figure1.pdf"), p, width = 7.2, height = 4.7)
ggsave(file.path(out, "Figure1.png"), p, width = 7.2, height = 4.7, dpi = 600)
ggsave(file.path(out, "Figure1.tiff"), p, width = 7.2, height = 4.7, dpi = 600, compression = "lzw")
# Figure 1 participant data remain local; the source archive contains only aggregate tables.
capture.output(sessionInfo(), file = file.path(out, "session_info.txt"))
saveRDS(list(dat = dat, primary = primary, basis = basis, formula = f), file.path(out, "influence_input.rds"))
write_csv(tibble(analysis = c("primary", "amyloid", "mitt", "median_profile"),
                 imputed_predictors = FALSE, time_basis = "natural spline, 3 df", negative_times = FALSE,
                 random_effects = "intercept + linear time slope", estimation = "ML"), file.path(out, "analysis_manifest.csv"))

ids <- levels(droplevels(dat$bid))
key <- names(fixef(primary))[grepl("time_s[123]:", names(fixef(primary)))]
message("Starting deletion fits: ", length(ids))
delete_one <- function(id) {
  warnings <- character()
  fit <- tryCatch(withCallingHandlers(fit_model(dat[dat$bid != id, ]), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = function(e) e)
  if (inherits(fit, "error")) return(list(ok = FALSE, warning = conditionMessage(fit)))
  tt <- summary(fit)$tTable
  list(ok = TRUE, coefficient = tt[key, "Value"], p = tt[key, "p-value"], warning = paste(warnings, collapse = "; "))
}
results <- parallel::mclapply(ids, delete_one, mc.cores = 2L, mc.preschedule = TRUE)
saveRDS(results, file.path(out, "influence_results_local.rds"))
success <- vapply(results, function(x) isTRUE(x$ok), logical(1))
write_csv(tibble(total = length(ids), successful = sum(success), failed = sum(!success)), file.path(out, "influence_status.csv"))
if (!all(success)) stop("Some deletion fits failed; inspect influence_results_local.rds")
ests <- do.call(rbind, lapply(results, `[[`, "coefficient")); ps <- do.call(rbind, lapply(results, `[[`, "p"))
inf <- tibble(term = key, full_estimate = fixef(primary)[key],
              minimum_estimate = apply(ests, 2, min), maximum_estimate = apply(ests, 2, max),
              maximum_absolute_change = apply(abs(sweep(ests, 2, fixef(primary)[key])), 2, max),
              minimum_p = apply(ps, 2, min), maximum_p = apply(ps, 2, max),
              nonsignificant_deletions = colSums(ps >= .05))
write_csv(inf, file.path(out, "influence_summary.csv"))
message("Audited analysis and all deletion fits completed.")
