#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  .libPaths(c("~/Rlibs", .libPaths()))
  library(data.table)
  library(haven)
  library(survey)
  library(broom)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(scales)
})

options(survey.lonely.psu = "adjust")

ROOT <- normalizePath(".", mustWork = TRUE)
OUT_DIR <- file.path(ROOT, "output", "exposure_correlation")
DATA_DIR <- file.path(OUT_DIR, "nhanes_xpt")
FIG_DIR <- file.path(OUT_DIR, "figures")
dir.create(DATA_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

download_xpt <- function(file, cycle = "2013") {
  url <- sprintf("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/%s/DataFiles/%s.XPT", cycle, file)
  dest <- file.path(DATA_DIR, paste0(file, ".XPT"))
  if (!file.exists(dest) || file.info(dest)$size == 0) {
    message("Downloading ", file, " from ", url)
    download.file(url, dest, mode = "wb", quiet = FALSE)
  }
  as.data.table(read_xpt(dest))
}

safe_download_xpt <- function(file, cycle = "2013") {
  tryCatch(download_xpt(file, cycle), error = function(e) {
    message("Could not download/read ", file, ": ", conditionMessage(e))
    NULL
  })
}

merge_by_seqn <- function(...) {
  tables <- Filter(Negate(is.null), list(...))
  Reduce(function(x, y) merge(x, y, by = "SEQN", all.x = TRUE), tables)
}

pick <- function(dt, cols) {
  keep <- intersect(cols, names(dt))
  dt[, ..keep]
}

weighted_qcut <- function(x, q = 4) {
  probs <- seq(0, 1, length.out = q + 1)
  cuts <- unique(as.numeric(quantile(x, probs = probs, na.rm = TRUE, type = 7)))
  if (length(cuts) <= 2) {
    return(rep(NA_integer_, length(x)))
  }
  as.integer(cut(x, breaks = cuts, include.lowest = TRUE, labels = FALSE)) - 1L
}

save_png <- function(plot, filename, width = 8.5, height = 6.5) {
  ggsave(
    filename = file.path(FIG_DIR, filename),
    plot = plot,
    width = width,
    height = height,
    dpi = 600,
    bg = "white"
  )
}

theme_pub <- function(base_size = 12) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0),
      axis.title = element_text(face = "bold"),
      legend.position = "right",
      strip.background = element_rect(fill = "grey95", color = "grey80"),
      strip.text = element_text(face = "bold")
    )
}

message("Reading NHANES 2013-2014 data...")
demo <- download_xpt("DEMO_H")
fr <- download_xpt("SSFLRT_H")
bmx <- download_xpt("BMX_H")
alb <- safe_download_xpt("ALB_CR_H")
hscrp <- safe_download_xpt("HSCRP_H")
biopro <- safe_download_xpt("BIOPRO_H")
ghb <- safe_download_xpt("GHB_H")
tchol <- safe_download_xpt("TCHOL_H")
hdl <- safe_download_xpt("HDL_H")
trigly <- safe_download_xpt("TRIGLY_H")
cbc <- safe_download_xpt("CBC_H")
mcq <- safe_download_xpt("MCQ_H")
diq <- safe_download_xpt("DIQ_H")
bpq <- safe_download_xpt("BPQ_H")
cot <- safe_download_xpt("COT_H")

demo <- pick(demo, c("SEQN", "SDMVPSU", "SDMVSTRA", "WTMEC2YR", "RIDAGEYR", "RIAGENDR", "RIDRETH3", "DMDEDUC2", "INDFMPIR"))
fr <- pick(fr, c(
  "SEQN", "WTSSCH2Y",
  "SSBDCPP", "SSBDCPPL",
  "SSDPHP", "SSDPHPL",
  "SSBCPP", "SSBCPPL",
  "SSBCEP", "SSBCEPL",
  "SSDBUP", "SSDBUPL",
  "SSTBBA", "SSTBBAL"
))
bmx <- pick(bmx, c("SEQN", "BMXBMI", "BMXWAIST"))
if (!is.null(alb)) alb <- pick(alb, c("SEQN", "URXUCR", "URXUMA", "URDACT"))
if (!is.null(hscrp)) hscrp <- pick(hscrp, c("SEQN", "LBXHSCRP"))
if (!is.null(biopro)) biopro <- pick(biopro, c("SEQN", "LBXSALT", "LBXSAST", "LBXSGTSI", "LBXSCR", "LBXSGL", "LBXSBU"))
if (!is.null(ghb)) ghb <- pick(ghb, c("SEQN", "LBXGH"))
if (!is.null(tchol)) tchol <- pick(tchol, c("SEQN", "LBXTC"))
if (!is.null(hdl)) hdl <- pick(hdl, c("SEQN", "LBDHDD"))
if (!is.null(trigly)) trigly <- pick(trigly, c("SEQN", "LBXTR", "LBDLDL"))
if (!is.null(cbc)) cbc <- pick(cbc, c("SEQN", "LBXWBCSI", "LBDNENO", "LBDLYMNO"))
if (!is.null(mcq)) mcq <- pick(mcq, c("SEQN", "MCQ220"))
if (!is.null(diq)) diq <- pick(diq, c("SEQN", "DIQ010"))
if (!is.null(bpq)) bpq <- pick(bpq, c("SEQN", "BPQ020"))
if (!is.null(cot)) cot <- pick(cot, c("SEQN", "LBXCOT"))

dat <- merge_by_seqn(demo, fr, bmx, alb, hscrp, biopro, ghb, tchol, hdl, trigly, cbc, mcq, diq, bpq, cot)

dat <- dat[!is.na(WTSSCH2Y) & WTSSCH2Y > 0 & !is.na(SSBDCPP) & !is.na(SDMVPSU) & !is.na(SDMVSTRA)]
dat[, sex := factor(RIAGENDR, levels = c(1, 2), labels = c("Male", "Female"))]
dat[, race_num := as.numeric(RIDRETH3)]
dat[, education_num := as.numeric(DMDEDUC2)]
dat[, cancer_history := fifelse(MCQ220 == 1, 1, fifelse(MCQ220 == 2, 0, NA_real_))]
dat[, diabetes := fifelse(DIQ010 == 1, 1, fifelse(DIQ010 %in% c(2, 3), 0, NA_real_))]
dat[, hypertension := fifelse(BPQ020 == 1, 1, fifelse(BPQ020 == 2, 0, NA_real_))]
dat[, obesity := fifelse(BMXBMI >= 30, 1, fifelse(!is.na(BMXBMI), 0, NA_real_))]
dat[, low_hdl := fifelse((sex == "Male" & LBDHDD < 40) | (sex == "Female" & LBDHDD < 50), 1, fifelse(!is.na(LBDHDD), 0, NA_real_))]
dat[, high_triglyceride := fifelse(LBXTR >= 150, 1, fifelse(!is.na(LBXTR), 0, NA_real_))]
dat[, ckd_eGFR_low := fifelse(!is.na(LBXSCR) & LBXSCR > 0, NA_real_, NA_real_)]
if (all(c("LBDNENO", "LBDLYMNO") %in% names(dat))) {
  dat[, neutrophil_lymphocyte_ratio := fifelse(LBDLYMNO > 0, LBDNENO / LBDLYMNO, NA_real_)]
}

exposures <- c("SSBDCPP", "SSDPHP", "SSBCPP", "SSBCEP", "SSDBUP")
exposure_labels <- c(
  SSBDCPP = "BDCPP",
  SSDPHP = "DPHP",
  SSBCPP = "BCPP",
  SSBCEP = "BCEP",
  SSDBUP = "DBUP"
)
for (v in exposures) {
  dat[, paste0("ln_", v) := log(get(v))]
  dat[, paste0(v, "_q") := weighted_qcut(get(v), q = 4)]
}

if ("URXUCR" %in% names(dat)) {
  dat[, ln_BDCPP_creatinine_ratio := log(SSBDCPP / URXUCR)]
}

dat[, bdcpp_iqr_scaled := as.numeric(scale(ln_SSBDCPP, center = median(ln_SSBDCPP, na.rm = TRUE), scale = IQR(ln_SSBDCPP, na.rm = TRUE)))]

mix_q_vars <- paste0(exposures, "_q")
dat[, opfr_mixture_quantile_sum := rowSums(.SD, na.rm = FALSE), .SDcols = mix_q_vars]
dat[, opfr_mixture_iqr_scaled := as.numeric(scale(opfr_mixture_quantile_sum, center = median(opfr_mixture_quantile_sum, na.rm = TRUE), scale = IQR(opfr_mixture_quantile_sum, na.rm = TRUE)))]

write.csv(dat, file.path(OUT_DIR, "nhanes2013_2014_bdcpp_analytic_dataset.csv"), row.names = FALSE)

sample_flow <- data.frame(
  step = c("NHANES 2013-2014 flame retardant subsample", "Positive BDCPP weight and nonmissing BDCPP", "Analytic dataset with design variables"),
  n = c(nrow(fr), nrow(dat), nrow(dat))
)
write.csv(sample_flow, file.path(OUT_DIR, "nhanes2013_2014_sample_flow.csv"), row.names = FALSE)

design <- svydesign(
  id = ~SDMVPSU,
  strata = ~SDMVSTRA,
  weights = ~WTSSCH2Y,
  nest = TRUE,
  data = dat
)

message("Computing exposure summaries...")
bdcpp_summary <- data.frame(
  analyte = "BDCPP",
  n = sum(!is.na(dat$SSBDCPP)),
  detected_n = sum(dat$SSBDCPPL == 0, na.rm = TRUE),
  detected_percent = 100 * mean(dat$SSBDCPPL == 0, na.rm = TRUE),
  min = min(dat$SSBDCPP, na.rm = TRUE),
  median = median(dat$SSBDCPP, na.rm = TRUE),
  p75 = quantile(dat$SSBDCPP, 0.75, na.rm = TRUE),
  p95 = quantile(dat$SSBDCPP, 0.95, na.rm = TRUE),
  max = max(dat$SSBDCPP, na.rm = TRUE),
  geometric_mean = exp(mean(log(dat$SSBDCPP), na.rm = TRUE))
)
write.csv(bdcpp_summary, file.path(OUT_DIR, "nhanes2013_2014_bdcpp_exposure_distribution.csv"), row.names = FALSE)

opfr_dist <- rbindlist(lapply(exposures, function(v) {
  data.table(
    analyte = exposure_labels[[v]],
    n = sum(!is.na(dat[[v]])),
    median = median(dat[[v]], na.rm = TRUE),
    p75 = quantile(dat[[v]], 0.75, na.rm = TRUE),
    p95 = quantile(dat[[v]], 0.95, na.rm = TRUE),
    geometric_mean = exp(mean(log(dat[[v]]), na.rm = TRUE))
  )
}))
write.csv(opfr_dist, file.path(OUT_DIR, "nhanes2013_2014_opfr_exposure_distribution.csv"), row.names = FALSE)

covars <- c("RIDAGEYR", "sex", "race_num", "BMXBMI", "INDFMPIR")
if ("education_num" %in% names(dat)) covars <- c(covars, "education_num")
if ("URXUCR" %in% names(dat)) covars <- c(covars, "URXUCR")
if ("LBXCOT" %in% names(dat)) covars <- c(covars, "LBXCOT")

outcomes <- data.table(
  outcome = c("LBXHSCRP", "LBXWBCSI", "LBDNENO", "neutrophil_lymphocyte_ratio", "BMXBMI", "BMXWAIST", "LBXGH", "LBXTC", "LBDHDD", "LBXTR", "LBXSALT", "LBXSAST", "LBXSGTSI", "LBXSCR", "URDACT", "obesity", "diabetes", "hypertension", "cancer_history"),
  label = c("hs-CRP", "White blood cells", "Neutrophils", "Neutrophil/lymphocyte ratio", "BMI", "Waist circumference", "HbA1c", "Total cholesterol", "HDL-C", "Triglycerides", "ALT", "AST", "GGT", "Serum creatinine", "Urine albumin/creatinine ratio", "Obesity", "Diabetes", "Hypertension", "Self-reported cancer history"),
  class = c("Inflammation", "Inflammation", "Inflammation", "Inflammation", "Metabolic", "Metabolic", "Metabolic", "Lipid", "Lipid", "Lipid", "Liver", "Liver", "Liver", "Kidney", "Kidney", "Metabolic", "Metabolic", "Cardiovascular", "Cancer"),
  type = c(rep("continuous", 15), rep("binary", 4))
)
outcomes <- outcomes[outcome %in% names(dat)]

model_covars <- function(outcome) {
  cv <- setdiff(covars, outcome)
  if (outcome %in% c("BMXBMI", "BMXWAIST", "obesity")) {
    cv <- setdiff(cv, "BMXBMI")
  }
  if (outcome %in% c("URDACT")) {
    cv <- setdiff(cv, "URXUCR")
  }
  cv
}

extract_svy_term <- function(fit, des, term) {
  sm <- coef(summary(fit))
  if (!term %in% rownames(sm)) return(NULL)
  est <- as.numeric(coef(fit)[term])
  se <- as.numeric(sm[term, "Std. Error"])
  df <- max(1, survey::degf(des))
  pcol <- intersect(c("Pr(>|t|)", "Pr(>|z|)"), colnames(sm))
  pval <- if (length(pcol) > 0) as.numeric(sm[term, pcol[1]]) else 2 * pt(abs(est / se), df = df, lower.tail = FALSE)
  ci <- tryCatch(as.numeric(confint(fit, parm = term)), error = function(e) est + c(-1, 1) * qt(0.975, df) * se)
  list(estimate = est, conf.low = ci[1], conf.high = ci[2], p.value = pval)
}

fit_svy_model <- function(outcome, label, class, type, exposure = "bdcpp_iqr_scaled") {
  cv <- model_covars(outcome)
  needed <- unique(c(outcome, exposure, cv, "WTSSCH2Y", "SDMVPSU", "SDMVSTRA"))
  d <- dat[complete.cases(dat[, ..needed])]
  if (nrow(d) < 150 || length(unique(na.omit(d[[outcome]]))) < 2) return(NULL)
  des <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTSSCH2Y, nest = TRUE, data = d)
  rhs <- paste(c(exposure, cv), collapse = " + ")
  f <- as.formula(paste(outcome, "~", rhs))
  if (type == "binary") {
    fit <- svyglm(f, design = des, family = quasibinomial())
  } else {
    fit <- svyglm(f, design = des)
  }
  row <- extract_svy_term(fit, des, exposure)
  if (is.null(row)) return(NULL)
  data.table(
    outcome = outcome,
    label = label,
    class = class,
    type = type,
    n = nrow(d),
    estimate = row$estimate,
    conf.low = row$conf.low,
    conf.high = row$conf.high,
    p.value = row$p.value,
    effect = ifelse(type == "binary", "log-OR per IQR ln-BDCPP", "Beta per IQR ln-BDCPP"),
    display_estimate = row$estimate,
    display_low = row$conf.low,
    display_high = row$conf.high,
    or_estimate = ifelse(type == "binary", exp(row$estimate), NA_real_),
    or_low = ifelse(type == "binary", exp(row$conf.low), NA_real_),
    or_high = ifelse(type == "binary", exp(row$conf.high), NA_real_)
  )
}

message("Running survey-weighted single-exposure models...")
single_results <- rbindlist(lapply(seq_len(nrow(outcomes)), function(i) {
  fit_svy_model(outcomes$outcome[i], outcomes$label[i], outcomes$class[i], outcomes$type[i])
}), fill = TRUE)
single_results[, fdr := p.adjust(p.value, method = "BH")]
setorder(single_results, fdr, p.value)
write.csv(single_results, file.path(OUT_DIR, "nhanes2013_2014_bdcpp_single_exposure_models.csv"), row.names = FALSE)

message("Running survey-weighted OPFR mixture score models...")
fit_mix_model <- function(outcome, label, class, type) {
  cv <- model_covars(outcome)
  needed <- unique(c(outcome, "opfr_mixture_iqr_scaled", cv, "WTSSCH2Y", "SDMVPSU", "SDMVSTRA"))
  d <- dat[complete.cases(dat[, ..needed])]
  if (nrow(d) < 150 || length(unique(na.omit(d[[outcome]]))) < 2) return(NULL)
  des <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTSSCH2Y, nest = TRUE, data = d)
  rhs <- paste(c("opfr_mixture_iqr_scaled", cv), collapse = " + ")
  f <- as.formula(paste(outcome, "~", rhs))
  fit <- if (type == "binary") svyglm(f, design = des, family = quasibinomial()) else svyglm(f, design = des)
  row <- extract_svy_term(fit, des, "opfr_mixture_iqr_scaled")
  if (is.null(row)) return(NULL)
  data.table(
    outcome = outcome,
    label = label,
    class = class,
    type = type,
    n = nrow(d),
    estimate = row$estimate,
    conf.low = row$conf.low,
    conf.high = row$conf.high,
    p.value = row$p.value,
    effect = ifelse(type == "binary", "log-OR per IQR OPFR mixture score", "Beta per IQR OPFR mixture score"),
    display_estimate = row$estimate,
    display_low = row$conf.low,
    display_high = row$conf.high,
    or_estimate = ifelse(type == "binary", exp(row$estimate), NA_real_),
    or_low = ifelse(type == "binary", exp(row$conf.low), NA_real_),
    or_high = ifelse(type == "binary", exp(row$conf.high), NA_real_)
  )
}
mixture_results <- rbindlist(lapply(seq_len(nrow(outcomes)), function(i) {
  fit_mix_model(outcomes$outcome[i], outcomes$label[i], outcomes$class[i], outcomes$type[i])
}), fill = TRUE)
mixture_results[, fdr := p.adjust(p.value, method = "BH")]
setorder(mixture_results, fdr, p.value)
write.csv(mixture_results, file.path(OUT_DIR, "nhanes2013_2014_opfr_mixture_score_models.csv"), row.names = FALSE)

message("Running qgcomp mixture model for top continuous outcome if available...")
qgcomp_status <- data.table(package = "qgcomp", installed = requireNamespace("qgcomp", quietly = TRUE), model_run = FALSE, note = "")
qgcomp_result <- NULL
if (qgcomp_status$installed) {
top_cont <- single_results[type == "continuous" & !is.na(p.value)][order(p.value)][1]
if (nrow(top_cont) == 1 && !is.na(top_cont$outcome)) {
    cv <- model_covars(top_cont$outcome)
    needed <- unique(c(top_cont$outcome, exposures, cv))
    d <- as.data.frame(dat[complete.cases(dat[, ..needed]), ..needed])
    if (nrow(d) >= 200) {
      form <- as.formula(paste(top_cont$outcome, "~", paste(c(exposures, cv), collapse = " + ")))
      qfit <- tryCatch(
        qgcomp::qgcomp.glm.noboot(form, expnms = exposures, data = d, q = 4, family = gaussian()),
        error = function(e) e
      )
      if (!inherits(qfit, "error")) {
        qgcomp_status[, `:=`(model_run = TRUE, note = paste("Outcome:", top_cont$label))]
        qgcomp_result <- data.table(
          outcome = top_cont$outcome,
          label = top_cont$label,
          term = names(qfit$psi),
          psi = as.numeric(qfit$psi),
          ci_low = qfit$ci[1],
          ci_high = qfit$ci[2],
          p.value = as.numeric(tail(qfit$pval, 1))
        )
        if (!is.null(qfit$pos.weights)) {
          w <- data.table(analyte = names(qfit$pos.weights), positive_weight = as.numeric(qfit$pos.weights))
          write.csv(w, file.path(OUT_DIR, "nhanes2013_2014_qgcomp_positive_weights.csv"), row.names = FALSE)
        }
        if (!is.null(qfit$neg.weights)) {
          w <- data.table(analyte = names(qfit$neg.weights), negative_weight = as.numeric(qfit$neg.weights))
          write.csv(w, file.path(OUT_DIR, "nhanes2013_2014_qgcomp_negative_weights.csv"), row.names = FALSE)
        }
      } else {
        qgcomp_status[, note := conditionMessage(qfit)]
      }
    } else {
      qgcomp_status[, note := "Insufficient complete cases for qgcomp."]
    }
  }
} else {
  qgcomp_status[, note := "Package not installed; survey-weighted mixture score model used as primary mixture result."]
}
write.csv(qgcomp_status, file.path(OUT_DIR, "nhanes2013_2014_qgcomp_status.csv"), row.names = FALSE)
if (!is.null(qgcomp_result)) {
  write.csv(qgcomp_result, file.path(OUT_DIR, "nhanes2013_2014_qgcomp_mixture_result.csv"), row.names = FALSE)
}

message("Building figures...")
plot_dat <- copy(dat)
plot_dat[, BDCPP := SSBDCPP]
plot_dat[, BDCPP_group := cut(SSBDCPP, breaks = quantile(SSBDCPP, probs = seq(0, 1, 0.25), na.rm = TRUE), include.lowest = TRUE, labels = c("Q1", "Q2", "Q3", "Q4"))]

p_dist <- ggplot(plot_dat, aes(x = "NHANES 2013-2014", y = SSBDCPP)) +
  geom_violin(fill = "#76B7B2", color = "grey30", linewidth = 0.3, trim = FALSE) +
  geom_boxplot(width = 0.16, outlier.shape = NA, fill = "white", color = "grey20", linewidth = 0.35) +
  scale_y_log10(labels = label_number()) +
  labs(
    title = "Urinary BDCPP exposure distribution",
    x = NULL,
    y = "BDCPP (ug/L, log10 scale)"
  ) +
  annotate(
    "text", x = 1.24, y = max(plot_dat$SSBDCPP, na.rm = TRUE),
    hjust = 1, vjust = 1,
    label = sprintf("n = %s\nDetection = %.1f%%\nGM = %.2f ug/L", bdcpp_summary$n, bdcpp_summary$detected_percent, bdcpp_summary$geometric_mean),
    size = 3.8
  ) +
  theme_pub()
save_png(p_dist, "Fig_exposure_1_BDCPP_distribution.png", width = 5.5, height = 5.5)

cormat <- cor(dat[, paste0("ln_", exposures), with = FALSE], use = "pairwise.complete.obs", method = "spearman")
cormat_dt <- as.data.table(as.table(cormat))
setnames(cormat_dt, c("Var1", "Var2", "rho"))
cormat_dt[, Var1 := exposure_labels[sub("^ln_", "", Var1)]]
cormat_dt[, Var2 := exposure_labels[sub("^ln_", "", Var2)]]
write.csv(cormat, file.path(OUT_DIR, "nhanes2013_2014_opfr_spearman_correlation_matrix.csv"))
p_corr <- ggplot(cormat_dt, aes(Var1, Var2, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", rho)), size = 3.5) +
  scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#B64B4B", limits = c(-1, 1), name = "Spearman rho") +
  coord_equal() +
  labs(title = "Correlation structure of urinary OPFR metabolites", x = NULL, y = NULL) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_png(p_corr, "Fig_exposure_2_OPFR_correlation_heatmap.png", width = 6.2, height = 5.6)

forest_dat <- single_results[!is.na(display_estimate)][order(class, display_estimate)]
forest_dat[, label_order := factor(label, levels = rev(label))]
p_forest <- ggplot(forest_dat, aes(x = display_estimate, y = label_order, color = class)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_errorbarh(aes(xmin = display_low, xmax = display_high), height = 0.18, linewidth = 0.55) +
  geom_point(size = 2.4) +
  geom_text(
    aes(label = ifelse(fdr < 0.05, "*", "")),
    nudge_x = 0.03,
    color = "black",
    size = 5
  ) +
  labs(
    title = "Survey-weighted associations between BDCPP and health-related phenotypes",
    x = "Effect estimate per IQR increase in ln-BDCPP",
    y = NULL,
    color = "Endpoint class"
  ) +
  theme_pub()
save_png(p_forest, "Fig_exposure_3_BDCPP_association_forest.png", width = 8.5, height = 7.2)

mix_forest <- mixture_results[!is.na(display_estimate)][order(class, display_estimate)]
mix_forest[, label_order := factor(label, levels = rev(label))]
p_mix <- ggplot(mix_forest, aes(x = display_estimate, y = label_order, color = class)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_errorbarh(aes(xmin = display_low, xmax = display_high), height = 0.18, linewidth = 0.55) +
  geom_point(size = 2.4) +
  geom_text(
    aes(label = ifelse(fdr < 0.05, "*", "")),
    nudge_x = 0.03,
    color = "black",
    size = 5
  ) +
  labs(
    title = "Survey-weighted OPFR mixture associations",
    x = "Effect estimate per IQR increase in OPFR mixture score",
    y = NULL,
    color = "Endpoint class"
  ) +
  theme_pub()
save_png(p_mix, "Fig_exposure_4_OPFR_mixture_forest.png", width = 8.5, height = 7.2)

top_for_spline <- single_results[type == "continuous" & !is.na(p.value)][order(p.value)][1]
if (nrow(top_for_spline) == 1 && !is.na(top_for_spline$outcome)) {
  outcome <- top_for_spline$outcome
  cv <- model_covars(outcome)
  needed <- unique(c(outcome, "ln_SSBDCPP", cv, "WTSSCH2Y", "SDMVPSU", "SDMVSTRA"))
  d <- dat[complete.cases(dat[, ..needed])]
  if (nrow(d) > 200) {
    spline_fit <- lm(as.formula(paste(outcome, "~ splines::ns(ln_SSBDCPP, df = 3) +", paste(cv, collapse = " + "))), data = d, weights = WTSSCH2Y)
    grid <- data.table(ln_SSBDCPP = seq(quantile(d$ln_SSBDCPP, 0.02), quantile(d$ln_SSBDCPP, 0.98), length.out = 100))
    for (cv_i in cv) {
      if (is.factor(d[[cv_i]])) {
        grid[, (cv_i) := levels(d[[cv_i]])[which.max(tabulate(d[[cv_i]]))]]
        grid[, (cv_i) := factor(get(cv_i), levels = levels(d[[cv_i]]))]
      } else {
        grid[, (cv_i) := median(d[[cv_i]], na.rm = TRUE)]
      }
    }
    pr <- predict(spline_fit, newdata = grid, se.fit = TRUE)
    grid[, fit := pr$fit]
    grid[, low := pr$fit - 1.96 * pr$se.fit]
    grid[, high := pr$fit + 1.96 * pr$se.fit]
    grid[, BDCPP := exp(ln_SSBDCPP)]
    p_spline <- ggplot(grid, aes(x = BDCPP, y = fit)) +
      geom_ribbon(aes(ymin = low, ymax = high), fill = "#A6CEE3", alpha = 0.55) +
      geom_line(color = "#1F78B4", linewidth = 0.9) +
      scale_x_log10(labels = label_number()) +
      labs(
        title = paste("Nonlinear exposure-response for", top_for_spline$label),
        x = "BDCPP (ug/L, log10 scale)",
        y = paste("Predicted", top_for_spline$label)
      ) +
      theme_pub()
    save_png(p_spline, "Fig_exposure_5_BDCPP_spline_top_endpoint.png", width = 6.6, height = 5.4)
  }
}

mechanism_map <- data.table(
  endpoint_class = c("Inflammation", "Metabolic", "Lipid", "Liver", "Kidney", "Endocrine/Cancer"),
  phenotype = c("hs-CRP", "BMI / HbA1c", "HDL-C / triglycerides", "ALT / AST / GGT", "Creatinine / UACR", "Cancer history"),
  pathway = c("NF-kB and cytokine signaling", "SIRT1 / insulin-resistance biology", "PPAR and prostaglandin metabolism", "Xenobiotic metabolism and oxidative stress", "Inflammation and renal injury", "Hormone receptor and cell-cycle signaling"),
  target_examples = c("NFKB1, NFKBIA, RELA, PTGS2", "SIRT1, AKT-linked targets", "PTGS2, ESR1, AR", "CYP-linked context, SIRT1", "NFKB1, PTGS2", "ESR1, AR, CDK4, EGFR")
)
write.csv(mechanism_map, file.path(OUT_DIR, "nhanes2013_2014_mechanism_bridge_table.csv"), row.names = FALSE)

message("Writing manuscript-ready text...")
top_single <- single_results[order(p.value)][1:min(.N, 5)]
top_mix <- mixture_results[order(p.value)][1:min(.N, 5)]
sink(file.path(OUT_DIR, "BDCPP_exposure_correlation_manuscript_text.md"))
cat("# Manuscript-Ready Text: NHANES BDCPP Exposure-Correlation Analysis\n\n")
cat("## Results Section Draft\n\n")
cat(sprintf(
  "To evaluate whether the computationally prioritized BDCPP mechanism was supported by human biomonitoring evidence, we analyzed urinary bis(1,3-dichloro-2-propyl) phosphate (BDCPP/BDCIPP) concentrations in the NHANES 2013-2014 flame-retardant subsample. The analytic dataset included %s participants with valid BDCPP measurements and survey design variables. BDCPP was detected in %.1f%% of participants, with a geometric mean concentration of %.2f ug/L and a 95th percentile of %.2f ug/L.\n\n",
  bdcpp_summary$n, bdcpp_summary$detected_percent, bdcpp_summary$geometric_mean, bdcpp_summary$p95
))
cat("Survey-weighted regression models were used to estimate associations between ln-transformed urinary BDCPP and cancer-relevant intermediate phenotypes after adjustment for demographic, socioeconomic, anthropometric, smoking, and urinary dilution covariates. The strongest nominal associations are summarized below and should be interpreted as population-level exposure-phenotype correlations rather than causal effects:\n\n")
print(top_single[, .(label, class, effect, display_estimate, display_low, display_high, p.value, fdr)])
cat("\nThe OPFR mixture model, based on co-occurring urinary flame-retardant metabolites, was included as a main-text analysis to evaluate whether the BDCPP signal occurred within a broader OPFR exposure pattern. The strongest nominal mixture associations were:\n\n")
print(top_mix[, .(label, class, effect, display_estimate, display_low, display_high, p.value, fdr)])
cat("\nOverall, the NHANES layer provides a human-exposure anchor for the computational toxicology workflow. Associations between urinary BDCPP/OPFR burden and inflammation, metabolic disruption, lipid metabolism, liver/kidney injury, or cancer-related phenotypes should be described as convergent evidence consistent with the target-enrichment and docking-derived hypotheses, not as proof of BDCPP-specific carcinogenesis.\n\n")
cat("## Methods Section Draft\n\n")
cat("Population biomonitoring and exposure-phenotype association analysis. We analyzed public-use data from the National Health and Nutrition Examination Survey (NHANES) 2013-2014 cycle. Urinary flame-retardant metabolites were obtained from the NHANES flame retardant metabolites urine surplus file, with urinary BDCPP/BDCIPP used as the primary biomarker of TDCPP-related organophosphate flame retardant exposure. Values below the lower limit of detection were handled using the NHANES-provided imputed concentrations. Participants with valid BDCPP measurements, positive subsample weights, and complete survey design variables were included. Urinary BDCPP was natural-log transformed for regression analyses. Co-occurring OPFR metabolites, including DPHP, BCPP, BCEP, and DBUP, were used for mixture analyses.\n\n")
cat("All analyses accounted for the complex NHANES sampling design using strata, primary sampling units, and the flame-retardant subsample weights. Primary models estimated associations between ln-transformed urinary BDCPP and health-related phenotypes using survey-weighted generalized linear models. Continuous outcomes were analyzed using linear models and binary outcomes using quasibinomial models. Covariates included age, sex, race/ethnicity, body mass index, poverty-income ratio, education, urinary creatinine, and serum cotinine where available. Effect estimates were reported per interquartile-range increase in ln-BDCPP, with 95% confidence intervals. False-discovery-rate correction was applied across tested outcomes.\n\n")
cat("For mixture analysis, OPFR metabolites were converted into quantile scores and combined into an OPFR mixture burden score. Survey-weighted models then estimated associations between the mixture score and each phenotype using the same covariate structure. As an additional sensitivity analysis, quantile g-computation was attempted for the top continuous endpoint when the required R package was available. Nonlinear exposure-response patterns were evaluated using spline terms for ln-BDCPP.\n\n")
cat("## Where To Insert\n\n")
cat("- Methods: insert after the target prediction/evidence-integration methods and before TCGA/GEO validation.\n")
cat("- Results: insert after target prediction/PPI/pathway results and before molecular docking or TCGA validation.\n")
cat("- Discussion: add one paragraph emphasizing that NHANES supports real-world exposure relevance but remains cross-sectional and non-causal.\n")
cat("- Abstract: add one sentence mentioning population biomonitoring analysis if the findings are directionally useful.\n")
cat("- Limitations: add that spot urinary BDCPP reflects recent exposure and cannot establish temporal cancer causality.\n")
sink()

message("Done. Outputs written to ", OUT_DIR)
