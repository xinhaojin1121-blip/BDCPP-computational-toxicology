#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  .libPaths(c("~/Rlibs", .libPaths()))
  library(data.table)
  library(survey)
  library(broom)
  library(ggplot2)
  library(scales)
  library(caret)
})

options(survey.lonely.psu = "adjust")
set.seed(20260604)

ROOT <- normalizePath(".", mustWork = TRUE)
OUT_DIR <- file.path(ROOT, "output", "exposure_correlation")
ADV_DIR <- file.path(OUT_DIR, "advanced")
FIG_DIR <- file.path(ADV_DIR, "figures")
dir.create(ADV_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

save_png <- function(plot, filename, width = 8, height = 6) {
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

message("Loading analytic dataset...")
dat <- fread(file.path(OUT_DIR, "nhanes2013_2014_bdcpp_analytic_dataset.csv"))
dat <- dat[!is.na(WTSSCH2Y) & WTSSCH2Y > 0 & !is.na(SDMVPSU) & !is.na(SDMVSTRA)]
dat[, sex := factor(sex)]
dat[, bdcpp_quartile := factor(SSBDCPP_q + 1, levels = 1:4, labels = paste0("Q", 1:4))]
dat[, bdcpp_quartile_num := as.numeric(bdcpp_quartile)]
dat[, age_group := fifelse(RIDAGEYR < 20, "6-19", fifelse(RIDAGEYR < 60, "20-59", "60+"))]
dat[, age_group := factor(age_group, levels = c("6-19", "20-59", "60+"))]

exposures <- c("SSBDCPP", "SSDPHP", "SSBCPP", "SSBCEP", "SSDBUP")
exposure_labels <- c(SSBDCPP = "BDCPP", SSDPHP = "DPHP", SSBCPP = "BCPP", SSBCEP = "BCEP", SSDBUP = "DBUP")
ln_exposures <- paste0("ln_", exposures)
covars_base <- c("RIDAGEYR", "sex", "race_num", "BMXBMI", "INDFMPIR", "education_num", "URXUCR", "LBXCOT")
covars_base <- intersect(covars_base, names(dat))

outcomes <- data.table(
  outcome = c("LBXWBCSI", "LBDNENO", "neutrophil_lymphocyte_ratio", "BMXBMI", "BMXWAIST", "LBXGH", "LBXTC", "LBDHDD", "LBXTR", "LBXSGTSI", "LBXSCR", "URDACT", "obesity", "diabetes", "hypertension", "cancer_history"),
  label = c("White blood cells", "Neutrophils", "Neutrophil/lymphocyte ratio", "BMI", "Waist circumference", "HbA1c", "Total cholesterol", "HDL-C", "Triglycerides", "GGT", "Serum creatinine", "Urine albumin/creatinine ratio", "Obesity", "Diabetes", "Hypertension", "Self-reported cancer history"),
  class = c("Inflammation", "Inflammation", "Inflammation", "Metabolic", "Metabolic", "Metabolic", "Lipid", "Lipid", "Lipid", "Liver", "Kidney", "Kidney", "Metabolic", "Metabolic", "Cardiovascular", "Cancer"),
  type = c(rep("continuous", 12), rep("binary", 4))
)
outcomes <- outcomes[outcome %in% names(dat)]

model_covars <- function(outcome) {
  cv <- setdiff(covars_base, outcome)
  if (outcome %in% c("BMXBMI", "BMXWAIST", "obesity")) cv <- setdiff(cv, "BMXBMI")
  if (outcome == "URDACT") cv <- setdiff(cv, "URXUCR")
  cv
}

fit_quartile_model <- function(outcome, label, class, type) {
  cv <- model_covars(outcome)
  needed <- unique(c(outcome, "bdcpp_quartile", "bdcpp_quartile_num", cv, "WTSSCH2Y", "SDMVPSU", "SDMVSTRA"))
  d <- dat[complete.cases(dat[, ..needed])]
  if (nrow(d) < 150 || length(unique(na.omit(d[[outcome]]))) < 2) return(NULL)
  des <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTSSCH2Y, nest = TRUE, data = d)

  fit_cat <- svyglm(
    as.formula(paste(outcome, "~ bdcpp_quartile +", paste(cv, collapse = " + "))),
    design = des,
    family = if (type == "binary") quasibinomial() else gaussian()
  )
  fit_trend <- svyglm(
    as.formula(paste(outcome, "~ bdcpp_quartile_num +", paste(cv, collapse = " + "))),
    design = des,
    family = if (type == "binary") quasibinomial() else gaussian()
  )
  trend <- extract_svy_term(fit_trend, des, "bdcpp_quartile_num")
  qterms <- paste0("bdcpp_quartileQ", 2:4)
  rows <- rbindlist(lapply(qterms, function(term) {
    r <- extract_svy_term(fit_cat, des, term)
    if (is.null(r)) return(NULL)
    data.table(
      outcome = outcome,
      label = label,
      class = class,
      type = type,
      n = nrow(d),
      quartile = sub("bdcpp_quartile", "", term),
      estimate = r$estimate,
      conf.low = r$conf.low,
      conf.high = r$conf.high,
      p.value = r$p.value,
      p.trend = trend$p.value,
      display_estimate = ifelse(type == "binary", exp(r$estimate), r$estimate),
      display_low = ifelse(type == "binary", exp(r$conf.low), r$conf.low),
      display_high = ifelse(type == "binary", exp(r$conf.high), r$conf.high)
    )
  }), fill = TRUE)
  rows
}

message("Running quartile and trend models...")
quartile_results <- rbindlist(lapply(seq_len(nrow(outcomes)), function(i) {
  fit_quartile_model(outcomes$outcome[i], outcomes$label[i], outcomes$class[i], outcomes$type[i])
}), fill = TRUE)
quartile_results[, fdr_trend := p.adjust(p.trend, method = "BH"), by = quartile]
fwrite(quartile_results, file.path(ADV_DIR, "nhanes2013_2014_bdcpp_quartile_trend_models.csv"))

quartile_plot <- quartile_results[quartile == "Q4"][order(class, display_estimate)]
quartile_plot[, label_order := factor(label, levels = rev(label))]
p_quartile <- ggplot(quartile_plot, aes(x = display_estimate, y = label_order, color = class)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_errorbar(aes(xmin = display_low, xmax = display_high), orientation = "y", width = 0.18, linewidth = 0.55) +
  geom_point(size = 2.3) +
  labs(
    title = "Highest BDCPP quartile versus lowest quartile",
    x = "Q4 versus Q1 effect estimate",
    y = NULL,
    color = "Endpoint class"
  ) +
  theme_pub()
save_png(p_quartile, "Fig_advanced_1_BDCPP_Q4_vs_Q1.png", width = 8.6, height = 7.1)

message("Running sex-stratified and age-stratified models...")
fit_subgroup <- function(group_var, group_value, outcome = "LBXSGTSI", label = "GGT") {
  cv <- setdiff(model_covars(outcome), group_var)
  d <- dat[get(group_var) == group_value]
  needed <- unique(c(outcome, "bdcpp_iqr_scaled", cv, "WTSSCH2Y", "SDMVPSU", "SDMVSTRA"))
  d <- d[complete.cases(d[, ..needed])]
  if (nrow(d) < 80 || length(unique(d[[outcome]])) < 2) return(NULL)
  des <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTSSCH2Y, nest = TRUE, data = d)
  fit <- svyglm(as.formula(paste(outcome, "~ bdcpp_iqr_scaled +", paste(cv, collapse = " + "))), design = des)
  r <- extract_svy_term(fit, des, "bdcpp_iqr_scaled")
  if (is.null(r)) return(NULL)
  data.table(
    outcome = outcome,
    label = label,
    group_var = group_var,
    group = as.character(group_value),
    n = nrow(d),
    estimate = r$estimate,
    conf.low = r$conf.low,
    conf.high = r$conf.high,
    p.value = r$p.value
  )
}

stratified_results <- rbindlist(c(
  lapply(levels(dat$sex), function(g) fit_subgroup("sex", g)),
  lapply(levels(dat$age_group), function(g) fit_subgroup("age_group", g))
), fill = TRUE)
fwrite(stratified_results, file.path(ADV_DIR, "nhanes2013_2014_bdcpp_stratified_GGT_models.csv"))

if (nrow(stratified_results) > 0) {
  stratified_results[, group_label := paste(group_var, group, sep = ": ")]
  p_strat <- ggplot(stratified_results, aes(x = estimate, y = reorder(group_label, estimate))) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    geom_errorbar(aes(xmin = conf.low, xmax = conf.high), orientation = "y", width = 0.16, linewidth = 0.55, color = "#6C7A89") +
    geom_point(size = 2.5, color = "#1F78B4") +
    labs(title = "Stratified BDCPP-GGT associations", x = "Beta per IQR increase in ln-BDCPP", y = NULL) +
    theme_pub()
  save_png(p_strat, "Fig_advanced_2_stratified_BDCPP_GGT.png", width = 7, height = 4.8)
}

message("Running WQS mixture model...")
wqs_status <- data.table(method = "WQS", installed = requireNamespace("gWQS", quietly = TRUE), model_run = FALSE, note = "")
wqs_weights <- NULL
wqs_result <- NULL
if (wqs_status$installed) {
  suppressPackageStartupMessages(library(gWQS))
  outcome <- "LBXSGTSI"
  cv <- model_covars(outcome)
  needed <- unique(c(outcome, exposures, cv))
  d <- as.data.frame(dat[complete.cases(dat[, ..needed]), ..needed])
  if (nrow(d) >= 300) {
    wfit <- tryCatch(
      gwqs(
        as.formula(paste(outcome, "~ wqs +", paste(cv, collapse = " + "))),
        mix_name = exposures,
        data = d,
        q = 4,
        validation = 0.6,
        b = 100,
        b1_pos = FALSE,
        b1_constr = FALSE,
        family = "gaussian",
        seed = 20260604
      ),
      error = function(e) e
    )
    if (!inherits(wfit, "error")) {
      wqs_status[, `:=`(model_run = TRUE, note = "Outcome: GGT; bootstrap=100")]
      sm <- summary(wfit$fit)$coefficients
      if ("wqs" %in% rownames(sm)) {
        wqs_result <- data.table(
          outcome = outcome,
          label = "GGT",
          estimate = sm["wqs", "Estimate"],
          std.error = sm["wqs", "Std. Error"],
          statistic = sm["wqs", "t value"],
          p.value = sm["wqs", "Pr(>|t|)"]
        )
      }
      if (!is.null(wfit$final_weights)) {
        wqs_weights <- as.data.table(wfit$final_weights)
        setnames(wqs_weights, names(wqs_weights), c("analyte", "weight")[seq_along(names(wqs_weights))])
        wqs_weights[, analyte := exposure_labels[analyte]]
      }
    } else {
      wqs_status[, note := conditionMessage(wfit)]
    }
  } else {
    wqs_status[, note := "Insufficient complete cases."]
  }
}
fwrite(wqs_status, file.path(ADV_DIR, "nhanes2013_2014_wqs_status.csv"))
if (!is.null(wqs_result)) fwrite(wqs_result, file.path(ADV_DIR, "nhanes2013_2014_wqs_result_GGT.csv"))
if (!is.null(wqs_weights)) {
  fwrite(wqs_weights, file.path(ADV_DIR, "nhanes2013_2014_wqs_weights_GGT.csv"))
  p_wqs <- ggplot(wqs_weights, aes(x = reorder(analyte, weight), y = weight)) +
    geom_col(fill = "#4E79A7", width = 0.7) +
    coord_flip() +
    labs(title = "WQS mixture weights for GGT", x = NULL, y = "Weight") +
    theme_pub()
  save_png(p_wqs, "Fig_advanced_3_WQS_weights_GGT.png", width = 5.8, height = 4.2)
}

message("Running BKMR mixture model...")
bkmr_status <- data.table(method = "BKMR", installed = requireNamespace("bkmr", quietly = TRUE), model_run = FALSE, note = "")
bkmr_pip_path <- file.path(ADV_DIR, "nhanes2013_2014_bkmr_pips_GGT.csv")
if (file.exists(bkmr_pip_path) && Sys.getenv("FORCE_BKMR", "0") != "1") {
  bkmr_status[, `:=`(model_run = TRUE, note = "Existing BKMR output reused.")]
} else if (bkmr_status$installed) {
  outcome <- "LBXSGTSI"
  cv <- model_covars(outcome)
  needed <- unique(c(outcome, ln_exposures, cv))
  d <- dat[complete.cases(dat[, ..needed])]
  if (nrow(d) >= 300) {
    Z <- scale(as.matrix(d[, ..ln_exposures]))
    X <- model.matrix(as.formula(paste("~", paste(cv, collapse = " + "))), data = d)[, -1, drop = FALSE]
    y <- scale(d[[outcome]])[, 1]
    bfit <- tryCatch(
      bkmr::kmbayes(y = y, Z = Z, X = X, iter = 1200, verbose = FALSE, varsel = TRUE),
      error = function(e) e
    )
    if (!inherits(bfit, "error")) {
      bkmr_status[, `:=`(model_run = TRUE, note = "Outcome: standardized GGT; iter=1200")]
      pips <- as.data.table(bkmr::ExtractPIPs(bfit))
      fwrite(pips, file.path(ADV_DIR, "nhanes2013_2014_bkmr_pips_GGT.csv"))
      pips[, variable := exposure_labels[ln_exposures]]
      p_pip <- ggplot(pips, aes(x = reorder(variable, PIP), y = PIP)) +
        geom_col(fill = "#59A14F", width = 0.7) +
        coord_flip() +
        labs(title = "BKMR posterior inclusion probabilities", x = NULL, y = "PIP") +
        theme_pub()
      save_png(p_pip, "Fig_advanced_4_BKMR_PIPs_GGT.png", width = 5.8, height = 4.2)
    } else {
      bkmr_status[, note := conditionMessage(bfit)]
    }
  } else {
    bkmr_status[, note := "Insufficient complete cases."]
  }
}
fwrite(bkmr_status, file.path(ADV_DIR, "nhanes2013_2014_bkmr_status.csv"))

message("Plotting qgcomp weights...")
pos_path <- file.path(OUT_DIR, "nhanes2013_2014_qgcomp_positive_weights.csv")
neg_path <- file.path(OUT_DIR, "nhanes2013_2014_qgcomp_negative_weights.csv")
q_weights <- rbindlist(list(
  if (file.exists(pos_path)) {
    x <- fread(pos_path)
    if (nrow(x) > 0) data.table(analyte = exposure_labels[x$analyte], direction = "Positive", weight = x$positive_weight)
  },
  if (file.exists(neg_path)) {
    x <- fread(neg_path)
    if (nrow(x) > 0) data.table(analyte = exposure_labels[x$analyte], direction = "Negative", weight = x$negative_weight)
  }
), fill = TRUE)
if (nrow(q_weights) > 0) {
  q_weights[, signed_weight := ifelse(direction == "Negative", -weight, weight)]
  fwrite(q_weights, file.path(ADV_DIR, "nhanes2013_2014_qgcomp_signed_weights_GGT.csv"))
  p_q <- ggplot(q_weights, aes(x = reorder(analyte, signed_weight), y = signed_weight, fill = direction)) +
    geom_col(width = 0.7) +
    coord_flip() +
    scale_fill_manual(values = c(Positive = "#E15759", Negative = "#4E79A7")) +
    labs(title = "qgcomp OPFR mixture weights for GGT", x = NULL, y = "Signed weight", fill = NULL) +
    theme_pub()
  save_png(p_q, "Fig_advanced_5_qgcomp_weights_GGT.png", width = 5.8, height = 4.2)
}

message("Running 127 model-configuration machine-learning benchmark...")
ml_features <- unique(c(
  "RIDAGEYR", "race_num", "education_num", "INDFMPIR", "BMXBMI", "URXUCR", "LBXCOT",
  "RIAGENDR", ln_exposures
))
ml_outcome <- "LBXSGTSI"
ml_needed <- unique(c(ml_outcome, "WTSSCH2Y", ml_features))
ml_dat <- dat[complete.cases(dat[, ..ml_needed]), ..ml_needed]
ml_dat <- ml_dat[is.finite(get(ml_outcome))]

x <- as.data.frame(ml_dat[, ..ml_features])
y <- ml_dat[[ml_outcome]]
w <- ml_dat$WTSSCH2Y

ctrl <- trainControl(method = "cv", number = 5, allowParallel = FALSE, savePredictions = "final")
model_specs <- list(
  glmnet = expand.grid(
    alpha = c(0, 0.25, 0.5, 0.75),
    lambda = 10 ^ seq(-4, 1, length.out = 10)
  ),
  ranger = expand.grid(
    mtry = c(2, 4, 6, 8, 10, 12),
    splitrule = "variance",
    min.node.size = c(1, 5, 10)
  ),
  xgbTree = expand.grid(
    nrounds = c(50, 100),
    max_depth = c(2, 4, 6),
    eta = c(0.03, 0.1),
    gamma = 0,
    colsample_bytree = 0.8,
    min_child_weight = 1,
    subsample = c(0.7, 1.0)
  ),
  svmRadial = expand.grid(
    sigma = 2 ^ c(-8, -6, -4),
    C = 2 ^ c(-1, 0, 1, 2, 3)
  ),
  gbm = expand.grid(
    n.trees = c(50, 100, 150),
    interaction.depth = c(1, 3),
    shrinkage = c(0.05, 0.1),
    n.minobsinnode = 10
  ),
  nnet = expand.grid(
    size = c(1, 3, 5, 7, 9, 11),
    decay = c(0, 0.001, 0.01)
  )
)
stopifnot(sum(vapply(model_specs, nrow, integer(1))) == 127)

fit_one <- function(method, grid) {
  message("  ML method: ", method, " (", nrow(grid), " configs)")
  args <- list(
    x = x,
    y = y,
    weights = w,
    method = method,
    tuneGrid = grid,
    trControl = ctrl,
    metric = "RMSE",
    preProcess = c("center", "scale", "medianImpute")
  )
  if (method == "gbm") args$verbose <- FALSE
  if (method == "nnet") {
    args$trace <- FALSE
    args$maxit <- 300
    args$linout <- TRUE
  }
  tryCatch(do.call(caret::train, args), error = function(e) e)
}

ml_fits <- list()
ml_results <- rbindlist(lapply(names(model_specs), function(method) {
  fit <- fit_one(method, model_specs[[method]])
  ml_fits[[method]] <<- fit
  if (inherits(fit, "error")) {
    return(data.table(method = method, error = conditionMessage(fit)))
  }
  res <- as.data.table(fit$results)
  res[, method := method]
  res[, error := NA_character_]
  res
}), fill = TRUE)

ml_results[, config_id := seq_len(.N)]
setorder(ml_results, RMSE)
fwrite(ml_results, file.path(ADV_DIR, "nhanes2013_2014_127_ml_config_benchmark_GGT.csv"))

p_ml <- ggplot(ml_results[is.na(error)][1:min(.N, 30)], aes(x = reorder(paste(method, config_id, sep = " #"), RMSE), y = RMSE, fill = method)) +
  geom_col(width = 0.7) +
  coord_flip() +
  labs(title = "Top-performing ML configurations for GGT prediction", x = NULL, y = "Cross-validated RMSE", fill = "Model") +
  theme_pub()
save_png(p_ml, "Fig_advanced_6_top30_ML_configs_GGT.png", width = 8, height = 7.2)

best_method <- ml_results[is.na(error)][1, method]
best_fit <- ml_fits[[best_method]]
if (!inherits(best_fit, "error")) {
  vi <- tryCatch(varImp(best_fit)$importance, error = function(e) NULL)
  if (!is.null(vi)) {
    vi_dt <- as.data.table(vi, keep.rownames = "feature")
    score_col <- setdiff(names(vi_dt), "feature")[1]
    setnames(vi_dt, score_col, "importance")
    setorder(vi_dt, -importance)
    fwrite(vi_dt, file.path(ADV_DIR, "nhanes2013_2014_best_ml_variable_importance_GGT.csv"))
    p_vi <- ggplot(vi_dt[1:min(.N, 20)], aes(x = reorder(feature, importance), y = importance)) +
      geom_col(fill = "#B07AA1", width = 0.7) +
      coord_flip() +
      labs(title = paste("Variable importance from best ML model:", best_method), x = NULL, y = "Importance") +
      theme_pub()
    save_png(p_vi, "Fig_advanced_7_best_ML_variable_importance_GGT.png", width = 7, height = 6)
  }
}

ml_summary <- data.table(
  n_samples = nrow(ml_dat),
  n_features = ncol(x),
  n_configurations_requested = 127,
  n_configurations_completed = nrow(ml_results[is.na(error)]),
  best_method = ml_results[is.na(error)][1, method],
  best_RMSE = ml_results[is.na(error)][1, RMSE],
  best_Rsquared = ml_results[is.na(error)][1, Rsquared],
  best_MAE = ml_results[is.na(error)][1, MAE]
)
fwrite(ml_summary, file.path(ADV_DIR, "nhanes2013_2014_127_ml_summary_GGT.csv"))

message("Writing advanced manuscript notes...")
sink(file.path(ADV_DIR, "advanced_exposure_results_and_methods_draft.md"))
cat("# Advanced NHANES Exposure-Correlation Module\n\n")
cat("## What Was Added\n\n")
cat("- Survey-weighted BDCPP quartile models with trend tests.\n")
cat("- Sex- and age-stratified BDCPP-GGT models.\n")
cat("- WQS mixture regression for OPFR metabolites.\n")
cat("- BKMR mixture model with posterior inclusion probabilities.\n")
cat("- qgcomp signed mixture weights plot.\n")
cat("- 127 model-hyperparameter machine-learning benchmark for GGT prediction.\n\n")
cat("## Main-Text Framing\n\n")
cat("Use survey-weighted regression and OPFR mixture models as the main evidence. Present the 127-configuration ML benchmark as robustness/feature-importance evidence, preferably in Supplementary Results unless the target journal welcomes large computational toxicology workflows.\n\n")
cat("## Methods Insert\n\n")
cat("Insert after the NHANES exposure association methods: 'To account for correlated OPFR co-exposure, we applied WQS regression, quantile g-computation, and BKMR. WQS was used to estimate the joint mixture index and component weights; qgcomp estimated directional mixture effects; BKMR evaluated nonlinear and nonadditive mixture contributions. As a machine-learning sensitivity analysis, 127 model-hyperparameter configurations spanning elastic-net regression, random forests, XGBoost, support-vector machines, gradient boosting, and neural networks were evaluated using five-fold cross-validation.'\n\n")
cat("## Results Insert\n\n")
cat("Report the strongest survey-weighted associations first, then mixture-model weights/PIPs, then ML benchmark summary. Do not phrase ML as causal discovery.\n\n")
sink()

message("Advanced outputs written to ", ADV_DIR)
