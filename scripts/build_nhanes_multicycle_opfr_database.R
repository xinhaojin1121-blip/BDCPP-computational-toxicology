#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  .libPaths(c("~/Rlibs", .libPaths()))
  library(data.table)
  library(haven)
})

ROOT <- normalizePath(".", mustWork = TRUE)
OUT_DIR <- file.path(ROOT, "output", "exposure_correlation")
DATA_DIR <- file.path(OUT_DIR, "nhanes_xpt")
dir.create(DATA_DIR, showWarnings = FALSE, recursive = TRUE)

cycles <- data.table(
  cycle = c("2011-2012", "2013-2014", "2015-2016", "2017-2018", "2017-Mar2020"),
  begin_year = c("2011", "2013", "2015", "2017", "2017"),
  fr_file = c("SSFR_G", "SSFLRT_H", "SSFR_I", "FR_J", "P_FR"),
  demo_file = c("DEMO_G", "DEMO_H", "DEMO_I", "DEMO_J", "P_DEMO"),
  alb_file = c("ALB_CR_G", "ALB_CR_H", "ALB_CR_I", "ALB_CR_J", "P_ALB_CR")
)

download_xpt <- function(file, begin_year) {
  url <- sprintf("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/%s/DataFiles/%s.XPT", begin_year, file)
  dest <- file.path(DATA_DIR, paste0(file, ".XPT"))
  status <- "ok"
  note <- ""
  if (!file.exists(dest) || file.info(dest)$size == 0) {
    ok <- tryCatch({
      download.file(url, dest, mode = "wb", quiet = TRUE)
      TRUE
    }, error = function(e) {
      note <<- conditionMessage(e)
      FALSE
    })
    if (!ok) return(list(data = NULL, status = "download_failed", note = note, url = url))
  }
  dt <- tryCatch(as.data.table(read_xpt(dest)), error = function(e) {
    note <<- conditionMessage(e)
    NULL
  })
  if (is.null(dt)) status <- "read_failed"
  list(data = dt, status = status, note = note, url = url)
}

find_var <- function(names_vec, candidates) {
  hit <- candidates[candidates %in% names_vec]
  if (length(hit) == 0) NA_character_ else hit[1]
}

harmonize_fr <- function(fr, cyc) {
  nms <- names(fr)
  vars <- list(
    BDCPP = find_var(nms, c("SSBDCPP", "URXBDCP", "URXBDC", "URXBDCPP")),
    BDCPP_comment = find_var(nms, c("SSBDCPPL", "URDBDCLC", "URDBDCPLC", "URDBDCPP")),
    DPHP = find_var(nms, c("SSDPHP", "URXDPHP", "URXDPP")),
    DPHP_comment = find_var(nms, c("SSDPHPL", "URDDPHLC", "URXDPHPL")),
    BCPP = find_var(nms, c("SSBCPP", "URXBCPP")),
    BCPP_comment = find_var(nms, c("SSBCPPL", "URDBCPPLC")),
    BCEP = find_var(nms, c("SSBCEP", "URXBCEP", "URXBCE")),
    BCEP_comment = find_var(nms, c("SSBCEPL", "URDBCEPLC")),
    DBUP = find_var(nms, c("SSDBUP", "URXDBUP", "URXDBP")),
    DBUP_comment = find_var(nms, c("SSDBUPL", "URDDBULC")),
    TBBA = find_var(nms, c("SSTBBA", "URXTBBA")),
    TBBA_comment = find_var(nms, c("SSTBBAL", "URDTBBLC")),
    weight = find_var(nms, c("WTSSBG2Y", "WTSSCH2Y", "WTSSBI2Y", "WTSSFR2Y", "WTSB2YR", "WTSBPRP"))
  )
  out <- data.table(SEQN = fr$SEQN)
  out[, cycle := cyc$cycle]
  out[, fr_file := cyc$fr_file]
  out[, fr_weight := if (!is.na(vars$weight)) fr[[vars$weight]] else NA_real_]
  for (v in c("BDCPP", "DPHP", "BCPP", "BCEP", "DBUP", "TBBA")) {
    out[, (v) := if (!is.na(vars[[v]])) fr[[vars[[v]]]] else NA_real_]
    cvar <- paste0(v, "_comment")
    out[, (cvar) := if (!is.na(vars[[cvar]])) fr[[vars[[cvar]]]] else NA_real_]
  }
  attr(out, "varmap") <- data.table(
    cycle = cyc$cycle,
    fr_file = cyc$fr_file,
    harmonized = names(vars),
    source_variable = unlist(vars, use.names = FALSE)
  )
  out
}

harmonize_demo <- function(demo) {
  if (is.null(demo)) return(NULL)
  keep <- intersect(c("SEQN", "SDMVPSU", "SDMVSTRA", "RIDAGEYR", "RIAGENDR", "RIDRETH3", "DMDEDUC2", "INDFMPIR"), names(demo))
  demo[, ..keep]
}

harmonize_alb <- function(alb) {
  if (is.null(alb)) return(NULL)
  keep <- intersect(c("SEQN", "URXUCR", "URXUMA", "URDACT"), names(alb))
  alb[, ..keep]
}

all_data <- list()
status <- list()
varmaps <- list()

for (i in seq_len(nrow(cycles))) {
  cyc <- cycles[i]
  message("Checking ", cyc$cycle, " / ", cyc$fr_file)
  fr_res <- download_xpt(cyc$fr_file, cyc$begin_year)
  demo_res <- download_xpt(cyc$demo_file, cyc$begin_year)
  alb_res <- download_xpt(cyc$alb_file, cyc$begin_year)
  status[[i]] <- data.table(
    cycle = cyc$cycle,
    begin_year = cyc$begin_year,
    fr_file = cyc$fr_file,
    fr_status = fr_res$status,
    fr_note = fr_res$note,
    fr_url = fr_res$url,
    demo_status = demo_res$status,
    alb_status = alb_res$status
  )
  if (is.null(fr_res$data)) next
  hfr <- harmonize_fr(fr_res$data, cyc)
  varmaps[[i]] <- attr(hfr, "varmap")
  demo <- harmonize_demo(demo_res$data)
  alb <- harmonize_alb(alb_res$data)
  merged <- Reduce(function(x, y) merge(x, y, by = "SEQN", all.x = TRUE), Filter(Negate(is.null), list(hfr, demo, alb)))
  all_data[[length(all_data) + 1]] <- merged
}

status_dt <- rbindlist(status, fill = TRUE)
fwrite(status_dt, file.path(OUT_DIR, "nhanes_multicycle_opfr_download_status.csv"))

if (length(varmaps) > 0) {
  varmap_dt <- rbindlist(varmaps, fill = TRUE)
  fwrite(varmap_dt, file.path(OUT_DIR, "nhanes_multicycle_opfr_variable_map.csv"))
}

if (length(all_data) > 0) {
  db <- rbindlist(all_data, fill = TRUE)
  db[, BDCPP_detected := ifelse(!is.na(BDCPP_comment), BDCPP_comment == 0, NA)]
  db[, ln_BDCPP := ifelse(!is.na(BDCPP) & BDCPP > 0, log(BDCPP), NA_real_)]
  db[, BDCPP_creatinine_adjusted := ifelse(!is.na(BDCPP) & !is.na(URXUCR) & URXUCR > 0, BDCPP / URXUCR, NA_real_)]
  db[, ln_BDCPP_creatinine_adjusted := ifelse(!is.na(BDCPP_creatinine_adjusted) & BDCPP_creatinine_adjusted > 0, log(BDCPP_creatinine_adjusted), NA_real_)]
  fwrite(db, file.path(OUT_DIR, "nhanes_multicycle_opfr_bdcpp_database.csv"))
  summary_dt <- db[, .(
    n = .N,
    n_weight_positive = sum(!is.na(fr_weight) & fr_weight > 0),
    n_bdcpp = sum(!is.na(BDCPP)),
    bdcpp_detection_percent = 100 * mean(BDCPP_detected, na.rm = TRUE),
    bdcpp_median = median(BDCPP, na.rm = TRUE),
    bdcpp_geometric_mean = exp(mean(log(BDCPP), na.rm = TRUE)),
    bdcpp_p95 = as.numeric(quantile(BDCPP, 0.95, na.rm = TRUE))
  ), by = .(cycle, fr_file)]
  fwrite(summary_dt, file.path(OUT_DIR, "nhanes_multicycle_bdcpp_summary.csv"))
  print(summary_dt)
}
