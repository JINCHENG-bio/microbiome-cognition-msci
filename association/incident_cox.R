# Figure 4a,b. Rscript incident_cox.R DATA_DIR OUTPUT.csv
# Inputs: diagnosis.xlsx (sheet diagnosis), visit_intervals.csv (months),
# paired_clinical_wide.rds, adjusted/mmuphin_adjusted_<layer>.rds.
# One row per feature and analysis, including fits with insufficient data.
suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(survival)
})

as_number <- function(x) {
  if (is.numeric(x)) return(as.numeric(x))
  text <- trimws(tolower(as.character(x)))
  numbers <- suppressWarnings(as.numeric(text))
  if (sum(is.finite(numbers)) >= 0.8 * sum(!is.na(text))) return(numbers)
  code <- c(no=0, n=0, "false"=0, female=0, yes=1, y=1, "true"=1, male=1)
  unname(code[text])
}

endpoint <- function(d, stages, times) {
  # First impaired visit, or last observed diagnosis for a censored participant.
  visits <- as.matrix(d[, ..stages])
  intervals <- as.matrix(d[, ..times])
  wave <- apply(visits, 1, function(row) {
    cases <- which(row %in% c("MCI", "D"))
    if (length(cases)) return(cases[1])
    tail(c(NA_integer_, which(row == "N")), 1)
  })
  keep <- which(!is.na(wave))
  index <- cbind(keep, wave[keep])
  result <- data.table(MRID=d$MRID[keep], time=intervals[index],
                       status=as.integer(visits[index] %in% c("MCI", "D")))
  stopifnot(!anyDuplicated(result$MRID), all(is.finite(result$time)), all(result$time > 0))
  result
}

fit_feature <- function(x, records, covars) {
  # Standardize across available exposures before complete-case covariate filtering.
  d <- copy(records)
  d[, exposure := as.numeric(scale(x))]
  vars <- c("time", "status", "exposure", covars)
  d <- d[complete.cases(d[, ..vars])]
  out <- data.table(n=nrow(d), events=sum(d$status), hr=NA_real_, ci_low=NA_real_,
                    ci_high=NA_real_, p_value=NA_real_, ph_p_value=NA_real_, model_note=NA_character_)
  if (nrow(d) < 40L || sum(d$status) < 10L || !isTRUE(sd(d$exposure) > 0)) {
    out[, model_note := "insufficient_complete_data"]
    return(out)
  }
  varying <- covars[vapply(d[, ..covars], function(v) uniqueN(v) > 1L, logical(1))]
  form <- reformulate(c("exposure", varying), response="Surv(time, status)")
  warnings <- character()
  fit <- tryCatch(withCallingHandlers(coxph(form, data=d, ties="efron", x=TRUE),
    warning=function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error=identity)
  if (inherits(fit, "error")) {
    out[, model_note := conditionMessage(fit)]
    return(out)
  }
  coef <- summary(fit)$coefficients["exposure", ]
  beta <- unname(coef["coef"])
  se <- unname(coef["se(coef)"])
  ph <- tryCatch(cox.zph(fit, transform="km")$table["exposure", "p"], error=function(e) NA_real_)
  out[, c("hr","ci_low","ci_high","p_value","ph_p_value") :=
        list(exp(beta), exp(beta-1.96*se), exp(beta+1.96*se), unname(coef["Pr(>|z|)"]), ph)]
  if (length(warnings)) out[, model_note := paste(unique(warnings), collapse=" | ")]
  out
}

incident_cox <- function(data_dir) {
  read_layer <- function(name) readRDS(file.path(data_dir, "adjusted", paste0("mmuphin_adjusted_", name, ".rds")))
  clinical <- as.data.table(read_excel(file.path(data_dir, "diagnosis.xlsx"), sheet="diagnosis"))
  clinical[, MRID := sprintf("MR%05d", as.integer(ID))]
  times <- c("base_fo_diff", "base_20_diff", "base_22_diff", "fo_20_diff", "fo_22_diff")
  intervals <- unique(fread(file.path(data_dir, "visit_intervals.csv"), select=c("MRID", times)))
  stopifnot(!anyDuplicated(clinical$MRID), !anyDuplicated(intervals$MRID))
  clinical <- merge(clinical, intervals, by="MRID", all.x=TRUE)
  meta <- as.data.table(read_layer("bac_species")$sample_metadata)
  paired <- as.data.table(readRDS(file.path(data_dir, "paired_clinical_wide.rds")))
  stopifnot(!anyDuplicated(paired$MRID))
  clinical <- clinical[cognition == 0 & MRID %in% meta[timepoint=="baseline" & cognitive_stage=="N", subject_id]]
  visits <- c("cognition_1819", "cognition_2020", "cognition_2022")
  baseline <- endpoint(clinical, visits, times[1:3])
  second <- clinical[cognition_1819=="N" & MRID %in% paired$MRID & MRID %in% meta[timepoint=="followup", subject_id]]
  landmark <- endpoint(second, visits[2:3], times[4:5])
  base_cov <- c("baseline_age","sex","education","apoe4","baseline_BMI","baseline_log10_reads")
  change_cov <- c(base_cov, "interval_years", "delta_log10_reads")
  paired[, (change_cov) := lapply(.SD, as_number), .SDcols=change_cov]
  layers <- c("bac_species","bac_func_hmm","bac_func_dbcan2","bac_func_merops","Euk_species","Euk_KO","virus","virus_KO")
  subset_models <- function(clr, records, covars, analysis, name) {
    records <- records[order(MRID)]
    row <- match(records$MRID, rownames(clr))
    stopifnot(!anyNA(row), !anyDuplicated(records$MRID))
    ans <- rbindlist(lapply(seq_len(ncol(clr)), function(j) fit_feature(clr[row,j], records, covars)))
    ans[, c("analysis","micro_type","feature") := list(analysis, name, colnames(clr))]
    ans[is.finite(p_value), fdr_within_feature_type := p.adjust(p_value, method="BH")]
    ans
  }
  result <- lapply(layers, function(name) {
    layer <- read_layer(name)
    m <- as.data.table(layer$sample_metadata)
    x <- as.matrix(layer$clr_adjusted)
    stopifnot(nrow(m)==nrow(x), !anyDuplicated(m[, .(subject_id,timepoint)]))
    if ("sample_id" %in% names(m) && !is.null(rownames(x))) stopifnot(identical(as.character(m$sample_id), rownames(x)))
    b <- which(m$timepoint=="baseline")
    f <- which(m$timepoint=="followup")
    xb <- x[b,,drop=FALSE]
    xf <- x[f,,drop=FALSE]
    rownames(xb) <- m$subject_id[b]
    rownames(xf) <- m$subject_id[f]
    both <- intersect(rownames(xb), rownames(xf))
    delta <- xf[both,,drop=FALSE] - xb[both,,drop=FALSE]
    adj <- m[b, .(MRID=subject_id, baseline_age=age, sex, education, apoe4,
                  baseline_BMI=BMI, baseline_log10_reads=log10_reads)]
    adj[, (base_cov) := lapply(.SD, as_number), .SDcols=base_cov]
    rbind(subset_models(xb, merge(baseline, adj, by="MRID"), base_cov, "Baseline Cox", name),
          subset_models(delta, merge(landmark[MRID %in% both], paired[, c("MRID", change_cov), with=FALSE],
                                     by="MRID"), change_cov, "Landmark Cox", name))
  })
  rbindlist(result)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly=TRUE)
  if (length(args) != 2L) stop("Usage: Rscript incident_cox.R DATA_DIR OUTPUT.csv")
  fwrite(incident_cox(args[1]), args[2])
}
