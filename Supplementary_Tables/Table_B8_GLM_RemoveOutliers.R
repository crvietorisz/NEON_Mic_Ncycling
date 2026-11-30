# This is the code to determine if outliers drive relationships between a microbial group and N transformation rates
#############################################################################################################################

library(DescTools)
library(tidyverse)
library(ggplot2)
library(moments)
library(bestNormalize)

###################################################################################################################
# 1. READ IN DATA AND TRANSFORM RESPONSE VARIABLES
###################################################################################################################

# read in data
data <- read.csv("NEON_NcycGuildTaxa_full_data_CLR_25Oct26.csv", row.names=1)

# Yeo-Johnson finds optimal lambda automatically
yj_ammon  <- yeojohnson(data$NetAmmonificationPerGramPerDay)
yj_nitrif <- yeojohnson(data$netNitugPerGramPerDay)

data$ammon_yj  <- yj_ammon$x.t
data$nitrif_yj <- yj_nitrif$x.t


###################################################################################################################
# 2. IDENTIFY OUTLIERS IN NET AMMONIFICATION AND NITRIFICATION RATES
###################################################################################################################

# Ammonification
x <- na.omit(data$NetAmmonificationPerGramPerDay)
q <- quantile(x, c(0.25, 0.75), na.rm = TRUE)
iqr <- IQR(x, na.rm = TRUE)
upper <- q[2] + 3 * iqr
ammon_no_out <- subset(data, data$NetAmmonificationPerGramPerDay < upper)

# Nitrification
x <- na.omit(data$netNitugPerGramPerDay)
q <- quantile(x, c(0.25, 0.75), na.rm = TRUE)
iqr <- IQR(x, na.rm = TRUE)
upper <- q[2] + 3 * iqr
nit_no_out <- subset(data, data$netNitugPerGramPerDay < upper)


###################################################################################################################
# 2. CONSTRUCT BASE GLM MODELS
###################################################################################################################
library(glmmTMB)
library(performance)
library(purrr)

### AMMONIFICATION #####################################################################################

### RUN BASE MODEL SWAPPING OUT MICROBIAL PREDICTORS

# get microbial predictor list
mic_preds <- c("acidobacteriae_CLRmean", "tremellomycetes_CLRmean", "saccharomycetes_CLRmean", "endogonomycetes_CLRmean")

# ---- Set model parameters ---------------------------------------------------------
predictors <- mic_preds
alpha      <- 0.05
ci_level   <- 0.95                           # confidence level for intervals
response   <- "ammon_yj"
rand_terms <- c("(1 | siteID)", "(1 | siteID:plotID)",
                "(1 | horizon)", "(1 | sampleTiming)")
z_crit     <- qnorm(1 - (1 - ci_level) / 2)

# ---- Helper: fit model from a vector of fixed-effect terms -----------------
fit_model <- function(fixed_terms) {
  f <- reformulate(c(fixed_terms, rand_terms), response = response)
  glmmTMB(f, data = ammon_no_out, REML = TRUE)
}

# ---- Helper: run one predictor through the full workflow -------------------
run_one <- function(pred) {
  
  fixed <- c(paste0("`", pred, "`"), "lat", "lon")
  
  # 1) Full model
  m <- fit_model(fixed)
  
  # 2) Check lat/lon significance
  coefs  <- summary(m)$coefficients$cond
  latlon <- intersect(c("lat", "lon"), rownames(coefs))
  drop   <- latlon[coefs[latlon, "Pr(>|z|)"] > alpha]
  
  # 3) Refit without insignificant lat/lon (if any)
  if (length(drop) > 0) {
    fixed <- setdiff(fixed, drop)
    m     <- fit_model(fixed)
  }
  
  # 4) Extract results from final model
  final_coefs <- summary(m)$coefficients$cond
  r2          <- r2_nakagawa(m)
  est         <- final_coefs[, "Estimate"]
  se          <- final_coefs[, "Std. Error"]
  
  tibble(
    predictor      = pred,
    term           = rownames(final_coefs),
    estimate       = est,
    std_error      = se,
    ci_lower       = est - z_crit * se,
    ci_upper       = est + z_crit * se,
    z_value        = final_coefs[, "z value"],
    p_value        = final_coefs[, "Pr(>|z|)"],
    R2_marginal    = r2$R2_marginal[[1]],
    R2_conditional = r2$R2_conditional[[1]],
    dropped_terms  = if (length(drop) > 0) paste(drop, collapse = ", ") else "none"
  )
}

# ---- Run across all predictors (errors are recorded, not fatal) ------------
safe_run <- function(pred) {
  tryCatch(
    run_one(pred),
    error = function(e) {
      message("Model failed for '", pred, "': ", conditionMessage(e))
      tibble(predictor = pred, term = NA_character_,
             estimate = NA_real_, std_error = NA_real_,
             ci_lower = NA_real_, ci_upper = NA_real_,
             z_value = NA_real_, p_value = NA_real_,
             R2_marginal = NA_real_, R2_conditional = NA_real_,
             dropped_terms = paste("FAILED:", conditionMessage(e)))
    }
  )
}

results_ammon <- map_dfr(predictors, safe_run)

write.csv(results_ammon, "Ammon_Outlier_model_results_CLR_06Nov26.csv", row.names = FALSE)


### NITRIFICATION #####################################################################################

### RUN BASE MODEL SWAPPING OUT MICROBIAL PREDICTORS

# ---- Set model parameters ---------------------------------------------------------
predictors <- c("copiotroph_CLRmean", "denitrification_CLRmean", "bacilli_CLRmean", "acidimicrobiia_CLRmean", 
                "vicinamibacteria_CLRmean", "kd4.96_CLRmean", "nitrospiria_CLRmean")
alpha      <- 0.05
ci_level   <- 0.95                           # confidence level for intervals
response   <- "nitrif_yj"
rand_terms <- c("(1 | siteID)", "(1 | siteID:plotID)", # including horizon as a random effect results in Singular models - removing it for nitrification
                "(1 | sampleTiming)")
z_crit     <- qnorm(1 - (1 - ci_level) / 2)

# ---- Helper: fit model from a vector of fixed-effect terms -----------------
fit_model <- function(fixed_terms) {
  f <- reformulate(c(fixed_terms, rand_terms), response = response)
  glmmTMB(f, data = nit_no_out, REML = TRUE)
}

# ---- Helper: run one predictor through the full workflow -------------------
run_one <- function(pred) {
  
  fixed <- c(paste0("`", pred, "`"), "lat", "lon")
  
  # 1) Full model
  m <- fit_model(fixed)
  
  # 2) Check lat/lon significance
  coefs  <- summary(m)$coefficients$cond
  latlon <- intersect(c("lat", "lon"), rownames(coefs))
  drop   <- latlon[coefs[latlon, "Pr(>|z|)"] > alpha]
  
  # 3) Refit without insignificant lat/lon (if any)
  if (length(drop) > 0) {
    fixed <- setdiff(fixed, drop)
    m     <- fit_model(fixed)
  }
  
  # 4) Extract results from final model
  final_coefs <- summary(m)$coefficients$cond
  r2          <- r2_nakagawa(m)
  est         <- final_coefs[, "Estimate"]
  se          <- final_coefs[, "Std. Error"]
  
  tibble(
    predictor      = pred,
    term           = rownames(final_coefs),
    estimate       = est,
    std_error      = se,
    ci_lower       = est - z_crit * se,
    ci_upper       = est + z_crit * se,
    z_value        = final_coefs[, "z value"],
    p_value        = final_coefs[, "Pr(>|z|)"],
    R2_marginal    = r2$R2_marginal[[1]],
    R2_conditional = r2$R2_conditional[[1]],
    dropped_terms  = if (length(drop) > 0) paste(drop, collapse = ", ") else "none"
  )
}

# ---- Run across all predictors (errors are recorded, not fatal) ------------
safe_run <- function(pred) {
  tryCatch(
    run_one(pred),
    error = function(e) {
      message("Model failed for '", pred, "': ", conditionMessage(e))
      tibble(predictor = pred, term = NA_character_,
             estimate = NA_real_, std_error = NA_real_,
             ci_lower = NA_real_, ci_upper = NA_real_,
             z_value = NA_real_, p_value = NA_real_,
             R2_marginal = NA_real_, R2_conditional = NA_real_,
             dropped_terms = paste("FAILED:", conditionMessage(e)))
    }
  )
}

results_nitrif <- map_dfr(predictors, safe_run)

write.csv(results_nitrif, "Nitrif_Outlier_model_results_CLR_06Nov26.csv", row.names = FALSE)

