# This is the code to run generalized linear models (GLMs) explaining ammonification and nitrification rates using microbial variables
#############################################################################################################################

library(DescTools)
library(tidyverse)
library(ggplot2)
library(moments)

###################################################################################################################
# 1. READ IN DATA AND TRANSFORM RESPONSE VARIABLES
###################################################################################################################

# read in data
data <- read.csv("NEON_NcycGuildTaxa_full_data_CLR_19Oct26.csv", row.names=1)

# Examine distribution
ggplot(data, aes(x = NetAmmonificationPerGramPerDay)) +
  geom_histogram(bins = 40) +
  #facet_wrap(~nlcdClass) +
  theme_bw()
ggplot(data, aes(x = netNitugPerGramPerDay)) +
  geom_histogram(bins = 40) +
  #facet_wrap(~nlcdClass) +
  theme_bw()

# check skewness
skewness(data$NetAmmonificationPerGramPerDay, na.rm = TRUE) #7.33 - high skewness!
skewness(data$netNitugPerGramPerDay, na.rm = TRUE) #7.57 - high skewness!

# data are skewed --> use Yeo-Johnson transformation to correct for skewness; handles negative values
library(bestNormalize)

# Yeo-Johnson finds optimal lambda automatically
yj_ammon  <- yeojohnson(data$NetAmmonificationPerGramPerDay)
yj_nitrif <- yeojohnson(data$netNitugPerGramPerDay)

data$ammon_yj  <- yj_ammon$x.t
data$nitrif_yj <- yj_nitrif$x.t

# Report the optimal lambda
cat("Ammonification Yeo-Johnson lambda:", yj_ammon$lambda, "\n") #0.103
cat("Nitrification Yeo-Johnson lambda:", yj_nitrif$lambda, "\n") #-1.058

# Check skewness
skewness(data$ammon_yj,  na.rm = TRUE) # reduced to -2.10
skewness(data$nitrif_yj, na.rm = TRUE) # reduced to -2.28

###################################################################################################################
# 2. CONSTRUCT BASE GLM MODELS
###################################################################################################################
library(glmmTMB)
library(performance)
library(purrr)

# get microbial predictor list
topfam <- read.csv("FamiliesForGLMAnalysis_19Oct26.csv", row.names=1)
amm.fam <- subset(topfam, topfam$class %in% c("endogonomycetes", "saccharomycetes", "tremellomycetes", "acidobacteriae"))
amm_mic_preds <- amm.fam$family
amm_mic_preds <- lapply(amm_mic_preds, function(x) paste0(x, "_CLRmean"))
amm_mic_preds[10] <- "acidobacteriae_subgroup1_CLRmean"

nit.fam <- subset(topfam, ! topfam$class %in% c("bacilli", "nitrospiria", "vicinamibacteria", "acidimicrobiia"))
nit_mic_preds <- nit.fam$family
nit_mic_preds <- lapply(nit_mic_preds, function(x) paste0(x, "_CLRmean"))

### AMMONIFICATION #####################################################################################

# BASE MODEL STRUCTURE
#amm_base <- glmmTMB(
#  ammon_yj ~ predictor + lat + lon +
#    (1 | siteID) + (1 | siteID:plotID) + (1 | horizon) + (1 | sampleTiming),
#  data = data,
#  REML = TRUE)

### RUN BASE MODEL SWAPPING OUT MICROBIAL PREDICTORS

# ---- Set model parameters ---------------------------------------------------------
predictors <- amm_mic_preds
alpha      <- 0.05
ci_level   <- 0.95                           # confidence level for intervals
response   <- "ammon_yj"
rand_terms <- c("(1 | siteID)", "(1 | siteID:plotID)",
                "(1 | horizon)", "(1 | sampleTiming)")
z_crit     <- qnorm(1 - (1 - ci_level) / 2)

# ---- Helper: fit model from a vector of fixed-effect terms -----------------
fit_model <- function(fixed_terms) {
  f <- reformulate(c(fixed_terms, rand_terms), response = response)
  glmmTMB(f, data = data, REML = TRUE)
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

alpha <- 0.05
sig005_pos_predictors_ammon <- results_ammon %>%
  mutate(term_clean = gsub("`", "", term)) %>%   # strip backticks from non-syntactic names
  filter(term_clean == predictor,                # predictor's own row only
         !is.na(p_value),                        # ignore failed models
         p_value < alpha,                        # significant
         estimate > 0) %>%                       # positive slope
  pull(predictor) %>%
  unique()

sig005_pos_predictors_ammon

results_ammon_005 <- subset(results_ammon, results_ammon$predictor %in% sig005_pos_predictors_ammon)


### NITRIFICATION #####################################################################################

# BASE MODEL STRUCTURE
#nit_base <- glmmTMB(
#  nitrif_yj ~ predictor + lat + lon +
#    (1 | siteID) + (1 | siteID:plotID) + (1 | horizon) + (1 | sampleTiming),
#  data = data,
#  REML = TRUE)

### RUN BASE MODEL SWAPPING OUT MICROBIAL PREDICTORS

# ---- Set model parameters ---------------------------------------------------------
predictors <- nit_mic_preds
alpha      <- 0.05
ci_level   <- 0.95                           # confidence level for intervals
response   <- "nitrif_yj"
rand_terms <- c("(1 | siteID)", "(1 | siteID:plotID)", # including horizon as a random effect results in Singular models - removing it for nitrification
                "(1 | sampleTiming)")
z_crit     <- qnorm(1 - (1 - ci_level) / 2)

# ---- Helper: fit model from a vector of fixed-effect terms -----------------
fit_model <- function(fixed_terms) {
  f <- reformulate(c(fixed_terms, rand_terms), response = response)
  glmmTMB(f, data = data, REML = TRUE)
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

alpha <- 0.05
sig005_pos_predictors_nit <- results_nitrif %>%
  mutate(term_clean = gsub("`", "", term)) %>%   # strip backticks from non-syntactic names
  filter(term_clean == predictor,                # predictor's own row only
         !is.na(p_value),                        # ignore failed models
         p_value < alpha,                        # significant
         estimate > 0) %>%                       # positive slope
  pull(predictor) %>%
  unique()
sig005_pos_predictors_nit

results_nitrif_005 <- subset(results_nitrif, results_nitrif$predictor %in% sig005_pos_predictors_nit)

