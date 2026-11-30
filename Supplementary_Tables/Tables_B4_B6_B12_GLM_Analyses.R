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
data <- read.csv("NEON_NcycGuildTaxa_full_data_CLR_25Oct26.csv", row.names=1)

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
mic_preds <- grep("_CLRmean$", names(data), value = TRUE)


### AMMONIFICATION #####################################################################################

# BASE MODEL STRUCTURE
#amm_base <- glmmTMB(
#  ammon_yj ~ predictor + lat + lon +
#    (1 | siteID) + (1 | siteID:plotID) + (1 | horizon) + (1 | sampleTiming),
#  data = data,
#  REML = TRUE)

### RUN BASE MODEL SWAPPING OUT MICROBIAL PREDICTORS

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
#    (1 | siteID) + (1 | siteID:plotID) + (1 | sampleTiming),
#  data = data,
#  REML = TRUE)

### RUN BASE MODEL SWAPPING OUT MICROBIAL PREDICTORS

# ---- Set model parameters ---------------------------------------------------------
predictors <- mic_preds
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


###################################################################################################################
# 3. CONSTRUCT GLM MODELS WITH MICROBE*ENVIRONMENT INTERACTIONS
###################################################################################################################
library(glmmTMB)
library(performance)
library(purrr)

# MODEL STRUCTURE
#glmmTMB(
#  ammon_yj ~ predictor*environmental variable + lat + lon +
#    (1 | siteID) + (1 | siteID:plotID) + (1 | horizon) + (1 | sampleTiming),
#  data = data,
#  REML = TRUE)

### RUN MODEL SWAPPING OUT MICROBIAL PREDICTORS AND ENVIRONMENTAL VARIABLES

# First scale all variables to convert all the variables on the same scale
data <- data %>%
  mutate(across(where(is.character), as.factor)) %>% #also convert all categorical variables to factors
  mutate(across(where(is.numeric), ~ as.vector(scale(.)), .names = "{.col}_sc")) # create new columns for scaled variables and add "_sc" to end of column name

# Create lists of environmental variables
env_vars_cont <- c("soilInorganicNugPerGram_sc", "CNratio_sc", "soilInWaterpH_sc", "soilMoisture_sc",
              "soilTemp_sc", "relEM_orig_sc", "MAT_sc", "MAP_sc", "diurnal_range_sc")
env_vars_cat <- c("nlcdClass", "ecosystem_type", "forests", "forests_shrubs", "sampleTiming")

### BUILD MODEL FUNCTIONS #####################################################################################

# ---- Helper: random-effect terms for a given environment variable ----------
get_rand_terms <- function(env) {
  if (env == "sampleTiming") setdiff(rand_terms_all, "(1 | sampleTiming)")
  else rand_terms_all
}

# ---- Helper: fit model from fixed-effect terms, random terms and data ------
fit_model <- function(fixed_terms, rand_terms, dat) {
  f <- reformulate(c(fixed_terms, rand_terms), response = response)
  glmmTMB(f, data = dat, REML = TRUE)
}

# ---- Helper: label each coefficient by its role ----------------------------
label_term <- function(term, pred, env) {
  t <- gsub("`", "", term)
  vapply(t, function(x) {
    parts <- strsplit(x, ":", fixed = TRUE)[[1]]
    if (x == "(Intercept)")                          "intercept"
    else if (x == pred)                              "predictor"
    else if (x %in% covariates)                      x            # <- CHANGED
    else if (length(parts) == 1 && startsWith(x, env)) "environment"
    else if (length(parts) == 2 &&
             ((parts[1] == pred && startsWith(parts[2], env)) ||
              (parts[2] == pred && startsWith(parts[1], env)))) "interaction"
    else                                             "other"
  }, character(1), USE.NAMES = FALSE)
}

# ---- Helper: standardized coefficients (refit on z-scored variables) -------
get_std_coefs <- function(fixed, rand_terms, d, pred, env) {
  tryCatch({
    d_std <- d
    to_scale <- unique(c(response, pred, env, covariates))      # <- CHANGED
    to_scale <- to_scale[vapply(d_std[to_scale], is.numeric, logical(1))]
    d_std[to_scale] <- lapply(d_std[to_scale], function(x) as.numeric(scale(x)))
    summary(fit_model(fixed, rand_terms, d_std))$coefficients$cond
  }, error = function(e) NULL)
}

# ---- Helper: run one predictor x environment combination -------------------
run_one <- function(pred, env) {
  
  rand_terms <- get_rand_terms(env)
  
  # Use the rows glmmTMB would use anyway (complete cases)
  needed <- unique(c(response, pred, env, covariates, group_vars))  # <- CHANGED
  d <- data[complete.cases(data[needed]), ]
  
  fixed <- c(paste0("`", pred, "` * `", env, "`"), covariates)      # <- CHANGED
  
  # 1) Full model
  m <- fit_model(fixed, rand_terms, d)
  
  # 2) Check covariate significance (lat, lon, fun.seqs)
  coefs <- summary(m)$coefficients$cond
  cov_present <- intersect(covariates, rownames(coefs))             # <- CHANGED
  drop  <- cov_present[coefs[cov_present, "Pr(>|z|)"] > alpha]
  
  # 3) Refit without insignificant covariates (if any)
  if (length(drop) > 0) {
    fixed <- setdiff(fixed, drop)
    m     <- fit_model(fixed, rand_terms, d)
  }
  
  # 4) Raw results from final model
  final_coefs <- summary(m)$coefficients$cond
  r2          <- r2_nakagawa(m)
  est         <- final_coefs[, "Estimate"]
  se          <- final_coefs[, "Std. Error"]
  
  # 5) Standardized results (same final model structure, z-scored variables)
  sc <- get_std_coefs(fixed, rand_terms, d, pred, env)
  if (is.null(sc)) {
    sc <- matrix(NA_real_, nrow = nrow(final_coefs), ncol = 2,
                 dimnames = list(rownames(final_coefs), c("Estimate", "Std. Error")))
  }
  idx     <- match(rownames(final_coefs), rownames(sc))
  std_est <- sc[idx, "Estimate"]
  std_se  <- sc[idx, "Std. Error"]
  
  is_int  <- rownames(final_coefs) == "(Intercept)"
  std_est[is_int] <- NA_real_
  std_se[is_int]  <- NA_real_
  
  tibble(
    predictor        = pred,
    environment      = env,
    term             = rownames(final_coefs),
    term_type        = label_term(rownames(final_coefs), pred, env),
    estimate         = est,
    std_error        = se,
    ci_lower         = est - z_crit * se,
    ci_upper         = est + z_crit * se,
    z_value          = final_coefs[, "z value"],
    p_value          = final_coefs[, "Pr(>|z|)"],
    std_estimate     = unname(std_est),
    std_ci_lower     = unname(std_est - z_crit * std_se),
    std_ci_upper     = unname(std_est + z_crit * std_se),
    R2_marginal      = r2$R2_marginal[[1]],
    R2_conditional   = r2$R2_conditional[[1]],
    pdHess           = isTRUE(m$sdr$pdHess),
    sampleTiming_random = "(1 | sampleTiming)" %in% rand_terms,
    dropped_terms    = if (length(drop) > 0) paste(drop, collapse = ", ") else "none"
  )
}

# ---- Wrapper: record errors instead of stopping ----------------------------
safe_run <- function(pred, env) {
  tryCatch(
    run_one(pred, env),
    error = function(e) {
      message("Model failed for '", pred, "' x '", env, "': ", conditionMessage(e))
      tibble(predictor = pred, environment = env,
             term = NA_character_, term_type = NA_character_,
             estimate = NA_real_, std_error = NA_real_,
             ci_lower = NA_real_, ci_upper = NA_real_,
             z_value = NA_real_, p_value = NA_real_,
             std_estimate = NA_real_, std_ci_lower = NA_real_, std_ci_upper = NA_real_,
             R2_marginal = NA_real_, R2_conditional = NA_real_,
             pdHess = NA,
             sampleTiming_random = NA,
             dropped_terms = paste("FAILED:", conditionMessage(e)))
    }
  )
}


### AMMONIFICATION #####################################################################################

# Get list of microbial predictors (only including microbial functional guilds included in the hypotheses and the microbial classes that were significant in the base model)
ammon_mic <- c("acidobacteriae_CLRmean_sc", "tremellomycetes_CLRmean_sc", "saccharomycetes_CLRmean_sc", "endogonomycetes_CLRmean_sc")
ammon_mic <- c(ammon_mic, "ectomycorrhizal_CLRmean_sc", "oligotroph_CLRmean_sc", "saprotroph_CLRmean_sc")

#separate by fungal vs bacterial
ammon_fun <- c("tremellomycetes_CLRmean_sc", "saccharomycetes_CLRmean_sc", "endogonomycetes_CLRmean_sc",
               "ectomycorrhizal_CLRmean_sc", "saprotroph_CLRmean_sc")
ammon_bac <- c("acidobacteriae_CLRmean_sc", "oligotroph_CLRmean_sc")

#########################################
# FOR CATEGORICAL VARS: INCLUDE SEQ DEPTH

# ===== FUNGI =====

# ---- User settings ---------------------------------------------------------
predictors <- ammon_fun              
alpha      <- 0.05
ci_level   <- 0.95
response   <- "ammon_yj"
group_vars <- c("siteID", "plotID", "horizon", "sampleTiming")
rand_terms_all <- c("(1 | siteID)", "(1 | siteID:plotID)",
                    "(1 | horizon)", "(1 | sampleTiming)")
z_crit     <- qnorm(1 - (1 - ci_level) / 2)

# Covariates that start in the model and are dropped if not significant
covariates <- c("lat_sc", "lon_sc", "fun.seqs_sc")          # <- CHANGED

# ---- All combinations (skip cases where predictor/environment is a covariate
#      or where predictor and environment match) ----------------------------
combos <- expand_grid(pred = predictors, env = env_vars_cat) %>%
  filter(pred != env,
         !pred %in% covariates,                                     # <- CHANGED
         !env  %in% covariates)                                     # <- CHANGED

results_int_ammon_fun_cat <- pmap_dfr(combos, ~ safe_run(..1, ..2))

# ---- Combos with a significant INTERACTION term ------------------
sig_interactions_ammon_fun_cat <- results_int_ammon_fun_cat %>%
  filter(term_type == "interaction",
         !is.na(p_value), p_value < alpha) %>%
  distinct(predictor, environment)
sig_interactions_ammon_fun_cat

# ---- Full details for the significant interaction models ----------
sig_table_ammon_fun_cat <- results_int_ammon_fun_cat %>%
  semi_join(results_int_ammon_fun_cat, by = c("predictor", "environment"))

# ===== BACTERIA =====

predictors <- ammon_bac
covariates <- c("lat_sc", "lon_sc", "bac.seqs_sc")          # <- CHANGED

# ---- All combinations (skip cases where predictor/environment is a covariate
#      or where predictor and environment match) ----------------------------
combos <- expand_grid(pred = predictors, env = env_vars_cat) %>%
  filter(pred != env,
         !pred %in% covariates,                                     # <- CHANGED
         !env  %in% covariates)                                     # <- CHANGED

results_int_ammon_bac_cat <- pmap_dfr(combos, ~ safe_run(..1, ..2))

# ---- Combos with a significant INTERACTION term ------------------
sig_interactions_ammon_bac_cat <- results_int_ammon_bac_cat %>%
  filter(term_type == "interaction",
         !is.na(p_value), p_value < alpha) %>%
  distinct(predictor, environment)
sig_interactions_ammon_bac_cat

# ---- Full details for the significant interaction models ----------
sig_table_ammon_bac_cat <- results_int_ammon_bac_cat %>%
  semi_join(results_int_ammon_bac_cat, by = c("predictor", "environment"))

### NITRIFICATION #####################################################################################

# Get list of microbial predictors (only including microbial functional guilds included in the hypotheses and the microbial classes that were significant in the base model)
nit_mic <- paste0(unlist(sig005_pos_predictors_nit), "_sc") #get the scaled columns
nit_mic <- c(nit_mic, "nitrification_CLRmean_sc", "animal_pathogen_CLRmean_sc", "plant_pathogen_CLRmean_sc")
# remove families for now
nit_mic <- nit_mic[!grepl("ceae|family", nit_mic)]

#separate by fungal vs bacterial
nit_fun <- c("animal_pathogen_CLRmean_sc", "plant_pathogen_CLRmean_sc")
nit_bac <- nit_mic[1:8]

#########################################
# FOR CATEGORICAL VARS: INCLUDE SEQ DEPTH

# ===== FUNGI =====

# ---- User settings ---------------------------------------------------------
predictors <- nit_fun              
alpha      <- 0.05
ci_level   <- 0.95
response   <- "nitrif_yj"
group_vars <- c("siteID", "plotID", "sampleTiming")
rand_terms_all <- c("(1 | siteID)", "(1 | siteID:plotID)",
                    "(1 | sampleTiming)")
z_crit     <- qnorm(1 - (1 - ci_level) / 2)

# Covariates that start in the model and are dropped if not significant
covariates <- c("lat_sc", "lon_sc", "fun.seqs_sc")          # <- CHANGED

# ---- All combinations (skip cases where predictor/environment is a covariate
#      or where predictor and environment match) ----------------------------
combos <- expand_grid(pred = predictors, env = env_vars_cat) %>%
  filter(pred != env,
         !pred %in% covariates,                                     # <- CHANGED
         !env  %in% covariates)                                     # <- CHANGED

results_int_nit_fun_cat <- pmap_dfr(combos, ~ safe_run(..1, ..2))

# ---- Combos with a significant INTERACTION term ------------------
sig_interactions_nit_fun_cat <- results_int_nit_fun_cat %>%
  filter(term_type == "interaction",
         !is.na(p_value), p_value < alpha) %>%
  distinct(predictor, environment)
sig_interactions_nit_fun_cat

# ---- Full details for the significant interaction models ----------
sig_table_nit_fun_cat <- results_int_nit_fun_cat %>%
  semi_join(results_int_nit_fun_cat, by = c("predictor", "environment"))

# ===== BACTERIA =====

predictors <- nit_bac
covariates <- c("lat_sc", "lon_sc", "bac.seqs_sc")          # <- CHANGED

# ---- All combinations (skip cases where predictor/environment is a covariate
#      or where predictor and environment match) ----------------------------
combos <- expand_grid(pred = predictors, env = env_vars_cat) %>%
  filter(pred != env,
         !pred %in% covariates,                                     # <- CHANGED
         !env  %in% covariates)                                     # <- CHANGED

results_int_nit_bac_cat <- pmap_dfr(combos, ~ safe_run(..1, ..2))

# ---- Combos with a significant INTERACTION term ------------------
sig_interactions_nit_bac_cat <- results_int_nit_bac_cat %>%
  filter(term_type == "interaction",
         !is.na(p_value), p_value < alpha) %>%
  distinct(predictor, environment)
sig_interactions_nit_bac_cat

# ---- Full details for the significant interaction models ----------
sig_table_nit_bac_cat <- results_int_nit_bac_cat %>%
  semi_join(results_int_nit_bac_cat, by = c("predictor", "environment"))


################## AMMONIFICATION ####################################

#########################################
# FOR CONTINUOUS VARS: DO NOT INCLUDE SEQ DEPTH

# ---- User settings ---------------------------------------------------------
predictors <- ammon_mic             
alpha      <- 0.05
ci_level   <- 0.95
response   <- "ammon_yj"
group_vars <- c("siteID", "plotID", "horizon", "sampleTiming")
rand_terms_all <- c("(1 | siteID)", "(1 | siteID:plotID)",
                    "(1 | horizon)", "(1 | sampleTiming)")
z_crit     <- qnorm(1 - (1 - ci_level) / 2)

# ---- Helper: random-effect terms for a given environment variable ----------
# If sampleTiming is the environment term, it enters as a fixed effect, so
# its random intercept is removed
get_rand_terms <- function(env) {
  if (env == "sampleTiming") setdiff(rand_terms_all, "(1 | sampleTiming)")
  else rand_terms_all
}

# ---- Helper: fit model from fixed-effect terms, random terms and data ------
fit_model <- function(fixed_terms, rand_terms, dat) {
  f <- reformulate(c(fixed_terms, rand_terms), response = response)
  glmmTMB(f, data = dat, REML = TRUE)
}

# ---- Helper: label each coefficient by its role ----------------------------
# Handles numeric AND categorical environment variables (factor/character
# variables produce coefficients named like "envLevelB" and "pred:envLevelB")
label_term <- function(term, pred, env) {
  t <- gsub("`", "", term)
  vapply(t, function(x) {
    parts <- strsplit(x, ":", fixed = TRUE)[[1]]
    if (x == "(Intercept)")                          "intercept"
    else if (x == pred)                              "predictor"
    else if (x %in% c("lat_sc", "lon_sc"))                 x
    else if (length(parts) == 1 && startsWith(x, env)) "environment"
    else if (length(parts) == 2 &&
             ((parts[1] == pred && startsWith(parts[2], env)) ||
              (parts[2] == pred && startsWith(parts[1], env)))) "interaction"
    else                                             "other"
  }, character(1), USE.NAMES = FALSE)
}

# ---- Helper: standardized coefficients (refit on z-scored variables) -------
# Numeric variables are z-scored BEFORE the product term is formed.
# Categorical variables (e.g., a factor sampleTiming) are left as-is.
get_std_coefs <- function(fixed, rand_terms, d, pred, env) {
  tryCatch({
    d_std <- d
    to_scale <- unique(c(response, pred, env, "lat_sc", "lon_sc"))
    to_scale <- to_scale[vapply(d_std[to_scale], is.numeric, logical(1))]
    d_std[to_scale] <- lapply(d_std[to_scale], function(x) as.numeric(scale(x)))
    summary(fit_model(fixed, rand_terms, d_std))$coefficients$cond
  }, error = function(e) NULL)
}

# ---- Helper: run one predictor x environment combination -------------------
run_one <- function(pred, env) {
  
  rand_terms <- get_rand_terms(env)
  
  # Use the rows glmmTMB would use anyway (complete cases)
  needed <- unique(c(response, pred, env, "lat_sc", "lon_sc", group_vars))
  d <- data[complete.cases(data[needed]), ]
  
  fixed <- c(paste0("`", pred, "` * `", env, "`"), "lat_sc", "lon_sc")
  
  # 1) Full model
  m <- fit_model(fixed, rand_terms, d)
  
  # 2) Check lat/lon significance
  coefs  <- summary(m)$coefficients$cond
  latlon <- intersect(c("lat_sc", "lon_sc"), rownames(coefs))
  drop   <- latlon[coefs[latlon, "Pr(>|z|)"] > alpha]
  
  # 3) Refit without insignificant lat/lon (if any)
  if (length(drop) > 0) {
    fixed <- setdiff(fixed, drop)
    m     <- fit_model(fixed, rand_terms, d)
  }
  
  # 4) Raw results from final model
  final_coefs <- summary(m)$coefficients$cond
  r2          <- r2_nakagawa(m)
  est         <- final_coefs[, "Estimate"]
  se          <- final_coefs[, "Std. Error"]
  
  # 5) Standardized results (same final model structure, z-scored variables)
  sc <- get_std_coefs(fixed, rand_terms, d, pred, env)
  if (is.null(sc)) {
    sc <- matrix(NA_real_, nrow = nrow(final_coefs), ncol = 2,
                 dimnames = list(rownames(final_coefs), c("Estimate", "Std. Error")))
  }
  idx     <- match(rownames(final_coefs), rownames(sc))
  std_est <- sc[idx, "Estimate"]
  std_se  <- sc[idx, "Std. Error"]
  
  is_int  <- rownames(final_coefs) == "(Intercept)"
  std_est[is_int] <- NA_real_
  std_se[is_int]  <- NA_real_
  
  tibble(
    predictor        = pred,
    environment      = env,
    term             = rownames(final_coefs),
    term_type        = label_term(rownames(final_coefs), pred, env),
    estimate         = est,
    std_error        = se,
    ci_lower         = est - z_crit * se,
    ci_upper         = est + z_crit * se,
    z_value          = final_coefs[, "z value"],
    p_value          = final_coefs[, "Pr(>|z|)"],
    std_estimate     = unname(std_est),
    std_ci_lower     = unname(std_est - z_crit * std_se),
    std_ci_upper     = unname(std_est + z_crit * std_se),
    R2_marginal      = r2$R2_marginal[[1]],
    R2_conditional   = r2$R2_conditional[[1]],
    pdHess           = isTRUE(m$sdr$pdHess),
    sampleTiming_random = "(1 | sampleTiming)" %in% rand_terms,
    dropped_terms    = if (length(drop) > 0) paste(drop, collapse = ", ") else "none"
  )
}

# ---- Wrapper: record errors instead of stopping ----------------------------
safe_run <- function(pred, env) {
  tryCatch(
    run_one(pred, env),
    error = function(e) {
      message("Model failed for '", pred, "' x '", env, "': ", conditionMessage(e))
      tibble(predictor = pred, environment = env,
             term = NA_character_, term_type = NA_character_,
             estimate = NA_real_, std_error = NA_real_,
             ci_lower = NA_real_, ci_upper = NA_real_,
             z_value = NA_real_, p_value = NA_real_,
             std_estimate = NA_real_, std_ci_lower = NA_real_, std_ci_upper = NA_real_,
             R2_marginal = NA_real_, R2_conditional = NA_real_,
             pdHess = NA,
             sampleTiming_random = NA,
             dropped_terms = paste("FAILED:", conditionMessage(e)))
    }
  )
}

# ---- All combinations (skip cases where predictor and environment match) ---
combos <- expand_grid(pred = predictors, env = env_vars_cont) %>%
  filter(pred != env)

results_int_ammon <- pmap_dfr(combos, ~ safe_run(..1, ..2))

# ---- Combos with a significant INTERACTION term ------------------
sig_interactions_ammon <- results_int_ammon %>%
  filter(term_type == "interaction",
         !is.na(p_value), p_value < alpha) %>%
  distinct(predictor, environment)
sig_interactions_ammon

# ---- Full details for the significant interaction models ----------
sig_int_table_ammon <- results_int_ammon %>%
  semi_join(sig_interactions_ammon, by = c("predictor", "environment"))
write.csv(sig_int_table_ammon, "/Users/crvietorisz/Desktop/BU/PhD/NEON project/Results/SBB Review/Base_GLMs/CLR transformed data/Interaction models/Ammon_SIG_continuous_interaction_model_results_20Nov26.csv", row.names = FALSE)

# ---- Failed or non-converged models ----------------------------------------
problem_models <- results_int_ammon %>%
  filter(grepl("^FAILED", dropped_terms) | pdHess %in% FALSE) %>%
  distinct(predictor, environment, dropped_terms, pdHess)
problem_models

# COMBINE INTO ONE OUTPUT
ammon_results_full_output <- rbind(results_int_ammon, results_int_ammon_bac_cat, results_int_ammon_fun_cat)

ammon_sig_results_full_output <- rbind(sig_int_table_ammon, sig_table_ammon_bac_cat, sig_table_ammon_fun_cat)


################## NITRIFICATION ####################################

#########################################
# FOR CONTINUOUS VARS: DO NOT INCLUDE SEQ DEPTH

# ---- User settings ---------------------------------------------------------
predictors <- nit_mic             
alpha      <- 0.05
ci_level   <- 0.95
response   <- "nitrif_yj"
group_vars <- c("siteID", "plotID", "sampleTiming")
rand_terms_all <- c("(1 | siteID)", "(1 | siteID:plotID)",
                    "(1 | sampleTiming)")
z_crit     <- qnorm(1 - (1 - ci_level) / 2)

# ---- Helper: random-effect terms for a given environment variable ----------
# If sampleTiming is the environment term, it enters as a fixed effect, so
# its random intercept is removed
get_rand_terms <- function(env) {
  if (env == "sampleTiming") setdiff(rand_terms_all, "(1 | sampleTiming)")
  else rand_terms_all
}

# ---- Helper: fit model from fixed-effect terms, random terms and data ------
fit_model <- function(fixed_terms, rand_terms, dat) {
  f <- reformulate(c(fixed_terms, rand_terms), response = response)
  glmmTMB(f, data = dat, REML = TRUE)
}

# ---- Helper: label each coefficient by its role ----------------------------
# Handles numeric AND categorical environment variables (factor/character
# variables produce coefficients named like "envLevelB" and "pred:envLevelB")
label_term <- function(term, pred, env) {
  t <- gsub("`", "", term)
  vapply(t, function(x) {
    parts <- strsplit(x, ":", fixed = TRUE)[[1]]
    if (x == "(Intercept)")                          "intercept"
    else if (x == pred)                              "predictor"
    else if (x %in% c("lat_sc", "lon_sc"))                 x
    else if (length(parts) == 1 && startsWith(x, env)) "environment"
    else if (length(parts) == 2 &&
             ((parts[1] == pred && startsWith(parts[2], env)) ||
              (parts[2] == pred && startsWith(parts[1], env)))) "interaction"
    else                                             "other"
  }, character(1), USE.NAMES = FALSE)
}

# ---- Helper: standardized coefficients (refit on z-scored variables) -------
# Numeric variables are z-scored BEFORE the product term is formed.
# Categorical variables (e.g., a factor sampleTiming) are left as-is.
get_std_coefs <- function(fixed, rand_terms, d, pred, env) {
  tryCatch({
    d_std <- d
    to_scale <- unique(c(response, pred, env, "lat_sc", "lon_sc"))
    to_scale <- to_scale[vapply(d_std[to_scale], is.numeric, logical(1))]
    d_std[to_scale] <- lapply(d_std[to_scale], function(x) as.numeric(scale(x)))
    summary(fit_model(fixed, rand_terms, d_std))$coefficients$cond
  }, error = function(e) NULL)
}

# ---- Helper: run one predictor x environment combination -------------------
run_one <- function(pred, env) {
  
  rand_terms <- get_rand_terms(env)
  
  # Use the rows glmmTMB would use anyway (complete cases)
  needed <- unique(c(response, pred, env, "lat_sc", "lon_sc", group_vars))
  d <- data[complete.cases(data[needed]), ]
  
  fixed <- c(paste0("`", pred, "` * `", env, "`"), "lat_sc", "lon_sc")
  
  # 1) Full model
  m <- fit_model(fixed, rand_terms, d)
  
  # 2) Check lat/lon significance
  coefs  <- summary(m)$coefficients$cond
  latlon <- intersect(c("lat_sc", "lon_sc"), rownames(coefs))
  drop   <- latlon[coefs[latlon, "Pr(>|z|)"] > alpha]
  
  # 3) Refit without insignificant lat/lon (if any)
  if (length(drop) > 0) {
    fixed <- setdiff(fixed, drop)
    m     <- fit_model(fixed, rand_terms, d)
  }
  
  # 4) Raw results from final model
  final_coefs <- summary(m)$coefficients$cond
  r2          <- r2_nakagawa(m)
  est         <- final_coefs[, "Estimate"]
  se          <- final_coefs[, "Std. Error"]
  
  # 5) Standardized results (same final model structure, z-scored variables)
  sc <- get_std_coefs(fixed, rand_terms, d, pred, env)
  if (is.null(sc)) {
    sc <- matrix(NA_real_, nrow = nrow(final_coefs), ncol = 2,
                 dimnames = list(rownames(final_coefs), c("Estimate", "Std. Error")))
  }
  idx     <- match(rownames(final_coefs), rownames(sc))
  std_est <- sc[idx, "Estimate"]
  std_se  <- sc[idx, "Std. Error"]
  
  is_int  <- rownames(final_coefs) == "(Intercept)"
  std_est[is_int] <- NA_real_
  std_se[is_int]  <- NA_real_
  
  tibble(
    predictor        = pred,
    environment      = env,
    term             = rownames(final_coefs),
    term_type        = label_term(rownames(final_coefs), pred, env),
    estimate         = est,
    std_error        = se,
    ci_lower         = est - z_crit * se,
    ci_upper         = est + z_crit * se,
    z_value          = final_coefs[, "z value"],
    p_value          = final_coefs[, "Pr(>|z|)"],
    std_estimate     = unname(std_est),
    std_ci_lower     = unname(std_est - z_crit * std_se),
    std_ci_upper     = unname(std_est + z_crit * std_se),
    R2_marginal      = r2$R2_marginal[[1]],
    R2_conditional   = r2$R2_conditional[[1]],
    pdHess           = isTRUE(m$sdr$pdHess),
    sampleTiming_random = "(1 | sampleTiming)" %in% rand_terms,
    dropped_terms    = if (length(drop) > 0) paste(drop, collapse = ", ") else "none"
  )
}

# ---- Wrapper: record errors instead of stopping ----------------------------
safe_run <- function(pred, env) {
  tryCatch(
    run_one(pred, env),
    error = function(e) {
      message("Model failed for '", pred, "' x '", env, "': ", conditionMessage(e))
      tibble(predictor = pred, environment = env,
             term = NA_character_, term_type = NA_character_,
             estimate = NA_real_, std_error = NA_real_,
             ci_lower = NA_real_, ci_upper = NA_real_,
             z_value = NA_real_, p_value = NA_real_,
             std_estimate = NA_real_, std_ci_lower = NA_real_, std_ci_upper = NA_real_,
             R2_marginal = NA_real_, R2_conditional = NA_real_,
             pdHess = NA,
             sampleTiming_random = NA,
             dropped_terms = paste("FAILED:", conditionMessage(e)))
    }
  )
}

# ---- All combinations (skip cases where predictor and environment match) ---
combos <- expand_grid(pred = predictors, env = env_vars_cont) %>%
  filter(pred != env)

results_int_nit <- pmap_dfr(combos, ~ safe_run(..1, ..2))

# ---- Combos with a significant INTERACTION term ------------------
sig_interactions_nit <- results_int_nit %>%
  filter(term_type == "interaction",
         !is.na(p_value), p_value < alpha) %>%
  distinct(predictor, environment)
sig_interactions_nit

# ---- Full details for the significant interaction models ----------
sig_int_table_nit <- results_int_nit %>%
  semi_join(sig_interactions_nit, by = c("predictor", "environment"))

# ---- Failed or non-converged models ----------------------------------------
problem_models <- results_int_nit %>%
  filter(grepl("^FAILED", dropped_terms) | pdHess %in% FALSE) %>%
  distinct(predictor, environment, dropped_terms, pdHess)
problem_models

# COMBINE INTO ONE OUTPUT
nit_results_full_output <- rbind(results_int_nit, results_int_nit_bac_cat, results_int_nit_fun_cat)

nit_sig_results_full_output <- rbind(sig_int_table_nit, sig_table_nit_bac_cat, sig_table_nit_fun_cat)

