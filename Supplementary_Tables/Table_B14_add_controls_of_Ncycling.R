# This is the code to run generalized linear models (GLMs) explaining ammonification and nitrification rates using microbial variables
# TESTING THE EFFECTS OF ADDING INORGANIC N AVAILABILITY, SOIL MOISTURE, AND SOIL PH IN THE MODELS
#############################################################################################################################

library(DescTools)
library(ggplot2)
library(moments)
library(glmmTMB)
library(performance)
library(dplyr)
library(purrr)
library(tidyr)
library(tibble)

###################################################################################################################
# READ IN DATA AND TRANSFORM RESPONSE VARIABLES
###################################################################################################################

# read in data
data <- read.csv("NEON_NcycGuildTaxa_full_data_CLR_17Oct26.csv", row.names=1)

# data are skewed --> use Yeo-Johnson transformation to correct for skewness; handles negative values
library(bestNormalize)

# Yeo-Johnson finds optimal lambda automatically
yj_ammon  <- yeojohnson(data$NetAmmonificationPerGramPerDay)
yj_nitrif <- yeojohnson(data$netNitugPerGramPerDay)

data$ammon_yj  <- yj_ammon$x.t
data$nitrif_yj <- yj_nitrif$x.t


###################################################################################################################
# CONSTRUCT GLM MODELS WITH MICROBE*ENVIRONMENT INTERACTIONS
###################################################################################################################

### RUN MODEL SWAPPING OUT MICROBIAL PREDICTORS AND ENVIRONMENTAL VARIABLES

# First scale all variables to convert all the variables on the same scale
data <- data %>%
  mutate(across(where(is.character), as.factor)) %>% #also convert all categorical variables to factors
  mutate(across(where(is.numeric), ~ as.vector(scale(.)), .names = "{.col}_sc")) # create new columns for scaled variables and add "_sc" to end of column name


### AMMONIFICATION #####################################################################################

# Get microbe:environment interaction list
ammon_combos_df <- read.csv("Ammon_SIG_interaction_model_results_FILTERED_20Nov26.csv")
ammon_combos <- unique(ammon_combos_df[c("predictor", "environment")])

# =============================================================================
# 1. PARAMETERS
# =============================================================================
extra_covs       <- c("soilInorganicNugPerGram_sc", "soilMoisture_sc", "soilInWaterpH_sc")
include_baseline <- TRUE     # also fit each combo with no extra covariate
drop_latlon      <- TRUE     # refit without non-significant lat/lon

alpha      <- 0.05
ci_level   <- 0.95
response   <- "ammon_yj"
z_crit     <- qnorm(1 - (1 - ci_level) / 2)

# Random intercepts, named by their grouping variable
rand_map <- c(siteID       = "(1 | siteID)",
              plotID       = "(1 | siteID:plotID)",
              horizon      = "(1 | horizon)",
              sampleTiming = "(1 | sampleTiming)")

# =============================================================================
# 2. SANITY CHECKS
# =============================================================================
ammon_combos <- ammon_combos %>%
  mutate(predictor   = as.character(predictor),
         environment = as.character(environment))

needed  <- unique(c(ammon_combos$predictor, ammon_combos$environment,
                    extra_covs, "lat_sc", "lon_sc", response, names(rand_map)))
missing <- setdiff(needed, names(data))
if (length(missing) > 0)
  stop("Variable(s) not found in data: ", paste(missing, collapse = ", "))

# =============================================================================
# 3. HELPERS
# =============================================================================
bt <- function(x) paste0("`", x, "`")   # backtick-quote non-syntactic names

# Random terms to use: drop any whose grouping variable is a fixed-effect variable
get_rand_terms <- function(fixed_vars) {
  keep <- setdiff(names(rand_map), fixed_vars)
  unname(rand_map[keep])
}

# Fit with warning capture; retry with a different optimizer if Hessian is not PD
fit_model <- function(fixed_terms, rand_terms) {
  f <- reformulate(c(fixed_terms, rand_terms), response = response)
  
  fit_once <- function(ctrl = glmmTMBControl()) {
    warns <- character(0)
    m <- withCallingHandlers(
      glmmTMB(f, data = data, REML = TRUE, control = ctrl),
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    list(model = m, pdHess = isTRUE(m$sdr$pdHess), warns = unique(warns))
  }
  
  res <- fit_once()
  if (!res$pdHess) {
    res2 <- try(fit_once(glmmTMBControl(optimizer = optim,
                                        optArgs = list(method = "BFGS"))),
                silent = TRUE)
    if (!inherits(res2, "try-error") && res2$pdHess) res <- res2
  }
  res
}

# Pre-check: is the fixed-effect design matrix full rank on the rows the model will use?
# (droplevels applies only to a temporary copy used for this check)
is_rank_deficient <- function(fixed, vars, rand_vars_used) {
  d <- data[complete.cases(data[, c(response, vars, rand_vars_used)]), ]
  d <- droplevels(d)
  if (nrow(d) == 0) return(TRUE)
  X <- model.matrix(reformulate(fixed), d)
  qr(X)$rank < ncol(X)
}

# Label each coefficient (handles categorical environments, e.g. pred:sampleTimingSpring)
classify_term <- function(term, pred, env, covar, latlon_terms) {
  parts <- strsplit(term, ":", fixed = TRUE)[[1]]
  if (term == "(Intercept)") return("intercept")
  if (term == pred) return("predictor")
  if (length(parts) == 2 && pred %in% parts &&
      any(startsWith(setdiff(parts, pred), env))) return("interaction")
  if (length(parts) == 1 && startsWith(term, env)) return("environment")
  if (!is.na(covar) && term == covar) return("covariate")
  if (term %in% latlon_terms) return("lat_lon")
  "other"
}

# Placeholder row for skipped / failed models
na_row <- function(pred, env, covar, status) {
  tibble(predictor = pred, environment = env,
         covariate = if (is.na(covar)) "none" else covar,
         term = NA_character_, term_type = NA_character_,
         estimate = NA_real_, std_error = NA_real_,
         ci_lower = NA_real_, ci_upper = NA_real_,
         z_value = NA_real_, p_value = NA_real_, n_obs = NA_integer_,
         R2_marginal = NA_real_, R2_conditional = NA_real_,
         random_terms = NA_character_, dropped_terms = NA_character_,
         status = status)
}

# =============================================================================
# 4. RUN ONE predictor x environment x covariate COMBINATION
# =============================================================================
run_one <- function(pred, env, covar = NA_character_) {
  
  latlon_terms <- setdiff(c("lat_sc", "lon_sc"), env)
  fixed <- c(paste0(bt(pred), "*", bt(env)),
             if (!is.na(covar)) bt(covar),
             latlon_terms)
  vars <- unique(c(pred, env, covar[!is.na(covar)], latlon_terms))
  
  # random effects: remove any whose variable is also in the fixed part
  rand_terms_use <- get_rand_terms(vars)
  rand_vars_use  <- setdiff(names(rand_map), vars)
  
  # 0) Skip rank-deficient designs
  if (is_rank_deficient(fixed, vars, rand_vars_use))
    return(na_row(pred, env, covar, "SKIPPED: rank-deficient fixed effects"))
  
  # 1) Full model
  fm <- fit_model(fixed, rand_terms_use)
  m  <- fm$model
  
  # 2) Drop non-significant lat/lon (only if the fit is trustworthy), then refit
  drop <- character(0)
  if (drop_latlon && fm$pdHess) {
    coefs  <- summary(m)$coefficients$cond
    latlon <- intersect(latlon_terms, rownames(coefs))
    pv     <- coefs[latlon, "Pr(>|z|)"]
    drop   <- latlon[!is.na(pv) & pv > alpha]
    if (length(drop) > 0) {
      fixed <- setdiff(fixed, drop)
      fm    <- fit_model(fixed, rand_terms_use)
      m     <- fm$model
    }
  }
  
  # 3) Extract results from the final model
  final_coefs <- summary(m)$coefficients$cond
  r2  <- tryCatch(r2_nakagawa(m), error = function(e) NULL)
  est <- final_coefs[, "Estimate"]
  se  <- final_coefs[, "Std. Error"]
  term_clean <- gsub("`", "", rownames(final_coefs))
  
  status <- if (!fm$pdHess) {
    "WARNING: non-positive-definite Hessian"
  } else if (length(fm$warns) > 0) {
    paste("WARNING:", paste(fm$warns, collapse = " | "))
  } else "ok"
  
  tibble(
    predictor   = pred,
    environment = env,
    covariate   = if (is.na(covar)) "none" else covar,
    term        = term_clean,
    term_type   = unname(vapply(term_clean, classify_term, character(1),
                                pred = pred, env = env, covar = covar,
                                latlon_terms = latlon_terms)),
    estimate    = est,
    std_error   = se,
    ci_lower    = est - z_crit * se,
    ci_upper    = est + z_crit * se,
    z_value     = final_coefs[, "z value"],
    p_value     = final_coefs[, "Pr(>|z|)"],
    n_obs       = nobs(m),
    R2_marginal    = if (is.null(r2)) NA_real_ else r2$R2_marginal[[1]],
    R2_conditional = if (is.null(r2)) NA_real_ else r2$R2_conditional[[1]],
    random_terms   = paste(rand_terms_use, collapse = " + "),
    dropped_terms  = if (length(drop) > 0) paste(drop, collapse = ", ") else "none",
    status         = status
  )
}

# Errors are recorded, not fatal
safe_run <- function(pred, env, covar) {
  tryCatch(run_one(pred, env, covar),
           error = function(e)
             na_row(pred, env, covar, paste("FAILED:", conditionMessage(e))))
}

# =============================================================================
# 5. BUILD MODEL GRID AND RUN
# =============================================================================
covariate_set <- if (include_baseline) c(NA_character_, extra_covs) else extra_covs

model_grid <- ammon_combos %>%
  select(pred = predictor, env = environment) %>%
  cross_join(tibble(covar = covariate_set)) %>%
  filter(is.na(covar) | env != covar)      # skip models where env is also the covariate

message("Fitting ", nrow(model_grid), " models...")

results_ammon_int <- pmap_dfr(model_grid, safe_run)


# =============================================================================
# 6. SUMMARIES
# =============================================================================

# Interaction terms from well-behaved models, with BH-adjusted p-values within covariate
amm_interaction_results <- results_ammon_int %>%
  filter(term_type == "interaction", status == "ok") %>%
  group_by(covariate) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
  ungroup()

cov_levels <- c("none", extra_covs)

# 1) Terms significant (raw p < alpha) in the no-covariate model
amm_sig_terms <- amm_interaction_results %>%
  filter(covariate == "none", p_value < alpha) %>%
  distinct(predictor, environment, term)

# 2) Wide table: one row per term, one p-value column per covariate
amm_p_compare <- amm_interaction_results %>%
  semi_join(amm_sig_terms, by = c("predictor", "environment", "term")) %>%
  mutate(covariate = factor(covariate, levels = cov_levels)) %>%
  select(predictor, environment, term, covariate, p_value) %>%
  pivot_wider(names_from  = covariate,
              values_from = p_value,
              names_prefix = "p_",
              names_expand = TRUE) %>%     # keeps a column for every covariate
  arrange(p_none)

# 3) Does significance persist with each covariate?
amm_p_cols <- paste0("p_", extra_covs)

amm_p_compare <- amm_p_compare %>%
  mutate(across(all_of(amm_p_cols),
                ~ case_when(is.na(.x)  ~ "no model",
                            .x < alpha ~ "sig",
                            TRUE       ~ "ns"),
                .names = "{.col}_status")) %>%
  rowwise() %>%
  mutate(lost_significance_with = {
    lost <- extra_covs[c_across(all_of(paste0(amm_p_cols, "_status"))) == "ns"]
    if (length(lost) == 0) "none" else paste(lost, collapse = ", ")
  }) %>%
  ungroup()


### NITRIFICATION #####################################################################################

# Get microbe:environment interaction list
nit_combos_df <- read.csv("Nitrif_SIG_interaction_model_results_FILTERED_20Nov26.csv")
nit_combos <- unique(nit_combos_df[c("predictor", "environment")])

# =============================================================================
# 1. PARAMETERS
# =============================================================================
extra_covs       <- c("soilInorganicNugPerGram_sc", "soilMoisture_sc", "soilInWaterpH_sc")
include_baseline <- TRUE     # also fit each combo with no extra covariate
drop_latlon      <- TRUE     # refit without non-significant lat/lon

alpha      <- 0.05
ci_level   <- 0.95
response   <- "nitrif_yj"
z_crit     <- qnorm(1 - (1 - ci_level) / 2)

# Random intercepts, named by their grouping variable
rand_map <- c(siteID       = "(1 | siteID)",
              plotID       = "(1 | siteID:plotID)",
              sampleTiming = "(1 | sampleTiming)")

# =============================================================================
# 2. SANITY CHECKS
# =============================================================================
nit_combos <- nit_combos %>%
  mutate(predictor   = as.character(predictor),
         environment = as.character(environment))

needed  <- unique(c(nit_combos$predictor, nit_combos$environment,
                    extra_covs, "lat_sc", "lon_sc", response, names(rand_map)))
missing <- setdiff(needed, names(data))
if (length(missing) > 0)
  stop("Variable(s) not found in data: ", paste(missing, collapse = ", "))

# =============================================================================
# 5. BUILD MODEL GRID AND RUN
# =============================================================================
covariate_set <- if (include_baseline) c(NA_character_, extra_covs) else extra_covs

model_grid <- nit_combos %>%
  select(pred = predictor, env = environment) %>%
  cross_join(tibble(covar = covariate_set)) %>%
  filter(is.na(covar) | env != covar)      # skip models where env is also the covariate

message("Fitting ", nrow(model_grid), " models...")

results_nit_int <- pmap_dfr(model_grid, safe_run)


# =============================================================================
# 6. SUMMARIES
# =============================================================================

# Interaction terms from well-behaved models, with BH-adjusted p-values within covariate
nit_interaction_results <- results_nit_int %>%
  filter(term_type == "interaction", status == "ok") %>%
  group_by(covariate) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
  ungroup()

cov_levels <- c("none", extra_covs)

# 1) Terms significant (raw p < alpha) in the no-covariate model
nit_sig_terms <- nit_interaction_results %>%
  filter(covariate == "none", p_value < alpha) %>%
  distinct(predictor, environment, term)

# 2) Wide table: one row per term, one p-value column per covariate
nit_p_compare <- nit_interaction_results %>%
  semi_join(nit_sig_terms, by = c("predictor", "environment", "term")) %>%
  mutate(covariate = factor(covariate, levels = cov_levels)) %>%
  select(predictor, environment, term, covariate, p_value) %>%
  pivot_wider(names_from  = covariate,
              values_from = p_value,
              names_prefix = "p_",
              names_expand = TRUE) %>%     # keeps a column for every covariate
  arrange(p_none)

# 3) Does significance persist with each covariate?
nit_p_cols <- paste0("p_", extra_covs)

nit_p_compare <- nit_p_compare %>%
  mutate(across(all_of(nit_p_cols),
                ~ case_when(is.na(.x)  ~ "no model",
                            .x < alpha ~ "sig",
                            TRUE       ~ "ns"),
                .names = "{.col}_status")) %>%
  rowwise() %>%
  mutate(lost_significance_with = {
    lost <- extra_covs[c_across(all_of(paste0(nit_p_cols, "_status"))) == "ns"]
    if (length(lost) == 0) "none" else paste(lost, collapse = ", ")
  }) %>%
  ungroup()

