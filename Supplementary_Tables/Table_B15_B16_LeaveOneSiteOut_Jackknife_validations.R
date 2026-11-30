# This is the code to run Leave One Site Out and Jackknife model validation
#############################################################################################################################

library(DescTools)
library(tidyverse)
library(ggplot2)
library(moments)
library(glmmTMB)
library(performance)
library(purrr)
library(tibble)
library(car)
library(bestNormalize)

###################################################################################################################
# 1. READ IN DATA AND TRANSFORM RESPONSE VARIABLES
###################################################################################################################

data <- read.csv("NEON_NcycGuildTaxa_full_data_CLR_17Oct26.csv", row.names=1)

# Yeo-Johnson transformation (handles negative values)
yj_ammon  <- yeojohnson(data$NetAmmonificationPerGramPerDay)
yj_nitrif <- yeojohnson(data$netNitugPerGramPerDay)

data$ammon_yj  <- yj_ammon$x.t
data$nitrif_yj <- yj_nitrif$x.t

###################################################################################################################
# 2. DATA PREP
###################################################################################################################

# Scale all numeric variables so they are on the same scale
data <- data %>%
  mutate(across(where(is.character), as.factor)) %>%   # convert categorical variables to factors
  mutate(across(where(is.numeric), ~ as.vector(scale(.)),
                .names = "{.col}_sc"))                  # new scaled columns with "_sc" suffix

# List of environmental variables
env_vars <- c("nlcdClass", "ecosystem_type", "forests", "forests_shrubs", "sampleTiming",
              "soilInorganicNugPerGram_sc", "CNratio_sc", "soilInWaterpH_sc", "soilMoisture_sc",
              "soilTemp_sc", "basal_ECM_sc", "MAT_sc", "MAP_sc", "diurnal_range_sc")

###################################################################################################################
# 3. SETTINGS AND HELPERS (defined once; used for both ammonification and nitrification)
###################################################################################################################

alpha      <- 0.05
ci_level   <- 0.95
z_crit     <- qnorm(1 - (1 - ci_level) / 2)
group_vars <- c("siteID", "plotID", "horizon", "sampleTiming")

# NOTE: `response` and `rand_terms_all` are read as globals by the helpers below.
# They are set before each run_analysis() call.

# ---- Random-effect terms for a given environment variable -------------------
# If sampleTiming is the environment term, it enters as a fixed effect, so its
# random intercept is removed
get_rand_terms <- function(env) {
  if (env == "sampleTiming") setdiff(rand_terms_all, "(1 | sampleTiming)")
  else rand_terms_all
}

# ---- Fit model from fixed-effect terms, random terms and data ---------------
fit_model <- function(fixed_terms, rand_terms, dat) {
  f <- reformulate(c(fixed_terms, rand_terms), response = response)
  glmmTMB(f, data = dat, REML = TRUE)
}

# ---- Label each coefficient by its role -------------------------------------
label_term <- function(term, pred, env) {
  t <- gsub("`", "", term)
  vapply(t, function(x) {
    parts <- strsplit(x, ":", fixed = TRUE)[[1]]
    if (x == "(Intercept)")                                "intercept"
    else if (x == pred)                                    "predictor"
    else if (x %in% c("lat_sc", "lon_sc"))                 x
    else if (length(parts) == 1 && startsWith(x, env))     "environment"
    else if (length(parts) == 2 &&
             ((parts[1] == pred && startsWith(parts[2], env)) ||
              (parts[2] == pred && startsWith(parts[1], env)))) "interaction"
    else                                                   "other"
  }, character(1), USE.NAMES = FALSE)
}

# ---- Standardized coefficients (refit on z-scored variables) ----------------
# Numeric variables are z-scored BEFORE the product term is formed.
# Categorical variables are left as-is.
get_std_coefs <- function(fixed, rand_terms, d, pred, env) {
  tryCatch({
    d_std <- d
    to_scale <- unique(c(response, pred, env, "lat_sc", "lon_sc"))
    to_scale <- to_scale[vapply(d_std[to_scale], is.numeric, logical(1))]
    d_std[to_scale] <- lapply(d_std[to_scale], function(x) as.numeric(scale(x)))
    summary(fit_model(fixed, rand_terms, d_std))$coefficients$cond
  }, error = function(e) NULL)
}

# ---- Empty container for interaction-test results ---------------------------
empty_int <- function() {
  tibble(int_chisq   = NA_real_, int_df     = NA_real_, int_p      = NA_real_,
         int_est     = NA_real_, int_se     = NA_real_,
         int_std_est = NA_real_, int_std_se = NA_real_,
         int_std_lo  = NA_real_, int_std_hi = NA_real_)
}

# ---- Interaction test for a fitted model ------------------------------------
# Joint Wald chi-square test for the pred:env term (numeric and categorical env).
# When there is a single interaction coefficient, also returns the raw estimate/SE
# and the STANDARDIZED estimate/SE/CI.
# Standardized interaction = b * sd(pred) * sd(env) / sd(response)
# (sd(env) = 1 for factor env, which are not scaled). This is equivalent to
# refitting on z-scored variables (see get_std_coefs) without an extra model fit.
# `dat` must be the data the model was fit to (used for the SDs).

interaction_test <- function(m, pred, env, dat) {
  out <- empty_int()
  tryCatch({
    a  <- car::Anova(m, type = "II")
    rn <- rownames(a)
    k  <- which(rn %in% c(paste(pred, env, sep = ":"), paste(env, pred, sep = ":")))
    if (length(k) == 1) {
      out$int_chisq <- a[k, "Chisq"]
      out$int_df    <- a[k, "Df"]
      out$int_p     <- a[k, "Pr(>Chisq)"]
    }
    cf <- summary(m)$coefficients$cond
    ic <- cf[label_term(rownames(cf), pred, env) == "interaction", , drop = FALSE]
    if (nrow(ic) == 1) {
      out$int_est <- ic[1, "Estimate"]
      out$int_se  <- ic[1, "Std. Error"]
      
      sd_y <- sd(dat[[response]], na.rm = TRUE)
      sd_p <- sd(dat[[pred]],     na.rm = TRUE)
      sd_e <- if (is.numeric(dat[[env]])) sd(dat[[env]], na.rm = TRUE) else 1
      scl  <- sd_p * sd_e / sd_y
      
      out$int_std_est <- out$int_est * scl
      out$int_std_se  <- out$int_se  * scl
      out$int_std_lo  <- out$int_std_est - z_crit * out$int_std_se
      out$int_std_hi  <- out$int_std_est + z_crit * out$int_std_se
    }
    out
  }, error = function(e) out)
}

# ---- Leave-one-site-out validation + influence (interaction test per fold) --
# Uses the FINAL fixed-effect structure from the full model.
# Predictions for the held-out site are population-level (re.form = NA).
loso_validate <- function(fixed, rand_terms, d, pred, env) {
  
  sites    <- unique(as.character(d$siteID))
  mod_vars <- intersect(c(pred, env, "lat_sc", "lon_sc"), names(d))
  
  purrr::map_dfr(sites, function(s) {
    
    train <- droplevels(d[as.character(d$siteID) != s, ])
    test  <- d[as.character(d$siteID) == s, ]
    n_test_orig <- nrow(test)
    
    # Test rows with factor levels unseen in training can't be predicted
    fac_vars <- mod_vars[vapply(train[mod_vars], is.factor, logical(1))]
    for (v in fac_vars) {
      test <- test[as.character(test[[v]]) %in% levels(train[[v]]), ]
      test[[v]] <- factor(as.character(test[[v]]), levels = levels(train[[v]]))
    }
    
    out <- bind_cols(
      tibble(
        predictor = pred, environment = env, heldout_site = s,
        n_train = nrow(train), n_test = nrow(test),
        n_dropped = n_test_orig - nrow(test),
        sse = NA_real_, sae = NA_real_, sst = NA_real_,
        rmse = NA_real_, mae = NA_real_, r2_oos = NA_real_,
        pdHess = NA, error = NA_character_
      ),
      empty_int()
    )
    
    # 1) Fit on training sites and record the interaction test
    m_cv <- tryCatch(fit_model(fixed, rand_terms, train),
                     error = function(e) { out$error <<- conditionMessage(e); NULL })
    if (is.null(m_cv)) return(out)
    
    out$pdHess <- isTRUE(m_cv$sdr$pdHess)
    it <- interaction_test(m_cv, pred, env, train)
    out[names(it)] <- as.list(it)
    
    # 2) Predict held-out site (population level)
    if (nrow(test) == 0) {
      out$error <- "no test rows after removing unseen factor levels"
      return(out)
    }
    tryCatch({
      phat <- predict(m_cv, newdata = test, re.form = NA,
                      type = "response", allow.new.levels = TRUE)
      obs  <- test[[response]]
      out$sse    <- sum((obs - phat)^2)
      out$sae    <- sum(abs(obs - phat))
      out$sst    <- sum((obs - mean(train[[response]]))^2)  # baseline = training mean
      out$rmse   <- sqrt(out$sse / length(obs))
      out$mae    <- out$sae / length(obs)
      out$r2_oos <- 1 - out$sse / out$sst
      out
    }, error = function(e) { out$error <- conditionMessage(e); out })
  })
}

# ---- Run one predictor x environment combination ----------------------------
run_one <- function(pred, env, validate = FALSE) {
  
  rand_terms <- get_rand_terms(env)
  
  # Use the rows glmmTMB would use anyway (complete cases)
  needed <- unique(c(response, pred, env, "lat_sc", "lon_sc", group_vars))
  d <- data[complete.cases(data[needed]), ]
  
  fixed <- c(paste0("", pred, " * ", env, ""), "lat_sc", "lon_sc")
  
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
  
  coef_tbl <- tibble(
    predictor           = pred,
    environment         = env,
    term                = rownames(final_coefs),
    term_type           = label_term(rownames(final_coefs), pred, env),
    estimate            = est,
    std_error           = se,
    ci_lower            = est - z_crit * se,
    ci_upper            = est + z_crit * se,
    z_value             = final_coefs[, "z value"],
    p_value             = final_coefs[, "Pr(>|z|)"],
    std_estimate        = unname(std_est),
    std_ci_lower        = unname(std_est - z_crit * std_se),
    std_ci_upper        = unname(std_est + z_crit * std_se),
    R2_marginal         = r2$R2_marginal[[1]],
    R2_conditional      = r2$R2_conditional[[1]],
    pdHess              = isTRUE(m$sdr$pdHess),
    sampleTiming_random = "(1 | sampleTiming)" %in% rand_terms,
    dropped_terms       = if (length(drop) > 0) paste(drop, collapse = ", ") else "none"
  )
  
  # 6) Full-model interaction test (reference for the jackknife)
  full_int <- interaction_test(m, pred, env, d) %>%
    mutate(predictor = pred, environment = env, .before = 1)
  
  # 7) Leave-one-site-out refits (only for requested combinations)
  folds <- if (validate) loso_validate(fixed, rand_terms, d, pred, env) else NULL
  
  list(coefs = coef_tbl, folds = folds, full_int = full_int)
}

# ---- Wrapper: record errors instead of stopping -----------------------------
safe_run <- function(pred, env, validate = FALSE) {
  tryCatch(
    run_one(pred, env, validate),
    error = function(e) {
      message("Model failed for '", pred, "' x '", env, "': ", conditionMessage(e))
      list(
        coefs = tibble(predictor = pred, environment = env,
                       term = NA_character_, term_type = NA_character_,
                       estimate = NA_real_, std_error = NA_real_,
                       ci_lower = NA_real_, ci_upper = NA_real_,
                       z_value = NA_real_, p_value = NA_real_,
                       std_estimate = NA_real_, std_ci_lower = NA_real_,
                       std_ci_upper = NA_real_,
                       R2_marginal = NA_real_, R2_conditional = NA_real_,
                       pdHess = NA,
                       sampleTiming_random = NA,
                       dropped_terms = paste("FAILED:", conditionMessage(e))),
        folds = NULL,
        full_int = NULL
      )
    }
  )
}

# ---- NA-safe summary helpers (all-NA input returns NA, not Inf/error) --------
smax    <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
smin    <- function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
site_at <- function(site, x) if (all(is.na(x))) NA_character_ else site[which.max(abs(x))]

# ---- Full pipeline for one response -----------------------------------------
# predictors: character vector of scaled microbial predictors
# validate_combos: data frame with columns "predictor" and "environment"
run_analysis <- function(predictors, validate_combos) {
  
  # All combinations (skip predictor == environment); flag those to validate
  combos <- expand_grid(pred = predictors, env = env_vars) %>%
    filter(pred != env) %>%
    mutate(validate = paste(pred, env) %in%
             paste(validate_combos$predictor, validate_combos$environment))
  
  # Sanity check: requested combos missing from the model grid
  missing_combos <- validate_combos %>%
    anti_join(combos, by = c("predictor" = "pred", "environment" = "env"))
  if (nrow(missing_combos) > 0) {
    warning(nrow(missing_combos), " combo(s) not found in the model grid:")
    print(missing_combos)
  }
  
  # Run all models (LOSO only where validate == TRUE)
  res <- pmap(combos, function(pred, env, validate) safe_run(pred, env, validate))
  
  results  <- map_dfr(res, "coefs")      # coefficient table
  folds    <- map_dfr(res, "folds")      # one row per combo x held-out site
  full_int <- map_dfr(res, "full_int")   # full-model interaction test per combo
  
  loso_summary <- influence <- robustness <- sites_lost_sig <- NULL
  
  if (nrow(folds) > 0) {
    
    # ---- PART A: Predictive validation summary ------------------------------
    loso_summary <- folds %>%
      group_by(predictor, environment) %>%
      summarise(
        loso_sites_ok         = sum(!is.na(sse)),
        loso_sites_failed     = sum(is.na(sse)),
        loso_n_obs            = sum(n_test[!is.na(sse)]),
        loso_n_dropped        = sum(n_dropped),
        loso_R2               = 1 - sum(sse, na.rm = TRUE) / sum(sst, na.rm = TRUE),
        loso_RMSE             = sqrt(sum(sse, na.rm = TRUE) / sum(n_test[!is.na(sse)])),
        loso_MAE              = sum(sae, na.rm = TRUE) / sum(n_test[!is.na(sse)]),
        loso_median_site_RMSE = median(rmse, na.rm = TRUE),
        .groups = "drop"
      )
    
    results <- results %>%
      left_join(loso_summary, by = c("predictor", "environment"))
    
    # ---- PART B: Jackknife / influence analysis -----------------------------
    influence <- folds %>%
      left_join(full_int, by = c("predictor", "environment"),
                suffix = c("", "_full")) %>%
      filter(!is.na(int_p)) %>%                       # only folds where the refit worked
      mutate(
        sig_full   = int_p_full < alpha,
        sig_loso   = int_p < alpha,
        lost_sig   = sig_full & !sig_loso,            # significance disappears
        gained_sig = !sig_full & sig_loso,
        d_est      = int_est - int_est_full,          # change in raw interaction estimate
        d_est_se   = d_est / int_se_full,             # ... in units of full-model SE
        sign_flip  = sign(int_est) != sign(int_est_full),
        df_changed = int_df != int_df_full,           # a factor level disappeared
        
        # --- change in STANDARDIZED effect size and CI ---
        d_std_est     = int_std_est - int_std_est_full,
        d_std_est_pct = 100 * d_std_est / abs(int_std_est_full),
        d_std_lo      = int_std_lo - int_std_lo_full,
        d_std_hi      = int_std_hi - int_std_hi_full,
        full_std_ci_excl0 = int_std_lo_full > 0 | int_std_hi_full < 0,
        std_ci_excl0      = int_std_lo > 0 | int_std_hi < 0,   # fold CI excludes zero
        lost_ci_excl0     = full_std_ci_excl0 & !std_ci_excl0  # CI now includes zero
      )
    
    # Per-combination robustness summary
    robustness <- influence %>%
      group_by(predictor, environment) %>%
      summarise(
        full_p           = first(int_p_full),
        full_sig         = first(sig_full),
        n_folds          = n(),
        n_sig            = sum(sig_loso, na.rm = TRUE),
        prop_sig         = mean(sig_loso, na.rm = TRUE),
        n_lost_sig       = sum(lost_sig, na.rm = TRUE),
        n_sign_flip      = sum(sign_flip, na.rm = TRUE),
        n_df_changed     = sum(df_changed, na.rm = TRUE),
        n_not_pdHess     = sum(!pdHess, na.rm = TRUE),
        max_p            = max(int_p, na.rm = TRUE),
        site_max_p       = heldout_site[which.max(int_p)],
        max_abs_d_est_se = smax(abs(d_est_se)),
        sites_lost_sig   = paste(heldout_site[which(lost_sig)], collapse = ", "),
        
        # --- standardized effect size and CI across folds ---
        full_std_est      = first(int_std_est_full),
        full_std_lo       = first(int_std_lo_full),
        full_std_hi       = first(int_std_hi_full),
        min_std_est       = smin(int_std_est),
        max_std_est       = smax(int_std_est),
        min_std_lo        = smin(int_std_lo),        # lowest CI bound across folds
        max_std_hi        = smax(int_std_hi),        # highest CI bound across folds
        max_abs_d_std_est = smax(abs(d_std_est)),
        max_abs_d_std_pct = smax(abs(d_std_est_pct)),
        site_max_d_std    = site_at(heldout_site, d_std_est),
        n_std_ci_incl0    = if (all(is.na(std_ci_excl0))) NA_integer_
        else sum(!std_ci_excl0, na.rm = TRUE),
        .groups = "drop"
      )
    
    # Sites whose removal made a significant interaction non-significant
    sites_lost_sig <- influence %>%
      filter(lost_sig) %>%
      arrange(predictor, environment, desc(int_p)) %>%
      select(predictor, environment, heldout_site,
             full_p = int_p_full, loso_p = int_p,
             full_est = int_est_full, loso_est = int_est,
             d_est_se, df_changed, pdHess,
             full_std_est = int_std_est_full, loso_std_est = int_std_est,
             d_std_est, d_std_est_pct)
  }
  
  list(results = results, folds = folds, full_int = full_int,
       loso_summary = loso_summary, influence = influence,
       robustness = robustness, sites_lost_sig = sites_lost_sig)
}

# Per-site table for saving: standardized effect and CI with each site left out
per_site_table <- function(influence) {
  influence %>%
    select(predictor, environment, heldout_site, n_train, pdHess,
           full_p = int_p_full, loso_p = int_p,
           full_std_est = int_std_est_full,
           full_std_lo  = int_std_lo_full,
           full_std_hi  = int_std_hi_full,
           loso_std_est = int_std_est,
           loso_std_lo  = int_std_lo,
           loso_std_hi  = int_std_hi,
           d_std_est, d_std_est_pct, d_std_lo, d_std_hi,
           std_ci_excl0, lost_sig, lost_ci_excl0, sign_flip, df_changed)
}

###################################################################################################################
# 4. AMMONIFICATION
###################################################################################################################

ammon_combos_df <- read.csv("/Users/crvietorisz/Desktop/BU/PhD/NEON project/Results/SBB Review/Base_GLMs/CLR transformed data/Interaction models/Final results/Ammon_SIG_interaction_model_results_FILTERED_20Nov26.csv")
ammon_combos <- unique(ammon_combos_df[c("predictor", "environment")])

ammon_mic <- c("tremellomycetes_CLRmean_sc", "saccharomycetes_CLRmean_sc", "acidobacteriae_CLRmean_sc",
               "endogonomycetes_CLRmean_sc", "ectomycorrhizal_CLRmean_sc", "oligotroph_CLRmean_sc",
               "saprotroph_CLRmean_sc")

response       <- "ammon_yj"
rand_terms_all <- c("(1 | siteID)", "(1 | siteID:plotID)",
                    "(1 | horizon)", "(1 | sampleTiming)")

ammon <- run_analysis(ammon_mic, ammon_combos)

results_int_ammon    <- ammon$results
loso_folds_ammon     <- ammon$folds
full_int_ammon       <- ammon$full_int
loso_summary_ammon   <- ammon$loso_summary
influence_ammon      <- ammon$influence
robustness_ammon     <- ammon$robustness
sites_lost_sig_ammon <- ammon$sites_lost_sig
jackknife_sites_ammon <- per_site_table(influence_ammon)

###################################################################################################################
# 5. NITRIFICATION
###################################################################################################################

nit_combos_df <- read.csv("/Users/crvietorisz/Desktop/BU/PhD/NEON project/Results/SBB Review/Base_GLMs/CLR transformed data/Interaction models/Final results/Nitrif_SIG_interaction_model_results_FILTERED_20Nov26.csv")
nit_combos <- unique(nit_combos_df[c("predictor", "environment")])

nit_mic <- c("vicinamibacteria_CLRmean_sc", "bacilli_CLRmean_sc", "nitrospiria_CLRmean_sc",
             "acidimicrobiia_CLRmean_sc", "animal_pathogen_CLRmean_sc", "nitrification_CLRmean_sc",
             "denitrification_CLRmean_sc", "kd4.96_CLRmean_sc", "plant_pathogen_CLRmean_sc")

response       <- "nitrif_yj"
rand_terms_all <- c("(1 | siteID)", "(1 | siteID:plotID)",
                    "(1 | sampleTiming)")

nit <- run_analysis(nit_mic, nit_combos)

results_int_nit    <- nit$results
loso_folds_nit     <- nit$folds
full_int_nit       <- nit$full_int
loso_summary_nit   <- nit$loso_summary
influence_nit      <- nit$influence
robustness_nit     <- nit$robustness
sites_lost_sig_nit <- nit$sites_lost_sig
jackknife_sites_nit <- per_site_table(influence_nit)

###################################################################################################################
# 6. SAVE RESULTS
###################################################################################################################

out_dir <- "Model_validation/"

write.csv(loso_summary_ammon,    paste0(out_dir, "LOSO_Summary_Ammon_22Nov26.csv"))
write.csv(loso_summary_nit,      paste0(out_dir, "LOSO_Summary_Nit_22Nov26.csv"))
write.csv(robustness_ammon,      paste0(out_dir, "Jackknife_Summary_Ammon_22Nov26.csv"))
write.csv(robustness_nit,        paste0(out_dir, "Jackknife_Summary_Nit_22Nov26.csv"))
write.csv(jackknife_sites_ammon, paste0(out_dir, "Jackknife_PerSite_Ammon_22Nov26.csv"))
write.csv(jackknife_sites_nit,   paste0(out_dir, "Jackknife_PerSite_Nit_22Nov26.csv"))

