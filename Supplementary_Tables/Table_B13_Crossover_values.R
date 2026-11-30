# This is the code to identify environmental thresholds at which the microbial x environmental interaction term crosses 0
#############################################################################################################################

### This code assumes you have just run the script "Tables_B4_B6_B12_GLM_Analyses.R"

library(purrr); library(dplyr); library(tibble); library(glmmTMB)

###################################################################################################################
# IDENTIFY ENVIRONMENTAL THRESHOLDS
###################################################################################################################

# Calculate when the relationship between ammonification/nitrification ~ microbial group turns from
# positive to negative (or neg to pos)

out_dir  <- "/Users/crvietorisz/Desktop/BU/PhD/NEON project/Results/SBB Review/Base_GLMs/CLR transformed data/crossover_results/"
date_tag <- "20Nov26"
min_side_pct <- 5   # a crossover is "meaningful" only if >= this % of observations lie on each side

# ---- MODEL SET SPECIFICATIONS ---------------------------------------------------
rand_ammon <- c("(1 | siteID)", "(1 | siteID:plotID)", "(1 | horizon)", "(1 | sampleTiming)")
grp_ammon  <- c("siteID", "plotID", "horizon", "sampleTiming")
rand_nit   <- c("(1 | siteID)", "(1 | siteID:plotID)", "(1 | sampleTiming)")
grp_nit    <- c("siteID", "plotID", "sampleTiming")

model_sets <- list(
  # --- Continuous environmental variables: NO sequencing depth covariate ---
  ammon_continuous = list(results = results_int_ammon, resp = "ammon_yj",
                          covs = c("lat_sc", "lon_sc"),
                          rand_all = rand_ammon, grp = grp_ammon),
  nit_continuous   = list(results = results_int_nit, resp = "nitrif_yj",
                          covs = c("lat_sc", "lon_sc"),
                          rand_all = rand_nit, grp = grp_nit),
  
  # --- Categorical environmental variables: sequencing depth covariate ---
  # NOTE: get_sig_models() excludes factors/binary variables, so these sets will normally
  # return no crossovers. They are included so the covariates are correct if that changes.
  ammon_fun_cat = list(results = results_int_ammon_fun_cat, resp = "ammon_yj",
                       covs = c("lat_sc", "lon_sc", "fun.seqs_sc"),
                       rand_all = rand_ammon, grp = grp_ammon),
  ammon_bac_cat = list(results = results_int_ammon_bac_cat, resp = "ammon_yj",
                       covs = c("lat_sc", "lon_sc", "bac.seqs_sc"),
                       rand_all = rand_ammon, grp = grp_ammon),
  nit_fun_cat   = list(results = results_int_nit_fun_cat, resp = "nitrif_yj",
                       covs = c("lat_sc", "lon_sc", "fun.seqs_sc"),
                       rand_all = rand_nit, grp = grp_nit),
  nit_bac_cat   = list(results = results_int_nit_bac_cat, resp = "nitrif_yj",
                       covs = c("lat_sc", "lon_sc", "bac.seqs_sc"),
                       rand_all = rand_nit, grp = grp_nit)
)

# ---- Helper: fit model with an EXPLICIT response ---------------------------------
fit_model_resp <- function(fixed_terms, rand_terms, dat, resp) {
  f <- reformulate(c(fixed_terms, rand_terms), response = resp)
  glmmTMB(f, data = dat, REML = TRUE)
}

# ---- Helper: random terms for an environment, from an EXPLICIT random-effects set -
get_rand_terms_for <- function(env, rand_all) {
  if (sub("_sc$", "", env) == "sampleTiming") setdiff(rand_all, "(1 | sampleTiming)")
  else rand_all
}

# ---- Helper: recover the center and SD that scale() used -------------------------
unscale_params <- function(env_sc) {
  env_raw <- sub("_sc$", "", env_sc)
  if (!env_raw %in% names(data)) stop("Unscaled column '", env_raw, "' not found in data")
  x_sc  <- as.numeric(data[[env_sc]])
  x_raw <- as.numeric(data[[env_raw]])
  ok    <- complete.cases(x_sc, x_raw)
  
  cf <- coef(lm(x_sc[ok] ~ x_raw[ok]))
  if (abs(cor(x_sc[ok], x_raw[ok])) < 1 - 1e-8) {
    warning("'", env_sc, "' is not an exact linear rescaling of '", env_raw,
            "'; back-transformation may be wrong")
  }
  list(raw_name = env_raw,
       center   = -cf[[1]] / cf[[2]],
       sd       =  1 / cf[[2]])
}

# ---- Helper: crossover point for one predictor x environment model ---------------
crossover_one <- function(pred, env, dropped, resp, covs, rand_all, grp) {
  
  rand_terms <- get_rand_terms_for(env, rand_all)
  
  # Complete-case filter uses ALL covariates (including ones later dropped) and this
  # model set's own grouping variables, matching the original section 3 fit
  needed <- unique(c(resp, pred, env, covs, grp))
  d <- data[complete.cases(data[needed]), ]
  
  # Rebuild the final model: all covariates minus those dropped in section 3
  dropped_vec <- if (identical(dropped, "none")) character(0) else trimws(strsplit(dropped, ",")[[1]])
  fixed <- c(paste0("`", pred, "` * `", env, "`"), covs)
  fixed <- setdiff(fixed, dropped_vec)
  m <- fit_model_resp(fixed, rand_terms, d, resp = resp)
  
  b <- fixef(m)$cond
  V <- vcov(m)$cond
  names(b) <- gsub("`", "", names(b))
  rownames(V) <- colnames(V) <- gsub("`", "", rownames(V))
  
  int_name <- intersect(c(paste0(pred, ":", env), paste0(env, ":", pred)), names(b))
  if (length(int_name) != 1 || !pred %in% names(b)) stop("Could not find coefficients")
  
  b1  <- b[[pred]];     b3  <- b[[int_name]]
  v11 <- V[pred, pred]; v33 <- V[int_name, int_name]; v13 <- V[pred, int_name]
  
  # Predictor slope (per SD of predictor) at scaled env value x, with CI
  slope_at <- function(x) {
    s  <- b1 + b3 * x
    se <- sqrt(v11 + 2 * x * v13 + x^2 * v33)
    c(slope = s, lower = s - z_crit * se, upper = s + z_crit * se)
  }
  
  up     <- unscale_params(env)
  to_raw <- function(x) x * up$sd + up$center
  
  x_obs  <- as.numeric(d[[env]])
  rng_sc <- range(x_obs)
  s_min  <- slope_at(rng_sc[1])
  s_max  <- slope_at(rng_sc[2])
  s_mean <- slope_at(0)
  
  # Crossover (scaled and raw units)
  x0_sc  <- -b1 / b3
  x0_raw <- to_raw(x0_sc)
  in_rng <- x0_sc >= rng_sc[1] & x0_sc <= rng_sc[2]
  
  # Fieller / Johnson-Neyman zone where slope is not distinguishable from 0
  A <- b3^2 - z_crit^2 * v33
  B <- 2 * (b1 * b3 - z_crit^2 * v13)
  C <- b1^2 - z_crit^2 * v11
  disc <- B^2 - 4 * A * C
  if (A > 0 && disc >= 0) {
    r <- (-B + c(-1, 1) * sqrt(disc)) / (2 * A)
    lo_sc <- min(r); hi_sc <- max(r)
  } else {
    lo_sc <- NA_real_; hi_sc <- NA_real_   # slope significant everywhere (or unbounded)
  }
  
  pct_below <- 100 * mean(x_obs <  x0_sc)
  pct_above <- 100 * mean(x_obs >= x0_sc)
  
  # Significant sign change: significantly + at one end, significantly - at the other
  sig_flip <- (s_min["lower"] > 0 & s_max["upper"] < 0) |
    (s_min["upper"] < 0 & s_max["lower"] > 0)
  
  classification <- if (in_rng) {
    paste0(if (b3 < 0) "positive -> negative" else "negative -> positive",
           " within observed range")
  } else {
    paste0("NO sign change in observed range (slope ",
           if (s_min["slope"] > 0) "positive" else "negative", " throughout)")
  }
  
  tibble(
    response            = resp,
    predictor           = pred,
    environment_scaled  = env,
    environment_raw     = up$raw_name,
    covariates_in_model = paste(setdiff(covs, dropped_vec), collapse = ", "),
    classification      = classification,
    crossover_raw       = x0_raw,
    crossover_ci_lower  = to_raw(lo_sc),
    crossover_ci_upper  = to_raw(hi_sc),
    env_min_raw         = to_raw(rng_sc[1]),
    env_max_raw         = to_raw(rng_sc[2]),
    in_observed_range   = in_rng,
    pct_obs_below       = pct_below,
    pct_obs_above       = pct_above,
    meaningful          = in_rng & min(pct_below, pct_above) >= min_side_pct,
    significant_flip    = unname(sig_flip),
    slope_at_env_min    = s_min[["slope"]], slope_min_lower = s_min[["lower"]], slope_min_upper = s_min[["upper"]],
    slope_at_env_mean   = s_mean[["slope"]],
    slope_at_env_max    = s_max[["slope"]], slope_max_lower = s_max[["lower"]], slope_max_upper = s_max[["upper"]],
    b_pred = b1, b_int = b3, v_pred = v11, v_cov = v13, v_int = v33,
    env_min_sc = rng_sc[1], env_max_sc = rng_sc[2],
    env_center = up$center, env_sd = up$sd
  )
}

# ---- Helper: select significant interaction models with a continuous scaled environment ----
get_sig_models <- function(results_tbl) {
  results_tbl %>%
    filter(term_type == "interaction", !is.na(p_value), p_value < alpha) %>%
    distinct(predictor, environment, dropped_terms) %>%
    filter(vapply(environment, function(e) {
      x <- data[[e]]
      is.numeric(x) && grepl("_sc$", e) && length(unique(na.omit(x))) > 2
    }, logical(1)))
}

# ---- Helper: consistency check ---------------------------------------------------
# Compares the interaction estimate from the original section 3 model with the
# crossover refit. Should return 0 rows.
check_consistency <- function(results_tbl, crossover_tbl, tol = 1e-4) {
  results_tbl %>%
    filter(term_type == "interaction") %>%
    inner_join(crossover_tbl, by = c("predictor", "environment" = "environment_scaled")) %>%
    filter(sign(estimate) != sign(b_int) |
             abs(estimate - b_int) > tol * pmax(1, abs(estimate))) %>%
    select(predictor, environment, estimate, b_int, dropped_terms, covariates_in_model)
}

# ---- Helper: process one model set -----------------------------------------------
process_set <- function(s, set_name) {
  sig <- get_sig_models(s$results)
  if (nrow(sig) == 0) {
    message("[", set_name, "] no significant interactions with a continuous scaled environment - skipped")
    return(NULL)
  }
  
  out <- pmap_dfr(
    list(sig$predictor, sig$environment, sig$dropped_terms),
    function(p, e, dr) {
      tryCatch(
        crossover_one(p, e, dr, resp = s$resp, covs = s$covs,
                      rand_all = s$rand_all, grp = s$grp),
        error = function(err) {
          message("[", set_name, "] crossover failed for '", p, "' x '", e, "': ", conditionMessage(err))
          tibble(response = s$resp, predictor = p, environment_scaled = e,
                 classification = paste("FAILED:", conditionMessage(err)))
        })
    }
  )
  out$model_set <- set_name
  
  n_fail <- sum(grepl("^FAILED", out$classification))
  if (n_fail > 0) message("[", set_name, "] ", n_fail, " crossover fit(s) FAILED")
  
  write.csv(out, file.path(out_dir, paste0(set_name, "_crossover_results_", date_tag, ".csv")),
            row.names = FALSE)
  
  chk <- check_consistency(s$results, out)
  if (nrow(chk) > 0) {
    warning("[", set_name, "] ", nrow(chk), " model(s) do not match the original section 3 fit")
    print(chk)
  } else {
    message("[", set_name, "] consistency check passed")
  }
  out
}

# ---- RUN ALL MODEL SETS ----------------------------------------------------------
crossover_all <- imap(model_sets, process_set)

# Convenient named objects
crossover_results_ammon <- crossover_all$ammon_continuous
crossover_results_nit   <- crossover_all$nit_continuous

# Everything in one table
crossover_results_all <- bind_rows(crossover_all)
