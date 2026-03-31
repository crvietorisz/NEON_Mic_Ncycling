# This is the code to run generalized linear models (GLMs) explaining ammonification and nitrification rates on datasets subsetted by environmental conditions
#############################################################################################################################

library(DescTools)
library(tidyverse)
library(DHARMa)
library(MuMIn)
library(purrr)

setwd("NEON_Mic_Ncycling/")

# read in data
fulldat <- read.csv("NEON_NcycGuild_full_data_19Nov25.csv", row.names=1)

# specify categorical columns to subset the data by
level_cols <- c("nlcdClass","ecosystem_type", "sampleTiming","forests","forests_shrubs","deciduous","inorgN_levels","CN_levels","pH_levels","moisture_levels","soiltemp_levels","ECMbasal_levels","MAT_levels","MAP_levels", "diurnalRange_levels")

# read in a dataframe containing the desired combinations of N cycling rates ~ microbial groups
combos1 <- read.csv("Figures/Figures_2a_3a/microbe_Ncyc_combos_ALL.csv")

#############################################################################################################################

# function to run glm models on the whole dataset and subsetted datasets
run_models <- function(df, 
                       response, # change this to the N cycling rate you want
                       predictor, # change this to the microbial group you want
                       lat = "lat", 
                       lon = "lon", 
                       level_cols = NULL) {
  # Dynamically reference columns using as.name()
  response <- as.name(response)
  predictor <- as.name(predictor)
  lat <- as.name(lat)
  lon <- as.name(lon)
  
  # Whole dataset (spatial model)
  spatial_formula <- as.formula(paste(deparse(response), "~", deparse(lat), "+", deparse(lon)))
  coord_glm <- glm(spatial_formula, family = Gamma(link = "log"), data = df)
  coord_summ <- summary(coord_glm)
  coord_anov <- anova(coord_glm)
  coord_r2 <- 1 - (coord_glm$deviance / coord_glm$null.deviance) 
  coord_disp <- testDispersion(coord_glm)
  coord_ci <- confint(coord_glm, level = 0.95)
  
  # Whole dataset (microbial + spatial model)
  full_formula <- as.formula(paste(deparse(response), "~", deparse(predictor), "+", deparse(lat), "+", deparse(lon)))
  full_glm <- glm(full_formula, family = Gamma(link = "log"), data = df)
  full_summ <- summary(full_glm)
  full_anov <- anova(full_glm)
  full_r2 <- 1 - (full_glm$deviance / full_glm$null.deviance) 
  full_disp <- testDispersion(full_glm)
  full_ci <- confint(full_glm, level = 0.95)
  
  # Whole dataset (microbial only model)
  pred_formula <- as.formula(paste(deparse(response), "~", deparse(predictor)))
  pred_glm <- glm(pred_formula, family = Gamma(link = "log"), data = df)
  pred_summ <- summary(pred_glm)
  pred_anov <- anova(pred_glm)
  pred_r2 <- 1 - (pred_glm$deviance / pred_glm$null.deviance) 
  pred_disp <- testDispersion(pred_glm)
  pred_ci <- confint(pred_glm, level = 0.95)
  
  # Spatial only: Stratified by level_cols
  spatial_results <- list()
  if (!is.null(level_cols)) {
    for (col in level_cols) {
      cats <- unique(df[[col]])
      for (cat in cats) {
        subset_df <- subset(df, df[[col]] == cat)
        if (nrow(subset_df) > 1) {
          fit <- try(
            glm(spatial_formula, family = Gamma(link = "log"), data = subset_df), 
            silent = TRUE
          )
          if (!inherits(fit, "try-error")) {
            spatial_results[[paste0(col, "_", cat)]] <- fit
          }
        }
      }
    }
  }
  
  # Microbes + Spatial: Stratified by level_cols
  full_results <- list()
  if (!is.null(level_cols)) {
    for (col in level_cols) {
      cats <- unique(df[[col]])
      for (cat in cats) {
        subset_df <- subset(df, df[[col]] == cat)
        if (nrow(subset_df) > 1) {
          fit <- try(
            glm(full_formula, family = Gamma(link = "log"), data = subset_df), 
            silent = TRUE
          )
          if (!inherits(fit, "try-error")) {
            full_results[[paste0(col, "_", cat)]] <- fit
          }
        }
      }
    }
  }
  
  # Microbes only: Stratified by level_cols
  miconly_results <- list()
  if (!is.null(level_cols)) {
    for (col in level_cols) {
      cats <- unique(df[[col]])
      for (cat in cats) {
        subset_df <- subset(df, df[[col]] == cat)
        if (nrow(subset_df) > 1) {
          fit <- try(
            glm(pred_formula, family = Gamma(link = "log"), data = subset_df), 
            silent = TRUE
          )
          if (!inherits(fit, "try-error")) {
            miconly_results[[paste0(col, "_", cat)]] <- fit
          }
        }
      }
    }
  }
  
  # Return results in a list
  results <- list(
    coord_glm = coord_glm,
    coord_summ = coord_summ,
    coord_anov = coord_anov,
    coord_r2 = coord_r2,
    coord_disp = coord_disp,
    coord_ci = coord_ci,
    
    full_glm = full_glm,
    full_summ = full_summ,
    full_anov = full_anov,
    full_r2 = full_r2,
    full_disp = full_disp,
    full_ci = full_ci,
    
    mic_glm = pred_glm,
    mic_summ = pred_summ,
    mic_anov = pred_anov,
    mic_r2 = pred_r2,
    mic_disp = pred_disp,
    mic_ci = pred_ci,
    
    spatial_results = spatial_results,
    full_results = full_results,
    miconly_results = miconly_results
  )
  
  return(results)
}

# apply the run_models function to a table containing all the combinations of N cycling rates ~ microbial groups
Ncyc_microbe_models1 <- lapply(seq_len(nrow(combos1)), function(i) {
  with(combos1[i, ], run_models(
    df = fulldat,
    predictor = predictor_var,
    response = response_var,
    lat = "lat", 
    lon = "lon", 
    level_cols = level_cols
  ))
})
# name each item within the list
names(Ncyc_microbe_models1) <- combos1$combo_name

###############################################
# function to get summaries of the model results
summarize_model_results <- function(results,
                                    prefix,
                                    summary_filename = paste0(prefix, "_model_summary.csv"),
                                    sig_filename = paste0(prefix, "_model_significant.csv")) {
  # Extract model lists/dataframes from results object
  #mic_glm <- results$mic_glm
  full_results <- results$full_results
  miconly_results <- results$miconly_results
  spatial_results <- results$spatial_results
  
  # Whole-data models/stats
  full_r2 <- results$full_r2
  r2_manual <- 1 - (results$mic_glm$deviance / results$mic_glm$null.deviance) 
  full_anov <- results$full_anov
  full_summ <- results$full_summ
  coord_r2 <- results$coord_r2
  coord_anov <- results$coord_anov
  coord_summ <- results$coord_summ
  full_ci <- results$full_ci
  mic_ci <- results$mic_ci
  
  # Number of spatial splits
  nmods <- length(full_results)
  # Model names (from full_results, add "whole_data")
  modnames <- c(names(full_results), "whole_data")
  
  # Create summary table
  summary_mat <- matrix(NA, nrow = nmods + 1, ncol = 17)
  colnames(summary_mat) <- c("R2_MicOnly", "P_MicOnly", "F_MicOnly", "Slope_MicOnly", "deg_freedom",
                             "R2_MicSpace", "P_MicSpace", "Pt_MicSpace", "F_MicSpace", "Slope_MicSpace", "P_Lat", "P_Lon", "R2_NoSpace",
                             "MicOnly_CI_lower", "MicOnly_CI_upper", "MicSpace_CI_lower", "MicSpace_CI_upper")
  rownames(summary_mat) <- modnames
  
  # Loop over stratified models
  for (i in seq_len(nmods)) {
    tryCatch({
      if (!is.null(miconly_results[[i]]) && !is.null(full_results[[i]]) && !is.null(spatial_results[[i]])) {
        r2_mic_manual <- 1 - (miconly_results[[i]]$deviance / miconly_results[[i]]$null.deviance)
        r2_micspace <- 1 - (full_results[[i]]$deviance / full_results[[i]]$null.deviance)
        r2_nospace <- r2_micspace - (1 - (spatial_results[[i]]$deviance / spatial_results[[i]]$null.deviance))
        anov_miconly <- anova(miconly_results[[i]])
        anov_micspace <- anova(full_results[[i]])
        summ_miconly <- summary(miconly_results[[i]])$coefficients
        summ_micspace <- summary(full_results[[i]])$coefficients
        ci_miconly <- confint(miconly_results[[i]], level = 0.95)
        ci_micspace <- confint(full_results[[i]], level = 0.95)
        
        summary_mat[i, 1]  <- r2_mic_manual
        summary_mat[i, 2]  <- anov_miconly[2, 6]
        summary_mat[i, 3]  <- anov_miconly[2, 5]
        summary_mat[i, 4]  <- summ_miconly[2, 1]
        summary_mat[i, 5]  <- anov_miconly[2, 3]
        summary_mat[i, 6]  <- r2_micspace
        summary_mat[i, 7]  <- anov_micspace[2, 6]
        summary_mat[i, 8]  <- summ_micspace[2, 4]
        summary_mat[i, 9]  <- anov_micspace[2, 5]
        summary_mat[i, 10]  <- summ_micspace[2, 1]
        summary_mat[i, 11] <- anov_micspace[3, 6]
        summary_mat[i, 12] <- anov_micspace[4, 6]
        summary_mat[i, 13] <- r2_nospace
        summary_mat[i, 14] <- ci_miconly[2,1]
        summary_mat[i, 15] <- ci_miconly[2,2]
        summary_mat[i, 16] <- ci_micspace[2,1]
        summary_mat[i, 17] <- ci_micspace[2,2]
      }
    }, error = function(e) {
      message(paste("Error at iteration", i, ":", e$message))
      # optionally do something here, like logging
      # loop continues to next i automatically
    })
  }
  
  # Whole-data row
  summary_mat[nmods+1, 1]  <- r2_manual
  summary_mat[nmods+1, 2]  <- results$mic_anov[2, 6]
  summary_mat[nmods+1, 3]  <- results$mic_anov[2, 5]
  summary_mat[nmods+1, 4]  <- results$mic_summ$coefficients[2, 1]
  summary_mat[nmods+1, 5]  <- results$mic_anov[2, 3]
  summary_mat[nmods+1, 6]  <- full_r2
  summary_mat[nmods+1, 7]  <- full_anov[2, 6]
  summary_mat[nmods+1, 8]  <- full_summ$coefficients[2, 4]
  summary_mat[nmods+1, 9]  <- full_anov[2, 5]
  summary_mat[nmods+1, 10]  <- full_summ$coefficients[2, 1]
  summary_mat[nmods+1, 11] <- coord_anov[2, 6]
  summary_mat[nmods+1, 12] <- coord_anov[3, 6]
  summary_mat[nmods+1, 13] <- (full_r2 - coord_r2)
  summary_mat[nmods+1, 14] <- mic_ci[2,1]
  summary_mat[nmods+1, 15] <- mic_ci[2,2]
  summary_mat[nmods+1, 16] <- full_ci[2,1]
  summary_mat[nmods+1, 17] <- full_ci[2,2]
  
  # Convert to dataframe
  summary_df <- as.data.frame(summary_mat)
  
  # Filter for significance and R2 criteria
  nrows.summ <- nrow(summary_df)
  wholedat.row <- summary_df[nrows.summ,]
  sig_sub <- subset(summary_df[1:(nrows.summ-1),], P_MicSpace < 0.0015 & Pt_MicSpace < 0.05 & R2_MicOnly >= summary_df[nmods+1, 2])
  sig <- rbind(sig_sub, wholedat.row)
  
  # Save both summary and significant subsets to CSV
  write.csv(summary_df, file = summary_filename, row.names = TRUE)
  write.csv(sig, file = sig_filename, row.names = TRUE)
  
  return(list(summary = summary_df, sig = sig))
}

# run the function on the list of model outputs
setwd("Figures/Figures_2a_3a/GLM_loop_outputs/")
for (i in seq_along(Ncyc_microbe_models1)) {
  name_i <- names(Ncyc_microbe_models1)[i]
  summarize_model_results(Ncyc_microbe_models1[[i]], prefix = name_i)
}

