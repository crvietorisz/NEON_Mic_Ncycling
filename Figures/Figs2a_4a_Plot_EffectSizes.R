# This is the code to plot the standardized effect sizes of the microbial x environment interaction terms
#############################################################################################################################

library(DescTools)
library(tidyverse)
library(ggplot2)

###################################################################################################################
# READ IN DATA AND FORMAT
###################################################################################################################

# Outputs from GLM microbe*environment analyses
amm_mods <- read.csv("Ammon_SIG_interaction_model_results_FULL_20Nov26.csv")
nit_mods <- read.csv("Nitrif_SIG_interaction_model_results_FULL_20Nov26.csv")

# Categorize each environmental variable as continuous or categorical
amm_mods$environment_type <- ifelse(grepl("_sc$", amm_mods$environment),
                             "continuous", "categorical")
nit_mods$environment_type <- ifelse(grepl("_sc$", nit_mods$environment),
                                        "continuous", "categorical")
# Create a column identifying each unique model
amm_mods <- amm_mods %>%
  mutate(int_name = paste(predictor, environment, sep = ":"))
nit_mods <- nit_mods %>%
  mutate(int_name = paste(predictor, environment, sep = ":"))

###################################################################################################################
# FILTER OUT P > 0.05 AND CONTINUOUS VARIABLE NEGATIVE SLOPES
###################################################################################################################

amm_mods_p05 <- amm_mods %>%
  group_by(predictor, environment) %>%
  filter(!any(term_type == "predictor" & estimate < 0 & environment_type == "continuous")) %>%
  ungroup() %>%
  filter(term_type == "interaction", !is.na(p_value), p_value < 0.05) %>%
  mutate(env_plot = str_extract(term, "(?<=sc:).*")) %>%
  filter(!(environment_type == "categorical" & std_estimate < 0)) %>%
  mutate(P_bonferroni = case_when(
    p_value < 0.004 ~ "p<0.004",
    p_value >= 0.004 ~ "p<0.05",
    TRUE ~ NA_character_
  ))

nit_mods_p05 <- nit_mods %>%
  group_by(predictor, environment) %>%
  filter(!any(term_type == "predictor" & estimate < 0 & environment_type == "continuous")) %>%
  ungroup() %>%
  filter(term_type == "interaction", !is.na(p_value), p_value < 0.05) #%>% # Select only rows with significant interaction terms 
  mutate(env_plot = str_extract(term, "(?<=sc:).*")) %>%
  filter(! (environment_type == "categorical" & std_estimate < 0)) %>% # remove categorical rows with negative effect sizes
  mutate(P_bonferroni = case_when(
    p_value < 0.004 ~ "p<0.004",
    p_value >= 0.004 ~ "p<0.05",
    TRUE ~ NA_character_
  ))# Create unique category names

###################################################################################################################
# CATEGORICAL INTERACTION TERMS: GET ONLY CATEGORIES WITH POSITIVE SLOPES
###################################################################################################################

cat_slopes_from_table <- function(res, data = NULL, alpha = 0.05) {
  
  res <- res %>% mutate(term_clean = gsub("`", "", term))
  
  # Interaction rows for CATEGORICAL environments: the term name is
  # "predictor:environment<level>", so the level is whatever follows the prefix.
  # (Continuous interactions are exactly "predictor:environment" and drop out here.)
  int_rows <- res %>%
    filter(term_type == "interaction") %>%
    mutate(prefix = paste0(predictor, ":", environment),
           level  = substring(term_clean, nchar(prefix) + 1)) %>%
    filter(level != "")
  
  # Predictor main-effect rows = slope in the REFERENCE level
  pred_rows <- res %>%
    filter(term_type == "predictor") %>%
    select(predictor, environment,
           pred_est = estimate, pred_std = std_estimate, pred_p = p_value)
  
  # Non-reference levels: slope = predictor estimate + interaction estimate
  nonref <- int_rows %>%
    inner_join(pred_rows, by = c("predictor", "environment")) %>%
    transmute(predictor, environment, level,
              role                  = "non-reference",
              slope                 = pred_est + estimate,
              std_slope             = pred_std + std_estimate,
              interaction_estimate  = estimate,
              p_diff_from_reference = p_value)
  
  # Reference level: label it from the data if available (first factor level)
  ref_label <- function(env) {
    if (!is.null(data) && env %in% names(data)) {
      levels(factor(data[[env]]))[1]
    } else {
      "REFERENCE (first level)"
    }
  }
  
  ref <- pred_rows %>%
    semi_join(int_rows, by = c("predictor", "environment")) %>%
    mutate(level = map_chr(environment, ref_label)) %>%
    transmute(predictor, environment, level,
              role                  = "reference",
              slope                 = pred_est,
              std_slope             = pred_std,
              interaction_estimate  = NA_real_,
              p_diff_from_reference = NA_real_)
  
  out <- bind_rows(ref, nonref) %>%
    group_by(predictor, environment) %>%
    mutate(model_has_sig_interaction = any(p_diff_from_reference < alpha, na.rm = TRUE),
           slope_sign = case_when(slope > 0 ~ "positive",
                                  slope < 0 ~ "negative",
                                  TRUE      ~ "zero")) %>%
    ungroup() %>%
    arrange(predictor, environment, desc(role == "reference"), level)
  
  out
}

# ---- Run function ------------------------------------
cat_slopes_ammon <- cat_slopes_from_table(amm_mods, data = data)
cat_slopes_nit   <- cat_slopes_from_table(nit_mods,   data = data)

# filter for only categories with significant interaction terms and positive slopes
ammon_cats_include <- cat_slopes_ammon %>%
  filter(model_has_sig_interaction == "TRUE" & slope > 0)

preds <- as.character(ammon_cats_include$predictor)
levs  <- as.character(ammon_cats_include$level)

# TRUE if a term contains BOTH strings from at least one predictor/level pair
matches_combo <- function(x) {
  vapply(x, function(t) {
    any(str_detect(t, fixed(preds)) & str_detect(t, fixed(levs)), na.rm = TRUE)
  }, logical(1), USE.NAMES = FALSE)
}

amm_mods_p05_filt <- amm_mods_p05 %>%
  filter(environment_type != "categorical" | matches_combo(term))

#--------------------------------
nit_cats_include <- cat_slopes_nit %>%
  filter(model_has_sig_interaction == "TRUE" & slope > 0)

preds <- as.character(nit_cats_include$predictor)
levs  <- as.character(nit_cats_include$level)

# TRUE if a term contains BOTH strings from at least one predictor/level pair
matches_combo <- function(x) {
  vapply(x, function(t) {
    any(str_detect(t, fixed(preds)) & str_detect(t, fixed(levs)), na.rm = TRUE)
  }, logical(1), USE.NAMES = FALSE)
}

nit_mods_p05_filt <- nit_mods_p05 %>%
  filter(environment_type != "categorical" | matches_combo(term))


###################################################################################################################
# PLOT
###################################################################################################################

### Ammonification ###

amm_mods_p05_plot <- amm_mods_p05_filt %>% arrange(desc(amm_mods_p05_filt$std_estimate))
env.ord.amm.p05 <- rev(unique(amm_mods_p05_plot$env_plot))
amm.pred.ord <- unique(amm_mods_p05_plot$predictor)

n_env <- n_distinct(amm_mods_p05_plot$env_plot)
dodge <- position_dodge(width = 1)

ggplot(amm_mods_p05_plot,
       aes(x = factor(env_plot, env.ord.amm.p05),
           y = std_estimate,
           color = factor(predictor, amm.pred.ord),
           group = factor(predictor, amm.pred.ord))) +
  # separators between categories (a vline here becomes horizontal after coord_flip)
  geom_vline(xintercept = seq_len(n_env - 1) + 0.5,
             color = "grey30", linewidth = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_linerange(aes(ymin = std_ci_lower, ymax = std_ci_upper),
                 linewidth = 0.8, position = dodge) +
  geom_point(aes(shape = P_bonferroni), size = 5, stroke = 1.5, position = dodge) +
  scale_shape_manual(values = c("p<0.004" = 19,   # solid, opaque circle
                                "p<0.05"  = 1)) + # hollow circle, outline only
  scale_color_manual(values = c("violetred", "darkorange", "gold2", "seagreen2",
                                "dodgerblue", "mediumpurple")) +
  coord_flip() +
  labs(x = "Environmental condition", y = "Standardized effect size") +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    panel.grid.major.y = element_blank(),  # removes lines through category centers
    axis.title.x.bottom = element_text(color = "black", size = 12)
  )
 

### Nitrification ###

nit_mods_p05_plot <- nit_mods_p05 %>% arrange(desc(nit_mods_p05$std_estimate))
env.ord.nit.p05 <- rev(unique(nit_mods_p05_plot$env_plot))
nit.pred.ord <- unique(nit_mods_p05_plot$predictor)

n_env <- n_distinct(nit_mods_p05_plot$env_plot)
dodge <- position_dodge(width = 1)

ggplot(nit_mods_p05_plot,
       aes(x = factor(env_plot, env.ord.nit.p05),
           y = std_estimate,
           color = factor(predictor, nit.pred.ord),
           group = factor(predictor, nit.pred.ord))) +
  # separators between categories (a vline here becomes horizontal after coord_flip)
  geom_vline(xintercept = seq_len(n_env - 1) + 0.5,
             color = "grey30", linewidth = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_linerange(aes(ymin = std_ci_lower, ymax = std_ci_upper),
                 linewidth = 0.8, position = dodge) +
  geom_point(aes(shape = P_bonferroni), size = 5, stroke = 1.5, position = dodge) +
  scale_shape_manual(values = c("p<0.004" = 19,   # solid, opaque circle
                                "p<0.05"  = 1)) + # hollow circle, outline only
  scale_color_manual(values = c("violet", "coral2", "darkgoldenrod2", "darkolivegreen1", "green3", "turquoise3", "royalblue", "darkorchid1", "tan3")) +
  coord_flip() +
  labs(x = "Environmental condition", y = "Standardized effect size") +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    panel.grid.major.y = element_blank(),  # removes lines through category centers
    axis.title.x.bottom = element_text(color = "black", size = 12)
  )


