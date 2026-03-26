# This is the code to create Figures 2b, 3b, and Supplementary Fig. 5
#############################################################################################################################

library(UpSetR)
library(fastDummies)
library(dplyr)
library(ggplot2)
library(ggpubr)

setwd("NEON_Mic_Ncycling/")

# READ IN DATA
# read in data
fulldat <- read.csv("NEON_NcycGuild_full_data_19Nov25.csv", row.names=1)
dat.fun <- subset(fulldat, (! is.na(fulldat$ectomycorrhizal) & ! is.na(fulldat$netNitugPerGramPerDay)))
dat.bac <- subset(fulldat, (! is.na(fulldat$copiotroph) & ! is.na(fulldat$netNitugPerGramPerDay)))

##################### SACCHAROMYCETES
sacc.amm_sig <- read.csv("Figures/Figures_2a_3a/GLM_loop_outputs/saccha.amm_model_significant.csv")[2:15,]
colnames(sacc.amm_sig)[1] <- "Environmental_condition"
sacc.amm_sig$microbial_group <- "Saccharomycetes"
sacc.ammR2 <- sacc.amm_sig[nrow(sacc.amm_sig),2]
sacc.amm_sig <- subset(sacc.amm_sig, sacc.amm_sig$R2_MicOnly >= sacc.ammR2)

sacc.conds <- c("ecosystem_type", "sampleTiming", "forests", "deciduous", "inorgN_levels", "pH_levels", "soiltemp_levels", "ECMbasal_levels", "MAP_levels", "diurnalRange_levels")
sacc.df <- dat.fun[,sacc.conds]

sacc_all_levels <- list(
  ecosystem_type = c("Forests"),
  sampleTiming = c("winterSpringTransition"),
  soiltemp_levels = c("Cold (<10C)", "Hot (>20C)"),
  ECMbasal_levels = c("Intermediate ECM dominance (50-90%)"),
  MAP_levels = c("MAP >1100mm"),
  diurnalRange_levels = c("Di_range 12-14C")
)

# Convert to factors with all levels specified
for(col in names(sacc_all_levels)){
  sacc.df[[col]] <- factor(sacc.df[[col]], levels = sacc_all_levels[[col]])
}

factor_cols <- sapply(sacc.df, is.factor)
valid_cols <- sapply(sacc.df[factor_cols], function(x) length(unique(x)) > 1)
sacc_df_valid <- sacc.df[, names(valid_cols)[valid_cols]]

# convert levels to binaries
sacc_df_binary <- fastDummies::dummy_cols(sacc_df_valid, remove_first_dummy = FALSE, remove_selected_columns = TRUE)
sacc_df_binary[is.na(sacc_df_binary)] <- 0
# remove columns with NA in the colname
sacc_df_upset <- sacc_df_binary[, !grepl("NA", names(sacc_df_binary))]

# Make the UpSet plot
upset(sacc_df_upset,
      nsets = length(colnames(sacc_df_upset)), 
      order.by = "freq",
      nintersects = 10)

# only top 5 conditions
sacc_df_upset_5 <- sacc_df_binary[, c("soiltemp_levels_Cold (<10C)", "sampleTiming_winterSpringTransition", "MAP_levels_MAP >1100mm", "ECMbasal_levels_Intermediate ECM dominance (50-90%)", "diurnalRange_levels_Di_range 12-14C")]
colnames(sacc_df_upset_5) <- c("Cold_soils", "Winter_to_spring_transition", "Wet_climates", "Intermediate_EM_dominance_ecosystems", "Intermediate_MDR")
upset(sacc_df_upset_5,
      nsets = length(colnames(sacc_df_upset)), 
      order.by = "freq",
      )

# stacked barplot
sacc_df_barplot <- sacc_df_upset_5[c("Cold_soils", "Winter_to_spring_transition")]
sacc_barplot_sum <- sacc_df_barplot %>%
  filter(Winter_to_spring_transition == 1) %>%
  mutate(
    Category = case_when(
      Cold_soils == 1 ~ "Cold soils",
      TRUE                    ~ "Intermediate or hot soils"
    )
  ) %>%
  count(Category, name = "n") %>%
  mutate(pct = n / sum(n) * 100)

sacc.bar <- ggplot(sacc_barplot_sum, aes(x = "Winter to spring transition", y = n, fill = Category)) +
  geom_col() +
  theme_minimal() +
  theme(axis.text = element_text(color = "black"))+
  scale_fill_manual(values = c("turquoise3", "violet")) +
  labs(x = NULL, y = "Number of samples")
sacc.bar


##########################
############ ACIDOBACTERIAE

acido.amm_sig <- read.csv("Figures/Figures_2a_3a/GLM_loop_outputs/acidob.amm_model_significant.csv")#[2:15,]
colnames(acido.amm_sig)[1] <- "Environmental_condition"
acido.amm_sig$microbial_group <- "acidobacteriae"
acido.ammR2 <- acido.amm_sig[nrow(acido.amm_sig),2]
acido.amm_sig <- subset(acido.amm_sig, acido.amm_sig$R2_MicOnly >= acido.ammR2)

acido.conds <- c("ecosystem_type", "sampleTiming", "inorgN_levels", "pH_levels", "ECMbasal_levels", "MAP_levels", "diurnalRange_levels", "forests_shrubs", "MAT_levels")
acido.df <- dat.bac[,acido.conds]

acido_all_levels <- list(
  ecosystem_type = c("Shrublands", "Herbaceous", "Forests"),
  sampleTiming = c("winterSpringTransition", "peakGreenness"),
  inorgN_levels = c(">5"),
  ECMbasal_levels = c("Non-ECM dominated (0-50%)", "Intermediate ECM dominance (50-90%)"),
  MAP_levels = c("MAP 800-1100mm"),
  diurnalRange_levels = c("Di_range >14C"),
  forests_shrubs = c("Non-forest_shrub"),
  pH_levels = c("neutral (5-8)"),
  MAT_levels = c("10-18C")
)

# Convert to factors with all levels specified
for(col in names(acido_all_levels)){
  acido.df[[col]] <- factor(acido.df[[col]], levels = acido_all_levels[[col]])
}

factor_cols <- sapply(acido.df, is.factor)
valid_cols <- sapply(acido.df[factor_cols], function(x) length(unique(x)) > 1)
acido_df_valid <- acido.df[, names(valid_cols)[valid_cols]]

# convert levels to binaries
acido_df_binary <- fastDummies::dummy_cols(acido_df_valid, remove_first_dummy = FALSE, remove_selected_columns = TRUE)
acido_df_binary[is.na(acido_df_binary)] <- 0
# remove columns with NA in the colname
acido_df_upset <- acido_df_binary[, !grepl("NA", names(acido_df_binary))]

# Make the UpSet plot
upset(acido_df_upset,
      nsets = length(colnames(acido_df_upset)), 
      order.by = "freq",
      nintersects = 10)

# only top 5 conditions
acido_df_upset_5 <- acido_df_binary[, c("ecosystem_type_Shrublands", "inorgN_levels_>5", "ECMbasal_levels_Non-ECM dominated (0-50%)", "diurnalRange_levels_Di_range >14C", "sampleTiming_winterSpringTransition")]
colnames(acido_df_upset_5) <- c("Shrublands", "High inorganic N", "NonEMDominated", "HighMDR", "Winter to spring transition")
upset(acido_df_upset_5,
      nsets = length(colnames(acido_df_upset)), 
      order.by = "freq",
      )

# Stacked bar plot
acido_df_barplot <- acido_df_upset_5[c("Shrublands", "NonEMDominated", "HighMDR")]

acido_barplot_sum <- acido_df_barplot %>%
  filter(Shrublands == 1) %>%
  mutate(
    Category = case_when(
      NonEMDominated == 1 & HighMDR == 1 ~ "Non-EM dominated & High MDR",
      NonEMDominated == 1 & HighMDR == 0 ~ "Non-EM dominated only",
      NonEMDominated == 0 & HighMDR == 1 ~ "High MDR only",
      TRUE                    ~ "Neither Non-EM dominated or High MDR"
    )
  ) %>%
  count(Category, name = "n") %>%
  mutate(pct = n / sum(n) * 100)

acido.bar <- ggplot(acido_barplot_sum, aes(x = "Shrublands", y = n, fill = Category)) +
  geom_col() +
  theme_minimal() +
  theme(axis.text = element_text(color = "black"))+
  scale_fill_manual(values = c("grey", "cornflowerblue", "purple3")) +
  labs(x = NULL, y = "Number of samples")
acido.bar

##########################
############ BACTEROIDIA

bacter.amm_sig <- read.csv("Figures/Figures_2a_3a/GLM_loop_outputs/bacter.amm_model_significant.csv")
colnames(bacter.amm_sig)[1] <- "Environmental_condition"
bacter.amm_sig$microbial_group <- "Bacteroidia"
bacter.ammR2 <- bacter.amm_sig[nrow(bacter.amm_sig),2]
bacter.amm_sig <- subset(bacter.amm_sig, bacter.amm_sig$R2_MicOnly >= bacter.ammR2)

bacter.conds <- c("ecosystem_type", "soiltemp_levels", "MAP_levels", "ECMbasal_levels", "sampleTiming", "diurnalRange_levels", "MAT_levels", "inorgN_levels")
bacter.df <- dat.bac[,bacter.conds]

bacter_all_levels <- list(
  ecosystem_type = c("Forests"),
  soiltemp_levels = c("Cold (<10C)"),
  MAP_levels = c("MAP <800mm"),
  inorgN_levels = c("2-5"),
  ECMbasal_levels = c("Non-ECM dominated (0-50%)"),
  diurnalRange_levels = c("Di_range 12-14C"),
  MAT_levels = c("10-18C"),
  sampleTiming = c("fallWinterTransition")
)

# Convert to factors with all levels specified
for(col in names(bacter_all_levels)){
  bacter.df[[col]] <- factor(bacter.df[[col]], levels = bacter_all_levels[[col]])
}

factor_cols <- sapply(bacter.df, is.factor)
valid_cols <- sapply(bacter.df[factor_cols], function(x) length(unique(x)) > 1)
bacter_df_valid <- bacter.df[, names(valid_cols)[valid_cols]]

# convert levels to binaries
bacter_df_binary <- fastDummies::dummy_cols(bacter_df_valid, remove_first_dummy = FALSE, remove_selected_columns = TRUE)
bacter_df_binary[is.na(bacter_df_binary)] <- 0
# remove columns with NA in the colname
bacter_df_upset <- bacter_df_binary[, !grepl("NA", names(bacter_df_binary))]

# Make the UpSet plot
upset(bacter_df_upset,
      nsets = length(colnames(bacter_df_upset)), 
      order.by = "freq",
      nintersects = 10)

# only top 5 conditions
bacter_df_upset_5 <- bacter_df_binary[, c("MAP_levels_MAP <800mm", "soiltemp_levels_Cold (<10C)", "ECMbasal_levels_Non-ECM dominated (0-50%)", "sampleTiming_fallWinterTransition")]
colnames(bacter_df_upset_5) <- c("Dry_climates", "Cold_soils", "NonEM_dominated_ecosystems", "Fall_to_winter_transition")
upset(bacter_df_upset_5,
      nsets = length(colnames(bacter_df_upset)), 
      order.by = "freq")

# Stacked bar plot
bacter_df_barplot <- bacter_df_upset_5[c("Dry_climates", "Fall_to_winter_transition", "NonEM_dominated_ecosystems")]

bacter_barplot_sum1 <- bacter_df_barplot %>%
  filter(Dry_climates == 1) %>%
  mutate(
    Category = case_when(
      NonEM_dominated_ecosystems == 1 ~ "Non-EM dominated",
      TRUE                    ~ "Intermediate or high EM-dominance"
    )
  ) %>%
  count(Category, name = "n") %>%
  mutate(pct = n / sum(n) * 100,
         bar = "Dry_climates")

bacter_barplot_sum2 <- bacter_df_barplot %>%
  filter(Fall_to_winter_transition == 1) %>%
  mutate(
    Category = case_when(
      NonEM_dominated_ecosystems == 1 ~ "Non-EM dominated",
      TRUE                    ~ "Intermediate or high EM-dominance"
    )
  ) %>%
  count(Category, name = "n") %>%
  mutate(pct = n / sum(n) * 100,
         bar = "Fall_to_winter_transition")

total_n1 <- sum(bacter_barplot_sum1$n)
total_n2 <- sum(bacter_barplot_sum2$n)
bacter_barplot_all <- bind_rows(bacter_barplot_sum1, bacter_barplot_sum2)

bact.bar <- ggplot(bacter_barplot_all, aes(x = bar, y = n, fill = Category)) +
  geom_col() +
  theme_minimal() +
  theme(axis.text = element_text(color = "black"))+
  labs(x = NULL, y = "Number of samples") +
  scale_fill_manual(values = c("gold2", "purple3")) +
  expand_limits(y = max(total_n1, total_n2) * 1.05)
bact.bar

##########################
############ EMF

emf.amm_sig <- read.csv("Figures/Figures_2a_3a/GLM_loop_outputs/ectomy.amm_model_significant.csv")
colnames(emf.amm_sig)[1] <- "Environmental_condition"
emf.amm_sig$microbial_group <- "EMF"
emf.ammR2 <- emf.amm_sig[nrow(emf.amm_sig),2]
emf.amm_sig <- subset(emf.amm_sig, emf.amm_sig$R2_MicOnly >= emf.ammR2)

emf.conds <- c("forests_shrubs", "forests", "MAP_levels", "ECMbasal_levels", "sampleTiming", "deciduous", "inorgN_levels")
emf.df <- dat.fun[,emf.conds]

emf_all_levels <- list(
  forests_shrubs = c("Non-forest/shrub"),
  forests = c("Non-forest"),
  MAP_levels = c("MAP 800-1100mm"),
  inorgN_levels = c(">5"),
  ECMbasal_levels = c("Non-ECM dominated (0-50%)"),
  deciduous = c("Evergreen"),
  sampleTiming = c("peakGreenness")
)

# Convert to factors with all levels specified
for(col in names(emf_all_levels)){
  emf.df[[col]] <- factor(emf.df[[col]], levels = emf_all_levels[[col]])
}

factor_cols <- sapply(emf.df, is.factor)
valid_cols <- sapply(emf.df[factor_cols], function(x) length(unique(x)) > 1)
emf_df_valid <- emf.df[, names(valid_cols)[valid_cols]]

# convert levels to binaries
emf_df_binary <- fastDummies::dummy_cols(emf_df_valid, remove_first_dummy = FALSE, remove_selected_columns = TRUE)
emf_df_binary[is.na(emf_df_binary)] <- 0
# remove columns with NA in the colname
emf_df_upset <- emf_df_binary[, !grepl("NA", names(emf_df_binary))]

# Make the UpSet plot
upset(emf_df_upset,
      nsets = length(colnames(emf_df_upset)), 
      order.by = "freq",
      nintersects = 10)

# only top 5 conditions
emf_df_upset_4 <- emf_df_binary[, c("forests_shrubs_Non-forest/shrub", "inorgN_levels_>5", "MAP_levels_MAP 800-1100mm", "sampleTiming_peakGreenness")]
colnames(emf_df_upset_4) <- c("Non-woody vegetation", "High inorganic N", "Intermediate MAP", "Peak greenness")
upset(emf_df_upset_4,
      nsets = length(colnames(emf_df_upset)), 
      order.by = "freq")


##########################
############ COPIOTROPHS

copio.nit_sig <- read.csv("Figures/Figures_2a_3a/GLM_loop_outputs/copiot.nit_model_significant.csv")
colnames(copio.nit_sig)[1] <- "Environmental_condition"
copio.nit_sig$microbial_group <- "Copiotrophs"
copio.nitR2 <- copio.nit_sig[nrow(copio.nit_sig),2]
copio.nit_sig <- subset(copio.nit_sig, copio.nit_sig$R2_MicOnly >= copio.nitR2)

copio.conds <- c("MAT_levels", "sampleTiming", "soiltemp_levels", "inorgN_levels")
copio.df <- dat.bac[,copio.conds]

copio_all_levels <- list(
  MAT_levels = c("MAT >18C"),
  inorgN_levels = c(">5"),
  soiltemp_levels = c("Hot (>20C)"),
  sampleTiming = c("dryWetTransition")
)

# Convert to factors with all levels specified
for(col in names(copio_all_levels)){
  copio.df[[col]] <- factor(copio.df[[col]], levels = copio_all_levels[[col]])
}

factor_cols <- sapply(copio.df, is.factor)
valid_cols <- sapply(copio.df[factor_cols], function(x) length(unique(x)) > 1)
copio_df_valid <- copio.df[, names(valid_cols)[valid_cols]]

# convert levels to binaries
copio_df_binary <- fastDummies::dummy_cols(copio_df_valid, remove_first_dummy = FALSE, remove_selected_columns = TRUE)
copio_df_binary[is.na(copio_df_binary)] <- 0
# remove columns with NA in the colname
copio_df_upset <- copio_df_binary[, !grepl("NA", names(copio_df_binary))]
colnames(copio_df_upset) <- c("Hot_climates", "Dry_to_wet_transition", "Hot_soils", "High_inorganic_N")

# Make the UpSet plot
upset(copio_df_upset,
      nsets = length(colnames(copio_df_upset)), 
      order.by = "freq")

# stacked barplot
copio_df_barplot <- copio_df_upset[c("Hot_climates", "Hot_soils")]
copio_barplot_sum <- copio_df_barplot %>%
  filter(Hot_climates == 1) %>%
  mutate(
    Category = case_when(
      Hot_soils == 1 ~ "Hot soils",
      TRUE                    ~ "Intermediate or cold soils"
    )
  ) %>%
  count(Category, name = "n") %>%
  mutate(pct = n / sum(n) * 100)

copio.bar <- ggplot(copio_barplot_sum, aes(x = "Hot climates", y = n, fill = Category)) +
  geom_col() +
  theme_minimal() +
  theme(axis.text = element_text(color = "black"))+
  scale_fill_manual(values = c("gold2", "dodgerblue")) +
  labs(x = NULL, y = "Number of samples")
copio.bar

#############################
############ GEMMATIMONADETES

gemma.nit_sig <- read.csv("Figures/Figures_2a_3a/GLM_loop_outputs/gemmat.nit_model_significant.csv")
colnames(gemma.nit_sig)[1] <- "Environmental_condition"
gemma.nit_sig$microbial_group <- "gemmatimonadetes"
gemma.nitR2 <- gemma.nit_sig[nrow(gemma.nit_sig),2]
gemma.nit_sig <- subset(gemma.nit_sig, gemma.nit_sig$R2_MicOnly >= gemma.nitR2)

gemma.conds <- c("nlcdClass", "ecosystem_type", "MAP_levels", "inorgN_levels", "forests_shrubs")
gemma.df <- dat.bac[,gemma.conds]

gemma_all_levels <- list(
  nlcdClass = c("pastureHay", "evergreenForest"),
  ecosystem_type = c("Herbaceous"),
  MAP_levels = c("MAP >1100mm"),
  inorgN_levels = c("<2"),
  forests_shrubs = c("Non-forest/shrub")
)

# Convert to factors with all levels specified
for(col in names(gemma_all_levels)){
  gemma.df[[col]] <- factor(gemma.df[[col]], levels = gemma_all_levels[[col]])
}

factor_cols <- sapply(gemma.df, is.factor)
valid_cols <- sapply(gemma.df[factor_cols], function(x) length(unique(x)) > 1)
gemma_df_valid <- gemma.df[, names(valid_cols)[valid_cols]]

# convert levels to binaries
gemma_df_binary <- fastDummies::dummy_cols(gemma_df_valid, remove_first_dummy = FALSE, remove_selected_columns = TRUE)
gemma_df_binary[is.na(gemma_df_binary)] <- 0
# remove columns with NA in the colname
gemma_df_upset <- gemma_df_binary[, !grepl("NA", names(gemma_df_binary))]

# Make the UpSet plot
upset(gemma_df_upset,
      nsets = length(colnames(gemma_df_upset)), 
      order.by = "freq",
      nintersects = 10)

# only top conditions
gemma_df_upset_3 <- gemma_df_binary[, c("nlcdClass_pastureHay", "ecosystem_type_Herbaceous", "MAP_levels_MAP >1100mm")]
colnames(gemma_df_upset_3) <-  c("PastureHay_ecosystems", "Herbaceous_ecosystems", "Wet_climates")
upset(gemma_df_upset_3,
      nsets = length(colnames(gemma_df_upset)), 
      order.by = "freq")

# Stacked bar plot
gemma_barplot_sum <- gemma_df_upset_3 %>%
  filter(PastureHay_ecosystems == 1) %>%
  mutate(
    Category = case_when(
      Herbaceous_ecosystems == 1 & Wet_climates == 1 ~ "Herbaceous & Wet climate",
      Herbaceous_ecosystems == 1 & Wet_climates == 0 ~ "Herbaceous only",
      Herbaceous_ecosystems == 0 & Wet_climates == 1 ~ "Wet climate only",
      TRUE                    ~ "neither"
    )
  ) %>%
  count(Category, name = "n") %>%
  mutate(pct = n / sum(n) * 100)

gemma.bar <- ggplot(gemma_barplot_sum, aes(x = "Pasture-hay ecosystems", y = n, fill = Category)) +
  geom_col() +
  theme_minimal() +
  theme(axis.text = element_text(color = "black"))+
  scale_fill_manual(values = c("gold2", "dodgerblue", "mediumpurple")) +
  labs(x = NULL, y = "Number of samples")
gemma.bar

#############################
############ PATHOGENS

path.nit_sig <- read.csv("Figures/Figures_2a_3a/GLM_loop_outputs/all_pa.nit_model_significant.csv")
colnames(path.nit_sig)[1] <- "Environmental_condition"
path.nit_sig$microbial_group <- "pathogens"
path.nitR2 <- path.nit_sig[nrow(path.nit_sig),2]
path.nit_sig <- subset(path.nit_sig, path.nit_sig$R2_MicOnly >= path.nitR2)

path.conds <- c("nlcdClass", "MAP_levels", "inorgN_levels", "moisture_levels")
path.df <- dat.fun[,path.conds]

path_all_levels <- list(
  nlcdClass = c("evergreenForest"),
  MAP_levels = c("MAP >1100mm"),
  inorgN_levels = c("<2"),
  moisture_levels = c("Intermediate (0.3-0.5)")
)

# Convert to factors with all levels specified
for(col in names(path_all_levels)){
  path.df[[col]] <- factor(path.df[[col]], levels = path_all_levels[[col]])
}

factor_cols <- sapply(path.df, is.factor)
valid_cols <- sapply(path.df[factor_cols], function(x) length(unique(x)) > 1)
path_df_valid <- path.df[, names(valid_cols)[valid_cols]]

# convert levels to binaries
path_df_binary <- fastDummies::dummy_cols(path_df_valid, remove_first_dummy = FALSE, remove_selected_columns = TRUE)
path_df_binary[is.na(path_df_binary)] <- 0
# remove columns with NA in the colname
path_df_upset <- path_df_binary[, !grepl("NA", names(path_df_binary))]

# Make the UpSet plot
colnames(path_df_upset) <- c("Evergreen forest", "Wet climate", "Low soil inorganic N", "Intermediate soil moisture")
upset(path_df_upset,
      nsets = length(colnames(path_df_upset)), 
      order.by = "freq",
      nintersects = 10)

#############################
############ PLANCTOMYCETES

planc.nit_sig <- read.csv("Figures/Figures_2a_3a/GLM_loop_outputs/planct.nit_model_significant.csv")
colnames(planc.nit_sig)[1] <- "Environmental_condition"
planc.nit_sig$microbial_group <- "planctomycetes"
planc.nitR2 <- planc.nit_sig[nrow(planc.nit_sig),2]
planc.nit_sig <- subset(planc.nit_sig, planc.nit_sig$R2_MicOnly >= planc.nitR2)

planc.conds <- c("nlcdClass", "MAP_levels", "inorgN_levels", "moisture_levels", "sampleTiming", "ECMbasal_levels", "soiltemp_levels", "ecosystem_type", "forests_shrubs")
planc.df <- dat.bac[,planc.conds]

planc_all_levels <- list(
  nlcdClass = c("evergreenForest"),
  MAP_levels = c("MAP 800-1100mm"),
  inorgN_levels = c(">5"),
  moisture_levels = c("Intermediate (0.3-0.5)"),
  sampleTiming = c("dryWetTransition"),
  ECMbasal_levels = c("Intermediate ECM dominance (50-90%)", "Non-ECM dominated (0-50%)"),
  soiltemp_levels = c("Hot (>20C)"),
  ecosystem_type = c("Forests"),
  forests_shrubs = c("Forest/Shrub")
)

# Convert to factors with all levels specified
for(col in names(planc_all_levels)){
  planc.df[[col]] <- factor(planc.df[[col]], levels = planc_all_levels[[col]])
}

factor_cols <- sapply(planc.df, is.factor)
valid_cols <- sapply(planc.df[factor_cols], function(x) length(unique(x)) > 1)
planc_df_valid <- planc.df[, names(valid_cols)[valid_cols]]

# convert levels to binaries
planc_df_binary <- fastDummies::dummy_cols(planc_df_valid, remove_first_dummy = FALSE, remove_selected_columns = TRUE)
planc_df_binary[is.na(planc_df_binary)] <- 0
# remove columns with NA in the colname
planc_df_upset <- planc_df_binary[, !grepl("NA", names(planc_df_binary))]

# Make the UpSet plot
upset(planc_df_upset,
      nsets = length(colnames(planc_df_upset)), 
      order.by = "freq",
      nintersects = 10)

# only top conditions
planc_df_upset_5 <- planc_df_binary[, c("inorgN_levels_>5", "MAP_levels_MAP 800-1100mm", "moisture_levels_Intermediate (0.3-0.5)", "sampleTiming_dryWetTransition", "nlcdClass_evergreenForest")]
colnames(planc_df_upset_5) <- c("High_inorganic_N", "Intermediate_MAP_climate", "Intermediate_soil_moisture", "Dry_to_wet_transition", "Evergreen_forests")
upset(planc_df_upset_5,
      nsets = length(colnames(planc_df_upset)), 
      order.by = "freq")

# Stacked bar plot
planc_df_barplot <- planc_df_upset_5[c("Intermediate_MAP_climate", "Intermediate_soil_moisture", "Evergreen_forests")]

planc_barplot_sum1 <- planc_df_barplot %>%
  filter(Intermediate_soil_moisture == 1) %>%
  mutate(
    Category = case_when(
      Intermediate_MAP_climate == 1 ~ "Intermediate MAP climates",
      TRUE                    ~ "Dry or wet climates"
    )
  ) %>%
  count(Category, name = "n") %>%
  mutate(pct = n / sum(n) * 100,
         bar = "Intermediate_soil_moisture")

planc_barplot_sum2 <- planc_df_barplot %>%
  filter(Evergreen_forests == 1) %>%
  mutate(
    Category = case_when(
      Intermediate_MAP_climate == 1 ~ "Intermediate MAP climates",
      TRUE                    ~ "Dry or wet climates"
    )
  ) %>%
  count(Category, name = "n") %>%
  mutate(pct = n / sum(n) * 100,
         bar = "Evergreen_forests")

total_n1 <- sum(planc_barplot_sum1$n)
total_n2 <- sum(planc_barplot_sum2$n)
planc_barplot_all <- bind_rows(planc_barplot_sum1, planc_barplot_sum2)

planc.bar <- ggplot(planc_barplot_all, aes(x = bar, y = n, fill = Category)) +
  geom_col() +
  theme_minimal() +
  theme(axis.text = element_text(color = "black"))+
  labs(x = NULL, y = "Number of samples") +
  scale_fill_manual(values = c("gold2", "dodgerblue")) +
  expand_limits(y = max(total_n1, total_n2) * 1.05)
planc.bar

#############################
############ POLYANGIA

poly.nit_sig <- read.csv("Figures/Figures_2a_3a/GLM_loop_outputs/polyan.nit_model_significant.csv")
colnames(poly.nit_sig)[1] <- "Environmental_condition"
poly.nit_sig$microbial_group <- "polyangia"
poly.nitR2 <- poly.nit_sig[nrow(poly.nit_sig),2]
poly.nit_sig <- subset(poly.nit_sig, poly.nit_sig$R2_MicOnly >= poly.nitR2)

poly.conds <- c("nlcdClass", "MAT_levels", "sampleTiming")
poly.df <- dat.bac[,poly.conds]

poly_all_levels <- list(
  nlcdClass = c("evergreenForest"),
  MAT_levels = c("MAT >18C"),
  sampleTiming = c("dryWetTransition")
)

# Convert to factors with all levels specified
for(col in names(poly_all_levels)){
  poly.df[[col]] <- factor(poly.df[[col]], levels = poly_all_levels[[col]])
}

factor_cols <- sapply(poly.df, is.factor)
valid_cols <- sapply(poly.df[factor_cols], function(x) length(unique(x)) > 1)
poly_df_valid <- poly.df[, names(valid_cols)[valid_cols]]

# convert levels to binaries
poly_df_binary <- fastDummies::dummy_cols(poly_df_valid, remove_first_dummy = FALSE, remove_selected_columns = TRUE)
poly_df_binary[is.na(poly_df_binary)] <- 0
# remove columns with NA in the colname
poly_df_upset <- poly_df_binary[, !grepl("NA", names(poly_df_binary))]
colnames(poly_df_upset) <- c("Evergreen_forest", "Hot_climates", "Dry_to_wet_transition")

# Make the UpSet plot
upset(poly_df_upset,
      nsets = length(colnames(poly_df_upset)), 
      order.by = "freq")

# stacked barplot
poly_df_barplot <- poly_df_upset[c("Hot_climates", "Dry_to_wet_transition")]
poly_barplot_sum <- poly_df_barplot %>%
  filter(Dry_to_wet_transition == 1) %>%
  mutate(
    Category = case_when(
      Hot_climates == 1 ~ "Hot climates",
      TRUE                    ~ "Intermediate or cold climates"
    )
  ) %>%
  count(Category, name = "n") %>%
  mutate(pct = n / sum(n) * 100)

poly.bar <- ggplot(poly_barplot_sum, aes(x = "Dry to wet transition", y = n, fill = Category)) +
  geom_col() +
  theme_minimal() +
  theme(axis.text = element_text(color = "black"))+
  scale_fill_manual(values = c("gold2", "dodgerblue")) +
  labs(x = NULL, y = "Number of samples")
poly.bar

#############################
############ THERMOLEOPHILIA

therm.nit_sig <- read.csv("Figures/Figures_2a_3a/GLM_loop_outputs/thermo.nit_model_significant.csv")
colnames(therm.nit_sig)[1] <- "Environmental_condition"
therm.nit_sig$microbial_group <- "thermoleophilia"
therm.nitR2 <- therm.nit_sig[nrow(therm.nit_sig),2]
therm.nit_sig <- subset(therm.nit_sig, therm.nit_sig$R2_MicOnly >= therm.nitR2)

therm.conds <- c("nlcdClass", "inorgN_levels", "moisture_levels", "ECMbasal_levels", "diurnalRange_levels")
therm.df <- dat.bac[,therm.conds]

therm_all_levels <- list(
  nlcdClass = c("evergreenForest"),
  diurnalRange_levels = c("Di_range 12-14C"),
  inorgN_levels = c(">5"),
  moisture_levels = c("Intermediate (0.3-0.5)"),
  ECMbasal_levels = c("Intermediate ECM dominance (50-90%)")
)

# Convert to factors with all levels specified
for(col in names(therm_all_levels)){
  therm.df[[col]] <- factor(therm.df[[col]], levels = therm_all_levels[[col]])
}

factor_cols <- sapply(therm.df, is.factor)
valid_cols <- sapply(therm.df[factor_cols], function(x) length(unique(x)) > 1)
therm_df_valid <- therm.df[, names(valid_cols)[valid_cols]]

# convert levels to binaries
therm_df_binary <- fastDummies::dummy_cols(therm_df_valid, remove_first_dummy = FALSE, remove_selected_columns = TRUE)
therm_df_binary[is.na(therm_df_binary)] <- 0
# remove columns with NA in the colname
therm_df_upset <- therm_df_binary[, !grepl("NA", names(therm_df_binary))]

# Make the UpSet plot
colnames(therm_df_upset) <- c("Evergreen_forest", "High_inorganic_N", "Intermediate_soil_moisture", "Intermediate_EM_dominance", "Intermediate_MDR")
upset(therm_df_upset,
      nsets = length(colnames(therm_df_upset)), 
      order.by = "freq",
      nintersects = 15)

# Stacked bar plot
therm_df_barplot <- therm_df_upset[c("Evergreen_forest", "Intermediate_EM_dominance", "Intermediate_MDR")]

therm_barplot_sum1 <- therm_df_barplot %>%
  filter(Evergreen_forest == 1) %>%
  mutate(
    Category = case_when(
      Intermediate_MDR == 1 ~ "Intermediate MDR",
      TRUE                    ~ "High or low MDR"
    )
  ) %>%
  count(Category, name = "n") %>%
  mutate(pct = n / sum(n) * 100,
         bar = "Evergreen_forest")

therm_barplot_sum2 <- therm_df_barplot %>%
  filter(Intermediate_EM_dominance == 1) %>%
  mutate(
    Category = case_when(
      Intermediate_MDR == 1 ~ "Intermediate MDR",
      TRUE                    ~ "High or low MDR"
    )
  ) %>%
  count(Category, name = "n") %>%
  mutate(pct = n / sum(n) * 100,
         bar = "Intermediate_EM_dominance")

total_n1 <- sum(therm_barplot_sum1$n)
total_n2 <- sum(therm_barplot_sum2$n)
therm_barplot_all <- bind_rows(therm_barplot_sum1, therm_barplot_sum2)

therm.bar <- ggplot(therm_barplot_all, aes(x = bar, y = n, fill = Category)) +
  geom_col() +
  theme_minimal() +
  theme(axis.text = element_text(color = "black"))+
  labs(x = NULL, y = "Number of samples") +
  scale_fill_manual(values = c("gold2", "dodgerblue")) +
  expand_limits(y = max(total_n1, total_n2) * 1.05)
therm.bar

############# COMBINE STACKED BARPLOTS ###############

####### AMMONIFICATION

acido.bar <- ggplot(acido_barplot_sum, aes(x = "Shrublands", y = n, fill = Category)) +
  geom_col() +
  theme_classic() +
  theme(axis.text = element_text(color = "black"))+
  scale_fill_manual(values = c("grey", "cornflowerblue", "purple3")) +
  labs(x = NULL, y = "Number of samples")

bact.bar <- ggplot(bacter_barplot_all, aes(x = bar, y = n, fill = Category)) +
  geom_col() +
  theme_classic() +
  theme(axis.text = element_text(color = "black"))+
  labs(x = NULL, y = "") +
  scale_fill_manual(values = c("gold2", "purple3")) +
  expand_limits(y = max(total_n1, total_n2) * 1.05)

sacc.bar <- ggplot(sacc_barplot_sum, aes(x = "Winter to spring transition", y = n, fill = Category)) +
  geom_col() +
  theme_classic() +
  theme(axis.text = element_text(color = "black"))+
  scale_fill_manual(values = c("turquoise3", "violet")) +
  labs(x = NULL, y = "")

ggarrange(acido.bar, bact.bar, sacc.bar, ncol=3, nrow=1, widths = c(1, 1.5, 1))
ggsave("/Users/crvietorisz/Desktop/BU/PhD/NEON project/Results/upset_plots/barplots/ammon_barplots_legend.png", width = 12, height = 5, dpi = 300)

####### NITRIFICATION

copio.bar <- ggplot(copio_barplot_sum, aes(x = "Hot climates", y = n, fill = Category)) +
  geom_col() +
  theme_classic() +
  theme(axis.text = element_text(color = "black"))+
  scale_fill_manual(values = c("cornflowerblue", "purple3")) +
  labs(x = NULL, y = "Number of samples")

gemma.bar <- ggplot(gemma_barplot_sum, aes(x = "Pasture-hay ecosystems", y = n, fill = Category)) +
  geom_col() +
  theme_classic() +
  theme(axis.text = element_text(color = "black"))+
  scale_fill_manual(values = c("gold2", "turquoise3")) +
  labs(x = NULL, y = "Number of samples")

planc.bar <- ggplot(planc_barplot_all, aes(x = bar, y = n, fill = Category)) +
  geom_col() +
  theme_classic() +
  theme(axis.text = element_text(color = "black"))+
  labs(x = NULL, y = "Number of samples") +
  scale_fill_manual(values = c("violet", "seagreen1")) +
  expand_limits(y = max(total_n1, total_n2) * 1.05)

poly.bar <- ggplot(poly_barplot_sum, aes(x = "Dry to wet transition", y = n, fill = Category)) +
  geom_col() +
  theme_classic() +
  theme(axis.text = element_text(color = "black"))+
  scale_fill_manual(values = c("blue3", "tan1")) +
  labs(x = NULL, y = "Number of samples")

therm.bar <- ggplot(therm_barplot_all, aes(x = bar, y = n, fill = Category)) +
  geom_col() +
  theme_classic() +
  theme(axis.text = element_text(color = "black"))+
  labs(x = NULL, y = "Number of samples") +
  scale_fill_manual(values = c("sienna", "#0F5132")) +
  expand_limits(y = max(total_n1, total_n2) * 1.05)

ggarrange(copio.bar, therm.bar, gemma.bar, poly.bar, planc.bar, ncol=5, nrow=1, widths = c(1, 1.5, 1, 1, 1.5))


