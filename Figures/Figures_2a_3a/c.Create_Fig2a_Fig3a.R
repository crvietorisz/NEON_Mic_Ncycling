# This is the code for creating Figures 2a and 3a

library(ggplot2)

########################################################
# PLOTTING VARIANCE EXPLAINED BY ENVIRONMENTAL CONDITION
########################################################

setwd("NEON_Mic_Ncycling/")

######################### AMMONIFICATION ###############################

### read in dataframes ###
emf.amm_sig <- read.csv("Figures/Figures_2a_3a/GLM_loop_outputs/ectomy.amm_model_significant.csv")
colnames(emf.amm_sig)[1] <- "Environmental_condition"
emf.amm_sig$microbial_group <- "EMF"
emf.ammR2 <- emf.amm_sig[nrow(emf.amm_sig),2]
emf.amm_sig <- subset(emf.amm_sig, emf.amm_sig$R2_MicOnly >= emf.ammR2)

acido.amm_sig <- read.csv("Figures/Figures_2a_3a/GLM_loop_outputs/acidob.amm_model_significant.csv")
colnames(acido.amm_sig)[1] <- "Environmental_condition"
acido.amm_sig$microbial_group <- "Acidobacteriae"
acido.ammR2 <- acido.amm_sig[nrow(acido.amm_sig),2]
acido.amm_sig <- subset(acido.amm_sig, acido.amm_sig$R2_MicOnly >= acido.ammR2)

bacter.amm_sig <- read.csv("Figures/Figures_2a_3a/GLM_loop_outputs/bacter.amm_model_significant.csv")
colnames(bacter.amm_sig)[1] <- "Environmental_condition"
bacter.amm_sig$microbial_group <- "Bacteroidia"
bacter.ammR2 <- bacter.amm_sig[nrow(bacter.amm_sig),2]
bacter.amm_sig <- subset(bacter.amm_sig, bacter.amm_sig$R2_MicOnly >= bacter.ammR2)

sacc.amm_sig <- read.csv("Figures/Figures_2a_3a/GLM_loop_outputs/saccha.amm_model_significant.csv")[2:15,]
colnames(sacc.amm_sig)[1] <- "Environmental_condition"
sacc.amm_sig$microbial_group <- "Saccharomycetes"
sacc.ammR2 <- sacc.amm_sig[nrow(sacc.amm_sig),2]
sacc.amm_sig <- subset(sacc.amm_sig, sacc.amm_sig$R2_MicOnly >= sacc.ammR2)

# Remove relationships driven by 3 or fewer points
# See GLMs/Identify_relationships_driven_by_outliers.R for the code used to determine this
sacc.amm_sig <- subset(sacc.amm_sig, ! sacc.amm_sig$Environmental_condition %in% c("soiltemp_levels_Hot (>20C)", "deciduous_Evergreen", "pH_levels_neutral (5-8)", "inorgN_levels_<2"))

# combine dataframes into one
ammonif <- rbind(emf.amm_sig, acido.amm_sig, bacter.amm_sig, sacc.amm_sig)
# convert R2 to % variance explained
ammonif$perc_variance <- ammonif$R2_MicOnly*100
ammonif <- subset(ammonif, ! ammonif$Environmental_condition %in% c("forests_Forest")) # remove duplicate forest category

### Make plot ###

# sort by overall percent variance explained
ammonif.sort <- subset(ammonif, ! ammonif$Environmental_condition == "whole_data")
ammonif.sort <- ammonif.sort %>% arrange(desc(perc_variance))
amm.ord <- rev(unique(ammonif.sort$Environmental_condition))
amm.ord <- c("whole_data", amm.ord)

ggplot(ammonif, aes(x = perc_variance, y = factor(Environmental_condition, amm.ord), color = microbial_group)) +
  geom_point(size = 4) +
  scale_color_manual(values = c("violetred", "orange", "tan4", "seagreen2")) +
  scale_x_continuous(#limits = c(10,35),
    name = "% variation explained in net ammonification rates",
    #breaks = c(0, 5, 10, 15, 20, 25, 30)
  ) +
  labs(y = "Environmental condition", title = "Net Ammonification ~ Microbial group") +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    axis.title.x.bottom = element_text(color = "black", size=12)
  )

######################### NITRIFICATION ###############################

### read in dataframes ###
path.nit_sig <- read.csv("Figures/Figures_2a_3a/GLM_loop_outputs/all_pa.nit_model_significant.csv")
colnames(path.nit_sig)[1] <- "Environmental_condition"
path.nit_sig$microbial_group <- "Pathogenic fungi"
path.nitR2 <- path.nit_sig[nrow(path.nit_sig),2]
path.nit_sig <- subset(path.nit_sig, path.nit_sig$R2_MicOnly >= path.nitR2)

copio.nit_sig <- read.csv("Figures/Figures_2a_3a/GLM_loop_outputs/copiot.nit_model_significant.csv")
colnames(copio.nit_sig)[1] <- "Environmental_condition"
copio.nit_sig$microbial_group <- "Copiotrophic bacteria"
copio.nitR2 <- copio.nit_sig[nrow(copio.nit_sig),2]
copio.nit_sig <- subset(copio.nit_sig, copio.nit_sig$R2_MicOnly >= copio.nitR2)

therm.nit_sig <- read.csv("Figures/Figures_2a_3a/GLM_loop_outputs/thermo.nit_model_significant.csv")
colnames(therm.nit_sig)[1] <- "Environmental_condition"
therm.nit_sig$microbial_group <- "Thermoleophilia"
therm.nitR2 <- therm.nit_sig[nrow(therm.nit_sig),2]
therm.nit_sig <- subset(therm.nit_sig, therm.nit_sig$R2_MicOnly >= therm.nitR2)

planc.nit_sig <- read.csv("Figures/Figures_2a_3a/GLM_loop_outputs/planct.nit_model_significant.csv")
colnames(planc.nit_sig)[1] <- "Environmental_condition"
planc.nit_sig$microbial_group <- "Planctomycetes"
planc.nitR2 <- planc.nit_sig[nrow(planc.nit_sig),2]
planc.nit_sig <- subset(planc.nit_sig, planc.nit_sig$R2_MicOnly >= planc.nitR2)

gem.nit_sig <- read.csv("Figures/Figures_2a_3a/GLM_loop_outputs/gemmat.nit_model_significant.csv")
colnames(gem.nit_sig)[1] <- "Environmental_condition"
gem.nit_sig$microbial_group <- "Gemmatimonadetes"
gem.nitR2 <- gem.nit_sig[nrow(gem.nit_sig),2]
gem.nit_sig <- subset(gem.nit_sig, gem.nit_sig$R2_MicOnly >= gem.nitR2)

poly.nit_sig <- read.csv("Figures/Figures_2a_3a/GLM_loop_outputs/polyan.nit_model_significant.csv")
colnames(poly.nit_sig)[1] <- "Environmental_condition"
poly.nit_sig$microbial_group <- "Polyangia"
poly.nitR2 <- poly.nit_sig[nrow(poly.nit_sig),2]
poly.nit_sig <- subset(poly.nit_sig, poly.nit_sig$R2_MicOnly >= poly.nitR2)

#remove relationships driven by 3 or fewer points - see SCRIPT NAME for the code used to determine this
therm.nit_sig <- subset(therm.nit_sig, ! therm.nit_sig$Environmental_condition %in% c("moisture_levels_Wet (>0.5)"))
planc.nit_sig <- subset(planc.nit_sig, ! planc.nit_sig$Environmental_condition %in% c("pH_levels_basic (>8)"))

# combine dataframes
nitrif <- rbind(poly.nit_sig, gem.nit_sig, planc.nit_sig, therm.nit_sig, copio.nit_sig, path.nit_sig)
nitrif <- subset(nitrif, ! nitrif$Environmental_condition %in% c("forests_Forest")) # remove duplicate forest category

### Make plot ###

# convert R2 to % variance explained
nitrif$perc_variance <- nitrif$R2_MicOnly*100
# sort by overall percent variance explained
nitrif.sort <- subset(nitrif, ! nitrif$Environmental_condition == "whole_data")
nitrif.sort <- nitrif.sort %>% arrange(desc(perc_variance))
nit.ord <- rev(unique(nitrif.sort$Environmental_condition))
nit.ord <- c("whole_data", nit.ord)

mic.nit.ord <- c("Pathogenic fungi", "Copiotrophic bacteria", "Planctomycetes", "Gemmatimonadetes", "Thermoleophilia", "Polyangia")

ggplot(nitrif, aes(x = perc_variance, y = factor(Environmental_condition, nit.ord), color = factor(microbial_group, mic.nit.ord))) +
  geom_point(size = 4) +
  scale_color_manual(values = c("gold2", "orchid", "#ff5724", "#2B35AF", "dodgerblue", "#ADE8F4")) +
  scale_x_continuous(#limits = c(10,40),
    breaks = c(0,5,10,15,20,25,30,35,40),
    name = "% variation explained in net nitrification rates",
  ) +
  labs(y = "Environmental condition", title = "Net Nitrification ~ Microbial group") +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    axis.title.x.bottom = element_text(color = "black", size=12)
  )

