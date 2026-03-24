# This is the code to run Spearman correlations between soil, microbial, climate, and vegetation variables
# Create Figure 1c and Supplementary Fig. 4a
#############################################################################################################################

library(tidyverse)
library(DescTools)
library(Hmisc)
library(corrplot)
library(ggplot2)
library(reshape2)

setwd("NEON_Mic_Ncycling/")

fulldat <- read.csv("Dataframes/NEON_NcycGuild_full_data_19Nov25.csv", row.names=1)

######################## Run correlations ########################

corrvars_sub_list <- c("NetAmmonificationPerGramPerDay", "netNitugPerGramPerDay", "soilMoisture", "CNratio","relEM_orig", "MAP",
                       "MAT",  "soilTemp", "soilInWaterpH", "soilInorganicNugPerGram", "diurnal_range",
                       "ectomycorrhizal", "saccharomycetes", "acidobacteriae", "bacteroidia", "saprotroph",  "planctomycetes", "polyangia", "copiotroph", "oligotroph",
                       "all_path", "thermoleophilia", "gemmatimonadetes", "nitrification")
corrvars_sub <- fulldat[corrvars_sub_list]


cor_value <- rcorr(as.matrix(corrvars_sub), type = "spearman")$r # the correlation value
p_value <- signif(rcorr(as.matrix(corrvars_sub), type = "spearman")$P) # the P value for each correlation
n_value <- rcorr(as.matrix(corrvars_sub), type = "spearman")$n # the number of samples for each correlation

######################## Correlation plots ########################

# Function to keep only the upper triangle of a matrix
get_upper_tri <- function(m) {
  m[lower.tri(m)] <- NA
  return(m)
}

# Set lower triangle to NA for correlation and p-value matrices
cor_upper <- get_upper_tri(cor_value)
p_upper <- get_upper_tri(p_value)

# Melt matrices to long format, removing NA values (i.e., keep only upper triangle)
cor_melt <- melt(cor_upper, varnames = c("Var1", "Var2"), value.name = "cor", na.rm = TRUE)
p_melt <- melt(p_upper, varnames = c("Var1", "Var2"), value.name = "p", na.rm = TRUE)
# generate stars to indicate significance
p_melt$P_star <- " "
for(i in 1:nrow(p_melt)){
  val <- p_melt$p[i]
  if(val < 0.00046){ # Bonferroni corrected P-value
    p_melt$P_star[i] <- "*"
  } else if(val < 0.05){
    p_melt$P_star[i] <- "^"
  }
}

# Merge correlation and p values
data_plot <- merge(cor_melt, p_melt, by = c("Var1", "Var2"))

# Create labels only for significant correlations
data_plot$label <- ifelse(data_plot$p < 0.00046, sprintf("%.2f", data_plot$cor), "")


#### Plot ammonification & nitrification vs environmental variables ####
# FIGURE 1c

AN_data_plot <- subset(data_plot, data_plot$Var1 %like% c("NetAmmonificationPerGramPerDay","netNitugPerGramPerDay"))
AN_data_plot <- AN_data_plot[c(1:10,12:45),] # remove the ammonification ~ nitrification row

# generate stars to indicate significance
AN_data_plot$P_starAN <- " "
for(i in 1:nrow(AN_data_plot)){
  val <- AN_data_plot$p[i]
  if(val < 0.0012){ # Bonferroni corrected P-value
    AN_data_plot$P_starAN[i] <- "*"
  } else if(val < 0.05){
    AN_data_plot$P_starAN[i] <- "^"
  }
}

AN.ord <- c("thermoleophilia","all_path","soilInWaterpH","soilInorganicNugPerGram","MAT",                    
            "gemmatimonadetes","soilTemp","copiotroph","nitrification","polyangia","planctomycetes", "diurnal_range",
            "oligotroph", "saprotroph", "CNratio",
            "relEM_orig","MAP","soilMoisture","ectomycorrhizal","saccharomycetes", "bacteroidia","acidobacteriae")

ggplot(AN_data_plot, aes(x = Var1, y = factor(Var2, AN.ord), fill = cor)) +
  geom_tile(color = "white") +
  geom_text(aes(label = P_starAN), size = 6, color = "black") +
  scale_fill_gradient2(low = "#0055b3", mid = "#f5f5f5", high = "darkgreen",
                       midpoint = 0, limit = c(-0.45, 0.4),
                       name = "Correlation") +
  scale_x_discrete(position = "top") +  # Move x-axis text to top
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, vjust = 0, hjust = 0),
        axis.text.y = element_text(size = 12),
        panel.grid = element_blank()) +
  labs(y="", x = "")
coord_fixed()


#### Plot only microbes vs environment ####
# SUPPLEMENTARY FIGURE 4

mic.list <- c("ectomycorrhizal", "saccharomycetes", "acidobacteriae", "bacteroidia", "saprotroph", "oligotroph",
              "all_path", "thermoleophilia", "gemmatimonadetes", "planctomycetes", "polyangia", "copiotroph")
env.list <- c("soilInorganicNugPerGram", "soilMoisture", "MAP",
              "MAT", "diurnal_range",  "soilTemp", "soilInWaterpH", "CNratio", "relEM_orig")

data_plot_sub <- subset(data_plot, data_plot$Var2 %like% mic.list & data_plot$Var1 %like% env.list)

ggplot(data_plot_sub, aes(x = Var1, y = Var2, fill = cor)) +
  geom_tile(color = "white") +
  geom_text(aes(label = P_star), size = 4, color = "black") +
  scale_fill_gradient2(low = "#8c510a", mid = "#f5f5f5", high = "#01665e",
                       midpoint = 0, limit = c(-0.9, 0.9),
                       name = "Correlation") +
  scale_x_discrete(position = "top") +  # Move x-axis text to top
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, vjust = 0, hjust = 0),
        axis.text.y = element_text(size = 12),
        panel.grid = element_blank()) +
  labs(y="", x = "")
coord_fixed()

