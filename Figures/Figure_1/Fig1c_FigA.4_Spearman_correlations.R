# This is the code to run Spearman correlations between soil, microbial, climate, and vegetation variables
# Create Figure 1c and Supplementary Fig. 4a
#############################################################################################################################

library(tidyverse)
library(DescTools)
library(Hmisc)
library(corrplot)
library(ggplot2)
library(reshape2)

fulldat <- read.csv("NEON_NcycGuildTaxa_full_data_CLR_25Oct26.csv", row.names=1)

######################## Run correlations ########################

corrvars_sub_list <- c("NetAmmonificationPerGramPerDay", "netNitugPerGramPerDay", "soilMoisture", "CNratio","relEM_orig", "MAP",
                        "MAT",  "soilTemp", "soilInWaterpH", "soilInorganicNugPerGram", "diurnal_range",
                        "saprotroph_CLRmean", "oligotroph_CLRmean", "ectomycorrhizal_CLRmean", "copiotroph_CLRmean",
                        "tremellomycetes_CLRmean", "saccharomycetes_CLRmean",
                        "acidobacteriae_CLRmean", "endogonomycetes_CLRmean", 
                        "plant_pathogen_CLRmean", "animal_pathogen_CLRmean", "nitrification_CLRmean",
                        "denitrification_CLRmean", "vicinamibacteria_CLRmean", "bacilli_CLRmean", "nitrospiria_CLRmean",
                        "acidimicrobiia_CLRmean",  "kd4.96_CLRmean")

corrvars_sub <- fulldat[corrvars_sub_list]


cor_value <- rcorr(as.matrix(corrvars_sub), type = "spearman")$r # the correlation value
p_value <- signif(rcorr(as.matrix(corrvars_sub), type = "spearman")$P) # the P value for each correlation
n_value <- rcorr(as.matrix(corrvars_sub), type = "spearman")$n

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

# Merge correlation and p values
data_plot <- merge(cor_melt, p_melt, by = c("Var1", "Var2"))


#### Plot - Ammonification and Nitrification ####

AN_data_plot <- subset(data_plot, data_plot$Var1 %like% c("NetAmmonificationPerGramPerDay","netNitugPerGramPerDay"))
AN_data_plot <- subset(AN_data_plot, ! (AN_data_plot$Var1 == "NetAmmonificationPerGramPerDay" & AN_data_plot$Var2 == "netNitugPerGramPerDay"))

# get order
ord_df1 <- subset(AN_data_plot, AN_data_plot$Var1 == "NetAmmonificationPerGramPerDay")
ord_df1 <- ord_df1 %>% 
  filter(cor > 0) %>%
  arrange(desc(cor))
ord_df2 <- subset(AN_data_plot, AN_data_plot$Var1 == "netNitugPerGramPerDay")
ord_df2 <- ord_df2 %>% 
  filter(cor > 0) %>%
  arrange(cor)

AN.ord <- rev(unique(c(as.character(ord_df1$Var2),
                     "CNratio",
                     as.character(ord_df2$Var2))))

ggplot(AN_data_plot, aes(x = Var1, y = factor(Var2, AN.ord), fill = cor)) +
  geom_tile(color = "white") +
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

mic.list <- c("oligotroph_CLRmean", "saprotroph_CLRmean", "ectomycorrhizal_CLRmean",
              "tremellomycetes_CLRmean", "saccharomycetes_CLRmean",
              "endogonomycetes_CLRmean", "acidobacteriae_CLRmean", "denitrification_CLRmean", "copiotroph_CLRmean",
              "plant_pathogen_CLRmean", "animal_pathogen_CLRmean", "nitrification_CLRmean",
               "vicinamibacteria_CLRmean", "bacilli_CLRmean", "nitrospiria_CLRmean",
              "acidimicrobiia_CLRmean",  "kd4.96_CLRmean")
env.list <- c("soilInorganicNugPerGram", "soilMoisture", "MAP",
              "MAT", "diurnal_range",  "soilTemp", "soilInWaterpH", "CNratio", "relEM_orig")

data_plot_sub <- subset(data_plot, data_plot$Var2 %like% mic.list & data_plot$Var1 %like% env.list)

ggplot(data_plot_sub, aes(x = Var1, y = factor(Var2, mic.list), fill = cor)) +
  geom_tile(color = "white") +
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

