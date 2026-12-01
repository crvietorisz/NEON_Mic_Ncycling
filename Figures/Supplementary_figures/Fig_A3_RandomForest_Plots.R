# This is the code to create Fig. A.3
#############################################################################################################################


data_colors <- c("orange2", "gold", "seagreen", "turquoise3", "dodgerblue3", "mediumpurple", "orchid3", "sienna")

##################################################################################################
# PLOT
##################################################################################################

imp <- read.csv("RF_full_data_ASV_importance_copiotroph.csv") # change to guild or class of interest
imp$ASV <- gsub("ASV", "ESV", imp.copio$ASV)

# keep ASVs with high % increase in MSE
plot.dat <- imp %>%
  filter(per_inc_mse > 7) %>%
  mutate(family  = ifelse(is.na(family)  | family  == "", "unclassified", family),
         class  = ifelse(is.na(class)  | family  == "", "unclassified", class),
         label   = paste(genus, ASV))

n_fam   <- length(unique(plot.dat$class))
fam_col <- if (n_fam <= length(data_colors)) data_colors[seq_len(n_fam)] else colorRampPalette(data_colors)(n_fam)

ggplot(plot.dat, aes(y = per_inc_mse, x = reorder(label, per_inc_mse), color = class)) +
  geom_point(size = 5, alpha = 0.9) +
  scale_color_manual(values = fam_col) +
  coord_flip() +
  labs(x = NULL,
       y = "% Increase in MSE (full-data model)") +
  theme_classic() +
  theme(panel.grid.major = element_blank(),
        legend.position = "right")  

