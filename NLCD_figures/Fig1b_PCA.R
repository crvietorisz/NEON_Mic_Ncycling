# This is the code to create Figure 1b - PCA of soil, climate, and vegetation variables
#############################################################################################################################

library(vegan)
library(ggplot2)

#### Dataset ####

setwd("NEON_Mic_Ncycling/")

# read in data
fulldat <- read.csv("Dataframes/NEON_NcycGuild_full_data_19Nov25.csv", row.names=1)
# subset for only the samples we are using
dat <- subset(fulldat, (! is.na(fulldat$ectomycorrhizal) | ! is.na(fulldat$copiotroph)) & ! is.na(fulldat$netNitugPerGramPerDay))

# split dataset into continuous vs categorical environmental variables
all.cols <- c("soilTemp", "soilMoisture","soilInWaterpH", "soilInorganicNugPerGram",
              "relEM_orig", "MAT", "MAP", "diurnal_range", "horizon","sampleTiming","forests","forests_shrubs","deciduous", "nlcdClass", "ecosystem_type", "siteID")
cont.cols <- c("soilTemp", "soilMoisture","soilInWaterpH", "soilInorganicNugPerGram",
            "relEM_orig", "MAT", "MAP", "diurnal_range") # had to remove CN ratio bc it is missing so many samples
mic.cols <- c( "ectomycorrhizal", "saccharomycetes", "acidobacteriae", "bacteroidia", "planctomycetes", "polyangia", "copiotroph",
               "all_path", "thermoleophilia", "gemmatimonadetes", "lat", "lon")
cat.cols <- c("horizon","sampleTiming","forests","forests_shrubs","deciduous", "nlcdClass", "ecosystem_type", "siteID", "inorgN_levels", "pH_levels", "moisture_levels", "soiltemp_levels", 
              "ECMbasal_levels", "MAT_levels", "MAP_levels")
cat.dat <- dat[cat.cols]

###################################################################
# Run PCA and plot 
###################################################################

####### Inputting all continuous variables ###########

# continuous environmental variables
cont.cols <- c("soilTemp", "soilMoisture","soilInWaterpH", "soilInorganicNugPerGram",
               "relEM_orig", "MAT", "MAP", "diurnal_range", "NetAmmonificationPerGramPerDay", "netNitugPerGramPerDay")
dat1 <- dat[cont.cols]
dat1 <- na.omit(dat1)

# Run PCA
pca1 <- princomp(dat1, cor = TRUE)

barplot(pca1$loadings[,1]) 
barplot(pca1$loadings[,2])

# extract scores and loadings
scores1 <- as.data.frame(pca1$scores)
loadings1 <- as.data.frame(pca1$loadings[,1:2]) # select PC1 & PC2
loadings1$varname <- rownames(loadings1)
# scale loadings for plotting
loadings1$PC1.scale <- loadings1$Comp.1 * 5
loadings1$PC2.scale <- loadings1$Comp.2 * 5
# add categorical variables for plotting ellipses
scores1 <- merge(scores1, cat.dat, by = 0)
# remove two outliers for plotting
scores1_plot <- subset(scores1, scores1$Comp.1 > -5)

#### ENVFIT 
# Fit environmental variables
mic.dat <- dat[mic.cols]
mic.dat_sub <- subset(mic.dat, rownames(mic.dat) %in% rownames(dat1))
env = envfit(pca1, mic.dat_sub, permutations = 999, na.rm = TRUE)
env

# Extract continuous variable vectors from envfit
vecs <- as.data.frame(scores(env, display = "vectors"))
vecs <- vecs * vegan::ordiArrowMul(env)  # scale arrows appropriately
vecs$Variable <- rownames(vecs)
# scale vectors to fit on NMDS
vecs$PC1.scale <- vecs$Comp.1 * 10
vecs$PC2.scale <- vecs$Comp.2 * 10

##### PLOT #####

# NLCD class
nlcd.ord <- c("mixedForest", "deciduousForest", "evergreenForest","shrubScrub","dwarfScrub","grasslandHerbaceous","pastureHay","sedgeHerbaceous","woodyWetlands","cultivatedCrops")
nlcd.col.ord <- c("darkgreen", "green3", "palegreen", "purple3", "mediumorchid2", "#dc6601", "orange", "#f5c77e", "dodgerblue2", "gray")
ggplot() +
  geom_point(data = scores1_plot, aes(x = Comp.1, y = Comp.2, color = factor(nlcdClass, nlcd.ord))) +
  #stat_ellipse(data = scores1, aes(x = Comp.1, y = Comp.2, color = nlcdClass), type = "norm", size = 1) +
  scale_color_manual(values=nlcd.col.ord)+
  geom_segment(
    data = loadings1,
    aes(x = 0, y = 0, xend = PC1.scale, yend = PC2.scale),
    arrow = arrow(length = unit(0.2, "cm")),
    color = "blue"
  ) +
  geom_segment(
    data = vecs,
    aes(x = 0, y = 0, xend = PC1.scale, yend = PC2.scale),
    arrow = arrow(length = unit(0.2, "cm")),
    color = "blue"
  ) +
  geom_text(
    data = loadings1,
    aes(x = PC1.scale, y = PC2.scale, label = varname),
    color = "black", vjust = 1.5
  ) +
  geom_text(
    data = vecs,
    aes(x = PC1.scale, y = PC2.scale, label = Variable),
    color = "black", vjust = 1.5
  ) +
  xlab("PC1") + ylab("PC2") +
  theme_minimal() +
  theme(panel.background = element_rect(fill = "white", colour = "white"), plot.background = element_rect(fill = "white", colour = "white"))

