# This is the code to identify when relationships are driven by three or fewer outlier points
# Examining individual relationships between a microbial group and N cycling under environmental conditions
#############################################################################################################################

setwd("NEON_Mic_Ncycling/")

fulldat <- read.csv("Dataframes/NEON_NcycGuild_full_data_19Nov25.csv", row.names=1)

###########################

### create data subsets
# ecosystems
wetlands <- subset(fulldat, fulldat$ecosystem_type == "Wetlands")
forests <- subset(fulldat, fulldat$ecosystem_type == "Forests")
shrub <- subset(fulldat, fulldat$ecosystem_type == "Shrublands")
nonforest.shr <- subset(fulldat, fulldat$forests_shrubs == "Non-forest/shrub")
forest.shr <- subset(fulldat, fulldat$forests_shrubs == "Forest/Shrub")
nonforest <- subset(fulldat, fulldat$forests == "Non-forest")
herb <- subset(fulldat, fulldat$ecosystem_type == "Herbaceous")
evgr <- subset(fulldat, fulldat$deciduous == "Evergreen")
# NLCD class
woodwet <- subset(fulldat, fulldat$nlcdClass == "woodyWetlands")
evgr.for <- subset(fulldat, fulldat$nlcdClass == "evergreenForest")
pasture <- subset(fulldat, fulldat$nlcdClass == "pastureHay")
mix <- subset(fulldat, fulldat$nlcdClass == "mixedForest")
# climate
dry_MAP <- subset(fulldat, fulldat$MAP_levels == "MAP <800mm")
midMAP <- subset(fulldat, fulldat$MAP_levels == "MAP 800-1100mm")
hi_MAP <- subset(fulldat, fulldat$MAP_levels == "MAP >1100mm")
midMAT <- subset(fulldat, fulldat$MAT_levels == "MAT 10-18C")
hiMAT <- subset(fulldat, fulldat$MAT_levels == "MAT >18C")
midMAT <- subset(fulldat, fulldat$MAT_levels == "MAT 10-18C")
loMAT <- subset(fulldat, fulldat$MAT_levels == "MAT <10C")
loDR <- subset(fulldat, fulldat$diurnalRange_levels == "Di_range <12C")
midDR <- subset(fulldat, fulldat$diurnalRange_levels == "Di_range 12-14C")
hiDR <- subset(fulldat, fulldat$diurnalRange_levels == "Di_range >14C")
# ECM basal area
hiECM <- subset(fulldat, fulldat$ECMbasal_levels == "ECM-dominated (90-100%)")
midECM <- subset(fulldat, fulldat$ECMbasal_levels == "Intermediate ECM dominance (50-90%)")
loECM <- subset(fulldat, fulldat$ECMbasal_levels == "Non-ECM dominated (0-50%)")
# Soil
hiN <- subset(fulldat, fulldat$inorgN_levels == ">5")
midN <- subset(fulldat, fulldat$inorgN_levels == "2-5")
loN <- subset(fulldat, fulldat$inorgN_levels == "<2")
drysoil <- subset(fulldat, fulldat$moisture_levels == "Dry (<0.3)")
hotsoil <- subset(fulldat, fulldat$soiltemp_levels == "Hot (>20C)")
coldsoil <- subset(fulldat, fulldat$soiltemp_levels == "Cold (<10C)")
wetsoil <- subset(fulldat, fulldat$moisture_levels == "Wet (>0.5)")
midmoist <- subset(fulldat, fulldat$moisture_levels == "Intermediate (0.3-0.5)")
basic <- subset(fulldat, fulldat$pH_levels == "basic (>8)")
neutral <- subset(fulldat, fulldat$pH_levels == "neutral (5-8)")
hiCN <- subset(fulldat, fulldat$CN_levels == ">20")
# Season
wint.spr <- subset(fulldat, fulldat$sampleTiming == "winterSpringTransition")
fall.wint <- subset(fulldat, fulldat$sampleTiming == "fallWinterTransition")
green <- subset(fulldat, fulldat$sampleTiming == "peakGreenness")
drywet <- subset(fulldat, fulldat$sampleTiming == "dryWetTransition")

############################ NET AMMONIFICATION ###################################################

dataframe <- green # change this to your dataframe of interest

# ectomycorrhizae
p <- ggplot(dataframe, aes(x = ectomycorrhizal, y = (NetAmmonificationPerGramPerDay+10))) +
  geom_point(alpha=0.5) +
  geom_smooth(method = "glm", formula = y ~ x,
              method.args = list(family = stats::Gamma(link = 'log')),
              color = "black") +
  theme(legend.position="none", panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"), axis.text=element_text(size=18))
p 

# acidobacteriae
p <- ggplot(dataframe, aes(x = acidobacteriae, y = (NetAmmonificationPerGramPerDay+10))) +
  geom_point(alpha=0.5) +
  geom_smooth(method = "glm", formula = y ~ x,
              method.args = list(family = stats::Gamma(link = 'log')),
              color = "black") +
  theme(legend.position="none", panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"), axis.text=element_text(size=18))
p 

# bacteroidia
p <- ggplot(dataframe, aes(x = bacteroidia, y = (NetAmmonificationPerGramPerDay+10))) +
  geom_point(alpha=0.5) +
  geom_smooth(method = "glm", formula = y ~ x,
              method.args = list(family = stats::Gamma(link = 'log')),
              color = "black") +
  theme(legend.position="none", panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"), axis.text=element_text(size=18))
p 

# saccharomycetes
p <- ggplot(dataframe, aes(x = saccharomycetes, y = (NetAmmonificationPerGramPerDay+10))) +
  geom_point(alpha=0.5) +
  geom_smooth(method = "glm", formula = y ~ x,
              method.args = list(family = stats::Gamma(link = 'log')),
              color = "black") +
  theme(legend.position="none", panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"), axis.text=element_text(size=18))
p 

#### BELOW ARE RELATIONSHIPS THAT WERE REMOVED DUE TO OUTLIERS 

p <- ggplot(hotsoil, aes(x = saccharomycetes, y = (NetAmmonificationPerGramPerDay+10))) +
  geom_point(alpha=0.5) +
  geom_smooth(method = "glm", formula = y ~ x,
              method.args = list(family = stats::Gamma(link = 'log')),
              color = "black") +
  theme(legend.position="none", panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"), axis.text=element_text(size=18))
p 
# remove the outlier and re-run statistics
hotsoil2 <- subset(hotsoil, (hotsoil$NetAmmonificationPerGramPerDay+10) < 13)
glm1 <- glm((NetAmmonificationPerGramPerDay+10) ~ saccharomycetes + lat + lon, family = Gamma(link="log"), data=hotsoil2)
summary(glm1)
anova(glm1, ddf = "Satterthwaite")
1 - (glm1$deviance / glm1$null.deviance) #R2
# DOES NOT MEET CRITERIA - REMOVE

p <- ggplot(evgr, aes(x = saccharomycetes, y = (NetAmmonificationPerGramPerDay+10))) +
  geom_point(alpha=0.5) +
  geom_smooth(method = "glm", formula = y ~ x,
              method.args = list(family = stats::Gamma(link = 'log')),
              color = "black") +
  theme(legend.position="none", panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"), axis.text=element_text(size=18))
p 
# remove the outlier and re-run statistics
evgr2 <- subset(evgr, evgr$saccharomycetes < 0.05)
glm1 <- glm((NetAmmonificationPerGramPerDay+10) ~ saccharomycetes + lat + lon, family = Gamma(link="log"), data=evgr2)
summary(glm1)
anova(glm1, ddf = "Satterthwaite")
1 - (glm1$deviance / glm1$null.deviance) #R2
# DOES NOT MEET CRITERIA - REMOVE

p <- ggplot(neutral, aes(x = saccharomycetes, y = (NetAmmonificationPerGramPerDay+10))) +
  geom_point(alpha=0.5) +
  geom_smooth(method = "glm", formula = y ~ x,
              method.args = list(family = stats::Gamma(link = 'log')),
              color = "black") +
  theme(legend.position="none", panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"), axis.text=element_text(size=18))
p 
# remove the outlier and re-run statistics
neutral2 <- subset(neutral, neutral$saccharomycetes < 0.06)
glm1 <- glm((NetAmmonificationPerGramPerDay+10) ~ saccharomycetes + lat + lon, family = Gamma(link="log"), data=neutral2)
summary(glm1)
anova(glm1, ddf = "Satterthwaite")
1 - (glm1$deviance / glm1$null.deviance) #R2
# DOES NOT MEET CRITERIA - REMOVE

p <- ggplot(loN, aes(x = saccharomycetes, y = (NetAmmonificationPerGramPerDay+10))) +
  geom_point(alpha=0.5) +
  geom_smooth(method = "glm", formula = y ~ x,
              method.args = list(family = stats::Gamma(link = 'log')),
              color = "black") +
  theme(legend.position="none", panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"), axis.text=element_text(size=18))
p
# remove the outlier and re-run statistics
loN2 <- subset(loN, (loN$NetAmmonificationPerGramPerDay+10) < 13)
glm1 <- glm((NetAmmonificationPerGramPerDay+10) ~ saccharomycetes + lat + lon, family = Gamma(link="log"), data=loN2)
summary(glm1)
anova(glm1, ddf = "Satterthwaite")
1 - (glm1$deviance / glm1$null.deviance) #R2
# DOES NOT MEET CRITERIA - REMOVE


############################ NET NITRIFICATION ###################################################

dataframe <- hiN # change this to your dataframe of interest

# pathogenic fungi
p <- ggplot(dataframe, aes(x = all_path, y = (netNitugPerGramPerDay+12))) +
  geom_point(alpha=0.5) +
  geom_smooth(method = "glm", formula = y ~ x,
              method.args = list(family = stats::Gamma(link = 'log')),
              color = "black") +
  theme(legend.position="none", panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"), axis.text=element_text(size=18))
p

# copiotrophic bacteria
p <- ggplot(dataframe, aes(x = copiotroph, y = (netNitugPerGramPerDay+12))) +
  geom_point(alpha=0.5) +
  geom_smooth(method = "glm", formula = y ~ x,
              method.args = list(family = stats::Gamma(link = 'log')),
              color = "black") +
  theme(legend.position="none", panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"), axis.text=element_text(size=18))
p

# thermoleophilia
p <- ggplot(dataframe, aes(x = thermoleophilia, y = (netNitugPerGramPerDay+12))) +
  geom_point(alpha=0.5) +
  geom_smooth(method = "glm", formula = y ~ x,
              method.args = list(family = stats::Gamma(link = 'log')),
              color = "black") +
  theme(legend.position="none", panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"), axis.text=element_text(size=18))
p 

# planctomycetia
p <- ggplot(dataframe, aes(x = planctomycetes, y = (netNitugPerGramPerDay+12))) +
  geom_point(alpha=0.5) +
  geom_smooth(method = "glm", formula = y ~ x,
              method.args = list(family = stats::Gamma(link = 'log')),
              color = "black") +
  theme(legend.position="none", panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"), axis.text=element_text(size=18))
p

# gemmatimonadetes
p <- ggplot(dataframe, aes(x = gemmatimonadetes, y = (netNitugPerGramPerDay+12))) +
  geom_point(alpha=0.5) +
  geom_smooth(method = "glm", formula = y ~ x,
              method.args = list(family = stats::Gamma(link = 'log')),
              color = "black") +
  theme(legend.position="none", panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"), axis.text=element_text(size=18))
p

# polyangia
p <- ggplot(dataframe, aes(x = polyangia, y = (netNitugPerGramPerDay+12))) +
  geom_point(alpha=0.5) +
  geom_smooth(method = "glm", formula = y ~ x,
              method.args = list(family = stats::Gamma(link = 'log')),
              color = "black") +
  theme(legend.position="none", panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"), axis.text=element_text(size=18))
p


#### BELOW ARE RELATIONSHIPS THAT WERE REMOVED DUE TO OUTLIERS 

p <- ggplot(wetsoil, aes(x = thermoleophilia, y = (netNitugPerGramPerDay+12))) +
  geom_point(alpha=0.5) +
  geom_smooth(method = "glm", formula = y ~ x,
              method.args = list(family = stats::Gamma(link = 'log')),
              color = "black") +
  theme(legend.position="none", panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"), axis.text=element_text(size=18))
p
# remove the outlier and re-run statistics
wetsoil2 <- subset(wetsoil, (wetsoil$netNitugPerGramPerDay+12) < 17)
glm1 <- glm((netNitugPerGramPerDay+12) ~ thermoleophilia + lat + lon, family = Gamma(link="log"), data=wetsoil2)
summary(glm1)
anova(glm1, ddf = "Satterthwaite")
# DOES NOT MEET CRITERIA - REMOVE!

p <- ggplot(basic, aes(x = planctomycetes, y = (netNitugPerGramPerDay+12))) +
  geom_point(alpha=0.5) +
  geom_smooth(method = "glm", formula = y ~ x,
              method.args = list(family = stats::Gamma(link = 'log')),
              color = "black") +
  theme(legend.position="none", panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"), axis.text=element_text(size=18))
p 
# remove the outlier and re-run statistics
basic2 <- subset(basic, (basic$netNitugPerGramPerDay+12) < 13)
glm1 <- glm((netNitugPerGramPerDay+12) ~ planctomycetes + lat + lon, family = Gamma(link="log"), data=basic2)
summary(glm1)
anova(glm1, ddf = "Satterthwaite")
1 - (glm1$deviance / glm1$null.deviance) #R2
# DOES NOT MEET CRITERIA - REMOVE!


