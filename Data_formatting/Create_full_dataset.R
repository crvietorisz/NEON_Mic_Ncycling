# This is the code to compile NEON soil, vegetation, and microbial datasets into one full dataframe
#############################################################################################################################

library(tidyverse)
library(DescTools)
library(devtools) 
library(neonNTrans)  

###################### SOIL DATA ############################################################## 

# Read in soil data from individual cores
soilData_all <- readRDS("neon_soil_data_2023.rds")

# to look at the variable descriptions
soilData_all$variables_10086

# select out datasets for moisture, chemistry, pH, and core information
mois <- soilData_all$sls_soilMoisture %>% select(-uid)
chem <- soilData_all$sls_soilChemistry %>% select(-uid) %>% 
  filter(!grepl("dryingProtocolError",dataQF)) 
ph <- soilData_all$sls_soilpH %>% select(-uid)
core <- soilData_all$sls_soilCoreCollection %>% 
  select(sampleID, domainID,  siteID, geneticSampleID, plotID, 
         nlcdClass, horizon, sampleBottomDepth,sampleTopDepth,
         litterDepth, standingWaterDepth, soilTemp, sampleTiming, elevation, collectDate) %>%
  mutate(# Add "year" column for merging with plant composition
         year = substr(collectDate, 1, 4)) %>%
  distinct(.keep_all = T)

# merge all datasets together
mois_df <- merge(core, mois, by= c("siteID","plotID","domainID","sampleID","horizon"))
ph_df <- merge(core, ph, by= c("siteID","plotID","domainID","sampleID","horizon"))
chem_df <- merge(core, chem, by= c("siteID","plotID","domainID","sampleID"))
soilCores <- Reduce(function(x, y) merge(x, y, all=TRUE), list(mois_df,ph_df,chem_df))

# Add in N transformation rates
# https://github.com/NEONScience/NEON-Nitrogen-Transformations/blob/master/neonNTrans/README.md
N_trans_rates <- readRDS("N_trans_rates.rds") %>% 
  select(sampleID, soilAmmoniumNugPerGram,  soilNitrateNitriteNugPerGram, 
         soilInorganicNugPerGram, netNminugPerGramPerDay, netNitugPerGramPerDay)

soilCores <- left_join(soilCores, N_trans_rates, relationship = "many-to-many")
#soilCores <- left_join(soilCores, N_trans_conserv_df, relationship = "many-to-many")

# Keep only columns we are interested in
soilCores_Full <- soilCores # keep full data
soilCores <- soilCores_Full[c(1:5,7:17,20,30,38,58:60,73:77)]

# Drop pre-2015 data (because NEON changed their protocols in 2015)
soilCores <- soilCores %>%
  filter(!year %like% "2013" & !year %like% "2014" & !year %like% "2015")

# calculate net ammonification
soilCores$NetAmmonificationPerGramPerDay <- soilCores$netNminugPerGramPerDay - soilCores$netNitugPerGramPerDay

# get latitude and longitude of each plot
core_info <- soilData_all$sls_soilCoreCollection
plot_location <- core_info[c("plotID", "decimalLatitude", "decimalLongitude")]
write.csv(plot_location, "plot_coordinates.csv")

###################### CLIMATE DATA ############################################################## 

climdat <- read.csv("NEON_WorldClim_data.csv", row.names=1)

###################### PLANT DATA ############################################################## 

## Read in data ##

# Plant composition
plant <- readRDS("annual_plant_data.rds")
# Basal areas and % EM trees - code for calculating % EM trees here: https://github.com/zoey-rw/microbialForecasts/blob/master/data_construction/covariate_prep/plant_cover/clean_relEM.r
relEM <- readRDS("mean_relEM_data.rds")

# keep only columns we are interested in
basal <- relEM[c(2:4,13)]
plantcomp <- plant[c(1,3:4, 13:15)]
colnames(plantcomp)[2:3] <- c("year_date_plantComp", "year_plantComp")

# Merge in relative ecto trees by plotID
env.data = left_join(soilCores, basal) %>% distinct(.keep_all = T)
# Merge in plant diversity by plotID and year
env.data = left_join(env.data, plantcomp) %>% 
  distinct(.keep_all = T)

env.data <- merge(soilCores, plant, by = "sampleID", all.x=TRUE, all.y=TRUE)

###################### MICROBIAL DATA ############################################################## 

abundance_ITS = readRDS("groupAbundances_ITS_2023.rds")
abundance_16S = readRDS("groupAbundances_16S_2023.rds")

#### Pull out functional guild abundances

# get each df out of the abundance_ITS or 16S lists
# ITS
EMF <- abundance_ITS$ectomycorrhizal
SAP <- abundance_ITS$saprotroph
plantpath <- abundance_ITS$plant_pathogen
anpath <- abundance_ITS$animal_pathogen
funclass <- abundance_ITS$class_fun
fungen <- abundance_ITS$genus_fun
# 16S
copios <- abundance_16S$copiotroph
oligos <- abundance_16S$oligotroph
nitrifs <- abundance_16S$nitrification
bacclass <- abundance_16S$class_bac

# Select out just sampleID and relative abundance columns
df_list <- list(EMF, SAP, plantpath, anpath, copios, oligos, nitrifs, bacclass, funclass, fungen)

# format sampleIDs
df_list_edit <- lapply(df_list, function(df) {
  df$sampleID <- str_replace(df$sampleID, "-GEN.*$", "")
  return(df)
})
bacclass$sampleID <- str_replace(bacclass$sampleID, "-GEN.*$", "")
funclass$sampleID <- str_replace(funclass$sampleID, "-GEN.*$", "")
fungen$sampleID <- str_replace(fungen$sampleID, "-GEN.*$", "")

df_list_guild <- df_list_edit[1:9]
# Select the 4th (sampleID) and 7th (rel abundances) columns from each guild dataframe
selected_dfs <- lapply(df_list_guild, function(df) {
  df[, c(4, 7)]
})

# select out sampleID and microbial classes/genera
bacclass.less <- bacclass[c(4,7:26)]
funclass.less <- funclass[c(4,7:26)]
fungen.less <- fungen[c(4, 7:26)]

all_microbe <- append(selected_dfs, list(bacclass.less, funclass.less, fungen.less))

# merge them all into one dataframe
guilds <- all_microbe %>%
  reduce(full_join, by = "sampleID") %>%
  filter(!is.na(sampleID)) %>%
  distinct(sampleID, .keep_all = TRUE)

# calculate all pathogen abundance
guilds$all_path <- guilds$animal_pathogen + guilds$plant_pathogen

# Add in EMF exploration types
expl <- read.csv("NEON_EMFexplorationTypes_bySample.csv", row.names=1)
colnames(expl)[1] <- "sampleID"
expl$sampleID <- gsub("-GEN-DNA1", "", expl$sampleID)

guilds <- merge(guilds, expl, by = "sampleID", all.x=TRUE)

# check missing data 
na_its_only <- sum(is.na(guilds$ectomycorrhizal) & !is.na(guilds$copiotroph)) #how many samples have ITS data but not 16S data
na_its_only
na_16s_only <- sum(!is.na(guilds$ectomycorrhizal) & is.na(guilds$copiotroph)) #how many samples have 16S data but not ITS data
na_16s_only


###################### CREATE FULL DATAFRAME ############################################################## 

# Join soil, plant, climate, and microbial data
env.data.full = left_join(env.data, climdat) %>%
  distinct(sampleID, .keep_all = TRUE)
env.data.full = left_join(env.data.full, guilds) %>%
  distinct(sampleID, .keep_all = TRUE)

### sample sizes ###

# How many samples have ITS and N cycling data?
NcycITS <- env.data.full[!is.na(env.data.full$netNminugPerGramPerDay) & !is.na(env.data.full$ectomycorrhizal), ]
dim(NcycITS)
# 927 samples

# How many samples have 16S and N cycling data?
Ncyc16S <- env.data.full[!is.na(env.data.full$netNminugPerGramPerDay) & !is.na(env.data.full$copiotroph), ]
dim(Ncyc16S)
# 805 samples


###################### CATEGORIZE SAMPLES BY ENVIRONMENTAL FACTORS ############################################################## 

fulldat <- read.csv("NEON_NcycGuild_full_data_19Nov25", row.names=1)

fulldat <- env.data.full

# look at environmental variable distributions
hist(fulldat$soilTemp)
hist(fulldat$soilMoisture, breaks = 50)
hist(fulldat$soilInWaterpH)
hist(fulldat$CNratio)
hist(fulldat$soilInorganicNugPerGram, breaks = 500, )
hist(fulldat$basal_ECM, breaks = 200, xlim = c(0, 30000))
hist(fulldat$relEM_orig)
hist(fulldat$MAT)
hist(fulldat$MAP)
hist(fulldat$diurnal_range)
hist(fulldat$temp_ann_range)

##### categorize data in groups ######
fulldat$forests <- ifelse(fulldat$nlcdClass %in% c("evergreenForest", "deciduousForest", "mixedForest"), "Forest", "Non-forest")
fulldat$forests_shrubs <- ifelse(fulldat$nlcdClass %in% c("evergreenForest", "deciduousForest", "mixedForest", "shrubScrub", "woodyWetlands", "dwarfScrub"), "Forest/Shrub", "Non-forest/shrub")
fulldat$deciduous <- ifelse(fulldat$nlcdClass %in% c("deciduousForest"), "Deciduous", "Evergreen")
fulldat <- fulldat %>%
  mutate(ecosystem_type = case_when(
    nlcdClass %in% c("evergreenForest", "deciduousForest", "mixedForest") ~ "Forests",
    nlcdClass %in% c("cultivatedCrops") ~ "Croplands",
    nlcdClass %in% c("shrubScrub", "dwarfScrub") ~ "Shrublands",
    nlcdClass %in% c("emergentHerbaceousWetlands", "woodyWetlands") ~ "Wetlands",
    nlcdClass %in% c("grasslandHerbaceous", "pastureHay", "sedgeHerbaceous") ~ "Herbaceous"
  ))
fulldat$inorgN_levels <- cut(fulldat$soilInorganicNugPerGram, 
                             breaks = c(-Inf, 2, 5, Inf), 
                             labels = c("<2", "2-5", ">5"),
                             include.lowest = TRUE)
fulldat$CN_levels <- cut(fulldat$CNratio, 
                         breaks = c(-Inf, 20, Inf), 
                         labels = c("<20", ">20"),
                         include.lowest = TRUE)
fulldat$pH_levels <- cut(fulldat$soilInWaterpH, 
                         breaks = c(-Inf, 5, 8, Inf), 
                         labels = c("acidic (<5)", "neutral (5-8)", "basic (>8)"),
                         include.lowest = TRUE)
fulldat$moisture_levels <- cut(fulldat$soilMoisture, 
                               breaks = c(-Inf, 0.3, 0.5, Inf), 
                               labels = c("Dry (<0.3)", "Intermediate (0.3-0.5)", "Wet (>0.5)"),
                               include.lowest = TRUE)
fulldat$soiltemp_levels <- cut(fulldat$soilTemp, 
                               breaks = c(-Inf, 10, 20, Inf), 
                               labels = c("Cold (<10C)", "Intermediate (10-20C)", "Hot (>20C)"),
                               include.lowest = TRUE)
fulldat$ECMbasal_levels <- cut(fulldat$relEM_orig, 
                               breaks = c(-Inf, 0.5, 0.9, Inf), 
                               labels = c("Non-ECM dominated (0-50%)", "Intermediate ECM dominance (50-90%)", "ECM-dominated (90-100%)"),
                               include.lowest = TRUE)
fulldat$MAT_levels <- cut(fulldat$MAT, 
                   breaks = c(-Inf, 10, 18, Inf), 
                   labels = c("MAT <10C", "MAT 10-18C", "MAT >18C"),
                   include.lowest = TRUE)
fulldat$MAP_levels <- cut(fulldat$MAP, 
                   breaks = c(-Inf, 800, 1100, Inf), 
                   labels = c("MAP <800mm", "MAP 800-1100mm", "MAP >1100mm"),
                   include.lowest = TRUE)
fulldat$diurnalRange_levels <- cut(fulldat$diurnal_range, 
                          breaks = c(-Inf, 12, 14, Inf), 
                          labels = c("Di_range <12C", "Di_range 12-14C", "Di_range >14C"),
                          include.lowest = TRUE)

# SAVE FINAL DATAFRAME
write.csv(fulldat, "NEON_NcycGuild_full_data_19Nov25.csv")

################### DATASET STATISTICS ################################
fulldat <- read.csv("NEON_NcycGuild_full_data_19Nov25.csv", row.names=1)

### ITS ###

# How many samples have both ITS data and N transformation data?
its <- subset(fulldat, !is.na(fulldat$ectomycorrhizal) & !is.na(fulldat$NetAmmonificationPerGramPerDay))
dim(its) # 927 samples

# How many sites are represented?
length(levels(as.factor(its$siteID))) # 19 sites

### 16S ###
# How many samples have both 16S data and N transformation data?
bac <- subset(fulldat, !is.na(fulldat$copiotroph) & !is.na(fulldat$NetAmmonificationPerGramPerDay))
dim(bac) # 805 samples

# How many sites are represented?
length(levels(as.factor(bac$siteID))) # 18 sites






