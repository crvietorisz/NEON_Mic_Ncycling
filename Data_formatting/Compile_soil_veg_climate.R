# This is the code to compile NEON soil, vegetation, and climate datasets into one full dataframe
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
unique(soilCores$year) # see all years
soilCores <- soilCores %>%
  filter(!year %like% "2013" & !year %like% "2014" & !year %like% "2015")

# calculate net ammonification
soilCores$NetAmmonificationPerGramPerDay <- soilCores$netNminugPerGramPerDay - soilCores$netNitugPerGramPerDay

# get latitude and longitude of each plot
core_info <- soilData_all$sls_soilCoreCollection
plot_location <- core_info[c("plotID", "decimalLatitude", "decimalLongitude")]

###################### CLIMATE DATA ############################################################## 

climdat <- read.csv("NEON_WorldClim_data.csv", row.names=1)

###################### PLANT DATA ############################################################## 

## Read in data ##

# Plant composition
plant <- readRDS("annual_plant_data.rds")
# Basal areas and % EM trees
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

