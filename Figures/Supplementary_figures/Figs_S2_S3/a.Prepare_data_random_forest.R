# PART 1
# This is the code to run a random forest model to determine which ASVs within each microbial group are responsible for the positive association with the N cycling rate
#############################################################################################################################

########################################################################################################
#call in packages
########################################################################################################
library(dplyr) 
library(tidyr)
library(radiant.data)

########################################################################################################
#call in data
########################################################################################################

features<-read.csv("Thermoleophilia_ASV_NEON.csv", row.names = 1,header=TRUE,check.names = FALSE); head(features) # change this to the ASV table of your microbial group of interest
metadata<-read.csv("Metadata_NEON_RandomForest.csv", row.names = 1,header=TRUE,check.names = FALSE); head(metadata)

# taxonomy for each ASV name
features$ASV <- rownames(features)
tax <- features[c("ASV","Kingdom","Phylum","Class","Order","Family","Genus","Species")]
tax$ASV <- paste0("X", tax$ASV)

# Select sample columns
features_selected <- features %>%
  select(-c("Kingdom","Phylum","Class","Order","Family","Genus","Species"))

# Transpose; as.data.frame() converts the result back to data frame
features_t <- as.data.frame(t(features_selected))

#create ID column
features_t$sampleID<-rownames(features_t)
metadata$sampleID <- gsub("-", ".", metadata$sampleID, fixed = TRUE)

# Match features to metadata based on Transcriptome.ID
data_matched <- left_join(features_t, metadata, by = c("sampleID" = "sampleID"))

#write.csv
write.csv(data_matched,"NEON_Mic_Ncycling/Figures/Supplementary_figures/Figs_S2_S3/Intermediate_files/NEON.Thermoleophilia.ASVs.metadata.csv") # change name to microbial group of interest
