# PART 2 - AMMONIFICATION ONLY
# This is the code to run a random forest model to determine which ASVs within each microbial group are responsible for the positive association with the N cycling rate
#############################################################################################################################

require(vegan)
library(Hmisc)

########################################################################################################
#call in data frames
########################################################################################################
setwd("NEON_Mic_Ncycling/")

#read in metadata table
metadata_new<-read.csv("Figures/Supplementary_figures/Figs_S2_S3/Intermediate_files/NEON.Saccharomycetes.ASVs.metadata.csv", row.names = 1,header=TRUE,check.names = FALSE) # change this to your microbial group of interest

#remove specific columns
drops <- c("sampleID","siteID","plotID", "netNitugPerGramPerDay")
metadata.filtered<-metadata_new[ , !(names(metadata_new) %in% drops)]

#write metadata.filtered to use for Random Forest analysis
write.csv(metadata.filtered,"Figures/Supplementary_figures/Figs_S2_S3/Intermediate_files/NEON.Saccharomycetes.ASVs.metadata.filtered.csv")

########################################################################################################
# structure matrix --------------------------------------------------------
########################################################################################################
mydata.cc <- metadata.filtered %>%
  drop_na() %>%
  as.data.frame() 

#make data numeric
mydata.num <- as.data.frame(lapply(mydata.cc, as.numeric))

# Remove any row with NA, NaN, or Inf in any value
mydata.num.clean <- mydata.num[complete.cases(mydata.num) & 
                                 !apply(mydata.num, 1, function(x) any(is.infinite(x))), ]

#Run Pearson correlation
res2 <- rcorr(as.matrix(mydata.num.clean), type = "pearson")

#create new data frame
pearson<-as.matrix(res2$r)
p.values<-as.matrix(res2$P)
pearson.data<-as.data.frame(pearson); pearson.sub<-subset(pearson.data,,c("NetAmmonificationPerGramPerDay"))
p.values.data<-as.data.frame(p.values); p.values.sub<-subset(p.values.data,,c("NetAmmonificationPerGramPerDay"))

#create merged data frame
merged.data<-merge(pearson.sub, p.values.sub, by = "row.names", all.x = TRUE)

#rename columns
names(merged.data)[names(merged.data) == 'Row.names'] <- 'ASV'
names(merged.data)[names(merged.data) == 'NetAmmonificationPerGramPerDay.x'] <- 'NetAmm.Pearson.r'
names(merged.data)[names(merged.data) == 'NetAmmonificationPerGramPerDay.y'] <- 'NetAmm.p.value'

#make ASVs rownames
rownames(merged.data)<-merged.data[,1]; merged.data[,1]<-NULL

#write data
write.csv(merged.data, "Figures/Supplementary_figures/Figs_S2_S3/Intermediate_files/NEON.Saccharomycetes.process.rates.merged_Pearson.csv") # change name to your microbial group of interest


