# This is the code to perform CLR transformation and get sequencing depth stats
#############################################################################################################################

library(tidyverse)
library(vegan)
library(microbiomeMarker)
library(phyloseq)


############# CLR TRANSFORMATION #########################################################

bac.otu.clr <- decostand(bac.otu.sub, method = "clr", pseudocount = 1)

fun.otu.clr <- decostand(fun.otu.sub, method = "clr", pseudocount = 1)


############# MERGE WITH TAXONOMY #########################################################

####### 16S ###########
bac.otu.clr.t <- as.data.frame(t(bac.otu.clr))
bac.otu.clr.tax <- merge(bac.otu.clr.t, bac.tax, by = 0, all.x=TRUE)

bac.otu.raw.t <- as.data.frame(t(bac.otu.sub))
bac.otu.raw.tax <- merge(bac.otu.raw.t, bac.tax, by = 0, all.x=TRUE)

####### ITS ###########
fun.otu.clr.t <- as.data.frame(t(fun.otu.clr))
fun.otu.clr.tax <- merge(fun.otu.clr.t, fun.tax, by = 0, all.x=TRUE)

fun.otu.raw.t <- as.data.frame(t(fun.otu.sub))
fun.otu.raw.tax <- merge(fun.otu.raw.t, fun.tax, by = 0, all.x=TRUE)


############# TEST FOR EFFECTS OF SEQUENCING DEPTH #########################################################
library(vegan)
library(robCompositions)

######### Seq depth vs environmental variables ##########

# read in formatted dataset
data_seqs <- read.csv("NEON_NcycGuildTaxa_full_data_CLR_25Oct26.csv", row.names=1)

# spearman correlations between environmental variables and seq depth
library(Hmisc)
data_seqs_corvars <- data_seqs[c("fun.seqs", "bac.seqs", "netNitugPerGramPerDay", "NetAmmonificationPerGramPerDay", 
                                 "soilInorganicNugPerGram", "CNratio", "soilInWaterpH", "soilMoisture",
                                 "soilTemp", "relEM_orig", "MAT", "MAP", "diurnal_range")]
cor_value <- rcorr(as.matrix(data_seqs_corvars), type = "spearman")$r # the correlation value


# KRUSKAL WALLIS AND DUNN TESTS
library(FSA)

# site
site.k <- kruskal.test(bac.seqs ~ siteID, data = data_seqs) # p < 2.2e-16
dunnTest(bac.seqs ~ siteID, data = data_seqs, method = "bh")

kruskal.test(fun.seqs ~ siteID, data = data_seqs) # p < 2.2e-16
dunnTest(fun.seqs ~ siteID, data = data_seqs, method = "bh")

# nlcd class
kruskal.test(bac.seqs ~ nlcdClass, data = data_seqs) # p = 1.4e-05
dunnTest(bac.seqs ~ nlcdClass, data = data_seqs, method = "bh")

kruskal.test(fun.seqs ~ nlcdClass, data = data_seqs) # p = 2.7e-06
dunnTest(fun.seqs ~ nlcdClass, data = data_seqs, method = "bh")

# ecosystem type
kruskal.test(bac.seqs ~ ecosystem_type, data = data_seqs) # p = 6e-04
dunnTest(bac.seqs ~ ecosystem_type, data = data_seqs, method = "bh")

kruskal.test(fun.seqs ~ ecosystem_type, data = data_seqs) # p = 4e-08
dunnTest(fun.seqs ~ ecosystem_type, data = data_seqs, method = "bh")

# Forests
kruskal.test(bac.seqs ~ forests, data = data_seqs) # p = 6e-04
dunnTest(bac.seqs ~ forests, data = data_seqs, method = "bh")

kruskal.test(fun.seqs ~ forests, data = data_seqs) # p = 4e-08
dunnTest(fun.seqs ~ forests, data = data_seqs, method = "bh")

# Woody vegetation
kruskal.test(bac.seqs ~ forests_shrubs, data = data_seqs) # p = 6e-04
dunnTest(bac.seqs ~ forests_shrubs, data = data_seqs, method = "bh")

kruskal.test(fun.seqs ~ forests_shrubs, data = data_seqs) # p = 4e-08
dunnTest(fun.seqs ~ forests_shrubs, data = data_seqs, method = "bh")

# sample timing
kruskal.test(bac.seqs ~ sampleTiming, data = data_seqs) # p = 0.01
dunnTest(bac.seqs ~ sampleTiming, data = data_seqs, method = "bh")

kruskal.test(fun.seqs ~ sampleTiming, data = data_seqs) # p = 4.7e-05
dunnTest(fun.seqs ~ sampleTiming, data = data_seqs, method = "bh")

# sample timing
kruskal.test(bac.seqs ~ forests, data = data_seqs) # p = 0.005
dunnTest(bac.seqs ~ forests, data = data_seqs, method = "bh")

kruskal.test(fun.seqs ~ forests, data = data_seqs) # p = 4.6e-08
dunnTest(fun.seqs ~ forests, data = data_seqs, method = "bh")


