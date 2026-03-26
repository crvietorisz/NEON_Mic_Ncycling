# PART 3
# This is the code to run a random forest model to determine which ASVs within each microbial group are responsible for the positive association with the N cycling rate
#############################################################################################################################

########################################################################################################
#call in packages
########################################################################################################
library(randomForest) #for the random forest analysis
library(cowplot) #to combine the random forest
library(plotmo) #for plotres function
library(dplyr) 
library(tidyr)

########################################################################################################
#call in data frames
########################################################################################################
setwd("NEON_Mic_Ncycling/")

# change the file paths to your microbial group of interest
metadata<-read.csv("Figures/Supplementary_figures/Figs_S2_S3/Intermediate_files/NEON.Saccharomycetes.ASVs.metadata.filtered.csv",row.names = 1,header=TRUE,check.names = FALSE); head(metadata) 
features<-read.csv("Saccharomycetes_ASV_NEON.csv", header=TRUE,check.names = FALSE); head(features)
colnames(features)[1] <- "ASV"
pearson.table<-read.csv("Figures/Supplementary_figures/Figs_S2_S3/Intermediate_files/NEON.Saccharomycetes.process.rates.merged_Pearson.csv",row.names = 1,header=TRUE,check.names = FALSE); head(pearson.table)
tax <- features[c("ASV", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")]

#subset pearson table to significant correlations
p_col_name <- names(pearson.table)[grep("p.value", names(pearson.table))] #find p.value column
pearson.sig <- pearson.table %>%
  filter(.data[[p_col_name]] < 0.05)

#subset pearson table to positive correlations
r_col_name <- names(pearson.sig)[grep(".r", names(pearson.sig))] #find correlation column
pearson.pos <- pearson.sig %>%
  filter(.data[[r_col_name]] > 0)

#subset metadata
i <- grepl("^[0-9]", names(metadata))
names(metadata)[i] <- paste0("X", names(metadata)[i])
metadata.positive.pearson <- metadata %>%
  select(rownames(pearson.pos),NetAmmonificationPerGramPerDay)

mydata.cc<-na.omit(metadata.positive.pearson)

pred.list <- colnames(mydata.cc)[!(colnames(mydata.cc) =="NetAmmonificationPerGramPerDay")]

resp <- "NetAmmonificationPerGramPerDay"

###########################################################################################################################
# train data
###########################################################################################################################
#Data preparation
set.seed(123) #For reproducibility
train_idx <- sample(seq_len(nrow(mydata.cc)),size = 0.7*nrow(mydata.cc))
train<-mydata.cc[train_idx,]
test<-mydata.cc[-train_idx,]

#Initial model fitting
rf_init<-randomForest(train[,c(pred.list)],train[,resp],na.action=na.omit)
print(rf_init)

#tune mtry
tune_res<-tuneRF(
  x = train[,names(train) != "NetAmmonificationPerGramPerDay"],
  y = train$NetAmmonificationPerGramPerDay,
  stepFactor = 1.5, 
  improve = 0.01, 
  ntreeTry = 300,
  trace = TRUE,
  plot = TRUE
)

#pick mtry with lowest error (mtry = 29)
#Increase ntree (from 300 to 1000)
mtry_val <- 3 # CHANGE THIS
rf_opt<-randomForest(train[,c(pred.list)],train[,resp],mtry = mtry_val, ntree = 1000, importance = TRUE,na.action=na.omit)

#Evaluate Model (on test set)
pred_test<-predict(rf_opt,newdata = test)
rmse <-sqrt(mean((pred_test - test$NetAmmonificationPerGramPerDay)^2))
rsquared <-cor(pred_test,test$NetAmmonificationPerGramPerDay)^2
print(list(RMSE = rmse, R2 = rsquared))

#plot variable importance
varImpPlot(rf_opt)

###########################################################################################################################
# random forest on whole dataset using high number (2000) ntree and optimum mtry
###########################################################################################################################
rf<-randomForest(mydata.cc[,c(pred.list)],mydata.cc[,resp],
                 mtry=mtry_val,ntree=2000,importance=TRUE,proximity=TRUE,na.action=na.omit)
#get R2
rf.rsq <- tail(rf$rsq, 1) %>%
  round(2)
rf.rsq

#check some basic diagnostics
plotres(rf)

#get variable importance (for top 20 variables)
importance <- importance(rf) #get the importance values (%IncMSE)

###########################################################################################################################
# plot random forest results ----------------------------------------------
###########################################################################################################################
require(ggplot2)
library(stringr)
library(forcats)

#plot all variables
imp<-as.data.frame(importance(rf)) #get and importance values (%IncMSE)
imp$ASV <- row.names(imp) #variables are the row.names
imp$ASV <- gsub("X", "", imp$ASV)
names(imp)[1]<-"per_inc_mse"  # the % sign is no good
imp<-select(imp, ASV, per_inc_mse, IncNodePurity) %>% arrange(desc(per_inc_mse))
imp <- merge(imp, tax, by = "ASV", all.x=TRUE)

data_colors<- c("seagreen2", "mediumorchid2", "#dc6601", "dodgerblue2", "gold", "purple3", "forestgreen", "turquoise2", "brown")

# First, reorder the levels of the 'variable' factor based on 'per_inc_mse'
imp.reord <- imp %>% arrange(per_inc_mse)
plot.dat <- imp.reord
plot.dat$x_names <- paste(plot.dat$Species, " ", plot.dat$ASV)
# select only ASVs with a percent mean increase > 0
plot.dat <- subset(plot.dat, plot.dat$per_inc_mse > 0) 

# Now create the plot
ggplot(data=plot.dat, aes(y=per_inc_mse, x=factor(x_names, x_names), color = factor(Family))) + # change the color to the taxonomic level of interest
  theme(panel.grid.major = element_blank(),
        legend.position="none") +
  geom_point(aes(group = factor(Genus)), stat="identity", size = 5,alpha=0.9)+
  scale_color_manual(values = data_colors)+ 
  coord_flip() +
  labs(x=NULL,
       title="Random Forest Model of Net Nitrification",
       subtitle=bquote(r^2~"="~.(rf.rsq)),
       y="% Increase in MSE")+
  theme_classic()



