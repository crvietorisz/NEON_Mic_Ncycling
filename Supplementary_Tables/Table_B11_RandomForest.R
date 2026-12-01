# This is the code to run random forest models to determine which ASVs within each microbial group are responsible for the positive association with the N cycling rate
#############################################################################################################################

library(dplyr) 
library(tidyr)
library(radiant.data)
library(readr)

########################################################################################################
#format data
########################################################################################################

# read in ESV tables
bac.esv <- read_csv("NEON_NCyc_16S_ESV_CLR_tax_14Oct26.csv", col_select = -1)
colnames(bac.esv)[1] <- "ESV"

fun.esv <- read_csv("NEON_NCyc_ITS_ESV_CLR_tax_14Oct26.csv", col_select = -1)
colnames(fun.esv)[1] <- "ESV"

# select out microbial groups of interest
acido <- subset(bac.esv, bac.esv$class == "acidobacteriae")
trem <- subset(fun.esv, fun.esv$class == "tremellomycetes")
sacc <- subset(fun.esv, fun.esv$class == "saccharomycetes")
endo <- subset(fun.esv, fun.esv$class == "endogonomycetes")
copio <- subset(bac.esv, bac.esv$copiotroph == "copiotroph")
denit <- subset(bac.esv, bac.esv$denitrification == "denitrification")
bacil <- subset(bac.esv, bac.esv$class == "bacilli")
acidi <- subset(bac.esv, bac.esv$class == "acidimicrobiia")
vici <- subset(bac.esv, bac.esv$class == "vicinamibacteria")
kd <- subset(bac.esv, bac.esv$class == "kd4-96")
nitro <- subset(bac.esv, bac.esv$class == "nitrospiria")

########################################################################################################
#call in data
########################################################################################################

# CHANGE THIS BASED ON THE MICROBIAL GROUP
features <- vici
metadata<-read.csv("Metadata_NEON_RandomForest.csv", row.names = 1,header=TRUE,check.names = FALSE); head(metadata)

# taxonomy for each ASV name
tax <- features[c("ESV","phylum","class","order","family","genus")]
colnames(tax)[1] <- "ASV"

# Select sample columns
features_selected <- features[1:854]

# Transpose; as.data.frame() converts the result back to data frame
features_t <- features_selected %>%
  t() %>%
  as.data.frame() %>%
  set_names(slice(., 1)) %>%
  slice(-1)

#create ID column
features_t$sampleID<-rownames(features_t)

# Match features to metadata based on Transcriptome.ID
data_matched <- left_join(features_t, metadata, by = c("sampleID" = "sampleID"))

# PART 2 - FORMATTED FOR NITRIFICATION
# FOR AMMONIFICATION MODELS: SWITCH OUT NITRIFICATION FOR AMMONIFICATION RATES
#############################################################################################################################

require(vegan)
library(Hmisc)

########################################################################################################
#call in data frames
########################################################################################################

#remove specific columns
drops <- c("sampleID","siteID","plotID", "NetAmmonificationPerGramPerDay")
data.filtered <- data_matched %>%
  select(-any_of(drops))

########################################################################################################
# structure matrix --------------------------------------------------------
########################################################################################################
mydata.cc <- data.filtered %>%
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
pearson.data<-as.data.frame(pearson); pearson.sub<-subset(pearson.data,,c("netNitugPerGramPerDay"))
p.values.data<-as.data.frame(p.values); p.values.sub<-subset(p.values.data,,c("netNitugPerGramPerDay"))

#create merged data frame
merged.data<-merge(pearson.sub, p.values.sub, by = "row.names", all.x = TRUE)

#rename columns
names(merged.data)[names(merged.data) == 'Row.names'] <- 'ASV'
names(merged.data)[names(merged.data) == 'netNitugPerGramPerDay.x'] <- 'Pearson.r'
names(merged.data)[names(merged.data) == 'netNitugPerGramPerDay.y'] <- 'p.value'

#make ASVs rownames
rownames(merged.data)<-merged.data[,1]; merged.data[,1]<-NULL

#remove ammonification row
merged.data <- merged.data[rownames(merged.data) != "netNitugPerGramPerDay", , drop = FALSE]


# PART A  Single 70/30 split: screen/tune/fit on TRAIN only, report TEST R2
# PART B  Full-data model, used ONLY for ASV importance rankings (plotted)
###############################################################################

library(randomForest)
library(dplyr)
library(ggplot2)

data.filtered <- mydata.num.clean

pearson.table <- merged.data

#------------------------------------------------------------------------------
# SETTINGS
#------------------------------------------------------------------------------
resp         <- "netNitugPerGramPerDay"
alpha        <- 0.05
train_frac   <- 0.7
primary_seed <- 123
n_reps       <- 100
ntree_tune   <- 300
ntree_final  <- 2000
ntree_reps   <- 1000

#------------------------------------------------------------------------------
# 0. CHECK INPUTS  [FULL]  (no response-based selection happens here)
#------------------------------------------------------------------------------
stopifnot(exists("data.filtered"), exists("pearson.table"), exists("tax"))

data.filtered <- as.data.frame(data.filtered)
stopifnot(resp %in% names(data.filtered))

# ASV names in pearson.table: rownames, or an 'ASV' column if present
pearson.table <- as.data.frame(pearson.table)
if (!"ASV" %in% names(pearson.table)) pearson.table$ASV <- rownames(pearson.table)
stopifnot(all(c("Pearson.r", "p.value") %in% names(pearson.table)))

tax <- as.data.frame(tax)
stopifnot("ASV" %in% names(tax))

# Every column except the response is an ASV predictor
asv_cols <- setdiff(names(data.filtered), resp)
cat("Candidate ASVs in data.filtered:", length(asv_cols), "\n")
cat("  of which present in pearson.table:", sum(asv_cols %in% pearson.table$ASV), "\n")
cat("  of which present in tax:", sum(asv_cols %in% tax$ASV), "\n")

# All predictors must be numeric
non_num <- asv_cols[!vapply(data.filtered[, asv_cols, drop = FALSE], is.numeric, logical(1))]
if (length(non_num) > 0) stop("Non-numeric columns in data.filtered: ", paste(head(non_num), collapse = ", "))

# Complete cases only
dat <- data.filtered[, c(asv_cols, resp)] %>% na.omit()
cat("Complete samples:", nrow(dat), "of", nrow(data.filtered), "\n")

#------------------------------------------------------------------------------
# HELPER FUNCTIONS
#------------------------------------------------------------------------------

# Pearson screening: keep ASVs with r > 0 and p < alpha
screen_asvs <- function(x, y, alpha = 0.05) {
  res <- t(vapply(x, function(v) {
    if (sd(v) == 0) return(c(r = NA_real_, p = NA_real_))
    ct <- cor.test(v, y, method = "pearson")
    c(r = unname(ct$estimate), p = ct$p.value)
  }, numeric(2)))
  keep <- !is.na(res[, "p"]) & res[, "p"] < alpha & res[, "r"] > 0
  rownames(res)[keep]
}

# Tune mtry by OOB error (falls back to p/3 if tuneRF fails)
tune_mtry <- function(x, y, ntreeTry = 300) {
  p <- ncol(x)
  default_mtry <- max(1, floor(p / 3))
  if (p < 3) return(default_mtry)
  out <- tryCatch(
    tuneRF(x, y, stepFactor = 1.5, improve = 0.01, ntreeTry = ntreeTry,
           trace = FALSE, plot = FALSE),
    error = function(e) NULL
  )
  if (is.null(out)) return(default_mtry)
  out[which.min(out[, "OOBError"]), "mtry"]
}

# R2 = 1 - SSE/SST. For test data, pass the TRAINING mean as ref_mean.
r2_fun <- function(obs, pred, ref_mean = mean(obs)) {
  1 - sum((obs - pred)^2) / sum((obs - ref_mean)^2)
}

# Full supervised pipeline on one train/test pair
run_pipeline <- function(train, test, ntree, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  # [TRAIN] screen
  preds <- screen_asvs(train[, asv_cols], train[[resp]], alpha)
  if (length(preds) < 2) {
    return(list(metrics = c(n_asv = length(preds), mtry = NA, r2_train = NA,
                            r2_oob = NA, r2_test = NA, r2_test_cor = NA, rmse_test = NA),
                model = NULL, preds = preds, pred_test = NULL))
  }
  
  # [TRAIN] tune + fit
  mtry <- tune_mtry(train[, preds], train[[resp]], ntree_tune)
  rf   <- randomForest(train[, preds], train[[resp]],
                       mtry = mtry, ntree = ntree, importance = TRUE)
  
  # [TRAIN] resubstitution and OOB
  r2_train <- r2_fun(train[[resp]], predict(rf, newdata = train[, preds]))
  r2_oob   <- tail(rf$rsq, 1)
  
  # [TEST] the only place the test set is used
  pred_test <- predict(rf, newdata = test[, preds])
  r2_test   <- r2_fun(test[[resp]], pred_test, ref_mean = mean(train[[resp]]))
  r2_cor    <- suppressWarnings(cor(pred_test, test[[resp]])^2)
  rmse      <- sqrt(mean((pred_test - test[[resp]])^2))
  
  list(metrics = c(n_asv = length(preds), mtry = mtry, r2_train = r2_train,
                   r2_oob = r2_oob, r2_test = r2_test, r2_test_cor = r2_cor,
                   rmse_test = rmse),
       model = rf, preds = preds, pred_test = pred_test)
}

split_data <- function(d, frac, seed) {
  set.seed(seed)
  idx <- sample(seq_len(nrow(d)), size = round(frac * nrow(d)))
  list(train = d[idx, ], test = d[-idx, ])
}

###############################################################################
# PART A: PRIMARY SINGLE SPLIT
###############################################################################
sp <- split_data(dat, train_frac, primary_seed)       # [FULL -> TRAIN + TEST]
cat("Train n =", nrow(sp$train), "| Test n =", nrow(sp$test), "\n")

primary <- run_pipeline(sp$train, sp$test, ntree = ntree_final, seed = primary_seed)
primary_metrics <- round(primary$metrics, 3)
print(primary_metrics)
cat("ASVs retained after TRAIN-only screening:", length(primary$preds), "\n")

# observed vs predicted on the TEST set
if (!is.null(primary$pred_test)) {
  obs_pred <- data.frame(observed = sp$test[[resp]], predicted = primary$pred_test)
  p_obs <- ggplot(obs_pred, aes(observed, predicted)) +
    geom_point(size = 3, alpha = 0.8) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    labs(title = "Test set: observed vs predicted",
         subtitle = bquote(R[test]^2 ~ "=" ~ .(round(primary$metrics["r2_test"], 2)))) +
    theme_classic()
  print(p_obs)
}

if (!is.null(primary$model)) varImpPlot(primary$model, main = "Importance (train-only model)")


###############################################################################
# PART B: FULL-DATA MODEL, FOR IMPORTANCE RANKINGS ONLY  [FULL]
# Uses pearson.table (all samples) to select ASVs: p < alpha and r > 0.
###############################################################################
pt <- pearson.table
preds_full <- pt$ASV[!is.na(pt$p.value) & pt$p.value < alpha & pt$Pearson.r > 0]
preds_full <- intersect(preds_full, asv_cols)         # must be columns of dat
cat("ASVs retained from pearson.table (full data):", length(preds_full), "\n")

# Consistency check: recomputing screening on `dat` should give ~the same set
preds_check <- screen_asvs(dat[, asv_cols], dat[[resp]], alpha)
cat("Recomputed full-data screening gives", length(preds_check), "ASVs;",
    length(intersect(preds_full, preds_check)), "overlap with pearson.table\n")

stopifnot(length(preds_full) > 1)

set.seed(primary_seed)
mtry_full <- tune_mtry(dat[, preds_full], dat[[resp]], ntree_tune)       # [FULL]
rf_full <- randomForest(dat[, preds_full], dat[[resp]],
                        mtry = mtry_full, ntree = ntree_final,
                        importance = TRUE)                               # [FULL]
cat("Full-data model OOB R2 (descriptive only):", round(tail(rf_full$rsq, 1), 3), "\n")

# importance table
imp <- as.data.frame(importance(rf_full))
imp$ASV <- rownames(imp)
names(imp)[names(imp) == "%IncMSE"] <- "per_inc_mse"
imp <- imp %>%
  dplyr::select(ASV, per_inc_mse, IncNodePurity) %>%
  left_join(tax, by = "ASV") %>%
  arrange(desc(per_inc_mse))
write.csv(imp, "RF_full_data_ASV_importance_vicinamibacteria.csv", row.names = FALSE)

###############################################################################
# SUMMARY TO REPORT
###############################################################################
cat("\n--- REPORT ---\n")
cat("Train / test n:", nrow(sp$train), "/", nrow(sp$test), "\n")
cat("Primary split (train-only screening):\n"); print(primary_metrics)
cat("Importance model: all", nrow(dat), "samples,", length(preds_full), "ASVs\n")

write.csv(primary_metrics, "vicinamibacteria_RandomForest_metrics.csv")
