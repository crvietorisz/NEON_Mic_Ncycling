# This is the code to calculate microbial guild and taxonomic abundances with CLR-transformed ESV tables
#############################################################################################################################

library(DescTools)
library(tidyverse)
library(tibble)

###################################################################################################################
# READ IN CLR ASV TABLES
###################################################################################################################

fun.asv.clr <- read.csv("NEON_NCyc_ITS_ASV_CLR_tax_14Oct26.csv", row.names=1, check.names = FALSE)
bac.asv.clr <- read.csv("NEON_NCyc_16S_ASV_CLR_tax_14Oct26.csv", row.names=1, check.names = FALSE)

fun_guild_cols <- c("ectomycorrhizal", "saprotroph", "plant_pathogen", "animal_pathogen")
fun_tax_cols    <- c("phylum", "class", "order", "family", "genus", "species")
fun_sample_cols <- colnames(fun.asv.clr[2:938])

bac_guild_cols <- c("copiotroph", "oligotroph", "denitrification", "nitrification")
bac_tax_cols    <- c("phylum", "class", "order", "family", "genus", "species")
bac_sample_cols <- colnames(bac.asv.clr[2:854])

###################################################################################################################
# CALCULATE GUILD METRICS FROM CLR TABLE
###################################################################################################################

### 16S ###

# Calculate mean CLR abundance of each guild
bac_guild_mean_clr <- sapply(bac_guild_cols, function(g) {
  colMeans(bac.asv.clr[bac.asv.clr[[g]] %in% g, bac_sample_cols, drop = FALSE], na.rm = TRUE)
})
bac_guild_mean_clr <- as.data.frame(bac_guild_mean_clr) %>%
  tibble::rownames_to_column("sampleID") %>%
  rename_with(~ paste0(.x, "_CLRmean"), .cols = -sampleID)

### ITS ###

# Calculate mean CLR abundance of each guild
fun_guild_mean_clr <- sapply(fun_guild_cols, function(g) {
  colMeans(fun.asv.clr[fun.asv.clr[[g]] %in% g, fun_sample_cols, drop = FALSE], na.rm = TRUE)
})
fun_guild_mean_clr <- as.data.frame(fun_guild_mean_clr) %>%
  tibble::rownames_to_column("sampleID") %>%
  rename_with(~ paste0(.x, "_CLRmean"), .cols = -sampleID)

###################################################################################################################
# NOW DO THIS FOR TAXONOMIC RANKS
###################################################################################################################

#------------------------------------------------------------------------------------------
# First get top 30 taxa for each rank 
#------------------------------------------------------------------------------------------

tax_ranks <- c("class", "order", "family", "genus")

###### BACTERIA ########

# Total reads per ASV across all samples
bac.asv.raw$total_reads <- rowSums(bac.asv.raw[, bac_sample_cols], na.rm = TRUE)
bac_grand_total <- sum(bac.asv.raw$total_reads)

# Function: top n taxa at a given rank
# TRUE for labels to exclude at a given rank: NA, blank, "unassigned", or "bacteria_[rank]"
# Total reads per ASV across all samples
bac.asv.raw$total_reads <- rowSums(bac.asv.raw[, bac_sample_cols], na.rm = TRUE)
bac_grand_total <- sum(bac.asv.raw$total_reads)

# TRUE for labels to exclude at a given rank:
# NA, blank, "unassigned", or any "[higher taxon]_[rank]" placeholder
is_excluded <- function(x, rank) {
  x_clean <- tolower(trimws(x))
  is.na(x_clean) |
    x_clean == "" |
    grepl("unassigned", x_clean) |
    grepl(paste0("_", tolower(rank), "$"), x_clean)
}

# Function: top n taxa at a given rank, excluding placeholder labels at THAT rank only
bac_top_taxa <- function(df, rank, n = 30) {
  df %>%
    filter(!is_excluded(.data[[rank]], rank)) %>%
    group_by(taxon = .data[[rank]]) %>%
    summarise(total_reads = sum(total_reads),
              n_ASVs = n(),
              .groups = "drop") %>%
    mutate(rel_abund_pct = 100 * total_reads / bac_grand_total) %>%
    arrange(desc(total_reads)) %>%
    slice_head(n = n) %>%
    mutate(rank = rank, .before = 1)
}

# Run for all ranks
bac_top30 <- map(set_names(tax_ranks), ~ bac_top_taxa(bac.asv.raw, .x, n = 30))

bacclass30df <- bac_top30$class
bacord30df <- bac_top30$order
bacfam30df <- bac_top30$family
bacgen30df <- bac_top30$genus

###### FUNGI #######

# Total reads per ASV across all samples
fun.asv.raw$total_reads <- rowSums(fun.asv.raw[, fun_sample_cols], na.rm = TRUE)
fun_grand_total <- sum(fun.asv.raw$total_reads)

# TRUE for labels to exclude at a given rank:
# NA, blank, "unassigned", or any "[higher taxon]_[rank]" placeholder
fun_is_excluded <- function(x, rank) {
  x_clean <- tolower(trimws(x))
  is.na(x_clean) |
    x_clean == "" |
    grepl("unassigned", x_clean) |
    grepl(paste0("_", tolower(rank), "$"), x_clean)
}

# Function: top n taxa at a given rank, excluding placeholder labels at THAT rank only
fun_top_taxa <- function(df, rank, n = 30) {
  df %>%
    filter(!fun_is_excluded(.data[[rank]], rank)) %>%
    group_by(taxon = .data[[rank]]) %>%
    summarise(total_reads = sum(total_reads),
              n_ASVs = n(),
              .groups = "drop") %>%
    mutate(rel_abund_pct = 100 * total_reads / fun_grand_total) %>%
    arrange(desc(total_reads)) %>%
    slice_head(n = n) %>%
    mutate(rank = rank, .before = 1)
}
# Run for all ranks
fun_top30 <- map(set_names(tax_ranks), ~ fun_top_taxa(fun.asv.raw, .x, n = 30))

funclass30df <- fun_top30$class
funord30df <- fun_top30$order
funfam30df <- fun_top30$family
fungen30df <- fun_top30$genus

#------------------------------------------------------------------------------------------
# Now get the CLR mean of each taxonomic group
#------------------------------------------------------------------------------------------

# get vectors of the taxa names
bacclass30 <- bac_top30$class$taxon
bacord30   <- bac_top30$order$taxon
bacfam30   <- bac_top30$family$taxon
bacgen30   <- bac_top30$genus$taxon

funclass30 <- fun_top30$class$taxon
funord30   <- fun_top30$order$taxon
funfam30   <- fun_top30$family$taxon
fungen30   <- fun_top30$genus$taxon

######### WRITE FUNCTIONS ###########

# Mean CLR of all ASVs in each taxon, per sample
taxa_clr_mean <- function(clr_df, sample_cols, rank, taxa) {
  if (is.data.frame(taxa)) taxa <- taxa$taxon
  
  m <- sapply(taxa, function(t) {
    colMeans(clr_df[clr_df[[rank]] %in% t, sample_cols, drop = FALSE], na.rm = TRUE)
  })
  
  as.data.frame(m) %>%
    tibble::rownames_to_column("sampleID") %>%
    rename_with(~ paste0(.x, "_CLRmean"), .cols = -sampleID)
}

######### RUN FUNCTIONS ###########

tax_ranks <- c("class", "order", "family", "genus")

bac_taxa <- list(class = bacclass30, order = bacord30, family = bacfam30, genus = bacgen30)
fun_taxa <- list(class = funclass30, order = funord30, family = funfam30, genus = fungen30)

# CLR mean (uses the CLR tables)
bac_mean_clr <- lapply(setNames(tax_ranks, tax_ranks), function(r)
  taxa_clr_mean(bac.asv.clr, bac_sample_cols, r, bac_taxa[[r]]))
fun_mean_clr <- lapply(setNames(tax_ranks, tax_ranks), function(r)
  taxa_clr_mean(fun.asv.clr, fun_sample_cols, r, fun_taxa[[r]]))

######### GET DATA FRAMES ###########

for (r in tax_ranks) {
  assign(paste0("bac_", r, "_mean_clr"), bac_mean_clr[[r]])
  assign(paste0("fun_", r, "_mean_clr"), fun_mean_clr[[r]])
}
bac_taxa_df <- Map(function(a, b) left_join(a, b, by = "sampleID"), bac_mean_clr, bac_lr)
fun_taxa_df <- Map(function(a, b) left_join(a, b, by = "sampleID"), fun_mean_clr, fun_lr)

###################################################################################################################
# COMBINE WITH FULL DATAFRAME
###################################################################################################################

# read in full data
fulldat <- read.csv("NEON_NcycGuild_full_data_11Oct26.csv", row.names=1)

# merge with CLR data
bacclass_clr <- bac_taxa_df$class
funclass_clr <- fun_taxa_df$class
bacfam_clr <- bac_taxa_df$family
funfam_clr <- fun_taxa_df$family

fulldat_guild_clr <- merge(full_clr_df, fulldat, by = "sampleID", all.x=TRUE)
clr_df_list <- list(fulldat_guild_clr, bacclass_clr, funclass_clr, bacfam_clr, funfam_clr)

fulldat_clr <- clr_df_list %>% 
  reduce(full_join, by = "sampleID")

