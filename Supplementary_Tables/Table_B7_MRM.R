# This is the code to run multiple regression on distance matrices analysis
#############################################################################################################################

library(tibble)
library(ecodist)

############ DATA FORMATTING ################
# read in data
data <- read.csv("NEON_NcycGuildTaxa_full_data_CLR_17Oct26.csv", row.names=1)

# data are skewed --> use Yeo-Johnson transformation to correct for skewness; handles negative values
library(bestNormalize)

# Yeo-Johnson finds optimal lambda automatically
yj_ammon  <- yeojohnson(data$NetAmmonificationPerGramPerDay)
yj_nitrif <- yeojohnson(data$netNitugPerGramPerDay)

data$ammon_yj  <- yj_ammon$x.t
data$nitrif_yj <- yj_nitrif$x.t

data_fun <- subset(data, ! is.na(data$ectomycorrhizal_CLRabund))
data_bac <- subset(data, ! is.na(data$copiotroph_CLRabund))


############ RUN MRM ANALYSES ################

ammon_dist_fun <- dist(data_fun$ammon_yj)
ammon_dist_bac <- dist(data_bac$ammon_yj)
nit_dist_bac <- dist(data_bac$nitrif_yj)

spatial_dist_fun <- dist(data_fun[c("lat", "lon")])
spatial_dist_bac <- dist(data_bac[c("lat", "lon")])

acido_dist <- dist(data_bac$acidobacteriae_CLRmean)
trem_dist <- dist(data_fun$tremellomycetes_CLRmean)
sacc_dist <- dist(data_fun$saccharomycetes_CLRmean)
end_dist <- dist(data_fun$endogonomycetes_CLRmean)
acidi_dist <- dist(data_bac$acidimicrobiia_CLRmean)
bacil_dist <- dist(data_bac$bacilli_CLRmean)
kd_dist <- dist(data_bac$kd4.96_CLRmean)
nitro_dist <- dist(data_bac$nitrospiria_CLRmean)
vic_dist <- dist(data_bac$vicinamibacteria_CLRmean)
copio_dist <- dist(data_bac$copiotroph_CLRabund)
denit_dist <- dist(data_bac$denitrification_CLRabund)
nitrifier_dist <- dist(data_bac$nitrification_CLRabund)

Acidobacteriae <- MRM(ammon_dist_bac ~ acido_dist + spatial_dist_bac,
               nperm = 999)

Tremellomycetes <- MRM(ammon_dist_fun ~ trem_dist + spatial_dist_fun,
                 nperm = 999)

Saccharomycetes <- MRM(ammon_dist_fun ~ sacc_dist + spatial_dist_fun,
                       nperm = 999)

Endogonomycetes <- MRM(ammon_dist_fun ~ end_dist + spatial_dist_fun,
                       nperm = 999)

Acidimicrobiia <- MRM(nit_dist_bac ~ acidi_dist + spatial_dist_bac,
                       nperm = 999)

Bacilli <- MRM(nit_dist_bac ~ bacil_dist + spatial_dist_bac,
                       nperm = 999)

Kd496 <- MRM(nit_dist_bac ~ kd_dist + spatial_dist_bac,
                       nperm = 999)

Nitrosomonas <- MRM(nit_dist_bac ~ nitro_dist + spatial_dist_bac,
                       nperm = 999)

Vicinamibacteria <- MRM(nit_dist_bac ~ vic_dist + spatial_dist_bac,
                       nperm = 999)

Copiotrophic_bacteria <- MRM(nit_dist_bac ~ copio_dist + spatial_dist_bac,
                        nperm = 999)

Denitrifying_bacteria <- MRM(nit_dist_bac ~ denit_dist + spatial_dist_bac,
                        nperm = 999)

Nitrifying_bacteria <- MRM(nit_dist_bac ~ nitrifier_dist + spatial_dist_bac,
                             nperm = 999)


mrm_list <- lst(Acidobacteriae, Tremellomycetes, Saccharomycetes, Endogonomycetes, Acidimicrobiia, Bacilli,
                Kd496, Nitrosomonas, Vicinamibacteria, Copiotrophic_bacteria, Denitrifying_bacteria, Nitrifying_bacteria)


############ EXTRACT STATISTICS ################

extract_mrm <- function(m) {
  coef_df <- as.data.frame(m$coef)
  
  data.frame(
    term        = rownames(coef_df),
    coefficient = coef_df[[1]],   # first column = coefficients (named after the response)
    coef_pval   = coef_df[[2]],   # second column = pval
    R2          = unname(m$r.squared[1]),
    R2_pval     = unname(m$r.squared[2]),
    F_value     = unname(m$F.test[1]),
    F_pval      = unname(m$F.test[2]),
    row.names   = NULL
  )
}

mrm_results <- map_dfr(mrm_list, extract_mrm, .id = "model")

