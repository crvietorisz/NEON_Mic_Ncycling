# This is the code to run multiple regression models on distance matrices to check for spatial autocorrelation vs microbial effects on net ammonification and nitrification rates
#############################################################################################################################

library(ecodist)
library(vegan)

setwd("NEON_Mic_Ncycling/")

fulldat <- read.csv("Dataframes/NEON_NcycGuild_full_data_19Nov25.csv", row.names=1)

# distance matrices for N cycling rates and space
amm.dist <- dist(fulldat$NetAmmonificationPerGramPerDay)
nit.dist <- dist(fulldat$netNitugPerGramPerDay)
coord.dist <- dist(fulldat[c("lat", "lon")])
# matrices for functional groups
copio.dist <- dist(fulldat$copiotroph)
emf.dist <- dist(fulldat$ectomycorrhizal)
path.dist <- dist(fulldat$all_path)
acido.dist <- dist(fulldat$acidobacteriae)
bacter.dist <- dist(fulldat$bacteroidia)
therm.dist <- dist(fulldat$thermoleophilia)
planct.dist <- dist(fulldat$planctomycetes)
sacc.dist <- dist(fulldat$saccharomycetes)
gemm.dist <- dist(fulldat$gemmatimonadetes)
poly.dist <- dist(fulldat$polyangia)

### Multiple regression matrices models ###

MRM.results <- matrix(nrow=10, ncol=8)
rownames(MRM.results) <- c("copiotrophs", "EMF", "pathogens", "acidobacteriae", "bacteroidia", "thermophilia", "planctomycetes", "saccharomycetes", "gemmatimonadetes", "polyangia")
colnames(MRM.results) <- c("F_microbial", "F_spatial", "coef_microbial", "coef_spatial", "P_microbial", "P_spatial", "degFreedom", "R2")

# nitrification ~ copiotrophs
MRM.copio <- lm(as.numeric(nit.dist)~ as.numeric(copio.dist)+as.numeric(coord.dist))
sum.copio <- summary(MRM.copio)
anov.copio <- anova(MRM.copio)
MRM.results[1,1:2] <- anov.copio[1:2,4]
MRM.results[1,3:4] <- sum.copio$coefficients[2:3,1]
MRM.results[1,5:6] <- sum.copio$coefficients[2:3,4]
MRM.results[1,7] <- anov.copio[3,1]
MRM.results[1,8] <- sum.copio$adj.r.squared

# ammonification ~ emf
MRM.emf <- lm(as.numeric(amm.dist)~ as.numeric(emf.dist)+as.numeric(coord.dist))
sum.emf <- summary(MRM.emf)
anov.emf <- anova(MRM.emf)
MRM.results[2,1:2] <- anov.emf[1:2,4]
MRM.results[2,3:4] <- sum.emf$coefficients[2:3,1]
MRM.results[2,5:6] <- sum.emf$coefficients[2:3,4]
MRM.results[2,7] <- anov.emf[3,1]
MRM.results[2,8] <- sum.emf$adj.r.squared

# nitrification ~ pathogens
MRM.path <- lm(as.numeric(nit.dist)~ as.numeric(path.dist)+as.numeric(coord.dist))
sum.path <- summary(MRM.path)
anov.path <- anova(MRM.path)
MRM.results[3,1:2] <- anov.path[1:2,4]
MRM.results[3,3:4] <- sum.path$coefficients[2:3,1]
MRM.results[3,5:6] <- sum.path$coefficients[2:3,4]
MRM.results[3,7] <- anov.path[3,1]
MRM.results[3,8] <- sum.path$adj.r.squared

# ammonification ~ acidobacteriae
MRM.acido <- lm(as.numeric(amm.dist)~ as.numeric(acido.dist)+as.numeric(coord.dist))
sum.acido <- summary(MRM.acido)
anov.acido <- anova(MRM.acido)
MRM.results[4,1:2] <- anov.acido[1:2,4]
MRM.results[4,3:4] <- sum.acido$coefficients[2:3,1]
MRM.results[4,5:6] <- sum.acido$coefficients[2:3,4]
MRM.results[4,7] <- anov.acido[3,1]
MRM.results[4,8] <- sum.acido$adj.r.squared

# ammonification ~ bacteroidia
MRM.bacter <- lm(as.numeric(amm.dist)~ as.numeric(bacter.dist)+as.numeric(coord.dist))
sum.bacter <- summary(MRM.bacter)
anov.bacter <- anova(MRM.bacter)
MRM.results[5,1:2] <- anov.bacter[1:2,4]
MRM.results[5,3:4] <- sum.bacter$coefficients[2:3,1]
MRM.results[5,5:6] <- sum.bacter$coefficients[2:3,4]
MRM.results[5,7] <- anov.bacter[3,1]
MRM.results[5,8] <- sum.bacter$adj.r.squared

# nitrification ~ thermophilia
MRM.therm <- lm(as.numeric(nit.dist)~ as.numeric(therm.dist)+as.numeric(coord.dist))
sum.therm <- summary(MRM.therm)
anov.therm <- anova(MRM.therm)
MRM.results[6,1:2] <- anov.therm[1:2,4]
MRM.results[6,3:4] <- sum.therm$coefficients[2:3,1]
MRM.results[6,5:6] <- sum.therm$coefficients[2:3,4]
MRM.results[6,7] <- anov.therm[3,1]
MRM.results[6,8] <- sum.therm$adj.r.squared

# nitrification ~ planctomycetes
MRM.planct <- lm(as.numeric(nit.dist)~ as.numeric(planct.dist)+as.numeric(coord.dist))
sum.planct <- summary(MRM.planct)
anov.planct <- anova(MRM.planct)
MRM.results[7,1:2] <- anov.planct[1:2,4]
MRM.results[7,3:4] <- sum.planct$coefficients[2:3,1]
MRM.results[7,5:6] <- sum.planct$coefficients[2:3,4]
MRM.results[7,7] <- anov.planct[3,1]
MRM.results[7,8] <- sum.planct$adj.r.squared

# ammonification ~ saccharomycetes
MRM.sacc <- lm(as.numeric(amm.dist)~ as.numeric(sacc.dist)+as.numeric(coord.dist))
sum.sacc <- summary(MRM.sacc)
anov.sacc <- anova(MRM.sacc)
MRM.results[8,1:2] <- anov.sacc[1:2,4]
MRM.results[8,3:4] <- sum.sacc$coefficients[2:3,1]
MRM.results[8,5:6] <- sum.sacc$coefficients[2:3,4]
MRM.results[8,7] <- anov.sacc[3,1]
MRM.results[8,8] <- sum.sacc$adj.r.squared

# nitrification ~ gemmatimonadetes
MRM.gemm <- lm(as.numeric(nit.dist)~ as.numeric(gemm.dist)+as.numeric(coord.dist))
sum.gemm <- summary(MRM.gemm)
anov.gemm <- anova(MRM.gemm)
MRM.results[9,1:2] <- anov.gemm[1:2,4]
MRM.results[9,3:4] <- sum.gemm$coefficients[2:3,1]
MRM.results[9,5:6] <- sum.gemm$coefficients[2:3,4]
MRM.results[9,7] <- anov.gemm[3,1]
MRM.results[9,8] <- sum.gemm$adj.r.squared

# nitrification ~ polyangia
MRM.poly <- lm(as.numeric(nit.dist)~ as.numeric(poly.dist)+as.numeric(coord.dist))
sum.poly <- summary(MRM.poly)
anov.poly <- anova(MRM.poly)
MRM.results[10,1:2] <- anov.poly[1:2,4]
MRM.results[10,3:4] <- sum.poly$coefficients[2:3,1]
MRM.results[10,5:6] <- sum.poly$coefficients[2:3,4]
MRM.results[10,7] <- anov.poly[3,1]
MRM.results[10,8] <- sum.poly$adj.r.squared
