# This is the code to run generalized linear models (GLMs) explaining ammonification and nitrification rates using only latidue and longitude
#############################################################################################################################

library(DescTools)
library(tidyverse)
library(purrr)

setwd("NEON_Mic_Ncycling/")

# read in data
fulldat <- read.csv("Dataframes/NEON_NcycGuild_full_data_19Nov25.csv", row.names=1)

# subset for only the samples we are using
dat <- subset(fulldat, (! is.na(fulldat$ectomycorrhizal) | ! is.na(fulldat$copiotroph)) & ! is.na(fulldat$netNitugPerGramPerDay))

dist.glm.amm <- glm((NetAmmonificationPerGramPerDay+10) ~ lat + lon, family = Gamma(link = "log"), data = dat)
summary(dist.glm.amm)
anova(dist.glm.amm)
1 - (dist.glm.amm$deviance / dist.glm.amm$null.deviance)
ci <- confint(dist.glm.amm, level = 0.95)

dist.glm.nit <- glm((netNitugPerGramPerDay+12) ~ lat + lon, family = Gamma(link = "log"), data = dat)
summary(dist.glm.nit)
anova(dist.glm.nit)
1 - (dist.glm.nit$deviance / dist.glm.nit$null.deviance)
confint(dist.glm.nit, level = 0.95)



