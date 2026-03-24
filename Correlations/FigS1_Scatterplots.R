# This is the code to create the scatterplots in Supplementary Figure 1
#############################################################################################################################

library(dplyr)
library(tidyr)
library(ggplot2)

setwd("NEON_Mic_Ncycling/")

fulldat <- read.csv("Dataframes/NEON_NcycGuild_full_data_19Nov25.csv", row.names=1)

# define variable sets
yvars <- c("NetAmmonificationPerGramPerDay", "netNitugPerGramPerDay")
xvars <- c("acidobacteriae", "bacteroidia", "saccharomycetes", "ectomycorrhizal",
           "soilMoisture","MAP","relEM_orig", "CNratio","saprotroph", "oligotroph",
           "diurnal_range","planctomycetes","polyangia","copiotroph",  "soilTemp",
           "gemmatimonadetes",  "MAT","soilInorganicNugPerGram", "soilInWaterpH", 
           "all_path", "thermoleophilia"
           )


# 1. Long for x variables
x_long <- fulldat |>
  mutate(.row = row_number()) |>
  pivot_longer(
    cols = all_of(xvars),
    names_to = "xvar",
    values_to = "x"
  ) |>
  mutate(xvar = factor(xvar, levels = xvars))   # enforce order

# 2. Long for y variables
y_long <- fulldat |>
  mutate(.row = row_number()) |>
  pivot_longer(
    cols = all_of(yvars),
    names_to = "yvar",
    values_to = "y"
  )

# 3. All x–y combinations joined by row
plot_dat <- x_long |>
  inner_join(y_long, by = ".row")

# 4. Plot: columns = xvar, rows = yvar  -> 20 panels
ggplot(plot_dat, aes(x = x, y = y)) +
  geom_point(alpha = 0.4) +
  facet_grid(yvar ~ xvar, scales = "free") +
  labs(x = NULL, y = NULL)


