# This is the code to create Figure S4b - boxplots of environmental variables by NLCD class
#############################################################################################################################

library(dplyr)
library(tidyr)
library(FSA)          # for dunnTest
library(multcompView) # for multcompLetters4
library(ggplot2)

setwd("NEON_Mic_Ncycling/")

# read in data
fulldat <- read.csv("Dataframes/NEON_NcycGuild_full_data_19Nov25.csv", row.names=1)
# select only rows that have microbial and N cycling data
dat <- subset(fulldat, (! is.na(fulldat$ectomycorrhizal) | ! is.na(fulldat$copiotroph)) & ! is.na(fulldat$netNitugPerGramPerDay))

cont.cols <- c("soilTemp", "soilMoisture","soilInWaterpH", "soilInorganicNugPerGram",
               "relEM_orig", "MAT", "MAP", "diurnal_range", "NetAmmonificationPerGramPerDay", 
               "netNitugPerGramPerDay")

df_long <- dat %>%
  pivot_longer(
    cols = all_of(cont.cols),
    names_to = "variable",
    values_to = "value"
  )

get_letters <- function(d) {
  # Dunn post-hoc after Kruskal–Wallis
  dt <- dunnTest(value ~ nlcdClass, data = d, method = "bh")$res
  
  # dt$Comparison is like "A - B"; convert to "A-B" and build a named p-value vector
  comps <- gsub(" - ", "-", dt$Comparison)
  pvals <- dt$P.adj
  names(pvals) <- comps
  
  # multcompLetters from p-values only
  cld <- multcompLetters(pvals)   # returns list with $Letters
  
  tibble(
    class = names(cld$Letters),
    label = cld$Letters,
    variable = d$variable[1]
  )
}

letters_df <- df_long %>%
  group_by(variable) %>%
  group_modify(~ get_letters(.x)) %>%
  ungroup() %>%
  rename(nlcdClass = class)

pos_df <- df_long %>%
  dplyr::group_by(variable, nlcdClass) %>%
  dplyr::summarize(y = max(value, na.rm = TRUE), .groups = "drop") %>%
  dplyr::left_join(letters_df, by = c("variable", "nlcdClass")) %>%
  dplyr::mutate(y = y * 1.05)

y_labs <- c("Soil temperature (degrees C)", "Soil moisture (%)", "Soil pH",
            "Soil inorganic N concentration (ug per g dry soil)",
            "Proportion EM basal area","MAT (degrees C)","MAP (mm)",
            "Diurnal temperature range (degrees C)","Net ammonification (ug per g dry soil)",
            "Net nitrification (ug per g dry soil)")


# make a named vector: names = levels in df_long$variable
y_lab_vec <- setNames(y_labs, cont.cols)

ggplot(df_long, aes(x = nlcdClass, y = value)) +
  geom_boxplot() +
  geom_text(
    data = pos_df,
    aes(x = nlcdClass, y = y, label = label),
    vjust = 0
  ) +
  facet_wrap(
    ~ variable,
    scales   = "free_y",
    ncol     = 3,
    strip.position = "left",
    labeller = as_labeller(y_lab_vec)   # map variable -> nice y label
  ) +
  ylab(NULL) +
  theme_bw() +
  theme(
    axis.text.x        = element_text(angle = 45, hjust = 1),
    strip.background   = element_blank(),
    strip.placement    = "outside"      # put labels where y‑axis titles go
  )

