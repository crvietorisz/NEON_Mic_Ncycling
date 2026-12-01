# This is the code to create Figures 3 and 5
#############################################################################################################################

library(dplyr)
library(tidyr)
library(ggplot2)
library(scatterpie)

###################################################################################################################
# READ IN DATA
###################################################################################################################

# full data
data <- read.csv("NEON_NcycGuildTaxa_full_data_CLR_17Oct26.csv", row.names=1)

# raw ESV tables
bac.esv <- read_csv("NEON_NCyc_16S_ESV_untransformed_tax_14Oct26.csv", col_select = -1)
fun.esv <- read_csv("NEON_NCyc_ITS_ESV_untransformed_tax_14Oct26.csv", col_select = -1)

# threshholds
ammon_crossover <- read.csv("ammon_continuous_crossover_results_20Nov26.csv")
nit_crossover <- read.csv("nit_continuous_crossover_results_20Nov26.csv")

# site coordinates
coord_edit <- read.csv("map_df_nlcd.csv", row.names = 1) %>%
  select(siteID, lat, lon)

###################################################################################################################
# TREMELLOMYCETES
###################################################################################################################

sample_cols <- intersect(colnames(fun.esv), data$sampleID)
trem_asvs <- fun.esv[!is.na(fun.esv$class) & tolower(fun.esv$class) == "tremellomycetes", ]
trem_reads <- colSums(trem_asvs[, sample_cols], na.rm = TRUE)
trem_samples <- names(trem_reads)[trem_reads > 0]

data_trem <- subset(data, data$sampleID %in% trem_samples)

# ---- 1. Classify samples by condition -------------------------------------

data_cond <- data_trem %>%
  mutate(
    A = coalesce(nlcdClass == "mixedForest", FALSE),  # NAs treated as FALSE
    B = coalesce(sampleTiming == "peakGreenness", FALSE),
    C = coalesce(sampleTiming == "winterSpringTransition", FALSE),
    cond = case_when(
      A & B ~ "A_B",
      A & C ~ "A_C",
      A     ~ "A_only",
      B     ~ "B_only",
      C     ~ "C_only",
      TRUE  ~ NA_character_
    )
  ) %>%
  filter(!is.na(cond))   # keep only samples meeting A, B, or both

# ---- 2. Summarize by site --------------------------------------------------
cond_by_site <- data_cond %>%
  count(siteID, cond) %>%
  pivot_wider(names_from = cond, values_from = n, values_fill = 0)

# make sure all three columns exist even if a category is absent
for (cl in c("A_only", "B_only", "C_only", "A_B", "A_C")) {
  if (!cl %in% names(cond_by_site)) cond_by_site[[cl]] <- 0
}

cond_by_site <- cond_by_site %>%
  mutate(total = A_only + B_only + C_only + A_B + A_C)

# ---- 3. Add coordinates ----------------------------------------------------
# Reuse the manually adjusted coordinates (SJER and LENO offset) from before

map_df_cond <- cond_by_site %>%
  left_join(coord_edit, by = "siteID")

# Fallback: any site missing from the edited file uses its original coordinates
if (any(is.na(map_df_cond$lat))) {
  coord_uniq <- data_trem %>%
    group_by(siteID) %>%
    slice(1) %>%
    ungroup() %>%
    select(siteID, lat_orig = lat, lon_orig = lon)
  
  map_df_cond <- map_df_cond %>%
    left_join(coord_uniq, by = "siteID") %>%
    mutate(lat = coalesce(lat, lat_orig),
           lon = coalesce(lon, lon_orig)) %>%
    select(-lat_orig, -lon_orig)
}

# ---- 4. FIXED pie scale (shared across all figures) ------------------------
# Define these ONCE (e.g., in a setup script) and reuse for every figure.
# radius (map degrees) = k * sqrt(n)
ref_n      <- 120    # reference sample count; set >= the largest n in any figure
ref_radius <- 3.5    # radius of a pie with n = ref_n
k <- ref_radius / sqrt(ref_n)

# Fixed legend sample counts (identical in every figure)
legend_n <- c(10, 60, 120)

# Radius for each site depends only on its own n, not on the figure's max
map_df_cond$radius <- k * sqrt(map_df_cond$total)

# Warn if any site exceeds the reference (pie is still drawn to scale)
if (any(map_df_cond$total > ref_n)) {
  warning("Some sites have n > ref_n (", ref_n, "). ",
          "Consider increasing ref_n for ALL figures so the scale stays common.")
}

# ---- 5. Map ----------------------------------------------------------------
map_layer <- map_data("world")

cond.ord <- c("A_only", "B_only", "C_only", "A_B", "A_C")
cond.col.ord <- c("darkgreen", "olivedrab1", "blue3", "darkorchid", "turquoise")
cond.labels <- c("Mixed forest only",
                 "Peak greenness only",
                 "Winter to spring transition only",
                 "Mixed forest during peak greenness",
                 "Mixed forest during winter to spring transition")

# example legend sizes (sample counts)
legend_n <- pretty(range(map_df_cond$total), n = 3)
legend_n <- legend_n[legend_n > 0]

map_cond <- ggplot() +
  geom_polygon(data = map_layer, aes(x = long, y = lat, group = group),
               fill = "grey92", color = "black") +
  geom_scatterpie(aes(x = lon, y = lat, r = radius),
                  data = map_df_cond, cols = cond.ord) +
  geom_scatterpie_legend(k * sqrt(legend_n), x = -150, y = 25,
                         n = length(legend_n),
                         labeller = function(r) round((r / k)^2)) +
  coord_sf(xlim = c(-162, -60), ylim = c(15, 72)) +
  scale_fill_manual(values = cond.col.ord, breaks = cond.ord,
                    labels = cond.labels, name = "Condition",
                    drop = FALSE) +
  theme_minimal()

map_cond


###################################################################################################################
# SAPROTROPHS
###################################################################################################################

sample_cols <- intersect(colnames(fun.esv), data$sampleID)
sap_asvs <- fun.esv[!is.na(fun.esv$class) & tolower(fun.esv$saprotroph) == "saprotroph", ]
sap_reads <- colSums(sap_asvs[, sample_cols], na.rm = TRUE)
sap_samples <- names(sap_reads)[sap_reads > 0]

data_sap <- subset(data, data$sampleID %in% sap_samples)


# ---- 1. Classify samples by condition -------------------------------------

data_cond <- data_sap %>%
  mutate(
    A = coalesce(nlcdClass == "mixedForest", FALSE),  # NAs treated as FALSE
    cond = case_when(
      A     ~ "A_only",
      TRUE  ~ NA_character_
    )
  ) %>%
  filter(!is.na(cond))   # keep only samples meeting A, B, or both

# ---- 2. Summarize by site --------------------------------------------------
cond_by_site <- data_cond %>%
  count(siteID, cond) %>%
  pivot_wider(names_from = cond, values_from = n, values_fill = 0)

# make sure all three columns exist even if a category is absent
for (cl in c("A_only")) {
  if (!cl %in% names(cond_by_site)) cond_by_site[[cl]] <- 0
}

cond_by_site <- cond_by_site %>%
  mutate(total = A_only)

# ---- 3. Add coordinates ----------------------------------------------------
# Reuse the manually adjusted coordinates (SJER and LENO offset) from before

map_df_cond <- cond_by_site %>%
  left_join(coord_edit, by = "siteID")

# Fallback: any site missing from the edited file uses its original coordinates
if (any(is.na(map_df_cond$lat))) {
  coord_uniq <- data_sap %>%
    group_by(siteID) %>%
    slice(1) %>%
    ungroup() %>%
    select(siteID, lat_orig = lat, lon_orig = lon)
  
  map_df_cond <- map_df_cond %>%
    left_join(coord_uniq, by = "siteID") %>%
    mutate(lat = coalesce(lat, lat_orig),
           lon = coalesce(lon, lon_orig)) %>%
    select(-lat_orig, -lon_orig)
}

# ---- 4. FIXED pie scale (shared across all figures) ------------------------
# Define these ONCE (e.g., in a setup script) and reuse for every figure.
# radius (map degrees) = k * sqrt(n)
ref_n      <- 120    # reference sample count; set >= the largest n in any figure
ref_radius <- 3.5    # radius of a pie with n = ref_n
k <- ref_radius / sqrt(ref_n)

# Fixed legend sample counts (identical in every figure)
legend_n <- c(10, 60, 120)

# Radius for each site depends only on its own n, not on the figure's max
map_df_cond$radius <- k * sqrt(map_df_cond$total)

# Warn if any site exceeds the reference (pie is still drawn to scale)
if (any(map_df_cond$total > ref_n)) {
  warning("Some sites have n > ref_n (", ref_n, "). ",
          "Consider increasing ref_n for ALL figures so the scale stays common.")
}

# ---- 5. Map ----------------------------------------------------------------
map_layer <- map_data("world")

cond.ord <- c("A_only")
cond.col.ord <- c("darkgreen")
cond.labels <- c("Mixed forest only")

# example legend sizes (sample counts)
legend_n <- pretty(range(map_df_cond$total), n = 3)
legend_n <- legend_n[legend_n > 0]

map_cond <- ggplot() +
  geom_polygon(data = map_layer, aes(x = long, y = lat, group = group),
               fill = "grey92", color = "black") +
  geom_scatterpie(aes(x = lon, y = lat, r = radius),
                  data = map_df_cond, cols = cond.ord) +
  geom_scatterpie_legend(k * sqrt(legend_n), x = -150, y = 25,
                         n = length(legend_n),
                         labeller = function(r) round((r / k)^2)) +
  coord_sf(xlim = c(-162, -60), ylim = c(15, 72)) +
  scale_fill_manual(values = cond.col.ord, breaks = cond.ord,
                    labels = cond.labels, name = "Condition",
                    drop = FALSE) +
  theme_minimal()

map_cond


###################################################################################################################
# SACCHAROMYCETES
###################################################################################################################

sample_cols <- intersect(colnames(fun.esv), data$sampleID)
sacc_asvs <- fun.esv[!is.na(fun.esv$class) & tolower(fun.esv$class) == "saccharomycetes", ]
sacc_reads <- colSums(sacc_asvs[, sample_cols], na.rm = TRUE)
sacc_samples <- names(sacc_reads)[sacc_reads > 0]

data_sacc <- subset(data, data$sampleID %in% sacc_samples)

temp_cutoff <- ammon_crossover["4", "crossover_raw"]
N_cutoff <- ammon_crossover["3", "crossover_raw"]

# ---- 1. Classify samples by condition -------------------------------------

data_cond <- data_sacc %>%
  mutate(
    A = coalesce(soilTemp < temp_cutoff, FALSE),
    B = coalesce(soilInorganicNugPerGram > N_cutoff, FALSE),
    cond = case_when(
      A & B ~ "Both",
      A     ~ "A_only",
      B     ~ "B_only",
      TRUE  ~ NA_character_
    )
  ) %>%
  filter(!is.na(cond))   # keep only samples meeting A, B, or both

# ---- 2. Summarize by site --------------------------------------------------
cond_by_site <- data_cond %>%
  count(siteID, cond) %>%
  pivot_wider(names_from = cond, values_from = n, values_fill = 0)

# make sure all three columns exist even if a category is absent
for (cl in c("Both", "A_only", "B_only")) {
  if (!cl %in% names(cond_by_site)) cond_by_site[[cl]] <- 0
}

cond_by_site <- cond_by_site %>%
  mutate(total = A_only + B_only + Both)

# ---- 3. Add coordinates ----------------------------------------------------
# Reuse the manually adjusted coordinates (SJER and LENO offset) from before

map_df_cond <- cond_by_site %>%
  left_join(coord_edit, by = "siteID")

# Fallback: any site missing from the edited file uses its original coordinates
if (any(is.na(map_df_cond$lat))) {
  coord_uniq <- data_sacc %>%
    group_by(siteID) %>%
    slice(1) %>%
    ungroup() %>%
    select(siteID, lat_orig = lat, lon_orig = lon)
  
  map_df_cond <- map_df_cond %>%
    left_join(coord_uniq, by = "siteID") %>%
    mutate(lat = coalesce(lat, lat_orig),
           lon = coalesce(lon, lon_orig)) %>%
    select(-lat_orig, -lon_orig)
}

# ---- 4. FIXED pie scale (shared across all figures) ------------------------
# Define these ONCE (e.g., in a setup script) and reuse for every figure.
# radius (map degrees) = k * sqrt(n)
ref_n      <- 120    # reference sample count; set >= the largest n in any figure
ref_radius <- 3.5    # radius of a pie with n = ref_n
k <- ref_radius / sqrt(ref_n)

# Fixed legend sample counts (identical in every figure)
legend_n <- c(10, 60, 120)

# Radius for each site depends only on its own n, not on the figure's max
map_df_cond$radius <- k * sqrt(map_df_cond$total)

# Warn if any site exceeds the reference (pie is still drawn to scale)
if (any(map_df_cond$total > ref_n)) {
  warning("Some sites have n > ref_n (", ref_n, "). ",
          "Consider increasing ref_n for ALL figures so the scale stays common.")
}

# ---- 5. Map ----------------------------------------------------------------
map_layer <- map_data("world")

cond.ord <- c("Both", "B_only")
cond.col.ord <- c("steelblue1", "orchid1")
cond.labels <- c("Soil temp < 24C & inorganic N > 0", "inorganic N > 0")

map_cond <- ggplot() +
  geom_polygon(data = map_layer, aes(x = long, y = lat, group = group),
               fill = "grey92", color = "black") +
  geom_scatterpie(aes(x = lon, y = lat, r = radius),
                  data = map_df_cond, cols = cond.ord) +
  geom_scatterpie_legend(k * sqrt(legend_n), x = -150, y = 25,
                         n = length(legend_n),
                         labeller = function(r) round((r / k)^2)) +
  coord_sf(xlim = c(-162, -60), ylim = c(15, 72)) +
  scale_fill_manual(values = cond.col.ord, breaks = cond.ord,
                    labels = cond.labels, name = "Condition",
                    drop = FALSE) +
  theme_minimal()

map_cond


###################################################################################################################
# ACIDOBACTERIAE
###################################################################################################################

sample_cols <- intersect(colnames(bac.esv), data$sampleID)
acido_asvs <- bac.esv[!is.na(bac.esv$class) & tolower(bac.esv$class) == "acidobacteriae", ]
acido_reads <- colSums(acido_asvs[, sample_cols], na.rm = TRUE)
acido_samples <- names(acido_reads)[acido_reads > 0]

data_acido <- subset(data, data$sampleID %in% acido_samples)


# ---- 1. Classify samples by condition -------------------------------------

data_cond <- data_acido %>%
  mutate(
    A = coalesce(sampleTiming == "peakGreenness", FALSE),
    B = coalesce(sampleTiming == "winterSpringTransition", FALSE),
    cond = case_when(
      A & B ~ "Both",
      A     ~ "A_only",
      B     ~ "B_only",
      TRUE  ~ NA_character_
    )
  ) %>%
  filter(!is.na(cond))   # keep only samples meeting A, B, or both

# ---- 2. Summarize by site --------------------------------------------------
cond_by_site <- data_cond %>%
  count(siteID, cond) %>%
  pivot_wider(names_from = cond, values_from = n, values_fill = 0)

# make sure all three columns exist even if a category is absent
for (cl in c("Both", "A_only", "B_only")) {
  if (!cl %in% names(cond_by_site)) cond_by_site[[cl]] <- 0
}

cond_by_site <- cond_by_site %>%
  mutate(total = A_only + B_only + Both)

# ---- 3. Add coordinates ----------------------------------------------------
# Reuse the manually adjusted coordinates (SJER and LENO offset) from before

map_df_cond <- cond_by_site %>%
  left_join(coord_edit, by = "siteID")

# Fallback: any site missing from the edited file uses its original coordinates
if (any(is.na(map_df_cond$lat))) {
  coord_uniq <- data_acido %>%
    group_by(siteID) %>%
    slice(1) %>%
    ungroup() %>%
    select(siteID, lat_orig = lat, lon_orig = lon)
  
  map_df_cond <- map_df_cond %>%
    left_join(coord_uniq, by = "siteID") %>%
    mutate(lat = coalesce(lat, lat_orig),
           lon = coalesce(lon, lon_orig)) %>%
    select(-lat_orig, -lon_orig)
}

# ---- 4. FIXED pie scale (shared across all figures) ------------------------
# Define these ONCE (e.g., in a setup script) and reuse for every figure.
# radius (map degrees) = k * sqrt(n)
ref_n      <- 120    # reference sample count; set >= the largest n in any figure
ref_radius <- 3.5    # radius of a pie with n = ref_n
k <- ref_radius / sqrt(ref_n)

# Fixed legend sample counts (identical in every figure)
legend_n <- c(10, 60, 120)

# Radius for each site depends only on its own n, not on the figure's max
map_df_cond$radius <- k * sqrt(map_df_cond$total)

# Warn if any site exceeds the reference (pie is still drawn to scale)
if (any(map_df_cond$total > ref_n)) {
  warning("Some sites have n > ref_n (", ref_n, "). ",
          "Consider increasing ref_n for ALL figures so the scale stays common.")
}

# ---- 5. Map ----------------------------------------------------------------
map_layer <- map_data("world")

cond.ord <- c("A_only", "B_only")
cond.col.ord <- c("olivedrab1", "blue3")
cond.labels <- c("Peak greenness", "Winter to spring transition")

map_cond <- ggplot() +
  geom_polygon(data = map_layer, aes(x = long, y = lat, group = group),
               fill = "grey92", color = "black") +
  geom_scatterpie(aes(x = lon, y = lat, r = radius),
                  data = map_df_cond, cols = cond.ord) +
  geom_scatterpie_legend(k * sqrt(legend_n), x = -150, y = 25,
                         n = length(legend_n),
                         labeller = function(r) round((r / k)^2)) +
  coord_sf(xlim = c(-162, -60), ylim = c(15, 72)) +
  scale_fill_manual(values = cond.col.ord, breaks = cond.ord,
                    labels = cond.labels, name = "Condition",
                    drop = FALSE) +
  theme_minimal()

map_cond


###################################################################################################################
# OLIGOTROPHS
###################################################################################################################

sample_cols <- intersect(colnames(bac.esv), data$sampleID)
oligo_asvs <- bac.esv[!is.na(bac.esv$class) & tolower(bac.esv$oligotroph) == "oligotroph", ]
oligo_reads <- colSums(oligo_asvs[, sample_cols], na.rm = TRUE)
oligo_samples <- names(oligo_reads)[oligo_reads > 0]

data_oligo <- subset(data, data$sampleID %in% oligo_samples)

olig_mois_cutoff <- ammon_crossover["9", "crossover_raw"]


# ---- 1. Classify samples by condition -------------------------------------

data_cond <- data_oligo %>%
  mutate(
    A = coalesce(sampleTiming == "peakGreenness", FALSE),
    B = coalesce(soilMoisture > olig_mois_cutoff, FALSE),
    cond = case_when(
      A & B ~ "Both",
      A     ~ "A_only",
      B     ~ "B_only",
      TRUE  ~ NA_character_
    )
  ) %>%
  filter(!is.na(cond))   # keep only samples meeting A, B, or both

# ---- 2. Summarize by site --------------------------------------------------
cond_by_site <- data_cond %>%
  count(siteID, cond) %>%
  pivot_wider(names_from = cond, values_from = n, values_fill = 0)

# make sure all three columns exist even if a category is absent
for (cl in c("A_only", "B_only", "Both")) {
  if (!cl %in% names(cond_by_site)) cond_by_site[[cl]] <- 0
}

cond_by_site <- cond_by_site %>%
  mutate(total = A_only + B_only + Both)

# ---- 3. Add coordinates ----------------------------------------------------
# Reuse the manually adjusted coordinates (SJER and LENO offset) from before

map_df_cond <- cond_by_site %>%
  left_join(coord_edit, by = "siteID")

# Fallback: any site missing from the edited file uses its original coordinates
if (any(is.na(map_df_cond$lat))) {
  coord_uniq <- data_oligo %>%
    group_by(siteID) %>%
    slice(1) %>%
    ungroup() %>%
    select(siteID, lat_orig = lat, lon_orig = lon)
  
  map_df_cond <- map_df_cond %>%
    left_join(coord_uniq, by = "siteID") %>%
    mutate(lat = coalesce(lat, lat_orig),
           lon = coalesce(lon, lon_orig)) %>%
    select(-lat_orig, -lon_orig)
}

# ---- 4. FIXED pie scale (shared across all figures) ------------------------
# Define these ONCE (e.g., in a setup script) and reuse for every figure.
# radius (map degrees) = k * sqrt(n)
ref_n      <- 120    # reference sample count; set >= the largest n in any figure
ref_radius <- 3.5    # radius of a pie with n = ref_n
k <- ref_radius / sqrt(ref_n)

# Fixed legend sample counts (identical in every figure)
legend_n <- c(10, 60, 120)

# Radius for each site depends only on its own n, not on the figure's max
map_df_cond$radius <- k * sqrt(map_df_cond$total)

# Warn if any site exceeds the reference (pie is still drawn to scale)
if (any(map_df_cond$total > ref_n)) {
  warning("Some sites have n > ref_n (", ref_n, "). ",
          "Consider increasing ref_n for ALL figures so the scale stays common.")
}

# ---- 5. Map ----------------------------------------------------------------
map_layer <- map_data("world")

cond.ord <- c("A_only", "B_only", "Both")
cond.col.ord <- c("olivedrab1", "orange", "gold")
cond.labels <- c("Peak greenness", "Soil moisture > 0.44", "Peak greenness & soil moisture > 0.44")

map_cond <- ggplot() +
  geom_polygon(data = map_layer, aes(x = long, y = lat, group = group),
               fill = "grey92", color = "black") +
  geom_scatterpie(aes(x = lon, y = lat, r = radius),
                  data = map_df_cond, cols = cond.ord) +
  geom_scatterpie_legend(k * sqrt(legend_n), x = -150, y = 25,
                         n = length(legend_n),
                         labeller = function(r) round((r / k)^2)) +
  coord_sf(xlim = c(-162, -60), ylim = c(15, 72)) +
  scale_fill_manual(values = cond.col.ord, breaks = cond.ord,
                    labels = cond.labels, name = "Condition",
                    drop = FALSE) +
  theme_minimal()

map_cond


###################################################################################################################
# ENDOGONOMYCETES
###################################################################################################################

sample_cols <- intersect(colnames(fun.esv), data$sampleID)
endo_asvs <- fun.esv[!is.na(fun.esv$class) & tolower(fun.esv$class) == "endogonomycetes", ]
endo_reads <- colSums(endo_asvs[, sample_cols], na.rm = TRUE)
endo_samples <- names(endo_reads)[endo_reads > 0]

data_endo <- subset(data, data$sampleID %in% endo_samples)

N_cutoff <- ammon_crossover["5", "crossover_raw"]

# ---- 1. Classify samples by condition -------------------------------------

data_cond <- data_endo %>%
  mutate(
    A = coalesce(soilInorganicNugPerGram > N_cutoff, FALSE),
    cond = case_when(
      A     ~ "A_only",
      TRUE  ~ NA_character_
    )
  ) %>%
  filter(!is.na(cond))   # keep only samples meeting A, B, or both

# ---- 2. Summarize by site --------------------------------------------------
cond_by_site <- data_cond %>%
  count(siteID, cond) %>%
  pivot_wider(names_from = cond, values_from = n, values_fill = 0)

# make sure all three columns exist even if a category is absent
for (cl in c("A_only")) {
  if (!cl %in% names(cond_by_site)) cond_by_site[[cl]] <- 0
}

cond_by_site <- cond_by_site %>%
  mutate(total = A_only)

# ---- 3. Add coordinates ----------------------------------------------------
# Reuse the manually adjusted coordinates (SJER and LENO offset) from before

map_df_cond <- cond_by_site %>%
  left_join(coord_edit, by = "siteID")

# Fallback: any site missing from the edited file uses its original coordinates
if (any(is.na(map_df_cond$lat))) {
  coord_uniq <- data_endo %>%
    group_by(siteID) %>%
    slice(1) %>%
    ungroup() %>%
    select(siteID, lat_orig = lat, lon_orig = lon)
  
  map_df_cond <- map_df_cond %>%
    left_join(coord_uniq, by = "siteID") %>%
    mutate(lat = coalesce(lat, lat_orig),
           lon = coalesce(lon, lon_orig)) %>%
    select(-lat_orig, -lon_orig)
}

# ---- 4. FIXED pie scale (shared across all figures) ------------------------
# Define these ONCE (e.g., in a setup script) and reuse for every figure.
# radius (map degrees) = k * sqrt(n)
ref_n      <- 120    # reference sample count; set >= the largest n in any figure
ref_radius <- 3.5    # radius of a pie with n = ref_n
k <- ref_radius / sqrt(ref_n)

# Fixed legend sample counts (identical in every figure)
legend_n <- c(10, 60, 120)

# Radius for each site depends only on its own n, not on the figure's max
map_df_cond$radius <- k * sqrt(map_df_cond$total)

# Warn if any site exceeds the reference (pie is still drawn to scale)
if (any(map_df_cond$total > ref_n)) {
  warning("Some sites have n > ref_n (", ref_n, "). ",
          "Consider increasing ref_n for ALL figures so the scale stays common.")
}

# ---- 5. Map ----------------------------------------------------------------
map_layer <- map_data("world")

cond.ord <- c("A_only")
cond.col.ord <- c("orchid1")
cond.labels <- c("inorganic N > 0")

map_cond <- ggplot() +
  geom_polygon(data = map_layer, aes(x = long, y = lat, group = group),
               fill = "grey92", color = "black") +
  geom_scatterpie(aes(x = lon, y = lat, r = radius),
                  data = map_df_cond, cols = cond.ord) +
  geom_scatterpie_legend(k * sqrt(legend_n), x = -150, y = 25,
                         n = length(legend_n),
                         labeller = function(r) round((r / k)^2)) +
  coord_sf(xlim = c(-162, -60), ylim = c(15, 72)) +
  scale_fill_manual(values = cond.col.ord, breaks = cond.ord,
                    labels = cond.labels, name = "Condition",
                    drop = FALSE) +
  theme_minimal()

map_cond





###################################################################################################################
# VICINAMIBACTERIA
###################################################################################################################

sample_cols <- intersect(colnames(bac.esv), data$sampleID)
vic_asvs <- bac.esv[!is.na(bac.esv$class) & tolower(bac.esv$class) == "vicinamibacteria", ]
vic_reads <- colSums(vic_asvs[, sample_cols], na.rm = TRUE)
vic_samples <- names(vic_reads)[vic_reads > 0]

data_vic <- subset(data, data$sampleID %in% vic_samples)

mat_vic_cutoff <- nit_crossover["6", "crossover_raw"]
N_vic_cutoff <- nit_crossover["4", "crossover_raw"]

# ---- 1. Classify samples by condition -------------------------------------

data_cond <- data_vic %>%
  mutate(
    A = coalesce(nlcdClass == "mixedForest", FALSE),  # NAs treated as FALSE
    B = coalesce(MAT > mat_vic_cutoff, FALSE),
    C = coalesce(soilInorganicNugPerGram > N_vic_cutoff),
    cond = case_when(
      A & B ~ "A_B",
      A & C ~ "A_C",
      C & B ~ "B_C",
      A & C & B ~ "A_B_C",
      A     ~ "A_only",
      B     ~ "B_only",
      C     ~ "C_only",
      TRUE  ~ NA_character_
    )
  ) %>%
  filter(!is.na(cond))   # keep only samples meeting A, B, or both

# ---- 2. Summarize by site --------------------------------------------------
cond_by_site <- data_cond %>%
  count(siteID, cond) %>%
  pivot_wider(names_from = cond, values_from = n, values_fill = 0)

# make sure all three columns exist even if a category is absent
for (cl in c("A_only", "B_only", "C_only", 'A_B', 'A_C', 'B_C', "A_B_C")) {
  if (!cl %in% names(cond_by_site)) cond_by_site[[cl]] <- 0
}

cond_by_site <- cond_by_site %>%
  mutate(total = A_only + B_only + C_only + A_B + A_C + B_C + A_B_C)

# ---- 3. Add coordinates ----------------------------------------------------
# Reuse the manually adjusted coordinates (SJER and LENO offset) from before

map_df_cond <- cond_by_site %>%
  left_join(coord_edit, by = "siteID")

# Fallback: any site missing from the edited file uses its original coordinates
if (any(is.na(map_df_cond$lat))) {
  coord_uniq <- data_vic %>%
    group_by(siteID) %>%
    slice(1) %>%
    ungroup() %>%
    select(siteID, lat_orig = lat, lon_orig = lon)
  
  map_df_cond <- map_df_cond %>%
    left_join(coord_uniq, by = "siteID") %>%
    mutate(lat = coalesce(lat, lat_orig),
           lon = coalesce(lon, lon_orig)) %>%
    select(-lat_orig, -lon_orig)
}

# ---- 4. FIXED pie scale (shared across all figures) ------------------------
# Define these ONCE (e.g., in a setup script) and reuse for every figure.
# radius (map degrees) = k * sqrt(n)
ref_n      <- 120    # reference sample count; set >= the largest n in any figure
ref_radius <- 3.5    # radius of a pie with n = ref_n
k <- ref_radius / sqrt(ref_n)

# Fixed legend sample counts (identical in every figure)
legend_n <- c(10, 60, 120)

# Radius for each site depends only on its own n, not on the figure's max
map_df_cond$radius <- k * sqrt(map_df_cond$total)

# Warn if any site exceeds the reference (pie is still drawn to scale)
if (any(map_df_cond$total > ref_n)) {
  warning("Some sites have n > ref_n (", ref_n, "). ",
          "Consider increasing ref_n for ALL figures so the scale stays common.")
}

# ---- 5. Map ----------------------------------------------------------------
map_layer <- map_data("world")

cond.ord <- c("A_only", "B_only", "C_only", 'A_B', 'A_C', 'B_C', "A_B_C")
cond.col.ord <- c("darkgreen", "orange", "orchid1", "dodgerblue2", "darkmagenta", "coral2", "sienna")
cond.labels <- c("Mixed forest only",
                 "MAT > 8.7",
                 "inorganic N > 0",
                 "Mixed forest & MAT > 8.7",
                 "Mixed forest & inorganic N > 0",
                 "MAT > 8.7 & inorganic N > 0",
                 "All of the above")

# example legend sizes (sample counts)
legend_n <- pretty(range(map_df_cond$total), n = 3)
legend_n <- legend_n[legend_n > 0]

map_cond <- ggplot() +
  geom_polygon(data = map_layer, aes(x = long, y = lat, group = group),
               fill = "grey92", color = "black") +
  geom_scatterpie(aes(x = lon, y = lat, r = radius),
                  data = map_df_cond, cols = cond.ord) +
  geom_scatterpie_legend(k * sqrt(legend_n), x = -150, y = 25,
                         n = length(legend_n),
                         labeller = function(r) round((r / k)^2)) +
  coord_sf(xlim = c(-162, -60), ylim = c(15, 72)) +
  scale_fill_manual(values = cond.col.ord, breaks = cond.ord,
                    labels = cond.labels, name = "Condition",
                    drop = FALSE) +
  theme_minimal()

map_cond

###################################################################################################################
# BACILLI
###################################################################################################################

sample_cols <- intersect(colnames(bac.esv), data$sampleID)
bacil_asvs <- bac.esv[!is.na(bac.esv$class) & tolower(bac.esv$class) == "bacilli", ]
bacil_reads <- colSums(bacil_asvs[, sample_cols], na.rm = TRUE)
bacil_samples <- names(bacil_reads)[bacil_reads > 0]

data_bacil <- subset(data, data$sampleID %in% bacil_samples)


# ---- 1. Classify samples by condition -------------------------------------

data_cond <- data_bacil %>%
  mutate(
    A = coalesce(nlcdClass == "mixedForest", FALSE),
    cond = case_when(
      A     ~ "A_only",
      TRUE  ~ NA_character_
    )
  ) %>%
  filter(!is.na(cond))   # keep only samples meeting A, B, or both

# ---- 2. Summarize by site --------------------------------------------------
cond_by_site <- data_cond %>%
  count(siteID, cond) %>%
  pivot_wider(names_from = cond, values_from = n, values_fill = 0)

# make sure all three columns exist even if a category is absent
for (cl in c("A_only")) {
  if (!cl %in% names(cond_by_site)) cond_by_site[[cl]] <- 0
}

cond_by_site <- cond_by_site %>%
  mutate(total = A_only)

# ---- 3. Add coordinates ----------------------------------------------------
# Reuse the manually adjusted coordinates (SJER and LENO offset) from before

map_df_cond <- cond_by_site %>%
  left_join(coord_edit, by = "siteID")

# Fallback: any site missing from the edited file uses its original coordinates
if (any(is.na(map_df_cond$lat))) {
  coord_uniq <- data_bacil %>%
    group_by(siteID) %>%
    slice(1) %>%
    ungroup() %>%
    select(siteID, lat_orig = lat, lon_orig = lon)
  
  map_df_cond <- map_df_cond %>%
    left_join(coord_uniq, by = "siteID") %>%
    mutate(lat = coalesce(lat, lat_orig),
           lon = coalesce(lon, lon_orig)) %>%
    select(-lat_orig, -lon_orig)
}

# ---- 4. FIXED pie scale (shared across all figures) ------------------------
# Define these ONCE (e.g., in a setup script) and reuse for every figure.
# radius (map degrees) = k * sqrt(n)
ref_n      <- 120    # reference sample count; set >= the largest n in any figure
ref_radius <- 3.5    # radius of a pie with n = ref_n
k <- ref_radius / sqrt(ref_n)

# Fixed legend sample counts (identical in every figure)
legend_n <- c(10, 60, 120)

# Radius for each site depends only on its own n, not on the figure's max
map_df_cond$radius <- k * sqrt(map_df_cond$total)

# Warn if any site exceeds the reference (pie is still drawn to scale)
if (any(map_df_cond$total > ref_n)) {
  warning("Some sites have n > ref_n (", ref_n, "). ",
          "Consider increasing ref_n for ALL figures so the scale stays common.")
}

# ---- 5. Map ----------------------------------------------------------------
map_layer <- map_data("world")

cond.ord <- c("A_only")
cond.col.ord <- c("darkgreen")
cond.labels <- c("Mixed forest")

map_cond <- ggplot() +
  geom_polygon(data = map_layer, aes(x = long, y = lat, group = group),
               fill = "grey92", color = "black") +
  geom_scatterpie(aes(x = lon, y = lat, r = radius),
                  data = map_df_cond, cols = cond.ord) +
  geom_scatterpie_legend(k * sqrt(legend_n), x = -150, y = 25,
                         n = length(legend_n),
                         labeller = function(r) round((r / k)^2)) +
  coord_sf(xlim = c(-162, -60), ylim = c(15, 72)) +
  scale_fill_manual(values = cond.col.ord, breaks = cond.ord,
                    labels = cond.labels, name = "Condition",
                    drop = FALSE) +
  theme_minimal()

map_cond


###################################################################################################################
# NITRIFIERS
###################################################################################################################

sample_cols <- intersect(colnames(bac.esv), data$sampleID)
nit_asvs <- bac.esv[!is.na(bac.esv$class) & tolower(bac.esv$nitrification) == "nitrification", ]
nit_reads <- colSums(nit_asvs[, sample_cols], na.rm = TRUE)
nit_samples <- names(nit_reads)[nit_reads > 0]

data_nit <- subset(data, data$sampleID %in% nit_samples)

N_nit_cutoff <- nit_crossover["8", "crossover_raw"]

# ---- 1. Classify samples by condition -------------------------------------

data_cond <- data_nit %>%
  mutate(
    A = coalesce(soilInorganicNugPerGram < N_nit_cutoff, FALSE),  # NAs treated as FALSE
    B = coalesce(sampleTiming == "peakGreenness", FALSE),
    C = coalesce(sampleTiming == "winterSpringTransition", FALSE),
    cond = case_when(
      A & B ~ "A_B",
      A & C ~ "A_C",
      A     ~ "A_only",
      B     ~ "B_only",
      C     ~ "C_only",
      TRUE  ~ NA_character_
    )
  ) %>%
  filter(!is.na(cond))   # keep only samples meeting A, B, or both

# ---- 2. Summarize by site --------------------------------------------------
cond_by_site <- data_cond %>%
  count(siteID, cond) %>%
  pivot_wider(names_from = cond, values_from = n, values_fill = 0)

# make sure all three columns exist even if a category is absent
for (cl in c("A_only", "B_only", "C_only", "A_B", "A_C")) {
  if (!cl %in% names(cond_by_site)) cond_by_site[[cl]] <- 0
}

cond_by_site <- cond_by_site %>%
  mutate(total = A_only + B_only + C_only + A_B + A_C)

# ---- 3. Add coordinates ----------------------------------------------------
# Reuse the manually adjusted coordinates (SJER and LENO offset) from before

map_df_cond <- cond_by_site %>%
  left_join(coord_edit, by = "siteID")

# Fallback: any site missing from the edited file uses its original coordinates
if (any(is.na(map_df_cond$lat))) {
  coord_uniq <- data_nit %>%
    group_by(siteID) %>%
    slice(1) %>%
    ungroup() %>%
    select(siteID, lat_orig = lat, lon_orig = lon)
  
  map_df_cond <- map_df_cond %>%
    left_join(coord_uniq, by = "siteID") %>%
    mutate(lat = coalesce(lat, lat_orig),
           lon = coalesce(lon, lon_orig)) %>%
    select(-lat_orig, -lon_orig)
}

# ---- 4. FIXED pie scale (shared across all figures) ------------------------
# Define these ONCE (e.g., in a setup script) and reuse for every figure.
# radius (map degrees) = k * sqrt(n)
ref_n      <- 120    # reference sample count; set >= the largest n in any figure
ref_radius <- 3.5    # radius of a pie with n = ref_n
k <- ref_radius / sqrt(ref_n)

# Fixed legend sample counts (identical in every figure)
legend_n <- c(10, 60, 120)

# Radius for each site depends only on its own n, not on the figure's max
map_df_cond$radius <- k * sqrt(map_df_cond$total)

# Warn if any site exceeds the reference (pie is still drawn to scale)
if (any(map_df_cond$total > ref_n)) {
  warning("Some sites have n > ref_n (", ref_n, "). ",
          "Consider increasing ref_n for ALL figures so the scale stays common.")
}

# ---- 5. Map ----------------------------------------------------------------
map_layer <- map_data("world")

cond.ord <- c("A_only", "B_only", "C_only", "A_B", "A_C")
cond.col.ord <- c("maroon3", "olivedrab1", "blue3", "seagreen3", "slateblue3")
cond.labels <- c("Soil inorganic N < 12.4",
                 "Peak greenness only",
                 "Winter to spring transition only",
                 "Soil inorganic N < 12.4 & peak greenness",
                 "Soil inorganic N < 12.4 & winter to spring transition")

map_cond <- ggplot() +
  geom_polygon(data = map_layer, aes(x = long, y = lat, group = group),
               fill = "grey92", color = "black") +
  geom_scatterpie(aes(x = lon, y = lat, r = radius),
                  data = map_df_cond, cols = cond.ord) +
  geom_scatterpie_legend(k * sqrt(legend_n), x = -150, y = 25,
                         n = length(legend_n),
                         labeller = function(r) round((r / k)^2)) +
  coord_sf(xlim = c(-162, -60), ylim = c(15, 72)) +
  scale_fill_manual(values = cond.col.ord, breaks = cond.ord,
                    labels = cond.labels, name = "Condition",
                    drop = FALSE) +
  theme_minimal()

map_cond


###################################################################################################################
# ANIMAL PATHOGENS
###################################################################################################################

sample_cols <- intersect(colnames(fun.esv), data$sampleID)
anpath_asvs <- fun.esv[!is.na(fun.esv$class) & tolower(fun.esv$animal_pathogen) == "animal_pathogen", ]
anpath_reads <- colSums(anpath_asvs[, sample_cols], na.rm = TRUE)
anpath_samples <- names(anpath_reads)[anpath_reads > 0]

data_anpath <- subset(data, data$sampleID %in% anpath_samples)

mat_an_cutoff <- nit_crossover["12", "crossover_raw"]
N_an_cutoff <- nit_crossover["10", "crossover_raw"]

# ---- 1. Classify samples by condition -------------------------------------

data_cond <- data_anpath %>%
  mutate(
    A = coalesce(soilInorganicNugPerGram > N_an_cutoff, FALSE),  # NAs treated as FALSE
    B = coalesce(MAT > mat_an_cutoff, FALSE),
    cond = case_when(
      A & B ~ "Both",
      A     ~ "A_only",
      B     ~ "B_only",
      TRUE  ~ NA_character_
    )
  ) %>%
  filter(!is.na(cond))   # keep only samples meeting A, B, or both

# ---- 2. Summarize by site --------------------------------------------------
cond_by_site <- data_cond %>%
  count(siteID, cond) %>%
  pivot_wider(names_from = cond, values_from = n, values_fill = 0)

# make sure all three columns exist even if a category is absent
for (cl in c("A_only", "B_only", "Both")) {
  if (!cl %in% names(cond_by_site)) cond_by_site[[cl]] <- 0
}

cond_by_site <- cond_by_site %>%
  mutate(total = A_only + B_only + Both)

# ---- 3. Add coordinates ----------------------------------------------------
# Reuse the manually adjusted coordinates (SJER and LENO offset) from before

map_df_cond <- cond_by_site %>%
  left_join(coord_edit, by = "siteID")

# Fallback: any site missing from the edited file uses its original coordinates
if (any(is.na(map_df_cond$lat))) {
  coord_uniq <- data_anpath %>%
    group_by(siteID) %>%
    slice(1) %>%
    ungroup() %>%
    select(siteID, lat_orig = lat, lon_orig = lon)
  
  map_df_cond <- map_df_cond %>%
    left_join(coord_uniq, by = "siteID") %>%
    mutate(lat = coalesce(lat, lat_orig),
           lon = coalesce(lon, lon_orig)) %>%
    select(-lat_orig, -lon_orig)
}

# ---- 4. FIXED pie scale (shared across all figures) ------------------------
# Define these ONCE (e.g., in a setup script) and reuse for every figure.
# radius (map degrees) = k * sqrt(n)
ref_n      <- 120    # reference sample count; set >= the largest n in any figure
ref_radius <- 3.5    # radius of a pie with n = ref_n
k <- ref_radius / sqrt(ref_n)

# Fixed legend sample counts (identical in every figure)
legend_n <- c(10, 60, 120)

# Radius for each site depends only on its own n, not on the figure's max
map_df_cond$radius <- k * sqrt(map_df_cond$total)

# Warn if any site exceeds the reference (pie is still drawn to scale)
if (any(map_df_cond$total > ref_n)) {
  warning("Some sites have n > ref_n (", ref_n, "). ",
          "Consider increasing ref_n for ALL figures so the scale stays common.")
}

# ---- 5. Map ----------------------------------------------------------------
map_layer <- map_data("world")

cond.ord <- c("A_only", "B_only", "Both")
cond.col.ord <- c("hotpink", "gold", "tan2")
cond.labels <- c("Soil inorganic N > 5.1",
                 "MAT > 12.1 C",
                 "Both A and B")

# example legend sizes (sample counts)
legend_n <- pretty(range(map_df_cond$total), n = 3)
legend_n <- legend_n[legend_n > 0]

map_cond <- ggplot() +
  geom_polygon(data = map_layer, aes(x = long, y = lat, group = group),
               fill = "grey92", color = "black") +
  geom_scatterpie(aes(x = lon, y = lat, r = radius),
                  data = map_df_cond, cols = cond.ord) +
  geom_scatterpie_legend(k * sqrt(legend_n), x = -150, y = 25,
                         n = length(legend_n),
                         labeller = function(r) round((r / k)^2)) +
  coord_sf(xlim = c(-162, -60), ylim = c(15, 72)) +
  scale_fill_manual(values = cond.col.ord, breaks = cond.ord,
                    labels = cond.labels, name = "Condition",
                    drop = FALSE) +
  theme_minimal()

map_cond


###################################################################################################################
# KD4-96
###################################################################################################################

sample_cols <- intersect(colnames(bac.esv), data$sampleID)
kd_asvs <- bac.esv[!is.na(bac.esv$class) & tolower(bac.esv$class) == "kd4-96", ]
kd_reads <- colSums(kd_asvs[, sample_cols], na.rm = TRUE)
kd_samples <- names(kd_reads)[kd_reads > 0]

data_kd <- subset(data, data$sampleID %in% kd_samples)

N_kd_cutoff <- nit_crossover["7", "crossover_raw"]


# ---- 1. Classify samples by condition -------------------------------------

data_cond <- data_kd %>%
  mutate(
    A = coalesce(soilInorganicNugPerGram > N_kd_cutoff, FALSE),
    cond = case_when(
      A     ~ "A_only",
      TRUE  ~ NA_character_
    )
  ) %>%
  filter(!is.na(cond))   # keep only samples meeting A, B, or both

# ---- 2. Summarize by site --------------------------------------------------
cond_by_site <- data_cond %>%
  count(siteID, cond) %>%
  pivot_wider(names_from = cond, values_from = n, values_fill = 0)

# make sure all three columns exist even if a category is absent
for (cl in c("A_only")) {
  if (!cl %in% names(cond_by_site)) cond_by_site[[cl]] <- 0
}

cond_by_site <- cond_by_site %>%
  mutate(total = A_only)

# ---- 3. Add coordinates ----------------------------------------------------
# Reuse the manually adjusted coordinates (SJER and LENO offset) from before

map_df_cond <- cond_by_site %>%
  left_join(coord_edit, by = "siteID")

# Fallback: any site missing from the edited file uses its original coordinates
if (any(is.na(map_df_cond$lat))) {
  coord_uniq <- data_kd %>%
    group_by(siteID) %>%
    slice(1) %>%
    ungroup() %>%
    select(siteID, lat_orig = lat, lon_orig = lon)
  
  map_df_cond <- map_df_cond %>%
    left_join(coord_uniq, by = "siteID") %>%
    mutate(lat = coalesce(lat, lat_orig),
           lon = coalesce(lon, lon_orig)) %>%
    select(-lat_orig, -lon_orig)
}

# ---- 4. FIXED pie scale (shared across all figures) ------------------------
# Define these ONCE (e.g., in a setup script) and reuse for every figure.
# radius (map degrees) = k * sqrt(n)
ref_n      <- 120    # reference sample count; set >= the largest n in any figure
ref_radius <- 3.5    # radius of a pie with n = ref_n
k <- ref_radius / sqrt(ref_n)

# Fixed legend sample counts (identical in every figure)
legend_n <- c(10, 60, 120)

# Radius for each site depends only on its own n, not on the figure's max
map_df_cond$radius <- k * sqrt(map_df_cond$total)

# Warn if any site exceeds the reference (pie is still drawn to scale)
if (any(map_df_cond$total > ref_n)) {
  warning("Some sites have n > ref_n (", ref_n, "). ",
          "Consider increasing ref_n for ALL figures so the scale stays common.")
}

# ---- 5. Map ----------------------------------------------------------------
map_layer <- map_data("world")

cond.ord <- c("A_only")
cond.col.ord <- c("orchid1")
cond.labels <- c("Soil inorganic N > 0")

map_cond <- ggplot() +
  geom_polygon(data = map_layer, aes(x = long, y = lat, group = group),
               fill = "grey92", color = "black") +
  geom_scatterpie(aes(x = lon, y = lat, r = radius),
                  data = map_df_cond, cols = cond.ord) +
  geom_scatterpie_legend(k * sqrt(legend_n), x = -150, y = 25,
                         n = length(legend_n),
                         labeller = function(r) round((r / k)^2)) +
  coord_sf(xlim = c(-162, -60), ylim = c(15, 72)) +
  scale_fill_manual(values = cond.col.ord, breaks = cond.ord,
                    labels = cond.labels, name = "Condition",
                    drop = FALSE) +
  theme_minimal()

map_cond
