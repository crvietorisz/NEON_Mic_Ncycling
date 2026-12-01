# This is the code to create Figure A.1
#############################################################################################################################

library(dplyr)
library(ggplot2)
library(ggpubr)

# read in ESV tables
bac.esv <- read_csv("NEON_NCyc_16S_ASV_untransformed_tax_14Oct26.csv", col_select = -1)
colnames(bac.esv)[1] <- "ESV"

fun.esv <- read_csv("NEON_NCyc_ITS_ASV_untransformed_tax_14Oct26.csv", col_select = -1)
colnames(fun.esv)[1] <- "ESV"

# read in metadata
data <- read.csv("NEON_NcycGuildTaxa_full_data_CLR_25Oct26.csv", row.names=1)
metadata <- data[c("sampleID", "siteID", "nlcdClass")]

################################################################################################
# FUNGI
################################################################################################

####### DATA FORMATTING ############

# 1. Identify sample columns (names ending in "-" followed by digits)
sample_cols <- grep("-[0-9]+$", colnames(fun.esv), value = TRUE)

# 2. Flag ASVs unassigned to genus
#    ("unassigned" or ending in "_genus"; NA is also treated as unassigned)
unassigned_genus <- is.na(fun.esv$genus) |
  fun.esv$genus == "unassigned" |
  grepl("_genus$", fun.esv$genus)

# 3. Presence/absence matrix (ASVs x samples)
pa <- fun.esv[, sample_cols] > 0
pa[is.na(pa)] <- FALSE

# 4. Per-sample counts and proportion of ASVs unassigned to genus
prop_df <- data.frame(
  sampleID        = sample_cols,
  total_ASVs      = colSums(pa),
  unassigned_ASVs = colSums(pa[unassigned_genus, , drop = FALSE])
) %>%
  mutate(prop_unassigned = unassigned_ASVs / total_ASVs)

# 5. Join with metadata
plot_df <- prop_df %>%
  inner_join(metadata %>% select(sampleID, nlcdClass), by = "sampleID") %>%
  filter(!is.na(nlcdClass), total_ASVs > 0)

# Check that all samples matched
cat("Samples in ASV table:", length(sample_cols),
    "| matched to metadata:", nrow(plot_df), "\n")

# check distribution
hist(plot_df$prop_unassigned)

####### ANOVA AND PLOT ############

library(multcompView)  # multcompLetters()

# 1. One-way ANOVA
plot_df$nlcdClass <- factor(plot_df$nlcdClass)
aov_fit <- aov(prop_unassigned ~ nlcdClass, data = plot_df)
aov_tab <- summary(aov_fit)[[1]]
print(aov_tab)

# 2. Tukey HSD post hoc test
tuk <- TukeyHSD(aov_fit, "nlcdClass")
print(tuk)

# 3. Compact letter display
#    (multcompLetters splits comparison names on "-", so this assumes
#     nlcdClass levels contain no hyphens)
letters_vec <- multcompLetters(tuk$nlcdClass[, "p adj"], threshold = 0.05)$Letters

letters_df <- data.frame(
  nlcdClass = names(letters_vec),
  letter    = unname(letters_vec)
)

# 4. Letter positions: just above the highest point in each group
y_max <- max(plot_df$prop_unassigned, na.rm = TRUE)
label_df <- plot_df %>%
  group_by(nlcdClass) %>%
  summarise(y = max(prop_unassigned, na.rm = TRUE), .groups = "drop") %>%
  left_join(letters_df, by = "nlcdClass") %>%
  mutate(y = y + 0.04 * y_max)

# 5. Boxplot with letters and ANOVA result in the subtitle
funplot <- ggplot(plot_df, aes(x = nlcdClass, y = prop_unassigned)) +
  geom_boxplot(outlier.shape = NA, fill = "grey85") +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
  geom_text(data = label_df, aes(x = nlcdClass, y = y, label = letter),
            size = 5, fontface = "bold") +
  labs(x = "NLCD class",
       y = "Proportion of ASVs unassigned to genus",
       subtitle = paste0("ANOVA: F(", aov_tab$Df[1], ", ", aov_tab$Df[2], ") = ",
                         round(aov_tab$`F value`[1], 2),
                         ", p = ", signif(aov_tab$`Pr(>F)`[1], 3))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
funplot

################################################################################################
# BACTERIA
################################################################################################

####### DATA FORMATTING ############

# 1. Identify sample columns (names ending in "-" followed by digits)
sample_cols <- grep("-[0-9]+$", colnames(bac.esv), value = TRUE)

# 2. Flag ASVs unassigned to genus
#    ("unassigned" or ending in "_genus"; NA is also treated as unassigned)
unassigned_genus <- is.na(bac.esv$genus) |
  bac.esv$genus == "unassigned" |
  grepl("_genus$", bac.esv$genus)

# 3. Presence/absence matrix (ASVs x samples)
pa <- bac.esv[, sample_cols] > 0
pa[is.na(pa)] <- FALSE

# 4. Per-sample counts and proportion of ASVs unassigned to genus
prop_df <- data.frame(
  sampleID        = sample_cols,
  total_ASVs      = colSums(pa),
  unassigned_ASVs = colSums(pa[unassigned_genus, , drop = FALSE])
) %>%
  mutate(prop_unassigned = unassigned_ASVs / total_ASVs)

# 5. Join with metadata
plot_df <- prop_df %>%
  inner_join(metadata %>% select(sampleID, nlcdClass), by = "sampleID") %>%
  filter(!is.na(nlcdClass), total_ASVs > 0)

# Check that all samples matched
cat("Samples in ASV table:", length(sample_cols),
    "| matched to metadata:", nrow(plot_df), "\n")

# check distribution
hist(plot_df$prop_unassigned)

####### ANOVA AND PLOT ############

library(multcompView)  # multcompLetters()

# 1. One-way ANOVA
plot_df$nlcdClass <- factor(plot_df$nlcdClass)
aov_fit <- aov(prop_unassigned ~ nlcdClass, data = plot_df)
aov_tab <- summary(aov_fit)[[1]]
print(aov_tab)

# 2. Tukey HSD post hoc test
tuk <- TukeyHSD(aov_fit, "nlcdClass")
print(tuk)

# 3. Compact letter display
#    (multcompLetters splits comparison names on "-", so this assumes
#     nlcdClass levels contain no hyphens)
letters_vec <- multcompLetters(tuk$nlcdClass[, "p adj"], threshold = 0.05)$Letters

letters_df <- data.frame(
  nlcdClass = names(letters_vec),
  letter    = unname(letters_vec)
)

# 4. Letter positions: just above the highest point in each group
y_max <- max(plot_df$prop_unassigned, na.rm = TRUE)
label_df <- plot_df %>%
  group_by(nlcdClass) %>%
  summarise(y = max(prop_unassigned, na.rm = TRUE), .groups = "drop") %>%
  left_join(letters_df, by = "nlcdClass") %>%
  mutate(y = y + 0.04 * y_max)

# 5. Boxplot with letters and ANOVA result in the subtitle
bacplot <- ggplot(plot_df, aes(x = nlcdClass, y = prop_unassigned)) +
  geom_boxplot(outlier.shape = NA, fill = "grey85") +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
  geom_text(data = label_df, aes(x = nlcdClass, y = y, label = letter),
            size = 5, fontface = "bold") +
  labs(x = "NLCD class",
       y = "Proportion of ASVs unassigned to genus",
       subtitle = paste0("ANOVA: F(", aov_tab$Df[1], ", ", aov_tab$Df[2], ") = ",
                         round(aov_tab$`F value`[1], 2),
                         ", p = ", signif(aov_tab$`Pr(>F)`[1], 3))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
bacplot


ggarrange(funplot, bacplot, ncol = 1)





