# Nested timecourse visualization - GENUS LEVEL
# Shows the two-stage passaging design with genus-level resolution

library(data.table)
library(dplyr)
library(ggplot2)
library(ggh4x)
library(RColorBrewer)

# Set working directory
setwd(".")

######
### Load Data 
######

all_stats_long <- read.table("data/coverM_Full_Stats_Filt.txt", header = T, sep = "\t")
genome_info <- read.table("data/Final_Genomes_Summary.tsv", header = T, sep = "\t")
metadata <- read.table("data/sample_metadata.tsv", header = T, sep = "\t")

plot_dir <- "plots/"

######
### Prepare data for nested timecourse plot
######

# Merge genome info
all_stats_long <- merge(all_stats_long, genome_info, by = "Genome", all.x = T)

# Label unknown genera by their family name
all_stats_long$Genus <- ifelse(
  is.na(all_stats_long$Genus) | all_stats_long$Genus == "" | all_stats_long$Genus == "g__",
  paste0("Unclassified (", gsub("f__", "", all_stats_long$Family), ")"),
  all_stats_long$Genus
)

# Remove unmapped for coverage plot
all_stats_nounmapped <- subset(all_stats_long, Genome != "Unmapped")

# Summarize by genus
genus_cov <- data.table(all_stats_nounmapped %>%
                          group_by(Sample, Genus, Phylum) %>%
                          summarise(coverage = sum(Coverage_Filt), .groups = "drop"))

# Merge metadata
genus_cov <- merge(genus_cov, metadata, by = "Sample")

# Filter to just the xylan timecourse samples (Bioreps 1-12, excluding 13-14 which are editing)
genus_cov_tc <- subset(genus_cov, Biorep %in% c(1, 2, 5, 6, 8, 9, 11, 12))

# Convert Orig_Timepoint to cleaner labels (7, 13, 19 -> 7, 14, 21)
genus_cov_tc$Inoc_Day <- case_when(
  genus_cov_tc$Orig_Timepoint == 7 ~ 7,
  genus_cov_tc$Orig_Timepoint == 13 ~ 14,
  genus_cov_tc$Orig_Timepoint == 19 ~ 21,
  TRUE ~ genus_cov_tc$Orig_Timepoint
)

# Create clean labels for the inoculum source
genus_cov_tc$Inoculum_Day <- factor(
  paste0("Inoc: T", genus_cov_tc$Inoc_Day),
  levels = c("Inoc: T7", "Inoc: T14", "Inoc: T21")
)

# Define high vs low Acidobacteriota bioreps
high_acido_bioreps <- c(1, 5, 6, 12)

# Calculate relative abundance
genus_cov_tc <- genus_cov_tc %>%
  group_by(Sample) %>%
  mutate(total = sum(coverage),
         rel_abund = coverage / total) %>%
  ungroup()

# Find top 20 most abundant genera by total coverage
genus_total_abund <- genus_cov_tc %>%
  group_by(Genus) %>%
  summarise(total_cov = sum(coverage), .groups = "drop") %>%
  arrange(desc(total_cov))

# Keep only top 25 genera
genera_to_keep <- head(genus_total_abund$Genus, 25)

# Recode low-abundance genera as "Other"
genus_cov_tc$Genus_Grouped <- ifelse(genus_cov_tc$Genus %in% genera_to_keep, 
                                      as.character(genus_cov_tc$Genus), 
                                      "Other")

# Reaggregate data with "Other" category
genus_cov_tc <- genus_cov_tc %>%
  group_by(Sample, Genus_Grouped, Phylum) %>%
  summarise(coverage = sum(coverage),
            Biorep = first(Biorep),
            Orig_Timepoint = first(Orig_Timepoint),
            Timepoint = first(Timepoint),
            .groups = "drop") %>%
  rename(Genus = Genus_Grouped)

# Recalculate relative abundance after grouping
genus_cov_tc <- genus_cov_tc %>%
  group_by(Sample) %>%
  mutate(total = sum(coverage),
         rel_abund = coverage / total) %>%
  ungroup()

# Re-merge metadata for new grouped data
genus_cov_tc <- genus_cov_tc %>%
  mutate(
    Inoc_Day = case_when(
      Orig_Timepoint == 7 ~ 7,
      Orig_Timepoint == 13 ~ 14,
      Orig_Timepoint == 19 ~ 21,
      TRUE ~ Orig_Timepoint
    ),
    Inoculum_Day = factor(
      paste0("Inoc: T", Inoc_Day),
      levels = c("Inoc: T7", "Inoc: T14", "Inoc: T21")
    )
  )

# Get total abundance per genus to order them (excluding "Other" for now)
genus_totals <- genus_cov_tc %>%
  filter(Genus != "Other") %>%
  group_by(Genus, Phylum) %>%
  summarise(total_cov = sum(coverage), .groups = "drop") %>%
  arrange(Phylum, desc(total_cov))

# We'll add "Other" at the very end of the order

######
### Create color palette - Phylum-based with Farrow & Ball inspired muted tones
### Proteobacteria gets VERY different colors since there are many genera
### Legend will be grouped by phylum with Acidobacteriota at bottom
######

# Define VERY distinct colors for each phylum
phylum_palettes <- list(
  "p__Acidobacteriota" = c(
    "#2b2b2b",   # Off-Black
    "#444546",   # Railings
    "#5e5e5e"    # Down Pipe
  ),
  "p__Actinobacteriota" = c(
    "#6aa3a8",   # Primary blue (user specified)
    "#a1c5c8",   # Blue Ground
    "#3d5c6c",   # Hague Blue
    "#c4d4dc",   # Borrowed Light
    "#7b9bab",   # Parma Gray
    "#8fb4c4",   # Lulworth Blue
    "#2a4a5a",   # Stiffkey Blue
    "#b8d0d8"    # Skylight
  ),
  # Proteobacteria - VERY different colors: pure greens, yellow-greens, blue-greens
  "p__Proteobacteria" = c(
    "#2e7d32",   # Pure forest green
    "#8bc34a",   # Yellow-green / lime
    "#00695c",   # Teal / blue-green
    "#9ccc65",   # Light yellow-green
    "#1b5e20",   # Dark pure green
    "#aed581",   # Pale lime
    "#004d40",   # Deep teal
    "#c5e1a5",   # Very light yellow-green
    "#388e3c",   # Medium pure green
    "#689f38",   # Olive-lime
    "#26a69a",   # Aqua/teal
    "#81c784"    # Light pure green
  ),
  "p__Firmicutes" = c(
    "#ecc363",   # Babouche
    "#d4a843",   # India Yellow
    "#c49464",   # Sudbury Yellow muted
    "#e8d4a4"    # Hay
  ),
  "p__Bacteroidota" = c(
    "#8c545c",   # Deep rose
    "#c4848c",   # Cinder Rose
    "#a46474",   # Rangwali
    "#e4b4bc",   # Middleton Pink
    "#d4a4ac",   # Peignoir
    "#b47484",   # Sulking Room Pink
    "#946474"    # Preference Red
  ),
  "p__Armatimonadota" = c(
    "#f7e5bb",   # Light yellow/cream (user specified)
    "#efe0b0",   # Slightly darker cream
    "#e8d8a5"    # Warmer cream
  ),
  "p__Gemmatimonadota" = c(
    "#d65f3d",   # Charlotte's Locks
    "#b4543c"    # Red Earth
  )
)

# Order phyla so Acidobacteriota comes FIRST in stacking (drawn at bottom)
# but LAST in legend
# For stacking: Acidobacteriota first (bottom), others on top
phylum_order_stacking <- c("p__Acidobacteriota", "p__Actinobacteriota", "p__Armatimonadota", 
                           "p__Bacteroidota", "p__Firmicutes", "p__Gemmatimonadota", 
                           "p__Proteobacteria")

# For legend display: Acidobacteriota last (at bottom of legend)
phylum_order_legend <- c("p__Actinobacteriota", "p__Armatimonadota", "p__Bacteroidota", 
                         "p__Firmicutes", "p__Gemmatimonadota", "p__Proteobacteria",
                         "p__Acidobacteriota")

# Reorder genus_totals by STACKING order (Acidobacteriota first = bottom of chart)
genus_totals$Phylum <- factor(genus_totals$Phylum, levels = phylum_order_stacking)
genus_totals <- genus_totals %>% arrange(Phylum, desc(total_cov))

# Update genus_order based on stacking order (ensure unique)
genus_order <- unique(genus_totals$Genus)

# Create genus colors based on phylum
genus_colors <- c()
for (phy in phylum_order_stacking) {
  genera_in_phy <- genus_totals$Genus[genus_totals$Phylum == phy]
  n_genera_phy <- length(genera_in_phy)
  
  if (n_genera_phy > 0) {
    if (phy %in% names(phylum_palettes)) {
      pal <- phylum_palettes[[phy]]
      if (n_genera_phy <= length(pal)) {
        shades <- pal[1:n_genera_phy]
      } else {
        shades <- colorRampPalette(pal)(n_genera_phy)
      }
    } else {
      shades <- colorRampPalette(c("#998976", "#c5b9a9", "#8c7c6c"))(n_genera_phy)
    }
    names(shades) <- genera_in_phy
    genus_colors <- c(genus_colors, shades)
  }
}

# Handle unknown genera
unknown_genera <- genus_totals$Genus[is.na(genus_totals$Phylum)]
if (length(unknown_genera) > 0) {
  unknown_shades <- colorRampPalette(c("#998976", "#c5b9a9"))(length(unknown_genera))
  names(unknown_shades) <- unknown_genera
  genus_colors <- c(genus_colors, unknown_shades)
}

# Add "Other" at the end with grey color
genus_order <- c(genus_order, "Other")
genus_colors <- c(genus_colors, "Other" = "#b0b0b0")

# Override specific genera to match previous figures

# Proteobacteria - muted greens from previous charts
if ("g__Sphingomonas" %in% names(genus_colors)) genus_colors["g__Sphingomonas"] <- "#dfe3d5"
if ("g__Sphingomonas_I" %in% names(genus_colors)) genus_colors["g__Sphingomonas_I"] <- "#d0d8c5"
if ("g__Pseudomonas_E" %in% names(genus_colors)) genus_colors["g__Pseudomonas_E"] <- "#cad0ba"
if ("g__Bradyrhizobium" %in% names(genus_colors)) genus_colors["g__Bradyrhizobium"] <- "#b4be9e"
if ("g__Rhizobium" %in% names(genus_colors)) genus_colors["g__Rhizobium"] <- "#9fab82"
if ("g__Massilia" %in% names(genus_colors)) genus_colors["g__Massilia"] <- "#8a9966"
if ("g__Paraburkholderia" %in% names(genus_colors)) genus_colors["g__Paraburkholderia"] <- "#6e7a52"
if ("g__Caballeronia" %in% names(genus_colors)) genus_colors["g__Caballeronia"] <- "#6e7a52"
# Other Proteobacteria - more muted greens
if ("g__Mesorhizobium" %in% names(genus_colors)) genus_colors["g__Mesorhizobium"] <- "#a8b898"
if ("g__Variovorax" %in% names(genus_colors)) genus_colors["g__Variovorax"] <- "#c5cdb5"
if ("g__Ramlibacter" %in% names(genus_colors)) genus_colors["g__Ramlibacter"] <- "#7a8a6a"
if ("g__Phenylobacterium" %in% names(genus_colors)) genus_colors["g__Phenylobacterium"] <- "#949f84"

# Bacteroidota - yellows/creams
if ("g__Mucilaginibacter" %in% names(genus_colors)) genus_colors["g__Mucilaginibacter"] <- "#ecc363"
if ("g__Niastella" %in% names(genus_colors)) genus_colors["g__Niastella"] <- "#f7e5bb"
if ("g__Flavisolibacter" %in% names(genus_colors)) genus_colors["g__Flavisolibacter"] <- "#e8d4a4"

# Firmicutes - pink/mauve
if ("g__Paenibacillus_E" %in% names(genus_colors)) genus_colors["g__Paenibacillus_E"] <- "#bf7a8f"

# Armatimonadota - light yellow/cream
if ("g__Capsulimonas" %in% names(genus_colors)) genus_colors["g__Capsulimonas"] <- "#f7e5bb"

# Refactor Genus in data to match new order
genus_cov_tc$Genus <- factor(genus_cov_tc$Genus, levels = genus_order)
genus_cov_tc$genus_num <- as.numeric(genus_cov_tc$Genus)

# Calculate stacking positions (now that genus_num is defined)
genus_cov_tc <- genus_cov_tc %>%
  arrange(Sample, genus_num) %>%
  group_by(Sample) %>%
  mutate(ymax = cumsum(rel_abund),
         ymin = lag(ymax, default = 0)) %>%
  ungroup()

# Create x position based on Timepoint (fixed positions: 1, 2, 3)
genus_cov_tc$x_pos <- case_when(
  genus_cov_tc$Timepoint == 7 ~ 1,
  genus_cov_tc$Timepoint == 14 ~ 2,
  genus_cov_tc$Timepoint == 21 ~ 3
)

######
### Plot with nested facets showing the two-stage design
######

# Add visual indicator for high vs low Acidobacteriota bioreps
genus_cov_tc$Biorep_Acido <- paste0(genus_cov_tc$Biorep, 
                                     ifelse(genus_cov_tc$Biorep %in% high_acido_bioreps, "*", ""))
genus_cov_tc$Biorep_Acido_Label <- paste0("Biorep ", genus_cov_tc$Biorep_Acido)
genus_cov_tc$Biorep_Acido_Label <- factor(genus_cov_tc$Biorep_Acido_Label, 
                                           levels = paste0("Biorep ", c("1*", "2", "5*", "6*", "8", "9", "11", "12*")))

# Clean up genus names for legend (remove g__ prefix)
genus_cov_tc$Genus_Clean <- gsub("^g__", "", as.character(genus_cov_tc$Genus))
genus_cov_tc$Genus_Clean[genus_cov_tc$Genus_Clean == ""] <- "Unknown"

# Create LEGEND order (Acidobacteriota at bottom of legend)
# First, reorder genus_totals by legend phylum order
genus_totals_legend <- genus_totals
genus_totals_legend$Phylum <- factor(genus_totals_legend$Phylum, levels = phylum_order_legend)
genus_totals_legend <- genus_totals_legend %>% arrange(Phylum, desc(total_cov))
genus_order_legend <- c(unique(genus_totals_legend$Genus), "Other")

# Create ordered factor for Genus_Clean to match legend ordering
genus_clean_order <- gsub("^g__", "", genus_order_legend)
genus_clean_order[genus_clean_order == ""] <- "Unknown"
genus_clean_order <- unique(genus_clean_order)
genus_cov_tc$Genus_Clean <- factor(genus_cov_tc$Genus_Clean, levels = genus_clean_order)

# Update color names to match cleaned genus names
names(genus_colors) <- gsub("^g__", "", names(genus_colors))
names(genus_colors)[names(genus_colors) == ""] <- "Unknown"

p_genus <- ggplot(genus_cov_tc) +
  geom_rect(aes(xmin = x_pos - 0.4, xmax = x_pos + 0.4, 
                ymin = ymin, ymax = ymax, fill = Genus_Clean),
            color = "black", linewidth = 0.1) +
  scale_fill_manual(values = genus_colors, name = "Genus") +
  scale_x_continuous(breaks = 1:3, labels = c("7", "14", "21"), limits = c(0.5, 3.5)) +
  facet_nested(. ~ Biorep_Acido_Label + Inoculum_Day, 
               scales = "free_x",
               nest_line = element_line(linewidth = 0.5)) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 8),
    strip.text = element_text(size = 9, face = "bold"),
    panel.spacing.x = unit(0.1, "lines"),
    legend.position = "right",
    legend.direction = "vertical",
    legend.text = element_text(size = 7),
    legend.key.size = unit(0.4, "cm")
  ) +
  xlab("Day (Stage 2)") + 
  ylab("Relative Abundance") +
  guides(fill = guide_legend(ncol = 2)) +
  labs(caption = "* = High Acidobacteriota abundance in source community (Bioreps 1, 5, 6, 12)")

ggsave(paste0(plot_dir, "07_Fig6_Genus_NestedTimecourse.pdf"), 
       plot = p_genus, width = 20, height = 6, dpi = 300)

print("Genus-level plot saved to plots/07_Fig6_Genus_NestedTimecourse.pdf")
