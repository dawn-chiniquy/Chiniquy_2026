# Nested timecourse visualization for Figure 6
# Shows the two-stage passaging design clearly

library(data.table)
library(dplyr)
library(ggplot2)
library(ggh4x)

# Set working directory
setwd(".")

######
### Load Data 
######

all_stats_long <- read.table("data/coverM_Full_Stats_Filt.txt", header = T, sep = "\t")
genome_info <- read.table("data/Final_Genomes_Summary.tsv", header = T, sep = "\t")
metadata <- read.table("data/sample_metadata.tsv", header = T, sep = "\t")

plot_dir <- "plots/"

### Set colors for Phyla (Farrow & Ball palette)
phy_cols <- c(p__Acidobacteriota = "#444546",
              p__Actinobacteriota = "#a1c5c8",
              p__Armatimonadota = "#8d8089",
              p__Bacteroidota = "#ecc363",
              p__Firmicutes = "#998976",
              p__Gemmatimonadota = "#d65f3d",
              Unmapped = "grey",
              p__Proteobacteria = "#919f70")

######
### Prepare data for nested timecourse plot
######

# Merge genome info
all_stats_long <- merge(all_stats_long, genome_info, by = "Genome", all.x = T)
all_stats_long$Phylum <- ifelse(is.na(all_stats_long$Phylum), "Unmapped", all_stats_long$Phylum)

# Remove unmapped for coverage plot
all_stats_nounmapped <- subset(all_stats_long, Genome != "Unmapped")

# Summarize by phylum
phy_cov <- data.table(all_stats_nounmapped %>%
                        group_by(Sample, Phylum) %>%
                        summarise(coverage = sum(Coverage_Filt), .groups = "drop"))

# Merge metadata
phy_cov <- merge(phy_cov, metadata, by = "Sample")

# Filter to just the xylan timecourse samples (Bioreps 1-12, excluding 13-14 which are editing)
phy_cov_tc <- subset(phy_cov, Biorep %in% c(1, 2, 5, 6, 8, 9, 11, 12))

# Convert Orig_Timepoint to cleaner labels (7, 13, 19 -> 7, 14, 21)
phy_cov_tc$Inoc_Day <- case_when(
  phy_cov_tc$Orig_Timepoint == 7 ~ 7,
  phy_cov_tc$Orig_Timepoint == 13 ~ 14,
  phy_cov_tc$Orig_Timepoint == 19 ~ 21,
  TRUE ~ phy_cov_tc$Orig_Timepoint
)

# Create clean labels for the inoculum source
phy_cov_tc$Inoculum_Day <- factor(
  paste0("Inoc: T", phy_cov_tc$Inoc_Day),
  levels = c("Inoc: T7", "Inoc: T14", "Inoc: T21")
)

# Define high vs low Acidobacteriota bioreps
high_acido_bioreps <- c(1, 5, 6, 12)
phy_cov_tc$Acido_Group <- ifelse(phy_cov_tc$Biorep %in% high_acido_bioreps, 
                                  "High Acidobacteriota", "Low Acidobacteriota")

# Calculate relative abundance
phy_cov_tc <- phy_cov_tc %>%
  group_by(Sample) %>%
  mutate(total = sum(coverage),
         rel_abund = coverage / total) %>%
  ungroup()

# Order phyla for stacking (Acidobacteriota at bottom)
phy_order <- c("p__Acidobacteriota" = 1, "p__Firmicutes" = 2, "p__Armatimonadota" = 3, 
               "p__Bacteroidota" = 4, "p__Actinobacteriota" = 5, "p__Proteobacteria" = 6)
phy_cov_tc$phy_num <- phy_order[phy_cov_tc$Phylum]

# Calculate stacking positions
phy_cov_tc <- phy_cov_tc %>%
  arrange(Sample, phy_num) %>%
  group_by(Sample) %>%
  mutate(ymax = cumsum(rel_abund),
         ymin = lag(ymax, default = 0)) %>%
  ungroup()

######
### Create complete grid to handle missing samples
######

# Get unique combinations that SHOULD exist
all_bioreps <- unique(phy_cov_tc$Biorep)
all_inocs <- c("Inoc: T7", "Inoc: T14", "Inoc: T21")
all_timepoints <- c(7, 14, 21)

# Create x position based on Timepoint (fixed positions: 1, 2, 3)
phy_cov_tc$x_pos <- case_when(
  phy_cov_tc$Timepoint == 7 ~ 1,
  phy_cov_tc$Timepoint == 14 ~ 2,
  phy_cov_tc$Timepoint == 21 ~ 3
)

######
### Plot with nested facets showing the two-stage design
######

# Create nice biorep labels
phy_cov_tc$Biorep_Label <- paste0("Biorep ", phy_cov_tc$Biorep)
phy_cov_tc$Biorep_Label <- factor(phy_cov_tc$Biorep_Label, 
                                   levels = paste0("Biorep ", c(1, 2, 5, 6, 8, 9, 11, 12)))

# Plot with nested facets: Biorep on top, Inoculum source below
p_nested <- ggplot(phy_cov_tc) +
  geom_rect(aes(xmin = x_pos - 0.4, xmax = x_pos + 0.4, 
                ymin = ymin, ymax = ymax, fill = Phylum),
            color = "black", linewidth = 0.2) +
  scale_fill_manual(values = phy_cols, name = "Phylum") +
  scale_x_continuous(breaks = 1:3, labels = c("7", "14", "21"), limits = c(0.5, 3.5)) +
  facet_nested(. ~ Biorep_Label + Inoculum_Day, 
               scales = "free_x",
               nest_line = element_line(linewidth = 0.5)) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 8),
    strip.text = element_text(size = 9, face = "bold"),
    panel.spacing.x = unit(0.1, "lines"),
    legend.position = "bottom"
  ) +
  xlab("Day (Stage 2)") + 
  ylab("Relative Abundance")

ggsave(paste0(plot_dir, "06_Fig6_NestedTimecourse.pdf"), 
       plot = p_nested, width = 16, height = 6, dpi = 300)

######
### Alternative: Color-coded by high/low Acidobacteriota selection
######

# Add visual indicator for high vs low Acidobacteriota bioreps
phy_cov_tc$Biorep_Acido <- paste0(phy_cov_tc$Biorep, 
                                   ifelse(phy_cov_tc$Biorep %in% high_acido_bioreps, "*", ""))
phy_cov_tc$Biorep_Acido_Label <- paste0("Biorep ", phy_cov_tc$Biorep_Acido)
phy_cov_tc$Biorep_Acido_Label <- factor(phy_cov_tc$Biorep_Acido_Label, 
                                         levels = paste0("Biorep ", c("1*", "2", "5*", "6*", "8", "9", "11", "12*")))

p_nested_marked <- ggplot(phy_cov_tc) +
  geom_rect(aes(xmin = x_pos - 0.4, xmax = x_pos + 0.4, 
                ymin = ymin, ymax = ymax, fill = Phylum),
            color = "black", linewidth = 0.2) +
  scale_fill_manual(values = phy_cols, name = "Phylum") +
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
    legend.direction = "vertical"
  ) +
  xlab("Day (Stage 2)") + 
  ylab("Relative Abundance") +
  guides(fill = guide_legend(ncol = 1)) +
  labs(caption = "* = High Acidobacteriota abundance in source community (Bioreps 1, 5, 6, 12)")

ggsave(paste0(plot_dir, "06_Fig6_NestedTimecourse_marked.pdf"), 
       plot = p_nested_marked, width = 17, height = 5, dpi = 300)

######
### Separate panels by High/Low Acidobacteriota
######

p_split <- ggplot(phy_cov_tc) +
  geom_rect(aes(xmin = x_pos - 0.4, xmax = x_pos + 0.4, 
                ymin = ymin, ymax = ymax, fill = Phylum),
            color = "black", linewidth = 0.2) +
  scale_fill_manual(values = phy_cols, name = "Phylum") +
  scale_x_continuous(breaks = 1:3, labels = c("7", "14", "21"), limits = c(0.5, 3.5)) +
  facet_nested(Acido_Group ~ Biorep + Inoculum_Day, 
               scales = "free_x",
               nest_line = element_line(linewidth = 0.5)) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 7),
    strip.text = element_text(size = 8),
    panel.spacing.x = unit(0.1, "lines"),
    legend.position = "bottom"
  ) +
  xlab("Day (Stage 2)") + 
  ylab("Relative Abundance")

ggsave(paste0(plot_dir, "06_Fig6_NestedTimecourse_split.pdf"), 
       plot = p_split, width = 16, height = 8, dpi = 300)

######
### Single biorep example for clarity
######

phy_cov_br1 <- subset(phy_cov_tc, Biorep == 1)

p_single <- ggplot(phy_cov_br1) +
  geom_rect(aes(xmin = x_pos - 0.4, xmax = x_pos + 0.4, 
                ymin = ymin, ymax = ymax, fill = Phylum),
            color = "black", linewidth = 0.3) +
  scale_fill_manual(values = phy_cols, name = "Phylum") +
  scale_x_continuous(breaks = 1:3, labels = c("7", "14", "21"), limits = c(0.5, 3.5)) +
  facet_wrap(~ Inoculum_Day, nrow = 1) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 10),
    strip.text = element_text(size = 11, face = "bold"),
    strip.background = element_rect(fill = "grey90"),
    legend.position = "right"
  ) +
  xlab("Day (Stage 2 growth)") + 
  ylab("Relative Abundance") +
  ggtitle("Biorep 1: Three inocula from Stage 1, each regrown over 21 days")

ggsave(paste0(plot_dir, "06_Fig6_Biorep1_Example.pdf"), 
       plot = p_single, width = 10, height = 4, dpi = 300)

print("Plots saved to plots/ directory:")
print("  06_Fig6_NestedTimecourse.pdf - All bioreps with nested facets")
print("  06_Fig6_NestedTimecourse_marked.pdf - Same but with * marking high-Acidobacteriota bioreps")
print("  06_Fig6_NestedTimecourse_split.pdf - Split into High/Low Acidobacteriota rows")
print("  06_Fig6_Biorep1_Example.pdf - Single biorep example for clarity")
