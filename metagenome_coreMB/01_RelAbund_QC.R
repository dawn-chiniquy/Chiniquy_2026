# Set working dir to script location (when run via Rscript)
args <- commandArgs(trailingOnly = FALSE)
idx <- grep("--file=", args)
if (length(idx) > 0) setwd(dirname(normalizePath(sub("^--file=", "", args[idx]))))

######
### Load Libraries 
######

library(data.table)
library(dplyr)
library(ggplot2)



######
### Load Data 
######

### Read in Data 
counts_wide <- read.table("data/coverM_Counts_Wide_Filt.txt", header = T, sep = "\t")
all_stats_long <- read.table("data/coverM_Full_Stats_Filt.txt", header = T, sep ="\t")
genome_info <- read.table("data/Final_Genomes_Summary.tsv", header = T, sep = "\t")
metadata <- read.table("data/sample_metadata.tsv", header = T, sep = "\t")
coverM_summary <- read.table("data/coverM_Summary.txt", header = T, sep = "\t")

### Directories to save plots
plot_dir <- "plots/"




######
### Plot Mapping Rate Summary
######

p_map <- ggplot(coverM_summary, aes(x = "Foo", y = Map_Frac_Filt)) +
  geom_jitter(width = 0.15, shape = 21, fill = "steelblue4", color = "white", size = 4, alpha = 0.7) +
  geom_boxplot(fill = NA) +
  ylim(c(0,1)) +
  ylab("Fraction Mapped to Genomes (%)") +
  theme_bw() +
  coord_flip()
ggsave(paste0(plot_dir, "01_plot0_MapRate.pdf"), plot = p_map, width = 5, height = 3, dpi = 300, units = "in")



######
### Plot Relative Abundances of Phyla
######

### Assess counts of Phyla
plyr::count(genome_info$Genus)


### Set colors for Phyla (Farrow & Ball palette)
phy_cols <- c(p__Acidobacteriota = "#444546",   # Off-Black
              p__Actinobacteriota = "#a1c5c8",  # Blue Ground
              p__Armatimonadota = "#8d8089",    # Brassica
              p__Bacteroidota = "#ecc363",      # Babouche
              p__Firmicutes = "#998976",        # Mouse's Back
              p__Gemmatimonadota = "#d65f3d",   # Charlotte's Locks
              Unmaped = "grey",
              p__Proteobacteria = "#919f70")    # Yeabridge Green


### Set up data for plotting - Plot All Counts

  ## Merge in genome info
  all_stats_long <- merge(all_stats_long, genome_info, by = "Genome", all.x = T)

  ## Fix phylum names for unmapped reads
  all_stats_long$Phylum <- ifelse(is.na(all_stats_long$Phylum == T), "Unmaped", all_stats_long$Phylum)
  
  ## Summarize Phylum counts per sample
  phy_counts_plot <- data.table(all_stats_long %>%
                                  group_by(Sample,Phylum) %>%
                                  summarise(obs = sum(Counts_Filt != 0),
                                            counts = sum(Counts_Filt)))
  
  ## Merge in sample metadata
  phy_counts_plot <- merge(phy_counts_plot, metadata, by = "Sample")

  ## Calculate relative abundance and cumulative positions for stacking
  ## Order: Acidobacteriota at bottom (drawn first)
  phy_order <- c("p__Acidobacteriota" = 1, "p__Firmicutes" = 2, "p__Armatimonadota" = 3, 
                 "p__Bacteroidota" = 4, "p__Actinobacteriota" = 5, "p__Proteobacteria" = 6)
  phy_counts_plot$phy_num <- phy_order[phy_counts_plot$Phylum]
  
  phy_counts_plot <- phy_counts_plot %>%
    group_by(Sample) %>%
    mutate(total = sum(counts),
           rel_abund = counts / total) %>%
    ungroup() %>%
    arrange(Sample, phy_num) %>%
    group_by(Sample) %>%
    mutate(ymax = cumsum(rel_abund),
           ymin = lag(ymax, default = 0)) %>%
    ungroup() %>%
    arrange(Biorep, Timepoint, Sample) %>%
    mutate(x_num = as.numeric(factor(Sample, levels = unique(Sample))))

### Plot relative abundance of counts - facet by biorep
p1 <- ggplot(phy_counts_plot) +
  geom_rect(aes(xmin = x_num - 0.4, xmax = x_num + 0.4, ymin = ymin, ymax = ymax, fill = Phylum),
            color = "black", linewidth = 0.2) +
  scale_fill_manual(values = phy_cols, name = "Phylum") +
  scale_x_continuous(breaks = unique(phy_counts_plot$x_num), 
                     labels = unique(phy_counts_plot$Sample)) +
  facet_wrap(. ~ Biorep, scales = "free_x") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  xlab(NULL) + ylab("Relative Abundance")
ggsave(paste0(plot_dir,"01_plot1_RelAbund_Counts.pdf"), plot = p1, width = 12 , height = 16, dpi = 300, units = "in")


### Set up data for plotting - Plot Coverage

## Remove all rows for "Unmapped"
all_stats_long_nounmapped <- subset(all_stats_long, Genome != "Unmapped")

## Summarize Phylum counts per sample
phy_cov_plot <- data.table(all_stats_long_nounmapped %>%
                            group_by(Sample,Phylum) %>%
                            summarise(obs = sum(Coverage_Filt != 0),
                                      coverage = sum(Coverage_Filt)))

## Merge in sample metadata
phy_cov_plot <- merge(phy_cov_plot, metadata, by = "Sample")

## Calculate relative abundance and cumulative positions for stacking
## Order: Acidobacteriota at bottom (drawn first)
phy_order <- c("p__Acidobacteriota" = 1, "p__Firmicutes" = 2, "p__Armatimonadota" = 3, 
               "p__Bacteroidota" = 4, "p__Actinobacteriota" = 5, "p__Proteobacteria" = 6)
phy_cov_plot$phy_num <- phy_order[phy_cov_plot$Phylum]

phy_cov_plot <- phy_cov_plot %>%
  group_by(Sample) %>%
  mutate(total = sum(coverage),
         rel_abund = coverage / total) %>%
  ungroup() %>%
  arrange(Sample, phy_num) %>%
  group_by(Sample) %>%
  mutate(ymax = cumsum(rel_abund),
         ymin = lag(ymax, default = 0)) %>%
  ungroup() %>%
  arrange(Biorep, Timepoint, Sample) %>%
  mutate(x_num = as.numeric(factor(Sample, levels = unique(Sample))))

### Plot relative abundance of coverage - facet by biorep
p2 <- ggplot(phy_cov_plot) +
  geom_rect(aes(xmin = x_num - 0.4, xmax = x_num + 0.4, ymin = ymin, ymax = ymax, fill = Phylum),
            color = "black", linewidth = 0.2) +
  scale_fill_manual(values = phy_cols, name = "Phylum") +
  scale_x_continuous(breaks = unique(phy_cov_plot$x_num), 
                     labels = unique(phy_cov_plot$Sample)) +
  facet_wrap(. ~ Biorep, scales = "free_x") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  xlab(NULL) + ylab("Relative Abundance")
ggsave(paste0(plot_dir,"01_plot2_RelAbund_Coverage.pdf"), plot = p2, width = 12 , height = 16, dpi = 300, units = "in")


### Plot relative abundance of coverage - Just Stocks
ggplot(subset(phy_cov_plot, Biorep %in% c(13,14) & Preservation_Type == "GL30"), aes(x = reorder(Sample, Timepoint), y = coverage, fill = Phylum)) +
  geom_bar(stat = "identity", color = "black", position = "fill", size = 0.2) +
  scale_fill_manual(values = phy_cols) +
  facet_wrap(. ~ Biorep, scales = "free_x") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  xlab(NULL)




### Plot Based on Class Taxonomic Level

  ## Summarize Class counts per sample
  cls_cov_plot <- data.table(all_stats_long_nounmapped %>%
                               group_by(Sample,Class) %>%
                               summarise(obs = sum(Coverage_Filt != 0),
                                         coverage = sum(Coverage_Filt)))

  ## Merge in sample metadata
  cls_cov_plot <- merge(cls_cov_plot, metadata, by = "Sample")


### Class colors (shades of Yeabridge green for Alpha/Gammaproteobacteria etc)
class_cols <- c(c__Acidobacteriae = "#444546",
                c__Actinomycetia = "#a1c5c8",
                c__Thermoleophilia = "#7997a1",
                c__Alphaproteobacteria = "#dfe3d5",  # Rhizobia
                c__Gammaproteobacteria = "#cad0ba",  # Massilia
                c__Armatimonadia = "#8d8089",
                c__Bacilli = "#ecc363",              # Gryllotalpicola (Firmicutes)
                c__Bacteroidia = "#ecc363")          # Babouche

### Plot relative abundance of coverage - facet by biorep
p3 <- ggplot(cls_cov_plot, aes(x = reorder(Sample, Timepoint), y = coverage, fill = Class)) +
  geom_bar(stat = "identity", color = "black", position = "fill", size = 0.2) +
  scale_fill_manual(values = class_cols) +
  facet_wrap(. ~ Biorep, scales = "free_x") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  xlab(NULL)
ggsave(paste0(plot_dir,"01b_plot2_RelAbund_Coverage.pdf"), plot = p3, width = 12 , height = 16, dpi = 300, units = "in")



