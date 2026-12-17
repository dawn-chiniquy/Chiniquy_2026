# Phylogenetic tree colored by genus
# Uses same color palette as the genus-level relative abundance plot

library(ape)
library(ggtree)
library(ggtreeExtra)
library(ggplot2)
library(dplyr)

setwd(".")

######
### Load Data
######

tree <- read.tree("05_Phylogenetic_Tree/taxonomy_tree.nwk")
genome_info <- read.table("data/Final_Genomes_Summary.tsv", header = T, sep = "\t")

plot_dir <- "plots/"

######
### Prepare genus labels with same naming as relative abundance plot
######

# Label unknown genera by their family name (same as rel abund plot)
genome_info$Genus_Label <- ifelse(
  is.na(genome_info$Genus) | genome_info$Genus == "" | genome_info$Genus == "g__",
  paste0("Unclassified (", gsub("f__", "", genome_info$Family), ")"),
  genome_info$Genus
)

# Clean genus names (remove g__ prefix)
genome_info$Genus_Clean <- gsub("^g__", "", genome_info$Genus_Label)

# Create lookup table - handle period vs underscore mismatch
# Tree uses underscores, genome_info may use periods
genome_info$Genome_tree <- gsub("\\.", "_", genome_info$Genome)
genus_lookup <- setNames(genome_info$Genus_Clean, genome_info$Genome_tree)
phylum_lookup <- setNames(genome_info$Phylum, genome_info$Genome_tree)

######
### Define genus colors (same as relative abundance plot)
######

genus_colors <- c(
  # Acidobacteriota (black/gray)
  "Terriglobus_A" = "#2b2b2b",
  
  # Actinobacteriota (blues)
  "Paenarthrobacter" = "#6aa3a8",
  "Microbacterium" = "#a1c5c8",
  "Leifsonia" = "#3d5c6c",
  "Nocardioides" = "#c4d4dc",
  "Pseudarthrobacter" = "#7b9bab",
  "Mycobacterium" = "#8fb4c4",
  "Arthrobacter_K" = "#2a4a5a",
  "Baekduia" = "#b8d0d8",
  
 # Armatimonadota (light yellow/cream)
  "Capsulimonas" = "#f7e5bb",
  
  # Bacteroidota (yellows/pinks)
  "Mucilaginibacter" = "#ecc363",
  "Niastella" = "#f7e5bb",
  "Flavisolibacter" = "#e8d4a4",
  "Flavipsychrobacter" = "#d4c494",
  "Segetibacter" = "#c4b484",
  
  # Firmicutes (pink/mauve)
  "Paenibacillus_E" = "#bf7a8f",
  
  # Gemmatimonadota (orange)
  "Puia" = "#d65f3d",
  
  # Proteobacteria (greens - muted)
  "Sphingomonas" = "#dfe3d5",
  "Sphingomonas_I" = "#d0d8c5",
  "Pseudomonas_E" = "#cad0ba",
  "Bradyrhizobium" = "#b4be9e",
  "Rhizobium" = "#9fab82",
  "Massilia" = "#8a9966",
  "Paraburkholderia" = "#6e7a52",
  "Caballeronia" = "#6e7a52",
  "Mesorhizobium" = "#a8b898",
  "Variovorax" = "#c5cdb5",
  "Ramlibacter" = "#7a8a6a",
  "Phenylobacterium" = "#949f84",
  "Inquilinus" = "#bcc4ac",
  "Rhizomicrobium" = "#8a9a7a",
  "CAIMXF01" = "#a4ac94",
  "Caulobacter" = "#9aa88a",
  "BOG-938" = "#7a8a6a",
  "Kaistia" = "#aab49a",
  "Bosea" = "#949c84",
  "Tardiphaga" = "#b4bc9c",
  "Devosia_A" = "#a0a890",
  "Labrys" = "#8a9278",
  "Reyranella" = "#c0c8b0",
  "U87765" = "#9ca48c",
  "FKL33" = "#b0b898",
  "Noviherbaspirillum_A" = "#a8b090",
  
  # Unclassified genera
  "Unclassified (Chitinophagaceae)" = "#d4a4ac",
  "Unclassified (Burkholderiaceae)" = "#aab89a",
  "Unclassified (Beijerinckiaceae)" = "#b4bc9c",
  
  # Other/fallback
  "Other" = "#b0b0b0"
)

######
### Map genera to tree tips
######

tip_genera <- genus_lookup[tree$tip.label]
tip_phyla <- phylum_lookup[tree$tip.label]

# Create data frame for ggtree
tip_data <- data.frame(
  label = tree$tip.label,
  Genus = tip_genera,
  Phylum = tip_phyla,
  stringsAsFactors = FALSE
)

# Mark unclassified/novel genera for highlighting
tip_data$is_unclassified <- grepl("^Unclassified", tip_data$Genus)

# Handle any genera not in the color palette
missing_genera <- setdiff(unique(tip_data$Genus), names(genus_colors))
if (length(missing_genera) > 0) {
  cat("Genera without assigned colors (will use gray):\n")
  print(missing_genera)
  for (g in missing_genera) {
    genus_colors[g] <- "#a0a0a0"
  }
}

######
### Create circular tree with color strip on outside (iTOL style)
######

# Base circular tree
p_base <- ggtree(tree, layout = "circular", size = 0.3) %<+% tip_data

# Add colored strip on outside using geom_tile at tips
# Add asterisk markers for unclassified genera
p_tree <- p_base +
  geom_fruit(
    geom = geom_tile,
    mapping = aes(y = label, fill = Genus),
    width = 0.02,
    offset = 0.05
  ) +
  geom_fruit(
    data = subset(tip_data, is_unclassified),
    geom = geom_point,
    mapping = aes(y = label),
    shape = 8,  # asterisk shape
    size = 2,
    color = "black",
    offset = 0.12
  ) +
  scale_fill_manual(values = genus_colors, name = "Genus") +
  theme(
    legend.position = "right",
    legend.text = element_text(size = 6),
    legend.key.size = unit(0.3, "cm")
  ) +
  guides(fill = guide_legend(ncol = 2)) +
  labs(caption = "* = Novel genus (unclassified at genus level)")

ggsave(paste0(plot_dir, "08_Tree_Genus_Circular.pdf"), 
       plot = p_tree, width = 14, height = 10, dpi = 300)

######
### Alternative: Rectangular tree with tip labels
######

p_tree_rect <- ggtree(tree, layout = "rectangular") %<+% tip_data +
  geom_tippoint(aes(color = Genus), size = 1.5) +
  geom_tiplab(size = 1.5, offset = 0.01) +
  scale_color_manual(values = genus_colors, name = "Genus") +
  theme(
    legend.position = "right",
    legend.text = element_text(size = 6),
    legend.key.size = unit(0.3, "cm")
  ) +
  guides(color = guide_legend(ncol = 2))

ggsave(paste0(plot_dir, "08_Tree_Genus_Rectangular.pdf"), 
       plot = p_tree_rect, width = 16, height = 20, dpi = 300)

######
### Circular tree with phylum color strip (like iTOL style)
######

# Group tips by phylum for highlighting
phylum_colors <- c(
  "p__Acidobacteriota" = "#444546",
  "p__Actinobacteriota" = "#6aa3a8",
  "p__Armatimonadota" = "#f7e5bb",
  "p__Bacteroidota" = "#ecc363",
  "p__Firmicutes" = "#bf7a8f",
  "p__Gemmatimonadota" = "#d65f3d",
  "p__Proteobacteria" = "#9fab82"
)

p_base_phy <- ggtree(tree, layout = "circular", size = 0.3) %<+% tip_data

p_tree_phylum <- p_base_phy +
  geom_fruit(
    geom = geom_tile,
    mapping = aes(y = label, fill = Phylum),
    width = 0.02,
    offset = 0.05
  ) +
  geom_fruit(
    data = subset(tip_data, is_unclassified),
    geom = geom_point,
    mapping = aes(y = label),
    shape = 8,  # asterisk shape
    size = 2,
    color = "black",
    offset = 0.12
  ) +
  scale_fill_manual(values = phylum_colors, name = "Phylum",
                    labels = function(x) gsub("p__", "", x)) +
  theme(
    legend.position = "right",
    legend.text = element_text(size = 9),
    legend.key.size = unit(0.4, "cm")
  ) +
  labs(caption = "* = Novel genus (unclassified at genus level)")

ggsave(paste0(plot_dir, "08_Tree_Phylum_Circular.pdf"), 
       plot = p_tree_phylum, width = 12, height = 10, dpi = 300)

print("Trees saved to plots/ directory:")
print("  08_Tree_Genus_Circular.pdf - Circular tree colored by genus")
print("  08_Tree_Genus_Rectangular.pdf - Rectangular tree with tip labels")
print("  08_Tree_Phylum_Circular.pdf - Circular tree colored by phylum")
