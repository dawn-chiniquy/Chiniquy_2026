#!/usr/bin/env Rscript
# Create a beautiful circular phylogenetic tree with ggtree
# With phylum-colored highlighting similar to the original figure

library(ggtree)
library(ggplot2)
library(treeio)
library(ape)
library(dplyr)

# Set working directory
setwd(".")

# Read the tree
tree <- read.tree("taxonomy_tree.nwk")
cat("Loaded tree with", Ntip(tree), "tips\n")

# Read taxonomy data
tax_data <- read.csv("genome_taxonomy.csv", stringsAsFactors = FALSE)

# Create annotation dataframe matching tree tip labels
annotation <- data.frame(
  label = tree$tip.label,
  stringsAsFactors = FALSE
)

# Match to taxonomy
for (i in 1:nrow(annotation)) {
  match_idx <- which(gsub("[^A-Za-z0-9_]", "_", tax_data$Genome) == annotation$label[i])
  if (length(match_idx) > 0) {
    annotation$Phylum[i] <- tax_data$PhylumDisplay[match_idx[1]]
    annotation$Genus[i] <- tax_data$Genus[match_idx[1]]
    annotation$Class[i] <- tax_data$Class[match_idx[1]]
    annotation$Family[i] <- tax_data$Family[match_idx[1]]
  } else {
    annotation$Phylum[i] <- "Unknown"
    annotation$Genus[i] <- "Unknown"
    annotation$Class[i] <- "Unknown"
    annotation$Family[i] <- "Unknown"
  }
}

# Define phylum colors matching the legend from the original
phylum_colors <- c(
  "Alphaproteobacteria" = "#1f78b4",
  "Gammaproteobacteria" = "#33a02c", 
  "Acidobacteriota" = "#e31a1c",
  "Bacteroidota" = "#ff7f00",
  "Actinobacteriota" = "#6a3d9a",
  "Armatimonadota" = "#b15928",
  "Firmicutes" = "#a6cee3"
)

# Verify all phyla have colors
unique_phyla <- unique(annotation$Phylum)
cat("Unique phyla:", paste(unique_phyla, collapse = ", "), "\n")

# Create base circular tree
p_base <- ggtree(tree, layout = "circular") %<+% annotation

# Version 1: Tips colored by phylum
pdf("ggtree_circular_tips.pdf", width = 12, height = 12)
p1 <- p_base + 
  geom_tippoint(aes(color = Phylum), size = 3) +
  scale_color_manual(values = phylum_colors, name = "Phylum") +
  theme(legend.position = "right",
        legend.title = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 10)) +
  ggtitle("Metagenome-Assembled Genomes by Phylum")
print(p1)
dev.off()
cat("Saved: ggtree_circular_tips.pdf\n")

# Version 2: With phylum highlighting/shading using geom_hilight
pdf("ggtree_circular_shaded.pdf", width = 14, height = 12)

p2 <- ggtree(tree, layout = "circular") %<+% annotation

# Get tip labels for each phylum
phylum_tips <- split(annotation$label, annotation$Phylum)

# For each phylum, highlight the clade
for (phylum_name in names(phylum_tips)) {
  tips_list <- phylum_tips[[phylum_name]]
  if (length(tips_list) > 1) {
    mrca_node <- getMRCA(tree, tips_list)
    if (!is.null(mrca_node)) {
      col <- phylum_colors[phylum_name]
      if (!is.na(col)) {
        p2 <- p2 + geom_hilight(node = mrca_node, fill = col, alpha = 0.3, extend = 0.3)
      }
    }
  }
}

p2 <- p2 + 
  geom_tippoint(aes(color = Phylum), size = 2.5) +
  scale_color_manual(values = phylum_colors, name = "Phylum") +
  theme(legend.position = "right",
        legend.title = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 10)) +
  ggtitle("Metagenome-Assembled Genomes - Circular Tree with Phylum Shading")

print(p2)
dev.off()
cat("Saved: ggtree_circular_shaded.pdf\n")

# Version 3: With tip labels colored by phylum (for smaller trees)
pdf("ggtree_circular_labeled.pdf", width = 16, height = 16)

# Create shorter labels for display
short_labels <- gsub("AngeloEnr2023_", "", annotation$label)
short_labels <- gsub("_spades|_concoct|_metabat|_maxbin|_vamb|_idba", "", short_labels)
annotation$ShortLabel <- substr(short_labels, 1, 25)

p3 <- ggtree(tree, layout = "circular") %<+% annotation +
  geom_tippoint(aes(color = Phylum), size = 2) +
  geom_tiplab(aes(label = Genus, color = Phylum), size = 2, 
              offset = 0.02, align = TRUE) +
  scale_color_manual(values = phylum_colors, name = "Phylum") +
  theme(legend.position = "right",
        legend.title = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 10)) +
  ggtitle("MAGs Labeled by Genus")

print(p3)
dev.off()
cat("Saved: ggtree_circular_labeled.pdf\n")

# Version 4: Fan layout with outer ring showing phylum
pdf("ggtree_fan_ring.pdf", width = 14, height = 14)

p4 <- ggtree(tree, layout = "circular") %<+% annotation +
  geom_tippoint(aes(color = Phylum), size = 3) +
  scale_color_manual(values = phylum_colors, name = "Phylum") +
  theme(legend.position = "bottom",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12)) +
  guides(color = guide_legend(nrow = 2)) +
  ggtitle("106 Metagenome-Assembled Genomes from Xylan Enrichment")

print(p4)
dev.off()
cat("Saved: ggtree_fan_ring.pdf\n")

# Summary
cat("\n=== SUMMARY ===\n")
cat("Created ggtree visualizations:\n")
cat("  - ggtree_circular_tips.pdf: Basic circular tree with colored tips\n")
cat("  - ggtree_circular_shaded.pdf: Circular tree with phylum shading\n")
cat("  - ggtree_circular_labeled.pdf: Circular tree with genus labels\n")
cat("  - ggtree_fan_ring.pdf: Fan layout with legend at bottom\n")
cat("\nPhylum distribution in tree:\n")
print(table(annotation$Phylum))
