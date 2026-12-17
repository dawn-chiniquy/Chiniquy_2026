#!/usr/bin/env Rscript
# Update iTOL annotation with Farrow & Ball palette colors

library(ape)

setwd(".")

# Read taxonomy data
tax_data <- read.csv("genome_taxonomy.csv", stringsAsFactors = FALSE)

# Farrow & Ball palette colors (matching the rest of the paper)
phylum_colors <- c(
  "Alphaproteobacteria" = "#dfe3d5",
  "Gammaproteobacteria" = "#cad0ba", 
  "Acidobacteriota" = "#444546",
  "Bacteroidota" = "#ecc363",
  "Actinobacteriota" = "#a1c5c8",
  "Armatimonadota" = "#8d8089",
  "Firmicutes" = "#998976"
)

# Read tree to get tip labels
tree <- read.tree("taxonomy_tree.nwk")

# Create annotation matching tree tips
annotation <- data.frame(
  label = tree$tip.label,
  stringsAsFactors = FALSE
)

# Match to taxonomy
for (i in 1:nrow(annotation)) {
  match_idx <- which(gsub("[^A-Za-z0-9_]", "_", tax_data$Genome) == annotation$label[i])
  if (length(match_idx) > 0) {
    annotation$Phylum[i] <- tax_data$PhylumDisplay[match_idx[1]]
  } else {
    annotation$Phylum[i] <- "Unknown"
  }
}

# Create iTOL color strip annotation file
itol_colors <- "DATASET_COLORSTRIP
SEPARATOR TAB
DATASET_LABEL	Phylum
COLOR	#ff0000

LEGEND_TITLE	Phylum
LEGEND_SHAPES	1	1	1	1	1	1	1
LEGEND_COLORS	#dfe3d5	#cad0ba	#444546	#ecc363	#a1c5c8	#8d8089	#998976
LEGEND_LABELS	Alphaproteobacteria	Gammaproteobacteria	Acidobacteriota	Bacteroidota	Actinobacteriota	Armatimonadota	Firmicutes

DATA
"

for (i in 1:nrow(annotation)) {
  col <- phylum_colors[annotation$Phylum[i]]
  if (!is.na(col)) {
    itol_colors <- paste0(itol_colors, annotation$label[i], "\t", col, "\t", annotation$Phylum[i], "\n")
  }
}

writeLines(itol_colors, "itol_phylum_colors_FBpalette.txt")
cat("Saved iTOL color annotation to itol_phylum_colors_FBpalette.txt\n")

# Also update the ggtree plots with correct colors
cat("\nFarrow & Ball Palette Colors:\n")
for (p in names(phylum_colors)) {
  cat(sprintf("  %s: %s\n", p, phylum_colors[p]))
}
