#!/usr/bin/env Rscript
# Create a circular phylogenetic-style tree from taxonomy data
# This creates a hierarchical tree based on GTDB taxonomy

library(ape)
library(treeio)
library(ggplot2)

# Set working directory
setwd(".")

# Read genome summary with taxonomy
genomes <- read.delim("Tables/Final_Genomes_Summary.tsv", stringsAsFactors = FALSE)
cat("Loaded", nrow(genomes), "genomes\n")

# Extract and clean taxonomy columns
tax_data <- data.frame(
  Genome = genomes$Genome,
  Domain = gsub("d__", "", genomes$Domain),
  Phylum = gsub("p__", "", genomes$Phylum),
  Class = gsub("c__", "", genomes$Class),
  Order = gsub("o__", "", genomes$Order),
  Family = gsub("f__", "", genomes$Family),
  Genus = gsub("g__", "", genomes$Genus),
  Species = gsub("s__", "", genomes$Species),
  stringsAsFactors = FALSE
)

# Create shortened genome names for display
tax_data$ShortName <- gsub("AngeloEnr2023_", "", tax_data$Genome)
tax_data$ShortName <- gsub("_spades|_concoct|_metabat|_maxbin|_vamb|_idba", "", tax_data$ShortName)
tax_data$ShortName <- substr(tax_data$ShortName, 1, 30)

# Summary of phyla
cat("\nPhylum distribution:\n")
print(table(tax_data$Phylum))

# Split Proteobacteria into Alpha and Gamma for visualization (like original)
tax_data$PhylumDisplay <- tax_data$Phylum
tax_data$PhylumDisplay[tax_data$Class == "Alphaproteobacteria"] <- "Alphaproteobacteria"
tax_data$PhylumDisplay[tax_data$Class == "Gammaproteobacteria"] <- "Gammaproteobacteria"

cat("\nDisplay groups:\n")
print(table(tax_data$PhylumDisplay))

# Save taxonomy data for iTOL or other tools
write.csv(tax_data, "genome_taxonomy.csv", row.names = FALSE)
cat("\nSaved taxonomy data to genome_taxonomy.csv\n")

# Create a simple newick-format tree based on taxonomy hierarchy
# This groups genomes by taxonomy

# Function to create newick from taxonomy
create_taxonomy_newick <- function(df) {
  # Group genomes by Order (for a reasonable tree structure)
  orders <- unique(df$Order)
  
  newick_parts <- c()
  for (ord in orders) {
    subset_df <- df[df$Order == ord, ]
    genome_names <- paste0(gsub("[^A-Za-z0-9_]", "_", subset_df$Genome), ":0.1")
    if (length(genome_names) > 1) {
      newick_parts <- c(newick_parts, paste0("(", paste(genome_names, collapse = ","), "):", 0.1))
    } else {
      newick_parts <- c(newick_parts, genome_names)
    }
  }
  
  # Group by Family
  families <- unique(df$Family)
  family_parts <- c()
  
  for (fam in families) {
    subset_df <- df[df$Family == fam, ]
    if (nrow(subset_df) == 0) next
    
    orders_in_fam <- unique(subset_df$Order)
    order_newick <- c()
    
    for (ord in orders_in_fam) {
      order_subset <- subset_df[subset_df$Order == ord, ]
      genomes_newick <- paste0(gsub("[^A-Za-z0-9_]", "_", order_subset$Genome), ":0.05")
      if (length(genomes_newick) > 1) {
        order_newick <- c(order_newick, paste0("(", paste(genomes_newick, collapse = ","), "):0.1"))
      } else {
        order_newick <- c(order_newick, genomes_newick)
      }
    }
    
    if (length(order_newick) > 1) {
      family_parts <- c(family_parts, paste0("(", paste(order_newick, collapse = ","), "):0.15"))
    } else {
      family_parts <- c(family_parts, order_newick)
    }
  }
  
  paste0("(", paste(family_parts, collapse = ","), ");")
}

# Build tree by Class (to group Alpha and Gamma separately)
build_class_tree <- function(df) {
  classes <- unique(df$PhylumDisplay)
  class_parts <- c()
  
  for (cls in classes) {
    subset_df <- df[df$PhylumDisplay == cls, ]
    
    # Group by genus within class
    genera <- unique(subset_df$Genus)
    genus_parts <- c()
    
    for (gen in genera) {
      gen_subset <- subset_df[subset_df$Genus == gen, ]
      genomes_newick <- paste0(gsub("[^A-Za-z0-9_]", "_", gen_subset$Genome), ":0.02")
      
      if (length(genomes_newick) > 1) {
        genus_parts <- c(genus_parts, paste0("(", paste(genomes_newick, collapse = ","), "):0.05"))
      } else {
        genus_parts <- c(genus_parts, genomes_newick)
      }
    }
    
    if (length(genus_parts) > 1) {
      class_parts <- c(class_parts, paste0("(", paste(genus_parts, collapse = ","), "):0.1"))
    } else {
      class_parts <- c(class_parts, genus_parts)
    }
  }
  
  paste0("(", paste(class_parts, collapse = ","), ");")
}

# Create the newick tree
newick_str <- build_class_tree(tax_data)

# Save newick file
writeLines(newick_str, "taxonomy_tree.nwk")
cat("Saved taxonomy tree to taxonomy_tree.nwk\n")

# Read the tree
tree <- read.tree("taxonomy_tree.nwk")
cat("Tree has", Ntip(tree), "tips and", Nnode(tree), "internal nodes\n")

# Create annotation data for tips
tip_labels <- tree$tip.label
annotation <- data.frame(
  label = tip_labels,
  stringsAsFactors = FALSE
)

# Match to taxonomy
for (i in 1:nrow(annotation)) {
  # Find matching genome
  match_idx <- which(gsub("[^A-Za-z0-9_]", "_", tax_data$Genome) == annotation$label[i])
  if (length(match_idx) > 0) {
    annotation$Phylum[i] <- tax_data$PhylumDisplay[match_idx[1]]
    annotation$Genus[i] <- tax_data$Genus[match_idx[1]]
  } else {
    annotation$Phylum[i] <- "Unknown"
    annotation$Genus[i] <- "Unknown"
  }
}

# Define colors matching the original tree
phylum_colors <- c(
  "Alphaproteobacteria" = "#1f78b4",
  "Gammaproteobacteria" = "#33a02c",
  "Acidobacteriota" = "#e31a1c",
  "Bacteroidota" = "#ff7f00",
  "Actinobacteriota" = "#6a3d9a",
  "Armatimonadota" = "#b15928",
  "Firmicutes" = "#a6cee3"
)

# Save annotation for iTOL
itol_annotation <- data.frame(
  ID = annotation$label,
  Phylum = annotation$Phylum
)
write.table(itol_annotation, "itol_annotation.txt", 
            row.names = FALSE, quote = FALSE, sep = "\t")

# Create iTOL color strip annotation file
cat("Creating iTOL annotation files...\n")

itol_colors <- "DATASET_COLORSTRIP
SEPARATOR TAB
DATASET_LABEL\tPhylum
COLOR\t#ff0000

LEGEND_TITLE\tPhylum
LEGEND_SHAPES"
for (p in names(phylum_colors)) {
  itol_colors <- paste0(itol_colors, "\t1")
}
itol_colors <- paste0(itol_colors, "\nLEGEND_COLORS")
for (p in names(phylum_colors)) {
  itol_colors <- paste0(itol_colors, "\t", phylum_colors[p])
}
itol_colors <- paste0(itol_colors, "\nLEGEND_LABELS")
for (p in names(phylum_colors)) {
  itol_colors <- paste0(itol_colors, "\t", p)
}
itol_colors <- paste0(itol_colors, "\n\nDATA\n")

for (i in 1:nrow(annotation)) {
  col <- phylum_colors[annotation$Phylum[i]]
  if (!is.na(col)) {
    itol_colors <- paste0(itol_colors, annotation$label[i], "\t", col, "\t", annotation$Phylum[i], "\n")
  }
}

writeLines(itol_colors, "itol_phylum_colors.txt")
cat("Saved iTOL color annotation to itol_phylum_colors.txt\n")

# Basic tree plot with ape (circular)
pdf("taxonomy_tree_circular.pdf", width = 12, height = 12)

# Plot circular tree
plot(tree, type = "fan", show.tip.label = FALSE, 
     main = "Metagenome-Assembled Genomes - Taxonomy Tree")

# Add colored tip points
tip_colors <- sapply(annotation$Phylum, function(p) {
  if (p %in% names(phylum_colors)) phylum_colors[p] else "gray"
})
tiplabels(pch = 19, col = tip_colors, cex = 0.8)

# Add legend
legend("bottomleft", legend = names(phylum_colors), 
       fill = phylum_colors, title = "Phylum", cex = 0.8)

dev.off()
cat("Saved circular tree plot to taxonomy_tree_circular.pdf\n")

# Also create a rectangular version
pdf("taxonomy_tree_rectangular.pdf", width = 10, height = 20)
plot(tree, type = "phylogram", show.tip.label = FALSE,
     main = "Metagenome-Assembled Genomes - Taxonomy Tree")
tiplabels(pch = 19, col = tip_colors, cex = 0.6)
legend("bottomleft", legend = names(phylum_colors), 
       fill = phylum_colors, title = "Phylum", cex = 0.7)
dev.off()
cat("Saved rectangular tree plot to taxonomy_tree_rectangular.pdf\n")

cat("\n=== SUMMARY ===\n")
cat("Created files:\n")
cat("  - taxonomy_tree.nwk: Newick tree file for iTOL upload\n")
cat("  - genome_taxonomy.csv: Full taxonomy data\n")
cat("  - itol_phylum_colors.txt: iTOL color annotation file\n")
cat("  - taxonomy_tree_circular.pdf: Basic circular tree visualization\n")
cat("  - taxonomy_tree_rectangular.pdf: Rectangular tree visualization\n")
cat("\nFor best results, upload taxonomy_tree.nwk and itol_phylum_colors.txt to iTOL (https://itol.embl.de)\n")
