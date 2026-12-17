# Set working dir to script location (when run via Rscript)
args <- commandArgs(trailingOnly = FALSE)
idx <- grep("--file=", args)
if (length(idx) > 0) setwd(dirname(normalizePath(sub("^--file=", "", args[idx]))))

######
### Load Libraries 
######

library(tidyverse)
library(data.table)
library(dplyr)
library(ggplot2)
library(ComplexUpset)



######
### Load Data 
######

### Read in Data 
counts_wide <- read.table("data/coverM_Counts_Wide_Filt.txt", header = T, sep = "\t")
genome_info <- read.table("data/Final_Genomes_Summary.tsv", header = T, sep = "\t")
metadata <- read.table("data/sample_metadata.tsv", header = T, sep = "\t")

### Directories to save plots
plot_dir <- "plots/"




######
### Defining Functions For Analysis
######


### (1) NOT IN Operator for Arg Parseing
'%notin%' <- Negate('%in%')

### Set colors for Phyla (Farrow & Ball palette)
phy_cols <- c(p__Acidobacteriota = "#444546",   # Off-Black
              p__Actinobacteriota = "#a1c5c8",  # Blue Ground
              p__Armatimonadota = "#8d8089",    # Brassica
              p__Bacteroidota = "#ecc363",      # Babouche
              p__Firmicutes = "#998976",        # Mouse's Back
              p__Gemmatimonadota = "#d65f3d",   # Charlotte's Locks
              Unmaped = "grey",
              p__Proteobacteria = "#919f70")    # Yeabridge Green


######
### Filter + Prepare Sample Set For Analysis
######


### Select Sample Names from Metadata - we will select all enrichment coms + editing coms stored using GL30
metadata_filt <- subset(metadata, Preservation_Type != "4C" | is.na(Preservation_Type) == T)
sample_select <- metadata_filt$Sample


### Filter counts_wide Table to metadata_filt Samples + remove unmapped
counts_wide_filt <- counts_wide[,which(colnames(counts_wide) %in% c("Genome",sample_select))]
counts_wide_filt <- subset(counts_wide_filt, Genome != "Unmapped")


### Melt Data
counts_long_filt <- pivot_longer(counts_wide_filt, cols = -Genome)
colnames(counts_long_filt)[c(2,3)] <- c("Sample", "Counts")




######
### Summarize Presence Absence
######


### Create Binary Abundance Values 
counts_long_filt$present <- ifelse(counts_long_filt$Counts > 0, 1,0)


### Merge in Metadata
counts_long_filt <- merge(counts_long_filt, metadata_filt, by = "Sample")


### Summarize Presence Absence
presabs_summary <- data.table(counts_long_filt %>% 
                                group_by(Genome) %>%
                                summarise(samp_n = n(),
                                          samp_pres = sum(present),
                                          frac_pres = (samp_pres/samp_n) * 100,
                                          samp_n_exp = sum(grepl("Xylan_Enrich", Com_Name)),
                                          samp_pres_exp = sum(present[which(Com_Name == "Xylan_Enrich")]),
                                          frac_pres_exp = (samp_pres_exp / samp_n_exp) * 100,
                                          samp_n_gl30_rax = sum(grepl("Edit_Com_GL30_RAX", Com_Name)),
                                          samp_pres_gl30_rax = sum(present[which(Com_Name == "Edit_Com_GL30_RAX")]),
                                          frac_pres_gl30_rax = (samp_pres_gl30_rax / samp_n_gl30_rax) * 100,
                                          samp_n_gl30_fux = sum(grepl("Edit_Com_GL30_FuX", Com_Name)),
                                          samp_pres_gl30_fux = sum(present[which(Com_Name == "Edit_Com_GL30_FuX")]),
                                          frac_pres_gl30_fux = (samp_pres_gl30_fux / samp_n_gl30_fux) * 100,
                                          samp_n_gl30_ral = sum(grepl("Edit_Com_GL30_RAL", Com_Name)),
                                          samp_pres_gl30_ral = sum(present[which(Com_Name == "Edit_Com_GL30_RAL")]),
                                          frac_pres_gl30_ral = (samp_pres_gl30_ral / samp_n_gl30_ral) * 100,
                                          samp_n_gl30_ful = sum(grepl("Edit_Com_GL30_FuL", Com_Name)),
                                          samp_pres_gl30_ful = sum(present[which(Com_Name == "Edit_Com_GL30_FuL")]),
                                          frac_pres_gl30_ful = (samp_pres_gl30_ful / samp_n_gl30_ful) * 100))

presabs_summary <- merge(presabs_summary, genome_info, by = "Genome")

write.table(presabs_summary, "presabs_summary.txt", append = F, quote = F, sep = "\t", row.names = F)



######
### Enrichment Culture Species Sharing Analysis
######

### Create Boolean Presence Absence Values for Each Community Type

  ## Select Columns of Interest
  presabs_com_types <- presabs_summary[,c(1,6,9,12,15,18,35)]

  ## Create boolean values
  presabs_com_types$samp_pres_exp <- ifelse(presabs_com_types$samp_pres_exp >= 3, TRUE, FALSE)
  presabs_com_types$samp_pres_gl30_rax <- ifelse(presabs_com_types$samp_pres_gl30_rax >= 3, TRUE, FALSE)
  presabs_com_types$samp_pres_gl30_fux <- ifelse(presabs_com_types$samp_pres_gl30_fux >= 3, TRUE, FALSE)
  presabs_com_types$samp_pres_gl30_ral <- ifelse(presabs_com_types$samp_pres_gl30_ral >= 3, TRUE, FALSE)
  presabs_com_types$samp_pres_gl30_ful <- ifelse(presabs_com_types$samp_pres_gl30_ful >= 3, TRUE, FALSE)

  ## Produce Upset
  p_upset <- upset(data = presabs_com_types,
        intersect = colnames(presabs_com_types)[-c(1,7)],
        width_ratio=0.2,
        sort_intersections_by = "cardinality",
        base_annotations=list(
          'Intersection size'=intersection_size(
            counts=FALSE,
            mapping=aes(fill=Phylum)) +
              scale_fill_manual(values = phy_cols)
          ))
  ggsave(paste0(plot_dir, "03_plot1_Upset_ComTypes.pdf"), plot = p_upset, width = 12, height = 8, dpi = 300, units = "in")
  
  
  ### Create Boolean Presence Absence Values for Each Community Type - Only CoreMB
  
  ## Select Columns of Interest
  presabs_summary_tmp <- subset(presabs_summary, frac_pres_exp >= 95)
  presabs_com_types_core <- presabs_summary_tmp[,c(1,6,9,12,15,18,35)]
  
  ## Create boolean values
  presabs_com_types_core$samp_pres_exp <- ifelse(presabs_com_types_core$samp_pres_exp >= 3, TRUE, FALSE)
  presabs_com_types_core$samp_pres_gl30_rax <- ifelse(presabs_com_types_core$samp_pres_gl30_rax >= 3, TRUE, FALSE)
  presabs_com_types_core$samp_pres_gl30_fux <- ifelse(presabs_com_types_core$samp_pres_gl30_fux >= 3, TRUE, FALSE)
  presabs_com_types_core$samp_pres_gl30_ral <- ifelse(presabs_com_types_core$samp_pres_gl30_ral >= 3, TRUE, FALSE)
  presabs_com_types_core$samp_pres_gl30_ful <- ifelse(presabs_com_types_core$samp_pres_gl30_ful >= 3, TRUE, FALSE)
  
  ## Produce Upset
  p_upset_core <- upset(data = presabs_com_types_core,
        intersect = colnames(presabs_com_types)[-c(1,7)],
        width_ratio=0.2,
        sort_intersections_by = "cardinality")
  ggsave(paste0(plot_dir, "03_plot2_Upset_CoreMB.pdf"), plot = p_upset_core, width = 12, height = 8, dpi = 300, units = "in")



######
### Make Plots
######


### Rank Abundance of Species Presence in Enrichment Cultures

  ## Generate Plot
  p_rank <- ggplot(presabs_summary, aes(x = reorder(Genome, -frac_pres_exp), y = frac_pres_exp, fill = Phylum)) +
    geom_bar(stat = "identity", color = "black", linewidth = 0.2) +
    geom_hline(aes(yintercept = 95), color = "red3", linetype = 2) +
    scale_fill_manual(values = phy_cols) +
    theme_bw() +
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank()) +
    xlab("Individual Species") +
    ylab("Fraction of Enrichments Detected")
  ggsave(paste0(plot_dir, "03_plot3_RankAbund_Enrich.pdf"), plot = p_rank, width = 10, height = 6, dpi = 300, units = "in")
