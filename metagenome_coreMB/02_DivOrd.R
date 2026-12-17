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
library(vegan)
library(microbiome)
library(lme4)
library(lmerTest)
library(MuMIn)
library(emmeans)
library(multcomp)


######
### Load Data 
######

### Read in Data 
counts_wide <- read.table("data/coverM_Counts_Wide_Filt.txt", header = T, sep = "\t")
all_stats_long <- read.table("data/coverM_Full_Stats_Filt.txt", header = T, sep ="\t")
genome_info <- read.table("data/Final_Genomes_Summary.tsv", header = T, sep = "\t")
metadata <- read.table("data/sample_metadata.tsv", header = T, sep = "\t")

### Directories to save plots
plot_dir <- "plots/"




######
### Defining Functions For Analysis
######

## (1) geometric mean
gm.mean <- function(x){
  exp(mean(log(x)))
}

## (2) centered log-ratio transform for matrix input
clr.tfm <- function(mat, features = c("rows", "columns")){
  
  if(features == "rows"){
    geo_means <- apply(mat, 2, function(x) gm.mean(x))
    count_ratios <- sweep(mat, 2, geo_means, '/')
    clr_counts <- log(count_ratios)
    
    return(clr_counts)
  }
  
  if(features == "columns"){
    mat <- t(mat)
    geo_means <- apply(mat, 2, function(x) gm.mean(x))
    count_ratios <- sweep(mat, 2, geo_means, '/')
    clr_counts <- log(count_ratios)
    clr_counts <- t(clr_counts)
    
    return(clr_counts)
  }
  
}

## (3) sample summary statistics - expects samples in columns and featurs in rows
sample.summary <- function(mat_raw, metaD = NULL, std.asv.names = NULL){
  
  # calculate summary statistics
  Sample_Summaries <- data.frame(Sample = colnames(mat_raw),
                                 Total_Cts = colSums(mat_raw),
                                 Mean_Cts = round(apply(mat_raw, 2, function(x) mean(x)), digits = 0),
                                 Mean_Cts_no0 = round(apply(mat_raw, 2, function(x) mean(x[x>0])), digits = 0),
                                 Min_Cts = apply(mat_raw, 2, function(x) min(x)),
                                 Max_Cts = apply(mat_raw, 2, function(x) max(x)),
                                 Gm_Mean = apply(mat_raw, 2, function(x) gm.mean(x + 1)), # adding 1 so that we can deal with zeros 
                                 Gm_Mean_no0 = apply(mat_raw, 2, function(x) gm.mean(x[x>0])),
                                 Has_Cts = colSums(mat_raw > 0),
                                 SD = apply(mat_raw, 2, FUN = sd),
                                 CV = apply(mat_raw, 2, function(x) sd(x)/mean(x)),
                                 Max_Feature = colnames(t(mat_raw))[max.col(t(mat_raw))],
                                 Max_Feature_Frac = apply(mat_raw, 2, function(x) max(x)) / colSums(mat_raw))
  
  # add total counts w/o standards if std asvs provided
  if(is.null(std.asv.names) == F){
    mat_no_stds <- mat_raw[rownames(mat_raw) %notin% std.asv.names,]
    Sample_Summaries$Cts_NoStd <- colSums(mat_no_stds)
    Sample_Summaries$Frac_NoStd <- Sample_Summaries$Cts_NoStd / Sample_Summaries$Total_Cts
  }
  
  # remove row names
  rownames(Sample_Summaries) <- NULL
  
  # merge in metadata based on "Sample"
  if(is.null(metaD) == F){
    Sample_Summaries <- merge(Sample_Summaries, metaD, by = "Sample")
  }
  
  # return output
  return(Sample_Summaries)
  
}

## NOT IN Operator for Arg Parseing
'%notin%' <- Negate('%in%')




######
### Sample Summaries
######

### With Unmapped Reads Included 
  
  ## Generate Count Matrix
  tmp_features <- counts_wide$Genome
  counts_wide_mat <- as.matrix(counts_wide[,2:90])
  rownames(counts_wide_mat) <- tmp_features
  
  ## Generate Sample Summaries
  sample_summaries <- sample.summary(counts_wide_mat)

    
### With Unmapped Reads Excluded
  
  ## Remove Unmapped
  counts_wide_mat_noUM <- counts_wide_mat[-107,]
  
  ## Generate Sample Summaries
  sample_summaries_noUM <- sample.summary(counts_wide_mat_noUM)




######
### Assessments of Alpha Diversity ### Wont do this for now 
######

### Rarefy data to normalize between samples (needs samples in rows and ASVs in columns) - Using counts with unmapped removed

  ## Set random seed
  set.seed(123)
  
  ## Rarefy
  counts_wide_mat_noUM_rare <- GUniFrac::Rarefy(t(counts_wide_mat_noUM), depth = 1000000) # this function applies base::sample and samples without replacement
  counts_wide_mat_noUM_rare <- t(counts_wide_mat_noUM_rare[[1]])


### Calculate a ton of diversity statistics for the samples + make dataframe
counts_wide_mat_noUM_rare_alpha <- microbiome::alpha(x = counts_wide_mat_noUM_rare, index = c("observed", "shannon"), zeroes = TRUE) # inclusion of zeros seems to have no impact


### Merge in metadata
counts_wide_mat_noUM_rare_alpha_plot <- data.frame(Sample = rownames(counts_wide_mat_noUM_rare_alpha), counts_wide_mat_noUM_rare_alpha)
counts_wide_mat_noUM_rare_alpha_plot <- merge(counts_wide_mat_noUM_rare_alpha_plot, metadata, by = "Sample")


### Create dataset for modeling with editing communities removed 
counts_wide_mat_noUM_rare_model <- subset(counts_wide_mat_noUM_rare_alpha_plot, Experiment == "xylantimecourse")

### Create dataset for modeling with editing communities with 4C preservation
counts_wide_mat_no4C_rare_model <- subset(counts_wide_mat_noUM_rare_alpha_plot, Preservation_Type == "GL30" | is.na(Preservation_Type) == T)


### Ploting Richness Values

  ## Observed Species by Biorep
  ggplot(counts_wide_mat_noUM_rare_model, aes(x = factor(Biorep), y = observed)) +
    geom_jitter(shape = 21, width = 0.1, size = 3, fill = "steelblue4", color = "white") +
    geom_boxplot(fill = NA) +
    xlab("Enrichment Replicate Group") +
    ylab("Observed Species")
  
  ## Shannon Diversity by Biorep
  ggplot(counts_wide_mat_noUM_rare_model, aes(x = factor(Biorep), y = diversity_shannon)) +
    geom_jitter(shape = 21, width = 0.1, size = 3, fill = "steelblue4", color = "white") +
    geom_boxplot(fill = NA)
  
  ## Observed Species Comparing Enrichment to Stock/Editing Coms
  ggplot(counts_wide_mat_no4C_rare_model, aes(x = reorder(factor(Com_Name), -observed), y = observed)) +
    geom_jitter(shape = 21, width = 0.1, size = 3, fill = "steelblue4", color = "white") +
    geom_boxplot(fill = NA) +
    xlab(NULL) +
    ylab("Observed Species") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  
  # 
  # ## Observed Species by Acido_Present_16S
  # ggplot(counts_wide_mat_noUM_rare_model, aes(x = Acido_Present_16S, y = observed)) +
  #   geom_jitter(shape = 21, width = 0.05, size = 3, fill = "steelblue4", color = "white") +
  #   geom_boxplot(fill = NA)
  # 
  #   # Quick Stats
  #   t.test(observed ~ Acido_Present_16S, data = counts_wide_mat_noUM_rare_model)
  # 
  # ## Shannon Diversity by Acido_Present_16S
  # ggplot(counts_wide_mat_noUM_rare_model, aes(x = Acido_Present_16S, y = diversity_shannon)) +
  #   geom_jitter(shape = 21, width = 0.05, size = 3, fill = "steelblue4", color = "white") +
  #   geom_boxplot(fill = NA)
  # 
  #   # Quick Stats
  #   t.test(diversity_shannon ~ Acido_Present_16S, data = counts_wide_mat_noUM_rare_model)









### Statistical Assessment of Observed Richness 

  ## Create dataset for modeling with editing communities removed 
  counts_wide_mat_noUM_rare_model <- subset(counts_wide_mat_noUM_rare_alpha_plot, Experiment == "xylantimecourse")

  ## Run LME for Observed Richness
  alpha_obs_mod <- lmer(diversity_shannon ~ Acido_Present_16S + factor(Biorep) + (1|Paired_Sample), data = counts_wide_mat_noUM_rare_alpha_plot)
  summary(alpha_obs_mod)
  plot(alpha_obs_mod)

  ## assess term significance and model fit 
  anova(alpha_obs_mod)
  #write.table(data.frame(anova(alpha_obs_mod)), file = "lme_stats/alpha_obs_mod_anova.txt", sep = "\t", quote = F)
  r.squaredGLMM(alpha_obs_mod)

  # # get estimated marginal means of time
  # alpha_obs_em <- emmeans(alpha_obs_mod, ~ Total_Days_Fac)
  # alpha_obs_em_df <- as.data.frame(alpha_obs_em)
  # 
  # # get statistics of pairwise comparisons
  # alpha_obs_em_cont <- contrast(alpha_obs_em, method = "pairwise")
  # alpha_obs_em_cont
  # 
  # # generate compact letter display for statistically different values within each General_Site
  # alpha_obs_em_cld <- cld(alpha_obs_em, Letters = letters, , reversed = F)
  # print(alpha_obs_em_cld)
  # write.table(data.frame(alpha_obs_em_cld), file = "lme_stats/alpha_obs_em_cld.txt", sep = "\t", quote = F, row.names = F)

  
  
  
  
  
  
  
  
  
  
  
######
### Assessment of Beta-Diversity 
######

### Beta-Diversity of All Samples 

  ## remove unmapped 
  count_wide_mat <- subset(counts_wide, Genome != "Unmapped")  


  ## make into a matrix (counts)
  genome_names <- count_wide_mat$Genome
  count_wide_mat <- as.matrix(count_wide_mat[,-1])
  rownames(count_wide_mat) <- genome_names

  
  # ## Replace zero values with Z-Compositions method
  # 
  #   # identify genomes with >=2 positive values
  #   good_genomes <- apply(count_wide_mat, 1, function(x) sum(x > 0)) >= 2
  #   length(good_genomes[which(good_genomes == F)]) # how many genomes to be removed
  #   nrow(count_wide_mat) - length(good_genomes[which(good_genomes == F)]) # how many genomes will remain
  # 
  #   # remove genomes with zero positive values in any sample
  #   count_wide_mat_zcompzero <- count_wide_mat[good_genomes,]
  # 
  #   # impute remaining zeros using zCompositions package
  #   count_wide_mat_zcompzero <- zCompositions::cmultRepl(t(count_wide_mat_zcompzero), output = "p-counts") # Zcompositions needs samples in rows and features in columns
  #   count_wide_mat_zcompzero <- t(count_wide_mat_zcompzero)
  # 
  #   
  # ## Perform CLR Transformation (Also lite normalization through CLR)
  #   
  #   # CLR Transform zComposions imputed data
  #   count_wide_mat_zcompzero_clr <- clr.tfm(count_wide_mat_zcompzero, features = "rows")
    
  
    ## Perform CLR Transformation using Robust CLR
  count_wide_mat_rclr <- vegan::decostand(count_wide_mat, method = "rclr", MARGIN = 2)
  
    
    
    
      
  # ## Calculate Achinson Distance Matrix + Make Dendrogram
  # 
  #   # calculate Aitchison distance
  #   count_wide_mat_zcompzero_dist <- vegdist(t(count_wide_mat_zcompzero_clr), method = "euclidean") # euclidian dist of clr transformed data is Aitchison distance
  #   
  #   # cluster distances using ward method
  #   count_wide_mat_zcompzero_clst <- hclust(count_wide_mat_zcompzero_dist, method = "ward.D")
  #   
  #   # make into dendro and extract dendro data 
  #   count_wide_mat_zcompzero_dend <- as.dendrogram(count_wide_mat_zcompzero_clst)
  #   count_wide_mat_zcompzero_dend <- ggdendro::dendro_data(count_wide_mat_zcompzero_dend)
  #   
  #   # merge in metadata to labels data frame you want to color text by
  #   count_wide_mat_zcompzero_dend$labels <- merge(count_wide_mat_zcompzero_dend$labels, metadata, by.x = "label", by.y = "Sample")
  #   
  #   # draw dendrogram plot 
  #   ggplot(count_wide_mat_zcompzero_dend$segments) + 
  #     geom_segment(aes(x = x, y = y, xend = xend, yend = yend)) +
  #     geom_text(data = count_wide_mat_zcompzero_dend$labels, aes(x, y, label = label, color = factor(Biorep)), hjust = 1, angle = 0, size = 4) +
  #     coord_flip() +
  #     ggdendro::theme_dendro() +
  #     #theme(legend.position = "none") + # kill legend 
  #     ylim(-1000, 1000) + # adjust this to make plot visible
  #     ggtitle("Samples_Zcomp_CLR_Ward")
  #   
  #   # save plot 
  #   ggsave(paste0(plot_dir,"02_Plot1_Zcomp_CLR_Ward_Dendro.pdf"), width = 10, height = 15)

    
  ## Visualize beta-diversity in PCA - zcomp/CLR
    
    # # run PCA 
    # count_wide_mat_zcompzero_pca <- prcomp(count_wide_mat_zcompzero_clr, center = T, scale = T) # center and scale so value magnitude is negated 
    # plot(count_wide_mat_zcompzero_pca) # plot scree 
    # summary(count_wide_mat_zcompzero_pca)
    # 
    # # merge in metadata 
    # count_wide_mat_zcompzero_pca_plot <- data.frame(Sample = rownames(count_wide_mat_zcompzero_pca$rotation), count_wide_mat_zcompzero_pca$rotation)
    # count_wide_mat_zcompzero_pca_plot <- merge(count_wide_mat_zcompzero_pca_plot, metadata, by = "Sample")
    # 
    # # plot PC1 and PC2 by Biorep
    # ggplot(count_wide_mat_zcompzero_pca_plot, aes(x = PC1, y = PC2, fill = factor(Biorep))) +
    #   geom_point(shape = 21, size = 4, alpha = 0.8) +
    #   scale_fill_brewer(palette = "Set1") +
    #   #scale_color_brewer(palette = "Set1") +
    #   #stat_ellipse(aes(group = Location, color = Location), linetype = 2) +
    #   xlab("PC1 (42.3 %)") +
    #   ylab("PC2 (11.8 %)")
    # 
    # # save plot 
    # ggsave(paste0(plot_dir,"02_Plot2_Zcomp_CLR_PCA.pdf"), width = 6, height = 4)
    # 
    # # plot PC1 and PC2 by Acidos Present
    # ggplot(count_wide_mat_zcompzero_pca_plot, aes(x = PC1, y = PC2, fill = Acido_Present_16S)) +
    #   geom_point(shape = 21, size = 4, alpha = 0.8) +
    #   scale_fill_brewer(palette = "Set1") +
    #   #scale_color_brewer(palette = "Set1") +
    #   #stat_ellipse(aes(group = Location, color = Location), linetype = 2) +
    #   xlab("PC1 (42.3 %)") +
    #   ylab("PC2 (11.8 %)")
    # 
    # # plot PC1 and PC2 by Timepoint
    # ggplot(count_wide_mat_zcompzero_pca_plot, aes(x = PC1, y = PC2, fill = factor(Orig_Timepoint))) +
    #   geom_point(shape = 21, size = 4, alpha = 0.8) +
    #   scale_fill_brewer(palette = "Set1") +
    #   #scale_color_brewer(palette = "Set1") +
    #   #stat_ellipse(aes(group = Location, color = Location), linetype = 2) +
    #   xlab("PC1 (42.3 %)") +
    #   ylab("PC2 (11.8 %)")
    
    

    ## Visualize beta-diversity in PCA - rCLR
    
      # Remove 4C stored stocks
      tmp_select <- subset(metadata, Com_Name %notin% c("Edit_Com_4C_FuL", "Edit_Com_4C_FuX"))$Sample
      count_wide_mat_rclr <- count_wide_mat_rclr[,which(colnames(count_wide_mat_rclr) %in% tmp_select)]
      
      # run PCA 
      count_wide_mat_rclr_pca <- prcomp(count_wide_mat_rclr, center = T, scale = T) # center and scale so value magnitude is negated 
      plot(count_wide_mat_rclr_pca) # plot scree 
      summary(count_wide_mat_rclr_pca)
      
      # merge in metadata 
      count_wide_mat_rclr_pca_plot <- data.frame(Sample = rownames(count_wide_mat_rclr_pca$rotation), count_wide_mat_rclr_pca$rotation)
      count_wide_mat_rclr_pca_plot <- merge(count_wide_mat_rclr_pca_plot, metadata, by = "Sample")
      
      # plot PC1 and PC2 by Com_Name
      ggplot(count_wide_mat_rclr_pca_plot, aes(x = PC1, y = PC2, fill = factor(Com_Name))) +
        geom_point(shape = 21, size = 4, alpha = 0.8) +
        scale_fill_brewer(palette = "Set1") +
        #scale_color_brewer(palette = "Set1") +
        #stat_ellipse(aes(group = Location, color = Location), linetype = 2) +
        xlab("PC1 (30.3 %)") +
        ylab("PC2 (9.9 %)")
    
      # plot PC1 and PC2 by Biorep
      ggplot(count_wide_mat_rclr_pca_plot, aes(x = PC1, y = PC2, fill = factor(Biorep))) +
        geom_point(shape = 21, size = 4, alpha = 0.8) +
        scale_fill_brewer(palette = "Set1") +
        #scale_color_brewer(palette = "Set1") +
        #stat_ellipse(aes(group = Location, color = Location), linetype = 2) +
        xlab("PC1 (30.3 %)") +
        ylab("PC2 (9.9 %)")
      
      
    # save plot 
    ggsave(paste0(plot_dir,"02_Plot2_Zcomp_CLR_PCA.pdf"), width = 6, height = 4)
    
    # plot PC1 and PC2 by Acidos Present
    ggplot(count_wide_mat_zcompzero_pca_plot, aes(x = PC1, y = PC2, fill = Acido_Present_16S)) +
      geom_point(shape = 21, size = 4, alpha = 0.8) +
      scale_fill_brewer(palette = "Set1") +
      #scale_color_brewer(palette = "Set1") +
      #stat_ellipse(aes(group = Location, color = Location), linetype = 2) +
      xlab("PC1 (42.3 %)") +
      ylab("PC2 (11.8 %)")
    
    # plot PC1 and PC2 by Timepoint
    ggplot(count_wide_mat_zcompzero_pca_plot, aes(x = PC1, y = PC2, fill = factor(Orig_Timepoint))) +
      geom_point(shape = 21, size = 4, alpha = 0.8) +
      scale_fill_brewer(palette = "Set1") +
      #scale_color_brewer(palette = "Set1") +
      #stat_ellipse(aes(group = Location, color = Location), linetype = 2) +
      xlab("PC1 (42.3 %)") +
      ylab("PC2 (11.8 %)")
    
    
    
        
### Beta-Diversity of Non-Editing Samples   

  ## Create metadata without editing experiment samples
  metadata_noedit <- subset(metadata, Experiment == "xylantimecourse")
  metadata_noedit$Acido_Present_16S <- ifelse(metadata_noedit$Acido_Present_16S == "Y", TRUE, FALSE)
    
  
  ## Create count matrix without editing experiment samples
    
    # generate vector of sample names in xylantimecourse
    xylantimecourse_samples <- metadata_noedit$Sample
    
    # subset based on the xylantimecourse vector
    count_wide_mat_noedit <- count_wide_mat[,which(colnames(count_wide_mat) %in% xylantimecourse_samples)]
  
    
  ## Replace zero values with Z-Compositions method
    
    # identify genomes with >=2 positive values
    good_genomes <- apply(count_wide_mat_noedit, 1, function(x) sum(x > 0)) >= 2
    length(good_genomes[which(good_genomes == F)]) # how many genomes to be removed
    nrow(count_wide_mat_noedit) - length(good_genomes[which(good_genomes == F)]) # how many genomes will remain
    
    # remove genomes with zero positive values in any sample
    count_wide_mat_noedit_zcompzero <- count_wide_mat_noedit[good_genomes,]
    
    # impute remaining zeros using zCompositions package
    count_wide_mat_noedit_zcompzero <- zCompositions::cmultRepl(t(count_wide_mat_noedit_zcompzero), output = "p-counts") # Zcompositions needs samples in rows and features in columns
    count_wide_mat_noedit_zcompzero <- t(count_wide_mat_noedit_zcompzero)
    
    
  ## Perform CLR Transformation (Also lite normalization through CLR)
    
    # CLR Transform zComposions imputed data
    count_wide_mat_noedit_zcompzero_clr <- clr.tfm(count_wide_mat_noedit_zcompzero, features = "rows")
    
    
  ## Calculate Achinson Distance Matrix + Make Dendrogram
    
    # calculate Aitchison distance
    count_wide_mat_noedit_zcompzero_dist <- vegdist(t(count_wide_mat_noedit_zcompzero_clr), method = "euclidean") # euclidian dist of clr transformed data is Aitchison distance
    
    # cluster distances using ward method
    count_wide_mat_noedit_zcompzero_clst <- hclust(count_wide_mat_noedit_zcompzero_dist, method = "ward.D")
    
    # make into dendro and extract dendro data 
    count_wide_mat_noedit_zcompzero_dend <- as.dendrogram(count_wide_mat_noedit_zcompzero_clst)
    count_wide_mat_noedit_zcompzero_dend <- ggdendro::dendro_data(count_wide_mat_noedit_zcompzero_dend)
    
    # merge in metadata to labels data frame you want to color text by
    count_wide_mat_noedit_zcompzero_dend$labels <- merge(count_wide_mat_noedit_zcompzero_dend$labels, metadata, by.x = "label", by.y = "Sample")
    
    # draw dendrogram plot 
    ggplot(count_wide_mat_noedit_zcompzero_dend$segments) + 
      geom_segment(aes(x = x, y = y, xend = xend, yend = yend)) +
      geom_text(data = count_wide_mat_noedit_zcompzero_dend$labels, aes(x, y, label = label, color = factor(Biorep)), hjust = 1, angle = 0, size = 4) +
      coord_flip() +
      ggdendro::theme_dendro() +
      #theme(legend.position = "none") + # kill legend 
      ylim(-1000, 1000) + # adjust this to make plot visible
      ggtitle("Samples_Zcomp_CLR_Ward")
    
    # save plot 
    ggsave(paste0(plot_dir,"02_Plot3_noedit_Zcomp_CLR_Ward_Dendro.pdf"), width = 10, height = 15)
    
    
  ## Visualize beta-diversity in PCA
    
    # run PCA 
    count_wide_mat_noedit_zcompzero_pca <- prcomp(count_wide_mat_noedit_zcompzero_clr, center = T, scale = T) # center and scale so value magnitude is negated 
    plot(count_wide_mat_noedit_zcompzero_pca) # plot scree 
    summary(count_wide_mat_noedit_zcompzero_pca)
    
    foo <- count_wide_mat_noedit_zcompzero_pca$x
    
    # merge in metadata 
    count_wide_mat_noedit_zcompzero_pca_plot <- data.frame(Sample = rownames(count_wide_mat_noedit_zcompzero_pca$rotation), count_wide_mat_noedit_zcompzero_pca$rotation)
    count_wide_mat_noedit_zcompzero_pca_plot <- merge(count_wide_mat_noedit_zcompzero_pca_plot, metadata_noedit, by = "Sample")
    
    # plot PC1 and PC2 by Biorep
    ggplot(count_wide_mat_noedit_zcompzero_pca_plot, aes(x = PC1, y = PC2, fill = factor(Biorep))) +
      geom_point(shape = 21, size = 4, alpha = 0.8) +
      scale_fill_brewer(palette = "Set1") +
      #scale_color_brewer(palette = "Set1") +
      #stat_ellipse(aes(group = Location, color = Location), linetype = 2) +
      xlab("PC1 (45.3 %)") +
      ylab("PC2 (9.1 %)")
    
    # save plot 
    ggsave(paste0(plot_dir,"02_Plot4_noedit_Zcomp_CLR_PCA.pdf"), width = 6, height = 4)
    
    # plot PC1 and PC2 by Acidos Present
    ggplot(count_wide_mat_noedit_zcompzero_pca_plot, aes(x = PC1, y = PC2, fill = Acido_Present_16S)) +
      geom_point(shape = 21, size = 4, alpha = 0.8) +
      scale_fill_brewer(palette = "Set1") +
      #scale_color_brewer(palette = "Set1") +
      #stat_ellipse(aes(group = Location, color = Location), linetype = 2) +
      xlab("PC1 (45.3 %)") +
      ylab("PC2 (9.1 %)")
    
    # save plot 
    ggsave(paste0(plot_dir,"02_Plot5_noedit_Zcomp_CLR_PCA.pdf"), width = 6, height = 4)
    
    # plot PC1 and PC2 by Timepoint
    ggplot(count_wide_mat_noedit_zcompzero_pca_plot, aes(x = PC1, y = PC2, fill = factor(Orig_Timepoint))) +
      geom_point(shape = 21, size = 4, alpha = 0.8) +
      scale_fill_brewer(palette = "Set1") +
      #scale_color_brewer(palette = "Set1") +
      #stat_ellipse(aes(group = Location, color = Location), linetype = 2) +
      xlab("PC1 (42.3 %)") +
      ylab("PC2 (11.8 %)")
    

  ## Calculate Variable Influence on Compositions using PERMANOVA (adonis in vegan)
    
    # set seed
    set.seed(123)
    
    # Run all main effects marginally
    adonis2(count_wide_mat_noedit_zcompzero_dist ~ Acido_Present_16S + factor(Biorep) + factor(Timepoint) + factor(Orig_Timepoint), data = metadata_noedit, permutations = 999, by = "margin")
    
    # Run all main effects sequentially
    adonis2(count_wide_mat_noedit_zcompzero_dist ~ Acido_Present_16S + factor(Biorep) + factor(Timepoint) + factor(Orig_Timepoint), data = metadata_noedit, permutations = 999)

    # Run all main effects sequentially swapping timepoint factors
    adonis2(count_wide_mat_noedit_zcompzero_dist ~ Acido_Present_16S + factor(Biorep) + factor(Orig_Timepoint) + factor(Timepoint), data = metadata_noedit, permutations = 999)
    
    # Run all main effects sequentially swapping timepoint factors
    adonis2(count_wide_mat_noedit_zcompzero_dist ~ factor(Biorep) * factor(Orig_Timepoint), data = metadata_noedit, permutations = 999)
    
    # Assessement of equal intra group varaince (assumption of permanova)
    # if beta dispersion is significant and adonis is significant we should make sure that there is clear separation across the significant factor in the ordination showing htat there in fact are
    # obvious compositional differneces driving the difference 
    # bd <- betadisper(count_wide_mat_noedit_zcompzero_dist, metadata_noedit$Biorep, type = "median")
    # anova(bd)
    # #permutest(bd)
    # plot(bd,label = T, hull = F, ellipse = T)
    # boxplot(bd)
    # TukeyHSD(bd)
    
