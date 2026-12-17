library(data.table)
library(ggplot2)
library(vegan)
library(zCompositions)
library(indicspecies)
library(DHARMa)
library(emmeans)
library(dplyr)
library(tidyr)

##### Define Functions ##### 

#### Function 1: notin
'%notin%' <- Negate('%in%')

farrowAndBall_palette <- c(
  "#4d5b6a" #Stiffkey Blue
  ,"#6a90b4" #Cook's Blue
  ,"#599ec4" #ST Giles Blue
  ,"#a1c5c8" #Blue Ground
  ,"#7997a1" #Stone Blue
  ,"#427e83" #Vardo  #284C4F,356569,68989C,8EB2B5,B3CBCD
  ,"#84b59c" #Arsenic
  ,"#919f70" #Yeabridge Green
  ,"#686a47" #Bancha #535539,3E402B,86886C,A4A691,C3C3B5
  ,"#c8bd83" #Churlish Green
  ,"#cb9e59" #India Yellow
  ,"#ecc363" #Babouche  #BD9C4F,8E753B,5E4E28,F0CF82,F4DBA1 
  ,"#c57b67" #Red Earth
  ,"#d65f3d" #Charlotte's Locks
  ,"#a04344" #Incarnadine
  ,"#bf7a8f" #Rangwali  #996272,734956,CC95A5,D9AFBC,E5CAD2
  ,"#8d8089" #Brassica
  ,"#50414c" #Pelt
  ,"#e5e0db" #Strong White
  ,"#444546" #Off-Black
)



##### Import data ##### 

  #### CAZyme Counts by Genome
  
    cazy_counts <- fread("../tables/01_Input_Data/CAZyme_Counts.txt")
  
    ### Make Matrix
    cazy_counts_mat <- as.matrix(cazy_counts[,-1], rownames = cazy_counts$Bin)


  #### CAZyme Metadata
  cazy_metadata <- fread("../tables/01_Input_Data/CAZyme_Metadata.txt")

  
  #### Genome Metadata
  genome_metadata <- fread("../tables/01_Input_Data/Genome_metadata.txt")
  

  

##### Filtering Criteria Applied to Genomes / Phyla #####

  #### Examine Phyla
  plyr::count(genome_metadata$R226_Phylum)
  
  
  #### Create Filtered Genome List (No Archaea + Only Good Genomes)
  filt_genomes <- subset(genome_metadata, R226_Kingdom != "Archaea" & Contamination <= 5 & Completeness >= 70)$Bin
  
  
  #### Filter cazy_counts matrix
  cazy_counts_mat_filt <- cazy_counts_mat[which(rownames(cazy_counts_mat) %in% filt_genomes),]
  
  
  #### Remove CAZymes that have no occurance
  cazy_counts_mat_filt <- cazy_counts_mat_filt[,which(colSums(cazy_counts_mat_filt) != 0)]
  
  
  #### Create filtered genome_metadata
  genome_metadata_filt <- subset(genome_metadata, Bin %in% filt_genomes)

  
  
  
##### Unique CAZyme Analysis #####

  #### Identify Unique CAZymes
  cazy_unique <-  apply(cazy_counts_mat_filt, 2 , function(x) sum(x > 0)) == 1
  cazy_unique <- cazy_counts_mat_filt[,cazy_unique]
  
  
  #### Create table of unique enzymes
  cazy_unique <- melt(data.table(Bin = rownames(cazy_unique), cazy_unique))
  cazy_unique <- subset(cazy_unique, value != 0)
  colnames(cazy_unique) <- c("Bin", "Annotation", "Count")
  
  
  #### Merge in metadata and clean up
  cazy_unique <- merge(cazy_unique, cazy_metadata, by = "Annotation", all.x = T)
  cazy_unique <- merge(cazy_unique, genome_metadata, by = "Bin", all.x =T)
  cazy_unique <- cazy_unique[,c(1:7, 9:11, 13, 18, 19)]
  
  
  #### Write data out
  #fwrite(cazy_unique, "../tables/02_Analysis_Tables/CAZyme_Unique.txt", quote = F, sep = "\t")
  
  
  
  
##### Normalize Values and PCA + UMAP #####
  
  #### CLR Normalize Values
    
    ### only keep ASVs with >= 2 postive values across all samples
    cazy_counts_mat_filt_no0 <- apply(cazy_counts_mat_filt, 2 , function(x) sum(x > 0)) >= 2
    sum(cazy_counts_mat_filt_no0)
    cazy_counts_mat_filt_no0 <- cazy_counts_mat_filt[,cazy_counts_mat_filt_no0]
  
    ### impute zeros using zCompositions (needs samples in rows and ASVs in columns)
    cazy_counts_mat_filt_no0 <- zCompositions::cmultRepl(cazy_counts_mat_filt_no0,
                                                            output = "p-counts",
                                                            z.delete = F)
    
    ### CLR Normalization (expects samples in rows and ASVs in columns) 
    cazy_counts_mat_filt_no0_clr <- vegan::decostand(cazy_counts_mat_filt_no0, method = "clr") 
  
      
  #### Run PCA
    
    ### PCA
    pca_input <- cazy_counts_mat_filt_no0_clr
    pca_out <- prcomp(pca_input, center = T, scale. = F)
    
    ### Evaluate variance explained
    pca_out_var <- data.frame(PC = paste0("PC", 1:ncol(pca_out$x)),
                              PropVar = (pca_out$sdev^2 / sum(pca_out$sdev^2)),
                              CumVar = cumsum(pca_out$sdev^2 / sum(pca_out$sdev^2)))
    
    ### Gerenate plotting data for PCoA 
    
      ## Select PCs that explain >= 5% of variance
      pca_out_select <- which(pca_out_var$PropVar >= 0.05)
      
      ## Create dataframe of selected PCs and their values 
      pca_out_plot <- data.frame(Bin = rownames(pca_out$x),
                                 pca_out$x[,pca_out_select],
                                 row.names = NULL)
    
      ## Merge in metadata 
      pca_out_plot <- merge(pca_out_plot, genome_metadata, by = "Bin")
      
    ### Plot PCA
    ggplot(pca_out_plot, aes(x = PC1, y = PC2, color = R226_Phylum,shape = Recalcitrant)) + 
      geom_point()+
      scale_color_manual(values = c(farrowAndBall_palette[c(20,4,12,2,6,15,14,16,17,13,8,9,10)]))
      
    #ggplot(pca_out_plot, aes(x = PC1, y = PC2, color = Recalcitrant)) +
    #  geom_point()
      
      
  #### Run PERMANOVA
    
    ### Calculate distance matrix
    cazy_counts_mat_filt_no0_ach <- vegan::vegdist(cazy_counts_mat_filt_no0_clr, method = "euclidean")
    
  ### PERMANOVA
    set.seed(123)
    vegan::adonis2(cazy_counts_mat_filt_no0_ach ~ R226_Phylum,
                   data = genome_metadata_filt,
                   permutations = 9999,
                   by = "terms")
    
      
  #### UMAP
  
    ### Run UMAP
    umap_in <- cazy_counts_mat_filt_no0_clr
    umap_out <- umap::umap(umap_in)
  
    ### Generate plotting data for UMAP
    umap_plot <- data.frame(Bin = rownames(umap_out$layout),
                            UMAP1 = umap_out$layout[,1],
                            UMAP2 = umap_out$layout[,2])
    ### Merge in metadata 
    umap_plot <- merge(umap_plot, genome_metadata, by = "Bin")
    
    ### Plot UMAP
    ggplot(umap_plot, aes(x = UMAP1, y = UMAP2, color = R226_Phylum)) +
      geom_point()+
      scale_color_manual(values = c(farrowAndBall_palette[c(20,4,12,2,6,15,14,16,17,13,8,9,10)]))+
      theme_bw()
     # scale_shape_manual(values = c(8, 16))
    
    ggplot(umap_plot, aes(x = UMAP1, y = UMAP2, color = Recalcitrant)) +
      geom_point()

ggsave(last_plot(),filename="./umap_newcolor.pdf",height = 5,width = 7)
  

##### Tests of Significantly Different CAZymes Between Recalcitrant and Not #####

    #### Make output variables
    cazy_recal_res <- data.frame(Annotation = colnames(cazy_counts_mat_filt_no0_clr),
                                 Anova_Coeff = NA,
                                 Anova_pval = NA,
                                 emm_est = NA,
                                 emm_se = NA,
                                 recal_elevated = NA,
                                 emm_pval = NA)
    cazy_recal_mod <- list()

    
    #### For loop for statistical test
    for (i in 1:nrow(cazy_recal_res)){
      
      ### Build testing df
      tmp_cazy <- colnames(cazy_counts_mat_filt_no0_clr)[i]
      cazy_tmp <- data.frame(Bin = rownames(cazy_counts_mat_filt_no0_clr),
                             Abund = cazy_counts_mat_filt_no0_clr[,i])
      cazy_tmp <- merge(cazy_tmp, genome_metadata, by = "Bin")
      
      ### Run LM
      lm_tmp <- glm(Abund ~ Recalcitrant, data = cazy_tmp)
      cazy_recal_mod[[i]] <- lm_tmp
      anova_tmp <- car::Anova(lm_tmp)
      cazy_recal_res[i,2] <- anova_tmp$`LR Chisq`
      cazy_recal_res[i,3] <- anova_tmp$`Pr(>Chisq)`
      
      ### Compare values using emm
      emm <- emmeans::emmeans(lm_tmp, ~ Recalcitrant)
      cazy_recal_res[i,4] <- summary(contrast(emm, method = "pairwise"))$estimate
      cazy_recal_res[i,5] <- summary(contrast(emm, method = "pairwise"))$SE
      cazy_recal_res[i,6] <- ifelse(cazy_recal_res[i,4] > 0, FALSE, TRUE)
      cazy_recal_res[i,7] <- summary(contrast(emm, method = "pairwise"))$p.value

    }

    
    #### Create final output table
      
      ### correct for multiple testing
      cazy_recal_res$anova_fdr <- p.adjust(cazy_recal_res$Anova_pval, method = "fdr")
      cazy_recal_res$emm_fdr <- p.adjust(cazy_recal_res$emm_pval, method = "fdr")
      
      ### Merge in metadata
      cazy_recal_res <- merge(cazy_recal_res, cazy_metadata, by = "Annotation")
      
      ### filter data
      cazy_recal_res_sig <- subset(cazy_recal_res, anova_fdr <= 0.05 & emm_pval <= 0.05)
      
      ### write data
      fwrite(cazy_recal_res, "../tables/02_Analysis_Tables/CAZyme_Recalcitrant_All.txt", quote = F, sep = "\t")
      fwrite(cazy_recal_res_sig, "../tables/02_Analysis_Tables/CAZyme_Recalcitrant_Sig.txt", quote = F, sep = "\t")
      
      # ggplot(cazy_tmp, aes(x = Abund, y = Recalcitrant)) +
      #   geom_boxplot()
      
      
    #### Create final output plot
    
      ### Parse cazy_recal_res_sig
      df <- data.frame(recal_elevated = cazy_recal_res_sig$recal_elevated,
                       Substrate_Class = cazy_recal_res_sig$Substrate_Class)
      
      ### Fix some errors
      df$Substrate_Class <- sub("Amino_Sugar", "Aminosugar", df$Substrate_Class)
      
      ### Count instances of substrate class by group
      df_counts <- df %>%
          separate_rows(Substrate_Class, sep = "\\|") %>% # Separate the category column into multiple rows
          group_by(recal_elevated, Substrate_Class) %>% # Group by flag (TRUE/FALSE) and each word
          summarise(n = n(), .groups = "drop") %>% # Count instances
          arrange(recal_elevated, desc(n))
        
        print(df_counts)
      
        
    
##### Produce Additonal  #####
    
    
    