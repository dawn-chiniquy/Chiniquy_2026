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
library(NetCoMi)
library(igraph)

#data("amgut1.filt")
#data("amgut2.filt.phy")


######
### Load Data 
######

### Read in Data 
counts_wide <- read.table("data/coverM_Counts_Wide_Filt.txt", header = T, sep = "\t")
genome_info <- read.table("data/Final_Genomes_Summary_wCore.txt", header = T, sep = "\t")
metadata <- read.table("data/sample_metadata.tsv", header = T, sep = "\t")

### Directories to save plots
plot_dir <- "plots/"




######
### Defining Functions For Analysis
######


### (1) NOT IN Operator for Arg Parseing
'%notin%' <- Negate('%in%')

### (2) Min-max normalization function
min_max_normalize <- function(x) {
  (x - min(x)) / (max(x) - min(x))
}


######
### Filter + Prepare Sample Set For Analysis
######


### Select Sample Names from Metadata - only select enrichment coms
metadata_filt <- subset(metadata, Experiment == "xylantimecourse")
sample_select <- metadata_filt$Sample


### Filter counts_wide Table to metadata_filt Samples + remove unmapped
counts_wide_filt <- counts_wide[,which(colnames(counts_wide) %in% c("Genome",sample_select))]
counts_wide_filt <- subset(counts_wide_filt, Genome != "Unmapped")


### Make Data into a Matrix with Genomes as Columns and Samples as Rows 
genomes_tmp <- counts_wide_filt$Genome
counts_wide_filt_mat <- as.matrix(counts_wide_filt[,-1])
rownames(counts_wide_filt_mat) <- genomes_tmp
counts_wide_filt_mat <- t(counts_wide_filt_mat)




######
### Perfrom Network Analysis with NetCoMi
######


### SparCC based network (R methods for SparCC are BS, need to use python implementation)

  ## Calculate SparCC network 
  spar_net <- netConstruct(data = counts_wide_filt_mat,
                           measure = "sparcc",
                           filtTax = "numbSamp",
                           filtTaxPar = list(numbSamp = 10),
                           #zeroMethod = xxx,
                           #zeroPar = xxx,
                           #normMethod = "none",
                           #sparsMethod = "bootstrap", # use this method for sparcc
                           #thresh = 0.3, # if sparsMethod == threshold
                           #alpha = 0.05,
                           #nboot = 1, # only for bootstrap method
                           #cores = 6, # only for bootstrap method
                           #logFile = "bootlog.txt",
                           verbose = 3,
                           dissFunc = "signed")


  ### Create SparCC Edge List
  spar_net_edge <- spar_net$edgelist1
  spar_net_edge <- data.frame(Source = spar_net_edge$v1,
                              Target = spar_net_edge$v2,
                              Type = "Undirected",
                              Weight = spar_net_edge$asso,
                              Name = paste0(spar_net_edge$v1,"-",spar_net_edge$v2))


spar_net_analyze <- netAnalyze(spar_net,
                               centrLCC = TRUE,
                               clustMethod = "cluster_louvain",
                               hubPar = "eigenvector",
                               weightDeg = FALSE,
                               normDeg = FALSE)
summary(spar_net_analyze)




### Spieceasi based network (This actually seems like a good way to run this reasonably complex software)

  ## Calculate spieceasi network
  spieceasi_net <- netConstruct(data = counts_wide_filt_mat,
                                measure = "spieceasi",
                                measurePar = list(method = "mb"),
                                filtTax = "numbSamp",
                                filtTaxPar = list(numbSamp = 10),
                                verbose = 3,
                                dissFunc = "signed")

  ### Create spieceasi Edge List
  spieceasi_net_edge <- spieceasi_net$edgelist1
  spieceasi_net_edge <- data.frame(Source = spieceasi_net_edge$v1,
                              Target = spieceasi_net_edge$v2,
                              Type = "Undirected",
                              Weight = spieceasi_net_edge$asso,
                              Name = paste0(spieceasi_net_edge$v1,"-",spieceasi_net_edge$v2))

  
### Merge, Assess, and Filter Edge Lists
  
  ## Merge
  merged_net_edge <- merge(spar_net_edge, spieceasi_net_edge, by = "Name")
  
  ## Clean up
  merged_net_edge <- merged_net_edge[,-c(1,6,7,8)]
  colnames(merged_net_edge) <- c("Source", "Target", "Type", "Cor", "Asso")
  
  ## Identify disagreements
  merged_net_edge$Agree <- ifelse(sign(merged_net_edge$Cor) == sign(merged_net_edge$Asso), TRUE, FALSE)
  nrow(merged_net_edge) - sum(merged_net_edge$Agree)
  
  ## Filter disagreements
  merged_net_edge <- subset(merged_net_edge, Agree == T)
  
  ## Assess
  cor.test(merged_net_edge$Cor, merged_net_edge$Asso, alternative = "two.sided", method = "spearman")
  pdf(paste0(plot_dir, "04_plot0_SparCC_vs_spieceasi.pdf"), width = 5, height = 4); plot(merged_net_edge$Cor, merged_net_edge$Asso, xlab = "SparCC", ylab = "spieceasi"); dev.off()
  
  ## Remove non-positive correlations 
  merged_net_edge_pos <- subset(merged_net_edge, Cor > 0)
  

### Create Edge and Node Lists for Gephi  
  # 
  # ## Nodes - All
  # nodes_all <- unique(c(merged_net_edge$Source, merged_net_edge$Target))
  # nodes_all_gephi <- data.frame(Id = nodes_all,
  #                           Label = nodes_all)
  # write.csv(nodes_all_gephi, "nodes_all_gephi.csv", row.names = F, quote = F)
  # 
  # ## Edges - All
  # edges_all_gephi <- data.frame(source = merged_net_edge$Source,
  #                               target = merged_net_edge$Target,
  #                               type = merged_net_edge$Type,
  #                               weight = merged_net_edge$Cor)
  # write.csv(edges_all_gephi, "edges_all_gephi.csv", row.names = F, quote = F)
  # 
  # ## Nodes - Positive
  # nodes_pos <- unique(c(merged_net_edge_pos$Source, merged_net_edge_pos$Target))
  # nodes_pos_gephi <- data.frame(Id = nodes_pos,
  #                               Label = nodes_pos)
  # nodes_pos_gephi <- merge(nodes_pos_gephi, genome_info, by.x = "Id", by.y = "Genome")
  # write.csv(nodes_pos_gephi, "nodes_pos_gephi.csv", row.names = F, quote = F)
  # 
  # ## Edges - Positive
  # edges_pos_gephi <- data.frame(source = merged_net_edge_pos$Source,
  #                               target = merged_net_edge_pos$Target,
  #                               type = merged_net_edge_pos$Type,
  #                               weight = merged_net_edge_pos$Cor)
  # write.csv(edges_pos_gephi, "edges_pos_gephi.csv", row.names = F, quote = F)
  

  
  
######
### Calculate Network Statistics with iGraph
######

  
### Create a weighted graph from the edge list
graph_pos <- graph_from_data_frame(merged_net_edge_pos, directed = FALSE)  # Set 'directed = TRUE' if the relationships are directional

  
### Add Statistics to Graph
  
  ## Communities
  set.seed(123)
  V(graph_pos)$louv_cluster <- membership(cluster_louvain(graph_pos, weights = E(graph_pos)))
  V(graph_pos)$leid_cluster <- membership(cluster_leiden(graph_pos, weights = E(graph_pos)))
  
  ## Node Centrality Metrics
  V(graph_pos)$degree <- degree(graph_pos)
  V(graph_pos)$degree_norm <- degree(graph_pos, normalized = T)
  V(graph_pos)$closeness <- closeness(graph_pos)
  V(graph_pos)$closeness_norm <- closeness(graph_pos, normalized = T)
  V(graph_pos)$closeness_weight_norm <- closeness(graph_pos, weights = E(graph_pos)$Cor, normalized = T)
  V(graph_pos)$betweenness <- betweenness(graph_pos)
  V(graph_pos)$betweenness_norm <- betweenness(graph_pos, normalized = T)
  V(graph_pos)$betweenness_weight_norm <- betweenness(graph_pos, weights = E(graph_pos)$Cor, normalized = T)
  V(graph_pos)$eigen <- eigen_centrality(graph_pos)$vector
  V(graph_pos)$eigen_weight <- eigen_centrality(graph_pos, weights = E(graph_pos)$Cor)$vector
  V(graph_pos)$hub_rank <- (0.25 * rank(degree(graph_pos, normalized = T))) + (0.25 * rank(closeness(graph_pos, normalized = T))) + (0.25 * rank(betweenness(graph_pos, normalized = T))) + (0.25 * rank(eigen_centrality(graph_pos)$vector))
  V(graph_pos)$hub_weight_rank <- (0.25 * rank(degree(graph_pos, normalized = T))) + (0.25 * rank(closeness(graph_pos, weights = E(graph_pos)$Cor, normalized = T))) + (0.25 * rank(betweenness(graph_pos, weights = E(graph_pos)$Cor, normalized = T))) + (0.25 * rank(eigen_centrality(graph_pos, weights = E(graph_pos)$Cor)$vector))
  V(graph_pos)$hub_norm <- (0.25 * min_max_normalize(degree(graph_pos, normalized = T))) + (0.25 * min_max_normalize(closeness(graph_pos, normalized = T))) + (0.25 * min_max_normalize(betweenness(graph_pos, normalized = T))) + (0.25 * min_max_normalize(eigen_centrality(graph_pos)$vector))
  V(graph_pos)$hub_weight_norm <- (0.25 * min_max_normalize(degree(graph_pos, normalized = T))) + (0.25 * min_max_normalize(closeness(graph_pos, weights = E(graph_pos)$Cor, normalized = T))) + (0.25 * min_max_normalize(betweenness(graph_pos, weights = E(graph_pos)$Cor, normalized = T))) + (0.25 * min_max_normalize(eigen_centrality(graph_pos, weights = E(graph_pos)$Cor)$vector))
  #V(graph_pos)$hub_norm <- (0.25 * degree(graph_pos, normalized = T)) + (0.25 * closeness(graph_pos, weights = E(graph_pos)$Cor, normalized = T)) + (0.25 * betweenness(graph_pos, weights = E(graph_pos)$Cor, normalized = T)) + (0.25 * eigen_centrality(graph_pos, weights = E(graph_pos)$Cor)$vector)
  
### Add Metadata to Graph
  
  ## Build graph metadata df
  graph_pos_nodes <- bind_cols(vertex_attr(graph_pos))
  
  ## Merge with genome metadata
  graph_pos_nodes <- merge(graph_pos_nodes, genome_info, by.x = "name", by.y = "Genome", all.x = T, sort = F)

  ## Add important metadata to graph
  V(graph_pos)$Phylum <- graph_pos_nodes$Phylum
  V(graph_pos)$Class <- graph_pos_nodes$Class
  V(graph_pos)$Core_MB <- graph_pos_nodes$Core_Microbiome
  V(graph_pos)$Occupancy <- graph_pos_nodes$Frac_Pres_Exp
  
  
    
### Write Graph
write.graph(graph_pos, file = "merged_net_pos.graphml", format = "graphml")
write.table(data.frame(vertex_attr(graph_pos)), file = "merged_net_pos.tsv")


### Calculate General Statistical Properties of Network
vcount(graph_pos)
ecount(graph_pos)
edge_density(graph_pos)
diameter(graph_pos, directed = FALSE)
mean_distance(graph_pos, directed = FALSE)
transitivity(graph_pos, type = "global")
transitivity(graph_pos, type = "localaverage")
assortativity_degree(graph_pos)

set.seed(123)
community <- cluster_louvain(graph_pos, weights = E(graph_pos))
sizes(community)
modularity(community)

######
### Compare Network Stats of Core MB and Communities
######

p1 <- ggplot(subset(graph_pos_nodes, leid_cluster %in% c(6,8,9)), aes(x = as.factor(leid_cluster), y = degree_norm)) + geom_boxplot(); ggsave(paste0(plot_dir, "04_plot1_leid_degree_norm.pdf"), p1, width = 6, height = 4)
p2 <- ggplot(subset(graph_pos_nodes, leid_cluster %in% c(6,8,9)), aes(x = as.factor(leid_cluster), y = betweenness_weight_norm)) + geom_boxplot(); ggsave(paste0(plot_dir, "04_plot2_leid_betweenness.pdf"), p2, width = 6, height = 4)
p3 <- ggplot(subset(graph_pos_nodes, leid_cluster %in% c(6,8,9)), aes(x = as.factor(leid_cluster), y = closeness_weight_norm)) + geom_boxplot(); ggsave(paste0(plot_dir, "04_plot3_leid_closeness.pdf"), p3, width = 6, height = 4)
p4 <- ggplot(subset(graph_pos_nodes, leid_cluster %in% c(6,8,9)), aes(x = as.factor(leid_cluster), y = eigen_weight)) + geom_boxplot(); ggsave(paste0(plot_dir, "04_plot4_leid_eigen.pdf"), p4, width = 6, height = 4)
p5 <- ggplot(subset(graph_pos_nodes, leid_cluster %in% c(6,8,9)), aes(x = as.factor(leid_cluster), y = hub_norm)) + geom_boxplot(); ggsave(paste0(plot_dir, "04_plot5_leid_hub_norm.pdf"), p5, width = 6, height = 4)
p6 <- ggplot(subset(graph_pos_nodes, leid_cluster %in% c(6,8,9)), aes(x = as.factor(leid_cluster), y = hub_weight_norm)) + geom_boxplot(); ggsave(paste0(plot_dir, "04_plot6_leid_hub_weight.pdf"), p6, width = 6, height = 4)

p7 <- ggplot(subset(graph_pos_nodes, leid_cluster %in% c(6,8,9)), aes(x = as.factor(louv_cluster), y = degree_norm)) + geom_boxplot(); ggsave(paste0(plot_dir, "04_plot7_louv_degree_norm.pdf"), p7, width = 6, height = 4)
p8 <- ggplot(subset(graph_pos_nodes, leid_cluster %in% c(6,8,9)), aes(x = as.factor(louv_cluster), y = betweenness_weight_norm)) + geom_boxplot(); ggsave(paste0(plot_dir, "04_plot8_louv_betweenness.pdf"), p8, width = 6, height = 4)
p9 <- ggplot(subset(graph_pos_nodes, leid_cluster %in% c(6,8,9)), aes(x = as.factor(louv_cluster), y = closeness_weight_norm)) + geom_boxplot(); ggsave(paste0(plot_dir, "04_plot9_louv_closeness.pdf"), p9, width = 6, height = 4)
p10 <- ggplot(subset(graph_pos_nodes, leid_cluster %in% c(6,8,9)), aes(x = as.factor(louv_cluster), y = eigen_weight)) + geom_boxplot(); ggsave(paste0(plot_dir, "04_plot10_louv_eigen.pdf"), p10, width = 6, height = 4)
p11 <- ggplot(subset(graph_pos_nodes, leid_cluster %in% c(6,8,9)), aes(x = as.factor(louv_cluster), y = hub_norm)) + geom_boxplot(); ggsave(paste0(plot_dir, "04_plot11_louv_hub_norm.pdf"), p11, width = 6, height = 4)
p12 <- ggplot(subset(graph_pos_nodes, leid_cluster %in% c(6,8,9)), aes(x = as.factor(louv_cluster), y = hub_weight_norm)) + geom_boxplot(); ggsave(paste0(plot_dir, "04_plot12_louv_hub_weight.pdf"), p12, width = 6, height = 4)



pdf(paste0(plot_dir, "04_plot13_hist_degree.pdf"), width = 5, height = 4); hist(degree(graph_pos, normalized = T)); dev.off()
pdf(paste0(plot_dir, "04_plot14_hist_closeness.pdf"), width = 5, height = 4); hist(closeness(graph_pos, normalized = T)); dev.off()
pdf(paste0(plot_dir, "04_plot15_hist_betweenness.pdf"), width = 5, height = 4); hist(betweenness(graph_pos, normalized = T)); dev.off()
pdf(paste0(plot_dir, "04_plot16_hist_eigen.pdf"), width = 5, height = 4); hist(eigen_centrality(graph_pos)$vector); dev.off()

pdf(paste0(plot_dir, "04_plot17_hist_degree_norm.pdf"), width = 5, height = 4); hist(min_max_normalize(degree(graph_pos, normalized = T))); dev.off()
pdf(paste0(plot_dir, "04_plot18_hist_closeness_norm.pdf"), width = 5, height = 4); hist(min_max_normalize(closeness(graph_pos, normalized = T))); dev.off()
pdf(paste0(plot_dir, "04_plot19_hist_betweenness_norm.pdf"), width = 5, height = 4); hist(min_max_normalize(betweenness(graph_pos, normalized = T))); dev.off()
pdf(paste0(plot_dir, "04_plot20_hist_eigen_norm.pdf"), width = 5, height = 4); hist(min_max_normalize(eigen_centrality(graph_pos)$vector)); dev.off()


    
    


