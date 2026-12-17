##################################################################
####### DiversityR ###############################################
##################################################################
# This script takes an OTU table and a mapping file containing categorical metadata
# (ie. sample type, sampling site, sample time point, replicate number, sequencing plate, etc.)
# for the samples and provides analysis and summary stats based on these metadata. For the purposes
# of this script, analyses are often done on 'groups' and/or 'subsets'. For group analysis, all 
# samples are grouped by the levels of a specific factor and the mean, or median statistic is presented
# for each group. For subset analysis, only samples matching a PARTICULAR level of a factor are included
# in the analysis, and the statisitic for each sample is displayed individually.

# The script does the following:

# 0) Generation of boxplots for chloroplast, mitochondrial, or total readcounts
#     for samples groups and sample subsets by each mapping factor (ie. sample type).
# 1) Generation of heatmaps of log-transformed phyla-level abundance for all samples and for subsets 
#    by each mapping factor.
# 2) Generation of barplots of relative abundance by kingdom, phylum,
#   or other phyla-levels, for sample groups and for sample subsets for each mapping factor.
# 3) Shannon Diversity statistics for samples groups and for sample subsets each mapping
#     factor.
# 4) Distance Matrices (Bray-Curtis, Jaccard, etc.) are created for all samples and for 
#    sample subsets.
# 5) and 6) Hierarchical Clustering and Dendrograms are plotted for all distances created in 
#    step 4; ie. for all samples and for sample subsets
# 6) Analysis of Similarity R (AnoSim R) is complied for every distance created for all samples,
#    for each factor within the mapping file.
# 7) PCoA plots. For each distance object created for all samples and for all sample
#    subsets, a series of PCoA plots are genereated for each factor in the mapping file.
# 8) NMDS. For each distance object created for all samples, a series of NMDS plots are 
#     genereated for each factor in the mapping file.
# 9) Indicator Species Analysis. Two tables are produced for each factor in the mapping file;
#    one containing all indicator species for each level of that factor, and one containing only
#    the statistically significant (p<0.01) ones.

##################################################################
#### PRELIMINARY PROCESSING OF OTU TABLES AND MAPPING FILES ######
##################################################################

# NOTE: The mapping file should have the leading '#' removed!

# NOTE: If more than one plate have been processed together, make sure the sample
# names in the mapping file and otu table are the same. Julien's script
# combine_fastq_libraries.pl changes sample names by appending the run name.

# NOTE: for this R-based analysis, the community otu table column names (Samples)
# should have “-” changed to “_”, should have no “#” sign in the upper left
# cell, and should have the top left cell read “OTU_ID” (with an underscore).

##################################################################
#### OPEN LIBRARIES ##############################################
##################################################################
# This section of the script opens a variety of libraries containing
# functions required for the analyses performed below.

#library(gplots)#used in heat map generation
library(vegan)#used in AnoSim
library(RColorBrewer)# required for hierarchical clustering
library(labdsv) #required for hierarchical clustering: WARNING Error thrown when indval called for labdsv v1.6.1
#reverted back to version1.5.0 with manual install from archived site:http://cran.r-project.org/src/contrib/Archive/labdsv/
#download and : install.packages("packagename.tar.gz",repo=NULL,type="source")
library(ape)#required for PCA
#library(BiodiversityR)#required for PCA
library(ecodist)#required for NMDS
#library(ellipse)#required for NMDS
#library(MASS)#required for NMDS
#library(indicspecies) #for indicator species analysis
library(VennDiagram)
library(reshape2)
library(ggplot2)
library(sna)#for co-occurence plots.
library(colorspace)#for HCL derived palettes in rel abundance plots.

##################################################################
#### GENERAL FUNCTIONS DEFINED ###################################
##################################################################

# This section of the script describes general functions necessary 
# for the analyses below.

# Gets the appropriate metadata for a given OTU or distance object

get_env<-function(OTU_table_current,refactor=TRUE) {
  
  if(class(OTU_table_current)=="dist") {
    env<-raw_env
    env<-env[c(labels(OTU_table_current)),] 
    env<-env[complete.cases(env),]
  } else if(class(OTU_table_current)=="data.frame") {
    env<-raw_env
    env<-env[c(rownames(OTU_table_current)),] 
    env<-env[complete.cases(env),]    
  } else {
    stop("Object passed to get_env is not an data.frame or distance object")
  } 
  if(refactor==TRUE) {
    for(i in names(env)){
      env[,names(env)==i]<- factor(env[,names(env)==i])
    }
  }
  return(env)
}

#This function gets a secondary subset of an OTU table (splitting the original OTU table by factor A and factor B, for instance including only all rhizosphere samples from time point 1)
get_secondary_subset_OTU_table<-function(OTU_table_current_name,factor,level,refactor=TRUE) {
  
  OTU_table_current<- get(OTU_table_current_name)
  env_current<-get_env(OTU_table_current)
  
  subset_OTU_table_current  <- subset(OTU_table_current,env_current[,names(env_current)==factor]==level)
  
  subset_OTU_table_current_name<-gsub("_OTU_readcounts","",OTU_table_current_name,perl=T)
  subset_OTU_table_current_name<- paste(subset_OTU_table_current_name,"_",factor,"_",level,"_OTU_readcounts",sep="")
  
  assign(paste(subset_OTU_table_current_name),subset_OTU_table_current,envir=globalenv())
  
}

# This function builds a color palette for the rel. abundance plots
# based on the libary "colorspace" and the number of possible plottable taxa "n" for a given rank.

get_hcl_palatte<-function(n) {
  #n is number of taxa
  
  
  palC<-c("")
  if(n<75) {
    
    pal2<-sequential_hcl(ceiling(n/6),h=0,c=c(100,100),l=c(10,100),power=1.0)
    pal3<-sequential_hcl(ceiling(n/6),h=40,c=c(100,100),l=c(40,120),power=1.0)
    pal4<-sequential_hcl(ceiling(n/6),h=80,c=c(100,100),l=c(40,120),power=1.0)
    pal5<-sequential_hcl(ceiling(n/6),h=160,c=c(100,100),l=c(40,120),power=1.0)
    pal6<-sequential_hcl(ceiling(n/6),h=240,c=c(100,100),l=c(40,120),power=1.0)
    pal7<-sequential_hcl(ceiling(n/6),h=280,c=c(100,100),l=c(30,100),power=1.4)
    
    for(i in c(1:(ceiling(n/6)))) { 
      
      palC[6*i-5]=pal2[i] 
      palC[6*i-4]=pal3[i] 
      palC[6*i-3]=pal4[i] 
      palC[6*i-2]=pal5[i] 
      palC[6*i-1]=pal6[i]
      palC[6*i]=pal7[i]
      
    }
  } else {
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print(paste("Too many taxa to use HCL-color palette; using the rainbow palette.",sep=" "))
    sink()
    palC<-rainbow(n)
  }
  palC<-palC[c(1:n)]
  return(palC)
}

# Gets the appropriate taxanames for the OTUs in the current OTU table
get_taxa_names <- function(OTU_table_current) {
  taxa_names_current<- as.data.frame(taxa_names[c(names(OTU_table_current)),])
  taxa.names<- taxa_names_current[,c(1)]
  return(taxa.names)
}

#Gets the colors for the current factor for subset OTU tables.
get_colors_current <- function(env_current,factor) {
  col_original<-get(paste("col_",factor,sep=""))
  col_current<-col_original[levels(raw_env[,names(raw_env)==factor])%in%levels(env_current[,names(env_current)==factor])]
  return(col_current)
}

get_maximum_levels <- function(env_current) {
  maximum_levels<-1
  for(level in names(env_current)){
    if(nlevels(env_current[,names(env_current)==level])>maximum_levels){
      maximum_levels<-nlevels(env_current[,names(env_current)==level])
    }
  }
  return(maximum_levels)
}

# Sets the working directory to the specified subdirectory, 
# or creates it if it doesn't exist
set_directory <- function(mainDir,subDir) {
  
  if (file.exists(subDir)){
    setwd(file.path(mainDir, subDir))
  } else {
    dir.create(file.path(mainDir, subDir))
    setwd(file.path(mainDir, subDir))
    
  }  
}

#Makes legends for deciphering the color coding in figures.
make_legend_figure<-function() {
  set_directory("./","Legends")
  for (factor in names(raw_env)) {
    dev.new()
    plot.new()
    par(mar=c(5,5,5,5))
    col_current<-get(paste("col_",factor,sep=""))
    
    if(length(col_current)==nlevels(raw_env[,names(raw_env)==factor])) {
      legend('center',levels(raw_env[,names(raw_env)==factor]),fill=col_current,
             bty="n",cex=min(c(1,(10/length(levels(raw_env[,names(raw_env)==factor]))))),pt.cex=min(c(1,(10/length(levels(raw_env[,names(raw_env)==factor]))))),text.col="black",title=paste("Legend for ",factor,sep=""),
             title.col="black")
      dev.print(pdf,paste("Legend_",factor,".pdf",sep="")) 
      
      dev.off() 
      
    } else {
      sink(split=T,append=T,paste(root_directory,"Error_file.txt",sep=""))
      print(paste("The color list for factor", factor,"contains the wrong number of items."))
      print(rownames(OTU_table)[c(bad_samplenames)])
      sink()
    }
  }
  setwd("../")
}

# This sets the order to have samples in for downstream analysis. 
# Should be customized for each new dataset. Specified in the 
# get_env_function call.
order_object <- function(object) {
  order_env<-get_env(object)
  for (factors in factors_for_sortorder) {
    object<-object[order(order_env[,colnames(order_env)==factors]),]
    order_env<-get_env(object)
  } 
  return(object)
}

measurableOTUs <- function(otu_table, numofcounts, numofsamples) {
  
  otu_kept <- {} 
  
  for (i in 1:dim(otu_table)[2]) {
    current_otu <- otu_table[,c(i)]
    if( sum(current_otu>numofcounts) > numofsamples) {
      otu_kept <- c(otu_kept, colnames(otu_table)[i])
    }    
  }
  otu_table_out <- otu_table[,colnames(otu_table) %in% otu_kept]
  return(otu_table_out)
}

test_samplenames<- function(OTU_table,raw_env) {
  
  in_env <-setdiff(rownames(raw_env),rownames(OTU_table))
  in_OTU <-setdiff(rownames(OTU_table),rownames(raw_env))
  sink(split=T,append=T,paste(root_directory,"Error_file.txt",sep=""))
  #print(paste("The following samplenames are in the metadata file but not in the OTU table:",in_env))
  print("The following samplenames are in the metadata file but not in the OTU table:")
  print(in_env)
  sink()
  
  sink(split=T,append=T,paste(root_directory,"Error_file.txt",sep=""))
  #print(paste("The following samplenames are in the OTU table, but not in the metadata file:",in_OTU))
  print("The following samplenames are in the OTU table, but not in the metadata file:")
  print(in_OTU)
  sink()
  
  bad_samplenames<-grep("\\W",rownames(OTU_table),perl=T)
  sink(split=T,append=T,paste(root_directory,"Error_file.txt",sep=""))
  print("The following samplenames contain bad (non-word) characters:")
  print(rownames(OTU_table)[c(bad_samplenames)])
  sink()
  
  raw_env<- raw_env[rownames(OTU_table),]
  return(raw_env)
  
}

#This function takes a distance object and a character vector with sample names in the distance boject
#and returns the subset distance object with only those samples.
subset_distance<-function(distance_full_name,subset_vector) {
  
  distance_full<-get(distance_full_name)
  distance_df<- as.data.frame(as.matrix(distance_full))
  distance_subset_df<-distance_df[c(subset_vector),c(subset_vector),]
  distance_subset<-as.dist(as.matrix(distance_subset_df))
  return(distance_subset)
  
}

##################################################################
#### SECTION SPECIFIC FUNCTIONS  #################################
##################################################################
# The remaining functions are grouped by the analyis type that they
# support.

##################################################################
#### IMPORT OTU TABLE FUNCTIONS  #################################
##################################################################

# This section of the script opens the OTU table as a table and 
# creates several permutations of the OTU table for downstream
# analyses.

# OTU_table                     the transposed table, rows are samples, columns are 
#                                 OTUs, all samples with less than 'minreadspersample' number
#                                 of reads discarded 
# OTU_table_rare                all samples rarefied to 'rarifycount' number of reads 
# OTU_table_rare_log            log 10 transformed rarefied file. 
# OTU_table_measurable          as OTU_table, but with OTUs removed that do not 
#                                 have at least 'threshold_readcount' min reads,
#                                 in at least 'threshold_sample' samples,  
# OTU_table_measurable_rare     as OTU_table_measurable, but with samples rarefied
#                                 to 'rarifycount' reads per sample 
# OTU_table_measurable_rare_log as OTU_table_measurable_rare, but with log transformed 
#                                 readcounts 


# This function takes a transposed otu table (columns are OTUs and rows are samples)
# and a minimum number of read counts and minimum number of samples and removes all OTUs 
# that do not have at least the numofcounts in at least min numberofsamples. Suggested values
# for these can be derived from the threshold_OTU script. 


get_OTU_tables <- function(otu_table_filename,minreadspersample,rarifycount,
                           threshold_sample,threshold_readcount) {
  
  if (!(file.exists(otu_table_filename))) {
    stop("The OTU table file doesn't exist")
  } 
  
  if (rarifycount> minreadspersample) {
    stop("Some samples have less than the minimum number of reads for rarifying.")
    # Tests for minimum number of reads for rarifying.
  }
  
  OTU_table_raw <- read.table(otu_table_filename, header=TRUE,row.names=1,sep='\t',check.names=F)
  # Using sep = '\t' removes the need for eliminating spaces in the colnames in 
  # excel before importing to R.
  
  taxa_names <- as.data.frame(OTU_table_raw[,dim(OTU_table_raw)[2]])
  OTU_ID<-rownames(OTU_table_raw)
  rownames(taxa_names)<- OTU_ID
  colnames(taxa_names) <- c("Consensus.lineage")
  assign("taxa_names",cbind(taxa_names,OTU_ID),envir=globalenv())
  #taxa.names = taxa_names$Consensus.lineage
  # Saves the OTU ID and RDP lineage for future use in a table called taxa_names.
  
  OTU_table = as.data.frame(t(as.matrix(OTU_table_raw[,-dim(OTU_table_raw)[2]])))
  # Removes consensus lineage column and transposes
  # the OTU_table_raw table, so that rows are samples and columns are OTUs,
  # and makes a dataframe.
  
  # sort(rowSums(OTU_table))
  # Gives the sorted readcounts for all samples. This can be used to determine a reasonable
  # threshold for the number of reads in the rarefaction below. A value between 1000 and 10,000
  # is typical.
  
  assign("OTU_table_full", OTU_table[rowSums(OTU_table)>minreadspersample,],envir=globalenv())
  # Removes all samples with less than the specified number of reads, which is necessary 
  # for the rarefaction that takes place next.
  #write.table (OTU_table_full, file = "OTU_table_full.txt", col.names = T, row.names = T, quote=F,sep = "\t")
  
  if (file.exists("OTU_table_rare.txt")) {
    
    OTU_table_rare<- read.table("OTU_table_rare.txt", header=TRUE, row.names=1,sep="\t",,check.names=F)
    # NOTE***May need to execute the following line if the colnames of OTU_table_rare 
    # have an "X" preceding the otu ids.
    colnames(OTU_table_rare) <- gsub("X(\\d*)","\\1",colnames(OTU_table_rare),perl=T)
    assign( "OTU_table_rare", OTU_table_rare,envir=globalenv())
    
  } else {
    
    #    OTU_table_rare <- rrarefy(OTU_table,rarifycount)
    # Produces the rarefied OTU table with all samples rarefied to the speceified number of reads
    # NOTE: Can rarefy to a value just below the minimum read count in remaining samples.
    # NOTE: Takes a long time with large files. (with 70 samples and 91000 OTUs ~20 minutes)
    
    #    OTU_table_rare <- OTU_table_rare[,colSums(OTU_table_rare)>0]
    # Removes any OTU that doesn't have at least 1 read count. Some OTUs
    # may have 0 reads after rarifying.
    
    #    assign( "OTU_table_rare", as.data.frame(OTU_table_rare),envir=globalenv())
    # Converts from double/numeric matrix to dataframe, necessary for downstream analysis 
    #    write.table (OTU_table_rare, file = "OTU_table_rare.txt", col.names = T, 
    #                 row.names = T, quote=F,sep = "\t")
    # Saves rarefied table for later use.
  }
  
  if(threshold_sample>dim(OTU_table)[1]) {
    stop("threshold_sample cannot be greater than total number of samples")
  }
  
  ## NOTE:For creating a measureable OTU table, the appropriate threshold values should be 
  # determined from an analysis of replicate samples with the OTU_Threshold.R script.
  
  if (file.exists("OTU_table_measureable.txt")) {
    
    OTU_table_measureable<- read.table("OTU_table_measureable.txt", header=TRUE, row.names=1,sep="\t",check.names=F)
    colnames(OTU_table_measureable) <- gsub("X(\\d*)","\\1",colnames(OTU_table_measureable),perl=T)
    # This reads in a previously saved version of measurable table (for time's sake), and parses the OTU
    # names to make sure they do not have a leading 'X' character in OTU names.
    assign( "OTU_table_measureable", OTU_table_measureable,envir=globalenv())
    
  } else {
    
    OTU_table_measureable <- measurableOTUs(OTU_table,threshold_readcount,threshold_sample)
    # Executes the function that removes all OTUs without at least minreacount number of reads 
    # in at least threshold_sample of samples.
    
    # sort(rowSums(OTU_table_measureable))
    # Gives the sorted readcounts for remaining samples. Set the threshold for rarefying to 
    # just above the minimum value you feel is reasonable. 
    
    OTU_table_measureable <- OTU_table_measureable[rowSums(OTU_table_measureable)>minreadspersample,]
    # Removes all samples with less than the specified number of reads, which is necessary 
    # For the rarefaction that takes place next.
    
    #write.table (OTU_table_measureable, file = "OTU_table_measureable.txt", col.names = T, row.names = T, quote=F,sep = "\t")
    assign( "OTU_table_measureable", OTU_table_measureable,envir=globalenv())
  }
  
  if (file.exists("OTU_table_measureable_rare.txt")) {
    
    OTU_table_measureable_rare<- read.table("OTU_table_measureable_rare.txt", header=TRUE, row.names=1,sep="\t",check.names=F)
    colnames(OTU_table_measureable_rare) <- gsub("X(\\d*)","\\1",colnames(OTU_table_measureable_rare),perl=T)
    # This reads in a previously saved version of measurable_rare table (for time's sake), and parses the OTU
    # names to make sure they do not have a leading 'X' character.
    assign( "OTU_table_measureable_rare", OTU_table_measureable_rare,envir=globalenv())
    
  } else {
    
    OTU_table_measureable_rare <- rrarefy(OTU_table_measureable,rarifycount)
    # Produces the rarefied OTU table with all samples rarefied to the specified number of reads
    # NOTE: Can rarefy to a value just below the min read count in remaining samples.
    # NOTE:takes a long time with large files.
    
    OTU_table_measureable_rare <- as.data.frame(OTU_table_measureable_rare[,colSums(OTU_table_measureable_rare)>0])
    # Removes any OTU that doesn't have at least 1 read counts. Usuall at this stage no OTUs
    # will have 0 reads after rarifying. Converts to a data frame, necessary for downstream analysis.
    
    #write.table (OTU_table_measureable_rare, file = "OTU_table_measureable_rare.txt", col.names = T, row.names = T, quote=F,sep = "\t")
    assign( "OTU_table_measureable_rare", OTU_table_measureable_rare,envir=globalenv())
  }
  
  assign( "OTU_table_measureable_rare_log", log(OTU_table_measureable_rare+1),envir=globalenv())
  #write.table (OTU_table_measureable_rare_log, file = "OTU_table_measureable_rare_log.txt", col.names = T, row.names = T, quote=F,sep = "\t")
  
  # Creates the associated log file for the measureable rarified OTU table, used in some analyses
}

##################################################################
#### IMPORT MAPPING FILE #########################################
##################################################################
# This section of the script opens the mapping file and saves it 
# as a dataframe called 'env':
# 
# env                       raw mapping file in Qiime format
# raw_env                   copy of the env file

get_mapping_file <- function(mapping_file_name,sortorder) {
  
  if (!(file.exists(mapping_file_name))) {
    stop("The mapping file doesn't exist")
  }
  
  env <- read.table(mapping_file_name, header=TRUE,row.names=1,sep='\t')
  # Import environmental mapping file
  # NOTE: Make sure the mapping file does not have a leading # character
  # in the header line.
  # The next section describes some processing of the env metadata object. These are 
  # specific to each analysis and can be customized for each new dataset.
  
  # summary(env)
  # Gives the levels of each factor in the metadata file. All factors should be categorical!
  # If any factor contains only numbers (ie, Replicate), they will need to be recategorized 
  # as factors by the following:
  
  for (factors in colnames(env)) {
    env[,colnames(env)==factors] <-as.factor(env[,colnames(env)==factors])
  }
  
  # Optional customization:
  # Use levels=c("") to resort the levels of each factor so that plots generated for these
  # variables appear in the desired order. For example:
  #env$Sample<-factor(env$Sample,levels=c("BSC","RZ","RHIZO","RENDO","LENDO","LEPI"))
  
  # Use the following command to rename specific levels of specific factors.
  # levels(env$Plate)[levels(env$Plate)=="AgaveRhizospherePlate1"] <- "Plate1"
  
  colorlists<-c("BrBG","PiYG","PRGn", "PuOr", "RdBu", "RdGy", "RdYlBu", "RdYlGn",
                "Spectral","BrBG","PiYG","PRGn", "PuOr", "RdBu", "RdGy", "RdYlBu", "RdYlGn",
                "Spectral")
  
  if (dim(env)[2]>length(colorlists)) {
    sink(split=T,append=T,paste(root_directory,"Error_file.txt",sep=""))
    print("More factors in mapping file than unique color palletes; some palletes will be reused.")
    sink()
  }
  
  i=1
  for (factors in colnames(env)) {
    if(length(levels(env[,colnames(env)==factors]))==2) {
      assign(paste("col_",factors,sep=""),brewer.pal(length(levels(env[,colnames(env)==factors])),colorlists[i])[c(1:2)],envir=globalenv())
      i<-i+1
    } else if(length(levels(env[,colnames(env)==factors]))<12) {
      assign(paste("col_",factors,sep=""),brewer.pal(length(levels(env[,colnames(env)==factors])),colorlists[i]),envir=globalenv())
      i<-i+1
    } else {
      assign(paste("col_",factors,sep=""),rainbow(length(levels(env[,colnames(env)==factors]))),envir=globalenv())
      sink(split=T,append=T,paste(root_directory,"Error_file.txt",sep=""))
      print(paste("Factor ",factors," has more than 11 elements: assigning it colors from rainbow pallete"),sep="")
      sink()
    }
  }
  # Sets the color palattes used for each factor in the mapping file.
  
  # Use the following command to manually specify colors for levels of a given factor
  # col_Sample=c((rev(brewer.pal(6,"YlOrBr")[3:6])),(brewer.pal(6,"BuGn")[5:6]))
  
  sort_list<-rev(unlist(strsplit(sortorder,":")))
  for (factor in sort_list){
    if ((factor %in% colnames(env))==FALSE) {
      stop("One or more factors for sorting mapping file doesn't exist.")
    } 
  } 
  
  AllSamples<-rep("AllSamples",dim(env)[1])
  env<-cbind(env,AllSamples)
  
  maximum_levels<- get_maximum_levels(env)
  
  assign("maximum_levels",maximum_levels,envir=globalenv())
  
  assign("col_AllSamples",c("black"),envir=globalenv())
  
  assign("factors_for_sortorder",sort_list,envir=globalenv()) 
  # This object will be used to set the order to have samples in for downstream analysis.
  
  assign("raw_env", env, envir=globalenv()) 
  # Creates the backup copy of mapping dataframe.
  
  assign("env",env,envir=globalenv())
  # Creates the working copy of the mapping dataframe.  
}

##################################################################
#### CREATE SUBSET OTU TABLES ####################################
##################################################################
# This section of the script opens the specified OTU table and  
# creates every possible subset OTU table from each level of each 
# factor in the mapping file.


subset_OTU_table<- function(OTU_table_type,rarefy=F) {
  
  #justadded
  if(!exists(paste(OTU_table_type))) {
    if(file.exists(paste(OTU_table_type,".txt",sep=""))) {
      OTU_table_current<- read.table(paste(OTU_table_type,".txt",sep=""), header=TRUE,row.names=1,sep='\t',check.names=F)
      #OTU_table_current<-get(OTU_table_type) #Added to stop OTU table files from being read.
      } else {
      print(paste("No OTU tabel type in data or file corresponding to",OTU_table_type,sep=""))
    }
  } else {
    OTU_table_current<-get(OTU_table_type) 
  }
  
  #OTU_table_current<- read.table(paste(OTU_table_type,".txt",sep=""), header=TRUE,row.names=1,sep='\t',check.names=F)
  # Using sep = '\t' removes the need for eliminating spaces in the colnames in 
  # excel before importing to R.
  #colnames(OTU_table_current) <- gsub("X(\\d*)","\\1",colnames(OTU_table_current),perl=T)
  # This reads in a previously saved version of measurable_rare table (for time's sake), and parses the OTU
  # names to make sure they do not have a leading 'X' character.
  
  env_current<-get_env(OTU_table_current)
  
  OTU_table_type<-gsub("OTU_table_","",OTU_table_type)
  if(rarefy==T){
    OTU_table_type<-paste(OTU_table_type,"_rareVariable",sep="")
  }
  set_directory("./",OTU_table_type)
  
  for (factor in names(env_current)) {
    for (level in levels(env_current[,names(env_current)==factor])) {     
      set_directory("./",paste(factor,level,sep="_"))
      subset_OTU_table_current  <- subset(OTU_table_current,env_current[,names(env_current)==factor]==level)
      if(rarefy==T){
        subset_OTU_table_current<-as.data.frame(rrarefy(subset_OTU_table_current,min(rowSums(subset_OTU_table_current)))) 
      }
      OTU_table_current_name<- paste(OTU_table_type,"_",factor,"_",level,sep="")
      OTU_table_current_name<-gsub("OTU_table_","",OTU_table_current_name,perl=T)
      #if(rarefy==T){
      #  OTU_table_current_name<-paste(OTU_table_current_name,"_",min(rowSums(subset_OTU_table_current)),sep="")
      #}
      OTU_table_current_name<-gsub("(.*)$","\\1_OTU_readcounts",OTU_table_current_name,perl=T)
      assign(paste(OTU_table_current_name),subset_OTU_table_current,envir=globalenv())
      write.table (subset_OTU_table_current, file = paste(OTU_table_current_name,".txt",sep=""), 
                   col.names = T, row.names = T, quote=F,sep = "\t")
      setwd("../")
    }
  }
  assign(OTU_table_type,OTU_table_current,envir=globalenv())
  setwd("../")
}

##################################################################
#### CREATE SUBSET DISTANCES #####################################
##################################################################
# This section of the script takes an OTU table and creates 
# a distance object of the specified types for every OTU table in the 
# directory for every distance type specified.

get_distance<- function(OTU_table_current_name,method) {
  
  if ((method %in% c("manhattan", "euclidean", "canberra", "bray", "kulczynski",
                     "jaccard", "gower", "altGower", "morisita", "horn", "mountford",
                     "raup" , "binomial", "chao","cao"))==FALSE) {
    sink(split=T,append=T,paste(root_directory,"Error_file.txt",sep="")) 
    print ("Distance method specified in get_distances isn't available in Vegan's
           vegdist function") 
    sink()
  } else {
    
    OTU_table_current<- get(OTU_table_current_name)
    distance_current <- vegdist(OTU_table_current,method)
    
    assign(paste("distance_",OTU_table_current_name,"_",method,sep=""), 
           distance_current,envir=globalenv())
  }
}

##

##################################################################
#### CREATE RANK READCOUNTS TABLES ################################
##################################################################
# This section of the script prepares the phyla-level readcount 
# objects for each Rank (kingdom, phylum, etc.) used in the heatmap and relative 
# abundance sections.

# Function for splitting the consensus lineage term by semicolon
# and parsing to the desired level of phylogeny.
extract.name.level = function(OTU_table_current, level){
  a=c(unlist(strsplit(OTU_table_current,';')),'Other')
  paste(a[1:min(level,length(a))],collapse=';')
}

# Function takes a transposed otu table with the Consensus lienage 
# removed, a "level" 1-7, and the vector containing the consensus
# lineage names, usually (taxa.names)
otu2taxonomy = function(OTU_table_current, rank, taxa=NULL){
  
  taxa_levels<-c("kingdom","phylum","class","order","family","genus")
  level<-which(taxa_levels==rank)
  if(is.null(taxa)){
    taxa = colnames(OTU_table_current)
  }
  #taxa is usually supplied in the function call.
  
  if(length(taxa)!=dim(OTU_table_current)[2]){
    sink(split=T,append=T,paste(root_directory,"Error_file.txt",sep=""))
    print("ERROR: taxonomy should have the same length
          as the number of columns in OTU table")
    sink()
    return;
  }
  #checks dimensions are the same
  
  level.names = sapply(as.character(taxa), function(OTU_table_current) extract.name.level(OTU_table_current,level=level))
  #uses the extract.level.name function
  
  t(apply(OTU_table_current, 1, function(y) tapply(y,level.names,sum)))
  #adds the levels together?
}

get_phyla_level_readcounts <-function(OTU_table_current_name,OTU_table_current,rank) {
  
  #OTU_table_current<- get(OTU_table_current_name)
  # Sets the OTU table for this section of the analysis.
  
  taxa.names<- get_taxa_names(OTU_table_current)
  taxa.names<- gsub("\\s","_",taxa.names,perl=T)
  # Gets the correct taxa names list and replaces any spaces with underscores. 
  
  env_current<-get_env(OTU_table_current)
  # Gathers the correct env data
  
  OTU_table_current <- order_object(OTU_table_current)
  env_current<-env_current[c(rownames(OTU_table_current)),]
  # Orders OTU_table_current by sample, then location, then season. Then orders the env_current file 
  # similarly.
  
  taxa_table <- as.data.frame(otu2taxonomy(OTU_table_current,rank=rank,taxa=taxa.names))
  names(taxa_table) <- gsub(paste("^.*",substring(rank,1,1),"___?([a-zA-Z0-9]*);?.*",sep=""),"\\1",names(taxa_table),perl=T)
  names(taxa_table) <- gsub(".*([a-z])___?([a-zA-Z0-9]*);Other$","\\2_\\1",names(taxa_table),perl=T)
  
  taxa_table<-taxa_table[,sort(names(taxa_table))]
  
  #taxa_table_order<-order(colSums(taxa_table))
  #taxa_table<-taxa_table[,taxa_table_order]
  #taxa_table<-taxa_table[,rev(seq_len(ncol(taxa_table)))]
  
  
  return(taxa_table)
  assign(paste(OTU_table_current_name,rank,"readcounts",sep="_"),taxa_table,envir=globalenv())  
  
}

make_Rank_readcounts_tables<- function(OTU_table_type,rarefy=F) {
  
  env_current<-get_env(get(paste("OTU_table_",OTU_table_type,sep="")))
  if(rarefy==T){
    OTU_table_type<-paste(OTU_table_type,"_rareVariable",sep="")
  }
  set_directory("./",OTU_table_type)
  for (factor in names(env_current)) {
    for (level in levels(env_current[,names(env_current)==factor])) { 
      set_directory("./",paste(factor,level,sep="_"))
      OTU_table_current_name<-paste(OTU_table_type,factor,level,"OTU_readcounts",sep="_")
      
      #justadded
      if(!exists(paste(OTU_table_current_name))) {
        if(file.exists(paste(OTU_table_current_name,".txt",sep=""))) {
          OTU_table_current<- read.table(paste(OTU_table_current_name,".txt",sep=""), header=TRUE,row.names=1,sep='\t',check.names=F)
        } else {
          print(paste("No OTU tabel type in data or file corresponding to",OTU_table_current_name,sep=""))
        }
      } else {
        OTU_table_current<-get(OTU_table_current_name) 
      }
      
      #OTU_table_current<- read.table(paste(OTU_table_current_name,"txt",sep="."),header=TRUE,row.names=1,sep='\t',check.names=F)
      
      taxa_levels<-c("kingdom","phylum","class","order","family","genus")
      for (rank in taxa_levels){
        rank_readcounts_current <- get_phyla_level_readcounts(OTU_table_current_name,OTU_table_current,rank)
        OTU_table_current_basename <- gsub("(.*)_OTU_readcounts$","\\1",OTU_table_current_name,perl=T) 
        assign(paste(OTU_table_current_basename,rank,"readcounts",sep="_"),rank_readcounts_current,envir=globalenv())                                                         
      }
      
      setwd("../")
    }
  }
  setwd("../")
}


###############################################################
########## Get colors for Relative Abundance ##################
###############################################################

get_colors_for_relative_abundance <- function(OTU_table_type,
                                              RELATIVE_ABUNDANCE=TRUE, 
                                              relativeabundance_phylalevel_list) {
  
  assign("phylum_names",c("Other"),envir=globalenv()) 
  assign("class_names",c("Other"),envir=globalenv()) 
  assign("order_names",c("Other"),envir=globalenv()) 
  assign("family_names",c("Other"),envir=globalenv()) 
  assign("genus_names",c("Other"),envir=globalenv()) 
  #initialize names object
  
  set_directory("./",OTU_table_type)
  env_current<-get_env(get(OTU_table_type))
  for (factor in names(env_current)){
    for (level in levels(env_current[,names(env_current)==factor])) {
      sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
      print(paste("Running preliminary analyses for",factor,":",level))
      sink()
      set_directory("./", paste(factor,level,sep="_"))
      OTU_table_current_name<-paste(OTU_table_type,factor,level,"OTU_readcounts",sep="_") 
      OTU_table_current_basename<-gsub("(.*)_OTU_readcounts","\\1",OTU_table_current_name,perl=T) 
      #iterate over every subset otutable in the OTU table type directory (eg full, measurable, etc)
      
      #justadded; check for OTU table as file or in memory, else error
      if(!exists(paste(OTU_table_current_name))) {
        if(file.exists(paste(OTU_table_current_name,".txt",sep=""))) {
          OTU_table_current<- read.table(paste(OTU_table_current_name,".txt",sep=""), header=TRUE,row.names=1,sep='\t',check.names=F)
        } else {
          print(paste("No OTU tabel type in data or file corresponding to",OTU_table_current_name,sep=""))
        }
      } else {
        OTU_table_current<-get(OTU_table_current_name) 
      }
      #get the current subset otu table from file,or memory
      
      #OTU_table_current<- read.table(paste(OTU_table_current_name,"txt",sep="."),header=TRUE,row.names=1,sep='\t',check.names=F)
      
      ####
      
      if(RELATIVE_ABUNDANCE==TRUE) {
        sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
        print("Getting Relative abundances for:")
        sink()
        set_directory("./","Relative_abundance")
        #start the process for current subset otut table
        
        for (phylalevel in relativeabundance_phylalevel_list) {
          #iterateing over each phyla level and collapse level speciefied
          
          phylalevel<-unlist(strsplit(phylalevel,":")) 
          Rank_readcounts_name<-paste(OTU_table_current_basename,phylalevel[1],"readcounts",sep="_")
          collapse_level<-as.numeric(phylalevel[2])
          #get the collapse level and the rank_readcounts tabel for current subset and current rank
          
          if( as.numeric(collapse_level)>dim(get(Rank_readcounts_name))[2]) {
            sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
            print(paste("The specified number of levels to collapse to is greater than the total number of levels in",Rank_readcounts_name))
            sink()
          } else {
            
            #set_directory("./",paste(Rank_readcounts_name,collapse_level,"levels",sep="_"))
            get_names_for_relative_abundance_bysamples_function(Rank_readcounts_name,as.numeric(collapse_level),phylalevel[1])
            #get the taxa names for the current subset and rank readcounts table
            
            #setwd("../") 
          }
        }
        setwd("../")
      }    
      setwd("../")         
    }  
  } 
  
  #This next function reorders the names of 'rank_names' by decreasing abundance, and adds the "Other' category as the last name.
  for (phylalevel in relativeabundance_phylalevel_list) {
    # iterateing over each phyla level and collapse level speciefied
    
    phylalevel<-unlist(strsplit(phylalevel,":"))
    rank<-phylalevel[1]
    current_allsamples_rank_readcounts<-get(paste(OTU_table_type,"_AllSamples_AllSamples_",rank,"_readcounts",sep=""))
    # get full rank table for OTU table type
    current_rank_name_list<-get(paste(rank,"_names",sep=""))
    current_allsamples_rank_readcounts <- current_allsamples_rank_readcounts[,names(current_allsamples_rank_readcounts)%in%current_rank_name_list]   
    # subset rank table to the names in rank_names for that rank
    
    current_rank_name_list<-names(current_allsamples_rank_readcounts[,rev(order(colSums(current_allsamples_rank_readcounts)))])
    "Other"->current_rank_name_list[length(current_rank_name_list)+1]
    # order rank table by abundance, and order names in rank_names by abundance in rank_table
    # move the 'Other' category to least abundant position.
    
    assign(paste(rank,"_names",sep=""),current_rank_name_list,envir=globalenv())
    # reassign rank_names to global env. 
    
  }
  
  #assigns the colors to the colors_rank objects from the hcl palette, for use in relatvie abundance plots.
  assign("colors_phylum",c(get_hcl_palatte(length(phylum_names)-1),"grey"),envir=globalenv()) 
  assign("colors_class",c(get_hcl_palatte(length(class_names)-1),"grey"),envir=globalenv()) 
  assign("colors_order",c(get_hcl_palatte(length(order_names)-1),"grey"),envir=globalenv())
  assign("colors_family",c(get_hcl_palatte(length(family_names)-1),"grey"),envir=globalenv()) 
  assign("colors_genus",c(get_hcl_palatte(length(genus_names)-1),"grey"),envir=globalenv()) 
  
  setwd("../") 
}

get_names_for_relative_abundance_bysamples_function <- function(Rank_readcounts_name,collapse_level,rank) { 
  
  bysample_readcounts<- get(Rank_readcounts_name)
  env_current<-get_env(bysample_readcounts)
  
  if(dim(bysample_readcounts)[1]>1 & dim(bysample_readcounts)[2]>1) {
    
    bysample_readcounts<-order_object(bysample_readcounts)
    env_current<-get_env(bysample_readcounts)
    #oredering samples, not sure why
    
    if (dim(bysample_readcounts)[2]>(as.numeric(collapse_level)+2)) {
      # tests to make sure that there are enought levels in readcounts to collapse to specified level.
      collapsed_readcounts<-collapse_readcounts(bysample_readcounts,collapse_level)
      #gets the taxa names that will be collapsed to in the this subset and rank readcount table
      names<- union(names(collapsed_readcounts),get(paste(rank,"_names",sep="")))
      #Adds the names to the rank_names object, which starts off with just Other, and slowly accumulates the rest.
      names<-sort(names)
      #sorts the names (alphabetically!) 
      assign(paste(rank,"_names",sep=""),names,envir=globalenv())  
      #adds the new rank_names object with recent additions to global env. Subsequent iterations continue to build up the taxa in this object.
      
    } else {
      sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
      print(paste("Not enough levels in readcounts object",Rank_readcounts_name,"to collapse to specified collapse level"))
      sink()
    }
  } else {
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print(paste("Not enough levels or samples in readcounts object",Rank_readcounts_name,"to perform relative abundance.",sep=" "))
    sink()
  }
}

##################################################################
#### BOXPLOTS OF TOTAL READCOUNTS ################################
##################################################################
# This section of the script creates plots of total readcounts 
# aggregated by a given factor in the env file.

make_readcount_plots <- function (OTU_table_current_name,OTU_table_current,subset_factor,subset_level) {
  
  env_current<-get_env(OTU_table_current)
  # Gets the correct env data.
  OTU_table_current<-order_object(OTU_table_current)
  #orders the samples in OTU_table_current according to user preference.
  env_current<-get_env(OTU_table_current)
  # Gets the correct env data.
  
  readcounts<-as.data.frame(apply(OTU_table_current,1,sum))
  colnames(readcounts)<-c("totals")
  # This takes the OTU_table_current table and adds the total readcounts per Sample to 
  # a dataframe called readcounts
  
  env_current<-get_env(readcounts)
  # Gets the correct env data.
  
  totalreadcounts_function <- function(readcounts,grouping_factor){
    
    col_current<- get_colors_current(env_current,grouping_factor)
    #pdf( paste("Total_readcounts_",OTU_table_current_name,"_by_",grouping_factor,".pdf",sep=""))
    
    dev.new()
    par(mar=c(12,8,4,7.5))
    options(scipen=8)
    
    
    plot(env_current[,which(names(env_current)==grouping_factor)],readcounts$totals,
         las=2,ylim=c(0,max(readcounts)),
         xlim=c(0.5,maximum_levels+0.5),width=c(rep(0.95,nlevels(env_current[[grouping_factor]]))),ylab="", xlab="",
         main = paste("Total readcounts for ",OTU_table_current_name," by ",grouping_factor),
         cex.axis=1.2,cex.lab=0.8,
         cex.main=min(1,40/(nchar(paste("Readcount boxplot for ",OTU_table_current_name," by ",grouping_factor)))),
         col=col_current,frame=F,notch=F)
    
    if(length(levels(env_current[,names(env_current)==grouping_factor]))==1) {
      mtext(paste(levels(env_current[,names(env_current)==grouping_factor])),side=1,line =1, outer=FALSE) 
    }
    
    dev.print(pdf, paste("Total_readcounts_",OTU_table_current_name,"_by_",grouping_factor,".pdf",sep=""))
    
    dev.off()
    
  }
  
  for (factor in names(env_current)) {
    totalreadcounts_function(readcounts,factor)
    
  }
  
  col_current<- get_colors_current(env_current,subset_factor)
  #pdf(paste("Readcounts_barplots_",OTU_table_current_name,".pdf",sep=""))
  
  dev.new()
  par(mar=c(12,8,4,7.5))
  options(scipen=8)
  
  barplot(readcounts$totals,las=2,ylim=c(0,max(readcounts$totals)), xlim=,ylab="", xlab="",
          main = paste("Total readcounts for ",OTU_table_current_name,
                       sep=""),cex.axis=1.2,cex.lab=0.8,names=rownames(readcounts),
          col=col_current,
          cex.names = min(((3+0.33*nrow(readcounts))/(nrow(readcounts))),1),
          cex.main=min(1,(40/(nchar(paste("Readcount Barplot for",OTU_table_current_name,
                                          sep=" "))))))
  dev.print(pdf, paste("Readcounts_barplots_",OTU_table_current_name,".pdf",sep=""))
  
  dev.off()
  
}

##################################################################
#### HEATMAPS OF PHYLA ABUNDANCE BY SAMPLETYPE NEW ###############
##################################################################
# This section of the script takes:
# 1) a mapping factor upon which to subset the data, subset_factor, in quotations (ie "Location")
# 2) a different Metadata variable upon which to false color the heat map, heatmap_grouping,
#   (ie "Species")
# 3) a dataframes of phylum level readcounts (such as phylum_readcounts or class_readcounts)
# 4) the variance threshold x (between 0 and 1) at which to remove phyla level obects if they are 
# not in the top (1-x)*100 percentage of variance. For example x=0.9 with family level data 
# gives only families with the top 10 percent of variance across the subset of samples.
#    
# The output is a series of heatmaps of relative abundance per phyla level, with one plot
# per level of the the subset_group, and in each plot the heatmap contains a bar at left represeting 
# the grouping of samples by their heat_map grouping factor. Only the phyla levels above 
# the variancethreshold are included. 

parse_phylalevel_list <- function(phylalevel_list) {
  phylalevel_list<-unlist(strsplit(phylalevel_list,";"))
  
  for(element in phylalevel_list) {
    
    if ((unlist(strsplit(element,":"))[1] %in% c("phylum","kingdom","class","order","family","genus","OTU"))==FALSE){
      stop("One of the specified phyla-level in get_heatmaps_by_phylum_levels 
           doesn't exist")
    }
    if ((unlist(strsplit(element,":"))[2] < 0 )|(unlist(strsplit(element,":"))[2] > 1 )){
      stop("One of the specified variance levels in get_heatmaps_by_phylum_levels 
           isn't between zero and one")
    }
    }
  return(phylalevel_list)
    }

heatmap_byphylumlevel <- function(heatmap_grouping,Rank_readcounts_name,variancelevel) {
  
  Rank_readcounts<- get(Rank_readcounts_name)
  
  if(dim(Rank_readcounts)[1]>1 & dim(Rank_readcounts)[2]>1& (dim(Rank_readcounts)[2]/(1/variancelevel))>2) {
    
    readcounts <- as.data.frame(log(Rank_readcounts+1))  
    # Optimal to have log-transformed readcounts for this analysis.
    
    colVariance <- apply(readcounts,2,var)
    # Calculate the variance of each column (OTU).
    
    readcounts_var <- readcounts[,colVariance>quantile(colVariance,variancelevel)]
    if(table(colVariance>quantile(colVariance,variancelevel))["TRUE"]>1){
      readcounts_var <- readcounts_var[rowSums(readcounts_var)>0,]
      # Makes sure that the readcounts_var object doesn't have any rows with zero 
      # sum, which isn't tolereated by "bray" distance function call.
      
      env_current<-get_env(readcounts_var,refactor=FALSE)
      col_current <- get_colors_current(env_current,heatmap_grouping)
      # Gets the correct colors for the side bar.
      
      #print(heatmap_grouping)
      #print(as.integer(env_current[,names(env_current)==heatmap_grouping]))
      #print(summary(col_current))
      #print(col_current[as.integer(env_current[,names(env_current)==heatmap_grouping])])
      # Pulls the correct env data into env, and orders them as in OTU_table_current, with original 
      # levels as in raw_env, necessary for assigning RowSideColors below.
      
      dev.new()
      par(mar=c(10,10,10,15))
      
      # An alternative to red/yellow colors used; used to be set within heatmap.2 call below
      # through col=heat.colors(200)
      
      color.palette <- colorRampPalette(c("black","midnightblue","lightblue1"))(200)
      
      heatmap.2(as.matrix(readcounts_var), trace="none",col=color.palette,
                cex.main=1, cexRow=min(0.8,30/(dim(readcounts_var)[1])),cexCol=min(0.8,40/(dim(readcounts_var)[2])),
                cex.lab=0.4,distfun=function(x) vegdist(x,"bray"),
                key=T,density.info=c("none"),lhei=c(2,8),keysize=0.8,RowSideColors=col_current[as.integer(env_current[,names(env_current)==heatmap_grouping])],
                margins=c(10,10))
      
      dev.print(pdf,paste("Heatmap_",Rank_readcounts_name,"_Variance_", variancelevel,"_","_by_",
                         heatmap_grouping,".pdf",sep=""))
      
      dev.off() 
    } else {
      sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
      print(paste("Pick a lower variance level for ",Rank_readcounts_name,";",variancelevel,"is too high.",sep=" "))
      sink()
    }
     
  }
}


##################################################################
#### RELATIVE ABUNDANCE BARPLOTS NEW #############################
##################################################################
# This section of the script describes a function which provides 
# the relative abundance by each mapping factor at the specified
# phylum level (ie phylum, class, order, etc.). There is also a paramater
# for collapsing the number of plotted phyla levels to the (X-1) number of most abundant
# levels, with all other less abundant phlya levels combined into a level called
# "Other". A total of X levels are plotted. 

collapse_readcounts = function(readcounts,levels) {
  
  readcounts_short <- readcounts[,order(colSums(readcounts))]
  readcounts_short <- readcounts_short[,dim(readcounts_short)[2]:1]
  readcounts_first <- readcounts_short[,1:(levels-1)]
  readcounts_second<- readcounts_short[,-(1:(levels-1))]
  Other<- apply(readcounts_second,1,sum)
  readcounts_short <- cbind(readcounts_first,Other)
  remove(readcounts_first,readcounts_second,Other) 
  readcounts_short <- readcounts_short[,order(names(readcounts_short))]
  
  return(readcounts_short)
}



relative_abundance_function <- function(readcounts) {
  
  readcounts<-t(readcounts)
  
  readcounts_RA <- sweep(readcounts, 2, colSums(readcounts),'/')
  Total_by_kingdom <- apply(readcounts,1,sum)
  readcounts <- cbind(readcounts,Total_by_kingdom)
  Total <- apply(readcounts,2,sum)
  readcounts <- rbind(readcounts,Total)
  #par(xpd=TRUE)
  #changes plot margins
  
  relativeabundance<-as.matrix(readcounts_RA)    
  return(relativeabundance)
  
}

relative_abundance_bygroups_function <- function(groupingfactor,Rank_readcounts_name,rank,collapse_level) {
  
  Rank_readcounts<-get(Rank_readcounts_name)
  env_current<-get_env(Rank_readcounts)
  # Pulls the correct env data into env, and orders them as in the phyla level 
  
  if(dim(Rank_readcounts)[1]>1 & dim(Rank_readcounts)[2]>1) {
    
    bygroup_readcounts <- aggregate(Rank_readcounts,by=list(env_current[,names(env_current)==groupingfactor]),sum)
    row.names(bygroup_readcounts) <-bygroup_readcounts[,1]
    bygroup_readcounts<-bygroup_readcounts[,-1]
    
    # Gets the sample groups aggregated by levels of the specified factor.
    
    if (dim(bygroup_readcounts)[2]>(as.numeric(collapse_level)+2)) {
      # tests to make sure that there are enought levels in readcounts to collapse to specified level.  
      
      collapsed_readcounts<-collapse_readcounts(bygroup_readcounts,collapse_level)
      bygroup_relativeabundance<- relative_abundance_function(collapsed_readcounts)
      rank_names_current<-get(paste(rank,"_names",sep=""))
      rank_names_current_sorted<-rank_names_current[rank_names_current%in%(rownames(bygroup_relativeabundance))]
      bygroup_relativeabundance<- as.matrix(bygroup_relativeabundance[c(rank_names_current_sorted),])
      
      #This is the old method of sorting by abundnace, which failed to preserve color order between plots
      #       bygroup_relativeabundance_unordered<- relative_abundance_function(collapsed_readcounts)
      #       byabundance_order <- rev(order(rowSums(bygroup_relativeabundance_unordered)))
      #       bygroup_relativeabundance<- as.matrix(bygroup_relativeabundance_unordered[byabundance_order,])
      #       
      dev.new()
      par(mar=c(10,5,5,5))
      
      colors<-get(paste("colors_",rank,sep=""))
      col_current<-colors[get(paste(rank,"_names",sep=""))%in%rownames(bygroup_relativeabundance)]
      #This gets the correct colors for the taxa in the current list.
      
      barplot(bygroup_relativeabundance,beside=FALSE,names=names(bygroup_relativeabundance),
              col = col_current,
              las=2,space=0.25,xlim=c(0,maximum_levels),legend=FALSE,width=c(rep(0.95,ncol(bygroup_relativeabundance))),
              ylab="Percent Abundance",main=paste("Relative Abundance",Rank_readcounts_name,"by",
                                                  groupingfactor,collapse_level,"levels",sep=" "),
              cex.axis=1.2,cex.names=min(c(1,(5/ncol(bygroup_relativeabundance)))),
              cex.main=min(1,(40/(nchar(paste("Relative Abundance",Rank_readcounts_name,"by",
                                              groupingfactor,collapse_level,"levels",sep=" "))))))
      
      dev.print(pdf,paste("Relative_Abundance_",Rank_readcounts_name,"_",collapse_level,
                          "levels_by_",groupingfactor,".pdf",sep=""))
      
      dev.off()
      
      dev.new()
      plot.new()
      par(mar=c(2,2,2,2),xpd=NA)
      
      legend('center',c(rev(rownames(bygroup_relativeabundance))),fill=rev(col_current),
             bty="n",cex=(15/collapse_level))
      
      #beside=FALSE makes a stacked plot. space=0.25 controls width of space between bars. args.legend controls legend position.
      #xlim sets how many columns (in this case 8) worht of space to include; useful for creating a space for the legend to sit.
      dev.print(pdf,paste("Relative_Abundance_",Rank_readcounts_name,"_",collapse_level,
                          "levels_by_",groupingfactor,"_legend.pdf",sep="")) 
      dev.off()
      
    } else {
      sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
      print(paste("Not enough levels in readcounts object",Rank_readcounts_name,"to perform relative abundance.",sep=" "))
      sink()
    }
  } else {
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print(paste("Not enough levels or samples in readcounts object",Rank_readcounts_name,"to perform relative abundance.",sep=" "))
    sink()
  }
}  

relative_abundance_bysamples_function <- function(Rank_readcounts_name,rank,collapse_level) { 
  
  bysample_readcounts<- get(Rank_readcounts_name)
  env_current<-get_env(bysample_readcounts)
  
  if(dim(bysample_readcounts)[1]>1 & dim(bysample_readcounts)[2]>1) {
    
    bysample_readcounts<-order_object(bysample_readcounts)
    env_current<-get_env(bysample_readcounts)
    
    if (dim(bysample_readcounts)[2]>(as.numeric(collapse_level)+2)) {
      # tests to make sure that there are enought levels in readcounts to collapse to specified level.
      collapsed_readcounts<-collapse_readcounts(bysample_readcounts,collapse_level)
      bysample_relativeabundance <- relative_abundance_function(collapsed_readcounts)
      
      rank_names_current<-get(paste(rank,"_names",sep=""))
      rank_names_current_sorted<-rank_names_current[rank_names_current%in%(rownames(bysample_relativeabundance))]
      bysample_relativeabundance<- as.matrix(bysample_relativeabundance[c(rank_names_current_sorted),])
      
      #Need to test if relative_abundance has correct dimmensions.
      
      dev.new()
      par(mar=c(10,5,5,5))
      
      colors<-get(paste("colors_",rank,sep=""))
      col_current<-colors[get(paste(rank,"_names",sep=""))%in%rownames(bysample_relativeabundance)]
      
      barplot(bysample_relativeabundance,beside=FALSE,names=names(bysample_relativeabundance),col = col_current,
              las=2,space=0.05,xlim=c(0,ncol(bysample_relativeabundance)*1),legend=FALSE,
              ylab="Percent Abundance",main="Relative Abundance",cex.axis=1.2,
              cex.names=((5+0.33*ncol(bysample_relativeabundance))/ncol(bysample_relativeabundance)))
      
      dev.print(pdf, paste('Relative_abundance_', Rank_readcounts_name,"_",collapse_level,
                           "_All.pdf",sep=""))
      
      dev.off()
      
      dev.new()
      plot.new()
      par(mar=c(2,2,2,2),xpd=NA)
      
      legend('center',c(rev(rownames(bysample_relativeabundance))),fill=rev(col_current),
             bty="n",cex=(15/collapse_level))
      
      dev.print(pdf, paste('Relative_abundance_', Rank_readcounts_name,"_",collapse_level,
                           "_All_legend.pdf",sep=""))
      
      dev.off() 
    } else {
      sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
      print(paste("Not enough levels in readcounts object",Rank_readcounts_name,"to collapse to specified collapse level"))
      sink()
    }
  } else {
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print(paste("Not enough levels or samples in readcounts object",Rank_readcounts_name,"to perform relative abundance.",sep=" "))
    sink()
  }
}

##################################################################
#### DIVERSITY MEASURES ################################
##################################################################

# This section of the script produces plots of Shannon's Diversity
# for groups of samples (aggregated together) and also for subsets
# of samples.

get_Shannon <- function(OTU_table_current) {
  
  env<-get_env(OTU_table_current)
  # For ordering samples by sample type, removes env samples not in Diversity
  SpecRich <- rowSums(OTU_table_current>0)
  # Counts the number of samples in which the each species is present
  ShanEnt <- diversity(OTU_table_current)
  # Calculates the Shannon entropy for each species 
  ShanDiv <- exp(ShanEnt)
  # Gives the Shannon diversity number
  SimpDiv <- diversity(OTU_table_current, "inv")
  # Simpson diversity
  Pielou <- ShanEnt/log(SpecRich)
  # Pielou evenness
  ShanEven <- ShanDiv/SpecRich
  SimpEven <- SimpDiv/SpecRich 
  Diversity <- data.frame(SpecRich,ShanEnt,ShanDiv,SimpDiv,ShanEven,SimpEven)
  # Combines the alpha diversity statisitcs into a single data frame.
  
  return(Diversity)
}

Shannondiversity_bysamples_function <- function(OTU_table_current_name,factor,level) {
  
  OTU_table_current<- get(OTU_table_current_name)
  env<-get_env(OTU_table_current)
  
  Diversity<-get_Shannon(OTU_table_current)
  env_current<-get_env(Diversity)
  
  Diversity<-order_object(Diversity)
  env_current<-get_env(Diversity)
  # Creates tha average Diversity tables by Sample, Location, Season, etc. and adds rownames back.
  
  col_current <- get_colors_current(env_current,factor)
  col_current<-col_current[levels(raw_env[,names(raw_env)==factor])==level]
  
  dev.new()
  par(mar=c(12,4,4,4))
  #Alters the plot margins
  
  barplot(Diversity$ShanDiv,las=2,ylim=c(0,max(Diversity$ShanDiv)),xlim=c(0,nrow(Diversity)+0.5),
          names=rownames(Diversity),
          main="Shannon Diversity",col=col_current,width=0.8,
          cex.names=min(((5+0.33*nrow(Diversity))/nrow(Diversity)),1),cex.axis=1.2)
  
  dev.print(pdf,paste("Shannon_diversity_",OTU_table_current_name,".pdf",sep=""))
  
  dev.off()
  
}

Shannondiversity_bygroups_function <- function(OTU_table_current_name) {
  
  OTU_table_current<- get(OTU_table_current_name)
  env<-get_env(OTU_table_current)
  
  Diversity<-get_Shannon(OTU_table_current)
  env_current<-get_env(Diversity)
  
  for (groupingfactor in names(env_current)) {
    col_current<-get_colors_current(env_current,groupingfactor)
    
    dev.new()
    par(mar=c(12,4,4,4))
    #Alters the plot margins
    
    boxplot(Diversity$ShanDiv ~ env_current[,which(names(env_current)==groupingfactor)],
            las=2,ylim=c(0,max(Diversity$ShanDiv)*1.1),xlim=c(0.5,maximum_levels+0.5),ylab="", xlab="",
            width=c(rep(0.95,nlevels(env_current[,names(env_current)==groupingfactor]))),
            cex.axis=1.2,cex.lab=0.8,
            col=col_current,frame=F,notch=F)
    
    if(length(levels(env_current[,names(env_current)==groupingfactor]))==1) {
      mtext(paste(levels(env_current[,names(env_current)==groupingfactor])),side=1,line =1, outer=FALSE) 
    }
    
    dev.print(pdf,paste("Shannon_diversity_",OTU_table_current_name,"_by_",groupingfactor,".pdf",sep=""))
    
    dev.off()
    
    #boxplot(rowSums(OTU_table_current>0)~env$SampleType)
    # Can use this to boxplot the number of species present (count > 0) by sample type, or other factor.
    #rought parallel to shannon's diversity patterns.
  }    
}


##################################################################
#### CLUSTERING OF DISSIMILARITY MATRICES ########################
##################################################################
# This section of the script takes a distance object (ie "OTU_table_BC") and a 
# clustering method and produces the cluster object, the dendrogram
# object, and a plot of the dendrogram object.


get_cluster_objects <-function(distance_current_name,clustermethod) {
  
  if ((clustermethod %in% c("ward", "single", "complete", "average", "mcquitty", "median",
                            "centroid"))==FALSE) {
    sink(split=T,append=T,paste(root_directory,"Error_file.txt",sep=""))
    print("Clustering method specified in get_clusters isn't available in 
          hclust function")
    sink()
  } else {
    
    distance_current<- get(distance_current_name)
    
    if (attributes(distance_current)$Size<3){
      sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
      print(paste("Distance object",distance_current_name,"has less than 3 elements. Can't perform Clustering"))
      sink()
    } else {
      
      distance_current_cluster <-hclust(distance_current,method=clustermethod)
      # The ward method is one of the most popular, not sure if its 
      # kosher to run this with bray curtis matrices.
      
      if(clustermethod=="ward"){
        distance_current_cluster$height <- sqrt(sqrt(distance_current_cluster$height))
        # It is recommended to sqrt transform the height variable of the ward output,
        # which controls branch length, for better visualization.
      }
      
      assign(paste("dendrogram_",distance_current_name,"_",clustermethod,sep=""), 
             as.dendrogram(distance_current_cluster),envir=globalenv())
      
      assign(paste("Cluster_",distance_current_name,"_",clustermethod,sep=""),
             distance_current_cluster,envir=globalenv())
      
      dev.new()
      par(xpd=T, mar=c(5,5,5,5),cex=min(1,(0.3/(.01*length(distance_current_cluster$labels)))),
          cex.main=min(1,(45/nchar(distance_current_name))))
      plot(distance_current_cluster, hang=0,xlab = "Hierarcichal Clustering",
           sub = "", ylab ="Height", main = paste("Cluster",distance_current_name,
                                                  clustermethod,sep=" "))
      # This plots the ordered ward dendrogram, with labels, hang = -1 drops, hang=0.2 is an alternative
      # all heights to the same point for final branches
      
      dev.print(pdf,paste("Cluster_",distance_current_name,"_",clustermethod,".pdf",sep=""))
      
      dev.off()
      
    }
  }
}

##################################################################
#### ANOSIM R  ###################################################
##################################################################
# NOTE: Anosim is affected by log transforming the read counts:
# i.e. measureable and measureable_log give different stats. This section
# iteratively performs Analysis of Similarity for all distances in dist_list,  
# over every factor in the metadata.
# Any positive Anosim Statistic 
# is an indication that thereis a difference between the groups. >0.2 is pretty strong.
# The p-value comes from running permutations of group membership 
# and comparing to between group statistics.    

test_samplesperlevels<-function(env_current,groupingfactor) {
  enoughsamples<-TRUE
  for(level in levels(env_current[,names(env_current)==groupingfactor])) {
    if(length(which(env_current[,names(env_current)==groupingfactor]==level))<2) {
      enoughsamples<-FALSE
    }
  }
  return(enoughsamples)
}

get_Anosim <- function(distance_current_name) {
  
  distance_current<-get(distance_current_name)
  env_current<-get_env(distance_current)
  #gathers relavent metadata.
  
  anosim_stats <- NULL
  #intializes the dataframe.
  
  for (groupingfactor in names(env_current)) {
    if( length(levels(env_current[,names(env_current)==groupingfactor]))>1) {
      if(test_samplesperlevels(env_current,groupingfactor)==TRUE) {
        
        anosim_current <- anosim(dat = distance_current, grouping = env_current[,names(env_current)==groupingfactor])
        #performs the analysis    
        anosim_stats <- rbind(anosim_stats,data.frame(Anosim_stat=anosim_current$statistic,
                                                      Significance=anosim_current$signif,
                                                      #Dissimilarity=anosim_current$dissimilarity,                                  
                                                      Distance_matrix=distance_current_name,
                                                      By_Factor=groupingfactor))   
        #parses to dataframe
      } else {
        sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
        print(paste("Not enough samples per level for factor",groupingfactor,"to perform Anosim.",sep=" "))
        sink()
      }
    } else {
      sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
      print(paste("Not enough levels in factor",groupingfactor,"to perform Anosim.",sep=" "))
      sink()
    }
  }
  if(!is.null(anosim_stats)) {
    print(paste("Writing Anosim table for ",distance_current_name,sep=" "))
    filename <- paste("AnoSim_Statistics_",distance_current_name,".txt",sep="")
    write.table (anosim_stats, file = filename, 
                 sep = "\t", col.names = T)
    #writes dataframe out.
  } else {
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print(paste("Anosim statistics for subset",distance_current_name," is empty",sep=" "))
    sink()
  }
}    

##################################################################
#### PCOA ANALYSIS ###############################################
##################################################################
# This section of the script produces PCoA plots for a diven distance 
# object, with points for samples colored by a given factor. 

# PCoA analyis is not affected by taking the log10 transform of an OTU 
# before making the distance table. i.e. measurable and measureable_log 
# otu tables produce identical plots. This section describes a function that 
# takes a distance or dissimilarity matrix as input, and produces a series
# of PCoA plots, one for each factor in the metadata file, where the points 
# are colored by colors established for the levels of that factor. 
# The default behavior is to have a legend included (location determined by user)
# and with all points having the same symbols (default is open circle)

check_OTU_table_dimensions<- function(OTU_table_current,samplecount,OTUcount){
  dimensions_okay<-TRUE
  if(dim(OTU_table_current)[1]<samplecount) {
    dimensions_okay<-FALSE
  } 
  if(dim(OTU_table_current)[2]<OTUcount) {
    dimensions_okay<-FALSE
  } 
  return(dimensions_okay)
} #Can be used to check OTU table dimensions. Not currently used.

get_PCoA <- function(distance_current_name,axes_to_plot=c(1,2)) {
  
  distance_current<-get(distance_current_name)
  env_current<-get_env(distance_current)
  
  if (attributes(distance_current)$Size<3){
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print(paste("Distance object",distance_current_name,"has less than 3 elements. Can't perform PCoA"))
    sink()
  } else {
    distance_current.pcoa <- pcoa(distance_current, correction = "none", rn = NULL)
    # Generate the pcoa object
    
    percent_var_axes1 <- round(distance_current.pcoa$values[c(axes_to_plot[1]),2]*100,4)
    percent_var_axes2 <- round(distance_current.pcoa$values[c(axes_to_plot[2]),2]*100,4)
    #gets percent variation for PCoA axes plotted
    
    for (groupingfactor in names(env_current)) {
      
      col_current<-get_colors_current(env_current,groupingfactor)
      
      dev.new()
      par(xpd=NA)
      par(mar=c(10,10,10,10), cex=1)
      #change margins, change figure text size
      
      pcoa.plot <- ordiplot(distance_current.pcoa$vectors, choices = axes_to_plot, 
                            main= paste("PCoA",distance_current_name,"by",groupingfactor,sep=" ")
                            ,type = "none",
                            cex.main=min(1,60/(nchar(paste("PCoA",distance_current_name,"by",groupingfactor,sep=" ")))))
      # This plots axis 1 and 2 from the vectors variable of the pcoa.object. 
      # Note*** there are usually many axis that could be plotted. Default is one and two.
      # set Axes_to_plot variable to plot other Axes
      
      par(cex=1.2)
      Myordisymbol(pcoa.plot, y = env_current, groupingfactor = groupingfactor,col = col_current)
      
      mtext(paste("Perc.Var.Axis",axes_to_plot[1],"=",percent_var_axes1,"  Perc.Var.Axis",axes_to_plot[2],"=",percent_var_axes2),line=1,side=3)
      #Add percent variation explained by each Axis to upper margin.
      
      dev.print(pdf,paste("PCoA_",distance_current_name,"_by",groupingfactor ,"_",axes_to_plot[1],"by",axes_to_plot[2],".pdf",sep=""))
      
      dev.off()
      
      dev.new()
      plot.new()
      par(xpd=NA)
      par(mar=c(10,10,10,10), cex=1.2)
      
      Myordilegend(pcoa.plot, y = env_current, groupingfactor = groupingfactor, rainbow = F,col = col_current)
      dev.print(pdf,paste("PCoA_",distance_current_name,"_by",groupingfactor ,"_",axes_to_plot[1],"by",axes_to_plot[2],"_legend.pdf",sep=""))
      
      dev.off()
      
    }
  }
}


Myordisymbol <- function(ordiplot,y,groupingfactor,col_current) {
  par(xpd=NA)
  ordiscores <- scores(ordiplot, display="sites")
  groups <- table(y[,groupingfactor])
  m <- length(groups)
  levels <- names(groups)    
  for (i in 1:m) {
    subs <- y[,groupingfactor]==levels[i]
    for (q in 1:length(subs)) {
      if(is.na(subs[q])) {subs[q]<-F}
    }
    scores <- ordiscores[subs,,drop=F]
    points(scores[,1],scores[,2],pch=21,col="black",bg=col_current[i],lwd=1)      
  }
}

Myordilegend <- function(ordiplot,y,groupingfactor,col_current,...)  {
  groups <- table(y[,groupingfactor])
  levels <- names(groups)
  m <- length(groups)
  legend("center",legend=levels,pch=21,col="black",pt.bg=col_current,bty="n",
         pt.lwd=1,text.col="black",horiz=F,xjust=0,yjust=0,lwd=1)
}

##################################################################
#### INDICATOR SPECIES ANALYSIS ##################################
##################################################################
# WORKING! 08072013
# This section describes a function which collects the Indicator Species 
# analysis statistics for each factor in env, and outputs a series of tab delimited files
# (one for each factor) that indicate the significant OTUs for each level of the factor.

get_IndicatorSpecies <- function(OTU_table_current_name,p_adj=FALSE) {
  
  OTU_table_current<- get(OTU_table_current_name)
  OTU_table_current<- OTU_table_current[,colSums(OTU_table_current)>0]
  #Essential! removes OTUs with no reads in any of current samples.
  env_current<- get_env(OTU_table_current)
  taxa_names_current<-get_taxa_names(OTU_table_current)
  #gathers the metadata
  
  OTU_table_current <- as.matrix(OTU_table_current)
  # Sets as matrix
  storage.mode(OTU_table_current) <- "integer"
  # Makes sure data is in integer matrix form
  
  for (groupingfactor in names(env_current)) {
    set_directory("./",groupingfactor)
    
    if (length(levels(env_current[,names(env_current)==groupingfactor]))>1) {      
      #test for levels of i > 1.
      
      IndSpec_current <- indval(OTU_table_current,env_current[,names(env_current)==groupingfactor],numitr=(dim(OTU_table_current)[2]/0.05)*2)
      # Performs the Indicator Species Anlaysis. Modified numitr is set to  allow for significant results after bonferroni correction of pvalues with p.adjust.
      
      if(p_adj==TRUE){
        adj_pvalue<- p.adjust(IndSpec_current$pval,method="fdr")
        IndSpec_current$pval<-adj_pvalue
      }
      
      IndicatorSpecies_stats <- {}
      IndicatorSpecies_stats<-cbind(IndicatorSpecies_stats,c(IndSpec_current$pval))
      IndicatorSpecies_stats<-cbind(IndicatorSpecies_stats,c(IndSpec_current$maxcls))
      IndicatorSpecies_stats<-cbind(IndicatorSpecies_stats,c(IndSpec_current$indcls))
      IndicatorSpecies_stats <-as.data.frame(IndicatorSpecies_stats)    
      # Adds pvalue,maxclass, and indclass
      IndicatorSpecies_stats<-cbind(IndicatorSpecies_stats,taxa_names_current)
      rownames(IndicatorSpecies_stats) <- gsub("X(\\d*)","\\1",
                                               rownames(IndicatorSpecies_stats),perl=T) 
      # Adds consensus lineage
      colnames(IndicatorSpecies_stats)<-c("Pvalue","MaxClass",
                                          "IndicatorValueforMaxClass","Consensus_lineage")
      # adds column names.
      
      IndicatorSpecies_stats<-IndicatorSpecies_stats[IndicatorSpecies_stats$MaxClass>0,] 
      # Gets rid of Max class <1 , some have maxclass of 0 which means nothing.
      
      if (dim(IndicatorSpecies_stats)[1] > 0 ) {
        
        IndicatorSpecies_stats$MaxClass<-as.factor(IndicatorSpecies_stats$MaxClass)
        for (level in 1:length(levels(env_current[,colnames(env_current)==groupingfactor]))){
          levels(IndicatorSpecies_stats$MaxClass)[level]<-levels(env_current[,colnames(env_current)==groupingfactor])[level]
        }
        # Converts Maxclass entries to env_current names.
        RelAbund<-as.data.frame(IndSpec_current$relabu)
        rownames(RelAbund) <- gsub("X(\\d*)","\\1",rownames(RelAbund),perl=T)
        #convert rownames to remove the X. 
        RelAbund<- RelAbund[rownames(RelAbund)%in%rownames(IndicatorSpecies_stats),]
        colnames(RelAbund)<-sub("","\\1RelAbu_",colnames(RelAbund)) 
        #shorten RelAbund to include only rownames in IndicaterSpeciesStats.
        IndicatorSpecies_stats<-cbind(IndicatorSpecies_stats,RelAbund[,1:(dim(RelAbund)[2])])
        # Adds relative abundance.
        
        RelFrq<-as.data.frame(IndSpec_current$relfrq)
        rownames(RelFrq) <- gsub("X(\\d*)","\\1",rownames(RelFrq),perl=T)
        #convert rownames to remove the X. 
        RelFrq<- RelFrq[rownames(RelFrq)%in%rownames(IndicatorSpecies_stats),]
        colnames(RelFrq)<-sub("","\\1RelFrq_",colnames(RelFrq)) 
        #shorten RelAbund to include only rownames in IndicaterSpeciesStats.
        IndicatorSpecies_stats<-cbind(IndicatorSpecies_stats,RelFrq[,1:(dim(RelFrq)[2])])
        
        attach(IndicatorSpecies_stats)
        IndicatorSpecies_stats<-IndicatorSpecies_stats[order(MaxClass,Pvalue,
                                                             Consensus_lineage,IndicatorValueforMaxClass),]
        detach(IndicatorSpecies_stats)
        # Orders the entries in table by Maxclass, p-value, lineage, then indicator value.
        
        write.table (IndicatorSpecies_stats, file=paste("Indicator_Species_by_",groupingfactor,".txt",sep=""),
                     col.names = NA,sep="\t")
        IndicatorSpecies_significant_stats<-IndicatorSpecies_stats[IndicatorSpecies_stats[,names(IndicatorSpecies_stats)=="Pvalue"]<0.05,]
        # Gets only the entries with pvalues <.0.01
        
        if (dim(IndicatorSpecies_significant_stats)[1] > 0 ) {
          write.table (IndicatorSpecies_significant_stats, 
                       file=paste("Indicator_Species_significant_by_",groupingfactor,".txt",sep=""),
                       col.names = NA,sep="\t")
          setwd("../")          
        } else {
          sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
          print(paste("Significant Indicator species for",groupingfactor," is empty"))
          sink()
          setwd("../")
        }
      } 
      else {   
        sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
        print(paste("Indicator species for",groupingfactor,"is empty"))
        sink()
        setwd("../")
      }
    } 
    else {
      sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
      print(paste("There are less than 2 levels in",groupingfactor,"; cannot perform indicator species analysis.")) 
      sink()
      setwd("../")
    } 
  }   
}
##################################################################
############ get Indicator Ranks #################################

get_IndicatorRank <- function(Rank_readcounts_current_name,rank,p_adj=TRUE) {
  
  #rank<-"genus"
  #Rank_readcounts_current_name<-"measureable_rare_Experiment_Cellulose_genus_readcounts"
  #get_IndicatorRank("measureable_rare_Experiment_Cellulose_genus_readcounts","genus")
  #root_directory<-"./"
  #setwd(root_directory)
  
  Rank_readcounts_current<- get(Rank_readcounts_current_name)
  Rank_readcounts_current<- Rank_readcounts_current[,colSums(Rank_readcounts_current)>0]
  #Essential! removes OTUs with no reads in any of current samples.
  env_current<- get_env(Rank_readcounts_current)
  
  Rank_readcounts_current_matrix <- as.matrix(Rank_readcounts_current)
  # Sets as matrix
  storage.mode(Rank_readcounts_current_matrix) <- "integer"
  # Makes sure data is in integer matrix form
  
  for (groupingfactor in names(env_current)) {
    print(paste("Starting factor",groupingfactor))
    set_directory("./",groupingfactor)
    
    if (length(levels(env_current[,names(env_current)==groupingfactor]))>1) {      
      #test for levels of i > 1.
      
      IndSpec_current <- indval(Rank_readcounts_current_matrix,env_current[,names(env_current)==groupingfactor],numitr=(dim(Rank_readcounts_current_matrix)[2]/0.05)*10)
      # Performs the Indicator Species Anlaysis.Modified numitr is set to  allow for significant results after bonferroni correction of pvalues with p.adjust.     
      
      if(p_adj==TRUE){
        adj_pvalue<- p.adjust(IndSpec_current$pval,method="fdr")
        IndSpec_current$pval<-adj_pvalue
      }
      
      IndicatorSpecies_stats <- {}
      IndicatorSpecies_stats<-cbind(IndicatorSpecies_stats,c(IndSpec_current$pval))
      IndicatorSpecies_stats<-cbind(IndicatorSpecies_stats,c(IndSpec_current$maxcls))
      IndicatorSpecies_stats<-cbind(IndicatorSpecies_stats,c(IndSpec_current$indcls))
      IndicatorSpecies_stats <-as.data.frame(IndicatorSpecies_stats)    
      # Adds pvalue,maxclass, and indclass
      rownames(IndicatorSpecies_stats) <- gsub("^X(\\d*)","\\1",rownames(IndicatorSpecies_stats),perl=T) 
      # Adds consensus lineage
      colnames(IndicatorSpecies_stats)<-c("Pvalue","MaxClass",
                                          "IndicatorValueforMaxClass")
      # adds column names.
      
      IndicatorSpecies_stats<-IndicatorSpecies_stats[IndicatorSpecies_stats$MaxClass>0,] 
      # Gets rid of Max class <1 , some have maxclass of 0 which means nothing.
      
      if (dim(IndicatorSpecies_stats)[1] > 0 ) {
        
        IndicatorSpecies_stats$MaxClass<-as.factor(IndicatorSpecies_stats$MaxClass)
        for (level in 1:length(levels(env_current[,colnames(env_current)==groupingfactor]))){
          levels(IndicatorSpecies_stats$MaxClass)[level]<-levels(env_current[,colnames(env_current)==groupingfactor])[level]
        }
        # Converts Maxclass entries to env_current names.
        RelAbund<-as.data.frame(IndSpec_current$relabu,check.names=F)
        rownames(RelAbund) <- gsub("^X(\\d*)","\\1",rownames(RelAbund),perl=T)
        #convert rownames to remove the X. 
        RelAbund<- RelAbund[rownames(RelAbund)%in%rownames(IndicatorSpecies_stats),]
        colnames(RelAbund)<-sub("","\\1RelAbu_",colnames(RelAbund)) 
        #shorten RelAbund to include only rownames in IndicaterSpeciesStats.
        IndicatorSpecies_stats<-cbind(IndicatorSpecies_stats,RelAbund[,1:(dim(RelAbund)[2])])
        # Adds relative abundance.
        
        RelFrq<-as.data.frame(IndSpec_current$relfrq,check.names=F)
        rownames(RelFrq) <- gsub("^X(\\d*)","\\1",rownames(RelFrq),perl=T)
        #convert rownames to remove the X. 
        RelFrq<- RelFrq[rownames(RelFrq)%in%rownames(IndicatorSpecies_stats),]
        colnames(RelFrq)<-sub("","\\1RelFrq_",colnames(RelFrq)) 
        #shorten RelAbund to include only rownames in IndicaterSpeciesStats.
        IndicatorSpecies_stats<-cbind(IndicatorSpecies_stats,RelFrq[,1:(dim(RelFrq)[2])])
        
        attach(IndicatorSpecies_stats)
        
        IndicatorSpecies_stats<-IndicatorSpecies_stats[order(MaxClass,Pvalue,
                                                             -IndicatorValueforMaxClass),]
        #gets the order in increasing pvalue, and decreasing Indicator value.
        
        detach(IndicatorSpecies_stats)
        # Orders the entries in table by Maxclass, p-value, lineage, then indicator value.
        
        write.table (IndicatorSpecies_stats, file=paste("Indicator_Species_by_",groupingfactor,"_for_",rank,".txt",sep=""),
                     col.names = NA,sep="\t")
        #IndicatorSpecies_significant_stats<-IndicatorSpecies_stats[IndicatorSpecies_stats[,names(IndicatorSpecies_stats)=="Pvalue"]<0.01,]
        # Gets only the entries with pvalues <.0.01
        IndicatorSpecies_significant_stats<-IndicatorSpecies_stats[(IndicatorSpecies_stats[names(IndicatorSpecies_stats)=="Pvalue"]<0.05)&(IndicatorSpecies_stats[names(IndicatorSpecies_stats)=="IndicatorValueforMaxClass"]>0.3),]
        # Gets only the entries with pvalues <.0.01 and IndSpec values > 0.5
        
        if (dim(IndicatorSpecies_significant_stats)[1] > 0 ) {
          
          write.table (IndicatorSpecies_significant_stats, 
                       file=paste("Indicator_Species_significant_by_",groupingfactor,"_for_",rank,".txt",sep=""),
                       col.names = NA,sep="\t")
          
          color_current<-get_colors_current(env_current,groupingfactor)      
          
          IndicatorSpecies_significant_stats_split<-split(IndicatorSpecies_significant_stats,IndicatorSpecies_significant_stats$MaxClass)
          #splits the indicator table into each make class: creates a list of dataframes
          
          for(level in levels(env_current[,names(env_current)==groupingfactor])) {
            
            if(level %in% names(IndicatorSpecies_significant_stats_split)){
              
              if(dim(IndicatorSpecies_significant_stats_split[[level]])[1] >0) {
                #gets rid of those levels without any significant taxa
                
                if(dim(IndicatorSpecies_significant_stats_split[[level]])[1] >16) {
                  
                  IndicatorSpecies_significant_stats_split[[level]]<-IndicatorSpecies_significant_stats_split[[level]][c(1:16),]
                  #only ggplots the first 16 most significant taxa
                }
                
                #taxa_list<-row.names(IndicatorSpecies_significant_stats_split[[level]][row.names(IndicatorSpecies_significant_stats_split[[level]])%in%colnames(Rank_readcounts_current)])
                taxa_list_ok<-row.names(IndicatorSpecies_significant_stats_split[[level]])%in%colnames(Rank_readcounts_current)
                
                taxa_list<-row.names(IndicatorSpecies_significant_stats_split[[level]])[c(taxa_list_ok)]
                #gets the current taxa list from indicator table for use in subsetting the rank_readcounts table.
                taxa_badnames <- row.names(IndicatorSpecies_significant_stats_split[[level]])[!c(taxa_list_ok)]
                
                if (length(taxa_badnames)>1) {                    
                  sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
                  print(paste("Significant Indicator species for",groupingfactor, rank ,"in level ",level,"had bad names."))
                  print(taxa_badnames)
                  sink()
                }
                
                if(length(taxa_list) > 0) {
                  
                  Rank_readcounts_current_subset<-(Rank_readcounts_current[,c(names(Rank_readcounts_current) %in% taxa_list),drop=FALSE])
                  
                  Rank_readcounts_current_subset_tomelt <-cbind(Rank_readcounts_current_subset,env_current[,names(env_current)==groupingfactor])
                  names(Rank_readcounts_current_subset_tomelt)[length(names(Rank_readcounts_current_subset_tomelt))]<-groupingfactor  
                  
                  Rank_readcounts_current_subset_melted <-melt(Rank_readcounts_current_subset_tomelt,id.var<-groupingfactor)
                  #creates a datastructure that can be handled by ggplot2 (see tidy data).
                  
                  Rank_readcounts_current_subset_melted$variable<-factor(Rank_readcounts_current_subset_melted$variable,levels=c(taxa_list))
                  #reorders the levels of grouping factor for non-alphabetical organizaion (by significance/indvalue) in the final plot.
                  
                  Rank_readcounts_current_subset_melted$FORPLOTTING<-Rank_readcounts_current_subset_melted[,1]
                  #sets a new variable for plotting( gets around aes= in ggplot2 needing to be called with data$factor rather than data[,name=groupingfactor])
                  
                  Rank_readcounts_current_subset_melted$xpos<-as.numeric(Rank_readcounts_current_subset_melted$FORPLOTTING)
                  
                  dev.new()
                  
                  p<-ggplot(data=Rank_readcounts_current_subset_melted,aes(x=variable,y=(value)+1)) +
                    scale_y_continuous("Readcounts") +
                    geom_boxplot(aes(fill=FORPLOTTING,x=xpos),outlier.size=0) +
                    geom_jitter(aes(x=xpos),position=position_jitter(width=0.1,height=0),alpha=0.8) +
                    labs(fill="") + coord_trans(y="log2") + 
                    scale_fill_manual(values=color_current) + 
                    facet_wrap(~variable) + 
                    theme(axis.text.x=element_blank(),axis.ticks.x=element_blank()) 
                    #+ theme(panel.background = element_blank())
                  
                  #                   See get_TaxaAbundanceplits_withJitter_Final.R for more tips                                    
                  #                   p<-ggplot(data=Rank_readcounts_current_subset_melted,aes(x=variable,y=value)) + 
                  #                     geom_boxplot(aes(fill=FORPLOTTING)) + 
                  #                     labs(fill="")+theme(panel.background = element_blank()) + 
                  #                     scale_fill_manual(values=color_current) + facet_wrap(~variable,scale="free")
                  #                   lots of other ways to do this...
                  
                  ggsave(filename=paste("Taxa_Abundance_Indicator_Ranks_",Rank_readcounts_current_name,"_by",groupingfactor,"_",level,".pdf",sep=""),plot=p, device=pdf)
                  graphics.off()
                  
                }
              }                          
            }       
          }
          
          setwd("../")  
          
        } else {
          sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
          print(paste("Significant Indicator species for",groupingfactor, rank ,"is empty"))
          sink()
          setwd("../")
        }
      } 
      else {   
        sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
        print(paste("Indicator species for",groupingfactor,rank,"is empty"))
        sink()
        setwd("../")
      }
    } 
    else {
      sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
      print(paste("There are less than 2 levels in",groupingfactor,rank,"; cannot perform indicator species analysis.")) 
      sink()
      setwd("../")
    } 
  }   
}

##################################################################
#### NMDS ANALYSIS ###############################################
##################################################################

get_NMDS <- function() {
  
  set_directory("./","NMDS")
  
  NMDS_function = function(dist_current) {
    
    env<-get_env(dist_current)
    
    nmds.final <- nmds(dist_current, mindim=3, maxdim =3, nits = 50)
    # generate the NMDS object
    
    assign("min_stress", min(nmds.final$stress),envir=globalenv())
    #Useable NMDS has stress values below 0.2
    
    nms.min <- nmds.min(nmds.final,dims=3)
    #Chooses the NMDS state with minimum stress.
    
    return(nms.min)
  }
  
  NMDS_plot_function <- function(nmds_object,env_factor,dist_current_name) {
    
    dist_current<-get(dist_current_name)
    env_current<-get_env(dist_current)
    
    par(xpd=NA,mar=c(5,5,5,12),cex=1.0)
    #change margins, change figure text size
    
    col_current = get(paste("col_",env_factor,sep=""))
    # gets correct colors.
    
    nms.plot <- ordiplot(nmds_object, type = "none",cex=1,cex.lab =0.8,cex.axis=0.7,
                         xlab="Axis1",ylab="Axis2",main=paste("NMDS",dist_current_name,
                                                              "by",env_factor,"Stress",min_stress,sep=" "),
                         cex.main=min(1,30/(nchar(paste("NMDS",dist_current_name,
                                                        "by",env_factor,sep=" ")))))
    # This saves the plot as a plot object, and creates invisible points for use with 
    # ordisymbol (type = "none").
    # This plots axis 1 and 2 from the vecotrs variable of the pcoa.object. 
    # Note*** there are usually many axis that could be plotted.
    
    dev.new()
    par(cex=1)
    # Change legend text size
    
    NMDSordisymbol(nms.plot, y = env, factor = env_factor, rainbow = F,col = col_current,lwd=1, 
                   legend = F)
    dev.print(pdf,paste("NMDS_",distance_current_name,"_",env_factor,".pdf",sep=""))
    
    dev.off()
    
    
    dev.new()
    par(cex=1)
    
    NMDSordilegend(nms.plot, y = env, factor = env_factor, rainbow = F,col = col_current,lwd=3, 
                   legend = T)
    dev.print(pdf,paste("NMDS_",distance_current_name,"_",env_factor,"_legend.pdf",sep=""))
    
    dev.off()  
    
    #this plots the symbols on the PCoA plot with or without the legend, user specified.
    #Can also use rainbow colors if desired.
  }
  
  NMDSordisymbol <- function(ordiplot,y,factor,col_current,rainbow=F,legend=T,...) {
    #This is a simplified version of the custom ordisymbol script ; for more powerful or 
    #inclusive control, see the 04022013_original_ordisymbol.R script
    ordiscores <- scores(ordiplot, display="sites")
    groups <- table(y[,factor])
    m <- length(groups)
    levels <- names(groups)   
    for (i in 1:m) {
      subs <- y[,factor]==levels[i]
      for (q in 1:length(subs)) {
        if(is.na(subs[q])) {subs[q]<-F}
      }
      scores <- ordiscores[subs,,drop=F]
      points(scores[,1],scores[,2],pch=21,col="black",bg=col_current[i],...)
    }
  }
  
  NMDSordilegend <- function(ordiplot,y,factor,col_current,rainbow=F,legend=T,...) {
    groups <- table(y[,factor])
    levels <- names(groups)   
    m <- length(groups)
    legend("center",legend=levels,pch=21,col="black",pt.bg=col_current,bty="n",
           pt.lwd=1,text.col="black",horiz=F,xjust=0,yjust=0)
  }
  
  ## Function Call
  
  for (distance_current_name in dist_list) {
    
    distance_current<-get(distance_current_name)
    nmds_object<-NMDS_function(distance_current)
    # Produces the NMDS object; NECESSARY FOR THE NEXT TWO FUNCTION CALLS.
    
    for (i in names(env)) {
      NMDS_plot_function(nmds_object,i,distance_current_name)
    }
    # Produces one set of NMDS plot and legend for each factor in env.
  }
  
  setwd("../")
  
}

##################################################################
#### RAREFACTION CURVES ##########################################
##################################################################

get_rarecurve <- function(OTU_table_current_name,factor,level ) {
  # plots the curves and saves them to the specified file name.
  
  OTU_table_current<- get(OTU_table_current_name)
  
  if(check_OTU_table_dimensions(OTU_table_current,samplecount=3,OTUcount=3)==T) {  
    env_current<- get_env(OTU_table_current)
    col_current <- get_colors_current(env_current,factor)
    max_readcount_threshold<-min(rowSums(OTU_table_current))
    OTU_table_current_rarefied<- (rrarefy(OTU_table_current,max_readcount_threshold))
    OTU_table_current_rarefied<-as.data.frame(OTU_table_current_rarefied[,colSums(OTU_table_current_rarefied)>0])
    
    dev.new()
    rarecurve(OTU_table_current_rarefied,step=floor(max_readcount_threshold/50),label=F,col=col_current,cex=0.6)
    dev.print(pdf,paste(OTU_table_current_name,"_rarecurve_",max_readcount_threshold,".pdf",sep=""))
    
    dev.off()
  } else {
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print(paste("OTU table ",OTU_table_current_name," doesn't have enough samples or OTUs to perform rarefaction curves."))
    sink()
  }
}

##################################################################
#### VENN DIAGRAMS ###############################################
##################################################################

get_Venn_diagrams<- function(Rank_readcounts_name,factor) {
  
  Rank_readcounts_current<- get(Rank_readcounts_name)
  env_current<-get_env(Rank_readcounts_current)
  colors_current<- get_colors_current(env_current,factor)
  list_names=vector(mode<-"list")
  for (level in levels(env_current[,names(env_current)==factor])) {
    
    list_names[[paste(level)]]<-c(names(subset(Rank_readcounts_current,
                                               env_current[,names(env_current)==factor]==level)
                                        [,c(colSums(subset(Rank_readcounts_current,env_current
                                                           [,names(env_current)==factor]==level))>0)]))         
  } 
  
  if(length(list_names)>1 & length(list_names)<6){
    
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print(paste("Creating Venn Diagram for", factor, "for", Rank_readcounts_name))
    sink()
    venn.plot<-venn.diagram(list_names,
                            filename=paste(Rank_readcounts_name,"_by_",factor,".tiff",sep=""),cex=1.5,cat.cex=1.5,
                            fill=colors_current,cat.col=colors_current,cat.fontface="bold",
                            main=Rank_readcounts_name,sub=paste("By",factor))
    
  } else if (length(list_names)<2) {
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print(paste("Not enough levels in factor", factor, "for", Rank_readcounts_name,"to generate Venn diagrams"))
    sink()
  } else if (length(list_names)>5) {
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print(paste("Too many levels in factor", factor, "for", Rank_readcounts_name,"to generate Venn diagrams"))
    sink()
  }
  
}

##################################################################
###### Co-occurence Plots ########################################
##################################################################
# This section describes a function which generate plots for correlated taxa 
# at different specificied taxonomic ranks. The plots are correlation graphs,
# and are generated for both positively and negatively correlated taxa seperately.
# The function takes as input a rank readcounts table, as well as positive and 
# negative threshold values, for determining the cutoff of correlated taxa.

get_cooccurence_plots<- function(Rank_readcounts_current_name,pos_cor_thresh,neg_cor_thresh) {
  
  library(sna)
  
  Rank_readcounts_current<- get(Rank_readcounts_current_name)
  Rank_readcounts_current<- Rank_readcounts_current[,colSums(Rank_readcounts_current)>0]
  #Essential! removes OTUs with no reads in any of current samples.
  #env_current<- get_env(Rank_readcounts_current)
  
  taxa_correlation<-as.matrix(cor(Rank_readcounts_current,method="spearman"))
  taxa_correlation[lower.tri(taxa_correlation)]<- 0
  diag(taxa_correlation)<-0
  
  taxa_positive_association<-taxa_correlation
  taxa_negative_association<-taxa_correlation
  
  for (i in 1:dim(taxa_positive_association)[1]){
    for (j in 1:dim(taxa_positive_association)[2]){
      if (taxa_positive_association[i,j] > pos_cor_thresh) {
        taxa_positive_association[i,j]=taxa_positive_association[i,j]
        #        taxa_positive_association[i,j]=((taxa_positive_association[i,j]- pos_cor_thresh + 0.001)/(1-pos_cor_thresh))
        
      } else {
        taxa_positive_association[i,j]=0
      }
    }
  }
  
  for (i in 1:dim(taxa_negative_association)[1]){
    for (j in 1:dim(taxa_negative_association)[2]){
      if (taxa_negative_association[i,j] < -1* neg_cor_thresh) {
        taxa_negative_association[i,j]= taxa_negative_association[i,j] *-1 
        #       taxa_negative_association[i,j]= (((taxa_negative_association[i,j] *-1) - neg_cor_thresh+0.001)/(1-neg_cor_thresh))
        
      } else {
        taxa_negative_association[i,j]=0
      }
    }
  }
  
  if(any (taxa_positive_association > 0)) {
    
    gplot(taxa_positive_association,edge.lwd=3,gmode="graph",#thresh=0.7
          displayisolates=F,displaylabels=T,pad=10,edge.col="green",vertex.col="green",label.cex=0.5)
    
    dev.print(pdf,paste(Rank_readcounts_current_name,"_positive_",pos_cor_thresh,".pdf",sep=""))
    dev.off()
    
  }
  
  if(any (taxa_negative_association > ( neg_cor_thresh))) {
    
    gplot(taxa_negative_association,edge.lwd=3,gmode="graph",#thresh=0.4
          ,displayisolates=F,displaylabels=T,pad=10,edge.col="red",label.cex=0.5) 
    
    dev.print(pdf,paste(Rank_readcounts_current_name,"_negative_",neg_cor_thresh,".pdf",sep=""))
    dev.off()
    
  }
  
}



##################################################################
#### FULL ANALYIS ################################################
##################################################################
# This section of the script navigates the directory tree structure 
# of OTU tables and runs the analysis for each one. 

run_analyis_on_OTU_table_type <- function(OTU_table_type,
                                          DISTANCE=F,
                                          distance_method_list,
                                          READCOUNTS=F,
                                          HEATMAPS=F, 
                                          heatmap_phylalevel_list,
                                          RELATIVE_ABUNDANCE=F, 
                                          relativeabundance_phylalevel_list,
                                          SHANNONS=F,
                                          PCOA=F,
                                          ANOSIM=F,
                                          CLUSTERING=F,
                                          cluster_method_list,
                                          INDICATOR_SPECIES=F,
                                          INDICATOR_RANK=F,
                                          IndicatorRank_phylalevel_list,
                                          RAREFACTION_CURVES=F,
                                          VENNDIAGRAM=F,
                                          Venndiagram_phylalevel_list,
                                          COOCCURENCE=F,
                                          Cooccurence_phylalevel_list,pos_cor_thresh,neg_cor_thresh
) {
  
  set_directory("./",OTU_table_type)
  env_current<-get_env(get(OTU_table_type))
  for (factor in names(env_current)){
    for (level in levels(env_current[,names(env_current)==factor])) {
      sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
      print(paste("Running analyses for",factor,":",level))
      sink()
      set_directory("./", paste(factor,level,sep="_"))
      OTU_table_current_name<-paste(OTU_table_type,factor,level,"OTU_readcounts",sep="_") 
      OTU_table_current_basename<-gsub("(.*)_OTU_readcounts","\\1",OTU_table_current_name,perl=T) 
      
      #justadded
      if(!exists(paste(OTU_table_current_name))) {
        if(file.exists(paste(OTU_table_current_name,".txt",sep=""))) {
          OTU_table_current<- read.table(paste(OTU_table_current_name,".txt",sep=""), header=TRUE,row.names=1,sep='\t',check.names=F)
        } else {
          print(paste("No OTU tabel type in data or file corresponding to",OTU_table_current_name,sep=""))
        }
      } else {
        OTU_table_current<-get(OTU_table_current_name) 
      }
      
      #OTU_table_current<- read.table(paste(OTU_table_current_name,"txt",sep="."),header=TRUE,row.names=1,sep='\t',check.names=F)
      
      ####
      
      if(DISTANCE==TRUE) {
        distance_method_list<- c("bray")
        for(method in distance_method_list) {
          get_distance(OTU_table_current_name,method)
        }
      }
      ####
      
      if(READCOUNTS==TRUE) {
        set_directory("./","/Readcounts_boxplots")
        sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
        print("Getting Bar and boxplots of total readcounts")
        sink()
        make_readcount_plots(OTU_table_current_name,OTU_table_current,factor,level) 
        setwd("../")
      }
      ####
      
      if(HEATMAPS==TRUE) {
        sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
        print("Getting Heatmaps for: ")
        sink()
        set_directory("./","/Heatmaps_by_phyla_level")  
        for (phylalevel in heatmap_phylalevel_list) {
          phyla_and_variance<-unlist(strsplit(phylalevel,":"))
          Rank_readcounts_name<-paste(OTU_table_current_basename,phyla_and_variance[1],"readcounts",sep="_")
          sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
          print(Rank_readcounts_name)
          sink()
          variancelevel<-as.numeric(phyla_and_variance[2])
          set_directory("./",phylalevel)
          for (groupingfactor in names(env_current)) {
            heatmap_byphylumlevel(heatmap_grouping=groupingfactor,Rank_readcounts_name,variancelevel)   
          }
          setwd("../")
        }
        setwd("../")
      }
      
      ####
      
      if(RELATIVE_ABUNDANCE==TRUE) {
        sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
        print("Getting Relative abundances for:")
        sink()
        set_directory("./","Relative_abundance")
        
        for (phylalevel in relativeabundance_phylalevel_list) {
          phylalevel<-unlist(strsplit(phylalevel,":")) 
          rank<-phylalevel[1]
          collapse_level<-as.numeric(phylalevel[2])
          Rank_readcounts_name<-paste(OTU_table_current_basename,rank,"readcounts",sep="_")         
          sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
          print(Rank_readcounts_name)
          sink()
          if( as.numeric(collapse_level)>dim(get(Rank_readcounts_name))[2]) {
            sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
            print(paste("The specified number of levels to collapse to is greater than the total number of levels in",Rank_readcounts_name))
            sink()
          } else {
            set_directory("./",paste(Rank_readcounts_name,collapse_level,"levels",sep="_"))
            for (groupingfactor in names(env_current)) {
              relative_abundance_bygroups_function(groupingfactor,Rank_readcounts_name,rank,as.numeric(collapse_level))
            }
            setwd("../") 
            
            set_directory("./",paste(Rank_readcounts_name,collapse_level,"levels",sep="_"))
            relative_abundance_bysamples_function(Rank_readcounts_name,rank,as.numeric(collapse_level))
            setwd("../") 
          }
        }
        setwd("../")
      }
      
      ####
      
      if(SHANNONS==TRUE) {
        sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
        print("Getting Shannon's Diversity")
        sink()
        set_directory("./","Shannon_Diversity") 
        Shannondiversity_bysamples_function(OTU_table_current_name,factor,level)
        Shannondiversity_bygroups_function(OTU_table_current_name)
        setwd("../")
      }
      
      ####
      
      if(CLUSTERING==TRUE) {
        sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
        print("Getting Clustering Dendrograms for")
        sink()
        set_directory("./","Clustering")
        for(method in distance_method_list) {   
          distance_current_name<- paste("distance",OTU_table_current_name,method,sep="_")
          for(clustermethod in cluster_method_list) { 
            print(paste(distance_current_name,":",clustermethod))
            get_cluster_objects(distance_current_name,clustermethod) 
          }
        }
        setwd("../")
      }   
      
      ####
      
      if(ANOSIM==TRUE) {
        sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
        print("Getting AnoSim Statistics for:")
        sink()
        set_directory("./","AnoSim")
        for(method in distance_method_list) {   
          distance_current_name<- paste("distance",OTU_table_current_name,method,sep="_")
          print(distance_current_name)
          get_Anosim(distance_current_name)
        }
        setwd("../")
      }
      
      ####
      
      if(PCOA==TRUE) {
        sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
        print("Getting PCoA plots for:")
        sink()
        set_directory("./","PCoA")
        for(method in distance_method_list) { 
          distance_current_name<- paste("distance",OTU_table_current_name,method,sep="_")
          sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
          print(distance_current_name)
          sink()
          get_PCoA(distance_current_name)
        }
        setwd("../")
      }
      
      ####
      
      if(INDICATOR_SPECIES==TRUE) {
        sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
        print("Getting Indicator Species statistics")
        sink()
        set_directory("./","IndicatorSpecies")
        get_IndicatorSpecies(OTU_table_current_name)
        setwd("../")
      }
      
      ####
      
      if(INDICATOR_RANK==TRUE) {
        
        for (phylalevel in IndicatorRank_phylalevel_list) {
          phylalevel<-phylalevel[1]
          Rank_readcounts_name<-paste(OTU_table_current_basename,phylalevel,"readcounts",sep="_")
          sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
          print(paste("Getting Indicator Rank statistics for",phylalevel,sep=" "))
          sink()
          set_directory("./","IndicatorSpecies")
          get_IndicatorRank(Rank_readcounts_name,phylalevel)
          setwd("../")
        }
      } 
      
      ####
      
      if(VENNDIAGRAM==TRUE) {
        set_directory("./","/VennDiagrams")
        sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
        print("Getting Venn Diagrams for:")
        sink()
        for (phylalevel in Venndiagram_phylalevel_list) {
          Rank_readcounts_name<-paste(OTU_table_current_basename,phylalevel,"readcounts",sep="_")
          sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
          print(Rank_readcounts_name)
          sink()
          set_directory("./",phylalevel)
          for (groupingfactor in names(env_current)) {
            get_Venn_diagrams(Rank_readcounts_name,groupingfactor)          
          }
          setwd("../")
        }
        setwd("../")        
      }
      
      ####
      
      if(RAREFACTION_CURVES==TRUE) {
        sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
        print("RarefactionCurves")
        sink()
        set_directory("./","RarefactionCurves")
        get_rarecurve(OTU_table_current_name,factor,level)
        setwd("../")
      }
      
      ####
      
      if(COOCCURENCE==TRUE) {
        set_directory("./","/Cooccurence")
        sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
        print("Getting Cooccurence plots for:")
        sink()
        for (phylalevel in Cooccurence_phylalevel_list) {
          Rank_readcounts_name<-paste(OTU_table_current_basename,phylalevel,"readcounts",sep="_")
          sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
          print(Rank_readcounts_name)
          sink()
          set_directory("./",phylalevel)
          get_cooccurence_plots(Rank_readcounts_name,pos_cor_thresh,neg_cor_thresh)   
          
          setwd("../")
        }
        setwd("../")        
      }
      
      ####
      
      setwd("../")         
    }  
  } 
  setwd("../") 
}

#########

run_analyis_on_OTU_subset_table <- function(OTU_table_type,factor,level,
                                            DISTANCE=F,
                                            distance_method_list,
                                            READCOUNTS=F,
                                            HEATMAPS=F, 
                                            heatmap_phylalevel_list,
                                            RELATIVE_ABUNDANCE=F, 
                                            relativeabundance_phylalevel_list,
                                            SHANNONS=F,
                                            PCOA=F,
                                            ANOSIM=F,
                                            CLUSTERING=F,
                                            cluster_method_list,
                                            INDICATOR_SPECIES=F,
                                            INDICATOR_RANK=F,
                                            IndicatorRank_phylalevel_list,
                                            RAREFACTION_CURVES=F,
                                            VENNDIAGRAM=F,
                                            Venndiagram_phylalevel_list,
                                            COOCCURENCE=F,
                                            Cooccurence_phylalevel_list,pos_cor_thresh,neg_cor_thresh
) {
  
  set_directory("./",OTU_table_type)
  set_directory("./", paste(factor,level,sep="_"))
  env_current<-get_env(get(OTU_table_type))
  sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
  print(paste("Running analyses for",factor,":",level))
  sink()
  OTU_table_current_name<-paste(OTU_table_type,factor,level,"OTU_readcounts",sep="_") 
  OTU_table_current_basename<-gsub("(.*)_OTU_readcounts","\\1",OTU_table_current_name,perl=T) 
  
  #justadded
  if(!exists(paste(OTU_table_current_name))) {
    if(file.exists(paste(OTU_table_current_name,".txt",sep=""))) {
      OTU_table_current<- read.table(paste(OTU_table_current_name,".txt",sep=""), header=TRUE,row.names=1,sep='\t',check.names=F)
    } else {
      print(paste("No OTU tabel type in data or file corresponding to",OTU_table_current_name,sep=""))
    }
  } else {
    OTU_table_current<-get(OTU_table_current_name) 
  }
  #OTU_table_current<- read.table(paste(OTU_table_current_name,"txt",sep="."),header=TRUE,row.names=1,sep='\t',check.names=F)
  
  env_current<- get_env(OTU_table_current)
  
  ####
  
  if(DISTANCE==TRUE) {
    for(method in distance_method_list) {
      get_distance(OTU_table_current_name,method)
    }
  }
  ####
  if(READCOUNTS==TRUE) {
    set_directory("./","/Readcounts_boxplots")
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print("Getting Bar and boxplots of total readcounts")
    sink()
    make_readcount_plots(OTU_table_current_name,OTU_table_current,factor,level) 
    setwd("../")
  }
  
  ####
  
  if(HEATMAPS==TRUE) {
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print("Getting Heatmaps for: ")
    sink()
    set_directory("./","/Heatmaps_by_phyla_level")  
    for (phylalevel in heatmap_phylalevel_list) {
      phyla_and_variance<-unlist(strsplit(phylalevel,":"))
      Rank_readcounts_name<-paste(OTU_table_current_basename,phyla_and_variance[1],"readcounts",sep="_")
      sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
      print(Rank_readcounts_name)
      sink()
      variancelevel<-as.numeric(phyla_and_variance[2])
      set_directory("./",phylalevel)
      for (groupingfactor in names(env)) {
        heatmap_byphylumlevel(heatmap_grouping=groupingfactor,Rank_readcounts_name,variancelevel)   
      }
      setwd("../")
    }
    setwd("../")
  }
  ####
  
  if(RELATIVE_ABUNDANCE==TRUE) {
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print("Getting Relative abundances for:")
    sink()
    set_directory("./","Relative_abundance")
    for (phylalevel in relativeabundance_phylalevel_list) {
      phylalevel<-unlist(strsplit(phylalevel,":")) 
      rank<-phylalevel[1]
      collapse_level<-as.numeric(phylalevel[2])
      print(collapse_level,rank)
      Rank_readcounts_name<-paste(OTU_table_current_basename,rank,"readcounts",sep="_")
      sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
      print(Rank_readcounts_name)
      sink()
      if( as.numeric(collapse_level)>dim(get(Rank_readcounts_name))[2]) {
        setwd("../")
        sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
        print(paste("The specified number of levels to collapse to is greater than the total number of levels in",Rank_readcounts_name))
        sink()
      } else {
        set_directory("./",paste(Rank_readcounts_name,collapse_level,"levels",sep="_"))
        for (groupingfactor in names(env_current)) {
          relative_abundance_bygroups_function(groupingfactor,Rank_readcounts_name,rank,as.numeric(collapse_level))
        }
        setwd("../") 
        
        set_directory("./",paste(Rank_readcounts_name,collapse_level,"levels",sep="_"))
        relative_abundance_bysamples_function(Rank_readcounts_name,rank,as.numeric(collapse_level))
        setwd("../") 
      }
      
    }
    setwd("../")
  }
  ####
  
  if(SHANNONS==TRUE) {
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print("Getting Shannon's Diversity")
    sink()
    set_directory("./","Shannon_Diversity") 
    Shannondiversity_bysamples_function(OTU_table_current_name,factor,level)
    Shannondiversity_bygroups_function(OTU_table_current_name)
    setwd("../")
  }
  
  ####
  
  if(CLUSTERING==TRUE) {
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print("Getting Clustering Dendrograms for")
    sink()
    set_directory("./","Clustering")
    for(method in distance_method_list) {   
      distance_current_name<- paste("distance",OTU_table_current_name,method,sep="_")
      for(clustermethod in cluster_method_list) {
        sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
        print(paste(distance_current_name,":",clustermethod))
        sink()
        get_cluster_objects(distance_current_name,clustermethod) 
      }
    }
    setwd("../")
  }      
  ####
  
  if(ANOSIM==TRUE) {
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print("Getting AnoSim Statistics for:")
    sink()
    set_directory("./","AnoSim")
    for(method in distance_method_list) {   
      distance_current_name<- paste("distance",OTU_table_current_name,method,sep="_")
      sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
      print(distance_current_name)
      sink()
      get_Anosim(distance_current_name)
    }
    setwd("../")
  }
  ####
  
  if(PCOA==TRUE) {
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print("Getting PCoA plots for:")
    sink()
    set_directory("./","PCoA")
    for(method in distance_method_list) { 
      distance_current_name<- paste("distance",OTU_table_current_name,method,sep="_")
      sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
      print(distance_current_name)
      sink()
      get_PCoA(distance_current_name)
    }
    setwd("../")
  }
  
  ####
  if(INDICATOR_SPECIES==TRUE) {
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print("Getting Indicator Species statistics")
    sink()
    set_directory("./","IndicatorSpecies")
    get_IndicatorSpecies(OTU_table_current_name)
    setwd("../")
  }
  ####
  
  
  if(INDICATOR_RANK==TRUE) {
    
    for (phylalevel in IndicatorRank_phylalevel_list) {
      phylalevel<-phylalevel[1]
      Rank_readcounts_name<-paste(OTU_table_current_basename,phylalevel,"readcounts",sep="_")
      sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
      print(paste("Getting Indicator Rank statistics for",phylalevel,sep=" "))
      sink()
      set_directory("./","IndicatorSpecies")
      get_IndicatorRank(Rank_readcounts_name,phylalevel)
      setwd("../")
    }
  } 
  
  ####
  
  if(VENNDIAGRAM==TRUE) {
    set_directory("./","/VennDiagrams")
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print("Getting Venn Diagrams for:")
    sink()
    for (phylalevel in Venndiagram_phylalevel_list) {
      Rank_readcounts_name<-paste(OTU_table_current_basename,phylalevel,"readcounts",sep="_")
      sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
      print(Rank_readcounts_name)
      sink()
      set_directory("./",phylalevel)
      for (groupingfactor in names(env_current)) {
        get_Venn_diagrams(Rank_readcounts_name,groupingfactor)          
      }
      setwd("../")
    }
    setwd("../")        
  }
  
  
  ####
  
  if(RAREFACTION_CURVES==TRUE) {
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print("RarefactionCurves")
    sink()
    set_directory("./","RarefactionCurves")
    get_rarecurve(OTU_table_current_name,factor,level)
    setwd("../")
  }
  
  ####
  
  if(COOCCURENCE==TRUE) {
    set_directory("./","/Cooccurence")
    sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
    print("Getting Cooccurence plots for:")
    sink()
    for (phylalevel in Cooccurence_phylalevel_list) {
      Rank_readcounts_name<-paste(OTU_table_current_basename,phylalevel,"readcounts",sep="_")
      sink(split=T,append=T,paste(root_directory,"Log_file.txt",sep=""))
      print(Rank_readcounts_name)
      sink()
      set_directory("./",phylalevel)
      get_cooccurence_plots(Rank_readcounts_name,pos_cor_thresh,neg_cor_thresh)   
      
      setwd("../")
    }
    setwd("../")        
  }
  
  ####
  
  setwd("../")
  setwd("../")  
  
}  



