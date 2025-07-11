
rm(list = ls())
library(ape)
library(ggplot2)
library(ggpubr)
library(reshape2)
source("2_hybridization/central_andes/scripts/GLMM/custom_functions.R")
#
NGSAdmixture_version<- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath<- paste(wd,"GLMM/", sep="")
#Load classification results
specimen_table <- read.table("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/FIGURES/Appendix_1_Specimen_table_min80.txt", header = TRUE, sep="\t")
db$Inferred.hybrid.generation<-specimen_table$Inferred.hybrid.generation[match(db$Project_ID,specimen_table$Specimen.Number)]
## Make the spatial distance matrix
db_spa <- db[db$Inferred.hybrid.generation == "Pure" & db$admix_category == "pure",]
enviro_data<- read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_Environmental_data_30s.csv", header = TRUE)
db_spa$ElevationDisplay<-enviro_data$ElevationDisplay[match(db_spa$Project_ID, enviro_data$Project_ID)]

species<-unique(db$g1)
# #initialize matrix
elevation_overlap_df <- list();count<-0
for(sp1 in species){
    for(sp2 in species){
        count<- count+1
        species1<-db_spa$ElevationDisplay[db_spa$g1==sp1]
        species2<-db_spa$ElevationDisplay[db_spa$g1==sp2]
        elevation_overlap_df[[count]]<-cbind(source0=sp1,source1=sp2, 
            continuos.overlap(species1 = species1,species2=species2,class_interval_number = 10 ) )
    }
};elevation_overlap_df<- data.frame(do.call(rbind, elevation_overlap_df))
#some checks
dim(elevation_overlap_df)
elevation_overlap_df[elevation_overlap_df$source0==elevation_overlap_df$source1,]

write.table(elevation_overlap_df, row.names=FALSE, col.names=TRUE, sep="\t", quote=FALSE,
            file=paste0(fpath, "elevation_overlap_df_all_pure.txt"))
