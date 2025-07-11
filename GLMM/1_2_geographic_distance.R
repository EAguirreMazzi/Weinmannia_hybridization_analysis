
rm(list = ls())
library(terra)
library(ape)
library(ggplot2)
library(ggpubr)
library(reshape2)
source("2_hybridization/central_andes/scripts/GLMM/custom_functions.R")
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
#coord <-db_spa[, c("LongitudeDecimal","LatitudeDecimal","ElevationDisplay")]
coord <-as.matrix(db_spa[, c("LongitudeDecimal","LatitudeDecimal")]);colnames(coord)<-NULL #c("latitude", "longitude")
##
points <- vect(coord, crs= "EPSG:4326")  # WGS84 coordinate system
# Compute pairwise geodesic distances (in meters)
dist_matrix <- as.matrix(distance(points))
# Assign row and column names
rownames(dist_matrix) <- colnames(dist_matrix) <- db_spa$Sequence_ID
species <- unique(db_spa$g1)
min_dist_m <- matrix(NA, nrow = 10, ncol = 10)
rownames(min_dist_m) <- colnames(min_dist_m) <- species
##
dist_df_full <- melt(dist_matrix)
dist_df_full$source0<-db_spa$g1[match(dist_df_full$Var1,  db_spa$Sequence_ID)]
dist_df_full$source1<-db_spa$g1[match(dist_df_full$Var2,  db_spa$Sequence_ID)]
# estimate geo dist
mean <-aggregate(dist_df_full$value, by=list(dist_df_full$source0, dist_df_full$source1), FUN=function(x){t.test(x)$estimate});names(mean)<- c("source0","source1","geo_dist_mean")
ci_lower <-aggregate(dist_df_full$value, by=list(dist_df_full$source0, dist_df_full$source1), FUN=function(x){t.test(x)$conf.int[1]});names(ci_lower)<- c("source0","source1","geo_dist_ci_lower")
ci_upper <-aggregate(dist_df_full$value, by=list(dist_df_full$source0, dist_df_full$source1), FUN=function(x){t.test(x)$conf.int[2]});names(ci_upper)<- c("source0","source1","geo_dist_ci_upper")
min <-aggregate(dist_df_full$value, by=list(dist_df_full$source0, dist_df_full$source1), FUN=min);names(min)<- c("source0","source1","geo_dist_min")
max <-aggregate(dist_df_full$value, by=list(dist_df_full$source0, dist_df_full$source1), FUN=max);names(max)<- c("source0","source1","geo_dist_max")
geo_dist<- mean
for(x in list(ci_lower, ci_upper, min, max)){
    geo_dist <- dplyr::left_join(geo_dist,x)
}
#
write.table(geo_dist, row.names=FALSE, col.names=TRUE, sep="\t", quote=FALSE,
            file=paste0(fpath, "geographic_distance_all_pure.txt"))
