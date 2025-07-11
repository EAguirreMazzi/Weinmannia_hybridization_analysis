
rm(list = ls())
library(ape)
library(reshape2)
#
NGSAdmixture_version<- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath<- paste(wd,"GLMM/", sep="")
#load sample index info
index <-read.csv("2_hybridization/central_andes/v6/phylogenomics/phylo_v6_sample_index.txt", header=T,sep="\t")
# ALL ESTIMATES YIELD THE EXACT SAME RESULT regardless of topology so i will just use RAXML
RAXML<-"2_hybridization/central_andes/v6/phylogenomics/RAxML/filt_10X/specimen_tree/RAxML_distances.branch_lenghts"
phylo_dist_raxml <-read.table(RAXML,header = FALSE); names(phylo_dist_raxml)<- c("specimen1","specimen2","phylo_dist_ML")
phylo_dist_raxml$source0<-index$species[match(phylo_dist_raxml$specimen1,  index$index)]
phylo_dist_raxml$source1<-index$species[match(phylo_dist_raxml$specimen2,  index$index)]
# estimate phylo dist
mean <-aggregate(phylo_dist_raxml$phylo_dist_ML, by=list(phylo_dist_raxml$source0, phylo_dist_raxml$source1), FUN=mean);names(mean)<- c("source0","source1","phylo_dist_mean")
median <-aggregate(phylo_dist_raxml$phylo_dist_ML, by=list(phylo_dist_raxml$source0, phylo_dist_raxml$source1), FUN=median);names(median)<- c("source0","source1","phylo_dist_median")
min <-aggregate(phylo_dist_raxml$phylo_dist_ML, by=list(phylo_dist_raxml$source0, phylo_dist_raxml$source1), FUN=min);names(min)<- c("source0","source1","phylo_dist_min")
max <-aggregate(phylo_dist_raxml$phylo_dist_ML, by=list(phylo_dist_raxml$source0, phylo_dist_raxml$source1), FUN=max);names(max)<- c("source0","source1","phylo_dist_max")
phylo_dist<- mean
for(x in list(median, min, max)){
    phylo_dist <- dplyr::left_join(phylo_dist,x)
}

#subset only ingroup and complete opposite pairs
tree<-"2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/net1_majtree_rooted.nw"
tree<- ape::read.tree(tree)
ingroup_species <- tree$tip.label[-1]
phylo_dist <-phylo_dist[phylo_dist$source0 %in% ingroup_species,]
phylo_dist <-phylo_dist[phylo_dist$source1 %in% ingroup_species,]
phylo_dist <- rbind(phylo_dist, phylo_dist[,c(2,1,3:6)])
dim(phylo_dist)

write.table(phylo_dist, row.names=FALSE, col.names=TRUE, sep="\t", quote=FALSE,
            file=paste0(fpath, "phylogenetic_distance_ALL.txt"))


boxplot(phylo_dist[,-c(1:2)])
