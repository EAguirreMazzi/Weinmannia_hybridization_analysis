
rm(list = ls())

library(pegas)
library(ape)
#
source("2_hybridization/central_andes/scripts/common_info.R")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/"
fpath<- paste(wd,"hybridifier/", sep="")


#get tree with tau parameter (SVDQ)
tree<- read.tree(text=SVDtopology)
#
alignment <- read.dna("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/phylogeny/phyAll/populations.all.phylip")
imap <- cbind(read.table("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/phylogeny/phyAll/phyAll_species_tree_popmap.txt", header = F),read.table("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/phylogeny/phyAll/phyAll_indiv_popmap.txt", header = F));names(imap)<- c("Sequence_ID", "species","Sequence_ID2", "ID");imap$Sequence_ID2<-NULL
species <- unique(imap$species)

#compute nucletide divergence pi
nuc_dist <- dist.dna(alignment, model="raw", pairwise.deletion = TRUE)
nuc_dist <- as.matrix(nuc_dist)
colnames(nuc_dist) <- rownames(nuc_dist) <- gsub("\t","",rownames(nuc_dist))
nuc_dist_df <- reshape2::melt(nuc_dist, value.name = "pi");colnames(nuc_dist_df)<- c("individual1","individual2","pi")
##
nuc_dist_df$species1 <- imap$species[match(nuc_dist_df$individual1, imap$ID )]
nuc_dist_df$species2 <- imap$species[match(nuc_dist_df$individual2, imap$ID )]



mean_pi_df<-aggregate(nuc_dist_df$pi, by=list(nuc_dist_df$species1, nuc_dist_df$species2),
            FUN=function(x){t.test(x)$estimate})
names(mean_pi_df)<- c("species1","species2","mean_pi")



species_tree_svd <-  read.tree("2_hybridization/central_andes/v5/phylogeny/phy10X/SVDQ/svd_booster_species_tree.nw" )
names(species_tree_svd)
species_tree_svd$edge.length
species_tree_svd$node.label


/storage1/fs1/christine.e.edwards/Active/aguirre/conda/envs/ipyrad_pkg/bin/raxmlHPC-PTHREADS-AVX2 -s populations.all.phylip -f x -t -n phyAll_species_tree >> raxml.log


raxmlHPC ­f x ­p 12345 ­s alg ­m GTRGAMMA ­n TEST
 

/storage1/fs1/christine.e.edwards/Active/aguirre/conda/envs/ipyrad_pkg/bin/raxmlHPC-PTHREADS-AVX2 -s populations.all.phylip -f x -t RAxML_bipartitions.phy_10_species -m GTRGAMMAI -n GTRGAMMAI


/storage1/fs1/christine.e.edwards/Active/aguirre/conda/envs/ipyrad_pkg/bin/raxmlHPC-PTHREADS-AVX2 -s /storage1/fs1/christine.e.edwards/Active/weinmannia/2_CA_hybrids/v5/phy_10X/species_tree/populations.all.phylip -f x -t svd.nw -m GTRGAMMAI -n SVD_GTRGAMMAI


