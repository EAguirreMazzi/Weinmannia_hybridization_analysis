rm(list = ls())
library(ape)
source("2_hybridization/central_andes/scripts/common_info.R")
source("2_hybridization/central_andes/scripts/phylogeny/make_figtree_nexus_with_colors.R")

fpath<-"2_hybridization/central_andes/v5/phylogeny/phyAll/"

# 1ST for SVDQ convert nexus trees from .nex to .nw then run booster
# write.tree(read.nexus(paste0(fpath,"SVDQ/","svd_boot.tre" )),file=paste0(fpath,"SVDQ/","svd_boot.nw" ) )
# write.tree(read.nexus(paste0(fpath,"SVDQ/","svd.tre" )),file=paste0(fpath,"SVDQ/","svd.nw" ) )
# $ /home/antares/booster/src/booster -i svd_boot.nw -b svd.nw -o svd_booster_species_tree.nw

specimen_tree <-read.tree("2_hybridization/central_andes/v5/phylogeny/phyAll/indiv_popmap/RAxML_result.phyAll_indiv")

#make vector that include the outgroup
specimen_popmap <- read.table("2_hybridization/central_andes/v5/phylogeny/phyAll/phyAll_indiv_popmap.txt"); names(specimen_popmap)<- c("Sequence_ID", "index")
species_popmap  <-read.table("2_hybridization/central_andes/v5/phylogeny/phyAll/phyAll_species_tree_popmap.txt"); names(species_popmap)<- c("Sequence_ID", "abbreviation")
sample_df <- merge(merge(specimen_popmap,species_popmap, by="Sequence_ID"), group_species, by="abbreviation")
sample_df$tip.label <- paste0(sample_df$Sequence_ID,"-", sample_df$species)
sample_df <- sample_df[match(specimen_tree$tip.label,sample_df$index ),]
sample_df$index == specimen_tree$tip.label

specimen_tree$tip.label <- sample_df$tip.label

#write extended nexus tree for figtree with respective color species
write.figtree.nexus(tree=specimen_tree,
    tip_labels= specimen_tree$tip.label,
    colors= sample_df$color,
    outfile = paste0(fpath,"ML_specimen_tree.enex") )


.....hereDOWN
##similar procedure for species trees (easier)
species_tree_svd <-  read.tree(paste0(fpath,"SVDQ/","svd_booster_species_tree.nw" ))
svd_colors <-group_species$color[match(species_tree_svd$tip.label , group_species$abbreviation)]
svd_species <-group_species$species[match(species_tree_svd$tip.label , group_species$abbreviation)]
species_tree_svd$tip.label == group_species$abbreviation[match(species_tree_svd$tip.label , group_species$abbreviation)]
species_tree_svd$tip.label <- svd_species
write.figtree.nexus(tree=species_tree_svd,
    tip_labels= species_tree_svd$tip.label,
    colors= svd_colors,
    outfile = paste0(fpath,"SVD_species_tree.enex") )

##
species_tree_rax <- read.tree(paste0(fpath,"WCAP10X_species_tree_booster.nw"))
rax_colors <-group_species$color[match(species_tree_rax$tip.label , group_species$abbreviation)]
rax_species <-group_species$species[match(species_tree_rax$tip.label , group_species$abbreviation)]
species_tree_rax$tip.label == group_species$abbreviation[match(species_tree_rax$tip.label , group_species$abbreviation)]
species_tree_rax$tip.label <- rax_species
write.figtree.nexus(tree=species_tree_rax,
    tip_labels= species_tree_rax$tip.label,
    colors= rax_colors,
    outfile = paste0(fpath,"rax_species_tree.enex") )


#do this for species trees

#export labeled rooted trees for use in Dsuite and maybe admixtools
#as inn the phylonetworks ill kee w. trichosperma as the outgroup
outgroup <- c("trichosperma","boliviensis", "tinctoria", "mauritiana")
#root trees
species_tree_rax <- root(species_tree_rax, outgroup)
species_tree_svd <- root(species_tree_svd, outgroup)
# drop outgroups except one
species_tree_rax<-drop.tip(species_tree_rax, outgroup[2:4])
species_tree_svd<-drop.tip(species_tree_svd, outgroup[2:4])
#ladderize trees for visualization
species_tree_rax<- ladderize(species_tree_rax, right = FALSE)
species_tree_svd<- ladderize(species_tree_svd, right = FALSE)
plot(species_tree_svd)
plot(species_tree_rax)
#lets label our specimen tree first
writeClipboard(write.tree(species_tree_rax))
writeClipboard(write.tree(species_tree_svd))
