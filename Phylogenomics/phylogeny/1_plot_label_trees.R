rm(list = ls())
library(ape)
source("2_hybridization/central_andes/scripts/common_info.R")
source("2_hybridization/central_andes/scripts/Phylogenomics/phylogeny/make_figtree_nexus_with_colors.R")

fpath<-"2_hybridization/central_andes/v6/phylogenomics/RAxML/filt_10X/specimen_tree/"

# 1ST for SVDQ convert nexus trees from .nex to .nw then run booster
# write.tree(read.nexus(paste0(fpath,"SVDQ/","svd_boot.tre" )),file=paste0(fpath,"SVDQ/","svd_boot.nw" ) )
# write.tree(read.nexus(paste0(fpath,"SVDQ/","svd.tre" )),file=paste0(fpath,"SVDQ/","svd.nw" ) )
# $ /home/antares/booster/src/booster -i svd_boot.nw -b svd.nw -o svd_booster_species_tree.nw

specimen_tree <-read.tree("2_hybridization/central_andes/v6/phylogenomics/RAxML/filt_10X/specimen_tree/booster_tree_a.nw")

#prune 2 tips that made bangii and trichosperma, crassifolia not monophyletic (mybe due missing data)
specimen_tree <- drop.tip(specimen_tree, c("W285","W186"))
#round BS values
specimen_tree$node.label <- round(as.numeric(specimen_tree$node.label)*100)
specimen_tree$node.label[1] <- ""
#make vector that include the outgroup
specimen_popmap <- read.csv("2_hybridization/central_andes/v6/phylogenomics/phylo_v6_sample_index.txt", header = T, sep="\t")
specimen_popmap$tiplab <- paste0(specimen_popmap$index,"_", specimen_popmap$species)
index_species_tree<- match(specimen_tree$tip.label, specimen_popmap$index)
specimen_tree$tip.label<-specimen_popmap$tiplab[index_species_tree]
specimen_tree_color<- specimen_popmap$color[index_species_tree]

#write extended nexus tree for figtree with respective color species
write.figtree.nexus(tree=specimen_tree,
    tip_labels= specimen_tree$tip.label,
    colors= specimen_tree_color,
    outfile = paste0(fpath,"ML_specimen_parsimony_tree_a_pruned.enex") )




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
