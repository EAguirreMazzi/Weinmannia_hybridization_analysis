library(ape)
index<-read.csv("2_hybridization/central_andes/v6/phylogenomics/phylo_v6_sample_index.txt",header = T, sep="\t")
tree<-read.tree("2_hybridization/central_andes/v6/phylogenomics/SVDQ/analysis-tetrad/indiv_12X.tree")




tree$tip.label <- paste(index$Sequence_ID[match(tree$tip.label, index$Sequence_ID)],index$species[match(tree$tip.label, index$Sequence_ID)],sep="_")

#nevemind this tree renders non monophyletic groups :/
