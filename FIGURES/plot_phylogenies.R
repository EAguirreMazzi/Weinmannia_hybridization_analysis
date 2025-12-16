

rm(list = ls())
library(ape)
library(TreeDist)

NGSAdmixture_version<- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
path_to_final_trees<-"2_hybridization/central_andes/v6/phylogenomics/final_topologies/"


# read and prepare tree-like phylogenies to compare
path_to_topologies<- c(
  raxml = "2_hybridization/central_andes/v6/phylogenomics/RAxML/filt_10X/species_tree/RAxML_bestTree.species_tree_booster_rooted.nw",
  svdq = "2_hybridization/central_andes/v6/phylogenomics/SVDQ/filt_10X/RAxML_result.svd_boot_ML_BL_booster",
  snaq_h2 = "2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/2alleles/SNaQ_h2_major_tree_bestnet.nw",
  phylonet_h3 ="2_hybridization/central_andes/v6/phylogenomics/PhyloNet/phylonet_bestnet_levelk_h3.majortree",
  admixtools_h5="2_hybridization/central_andes/v6/admixtools/automated_graph_as_newick/admixtools_levelk_5.majortree"
)


#Check if they have BS ans BL
trees<-lapply(path_to_topologies, FUN=read.tree)
lapply(trees,function(x){x$node.label<-NULL})
lapply(trees,function(x){x$edge.length })
#to better compare topologies drop outgroups except one
trees<-drop.tip.multiPhylo(trees, c("tinctoria", "mauritiana"))
#rroot raxml and svdq tree
#trees$raxml$tip.label <- group_species$species[match(trees$raxml$tip.label,group_species$abbreviation)]
trees<-root.multiPhylo(trees, c( "trichosperma"), resolve.root=TRUE)
is.rooted(trees)
#root those unrooted
trees<-lapply(trees,function(x){ladderize(x,right = FALSE)})
#visualize

#for visualization add edge lengths to svdq
trees$svdq$edge.length<-rep(1, length(trees$svdq$edge.length))
trees$snaq_h2$edge.length<-rep(1, length(trees$snaq_h2$edge.length))
trees$phylonet_h3$edge.length
trees$admixtools_h5$edge.length<-<-rep(1, length(trees$admixtools_h5$edge.length))


library(ggtree)
source("2_hybridization/central_andes/scripts/FIGURES/compare_topologies.r")


svg(paste0(figures,"compare_topologies.svg"), width = 14, height = 14)
ggpubr::ggarrange(plotlist = tree_p, ncol = 3, nrow = 2, labels = LETTERS[1:5])  
dev.off()

svg(paste0(figures,"compare_topologies_legend.svg"), width = 14, height = 14)
plot(get_legend(legend))
dev.off()

common_splits_df
for(tree in seq_along(trees)){write.tree(trees[[tree]], file=paste0(path_to_final_trees, names(trees)[tree],".nw"))}




#complete missing bootstrap supports (arisen in R because root)
#RoundBS values
library(TreeDist)




svg(paste0(figures, "SNaQMA_vs_SNaQMI_treedist.svg"), height = 7, width = 7)



VisualizeMatching(RobinsonFouldsMatching,trees$snaqma, trees$snaqmi,show.node.label = FALSE)
VisualizeMatching(RobinsonFouldsMatching,trees$snaqma, trees$raxml,show.node.label = FALSE)
VisualizeMatching(RobinsonFouldsMatching,trees$snaqma, trees$svdq,show.node.label = FALSE)
VisualizeMatching(RobinsonFouldsMatching,trees$raxml, trees$svdq,show.node.label = FALSE)
VisualizeMatching(RobinsonFouldsMatching,trees$raxml, trees$snaqmi,show.node.label = FALSE)
VisualizeMatching(RobinsonFouldsMatching,trees$svdq, trees$snaqmi,show.node.label = FALSE)





# title(main="SVDQuartets vs. RAxML",
#     sub=paste0("Robinson–Foulds distance=", RobinsonFoulds(ML, SVD)),
#      cex.main = 1,   font.main= 3, col.main= "blue",
#       cex.sub = 1, font.sub = 3, col.sub = "red", outer=F)
dev.off()

TreeDist::SplitwiseInfo(trees)

RF<-as.matrix(RobinsonFoulds(trees))
class(RF)
colnames(RF) <- c("RAxML", "SVDQuartets","SNaQ (h=1) major tree","SNaQ (h=1) minor tree")
rownames(RF) <- c("RAxML", "SVDQuartets","SNaQ (h=1) major tree","SNaQ (h=1) minor tree")
plot(hclust(as.dist(RF)), main= "Topological distance between inferred phylogenies", xlab="Tree-like topologies", ylab="Robinson-Fould distances")


VisualizeMatching


matching<-ReportMatching(trees[[1]], trees[[2]])



VisualizeMatching(RobinsonFouldsMatching,trees[[2]], trees[[3]],show.node.label = FALSE)


#
common_splits



library(ggtree)

ggt<-ggtree(trees$raxml)

data.frame(ggt$data)

figures<- "2_hybridization/central_andes/v5/FIGURES/"
#plot1
svg(paste0(figures, "SVDvsML_treedist.svg"), height = 7, width = 7)
VisualizeMatching(RobinsonFouldsMatching, SVD, ML,show.node.label = TRUE)
title(main="SVDQuartets vs. RAxML",
    sub=paste0("Robinson–Foulds distance=", RobinsonFoulds(ML, SVD)),
     cex.main = 1,   font.main= 3, col.main= "blue",
      cex.sub = 1, font.sub = 3, col.sub = "red", outer=F)
dev.off()
#Plot 2
svg(paste0(figures, "SVDvsPhyloNetworks.svg"), height = 7, width = 7)
VisualizeMatching(RobinsonFouldsMatching,SVD, PN,show.node.label = TRUE)
title(main="SVDQuartets vs. PhyloNetworks (major tree h=2)",
    sub=paste0("Robinson–Foulds distance=", RobinsonFoulds(SVD, PN)),
         cex.main = 1,   font.main= 3, col.main= "blue",
      cex.sub = 1, font.sub = 3, col.sub = "red", outer=F)
dev.off()

svg(paste0(figures, "MLvsPhyloNetworks.svg"), height = 7, width = 7)
VisualizeMatching(RobinsonFouldsMatching,ML, PN,show.node.label = TRUE,
cex.main = 2,   font.main= 3, col.main= "blue",
      cex.sub = 2, font.sub = 3, col.sub = "red")
title(main="RAxML vs. PhyloNetworks (major tree h=2)",
    sub=paste0("Robinson–Foulds distance=", RobinsonFoulds(ML, PN)),
    cex.main = 1,   font.main= 3, col.main= "blue",
      cex.sub = 1, font.sub = 3, col.sub = "red")
dev.off()


paste0("Robinson–Foulds distance=", RobinsonFoulds(ML, SVD))
RobinsonFoulds(SVD, PN)
RobinsonFoulds(ML, PN)

