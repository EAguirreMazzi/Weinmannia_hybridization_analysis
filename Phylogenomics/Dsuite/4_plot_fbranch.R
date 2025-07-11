rm(list = ls())
library(ggplot2)
library(ggpubr)#if using 
library(VennDiagram)
library(ape)
library(ggtree)

#
NGSAdmixture_version<- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
wd     <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath  <- paste0(wd,"Dsuite/")
topologies<- c("raxml", "svdq", "snaqma", "snaqmi")

list.files(paste0(fpath, topologies[1]))

#
fbranchs<- list()
fbranchs_z <- list()
trees<-list()
p_l<-list()
p_data_l<-list()


for(topology in topologies){
    fbranchs[[topology]] <- read.table(paste0(fpath,topology,"/",topology,"_Fbranch.txt"), header = T)
    fbranchs_z[[topology]] <- read.table(paste0(fpath,topology,"/",topology,"_Fbranch_zscores.txt"), header = T, skip = nrow(fbranchs[[topology]])+1)
    trees[[topology]] <- read.tree(paste0(fpath,topology,"/tree_figtree.nwk"))
    p_l[[topology]] <- ggtree(trees[[topology]], ladderize=TRUE,branch.length="none",size=1.5) + geom_tiplab(size=8)
    p_data_l[[topology]] <- data.frame(p_l[[topology]]$data)
}



fbranch_edges<-list()
p_fbranch_tree<-list()

for(topology in topologies){ ##For this analysis will not use the snaqmi because is a topology that is supported by  minority of the data, discordance with snaqma might
p<- p_l[[topology]]
p_data<- p_data_l[[topology]]
fbranch_vals <- fbranchs[[topology]]
zscore_vals  <- fbranchs_z[[topology]] 
tree<- trees[[topology]]
test_group<-Ntip(tree)-1;
i_fb<-i_fb #last colum index in fbranch table
##Make edges automatically based on fbranch with all edges automatic
donor_P3_population <- colnames(fbranch_vals)[4:i_fb]
recipient_P2_descendants <- fbranch_vals$branch_descendants
recipient_P2_node <- unlist(lapply(strsplit(recipient_P2_descendants,","), function(x){if(length(x) > 1) {getMRCA(tree, x)} else x}))
tip_nodes<-p_data$node[match(recipient_P2_descendants,p_data$label[p_data$isTip ==TRUE])]

recipient_P2_node <- ifelse(!is.na(tip_nodes), tip_nodes,recipient_P2_node)
#
logical_matrix <- fbranch_vals[, 4:i_fb] > 0 & zscore_vals[, 4:i_fb] >=4
edges_to_plot <- fbranch_vals[, 4:i_fb]  * logical_matrix
edges_to_plot[edges_to_plot==0] <- NA
edges_to_plot$P2 <- recipient_P2_node
#
edges_to_plot_df<-reshape2::melt(edges_to_plot)
edges_to_plot_df<-edges_to_plot_df[!is.na(edges_to_plot_df$value),]
names(edges_to_plot_df)<- c("P2","P3", "fbranch")
edges_to_plot_df$x <- p_data$x[match(edges_to_plot_df$P3, p_data$label)]
edges_to_plot_df$y <- p_data$y[match(edges_to_plot_df$P3, p_data$label)]
edges_to_plot_df$xend <- p_data$x[match(edges_to_plot_df$P2, p_data$node)]
edges_to_plot_df$yend <- p_data$y[match(edges_to_plot_df$P2, p_data$node)]
edges_to_plot_df$branch <- p_data$branch[match(edges_to_plot_df$P2, p_data$node)]
edges_to_plot_df$label <- paste0("H",1:nrow(edges_to_plot_df))
#add branch names
nodes_in_original_df<-unlist(lapply(strsplit(fbranch_vals$branch_descendants,","), function(x){if(length(x)>1){getMRCA(tree,x)} else {p_data$node[match(x,p_data$label)]}}))
edges_to_plot_df$branch_label<- fbranch_vals$branch[match(edges_to_plot_df$P2, nodes_in_original_df)]
fbranch_edges[[topology]]<-edges_to_plot_df

position <-position_jitter(width = 0.5, height = 0, seed = 1502)
p_fbranch_tree[[topology]]<-ggtree(tree, ladderize=TRUE,branch.length="none",color="darkgray",size=1.5) +
geom_tiplab(size=10)+
xlim(c(0,10))+
geom_curve(data= edges_to_plot_df, 
    aes(x = x-0.5, xend = xend-0.5, y = y, yend = yend, color=fbranch),
    linewidth=1, curvature=-0.3, alpha=0.6,ncp=15, 
    arrow= arrow(ends="last",length = unit(0.15,"inches")), position = position)+
geom_text(data = edges_to_plot_df,
    aes( x = xend,  y = yend, label = branch_label),
    size = 5, color = "blue") +
geom_text(data = edges_to_plot_df,
    aes( x = x,  y = y, label = label),
    size = 5, color = "black") +
scale_color_gradientn(colors=c("#f0a5a5","red","#510303"))+
theme(legend.position = "bottom",
    plot.margin = margin(0, 3, 0, 1, "cm") # Adjust margins (top, right, bottom, left))
    )  +
  coord_cartesian(clip = "off") 
}

svg(paste0(fpath, "All_topologies_fbranch_hypothetic_edges.svg"), width = 14, height = 14)
ggarrange(plotlist = p_fbranch_tree)
dev.off()


svg(paste0(fpath, "FINAL_fbranch_plot.svg"), width = 7, height = 25, )
ggarrange(p_fbranch_tree$raxml,p_fbranch_tree$svdq,p_fbranch_tree$snaqma, ncol=1, legend = "none",labels = LETTERS[c(2,4,6)])
dev.off()
save(fbranch_edges, file = paste0(fpath,"fbranch_edges_for_topologies.RData"))


