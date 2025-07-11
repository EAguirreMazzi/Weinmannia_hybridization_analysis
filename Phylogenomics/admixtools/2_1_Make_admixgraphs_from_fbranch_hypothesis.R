rm(list = ls())
library(ape)
library(igraph)
library(admixtools)
NGSAdmixture_version<- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
wd     <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath  <- paste0(wd,"admixtools/")
topologies<- c("raxml", "svdq", "snaqma")#, "snaqmi"
outpath<-paste0(fpath, "fbranch_graphs")


read.graph<- function(x){read.table(x, header = T) %>% edges_to_igraph()}


#load hypothetic edges from fbranch analyisis
load("2_hybridization/central_andes/v6/Dsuite/fbranch_edges_for_topologies.RData")
fbranch_edges

#LOAD GENOTYPE DATA
genotype_data <- paste0(fpath, "All_and_trich")
#
f2_blocks <- f2_from_geno(pref=genotype_data, format = "plink",
  maxmiss = 1, minmaf = 0, maxmaf = 1, blgsize = 100)
pops <- dimnames(f2_blocks)[[1]]
#Load assumed topologies make them "networks" with different hypothesis
trees<-lapply(paste0("2_hybridization/central_andes/v6/Dsuite/", topologies, "/tree_figtree.nwk"),read.tree);names(trees)<- topologies
is.rooted.multiPhylo(trees)

for(topology in topologies){
tree<- trees[[topology]]
#rename Outgroup that was renamed for Dsuite
tree$tip.label[tree$tip.label == "Outgroup"] <- "trichosperma"
Nt <- Ntip(tree)
Nn<- tree$Nnode
#read hypothetic edges from fbranch
reticulation<-fbranch_edges[[topology]][, c("P2","P3","label", "branch_label")]
internal_nodes<-unique(tree$edge[,1])[order(unique(tree$edge[,1]))]
all_nodes <- c(tree$tip.label, internal_nodes)
##FROM HERE
edges_to_names<-cbind.data.frame( taxa=all_nodes,edge=seq_along(all_nodes))
tree_edges<-data.frame(tree$edge)
tree_edges$X2<-edges_to_names$taxa[match(tree_edges$X2, edges_to_names$edge)]
names(tree_edges)<- c("from","to") 
#in this case from=P3(columns) and to=P2(rows) in the fbranch plot
names(reticulation)[1:2] <- c("to", "from") 
## to define reticulations based on hypothesis from f branch, we will need to create a hybridization node
#subset distint combinations of hypothesis
row.names(reticulation)<- reticulation$label
reticulation$to<- edges_to_names$taxa[match(reticulation$to, edges_to_names$edge)]
reticulation$from<-as.character(reticulation$from)
#make a list of hypothesis combinations
hypothesis_comb<- list()
for(i in seq_along(reticulation$label)){
    a<-combn(row.names(reticulation), i)
    hypothesis_comb <- append(hypothesis_comb, lapply(seq_len(ncol(a)), function(i) a[,i]))
}
#make a list of edges-to-graph including tree-like edges + reticulations
hypothetic_graphs<- list()
for(i in 1:length(hypothesis_comb)){
    #Original admixture edges and tree edges
    reticulation_i<- reticulation[hypothesis_comb[[i]],c("from", "to")]
    edges_df<- tree_edges
    #make admix edges 
    admix_nodes<- list()
     for(row in 1:nrow(reticulation_i)){
     row_i<-reticulation_i[row,]
     admix_node_names<- paste0(rownames(row_i), c("P3_","P2_"), c(row_i[1],row_i[2]))
     admix_nodes_row <-    cbind.data.frame(
        from=admix_node_names,
        to=c(reticulation_i$from[row],reticulation_i$to[row]))
     admix_nodes[[row]] <- rbind.data.frame(admix_nodes_row,cbind.data.frame(from=admix_node_names[1] ,to= admix_node_names[2] ))
    }
    admix_nodes <- data.frame(do.call(rbind,admix_nodes))
#Rename admixture nodes forthose that receive or donate more than once 
multi_admix_sp<-unique(admix_nodes$to[duplicated(admix_nodes$to) | duplicated(admix_nodes$to, fromLast = TRUE)])
admix_nodes_correct<-list()
if(length(multi_admix_sp)>1){
   for(j in multi_admix_sp){
   row_index<- which(admix_nodes$to == j)
   tmp_sp <-admix_nodes[row_index,]
   tmp_sp$to <- c(tmp_sp$from[2:nrow(tmp_sp)],j)
   admix_nodes_correct[[j]] <-  tmp_sp
   }; admix_nodes_correct <- do.call(rbind, admix_nodes_correct)
admix_nodes[admix_nodes$to %in% multi_admix_sp,]<- admix_nodes_correct
}
#Now rename original edge to mathc the admix nodes added and then merge admix nodes
    edges_df$to[which(edges_df$to %in% admix_nodes$to)]<-    admix_nodes$from[match(edges_df$to,admix_nodes$to)[!is.na(match(edges_df$to,admix_nodes$to))]] 
    edges <- rbind(edges_df,admix_nodes)
    fbranch_edges_name<-paste(hypothesis_comb[[i]], collapse = "_")
    #graph<-qpgraph(f2_blocks,graph_from_edgelist(as.matrix(edges)))
    #readr::write_tsv(graph$edges,
    #   file = paste0(outpath,"/",topology,"_",fbranch_edges_name,".tsv"))
    write.table(cbind.data.frame(topology=topology, 
     fbranch_edges=fbranch_edges_name,
     full_path=paste0(outpath,"/",topology,"_",fbranch_edges_name,".tsv")),
     append = TRUE,
     file=paste0(outpath,"/index_all_fbranch_graphs"),quote = F, row.names = F, col.names = F, sep = "\t" )
    }
}

#fit graphs to find the best ones

index<-read.table(paste0(outpath,"/index_all_fbranch_graphs"))
names(index)<- c("topology","name", "path")
graphs<-lapply(index$path, read.graph)
fits <- qpgraph_resample_multi(f2_blocks = f2_blocks ,graphs, nboot = 100)
#SELECT BEST GRAPH AND COMPARE THE REST WITH THIS ONE
bs_scores<-do.call(cbind.data.frame,lapply(fits, function(x){x$score}));colnames(bs_scores)<-paste0(index$topology, ".",index$name)
index$mean_score<-apply(bs_scores, MARGIN = 2, FUN=mean)
index$median_score<-apply(bs_scores, MARGIN = 2, FUN=median)
#order graphs
ranked_index<- order(colMeans(bs_scores), decreasing = FALSE)
bs_scores<-bs_scores[,ranked_index]
index<-index[ranked_index,]

#compare all graphs with the best
compare.fits.with.best<-data.frame(do.call(rbind.data.frame,lapply(bs_scores[,],function(x){t(cbind(compare_fits(bs_scores[,1], x)))})))
for(i in names(compare.fits.with.best)){compare.fits.with.best[,i]<-as.numeric(compare.fits.with.best[,i])}


index<- cbind.data.frame(index, compare.fits.with.best)
#plot these info
scores_boxplot<-reshape2::melt(bs_scores)
scores_boxplot<-cbind.data.frame(scores_boxplot, do.call(rbind,strsplit(as.character(scores_boxplot$variable),"\\.")))
names(scores_boxplot)<- c("graph", "scores", "topology", "edges")
scores_boxplot$graph <- factor(scores_boxplot$graph, levels = names(ranked_graphs))

scores_boxplot$topology[scores_boxplot$topology=="svdq"]<- "SVDQuartets"
scores_boxplot$topology[scores_boxplot$topology=="raxml"]<- "RAxML"
scores_boxplot$topology[scores_boxplot$topology=="snaqma"]<- "SNaQ (h=1) major tree"

library(ggplot2)
boxplot_scores<-ggplot(scores_boxplot)+
   geom_boxplot(aes(x=graph, y=scores, fill=topology))+
   scale_fill_manual(values=RColorBrewer::brewer.pal(3,"Dark2"))+
   labs(fill="Topology used in fbranch")+
   xlab("Admixture graphs based on fbranch patterns")+ ylab("Bootstrap Scores (BS)")+
   theme_classic()+ theme(legend.position = "right", axis.text.x = element_text(angle = 90))

svg(paste0(fpath,"fbranch_fits.svg"))
  boxplot_scores
dev.off()

write.table(index,
 file=paste0(fpath,"fbranch_info.txt"),
 quote = F, row.names = F,col.names = T)

#plot these best graphs one per topology
best_graphs_fbranch<- lapply(index$path[c(2,3,1)], function(x){
    plot_graph(qpgraph(f2_blocks, read.graph(x))$edge, color=FALSE)
}
)


svg(paste0(fpath, "best_fbranch_graphs.svg"), width = 7, height = 21)
ggpubr::ggarrange(plotlist = best_graphs_fbranch,ncol = 1, nrow = 3)
dev.off()


saveRDS(bs_scores, file=paste0(fpath, "fbranch_bootstraped_scores.RDS"))
