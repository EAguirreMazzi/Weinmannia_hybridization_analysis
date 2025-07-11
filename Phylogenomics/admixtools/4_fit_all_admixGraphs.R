rm(list = ls())
library(admixtools)
library(tidyr)
library(ggplot2)
library(ggpubr)

#function to read graphs
read.graph<- function(x){read.table(x, header = T) %>% edges_to_igraph()}
#
NGSAdmixture_version <- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
wd     <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath  <- paste0(wd,"admixtools/")
#LOAD GENOTYPE DATA
genotype_data <- paste0(fpath, "All_and_trich")
#
f2_blocks <- f2_from_geno(pref=genotype_data, format = "plink",
  maxmiss = 1, minmaf = 0, maxmaf = 1, blgsize = 100)
pops <- dimnames(f2_blocks)[[1]]

#Load selected graphs
list.files(fpath)
automated_graph_info<-read.table(paste0(fpath,"automated_graph_info.txt"), header = T)
automated_graph_info<-automated_graph_info[automated_graph_info$fit_interpretation == "Best_graph_each_max_admix_based_on_median" & automated_graph_info$max_admix==4,]
fbranch_info<-read.table(paste0(fpath,"fbranch_info.txt"), header = T)[1:2,]
graphs<-c(topologies_graphs,lapply(c(fbranch_info$path,automated_graph_info$file),function(x){qpgraph(f2_blocks,read.graph(x))}))
names(graphs) <- c(names(topologies_graphs), paste0(fbranch_info$topology,"_",fbranch_info$name), "admixtools_auto")

#extract edges and fit using bootstrap approach
edges<- lapply(graphs, function(x){x$edges})
fits<-qpgraph_resample_multi(f2_blocks, edges, nboot = 100)
#make a data frame for graphs
df_graphs <-data.frame(
    graph=names(graphs),
    index= 1:length(graphs),
    search_approach= c("RAxML", "SVDQuartets", "SNaQ (h=1) major tree","SNaQ (h=1) network",
    "SNaQ (h=1) major tree + fbranch hypothesized edge", "RAxML + + fbranch hypothesized edge",
     "Admixtools best graph (numadmix=4)"),
    mean_score = unlist(lapply(fits, function(x){mean(x$score)})),
    median_score = unlist(lapply(fits, function(x){median(x$score)}))
)
scores<-do.call(cbind.data.frame,lapply(fits, function(x){x$score}))
write.csv(scores, file=paste0(fpath, "final_graphs_scores.csv"))
names(scores) <- df_graphs$graph

#rank graphs according to fit
ordered_index<-df_graphs$index[order(df_graphs$mean_score, decreasing = FALSE)]
#order graphs
df_graphs<- df_graphs[ordered_index,]
scores<- scores[,ordered_index]


#Compare fits with best graph
compare_all_fits<- list()
for(i in 1:ncol(scores)){
   compare_all_fits[[i]]<- unlist(compare_fits(scores[,"admixtools_auto"],scores[,i]))
}
compare_all_fits<-do.call(rbind,compare_all_fits)
compare_all_fits<-round(compare_all_fits,3)

df_graphs<-cbind.data.frame(df_graphs,compare_all_fits)

write.table(df_graphs,
file = paste0(fpath, "final_graphs_info.csv"),
row.names = F, quote = F)




#graphs for main paper
admixgraphs_main_graphs <- list()
for(i in seq_along(graphs)){

text_title<- paste0(df_graphs$search_approach[df_graphs$graph==names(graphs)[i]],
        "\nMean score=",round(df_graphs$mean_score[df_graphs$graph==names(graphs)[i]],2))

admixgraphs_main_graphs[[names(graphs)[i]]] <- plot_graph(graphs[[i]]$edge,
        color = FALSE,textsize = 3,hide_weights = FALSE, 
        title = text_title)
}

svg(paste0(fpath, "main_admixture_graphs2.svg"),width = 14, height = 21)
ggarrange(plotlist = admixgraphs_main_graphs , ncol = 2, nrow=4, labels = LETTERS[1:7] )
dev.off()



### THE FOLLOWING COULD BE USEFUL BUT NOT USED THIS TIME>>>>








#lapply(all_graphs, function(x){summarize_numadmix(edges_to_igraph(x$edges))})

##COMPARE FITS FOT THE FBRANCH HYPOTHESIS

#plot fits and fit differences
bootstrap_fits <- reshape2::melt(do.call(cbind,lapply(fits, function(x){ x$score}))); bootstrap_fits$Var1 <- NULL;
names(bootstrap_fits)<- c("graph", "oos_bs_score")
bootstrap_fits<- merge(bootstrap_fits, df_graphs, by="graph")
multi_scores <- ggplot(bootstrap_fits)+
 geom_boxplot(aes(y=oos_bs_score, group=graph,x=as.character(admix_edges), fill=search_approach))+
 scale_fill_manual(values=RColorBrewer::brewer.pal(6, "Dark2"))+
 labs(fill="Graph building method")+
 #geom_vline(xintercept = 5.5, color="red", linetype=2)+
 ylab("Multi-bootstrap test score")+xlab("number of admixture events")+
 theme_classic()+theme(legend.position = "bottom", legend.direction = "vertical")




#plot statistical differences between plots
tmp <- compare_all_fits[,c(2,1, 3:dim(compare_all_fits)[2])]
names(tmp)[1:2] <- c("fit1", "fit2") 
compare_all_fits_bothsides<- rbind.data.frame(compare_all_fits, tmp);rm(tmp)

compare_all_fits_bothsides$significance <- ifelse(compare_all_fits_bothsides$p_emp<=0.05, "*", "")


pvalues_bootstrap<-ggplot(compare_all_fits_bothsides)+
   geom_tile(aes(x=fit1,y=fit2,fill=p_emp))+
   geom_text(aes(x=fit1,y=fit2,label=significance), color="red", size=10,nudge_y = -0.5)+
   scale_fill_distiller(palette = "YlGn", direction=1,na.value = "white")+
   labs(fill="p-value")+
   theme_minimal()+
    theme(panel.grid = element_blank(),
        legend.position = "top",
        legend.text = element_text(size=5),   # Reduce legend text size
        legend.title = element_text(size=5),  # Reduce legend title size
        legend.key.size = unit(0.5, "cm"),    # Reduce legend key size (scale)
        axis.title = element_blank(), 
        axis.text.x = element_text(angle=90, vjust = 0.3),
        axis.text.y = element_text(angle=45, vjust = 0.5))

svg(paste0(fpath, "fit_comparision_admixture_graphs.svg"),width = 8, height = 5)
ggarrange(multi_scores,pvalues_bootstrap , ncol = 2, labels = LETTERS[1:2] )
dev.off()

#Plot graphs
index_fbranch <- df_graphs$index[grep("fbranch",df_graphs$search_approach) ]
index_automated<- df_graphs$index[grep("Automated",df_graphs$search_approach) ]

admixgraphs_automated <- list()
for(i in seq_along(index_automated)){
admixgraphs_automated[[i]] <- plot_graph(all_graphs[[index_automated[i]]]$edge,
        highlight_unidentifiable=TRUE,color = FALSE,textsize = 5,hide_weights = TRUE, 
        title = paste0(df_graphs$graph[index_automated[i]]," (score=",round(df_graphs$score[index_automated[i]],2),")"))
}

admixgraphs_fbranch <- list()
for(i in seq_along(index_fbranch)){
admixgraphs_fbranch[[i]] <- plot_graph(all_graphs[[index_fbranch[i]]]$edge,
        highlight_unidentifiable=TRUE,color = FALSE,textsize = 5,hide_weights = TRUE, 
        title = paste0(df_graphs$graph[index_fbranch[i]]," (score=",round(df_graphs$score[index_fbranch[i]],2),")"))
}


svg(paste0(fpath, "Best_automated_admixture_graphs.svg"),width = 7*2, height = 13*2)
ggarrange(plotlist = admixgraphs_automated , ncol = 2,nrow = 2, labels = LETTERS[1:4] )
dev.off()

svg(paste0(fpath, "Best_fbranch_admixture_graphs.svg"),width = 7*2, height = 13*2)
ggarrange(plotlist = admixgraphs_fbranch , ncol = 2,nrow = 3, labels = LETTERS[1:5] )
dev.off()



