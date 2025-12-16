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


list.files(paste0(fpath, "automated_level1/"))
#load automated search graphs 


load(file = paste0(fpath, "automated_level1/best_admixtools_nets_BSfit.RData"))
load(paste0(fpath, "Phylogenies_as_graph.RData"))
best_inferred_networks$method <- paste0("admixtools_",
  ifelse(best_inferred_networks$is_level1_network,"level1","levelk"),"_h", best_inferred_networks$maxadmix)
all_graphs <- rbind(best_inferred_networks[names(phylo_as_AG)], phylo_as_AG)

all_graphs$numadmix <- sapply(all_graphs$graph, numadmix)


#Pairwise comparision with all graphsCompare fits with best graph
compare_all_fits<- list()
pairs<- t(combn(1:21, 2))

for(i in 1:nrow(pairs)){
   g1i<- pairs[i,1]
   g2i<- pairs[i,2]
   compare_all_fits[[i]]<- c(fit1=all_graphs$method[g1i],fit2=all_graphs$method[g2i],
        numadmix1=all_graphs$numadmix[g1i], numadmix2=all_graphs$numadmix[g2i],
     unlist(compare_fits(all_graphs$score_qpgraph_bs[[g1i]],all_graphs$score_qpgraph_bs[[g2i]])))
}
compare_all_fits<-do.call(rbind,compare_all_fits)
compare_all_fits<- data.frame(compare_all_fits)
compare_all_fits<-cbind.data.frame(compare_all_fits[,1:2],data.frame(apply(compare_all_fits[,-1:-2],2, as.numeric)))


#plot fits and fit differences
scores <- do.call(cbind.data.frame,all_graphs$score_qpgraph_bs);names(scores) <- all_graphs$method
long_scores<- reshape2::melt(scores);names(long_scores)<- c("method", "bootstrap_fit")
bootstrap_fits<- merge(long_scores, all_graphs[,c("method","numadmix","score_qpgraph","is_level1_network")], by="method")
bootstrap_fits$method<- factor(bootstrap_fits$method, levels=all_graphs$method[order(sapply(all_graphs$score_qpgraph_bs, median))])
bootstrap_fits$topology <- ifelse(bootstrap_fits$numadmix == 0 , "Bifurcated (Tree)", "Reticulated (Network)")

#
multi_scores <- ggplot(bootstrap_fits)+
 geom_boxplot(aes(x=bootstrap_fit, y=method,fill=topology))+
 geom_text(aes(y=method, x=240,label=numadmix), color="blue")+
 scale_fill_manual(values=RColorBrewer::brewer.pal(3, "Dark2"))+
 labs(fill="Topology")+
 ylab("Method")+xlab("Multi-bootstrap test score")+
 #facet_grid(cols=vars(search_approach), scales="free", space = "free")+
theme_light()+
 #theme_classic()+
 theme(legend.position = "bottom", legend.direction = "vertical")
 #legend.text = element_text(size=20), legend.title = element_text(size=20),
 #axis.title = element_text(size = 20),
 #axis.text.x = element_text(size = 20),
 #strip.text.x = element_text(size = 20))

svg(paste0(fpath, "Bootstrap_scores_boxplots.svg"), width = 14)
multi_scores
dev.off()



#plot statistical differences between plots
tmp <- as.data.frame(compare_all_fits[,c(2,1, 3:dim(compare_all_fits)[2])])
names(tmp)[1:2] <- c("fit1", "fit2") 
tmp$diff <- tmp$diff*-1

compare_all_fits_bothsides<- rbind.data.frame(compare_all_fits, tmp);rm(tmp)


compare_all_fits_bothsides$significance <-
  ifelse(compare_all_fits_bothsides$p_emp<=0.001,  "***",
  ifelse(compare_all_fits_bothsides$p_emp<=0.01,  "**",
  ifelse(compare_all_fits_bothsides$p_emp<=0.05, "*","ns")))



compare_all_fits_bothsides$fit1<- factor(compare_all_fits_bothsides$fit1, levels = levels(bootstrap_fits$method))
compare_all_fits_bothsides$fit2<- factor(compare_all_fits_bothsides$fit2, levels = levels(bootstrap_fits$method))


compare_all_fits_bothsides$diff <- as.numeric(compare_all_fits_bothsides$diff)



pvalues_bootstrap<-ggplot(compare_all_fits_bothsides)+
   geom_tile(aes(x=fit2,y=fit1,fill=diff))+
   geom_text(aes(x=fit2,y=fit1,label=significance), color="red")+
   geom_text(aes(x=10,y=21,label = "ns: not significant\n *:p < .05"), size=4, color= "red")+#; **p < .01; ***p < .001"))
   scale_fill_distiller(palette = "Spectral", direction=1,na.value = "white")+
   labs(fill="Mean difference in\n graph test scores\n(y_axis - x_axis) ")+
   theme_minimal()+
    theme(panel.grid = element_blank(),
        legend.position = "right",
#        legend.text = element_text(size=5),   # Reduce legend text size
 #       legend.title = element_text(size=5),  # Reduce legend title size
  #      legend.key.size = unit(0.5, "cm"),    # Reduce legend key size (scale)
        axis.title = element_blank(), 
        #axis.text.x = element_text(angle=90, vjust = 0.3),
        axis.text.y = element_blank(),
        axis.text.x = element_text(angle=90,vjust = 0.6, size=9.5))

pvalues_bootstrap




svg(paste0(fpath, "fit_comparision_admixture_graphs.svg"),width = 13, height = 7)
ggarrange(multi_scores,pvalues_bootstrap , ncol = 2, labels = LETTERS[1:2])
dev.off()



#Plot support for level one networks based on SNaQ
snaq_supp <-read.csv("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/phylogenomics/PhyloNetworks/2alleles/all_level1_nets_with_likelihoods.txt", head=T, sep = "\t")
snaq_supp$method <-  gsub("_","_level1_",snaq_supp$method)
snaq_supp$method[grep("svdq",snaq_supp$method)]  <- "svdq_h0"
snaq_supp$method[grep("raxml",snaq_supp$method)] <- "raxml_h0"
snaq_supp$method[grep("snaq",snaq_supp$method)] <- gsub("_level1_","_",snaq_supp$method[grep("snaq",snaq_supp$method)] )
#


snaq_supp0<-merge(snaq_supp, all_graphs[,c("method","numadmix")])

snaq_supp$numadmix <- NA

snaq_supp$numadmix[snaq_supp$method %in% paste0("snaq_h",3:4)] <- 2

snaq_supp<-rbind.data.frame(snaq_supp0,
snaq_supp[snaq_supp$method %in% paste0("snaq_h",3:4),]
)
snaq_supp$topology <-ifelse(snaq_supp$numadmix == 0 , "Bifurcated (Tree)", "Reticulated (Network)")
snaq_supp$method <- factor(snaq_supp$method, levels = snaq_supp$method[order(snaq_supp$Ploglik, decreasing = FALSE)])



snaq_scores <- ggplot(snaq_supp)+
 geom_point(aes(y=Ploglik, x=method,color=topology), size=10)+
 geom_text(aes(x=method, y=Ploglik,label=numadmix), color="blue", size=7)+
 scale_color_manual(values=RColorBrewer::brewer.pal(3, "Dark2"))+
 labs(fill="Topology")+
 xlab("Method")+ylab("Pseudo-Deviance (SNaQ fit)")+
 #facet_grid(cols=vars(search_approach), scales="free", space = "free")+
theme_light()+
 #theme_classic()+
 theme(legend.position = "top",
 axis.text.x = element_text(angle=90))
snaq_scores


svg(paste0(figures, "SNaQ_fits.svg"))
snaq_scores
dev.off()


#Plot best graphs each approach 
#sortgraphs
all_graphs <- all_graphs[order(all_graphs$score_qpgraph),]


graphs_p <- list()
for(i in seq_along(all_graphs$graph)){
graphs_p[[i]] <- plot_graph(all_graphs$edges_qpgraph[[i]],
        highlight_unidentifiable=TRUE,color = FALSE,textsize = 3, 
        title = paste0(all_graphs$method[[i]]," (score=",round(all_graphs$score_qpgraph[[i]],2),")"))
}



pdf(paste0(fpath, "Appendix4_Selected_Admixture_Graphs.pdf"), width = 13, height = 8)
graphs_p
dev.off()





selected_graphs <- c("snaq_h2","phylonet_levelk_h3","admixtools_levelk_h5")
selected_graphs <- all_graphs[match(selected_graphs,all_graphs$method),]
sgraphs_p <- list()
for(i in seq_along(selected_graphs$graph)){
sgraphs_p[[i]] <- plot_graph(selected_graphs$edges_qpgraph[[i]],
        highlight_unidentifiable=FALSE,color = FALSE,textsize = 3, 
        title = paste0(selected_graphs$method[[i]]," (score=",round(selected_graphs$score_qpgraph[[i]],2),")"))
}




svg(paste0(figures, "3selected_topologies_asgraphs.svg"),width = 20, height = 8)
ggarrange(plotlist = sgraphs_p , ncol = 3,nrow = 1, labels = LETTERS[1:3] )
dev.off()

