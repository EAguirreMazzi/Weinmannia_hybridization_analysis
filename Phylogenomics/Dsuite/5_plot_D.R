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
topologies<- c("raxml", "svdq", "snaqma")

#read Dmin BBAA and tree files for each topology
D_Dmin<-list()
D_BBAA<- list()
D_tree<-list()

list.files(paste0(fpath,topologies[1]))
i<-1
for(i in seq_along(topologies)){
  topology<- topologies[i]
  D_BBAA[[topology]] <- read.table(paste0(fpath,topology, "/_",topology,"_BBAA.txt"),as.is=T,header=T)
  D_tree[[topology]] <- read.table(paste0(fpath,topology, "/_",topology,"_tree.txt"),as.is=T,header=T)
  D_Dmin[[topology]] <- read.table(paste0(fpath,topology, "/_",topology,"_Dmin.txt"),as.is=T,header=T)
  #insert a column with adjusted p-value
  D_BBAA[[topology]]$p.value_BHadj <- p.adjust(D_BBAA[[topology]]$p.value, method = "BH")
  D_tree[[topology]]$p.value_BHadj <- p.adjust(D_tree[[topology]]$p.value, method = "BH")
  D_Dmin[[topology]]$p.value_BHadj <- p.adjust(D_Dmin[[topology]]$p.value, method = "BH")
}
plot_dstats <- function(D){
#extrac significant values
D$significance <- ifelse(D$p.value_BHadj < 0.01,"p.value < 0.01","p.value > 0.01")
#add trio label ("topology")
D$arrangment <- paste0("(",D$P1,", ",D$P2,"), ", D$P3,")")
#order df
D<- D[order(D$Dstatistic),]
D$arrangment <- factor(D$arrangment, levels=D$arrangment[order(D$Dstatistic)])
coltext <- ifelse(D$significance == "p.value < 0.01", "tomato","darkgrey")

D_plot <- ggplot(data=D,
    aes(y=arrangment, x=Dstatistic,color=significance))+
    geom_point(size=2)+
    #geom_hline(yintercept = log(0.01)*-1)+
    scale_color_manual(values=c("tomato","grey"))+
    #labs(fill=fixeff_to_plot$name[i])+
    ylab("Arrangement ((P1,P2),P3)")+
    theme_classic()+
    theme(axis.text.y = ggtext::element_markdown(color = coltext))
    return(D_plot)
}

library(ggtext)
#explore results for snaqma

svg(paste0(fpath, "dmin_snaqma.svg"), height = 13, width = 16)
ggarrange(plot_dstats(D_tree$snaqma),plot_dstats(D_Dmin$snaqma),ncol=2, common.legend = T,legend = "bottom")
dev.off()





#idea for legend:Fig. 3 D statistics with two SEs for the whole genome and fit to the classical phylogeny of these taxa.
#On the basis of transversions with transitions removed. The green dot is for D not significantly different from zero, and red dotted lines mark the size of deviation of significant values. The dashed vertical line represents no introgression, a D = 0. For each test, the four taxa are arranged in a tree (((H1, H2)H3)H4), where H4 is the Arctic cod as the outgroup and every other taxon is rotated into the position of potential introgressor (H3, second from the right), as well as into the positions of potential recipients of introgression (H1 and H2, the two leftmost taxa of each line). A positive D implies that H2 is closer to the potential introgressor (H3) than H1 is. The opposite is true for a negative D. The figure was made with admixturegraph (58).