rm(list = ls())
library(ggplot2)
library(ggpubr)#if using 
library(VennDiagram)
library(ape)
#
NGSAdmixture_version<- "min80"
source("2_hybridization/central_andes/scripts/common_info.R")
wd     <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v6/"
fpath  <- paste0(wd,"Dsuite/")
topologies<- c("raxml", "svdq", "snaqma", "snaqmi")
#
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
}

#adjust p values using the BH following https://github.com/millanek/tutorials/tree/master/analysis_of_introgression_with_snp_data
#should do fo BBAA and Dmin but we are not using these here
for(i in seq_along(topologies)){
  topology<- topologies[i]
  D_tree[[topology]]$p.value <- p.adjust(D_tree[[topology]]$p.value,method="bonferroni")
  #D_tree[[topology]]$f4.ratio[D_tree[[topology]]$p.value > 0.01] <- 0
  D_tree[[topology]]$f4.ratio[D_tree[[topology]]$Z.score < 4] <- 0
  ##export D_tree with adjusted p_values en f4 ratios set to 0 when p>0.01
  names(D_tree[[topology]])<-gsub("\\.","-",names(D_tree[[topology]]))
  
  sink(paste0(fpath,topology, "/adjusted_",topology,"_tree.txt"))
  write.table(D_tree[[topology]],row.names = FALSE, col.names = TRUE, quote = F,sep="\t")
  sink()
}
##THAT'S IT! for now









#make a venn diagram to see congruency in arrangements between tree Dmin and BBAA
D_BBAA$P123 <- paste0("(",D_BBAA$P1,",",D_BBAA$P2,")","(",D_BBAA$P3,")")
D_Dmin$P123 <- paste0("(",D_Dmin$P1,",",D_Dmin$P2,")","(",D_Dmin$P3,")")
D_tree$P123 <- paste0("(",D_tree$P1,",",D_tree$P2,")","(",D_tree$P3,")")
venn.plot<-draw.triple.venn(length(D_BBAA$P123),length(D_Dmin$P123),length(D_tree$P123),
                 length(which(D_BBAA$P123 == D_Dmin$P123)),
                 length(which(D_tree$P123 == D_Dmin$P123)),
                 length(which(D_tree$P123 == D_BBAA$P123)),
                 length(which(D_tree$P123 == D_BBAA$P123 & D_Dmin$P123 == D_BBAA$P123 & D_Dmin$P123 == D_tree$P123)),
                 category = c("BBAA", "Dmin", "tree"), lty = "blank",
                 fill = RColorBrewer::brewer.pal(3,"Set3"))
svg(paste0(fpath,topology,"/3venn_plot.svg"))
grid.draw(venn.plot)
dev.off()
#D_tree$significance <- ifelse(D_tree$adjusted_p.value <= 0.05, "p<0.05", "p>0.05")
D_tree$topology <- rep(topology, nrow(D_tree))
D_tree_topologies[[topology]]<- D_tree

#lets compare common trios between two topologies


##IGNORE FROM HERE WAS EXPERIMENTAL DID NOT MADE IT TO THE PAPER

common_trios_index <- which(D_tree_topologies$MLtopology$P123==D_tree_topologies$SVDtopology$P123)
venn.plot<-draw.pairwise.venn(
  nrow(D_tree_topologies$MLtopology), nrow(D_tree_topologies$SVDtopology),
  length(common_trios_index),
  category= topologies, tty="blank",fill = RColorBrewer::brewer.pal(3,"Set3")[2:3])
svg(paste0(figures, "venn_commontrios_topologies.svg"))
grid.draw(venn.plot)
dev.off()









#now lets keep only those trios for plotting ad so on,
D_trees_valid<-lapply(D_tree_topologies, function(x){x[common_trios_index,]} )
D_trees_valid$MLtopology$P123 == D_trees_valid$SVDtopology$P123 #just to make sure
D_trees_valid$MLtopology$Dstatistic == D_trees_valid$SVDtopology$Dstatistic

cons_D_tree<- D_trees_valid$MLtopology[,1:3]
variables<-c("Dstatistic","Z.score","adjusted_p.value","f4.ratio","BBAA","ABBA", "BABA")
for(i in nrow(cons_D_tree)){
  for(variable in variables){
    cons_D_tree[,variable]<-unlist(ifelse(D_trees_valid$MLtopology[,variable] < D_trees_valid$SVDtopology[,variable],
       D_trees_valid$MLtopology[i,variable], D_trees_valid$SVDtopology[i,variables]))
  }
}
hist(round(D_trees_valid$MLtopology$f4.ratio - D_trees_valid$SVDtopology$f4.ratio,3))





#PICK one of the 2 option below:
D<-ggplot(D_tree)+
geom_point(aes(x=P123, y=Dstatistic))+#, color=significance))+
theme_classic()+
xlab("Trios")+
theme(axis.text.x = element_text(angle = 90, size = 7))
f4<-ggplot(D_tree)+
geom_point(aes(x=P123, y=f4.ratio, color=significance))+
theme_classic()+
xlab("Trios")+
theme(axis.text.x = element_text(angle = 90, size = 7, color=ifelse(D_tree$adjusted_p.value <= 0.05, "black", "grey")))
svg(paste0(fpath,topology"/Dstatistic_BBAA.svg"), width = 16)
ggarrange(D,f4)
dev.off()


# Ensure P123 is a factor
# Define colors for points and text labels based on p-value
sig_colors <- ifelse(D_tree$adjusted_p.value <= 0.05, "black", "grey")

# Plot using numeric factor levels
plot(D_tree$f4.ratio, 
     col = sig_colors, 
     pch = 16, 
     xaxt = "n",  # Hide default x-axis
     xlab = "", 
     ylab = "f4 ratio",
     main = "F4 ratios")
# Add categorical x-axis labels
axis(side=1,at=1:nrow(D_tree),labels = D_BBAA$P123,
las = 2,  # Rotate labels
cex = 0.5)
mtext(text = D_tree$P123, side = 1, 
      at = 1:nrow(D_tree), col = sig_colors, 
      las = 2,  # Rotate labels
      cex = 0.5)  # Adjust text size if needed

##


sum(D_tree$p.value<=0.05)
