rm(list = ls())
library(ape)
library(ggplot2)
library(ggpubr)
library(reshape2)
library(spaa)
library(permute)
#
source("2_hybridization/central_andes/scripts/common_info.R")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/"
fpath<- paste(wd,"hybridifier/", sep="")
#get test info
MLtree <- read.tree(text=MLtopology)
SVDtree<- read.tree(text=SVDtopology)
#use tree to order heatmaps
tree_to_use<-"SVD" #$c("SVD", "ML")
if(tree_to_use=="SVD"){
    tree<-SVDtree
    } else if(tree_to_use=="ML"){
        tree<-MLtree
}
#
db_spa <- db[db$admix_category == "pure",]
enviro_data<- read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_Environmental_data_30s.csv", header = TRUE)
db_spa$ElevationDisplay<-enviro_data$ElevationDisplay[match(db_spa$Project_ID, enviro_data$Project_ID)]
#NOw lets try computing elevational niche overlap

db_spa$zona[db_spa$ElevationDisplay >=500]="Montano1"
db_spa$zona[db_spa$ElevationDisplay >=1500]="Montano2"
db_spa$zona[db_spa$ElevationDisplay >=2000]="Montano3"
db_spa$zona[db_spa$ElevationDisplay >=2500]="Montano4"
db_spa$zona[db_spa$ElevationDisplay >=3000]="Montano5"
db_spa$zona[db_spa$ElevationDisplay >=3500]="Montano6"

##merge zones (for better results)

db_spa$zona[db_spa$zona %in% c("Montano1", "Montano2")] <- "Low_mountain"
db_spa$zona[db_spa$zona %in% c("Montano3", "Montano4")] <- "Medium_mountain"
db_spa$zona[db_spa$zona %in% c("Montano5", "Montano6")] <- "High_mountain"


community_df<-aggregate(db_spa$Sequence_ID, by=list(species=db_spa$g1, community=db_spa$zona), FUN=length)
community_m<- xtabs(x~community+species ,community_df)
#
niche.overlap.pi<-niche.overlap(community_m, method = "morisita")
hist(niche.overlap.pi)
obs_matrix<-as.matrix(niche.overlap.pi)
#### Monte Carlo test for niche overlap ####
dfN<-community_m; dfN
N.perm<-1000
N<-dim(dfN)[1]
perm_matrices<-vector(mode="list",N.perm)
mean.overlap<-numeric(length=N.perm)
for(i in 1:N.perm) {
  df<-data.frame(matrix(nrow=dim(dfN)[1],ncol=dim(dfN)[2]))
  names(df)<-names(dfN)
  rownames(df)<-rownames(dfN)
  for (sp in 1:dim(dfN)[2]) {
    df[, sp]<-dfN[, sp][shuffle(N)]
  }
  overlap<-niche.overlap(df, method= "morisita")
  mean.overlap[i]<- mean(overlap)
  perm_matrices[[i]]<- overlap
}
## Visualize and test P-value for the observed niche overlap with monte carlo simulated data 
obs_mean<- mean(obs_matrix)
hist(mean.overlap)
rug(obs_mean, lwd = 3, lty=3, ticksize = 1, col = "red")
Nright<-sum(mean.overlap>=obs_mean)
Nleft<-sum(mean.overlap<=obs_mean)
(Pright= Nright/N.perm)
(Pleft = Nleft/N.perm)

# Convert the list of matrices into a 3D array: (12 x 12 x 1000)
perm_matrices<-lapply(perm_matrices, as.matrix)
right_logical<- lapply(perm_matrices, function(x){x >= obs_matrix})
left_logical<- lapply(perm_matrices, function(x){x <= obs_matrix})
Nright <- obs_matrix; Nright[,] <- 0
Nleft <- obs_matrix; Nleft[,] <- 0
for(i in 1:N.perm){
    Nright <- Nright + right_logical[[i]]
    Nleft <- Nleft + left_logical[[i]]
}
Pright<- Nright/1000
Pleft<-Nleft/1000

sum(Pright<=0.05)
sum(Pleft<=0.05)
Pvalue <- Pright
Pvalue[which(Pleft < Pright)]<- Pleft[which(Pleft < Pright)]
#order matrix and format
df_elevtion_overlap <- melt(obs_matrix, value.name = "Elevation_overlap"); names(df_elevtion_overlap)[1:2]<-c("source0","source1") # this is for analysis
#lets make one for plots
obs_matrix_hm <- obs_matrix[tree$tip.label[-1],tree$tip.label[-1]];obs_matrix_hm[lower.tri(obs_matrix_hm)] <- NA; diag(obs_matrix_hm)<-NA
Pvalue_hm<- Pvalue[tree$tip.label[-1],tree$tip.label[-1]]; Pvalue_hm[lower.tri(Pvalue_hm)]<-NA;diag(Pvalue_hm)<-NA
elevation_overlap_hm<-merge(melt(obs_matrix_hm, value.name = "Elevation_overlap"),melt(Pvalue_hm, value.name = "p_value"), by=c("Var1", "Var2"))
elevation_overlap_hm$significance_code <- ifelse(elevation_overlap_hm$p_val <=0.05, "*", "");names(elevation_overlap_hm)[1:2]<- c("source0","source1")
#
elevation_overlap_plot <- ggplot(data=elevation_overlap_hm,
 aes(x=source0, y=source1, fill=Elevation_overlap))+
 geom_tile()+
 geom_text(aes(label = significance_code ), nudge_y = 0.2, size=5, color="red")+
 geom_text(aes(label = round(Elevation_overlap,3)),size=2)+
 scale_fill_distiller(palette = "Spectral", direction=-1,na.value = "white")+
 scale_x_discrete(position = "top") +
 labs(fill="Elevation Overlap (Morisita index)")+
 theme_minimal()+
 theme(panel.grid = element_blank(),
       legend.position = c(0.8,0.2),
       legend.text = element_text(size=5),   # Reduce legend text size
       legend.title = element_text(size=5),  # Reduce legend title size
       legend.key.size = unit(0.5, "cm"),    # Reduce legend key size (scale)
       axis.title = element_blank(), 
       axis.text.x = element_text(angle=90, vjust = 0.5))
elevation_overlap_plot
