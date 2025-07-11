rm(list = ls())
library(ggplot2)
library(reshape2)
source("2_hybridization/central_andes/scripts/common_info.R")
analysis<-1

#
figures <- "C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/FIGURES/"

prefix<-"WCA470_min80"
dataset<-"minInd235"#c("minInd0","minInd140","minInd210")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/NGSadmix/"
#fpath<- paste(wd,prefix,"/",dataset[analysis],"/", sep = "") 
fpath<- paste(wd,prefix,"/", sep = "") 
kvals<- 1:15
##
pop<-colnames(read.table(paste(wd,prefix,"/",prefix,".BEAGLE.PL", sep = ""), header = T))[-(1:3)]
pop<- pop[seq(1, length(pop), 3)]

#load full db + determinations, merge them
db<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_2bRADsequencedSamples_v0.tsv",sep="\t")
dets<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_determinations_v0.tsv",sep="\t")
specimens <- pop
db<-db[db$Sequence_ID %in% specimens,]

db<-merge(db,dets[,c("Project_ID",paste("det",1:5,"_species", sep=""))], by = "Project_ID")
db$Sequence_ID == specimens
db$labels <- paste(db$det2_species, sep = "/")

rm(labels);labels <- c()
for(i in 1:length(pop)){
    labels<-c(labels,db$labels[grep(pop[i], db$Sequence_ID)])
}

IC<- read.table(paste(fpath,"best_like_allK.txt", sep = ""), header = T)
mean_L <- aggregate(IC$likelihood, by=list(IC$K), FUN=mean)
max_L <- aggregate(IC$likelihood, by=list(IC$K), FUN=max)
sd_L <- aggregate(IC$likelihood, by=list(IC$K), FUN=sd)
#
likelihoods <-as.matrix.data.frame(xtabs(likelihood~rep+K ,data=IC))
#..."mean difference betweensuccessive  likelihood  values  of  K, L′(K) = L(K) − L(K − 1)(Fig. 2B). This
# difference corresponds to the rate of changeof the likelihood function with respect to K, and is notedL′(K).
L1K<- apply(likelihoods, MARGIN=1, function(row){c(0,diff(row))})
# In a third step we plotted the (absolute value of the)difference  between  successive  values  of  L′(K),
# |L′′(K)| =|L′(K + 1) −L′(K)| (Fig. 2C). This corresponds to the secondorder rate of change of L(K) with respect to K. 
L2K<- apply(L1K, MARGIN=2, function(column){c(rev(abs(diff(rev(column)))),0)})
#Finally, weestimated ∆Kas the mean of the absolute values of L′′(K) 
#averaged over 20 runs divided by the standard deviationof L(K),
# ∆K = m(|L′′(K)|)/s[L(K)], which expands to ∆K =m(|L(K + 1) − 2 L(K) + L(K − 1)|)/s[L(K)] ( Fig. 2D). We dividedm(|L′′(K)|) by s[L(K)] because we found a clear and generaltrend toward an increase of the variance of L(K) betweenruns as Kincreased. We found the modal value of thedistribution of ∆Kto be located at the real K
pseudo_DeltaK <- rowMeans(L2K)/sd_L$x
##


# Compute differences between successive models
diffs <- diff(colMeans(likelihoods))
threshold <- 3500 # Define a small threshold for stability
asymptote_index <- which(abs(diffs) < threshold)[1] + 1  # First occurrence




svg(paste0(figures, "FIGURE_S1.svg"), width = 14)
par(mfrow=c(1,2))
plot(IC$K, IC$likelihood, cex=2,xaxt='n', xlab="Number of ancestral Population (K)", ylab= "Likelihood (L)")
points(mean_L$Group.1, mean_L$x,type="b", col="blue", pch=20, cex=2, lty=2)
axis(side = 1, at = seq(1, 15, by =1), labels = TRUE, tcl = -0.2)
plot(2:15, rowMeans(L1K)[2:15], cex=2,xaxt='n',, type="b", xlab="Number of ancestral Population (K)", ylab= "Mean likelihood difference between succesive K [L'(K)]", col="blue", lty=2)
axis(side = 1, at = 2:15, labels = TRUE, tcl = -0.2)
abline(v= asymptote_index, col="red")
dev.off()



# create a table with nformation criterion IC
AIC <- (-2*mean_L$x) + (2*mean_L$Group.1)
BIC <- (-2*mean_L$x) + (4*mean_L$Group.1*log(length(pop)))
K_AIC <- which.max((diff(AIC) / min(diff(AIC))) < 0.2)+1
K_BIC <- which.max((diff(BIC) / min(diff(BIC))) < 0.2)+1

# PLOT Q MATRICES
#first list the best repetition for each K
bestreps<- list()
for(k in 1:15){
    tmp<-IC[IC$K==k,]
    tmp<-tmp[which.max(tmp$likelihood),]
    bestreps[[k]] <- tmp
}
bestreps<- do.call(rbind, bestreps)
list_Q<-paste(fpath,prefix,"_",bestreps$K,"_rep",bestreps$rep,".qopt", sep = "")


bestreps$path <- list_Q

sink(paste0(fpath, "best_reps_list.txt"))
write.table(bestreps, row.names = F, quote = F)
sink()



#open Q matrix and store them in a list
qmatrix_all<-list()
str_plots<-list()

qmatrix_order <- read.table(list_Q[10]); colnames(qmatrix_order)<- paste0("group", 1:10); rownames(qmatrix_order) <- pop
order<-hclust(dist(as.matrix(qmatrix_order)))$order


for(i in 2:length(list_Q)){
    
    
    qmatrix <- read.table(list_Q[i]); colnames(qmatrix)<- paste0("group", 1:i); rownames(qmatrix) <- pop
    
    
    qmatrix <- cbind(Sequence_ID=pop, species=labels, qmatrix)
    qmat_long <- melt(qmatrix, value.name = "probability",variable.name="group")
    qmat_long$Sequence_ID<-  factor(qmat_long$Sequence_ID, levels= qmat_long$Sequence_ID[order]) 

p<-ggplot(qmat_long, aes(fill = group, y = probability, x = Sequence_ID)) +
    geom_bar(position = "fill", stat = "identity") +
    scale_fill_manual(values = paleta) +
    #geom_hline(aes(yintercept = 0.7)) +
    #geom_hline(aes(yintercept = (1 - 0.7))) +
    labs(caption = paste0("Likelihood = ", round(bestreps$likelihood[i])))+
    theme_void() +
    
    theme(axis.text.x = element_blank(),
          axis.text.y = element_blank(),
          axis.title.x = element_blank(),
          axis.title.y = element_blank(),
          legend.position = "none") 
    
    # theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    #       axis.text.y = element_blank(),
    #       axis.title.x = element_text(),
    #       axis.title.y = element_blank(),
    #       legend.position = "none") +
    #geom_text(aes(label = species, y = -0.001), angle = 90, size = 3, hjust = 1, vjust = 0.5) +
    #coord_cartesian(clip = "off")
str_plots[[i-1]]<-p
}
library(ggpubr)

svg(paste0(figures, "Figure_S2_min80.svg"), height= 11, width = 8.5)
ggarrange(plotlist= str_plots, ncol = 1, nrow = 14, labels = paste0("K=",2:15))
dev.off()




# ggplot(data = IC) +
#     # Primary y-axis: pseudo_DeltaK
#     geom_line(aes(x = K, y = pseudo_DeltaK), color = "blue") +
#     # Secondary y-axis: likelihood (scaled for display)
#     geom_line(aes(x = K, y = scales::rescale(likelihood, to = c(0, 1))), color = "red") +
#     geom_vline(xintercept = K_LIK, linetype = "dashed", color = "black") +
#     scale_x_continuous("K", labels = as.character(kvals), breaks = kvals) +
#     scale_y_continuous(
#         name = "Pseudo Delta K (Blue)",
#         sec.axis = sec_axis(
#             trans = ~ scales::rescale_inv(., from = c(0, 1), to = range(IC$likelihood)),
#             name = "Likelihood (Red)"
#         )
#     ) +
#     theme_minimal() +
#     theme(
#         axis.title.y = element_text(color = "blue"),
#         axis.text.y.left = element_text(color = "blue"),
#         axis.title.y.right = element_text(color = "red"),
#         axis.text.y.right = element_text(color = "red")
#     )

pdf(paste(fpath,"NGSAdmix_plots.pdf",sep = ""),
    width = 50,height = 20)
# ggplot(data = IC)+
#     geom_line(aes(x=K, y=AIC))+
#     geom_vline(xintercept = K_AIC)+
#     scale_x_continuous("K", labels = as.character(kvals), breaks = kvals)
# ggplot(data = IC)+
#     geom_line(aes(x=K, y=BIC))+
#     geom_vline(xintercept = K_BIC)+
#     scale_x_continuous("K", labels = as.character(kvals), breaks = kvals)
str_plots
ggplot(data = IC)+
    geom_line(aes(x=K, y=pseudo_DeltaK), color="blue")+
    scale_x_continuous("K", labels = as.character(kvals), breaks = kvals)
ggplot(data = IC)+
    geom_line(aes(x=K, y=likelihood))+
    geom_vline(xintercept = K_LIK)+
    scale_x_continuous("K", labels = as.character(kvals), breaks = kvals)
dev.off()