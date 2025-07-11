
rm(list = ls())
library(ggplot2)
library(reshape2)
source("2_hybridization/central_andes/scripts/source_functions.R")
prefix<-"WCA420"
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v4/STRUCTURE/"
fpath<- paste(wd,prefix,"/", sep = "") 
structure_files<- paste(fpath,"analysis-structure/", sep = "")
kvals<- 1:10
pop<-read.table(paste(fpath,"sample_index.txt", sep = ""))$V1
list_Q<-paste(fpath,"bestreps/STRUCTURE_minInd140_K_",kvals,".Q",sep = "")

#load full db + determinations, merge them
db<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_2bRADsequencedSamples_v0.tsv",sep="\t")
dets<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_determinations_v0.tsv",sep="\t")
db<-db[db$Sequence_ID %in% pop,]
db<-merge(db,dets[,c("Project_ID",paste("det",1:5,"_species", sep=""))], by = "Project_ID")
db$Sequence_ID == pop
db$labels <- paste(db$Sequence_ID,db$det2_species, sep = "/")

labels<-c()
raw_labels<-c()
for(i in 1:length(pop)){
    labels<-c(labels,db$labels[grep(pop[i], db$Sequence_ID)])
    labels<-labels[!duplicated(labels)]
}

#read qmatrices

# PLOT Q MATRICES
#open Q matrix and store them in a list

qmatrix_all<-list()
str_plots<-list()
for(i in 1:length(list_Q)){
    qmatrix<-read.table(list_Q[i])
    rownames(qmatrix) <- labels
    qmatrix[,1]<-NULL
    colnames(qmatrix)<-paste("Gr",1:(dim(qmatrix)[2]),sep = "")
    qmatrix_all[[i]] <- qmatrix
    qmatrix$labels <- labels
    #2. order according to population and plot the ADMIXTURE reults 
    str_plots[[i]] <- plot.qmatrix(qm=qmatrix)
}
plot.qmatrix(qmatrix)

# order according to population and plot the ADMIXTURE reults
#ord<-orderInds(pop = as.vector(pop[,2]), q = q)


pdf(paste(fpath,prefix,"_STRUCTURE.pdf",sep = ""),
    width = 25,height = 10)
str_plots
dev.off()
###############
##CAtegorize individuals based on admixture proportions
source("2_hybridization/central_andes/scripts/source_functions.R")


kmat_list<- list()
for(K in 3:15){
  kmat<-qmatrix_all[[K-1]]
  colnames(kmat)<- paste("group", 1:K, sep = "")
  kmat<-find.hybrids(kmat, colnames(kmat), 0.8)[[1]]
  kmat$Sequence_ID <- pop
  kmat$Kval<- rep(K, length(pop))
  kmat<-merge(db[,c("Sequence_ID", "det2_species","det4_species")],kmat, by="Sequence_ID")
  kmat_list[[K-2]]<- kmat  
}

kmat_list<- do.call(rbind, kmat_list)

write.csv(kmat_list,paste(fpath,"ADMIX_categories_db.csv",sep = ""))

# explore best K and name groups if possible
likelihood<- data.frame(K=kvals,likelihood=likelihood);likelihood$LK<-likelihood$likelihood;likelihood$LK[1]<-0
for(i in 1:nrow(likelihood)){
    if(i == 1)next
        likelihood$LK[i]<- likelihood$likelihood[i]- likelihood$likelihood[i-1]
}
likelihood$deltaK <- abs(likelihood$LK)/sd(likelihood$LK)
ggplot(likelihood)+geom_line(aes(x=K, y=deltaK),col="blue")+geom_point(aes(x=K, y=deltaK))
##
optK<-8
#
selectedK<-kmat_list[kmat_list$Kval==optK,]
taxa_per_group<-list()
for(i in paste("group", 1:optK, sep = "")){
   tmp_g<-selectedK[selectedK$g1 == i,]
   tmp_g$pcat<- ifelse(tmp_g$p1 >= 0.8,"80-100",
                ifelse(tmp_g$p1 >= 0.50,"50-80","25-50"))
#               ifelse(tmp_g$p1 >= 0.25,"25-50", "<25")))
   taxa_per_group[[i]] <-aggregate(tmp_g$Sequence_ID,by=list(tmp_g$det2_species, tmp_g$pcat),FUN=length)    
}
taxa_per_group


