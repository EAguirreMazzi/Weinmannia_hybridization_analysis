rm(list = ls())
library(ggplot2)
library(reshape2)
source("2_hybridization/central_andes/scripts/source_functions.R")
analysis<-3
#
prefix<-"WCA420"
dataset<-c("minInd0","minInd140","minInd210")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v4/ADMIXTURE/"
fpath<- paste(wd,prefix,"/",dataset[analysis],"/", sep = "") 
kvals<- 1:15
#
pop<-read.table(paste(fpath,prefix,".nosex", sep = ""))$V1
list_Q<-paste(fpath,prefix,".",kvals,".Q", sep = "")
list_log<-paste(fpath,"log",kvals,".out", sep="")

#load full db + determinations, merge them
db<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_2bRADsequencedSamples_v0.tsv",sep="\t")
dets<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_determinations_v0.tsv",sep="\t")
db<-db[db$Sequence_ID %in% pop,]
db<-merge(db,dets[,c("Project_ID",paste("det",1:5,"_species", sep=""))], by = "Project_ID")
db$Sequence_ID == pop
db$labels <- paste(db$Sequence_ID,db$det2_species, sep = "/")
labels<-c()
for(i in 1:length(pop)){
    labels<-c(labels,db$labels[grep(pop[i], db$Sequence_ID)])
    labels<-labels[!duplicated(labels)]
}
#extract likelihood values from log files
likelihood<-c()
for(i in 1:length(kvals)){
    txt<-readLines(list_log[[i]])
    best_like<-txt[grep("^Loglikelihood:", txt)]
    # Extract the best likelihood value using regular expression
    best_like <- as.numeric(sub(".*Loglikelihood: ([-0-9.]+).*", "\\1", best_like))
    likelihood<-append(likelihood, best_like)

}

# create a table with nformation criterion IC
IC<-data.frame(analisis=rep(prefix, length(kvals)),K=kvals, N=length(pop))
IC$loglikelihood <- likelihood 
IC$AIC <- (-2*IC$loglikelihood) + (2*IC$K)
IC$BIC <- (-2*IC$loglikelihood) + (2*IC$K*log(IC$N))

# library(inflection)
# K_BIC <- IC$K[which(abs(bede(IC$BIC,IC$K, 1)$iplast - IC$BIC) == min(abs(bede(IC$BIC,IC$K, 1)$iplast - IC$BIC)))]
# K_AIC <- IC$K[which(abs(bede(IC$AIC,IC$K, 1)$iplast - IC$AIC) == min(abs(bede(IC$AIC,IC$K, 1)$iplast - IC$AIC)))]
# K_LIK <- IC$K[which(abs(bede(IC$loglikelihood,IC$K, 1)$iplast - IC$loglikelihood) == min(abs(bede(IC$loglikelihood,IC$K, 1)$iplast - IC$loglikelihood)))]

K_LIK <- which.max((diff(IC$loglikelihood) / max(diff(IC$loglikelihood))) < 0.2)+1
K_AIC <- which.max((diff(IC$AIC) / min(diff(IC$AIC))) < 0.2)+1
K_BIC <- which.max((diff(IC$BIC) / min(diff(IC$BIC))) < 0.2)+1


# PLOT Q MATRICES
#open Q matrix and store them in a list
qmatrix_all<-list()
str_plots<-list()
for(i in 1:length(list_Q)){
    qmatrix<-read.qmatrix(list_Q[i], labels)
    write.table(read.qmatrix(list_Q[i], NULL), file = paste("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v4/compare_admixture/ADMIXTURE_",dataset[analysis],"_K_",kvals[i],".Q", sep = ""), row.names= pop, col.names = FALSE)

    qmatrix_all[[i]] <- qmatrix
    qmatrix$labels <- row.names(qmatrix)
     #2. order according to population and plot the ADMIXTURE reults 
    str_plots[[i]] <- plot.qmatrix(qm=qmatrix)
}
plot.qmatrix(qmatrix)

# order according to population and plot the ADMIXTURE reults
#ord<-orderInds(pop = as.vector(pop[,2]), q = q)


pdf(paste(fpath,prefix,"_ADMIXTURE.pdf",sep = ""),
    width = 25,height = 10)
ggplot(data = IC)+
    geom_line(aes(x=K, y=loglikelihood))+
    geom_vline(xintercept = K_LIK)+
    scale_x_continuous("K", labels = as.character(kvals), breaks = kvals)
ggplot(data = IC)+
    geom_line(aes(x=K, y=AIC))+
    geom_vline(xintercept = K_AIC)+
    scale_x_continuous("K", labels = as.character(kvals), breaks = kvals)
ggplot(data = IC)+
    geom_line(aes(x=K, y=BIC))+
    geom_vline(xintercept = K_BIC)+
    scale_x_continuous("K", labels = as.character(kvals), breaks = kvals)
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
