rm(list = ls())
library(ggplot2)
library(reshape2)
source("2_hybridization/central_andes/scripts/source_functions.R")

prefix<-"WCA420"
wd <-"/mnt/c/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v4/STRUCTURE/"
fpath<- paste(wd,prefix,"/", sep = "") 

structure_files<- paste(fpath,"analysis-structure/", sep = "")

kvals<- 1:10
#
#FIRST RUN HARVESTER with all reps
#$ /home/antares/structureHarvester/structureHarvester.py --dir analysis-structure --out harvester1 --evanno
#READ evano and summary table from harvester raw
all_reps_stats <- read.strHarvester(paste(fpath,"harvester1/", sep = ""))
evanno_stats <- read.strHarvester(paste(fpath,"harvester1/", sep = ""), evanno = TRUE)
bad_reps<- c()

for(i in 1:max(all_reps_stats$K)){
    k_data <- all_reps_stats[all_reps_stats$K == i,]
    bad_reps<- c(bad_reps,k_data$File_name[k_data$Variance_of_Ln_likelihood >= quantile(k_data$Variance_of_Ln_likelihood, probs=0.8)])
}
system(paste("mkdir ", structure_files, "badreps/", sep=""))
lapply(paste("mv ", structure_files,bad_reps," ", structure_files, "badreps/",sep = ""), system)
system(paste("mkdir ", fpath, "harvester2/", sep=""))
system(paste("/home/antares/structureHarvester/structureHarvester.py --dir ",structure_files," --out ", fpath, "harvester2/ --evanno", sep = ""))
all_reps_stats <- read.strHarvester(paste(fpath,"harvester2/", sep = ""))
evanno_stats <- read.strHarvester(paste(fpath,"harvester2/", sep = ""), evanno = TRUE)
ggplot(evanno_stats)+
  geom_line(aes(x=K, y=Delta_K))+  scale_x_continuous("K", labels = as.character(evanno_stats$K), breaks = evanno_stats$K)
#find the best reps
best_reps<- c()
for(i in 1:max(all_reps_stats$K)){
    k_data <- all_reps_stats[all_reps_stats$K == i,]
    best_reps<- c(best_reps,k_data$File_name[which.max(k_data$Variance_of_Ln_likelihood)])
}

list_Q<-paste(structure_files,best_reps,sep = "")
pop<-read.table(paste(fpath,"sample_index.txt", sep = ""))$V1
system(paste("mkdir ", fpath, "bestreps", sep = ""))

for(i in 1:length(list_Q)){
  write.table(read.qmatrix_f(list_Q[i], NULL), 
  file = paste(fpath, "bestreps/","STRUCTURE_minInd140_K_",kvals[i],".Q", sep = ""), row.names= pop, col.names = FALSE)
}

