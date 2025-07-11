rm(list = ls())
library(LEA)
library(ggplot2)
source("2_hybridization/central_andes/scripts/source_functions.R")

analysis<-1



#
prefix<-"WCA420"
dataset<-c("minInd0","minInd140","minInd210")
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v4/SNMF/"
fpath<- paste(wd,prefix,"/",dataset[analysis],"/", sep = "") 
#convert vcf to geno
vcf_input<- c("2_hybridization/central_andes/all_data/raw565_R20_minmaf5/WCA420.SNPfiltr.usnps.vcf.gz",
              "2_hybridization/central_andes/all_data/raw565_R20_minmaf5/WCA420_minInd140.SNPfiltr.usnps.vcf.gz",
              "2_hybridization/central_andes/all_data/raw565_R20_minmaf5/WCA420_minInd210.SNPfiltr.usnps.vcf.gz")
R.utils::gunzip(vcf_input[analysis],destname=paste(fpath,prefix,".vcf", sep = ""),remove=FALSE)
vcf2geno(paste(fpath,prefix,".vcf", sep = ""), output.file = paste(fpath,prefix,".geno", sep = ""))
file.remove(paste(fpath,prefix,".vcf", sep = ""))

#load full db + determinations, merge them
sample_index<- colnames((vcfR::read.vcfR(vcf_input[analysis])@gt))[-1]
rm(db)
db<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_2bRADsequencedSamples_v0.tsv",sep="\t")
dets<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_determinations_v0.tsv",sep="\t")
db<-db[db$Sequence_ID %in% sample_index,]
dim(db)
db<-merge(db,dets[,c("Project_ID",paste("det",1:5,"_species", sep=""))], by = "Project_ID")
db$Sequence_ID == sample_index
db$labels <- paste(db$Sequence_ID,db$det2_species, sep = "/")
labels<-c()
for(i in 1:length(sample_index)){
    labels<-c(labels,db$labels[grep(sample_index[i], db$Sequence_ID)])
    labels<-labels[!duplicated(labels)]
}

#RUN SNMF

# #Load Geno files
# snmf_out <- snmf(
#   input.file = paste(fpath,prefix,".geno", sep = ""),
#   K = 1:15,
#   entropy = TRUE,
#   repetitions = 5,
#   project = "new",
#   alpha = 100
# )
snmf_out = load.snmfProject(paste(fpath, prefix, ".snmfProject", sep = ""))


#get cross entropy for all reps within all k  and select best rep
#1. open Q matrix and store them in a list
qmatrix_all<-list()
str_plots<-list()
cross_entropy<- data.frame(matrix(NA,nrow = 15, ncol = 4));names(cross_entropy)<- c("K", "min_ce", "mean_ce", "sd")
for(K in 1:15){
    ce <-  cross.entropy(snmf_out, K = K)
    best_run<- which.min(ce)
    cross_entropy[K,c(c("K", "min_ce", "mean_ce","sd"))] <- c(K, min(ce), mean(ce), sd(ce))
    #get q matrix and categorize samples
   q_matrix_tmp<- Q(snmf_out, K = K, run = best_run)
   write.table(q_matrix_tmp, file = paste("C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v4/compare_admixture/SNMF_",dataset[analysis],"_K_",K,".Q", sep = ""), row.names= sample_index, col.names = FALSE)
    rownames(q_matrix_tmp) <-  labels
    colnames(q_matrix_tmp) <- paste("Gr", 1:K, sep = "")
    qmatrix_all[[K]]<- q_matrix_tmp
   #2. order according to population and plot the ADMIXTURE reults 
    str_plots[[K]] <- plot.qmatrix(qm=q_matrix_tmp)
}



pdf(paste(fpath,prefix,"_alpha","_SNMF_plots.pdf",sep = ""),
    width = 25,height = 10)
#evaluate best k-val based on cross-entropy
ggplot(data = cross_entropy)+
    geom_line(aes(x=K, y=min_ce), color="blue")+
    geom_line(aes(x=K, y=mean_ce), color="red")+
    geom_errorbar(aes(ymin=mean_ce-sd, ymax=mean_ce+sd, x=K), width=.2)+
    scale_x_continuous("K", labels = as.character(1:15), breaks = 1:15)
str_plots
dev.off()

#db<-cbind(db, find.hybrids(qm= qmatrix_all[[8]])[1])

