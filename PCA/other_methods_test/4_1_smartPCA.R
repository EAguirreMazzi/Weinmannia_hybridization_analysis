rm(list = ls())
library(vcfR)
library(SNPRelate)
library(dplyr)
library(adegenet)
source("2_hybridization/central_andes/scripts/source_functions.R")

project_pca = function(Xnew=NULL, pc=NULL){
  return(scale(Xnew, pc$center, pc$scale) %*% pc$rotation) #map new data to PCA space
}


#set up filesystem
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v4/"
prefix<- "WCA420"
fpath<- paste(wd,"/PCA/",prefix, sep="");dir.create(fpath,recursive = TRUE)
#load data
vcf<- read.vcfR("2_hybridization/central_andes/all_data/raw565_R20_minmaf5/WCA420_minInd140.SNPfiltr.usnps.vcf.gz")
genind<- vcfR2genind(vcf)
db<-read.table("2_hybridization/central_andes/v4/NGSadmix/W420CA/DB_NGSAdmix_groups_minInd140.txt")

#get the species for seqs
species <- db$K7[db$Sequence_ID %in% indNames(genind)]
#assign species to pop in the genind object
db$Sequence_ID[db$Sequence_ID %in% indNames(genind)] == indNames(genind)
genind$pop <- as.factor(species)
#extract allelic data (as frequencies) and replace missing values using the accessor tab

#allelic_data_raw <- tab(tmp_genind, freq=FALSE, NA.method="asis")
#bpca_im<-bpca(allelic_data_raw)
#allelic_data_imputed <- completeObs(bpca_im)

#IMPUT MISSING DATA BASED ON GROUPINGS

for(i in 1:length(unique(species))) {
   group <- unique(species)[i]
   method_NA <- ifelse(group=="hybrid", "asis","mean")
   tmp_vcf<- vcf
   tmp_vcf@gt <- vcf@gt[,colnames(vcf@gt) %in% c("FORMAT",db$Sequence_ID[db$K7==group])]
   tmp_genind <- vcfR2genind(tmp_vcf)
   if(i == 1) {
    allelic_data_within_group <- as.data.frame(tab(tmp_genind, freq=FALSE, NA.method=method_NA))
    } else {
    allelic_data_within_group <- bind_rows(allelic_data_within_group,  as.data.frame(tab(tmp_genind, freq=TRUE, NA.method="mean")))
    }
}

allelic_data_within_group<-allelic_data_within_group[,colSums(is.na(allelic_data_within_group))<=420*0.5]


#get the species for seqs
species_wg <- c()
for(i in 1:nrow(allelic_data_within_group)){
  species_wg[i]<- db$K7[grep(rownames(allelic_data_within_group)[i], db$Sequence_ID)]
}

#IMPUTE missing data for hybrids using bpca
#library(pcaMethods)
#bpca_wg<- bpca(allelic_data_within_group, nPcs = 3)
#IMPUTE missing data for hybrids using mean values ha


impute.mean<- function(x){
  x[which(is.na(x))]<- mean(x, na.rm=TRUE)
  return(x)
}

allelic_data_imputed <-apply(as.matrix(allelic_data_within_group), MARGIN=2, FUN=impute.mean)

#PERFORM mysmart PCA
pure<- which(rownames(allelic_data_imputed) %in% db$Sequence_ID[!db$K7 %in% "hybrid"])
pc_pure<- prcomp(allelic_data_imputed[pure,], center=TRUE, scale=TRUE)
pc_hybrids <-project_pca(Xnew = allelic_data_imputed[-pure,], pc =pc_pure )


df <- as.data.frame(rbind(pc_pure$x, pc_hybrids))
df$Sequence_ID <- rownames(df)
df<- merge(df, db, by="Sequence_ID")

library(ggplot2)
ggplot(df)+
 geom_point(aes(x=PC1, y=PC2, color=K7))
