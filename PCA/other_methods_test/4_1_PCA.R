rm(list = ls())
library(vcfR)
library(SNPRelate)
library(adegenet)
source("2_hybridization/central_andes/scripts/source_functions.R")
#set up filesystem
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v5/"
prefix<- "WCA470"
fpath<- paste(wd,"/PCA/",prefix, sep="");dir.create(fpath,recursive = TRUE)
#load data
db<-read.table("2_hybridization/central_andes/v5/NGSadmix/WCA470_min50/DB_NGSAdmix_K12_categories_with_names.txt", header = TRUE)
vcfR<-read.vcfR("2_hybridization/central_andes/v5/v1/WCA470.SNPfiltr.usnps.vcf.gz")

unique(db$g1)
#SUBSET VCF
vcf_source<- vcf
vcf_source@gt <- vcf@gt[,!colnames(vcf@gt) %in% db$Sequence_ID[db$K7=="hybrid"]]
1+1
##
genind<-vcfR2genind(vcf_source)
#get the species for seqs
species <- db$K7[db$Sequence_ID %in% indNames(genind)]
#assign species to pop in the genind object
db$Sequence_ID[db$Sequence_ID %in% indNames(genind)] == indNames(genind)
genind$pop <- as.factor(species)
#extract allelic data (as frequencies) and replace missing values using the accessor tab

allelic_data <- tab(genind, freq=TRUE, NA.method="mean")

#then use the PCA procedure (dudi.pca)
pca.ca <- dudi.pca(allelic_data, center=TRUE, scale=FALSE, nf = 3,scannf = FALSE)

svg(paste(fpath,"_PCA_allmean_noHybrids.svg", sep = ""),
width = 14, height = 14)
s.class(pca.ca$li, fac=pop(genind), col=funky(7))
dev.off()


## LETS try doing within group imputation
allelic_data_within_group<- list()
for(i in 1:length(unique(species))){
   tmp_vcf<- vcf
   tmp_vcf@gt <- vcf@gt[,colnames(vcf@gt) %in% c("FORMAT",db$Sequence_ID[db$K7==paste("group", i, sep = "")])]
   tmp_genind<-vcfR2genind(tmp_vcf)
   tmp_allelic_data <- tab(tmp_genind, freq=TRUE, NA.method="mean")
   allelic_data_within_group[[i]] <- tmp_allelic_data
}


alleles_to_keep <- Reduce(intersect,lapply(allelic_data_within_group, colnames))
for(i in 1:length(unique(species))){
   tmp_allelic_data<- allelic_data_within_group[[i]]
   tmp_allelic_data<-tmp_allelic_data[,alleles_to_keep]
   allelic_data_within_group[[i]] <- tmp_allelic_data
}
allelic_data_within_group<-do.call(rbind, allelic_data_within_group)
#get the species for seqs
species_wg <- c()
for(i in 1:nrow(allelic_data_within_group)){
  species_wg[i]<- db$K7[grep(rownames(allelic_data_within_group)[i], db$Sequence_ID)]
}



#then use the PCA procedure (dudi.pca)
pca.ca_wg <- dudi.pca(allelic_data_within_group, center=TRUE, nf = 2,scale=TRUE,scannf = FALSE)

svg(paste(fpath,"_PCA_withingroupMean_noHybrids.svg", sep = ""),
width = 14, height = 14)
s.class(pca.ca_wg$li, fac=factor(species_wg), col=funky(7))
dev.off()
plot(cumsum(pca.ca_wg$eig/sum(pca.ca_wg$eig)*100))

## now lets project hybrids in this PCA space
vcf_hybrid<-vcf
vcf_hybrid@gt <- vcf@gt[,colnames(vcf@gt) %in% c("FORMAT",db$Sequence_ID[db$K7=="hybrid"])]
genind_hybrid<-vcfR2genind(vcf_hybrid)
allelic_data_hybrid <- tab(genind_hybrid, freq=TRUE, NA.method="mean")
allelic_data_hybrid <- allelic_data_hybrid[,alleles_to_keep]
#

scale_hybrid<-scale(allelic_data_hybrid, pca.ca_wg$cent, pca.ca_wg$norm)
hybrid_scores <-  scale_hybrid %*% as.matrix(pca.ca_wg$c1) #map new data to PCA space
#plot hybrids on PCA space
library(ggplot2)

df <- rbind(
  data.frame(Sequence_ID=rownames(pca.ca_wg$li) ,PC1 = pca.ca_wg$li[,1], PC2 = pca.ca_wg$li[,2], Type = "pure"),
  data.frame(Sequence_ID=rownames(hybrid_scores) ,PC1 = hybrid_scores[,1], PC2 = hybrid_scores[,2], Type = "hybrids")
)
df<-merge(df,db, by="Sequence_ID")

svg(paste(fpath,"_PCA_withingroupMean_HybridsProjected.svg", sep = ""),
width = 14, height = 14)
ggplot(df, aes(x = PC1, y = PC2, color = K7)) +
  geom_point() +
  theme_minimal()
dev.off()
#FINALLY LETS TRY A PCA WITH EVERYTHING ON IT
glR <- vcfR2genlight(vcfR)
glR<-gl.compliance.check(glR)
glR<-gl.filter.callrate(glR, threshold = 0.4, mono.rm = TRUE, recalc = TRUE)
genind <- gl2gi(glR)
#get the species for seqs
species_all <- db$g1[db$Sequence_ID %in% indNames(genind_all)]
species_all[!db$admix_category == "pure"] <- "hybrid"

#assign species to pop in the genind object
db$Sequence_ID[db$Sequence_ID %in% indNames(genind_all)] == indNames(genind_all)
genind_all$pop <- as.factor(species_all)

library(dartR)
#
allelic_data_all <- tab(genind_all, freq=TRUE, NA.method="mean")
#then use the PCA procedure (dudi.pca)
pca.ca_all <- dudi.pca(allelic_data_all, center=TRUE, scale=TRUE, nf = 3,scannf = FALSE)

pdf(paste(fpath,"_PCA_mean_all.pdf", sep = ""),
width = 14, height = 14)
s.class(pca.ca_all$li, fac=factor(species_all,levels=rev(unique(species_all))), col=funky(12))
s.class(pca.ca_all$li, fac=factor(species_all,levels=rev(unique(species_all))), col=funky(13))
dev.off()
plot(cumsum(pca.ca_all$eig/sum(pca.ca_all$eig)*100))
