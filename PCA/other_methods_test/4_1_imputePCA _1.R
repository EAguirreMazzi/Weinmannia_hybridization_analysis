rm(list = ls())
library(ggplot2)
library(missMDA)
library(vcfR)
library(SNPRelate)
library(adegenet)
source("2_hybridization/central_andes/scripts/source_functions.R")
#set up filesystem
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v4/"
prefix<- "WCA420"
fpath<- paste(wd,"/PCA/",prefix, sep="");dir.create(fpath,recursive = TRUE)
#load data
vcf<- read.vcfR("2_hybridization/central_andes/all_data/raw565_R20_minmaf5/WCA420_minInd140.SNPfiltr.usnps.vcf.gz")
db<-read.table("2_hybridization/central_andes/v4/NGSadmix/W420CA/DB_NGSAdmix_groups_minInd140.txt")
#SUBSET VCF
vcf_source<- vcf
#vcf_source@gt <- vcf@gt[,!colnames(vcf@gt) %in% db$Sequence_ID[db$K7=="hybrid"]]
##
genind<-vcfR2genind(vcf_source)
#get the species for seqs
species <- db$K7[db$Sequence_ID %in% indNames(genind)]
#assign species to pop in the genind object
db$Sequence_ID[db$Sequence_ID %in% indNames(genind)] == indNames(genind)
genind$pop <- as.factor(species)
#impute data using missMDA
allelic_data_source<-tab(genind,freq=TRUE, NA.method="asis")
(maf_cutoff <- quantile(colSums(is.na(allelic_data_source)), prob=1/3)) #filter all alleles that are not present in at least 5% of samples (maf)
hist(colSums(is.na(allelic_data_source))); abline(v=maf_cutoff) # Count infinite values
boxplot(colSums(is.na(allelic_data_source)))
alleles_to_drop<-which(colSums(is.na(allelic_data_source))>= maf_cutoff ) 
allelic_data_source<- allelic_data_source[,-alleles_to_drop]
hist(colSums(is.na(allelic_data_source))); abline(v=maf_cutoff) # Count infinite values
loci_kept <-unique(unlist(lapply(colnames(allelic_data_source), function(x){return(strsplit(x, split=":")[[1]][1])})))
(length(loci_kept))

#start_time<-Sys.time()
npc<- estim_ncpPCA(allelic_data_source, scale = TRUE)
#end_time_npc<-Sys.time()
resPC_01<- imputePCA(allelic_data_source, ncp=5, scale = TRUE, row.w = ifelse(species=="hybrid",0.1, 1))
resPC_25<- imputePCA(allelic_data_source, ncp=5, scale = TRUE, row.w = ifelse(species=="hybrid",0.25, 1))
resPC_50<- imputePCA(allelic_data_source, ncp=5, scale = TRUE, row.w = ifelse(species=="hybrid",0.5, 1))
resPC_75<- imputePCA(allelic_data_source, ncp=5, scale = TRUE,row.w = ifelse(species=="hybrid",0.75, 1))
resPC_1<- imputePCA(allelic_data_source, ncp=5, scale = TRUE)

#end_time_PC<-Sys.time()
#(computation_timePC<-start_time - end_time_npc)

library(FactoMineR)

resPCs<- list(resPC_01,resPC_25,resPC_50,resPC_75,resPC_1)

PC_plots_nh<- list()
PC_plots_wh<- list()

for(i in 1:length(resPCs)){
resPC <- resPCs[[i]]
pca_fmr<-PCA(resPC$completeObs,graph = FALSE,)
pca_fmr$eig
axis_fmr<- as.data.frame(pca_fmr$ind$coord)
axis_fmr$Sequence_ID <- rownames(axis_fmr)

for(j in 1:length(rownames(axis_fmr))){
  axis_fmr$species[j]<- db$K7[grep(axis_fmr$Sequence_ID[j], db$Sequence_ID)]
}

w <- ggplot(axis_fmr, aes(x = Dim.1, y = Dim.2, color = species) ) +
  geom_point(size=7) +
  theme_minimal()

n <- ggplot(axis_fmr[!axis_fmr$species=="hybrid",], aes(x = Dim.1, y = Dim.2, color = species) ) +
  geom_point(size=7) +
  theme_minimal()  
PC_plots_wh[[i]] <- w
PC_plots_nh[[i]] <- n

}
library(ggpubr)


ggexport(ggarrange(PC_plots_wh[[1]],PC_plots_wh[[2]],PC_plots_wh[[3]],PC_plots_wh[[4]],PC_plots_wh[[5]], ncol=2, nrow = 3, labels = c("HW10","HW25","HW50","HW75","HW100")),
filename = paste(fpath, '/imputePCA_allIncluded.svg', sep = ""),width = 28, height = 42 
)
ggexport(
ggarrange(PC_plots_nh[[1]],PC_plots_nh[[2]],PC_plots_nh[[3]],PC_plots_nh[[4]],PC_plots_nh[[5]], ncol=2, nrow = 3, labels = c("HW10","HW25","HW50","HW75","HW100")),
filename = paste(fpath, '/imputePCA_noHybridsButIncluded.svg', sep = ""),width = 28, height = 42
)



pca.ca_all <- dudi.pca(resPC_01$completeObs, center=TRUE, scale=TRUE, nf = 3,scannf = FALSE)
species_all<-db$K7[db$Sequence_ID %in% rownames(pca.ca_all$tab)]

svg(paste(fpath,"_PCA_imputePCA_noHybrids.svg", sep = ""),
width = 14, height = 14)
s.class(pca.ca_all$li, fac=factor(species_all), col=funky(7))
dev.off()
plot(cumsum(pca.ca_wg$eig/sum(pca.ca_wg$eig)*100))


aggregate(db$det2_species, by=list(db$K7), FUN=unique)



write.csv(
data.frame(species=
c("cundinamarcencis",
"nebularum",
"hirtella",
"fagaroides",
"crassifolia",
"lechleriana",
"reticulata"), group= paste0("group",1:7)),
paste0(gsub("PCA/WCA420","",fpath), "groups_species.csv")
)
