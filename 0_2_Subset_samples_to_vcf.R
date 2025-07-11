rm(list=ls())
library(adegenet)
library(vcfR)
source("2_hybridization/central_andes/scripts/source_functions.R")
#Filesystem
wd <-"C:/Users/aedua/Documents/Weinmannia/PROJECTS/2_hybridization/central_andes/v3/"

#Loas jacard distance matrix for all specimes of the 10 selected species
load("2_hybridization/central_andes/all_data/binary_matrix_CA546_m4_biusnps.Rdata")
hc<-hclust(d, method = "ward.D2")
# for(i in 2:20){
#   clusters<- cutree(hc, k=i)
#   for(j in 1:i){
#     print(paste("k=",i,"c=",j, "N=",sum(clusters == j)))
#     }
# }
#use cluster analysis to identify which samples share more loci each other
cluster<- cutree(hc, k=3)
group1<-names(cluster)[cluster == 1]
group2<-names(cluster)[cluster == 2]
#load full db + determinations, merge them
db<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_2bRADsequencedSamples_v0.tsv",sep="\t")
dets<-read.csv("C:/Users/aedua/Documents/Weinmannia/Weinmannia_data/new_database/WeinmanniaProject_determinations_v0.tsv",sep="\t")
db<-merge(db,dets[,c("Project_ID",paste("det",1:5,"_species", sep=""))], by = "Project_ID")
#clum togheter taxa that belong to same species (nomenclature issues)
db$species<- db$det2_species
db$species[db$species == "davidsonii"]<- "bangii"
db$species[db$species == "nebularum"]<- "bangii"
db$species[db$species == "cundinamarcensis"]<- "subsessiliflora"
#Load vcf
vcf0<-read.vcfR("2_hybridization/central_andes/all_data/CA546_m4_biallelic_usnp_vcfR.vcf")
#subset vcf with fairly stringent filter params
vcfg1<-vcf0
vcfg1@gt<- vcfg1@gt[,c("FORMAT", group1)]
vcfg1<-clean_vcf(vcfg1, 0.25,0.25)
vcfg1@fix[,"CHROM"]<-0
write.vcf(vcfg1, paste(wd,"data/CA_G1_m25.vcf.gz", sep = ""))
# /home/antares/plink/plink --vcf CA_G1_m25.vcf.gz --recode 12 --out CA_G1_m25 --double-id
vcfg2<-vcf0
vcfg2@gt<- vcfg2@gt[,c("FORMAT", group2)]
vcfg2<-clean_vcf(vcfg2, 0.25,0.25)
vcfg2@fix[,"CHROM"]<-0
write.vcf(vcfg2, paste(wd,"data/CA_G2_m25.vcf.gz", sep = ""))
# /home/antares/plink/plink --vcf CA_G2_m25.vcf.gz --recode 12 --out CA_G2_m25 --double-id
vcfg1<-read.vcfR(paste(wd,"data/CA_G1_m25.vcf.gz", sep = ""))
vcfg2<-read.vcfR(paste(wd,"data/CA_G2_m25.vcf.gz", sep = ""))
#subset db for each group
dbg1<-db[db$Sequence_ID %in% colnames(vcfg1@gt[,-1]),]
dbg2<-db[db$Sequence_ID %in% colnames(vcfg2@gt[,-1]),]
#check what species are at each group
set.seed(1112)
g1sp<-aggregate(dbg1$Project_ID,by=list(dbg1$species),FUN=length);colnames(g1sp)<- c("species","g1")
g2sp<-aggregate(dbg2$Project_ID,by=list(dbg2$species),FUN=length);colnames(g2sp)<- c("species","g2")
gsp<- merge(g1sp, g2sp, by="species")
